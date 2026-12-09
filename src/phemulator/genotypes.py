"""Genotype sources: BGEN (through pybgen), VCF (read by a small built-in parser) and PLINK 2 ``.pgen``.

``open_genotypes`` returns an object with the part of the pybgen interface that phemulator uses
(``samples``, ``nb_samples``, ``next``, ``iter_variants``, ``iter_variants_in_region``,
``get_variant``), so the simulation code does not depend on the file format. A ``.pgen`` file is read
variant by variant (nothing is held in memory) with the optional ``pgenlib`` package
(``pip install "phemulator[pgen]"``); it needs the ``.pvar`` and ``.psam`` next to it.
"""
import gzip
import os
import sqlite3
import sys
from collections import namedtuple

import numpy as np

Info = namedtuple("Info", "name chrom pos a1 a2")
_GT = {"0": 0.0, "1": 1.0}


def is_vcf(path):
    return str(path).lower().endswith((".vcf", ".vcf.gz", ".vcf.bgz"))


class VcfGenotypes:
    """A VCF (plain or bgzipped) read into memory. Only biallelic diploid genotypes are used:
    lines with other ploidy, several alternative alleles or no ``GT`` are skipped with a count.
    Dosage is the number of alternative alleles; missing calls are NaN. Variant ids ``.`` become
    ``chrom_pos``. Memory is about one byte per genotype."""

    def __init__(self, path):
        self.path = path
        self.infos, self._dosage, self._by_name, self.skipped = [], [], {}, 0
        opener = gzip.open if str(path).lower().endswith((".gz", ".bgz")) else open
        with opener(path, "rt") as fh:
            for line in fh:
                if line.startswith("##"):
                    continue
                if line.startswith("#CHROM"):
                    self.samples = line.rstrip("\n").split("\t")[9:]
                    continue
                self._add(line.rstrip("\n").split("\t"))
        if not hasattr(self, "samples"):
            raise ValueError(f"{path}: no #CHROM header line; is this a VCF?")
        self.nb_samples = len(self.samples)
        self._cursor = 0

    def _add(self, f):
        if len(f) < 10 or "," in f[4]:
            self.skipped += 1
            return
        fmt = f[8].split(":")
        if "GT" not in fmt:
            self.skipped += 1
            return
        k = fmt.index("GT")
        d = np.empty(len(f) - 9, dtype=np.float32)
        for i, cell in enumerate(f[9:]):
            gt = cell.split(":")[k]
            a = gt.replace("|", "/").split("/")
            if len(a) != 2:
                self.skipped += 1
                return
            d[i] = np.nan if "." in a else _GT.get(a[0], 9) + _GT.get(a[1], 9)
        if np.any(d > 2):
            self.skipped += 1
            return
        name = f[2] if f[2] != "." else f"{f[0]}_{f[1]}"
        info = Info(name, f[0], int(f[1]), f[3], f[4])
        self._by_name[name] = len(self.infos)
        self.infos.append(info)
        self._dosage.append(d)

    def __enter__(self):
        return self

    def __exit__(self, *exc):
        return False

    def next(self):
        if self._cursor >= len(self.infos):
            raise StopIteration
        self._cursor += 1
        return self.infos[self._cursor - 1], self._dosage[self._cursor - 1]

    def iter_variants(self):
        return zip(self.infos, self._dosage)

    def iter_variants_in_region(self, chrom, start, stop):
        for info, d in zip(self.infos, self._dosage):
            if info.chrom == str(chrom) and start <= info.pos <= stop:
                yield info, d

    def get_variant(self, name):
        if name not in self._by_name:
            raise ValueError(f"variant {name!r} not found")
        k = self._by_name[name]
        return [(self.infos[k], self._dosage[k])]

    def chromosome_counts(self):
        counts = {}
        for i in self.infos:
            counts[i.chrom] = counts.get(i.chrom, 0) + 1
        return counts


def is_pgen(path):
    return str(path).lower().endswith(".pgen")


class PgenGenotypes:
    """A PLINK 2 ``.pgen`` file (hard calls) with its ``.pvar`` and ``.psam``, read through ``pgenlib``.

    Only the variant table is kept in memory; genotypes are read from the file when a variant is
    requested. Dosage is the number of ALT alleles, missing calls are NaN. Multiallelic variants
    (a comma in ALT) are skipped, as in :class:`VcfGenotypes`; ids ``.`` become ``chrom_pos``.
    """

    def __init__(self, path):
        try:
            import pgenlib
        except ImportError as exc:
            raise ImportError("reading .pgen files needs pgenlib: pip install 'phemulator[pgen]'") from exc
        base = str(path)[:-len(".pgen")]
        for ext in (".pvar", ".psam"):
            if not os.path.exists(base + ext):
                raise FileNotFoundError(f"{base + ext} not found (a .pgen needs its .pvar and .psam)")
        self.path = path
        self.samples = self._read_samples(base + ".psam")
        self.nb_samples = len(self.samples)
        self.infos, self._index, self._by_name, self.skipped = [], [], {}, 0
        self._read_pvar(base + ".pvar")
        self._reader = pgenlib.PgenReader(str(path).encode(), raw_sample_ct=self.nb_samples)
        if self._reader.get_variant_ct() != self._n_pvar:
            raise ValueError(f"{path} has {self._reader.get_variant_ct()} variants but the .pvar lists "
                             f"{self._n_pvar}")
        self._cursor = 0

    @staticmethod
    def _read_samples(path):
        with open(path) as fh:
            lines = [ln.rstrip("\n").split("\t") for ln in fh if ln.strip()]
        header = next((ln for ln in lines if ln[0].startswith("#")), None)
        rows = [ln for ln in lines if not ln[0].startswith("#")]
        col = 1 if header and header[0].lstrip("#").upper() == "FID" else 0
        return [r[col] for r in rows]

    def _read_pvar(self, path):
        self._n_pvar, cols = 0, None
        with open(path) as fh:
            for line in fh:
                if line.startswith("##"):
                    continue
                f = line.rstrip("\n").split("\t")
                if line.startswith("#"):
                    cols = [c.lstrip("#").upper() for c in f]
                    continue
                if cols is None:
                    raise ValueError(f"{path}: no #CHROM header line")
                k = self._n_pvar
                self._n_pvar += 1
                rec = dict(zip(cols, f))
                if "," in rec["ALT"] or rec["ALT"] == ".":
                    self.skipped += 1
                    continue
                name = rec["ID"] if rec["ID"] != "." else f"{rec['CHROM']}_{rec['POS']}"
                info = Info(name, rec["CHROM"], int(rec["POS"]), rec["REF"], rec["ALT"])
                self._by_name[name] = len(self.infos)
                self.infos.append(info)
                self._index.append(k)

    def _dosage(self, k):
        buf = np.empty(self.nb_samples, dtype=np.int8)
        self._reader.read(self._index[k], buf)
        d = buf.astype(np.float32)
        d[buf < 0] = np.nan
        return d

    def __enter__(self):
        return self

    def __exit__(self, *exc):
        self._reader.close()
        return False

    def next(self):
        if self._cursor >= len(self.infos):
            raise StopIteration
        self._cursor += 1
        return self.infos[self._cursor - 1], self._dosage(self._cursor - 1)

    def iter_variants(self):
        return ((info, self._dosage(k)) for k, info in enumerate(self.infos))

    def iter_variants_in_region(self, chrom, start, stop):
        for k, info in enumerate(self.infos):
            if info.chrom == str(chrom) and start <= info.pos <= stop:
                yield info, self._dosage(k)

    def get_variant(self, name):
        if name not in self._by_name:
            raise ValueError(f"variant {name!r} not found")
        k = self._by_name[name]
        return [(self.infos[k], self._dosage(k))]

    def chromosome_counts(self):
        counts = {}
        for i in self.infos:
            counts[i.chrom] = counts.get(i.chrom, 0) + 1
        return counts


def open_genotypes(path):
    """Context manager over a BGEN, VCF or PLINK 2 ``.pgen`` file."""
    if is_vcf(path):
        return VcfGenotypes(path)
    if is_pgen(path):
        return PgenGenotypes(path)
    from pybgen import PyBGEN  # imported lazily so --help works without pybgen
    return PyBGEN(path)


def chromosome_counts(path):
    """Number of variants per chromosome label."""
    if is_vcf(path):
        return VcfGenotypes(path).chromosome_counts()
    if is_pgen(path):
        with PgenGenotypes(path) as g:
            return g.chromosome_counts()
    con = sqlite3.connect(f"file:{path}.bgi?mode=ro", uri=True)
    try:
        return dict(con.execute("SELECT chromosome, COUNT(*) FROM Variant GROUP BY chromosome"))
    except sqlite3.Error as exc:
        sys.exit(f"{path}.bgi is not a usable BGEN index ({exc}); build it with `phemulator index {path}`")
    finally:
        con.close()
