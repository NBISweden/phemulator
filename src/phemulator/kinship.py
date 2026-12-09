"""Relatedness: a polygenic background that is correlated among relatives.

A kinship (or genomic relationship) matrix K supplied by the user is turned into a sampler for
``u ~ N(0, K / mean(diag K))``, so that ``u`` has unit variance on average and
``sqrt(h2_background) * u`` is a background that explains ``h2_background`` of the variance and is
shared among relatives exactly as K says.

Accepted files: PLINK 2 ``--make-rel`` output (``<prefix>.rel`` plus ``<prefix>.rel.id``), or a
square CSV/TSV with the individual ids as header and as first column. The dense matrix limits this
route to a few thousand individuals.
"""
import os

import numpy as np
import pandas as pd


def read_kinship(path, samples):
    """Kinship matrix aligned to ``samples`` (list of ids as in the BGEN)."""
    stem = path[:-4] if path.endswith(".rel") else path
    if path.endswith(".rel") or os.path.exists(path + ".id"):
        mat = np.loadtxt(stem + ".rel", dtype=float, ndmin=2)
        ids_t = pd.read_csv(stem + ".rel.id", sep="\t")
        col = "IID" if "IID" in ids_t else ("#IID" if "#IID" in ids_t else ids_t.columns[-1])
        ids = ids_t[col].astype(str).tolist()
    else:
        t = pd.read_csv(path, sep=None, engine="python", index_col=0)
        t.index, t.columns = t.index.astype(str), t.columns.astype(str)
        if t.shape[0] != t.shape[1]:
            raise ValueError(f"{path}: the matrix is not square ({t.shape[0]} x {t.shape[1]})")
        ids, mat = t.index.tolist(), t.to_numpy(float)
    if mat.shape[0] != mat.shape[1] or mat.shape[0] != len(ids):
        raise ValueError(f"{path}: matrix of shape {mat.shape} does not match {len(ids)} ids")
    pos = {i: k for k, i in enumerate(ids)}
    missing = [s for s in samples if str(s) not in pos]
    if missing:
        raise ValueError(f"{path}: {len(missing)} of {len(samples)} genotyped individuals are missing "
                         f"from the kinship matrix (e.g. {missing[0]!r}); ids must match the BGEN samples")
    idx = [pos[str(s)] for s in samples]
    out = mat[np.ix_(idx, idx)]
    if not np.all(np.isfinite(out)):
        raise ValueError(f"{path}: the kinship matrix contains non-finite values")
    return (out + out.T) / 2.0


class KinshipSampler:
    """Draws ``u ~ N(0, K / mean(diag K))`` (negative eigenvalues of K are set to zero)."""

    def __init__(self, K):
        scale = float(np.mean(np.diag(K)))
        if not scale > 0:
            raise ValueError("The kinship matrix must have a positive mean diagonal")
        w, v = np.linalg.eigh(K / scale)
        self.clipped_fraction = float(-w[w < 0].sum() / np.abs(w).sum())
        self._root = v * np.sqrt(np.clip(w, 0.0, None))
        self.n = K.shape[0]

    def draw(self, rng):
        return self._root @ rng.standard_normal(self.n)


class VariantBackground:
    """Polygenic background from many random variants: ``u = sum_j beta_j z_j`` with
    ``beta_j ~ N(0, 1/M)`` and ``z_j`` the standardised genotype of variant ``j``.

    Relatives share ``u`` because they share genotypes, so no matrix is needed and the cohort size is
    not limited by a dense matrix. ``u`` has unit variance on average; the effects are drawn afresh
    for every phenotype. ``clipped_fraction`` exists for symmetry with :class:`KinshipSampler`.
    """

    clipped_fraction = 0.0

    def __init__(self, geno):
        """``geno``: variants x individuals matrix of 0/1/2 (already oriented)."""
        p = geno.mean(axis=1) / 2.0
        sd = np.sqrt(2 * p * (1 - p))
        ok = sd > 0
        self._z = ((geno[ok] - 2 * p[ok, None]) / sd[ok, None]).astype(np.float32)
        self.n_variants = int(ok.sum())
        if self.n_variants == 0:
            raise ValueError("no polymorphic variants available for the background")
        self.n = geno.shape[1]

    def draw(self, rng):
        beta = rng.standard_normal(self.n_variants) / np.sqrt(self.n_variants)
        return (beta.astype(np.float32) @ self._z).astype(np.float64)


def read_background_variants(bgen_path, n_variants, chromosomes, rng, min_maf=0.01):
    """About ``n_variants`` random variants (MAF >= ``min_maf``) from ``chromosomes``
    ("all" = every chromosome in the BGEN index that can be read as diploid) as a variants x
    individuals matrix of 0/1/2, oriented as phemulator orients genotypes."""
    import sqlite3

    from pybgen import PyBGEN

    from .simulate import fix_gt

    con = sqlite3.connect(f"file:{bgen_path}.bgi?mode=ro", uri=True)
    counts = dict(con.execute("SELECT chromosome, COUNT(*) FROM Variant GROUP BY chromosome"))
    con.close()
    wanted = list(counts) if chromosomes in ("", "all") else [c.strip() for c in chromosomes.split(",")]
    unknown = [c for c in wanted if c not in counts]
    if unknown:
        raise ValueError(f"chromosome(s) {', '.join(unknown)} not in the BGEN index")
    q = min(1.0, 1.15 * n_variants / sum(counts[c] for c in wanted))
    rows = []
    with PyBGEN(bgen_path) as bgen:
        for chrom in wanted:
            try:
                for _, gt in bgen.iter_variants_in_region(chrom, 0, 10 ** 10):
                    if q < 1.0 and rng.random() > q:
                        continue
                    g = fix_gt(gt)
                    f = g.mean() / 2
                    if min(f, 1 - f) >= min_maf:
                        rows.append(g.astype(np.int8))
            except ValueError:
                print(f"Skipping chromosome {chrom} for the background (not readable as diploid).")
    if not rows:
        raise ValueError("no variant could be read for the background")
    if len(rows) > n_variants:
        rows = [rows[i] for i in sorted(rng.choice(len(rows), n_variants, replace=False))]
    return np.array(rows)
