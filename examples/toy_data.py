"""Generate a small, fully synthetic BGEN 1.2 dataset (plus .bgi index and BED regions).

Used by the test suite and to create the bundled ``examples/toy.*`` files::

    python examples/toy_data.py examples/

The BGEN writer is minimal on purpose: layout 2, zlib compression, 8-bit probabilities,
biallelic unphased diploid hard calls, sample identifiers, SQLite index.
"""
import os
import sqlite3
import struct
import sys
import zlib

import numpy as np

BED_REGIONS = [
    # chrom, start, stop, name
    ("1", 1000, 2000, "REG_A"),   # 10 rare + 10 common variants -> eligible
    ("1", 3000, 4000, "REG_B"),   # only common variants         -> not eligible
    ("2", 500, 1500, "REG_C"),    # 6 rare + 6 common variants   -> eligible
]


def _s(text):
    b = text.encode()
    return struct.pack("<H", len(b)) + b


def write_bgen(path, samples, variants):
    """Write ``path`` (BGEN) and ``path + '.bgi'``.

    Args:
        samples: list of sample ids.
        variants: list of dicts with keys rsid, chrom, pos, a1, a2 and ``dosage``
            (array of 0/1/2, NaN = missing), one value per sample.
    """
    n = len(samples)
    sample_block = struct.pack("<I", n) + b"".join(_s(s) for s in samples)
    sample_block = struct.pack("<I", 8 + len(sample_block) - 4) + sample_block
    header_len = 20
    flags = 1 | (2 << 2) | (1 << 31)  # zlib, layout 2, sample ids present
    # header block: H, M, N, magic, flags (20 bytes in total, no free data)
    header = (struct.pack("<III", header_len, len(variants), n) + b"bgen"
              + struct.pack("<I", flags))
    offset = len(header) + len(sample_block)

    blocks, index_rows = [], []
    pos_in_file = 4 + offset
    for v in variants:
        dose = np.asarray(v["dosage"], dtype=float)
        missing = np.isnan(dose)
        probs = np.zeros((n, 2), dtype=np.uint8)
        probs[dose == 0] = (255, 0)
        probs[dose == 1] = (0, 255)
        probs[dose == 2] = (0, 0)
        ploidy = np.where(missing, 0x82, 0x02).astype(np.uint8)
        data = (struct.pack("<IHBB", n, 2, 2, 2) + ploidy.tobytes()
                + struct.pack("<BB", 0, 8) + probs.tobytes())
        comp = zlib.compress(data)
        block = (_s(v["rsid"]) + _s(v["rsid"]) + _s(v["chrom"]) + struct.pack("<I", v["pos"])
                 + struct.pack("<H", 2)
                 + struct.pack("<I", len(v["a1"])) + v["a1"].encode()
                 + struct.pack("<I", len(v["a2"])) + v["a2"].encode()
                 + struct.pack("<II", len(comp) + 4, len(data)) + comp)
        index_rows.append((v["chrom"], v["pos"], v["rsid"], 2, v["a1"], v["a2"],
                           pos_in_file, len(block)))
        blocks.append(block)
        pos_in_file += len(block)

    with open(path, "wb") as fh:
        fh.write(struct.pack("<I", offset) + header + sample_block + b"".join(blocks))

    if os.path.exists(path + ".bgi"):
        os.remove(path + ".bgi")
    db = sqlite3.connect(path + ".bgi")
    db.execute("CREATE TABLE Variant (chromosome TEXT, position INT, rsid TEXT, "
               "number_of_alleles INT, allele1 TEXT, allele2 TEXT, "
               "file_start_position INT, size_in_bytes INT)")
    db.executemany("INSERT INTO Variant VALUES (?,?,?,?,?,?,?,?)", index_rows)
    db.commit()
    db.close()


def _genotypes(rng, n, alt_count=None, p=None, flip=False):
    """Hard calls with a given number of alt alleles (rare) or alt frequency p (common)."""
    g = np.zeros(n)
    if alt_count is not None:
        idx = rng.choice(n, size=alt_count, replace=False)
        g[idx] = 1
    else:
        g = rng.binomial(2, p, size=n).astype(float)
    return 2 - g if flip else g


def make_toy_dataset(outdir, name="toy", n_samples=50, seed=1):
    """Create ``<name>.bgen``, ``<name>.bgen.bgi`` and ``<name>.bed`` in ``outdir``.

    Returns:
        dict with the paths ``bgen`` and ``bed``.
    """
    rng = np.random.default_rng(seed)
    os.makedirs(outdir, exist_ok=True)
    samples = [f"ind{i:03d}" for i in range(n_samples)]
    variants = []

    def add(chrom, pos, kind, flip):
        if kind == "rare":  # 1-3 alt alleles in 50 samples -> MAF 0.01-0.03
            dose = _genotypes(rng, n_samples, alt_count=int(rng.integers(1, 4)), flip=flip)
        else:
            dose = _genotypes(rng, n_samples, p=float(rng.uniform(0.25, 0.5)), flip=flip)
        variants.append({"rsid": f"v_{chrom}_{pos}", "chrom": chrom, "pos": pos,
                         "a1": "A", "a2": "G", "dosage": dose})

    for i in range(10):
        add("1", 1000 + 50 * i, "rare", flip=(i == 3))
        add("1", 1025 + 50 * i, "common", flip=(i == 5))
    for i in range(6):
        add("1", 3000 + 100 * i, "common", flip=False)
    for i in range(6):
        add("2", 500 + 100 * i, "rare", flip=False)
        add("2", 550 + 100 * i, "common", flip=False)
    variants.sort(key=lambda v: (v["chrom"], v["pos"]))

    bgen = os.path.join(outdir, f"{name}.bgen")
    write_bgen(bgen, samples, variants)
    bed = os.path.join(outdir, f"{name}.bed")
    with open(bed, "w") as fh:
        for row in BED_REGIONS:
            fh.write("\t".join(map(str, row)) + "\n")
    return {"bgen": bgen, "bed": bed}


if __name__ == "__main__":
    paths = make_toy_dataset(sys.argv[1] if len(sys.argv) > 1 else "examples")
    print("Wrote", *paths.values())
