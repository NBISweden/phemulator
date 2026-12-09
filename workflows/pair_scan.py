#!/usr/bin/env python
"""A pairwise interaction scan within regions, for scoring epistasis with ``phemulator score --pairs``.

For every pair of variants that fall in the same BED region (optionally restricted to a MAF range),
each phenotype is regressed on the two additive genotypes and their product, and the P value of the
product term is written (columns ``id1``, ``id2``, ``p``; one file per phenotype: ``<out>.<name>.tsv``).
The regression of all phenotypes on one pair is solved in one step, so the cost is the number of
pairs, not pairs times phenotypes. Pairs within a region are the natural unit when the hypothesis
is "something interacts in this gene"; an exhaustive genome-wide pair scan is a different (and much
larger) computation that dedicated tools do better.

    python workflows/pair_scan.py --bgen cohort.bgen --bed regions.bed --pheno sim/run.csv \\
        --out pairs/real --maf-min 0.05
"""
import argparse
import math
import os
import sys

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "src"))
from phemulator.bed import read_bed_file  # noqa: E402
from phemulator.genotypes import open_genotypes  # noqa: E402
from phemulator.simulate import fix_gt, get_maf  # noqa: E402


def interaction_p(ga, gb, Y):
    """P values (per column of Y) of the product term in Y ~ 1 + ga + gb + ga*gb (normal approximation)."""
    X = np.column_stack([np.ones_like(ga), ga, gb, ga * gb]).astype(float)
    XtX = X.T @ X
    if np.linalg.matrix_rank(XtX) < 4:
        return np.ones(Y.shape[1])
    inv = np.linalg.inv(XtX)
    beta = inv @ (X.T @ Y)
    resid = Y - X @ beta
    s2 = (resid ** 2).sum(0) / (len(ga) - 4)
    t = beta[3] / np.sqrt(s2 * inv[3, 3])
    return np.array([math.erfc(abs(x) / math.sqrt(2)) for x in t])


def scan(bgen_path, bed_path, Y, maf_min=0.0, chrom="all"):
    """Yield (id1, id2, p-vector) for every pair of variants within a region."""
    pairs = []
    with open_genotypes(bgen_path) as bgen:
        for reg in read_bed_file(bed_path, chrom):
            G, names = [], []
            for variant in bgen.iter_variants_in_region(reg["chromosome"], reg["start"], reg["stop"]):
                if get_maf(variant) > maf_min:
                    G.append(fix_gt(variant[1]))
                    names.append(variant[0].name)
            for i in range(len(G)):
                for j in range(i + 1, len(G)):
                    pairs.append((names[i], names[j], interaction_p(G[i], G[j], Y)))
    return pairs


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--bgen", required=True)
    ap.add_argument("--bed", required=True)
    ap.add_argument("--pheno", required=True, help="CSV with IID and one column per phenotype")
    ap.add_argument("--out", required=True, help="prefix; writes <prefix>.<phenotype>.tsv")
    ap.add_argument("--maf-min", type=float, default=0.0, help="only variants with MAF above this")
    ap.add_argument("--chr", default="all")
    a = ap.parse_args(argv)
    ph = pd.read_csv(a.pheno)
    names = [c for c in ph.columns if c != "IID"]
    Y = ph[names].to_numpy(dtype=float)
    Y = Y - Y.mean(0)
    os.makedirs(os.path.dirname(os.path.abspath(a.out)), exist_ok=True)
    pairs = scan(a.bgen, a.bed, Y, a.maf_min, a.chr)
    for k, name in enumerate(names):
        pd.DataFrame({"id1": [x[0] for x in pairs], "id2": [x[1] for x in pairs],
                      "p": [x[2][k] for x in pairs]}).to_csv(f"{a.out}.{name}.tsv", sep="\t", index=False,
                                                              float_format="%.6g")
    print(f"{len(pairs)} pairs, {len(names)} phenotypes -> {a.out}.<phenotype>.tsv")
    return len(pairs)


if __name__ == "__main__":
    main()
