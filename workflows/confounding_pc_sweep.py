#!/usr/bin/env python
"""How many PCs, and computed how, remove a phemulator confounder? (follow-up to validate_confounding.py)

Re-analyses the null phenotypes of one validate_confounding.py run with PLINK 2 PCs computed on LD-pruned
variants and on all variants with MAF >= 0.01 (like the variants the confounder is built from), using 5-50
PCs.

    python workflows/confounding_pc_sweep.py --pfile data/1000g/chr22_unphased \\
        --run workflows/results/confounding_1000g --h2-confound 0.3
"""
import argparse
import os
import shutil
import subprocess
import sys
from statistics import NormalDist

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))


def plink2():
    exe = shutil.which("plink2") or os.path.join(HERE, ".env", "plink2", "bin", "plink2")
    if not os.path.exists(exe):
        sys.exit("plink2 not found (see workflows/README.md)")
    return exe


def run(cmd):
    subprocess.run(cmd, check=True, capture_output=True)


def lambda_gc(p):
    return NormalDist().inv_cdf(1 - np.median(p) / 2) ** 2 / 0.45493642311957283


def r2(y, X):
    X = np.c_[np.ones(len(X)), X]
    b = np.linalg.lstsq(X, y, rcond=None)[0]
    return 1 - ((y - X @ b) ** 2).sum() / ((y - y.mean()) ** 2).sum()


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--pfile", required=True)
    ap.add_argument("--run", required=True, help="output directory of validate_confounding.py")
    ap.add_argument("--h2-confound", default="0.3")
    ap.add_argument("--ks", type=int, nargs="+", default=[5, 10, 20, 50])
    a = ap.parse_args()
    raw = os.path.join(a.run, "raw")
    work = os.path.join(raw, "sweep")
    os.makedirs(work, exist_ok=True)
    pcs = {"ld_pruned": ["--extract", os.path.join(raw, "prune.prune.in")],
           "all_maf>=0.01": ["--maf", "0.01"]}
    null = os.path.join(raw, f"conf_{a.h2_confound}.null.pheno")
    ph = pd.read_csv(os.path.join(raw, f"conf_{a.h2_confound}.pcs.txt"), sep="\t").set_index("#IID")
    rows = []
    for tag, flt in pcs.items():
        base = os.path.join(work, tag.replace(">=", "ge"))
        run([plink2(), "--pfile", a.pfile, *flt, "--pca", str(max(a.ks)), "--out", base])
        eig = pd.read_csv(base + ".eigenvec", sep="\t").set_index("#IID").reindex(ph.index)
        for k in a.ks:
            out = f"{base}_g{k}"
            run([plink2(), "--pfile", a.pfile, "--pheno", null, "--glm", "hide-covar", "--covar",
                 base + ".eigenvec", "--covar-name", f"PC1-PC{k}", "--out", out, "--threads", "4"])
            files = [f for f in os.listdir(work) if f.startswith(os.path.basename(out) + ".")
                     and f.endswith(".glm.linear")]
            p = np.concatenate([pd.read_csv(os.path.join(work, f), sep="\t")["P"].dropna().to_numpy()
                                for f in files])
            for f in files:
                os.remove(os.path.join(work, f))
            span = [r2(ph.iloc[:, j].to_numpy(), eig.iloc[:, :k].to_numpy()) for j in range(ph.shape[1])]
            rows.append({"pcs_from": tag, "n_pcs": k, "lambda_GC": lambda_gc(p),
                         "null_p<0.05": (p < 0.05).mean(),
                         **{f"R2_of_phemulator_PC{j + 1}": s for j, s in enumerate(span)}})
            print(rows[-1], flush=True)
    res = pd.DataFrame(rows)
    res.to_csv(os.path.join(a.run, "pc_sweep.tsv"), sep="\t", index=False, float_format="%.4g")
    print(res.to_string(index=False, float_format=lambda x: f"{x:.3f}"))


if __name__ == "__main__":
    main()
