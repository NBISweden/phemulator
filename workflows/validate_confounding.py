#!/usr/bin/env python
"""Confounding by population structure, and what removes it (1000 Genomes, PLINK 2).

phemulator adds a confounder that follows the top principal components of the genotypes
(``--h2_confound`` with ``--confound_pcs``). The 1000 Genomes cohort (2,504 individuals from five
continental groups) has strong structure: the first two PCs separate the groups. For every confounder
strength the same real phenotypes (introduced rare causal variants) and null phenotypes (confounder
and noise, no causal variants) are analysed with PLINK 2 ``--glm`` in five ways:

* ``unadjusted``: no covariates;
* ``oracle``: the PCs phemulator used (guaranteed to remove the confounder, since it lies in their
  span; a positive control, not a result);
* ``plink_pcs``: PCs computed independently by ``plink2 --pca`` on LD-pruned common variants of the
  analysis data (the realistic case);
* ``plink_pcs10``: the same with ten PCs;
* ``under``: only the first two of the confounder's PCs, when it was built from more.

Reported per setting and analysis: the genomic-inflation factor and the rejection rate at P < 0.05 on
the null phenotypes, the family-wise error rate at Bonferroni over all variants, and the power for the
causal variants at Bonferroni and at the permutation-calibrated family-wise level.

    python workflows/validate_confounding.py --bgen data/1000g/chr22.bgen \\
        --pfile data/1000g/chr22_unphased --bed workflows/results/1000g_chr22/windows.bed \\
        --panel integrated_call_samples_v3.20130502.ALL.panel --outdir workflows/results/confounding_1000g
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
sys.path.insert(0, os.path.join(HERE, "..", "src"))
from phemulator.cli import run  # noqa: E402
from phemulator.score import read_truth, read_variant_results, score  # noqa: E402
from phemulator.settings import Settings  # noqa: E402


def plink2():
    exe = shutil.which("plink2") or os.path.join(HERE, ".env", "plink2", "bin", "plink2")
    if not os.path.exists(exe):
        sys.exit("plink2 not found (see workflows/README.md)")
    return exe


def glm(pfile, pheno, out, covar=None, names=None):
    """PLINK 2 linear regression of every phenotype column, optionally adjusted for covariates."""
    cmd = [plink2(), "--pfile", pfile, "--pheno", pheno, "--out", out, "--threads", "4"]
    if covar:
        cmd += ["--glm", "hide-covar", "--covar", covar] + (["--covar-name", names] if names else [])
    else:
        cmd += ["--glm", "allow-no-covars"]
    subprocess.run(cmd, check=True, capture_output=True)


def lambda_gc(p):
    med = float(np.median(p))
    return NormalDist().inv_cdf(1 - med / 2) ** 2 / 0.45493642311957283


def super_pop_separation(pcs_file, panel, k=4):
    """eta^2 of each PC against the continental group (the between-group share of its variance)."""
    pcs = pd.read_csv(pcs_file, sep="\t").set_index("#IID")
    lab = pd.read_csv(panel, sep="\t").set_index("sample")["super_pop"].reindex(pcs.index).to_numpy()
    out = []
    for j in range(min(k, pcs.shape[1])):
        x = pcs.iloc[:, j].to_numpy()
        between = sum((x[lab == g].mean() - x.mean()) ** 2 * (lab == g).sum() for g in set(lab))
        out.append(round(float(between / ((x - x.mean()) ** 2).sum()), 3))
    return out


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--bgen", required=True)
    ap.add_argument("--pfile", required=True, help="PLINK 2 prefix of the same genotypes (for plink2)")
    ap.add_argument("--bed", required=True)
    ap.add_argument("--panel", help="1000 Genomes sample panel (reports how well the PCs separate groups)")
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--chr", default="22")
    ap.add_argument("--h2", type=float, default=0.02)
    ap.add_argument("--h2-confound", type=float, nargs="+", default=[0.0, 0.1, 0.3])
    ap.add_argument("--pcs", type=int, default=5, help="PCs the confounder is built from")
    ap.add_argument("--ld-prune", type=float, default=0.0,
                    help="r^2 for LD-pruning the variants the confounder's PCs are computed from")
    ap.add_argument("--n-sim", type=int, default=100)
    ap.add_argument("--seed", type=int, default=1)
    a = ap.parse_args(argv)
    raw = os.path.join(a.outdir, "raw")
    os.makedirs(raw, exist_ok=True)

    # PCs computed independently by plink2 on LD-pruned common variants
    prune = os.path.join(raw, "prune")
    subprocess.run([plink2(), "--pfile", a.pfile, "--maf", "0.05", "--indep-pairwise", "50", "5", "0.2",
                    "--out", prune], check=True, capture_output=True)
    pca = os.path.join(raw, "plink_pca")
    subprocess.run([plink2(), "--pfile", a.pfile, "--extract", prune + ".prune.in", "--pca", "10",
                    "--out", pca], check=True, capture_output=True)
    eig = pca + ".eigenvec"
    n_pruned = sum(1 for _ in open(prune + ".prune.in"))

    rows = []
    for hc in a.h2_confound:
        name = f"conf_{hc:g}"
        S = Settings(bgen_file_path=a.bgen, bed_regions_path=a.bed, my_chr=a.chr, h2=a.h2, num_rare=2,
                     num_common=0, num_sim=a.n_sim, n_null=a.n_sim, seed=a.seed, out=raw, name=name,
                     **({"h2_confound": hc, "confound_pcs": a.pcs,
                                                  "confound_ld_prune": a.ld_prune} if hc > 0 else {}))
        json_path, csv_path = run(S)
        truth = read_truth(json_path)
        pheno, null = os.path.join(raw, name + ".pheno"), os.path.join(raw, name + ".null.pheno")
        pcs_file = os.path.join(raw, name + ".pcs.txt")
        analyses = {"unadjusted": (None, None), "plink_pcs": (eig, f"PC1-PC{a.pcs}"),
                    "plink_pcs10": (eig, "PC1-PC10")}
        if hc > 0:
            analyses["oracle"] = (pcs_file, None)
            analyses["under"] = (pcs_file, "PC1-PC2")
        for label, (cov, names) in analyses.items():
            base, base_null = os.path.join(raw, f"{name}_{label}"), os.path.join(raw, f"{name}_{label}_null")
            glm(a.pfile, pheno, base, cov, names)
            glm(a.pfile, null, base_null, cov, names)
            table = score(truth, base + ".{phenotype}.glm.linear", "plink2",
                          null=base_null + ".n_{index}.glm.linear").iloc[0]
            p_null = np.concatenate([read_variant_results(f"{base_null}.n_{i}.glm.linear")["p"].dropna()
                                     .to_numpy() for i in range(1, a.n_sim + 1)])
            rows.append({"h2_confound": hc, "analysis": label, "lambda_GC": lambda_gc(p_null),
                         "null_p<0.05": float((p_null < 0.05).mean()),
                         "fwer_bonferroni": table["fwer_bonferroni"],
                         "power_variant": table["power_variant"],
                         "power_calibrated": table["power_calibrated"],
                         "n_phenotypes": a.n_sim, "n_variants": int(table["n_variants_tested"])})
            print(rows[-1], flush=True)
    out = pd.DataFrame(rows)
    out.to_csv(os.path.join(a.outdir, "confounding_validation.tsv"), sep="\t", index=False,
               float_format="%.4g")
    if a.panel:
        sep = super_pop_separation(os.path.join(raw, f"conf_{a.h2_confound[-1]:g}.pcs.txt"), a.panel)
        print(f"between-group share (eta^2) of phemulator PC1-4 against continental group: {sep}")
    print(f"{n_pruned} LD-pruned variants used for plink2 --pca")
    print(out.to_string(index=False, float_format=lambda x: f"{x:.4g}"))
    return out


if __name__ == "__main__":
    main()
