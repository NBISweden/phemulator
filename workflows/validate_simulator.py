#!/usr/bin/env python
"""Validation of phemulator: does it introduce what it says it introduces?

For every scenario (causal-variant mix x target h2) the script

1. runs phemulator (Python API, fixed seed) to simulate ``--n-sim`` phenotypes on a
   cohort of genotypes (by default a synthetic cohort with LD blocks; pass
   ``--bgen``/``--bed`` to use real data),
2. tests every variant for association with every phenotype (marginal linear
   regression, normal approximation of the p-value),
3. summarises, per scenario and variant class (rare/common):
   * **calibration**: realised R^2 of the introduced genetic value against the target h2;
   * **effect recovery**: ``effect_ratio`` = sum of joint-model estimates of the causal
     effects over the sum of the introduced ``eff_scaled`` (1 = unbiased);
   * **power**: fraction of causal variants whose own p-value passes the Bonferroni
     threshold, and fraction of replicates in which the best hit in the region is causal
     or in LD with a causal variant (|r| >= 0.5);
   * **type I error** under the null (phenotype permuted within replicate): rejection
     rate at p < 0.05 / 0.01 / 0.001 and genomic-inflation factor lambda_GC.

Everything is seeded, so the tables are reproducible byte-for-byte.

    python workflows/validate_simulator.py --outdir workflows/results
    python workflows/validate_simulator.py --bgen X.bgen --bed X.bed --chr all
"""
import argparse
import math
import os
import sys
from statistics import NormalDist

import numpy as np
import pandas as pd

ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
sys.path.insert(0, os.path.join(ROOT, "examples"))
sys.path.insert(0, os.path.join(ROOT, "src"))

import toy_data  # noqa: E402  (BGEN writer)
from phemulator import cli  # noqa: E402
from phemulator.settings import Settings  # noqa: E402
from phemulator.simulate import fix_gt, variant_position  # noqa: E402

SCENARIOS = {            # name: (num_rare, num_common)
    "mixed": (1, 2),
    "rare_only": (2, 0),
    "common_only": (0, 3),
}
H2_GRID = (0.02, 0.05, 0.10)
LD_R = 0.5               # |r| at or above which a variant counts as "tagging" a causal one


# --------------------------------------------------------------------------- cohort
def make_cohort(outdir, n=2000, n_blocks=60, block_size=10, rho=0.5, seed=7):
    """Synthetic haplotypes with LD blocks; returns paths of the BGEN and BED files.

    Within a block, an allele is carried when a latent Gaussian (a shared block factor
    with weight ``rho`` plus independent noise) exceeds the quantile that gives the
    variant's frequency. ~30% of variants are rare (MAF 0.005-0.05).
    """
    rng = np.random.default_rng(seed)
    inv = NormalDist().inv_cdf
    variants, bed = [], []
    for b in range(n_blocks):
        shared = rng.standard_normal((2 * n, 1))
        start = 10000 * (b + 1)
        for j in range(block_size):
            if rng.random() < 0.3:
                maf = float(np.exp(rng.uniform(np.log(0.005), np.log(0.05))))
            else:
                maf = float(rng.uniform(0.05, 0.5))
            z = math.sqrt(rho) * shared[:, 0] + math.sqrt(1 - rho) * rng.standard_normal(2 * n)
            hap = (z > inv(1 - maf)).astype(float)
            dose = hap[:n] + hap[n:]
            variants.append({"rsid": f"b{b:02d}_v{j}", "chrom": "1", "pos": start + 100 * j,
                             "a1": "A", "a2": "G", "dosage": dose})
        bed.append(("1", start, start + 100 * block_size, f"BLOCK_{b:02d}"))
    os.makedirs(outdir, exist_ok=True)
    bgen = os.path.join(outdir, "cohort.bgen")
    toy_data.write_bgen(bgen, [f"ind{i:04d}" for i in range(n)], variants)
    bed_path = os.path.join(outdir, "cohort.bed")
    with open(bed_path, "w") as fh:
        fh.writelines("\t".join(map(str, r)) + "\n" for r in bed)
    return bgen, bed_path


def load_genotypes(bgen_path, chrom="all"):
    """Genotypes as a (variants x samples) int8 matrix of 0/1/2, oriented as phemulator sees
    them (after ``fix_gt``), plus variant names, chromosomes, positions and sample ids."""
    from pybgen import PyBGEN
    names, chroms, pos, rows = [], [], [], []
    with PyBGEN(bgen_path) as bgen:
        samples = list(bgen.samples)
        it = (bgen.iter_variants() if chrom == "all"
              else bgen.iter_variants_in_region(str(chrom), 0, 10 ** 10))
        for info, gt in it:
            names.append(info.name)
            chroms.append(str(info.chrom))
            pos.append(variant_position(info))
            rows.append(fix_gt(gt).astype(np.int8))
    return np.array(rows), names, np.array(chroms), np.array(pos, dtype=float), samples


def make_windows(chroms, pos, width, path):
    """BED file tiling every chromosome with windows of ``width`` bp (only windows that
    contain variants); used when real data come without a regions file."""
    rows = []
    for c in dict.fromkeys(chroms):
        p = pos[chroms == c]
        p = p[~np.isnan(p)]
        for start in range(int(p.min()) // width * width, int(p.max()) + 1, width):
            if ((p >= start) & (p < start + width)).sum() >= 3:
                rows.append((c, start, start + width, f"{c}_{start}"))
    with open(path, "w") as fh:
        fh.writelines("\t".join(map(str, r)) + "\n" for r in rows)
    return path


# --------------------------------------------------------------------------- stats
def marginal_scan(G, Y):
    """Two-sided p-values of the marginal slope of every column of ``Y`` on every row of
    ``G`` (variants x samples). Returns (beta, p) of shape variants x replicates."""
    n = G.shape[1]
    Gc = G - G.mean(1, keepdims=True)
    Yc = Y - Y.mean(0, keepdims=True)
    sxx = (Gc ** 2).sum(1)[:, None]
    sxy = Gc @ Yc
    syy = (Yc ** 2).sum(0)[None, :]
    ok = sxx > 0
    beta = np.where(ok, sxy / np.where(ok, sxx, 1), 0.0)
    rss = np.maximum(syy - beta * sxy, 1e-12)
    t = beta / np.sqrt(rss / (n - 2) / np.where(ok, sxx, 1))
    p = np.where(ok, np.vectorize(math.erfc)(np.abs(t) / math.sqrt(2)), 1.0)
    return beta, p


def lambda_gc(p):
    chi = np.array([NormalDist().inv_cdf(1 - x / 2) ** 2 for x in np.clip(p, 1e-300, 1)])
    return float(np.median(chi) / 0.45493642311957283)


def max_abs_r(geno, i, idx):
    """Largest |r| between variant ``i`` and the variants ``idx`` (computed on demand, so that
    memory stays linear in the number of variants)."""
    r = np.corrcoef(np.vstack([geno[i], geno[idx]]).astype(np.float64))[0, 1:]
    return float(np.max(np.abs(r)))


def bonferroni(m, alpha=0.05):
    return alpha / m


# --------------------------------------------------------------------------- one scenario
def run_scenario(name, h2, num_rare, num_common, geno, names, chroms, pos, bgen, bed, args, seed):
    index = {v: i for i, v in enumerate(names)}
    S = Settings(bgen_file_path=bgen, bed_regions_path=bed, my_chr=args.chr, h2=h2,
                 num_rare=num_rare, num_common=num_common, num_sim=args.n_sim, seed=seed,
                 out=os.path.join(args.outdir, "raw"),
                 name=f"{name}_h2_{h2:g}")
    json_path, csv_path = cli.run(S)
    import json
    sims = json.load(open(json_path))["simulations"]
    Y = pd.read_csv(csv_path).drop(columns="IID").to_numpy()

    beta, p = marginal_scan(geno, Y)
    m = geno.shape[0]
    alpha = bonferroni(m)

    rng = np.random.default_rng(seed + 1)
    Yperm = np.column_stack([rng.permutation(Y[:, k]) for k in range(Y.shape[1])])
    _, pnull = marginal_scan(geno, Yperm)

    rows = []
    realised = []
    for k, sim in enumerate(sims):
        v = pd.DataFrame(sim["variants"])
        idx = [index[x] for x in v["variant_name"]]
        X = np.column_stack([np.ones(geno.shape[1])] + [geno[i] for i in idx])
        coef = np.linalg.lstsq(X, Y[:, k], rcond=None)[0][1:]
        gval = X[:, 1:] @ v["eff_scaled"].to_numpy()
        realised.append(np.corrcoef(gval, Y[:, k])[0, 1] ** 2)
        reg = sim["region"]
        region = np.where((chroms == str(reg["chromosome"])) & (pos >= reg["start"])
                          & (pos <= reg["stop"]))[0]
        best = region[int(np.argmin(p[region, k]))]
        locus_hit = (p[best, k] < alpha) and (best in idx or
                                              max_abs_r(geno, best, idx) >= LD_R)
        for i, typ, c, t in zip(idx, v["type"], coef, v["eff_scaled"]):
            rows.append({"type": typ, "own_hit": p[i, k] < alpha, "locus_hit": locus_hit,
                         "est": c, "true": t})
    per_variant = pd.DataFrame(rows)

    out = []
    for typ, grp in per_variant.groupby("type"):
        out.append({"scenario": name, "h2": h2, "class": typ, "n_causal": len(grp),
                    "power_variant": grp["own_hit"].mean(), "power_locus": grp["locus_hit"].mean(),
                    "effect_ratio": grp["est"].sum() / grp["true"].sum()})
    summary = pd.DataFrame(out)
    summary["realised_R2_mean"] = float(np.mean(realised))
    summary["null_p<0.05"] = float((pnull < 0.05).mean())
    summary["null_p<0.01"] = float((pnull < 0.01).mean())
    summary["null_p<0.001"] = float((pnull < 0.001).mean())
    summary["null_lambda_GC"] = lambda_gc(pnull.ravel()[: min(pnull.size, 200000)])
    return summary


# --------------------------------------------------------------------------- main
def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--bgen", help="BGEN file (default: a synthetic cohort is generated)")
    ap.add_argument("--bed", help="BED regions for --bgen (default: tile the data in windows)")
    ap.add_argument("--window-mb", type=float, default=1.0,
                    help="window size in Mb when --bed is not given")
    ap.add_argument("--chr", default="all", help="chromosome (default: all)")
    ap.add_argument("--n-sim", type=int, default=200, help="phenotypes per scenario")
    ap.add_argument("--seed", type=int, default=2024)
    ap.add_argument("--n-samples", type=int, default=2000, help="synthetic cohort size")
    ap.add_argument("--outdir", default=os.path.join(ROOT, "workflows", "results"))
    args = ap.parse_args(argv)
    os.makedirs(args.outdir, exist_ok=True)

    if args.bgen:
        bgen, bed = args.bgen, args.bed
    else:
        bgen, bed = make_cohort(os.path.join(args.outdir, "cohort"), n=args.n_samples)
    geno, names, chroms, pos, samples = load_genotypes(bgen, args.chr)
    if not bed:
        bed = make_windows(chroms, pos, int(args.window_mb * 1e6),
                           os.path.join(args.outdir, "windows.bed"))
    geno = geno.astype(np.float32)
    print(f"Cohort: {geno.shape[1]} samples, {geno.shape[0]} variants")

    tables = []
    for si, (name, (nr, nc)) in enumerate(SCENARIOS.items()):
        for hi, h2 in enumerate(H2_GRID):
            tables.append(run_scenario(name, h2, nr, nc, geno, names, chroms, pos, bgen, bed, args,
                                       seed=args.seed + 100 * si + hi))
    table = pd.concat(tables, ignore_index=True)
    path = os.path.join(args.outdir, "validation_summary.tsv")
    table.round(4).to_csv(path, sep="\t", index=False)
    with pd.option_context("display.width", 200, "display.max_columns", 30):
        print(table.round(3).to_string(index=False))
    print("Wrote", path)


if __name__ == "__main__":
    main()
