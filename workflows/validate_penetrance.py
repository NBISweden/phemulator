#!/usr/bin/env python
"""Validation of the binary-trait mode: does the reported penetrance match the liability model?

With ``--h2`` and ``--prevalence`` the trait is a liability threshold model. For a single causal
variant the genetic value is a deterministic function of the genotype, so the penetrance of each
genotype class has a closed form:

    liability  y = v_g + e,   v_g = sign(beta) * sqrt(h2) * (g - mean(g)) / sd(g),  e ~ N(0, 1 - h2)
    case       y > T,         T = Phi^-1(1 - K)   (K = prevalence)
    penetrance P(case | g) = 1 - Phi((T - v_g) / sqrt(1 - h2))

The script simulates ``--n-sim`` binary phenotypes per setting on a synthetic cohort, each with one
common causal variant, and compares the penetrance and carrier odds ratio that phemulator writes
to the JSON (``penetrance_g0/1/2``, ``odds_ratio_carrier``) with the closed form. Realised values
are pooled over replicates, weighted by genotype-class size.

    python workflows/validate_penetrance.py --outdir workflows/results
"""
import argparse
import json
import os
import sys
from statistics import NormalDist

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from validate_simulator import ROOT, Settings, cli, load_genotypes, make_cohort  # noqa: E402

GRID = [(0.05, 0.10), (0.20, 0.10), (0.20, 0.30)]    # (h2, prevalence)
ND = NormalDist()


def analytic(gt, beta, h2, K):
    """Closed-form penetrance for genotype classes 0, 1, 2 and the carrier odds ratio."""
    v = np.sign(beta) * np.sqrt(h2) * (np.arange(3) - gt.mean()) / gt.std()
    T = ND.inv_cdf(1 - K)
    pen = np.array([1 - ND.cdf((T - x) / np.sqrt(1 - h2)) for x in v])
    n = np.array([(gt == k).sum() for k in range(3)], dtype=float)
    car = (pen[1:] * n[1:]).sum() / n[1:].sum()
    return pen, car / (1 - car) / (pen[0] / (1 - pen[0]))


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--n-sim", type=int, default=300)
    ap.add_argument("--n-samples", type=int, default=5000)
    ap.add_argument("--seed", type=int, default=2024)
    ap.add_argument("--outdir", default=os.path.join(ROOT, "workflows", "results"))
    args = ap.parse_args(argv)
    os.makedirs(args.outdir, exist_ok=True)

    bgen, bed = make_cohort(os.path.join(args.outdir, "cohort_penetrance"), n=args.n_samples)
    geno, names, *_ = load_genotypes(bgen)
    index = {v: i for i, v in enumerate(names)}

    rows = []
    for si, (h2, K) in enumerate(GRID):
        S = Settings(bgen_file_path=bgen, bed_regions_path=bed, my_chr="all", h2=h2, prevalence=K,
                     num_rare=0, num_common=1, num_sim=args.n_sim, seed=args.seed + si,
                     out=os.path.join(args.outdir, "raw"), name=f"penetrance_h2_{h2:g}_K_{K:g}")
        json_path, _ = cli.run(S)
        sims = json.load(open(json_path))["simulations"]
        obs_cases, exp_cases, tot = np.zeros(3), np.zeros(3), np.zeros(3)
        or_obs, or_exp = [], []
        for sim in sims:
            v = sim["variants"][0]
            gt = geno[index[v["variant_name"]]].astype(float)
            pen, odds = analytic(gt, v["eff"], h2, K)
            for k in range(3):
                n = v[f"n_g{k}"]
                if n and v[f"penetrance_g{k}"] is not None:
                    obs_cases[k] += n * v[f"penetrance_g{k}"]
                    exp_cases[k] += n * pen[k]
                    tot[k] += n
            if v["odds_ratio_carrier"] is not None:
                or_obs.append(v["odds_ratio_carrier"])
                or_exp.append(odds)
        for k in range(3):
            if tot[k]:
                rows.append({"h2": h2, "prevalence": K, "quantity": f"penetrance_g{k}",
                             "observed": obs_cases[k] / tot[k], "expected": exp_cases[k] / tot[k],
                             "n_individuals": int(tot[k])})
        rows.append({"h2": h2, "prevalence": K, "quantity": "odds_ratio_carrier (median)",
                     "observed": float(np.median(or_obs)), "expected": float(np.median(or_exp)),
                     "n_individuals": len(or_obs)})
    table = pd.DataFrame(rows)
    table["abs_diff"] = (table.observed - table.expected).abs()
    path = os.path.join(args.outdir, "penetrance_validation.tsv")
    table.round(4).to_csv(path, sep="\t", index=False)
    with pd.option_context("display.width", 200):
        print(table.round(4).to_string(index=False))
    print("Wrote", path)


if __name__ == "__main__":
    main()
