#!/usr/bin/env python
"""Validation of the relatedness option: what an unadjusted analysis does under a kinship background,
and whether a mixed model recovers calibration.

The red deer cohort (3,045 individuals) is used with a genomic relationship matrix computed from its
genotypes. For each setting phemulator simulates phenotypes with ``--kinship_file`` and
``--h2_background`` (causal variants explaining h2 = 0.02, a polygenic background explaining
``h2_background``) together with ``--n_null`` null phenotypes (background and noise only), and every
phenotype is analysed on all variants in two ways:

* ``naive``: marginal linear regression (what PLINK 2 ``--glm`` without covariates does);
* ``lmm``: a mixed model with the same relationship matrix (EMMAX-style: the variance ratio is
  estimated per phenotype by REML, then every variant is tested by generalised least squares).

Reported per setting and analysis: genomic inflation lambda_GC and the rejection rate at P < 0.05
on the null phenotypes, the family-wise error rate at Bonferroni over all variants, and on the
phenotypes with introduced effects the power for the causal variant and the false-discovery proportion
(significant variants outside the causal window). With no background (``h2_background`` = 0, null
phenotypes by permutation) both analyses should be calibrated; with a background only the mixed
model should.

    python workflows/validate_kinship.py --bgen data/Rum_recoded_repos.bgen \\
        --bed workflows/results/tool_comparison/windows.bed --outdir workflows/results/kinship_deer
"""
import argparse
import json
import math
import os
import sys

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, "..", "src"))
from statistics import NormalDist  # noqa: E402

from validate_simulator import load_genotypes, marginal_scan  # noqa: E402

from phemulator.cli import run  # noqa: E402
from phemulator.settings import Settings  # noqa: E402


def grm(G, min_maf=0.01):
    """GCTA-style genomic relationship matrix from a (variants x samples) 0/1/2 matrix."""
    p = G.mean(1) / 2.0
    keep = (np.minimum(p, 1 - p) >= min_maf)
    Z = (G[keep] - 2 * p[keep, None]) / np.sqrt(2 * p[keep] * (1 - p[keep]))[:, None]
    return (Z.T @ Z) / keep.sum()


def golden(f, lo, hi, tol=1e-4):
    """Minimum of a unimodal function on [lo, hi] (golden-section search)."""
    g = (math.sqrt(5) - 1) / 2
    a, b = lo, hi
    c, d = b - g * (b - a), a + g * (b - a)
    fc, fd = f(c), f(d)
    while b - a > tol:
        if fc < fd:
            b, d, fd = d, c, fc
            c = b - g * (b - a)
            fc = f(c)
        else:
            a, c, fc = c, d, fd
            d = a + g * (b - a)
            fd = f(d)
    return (a + b) / 2


class MixedModel:
    """Per-phenotype REML variance ratio, then GLS tests of every variant (intercept fitted)."""

    def __init__(self, K, G):
        w, U = np.linalg.eigh(K / np.mean(np.diag(K)))
        self.w = np.clip(w, 0, None)
        self.U = U
        Gc = (G - G.mean(1, keepdims=True)).T.astype(np.float64)         # samples x variants
        self.Gr = (U.T @ Gc).astype(np.float32)
        self.G2 = self.Gr ** 2
        self.one = U.T @ np.ones(len(w))
        self.n = len(w)

    def _reml(self, y):
        def nll(h):
            d = h * self.w + (1 - h)
            mu = np.sum(self.one * y / d) / np.sum(self.one ** 2 / d)
            r = y - mu * self.one
            s2 = np.sum(r ** 2 / d) / (self.n - 1)
            return 0.5 * (np.sum(np.log(d)) + (self.n - 1) * np.log(s2) + np.log(np.sum(self.one ** 2 / d)))
        return golden(nll, 0.0, 0.99)

    def scan(self, Y):
        """P values (variants x phenotypes) and estimated h2 for each column of ``Y``."""
        P, hs = [], []
        for k in range(Y.shape[1]):
            y = self.U.T @ (Y[:, k] - Y[:, k].mean())
            h = self._reml(y)
            hs.append(h)
            wgt = 1.0 / (h * self.w + (1 - h))
            s11 = np.sum(self.one ** 2 * wgt)
            s1y = np.sum(self.one * y * wgt)
            syy = np.sum(y ** 2 * wgt)
            sgg = (wgt.astype(np.float32) @ self.G2).astype(float)
            sg1 = (self.one * wgt).astype(np.float32) @ self.Gr
            sgy = (y * wgt).astype(np.float32) @ self.Gr
            sg1, sgy = sg1.astype(float), sgy.astype(float)
            sgg_c = sgg - sg1 ** 2 / s11
            sgy_c = sgy - sg1 * s1y / s11
            syy_c = syy - s1y ** 2 / s11
            ok = sgg_c > 1e-9
            beta = np.where(ok, sgy_c / np.where(ok, sgg_c, 1), 0)
            rss = np.maximum(syy_c - beta * sgy_c, 1e-12)
            chi = beta ** 2 * np.where(ok, sgg_c, 1) / (rss / (self.n - 2))      # = t^2, normal approximation
            P.append(np.where(ok, np.vectorize(math.erfc)(np.sqrt(chi / 2)), 1.0))
        return np.array(P).T, np.array(hs)


def lambda_gc(p):
    """Genomic inflation factor from the median P value."""
    med = float(np.clip(np.median(p), 1e-300, 1 - 1e-12))
    return NormalDist().inv_cdf(1 - med / 2) ** 2 / 0.45493642311957283


def summarise(P_null, P_real, truth, names, chroms, pos, m_alpha=0.05):
    """Calibration on the null phenotypes, power and FDP on the introduced ones."""
    m = P_null.shape[0]
    thr = m_alpha / m
    out = {"lambda_gc": float(np.median([lambda_gc(P_null[:, k]) for k in range(P_null.shape[1])])),
           "type_I_p005": float((P_null < 0.05).mean()),
           "fwer_bonferroni": float((P_null < thr).any(axis=0).mean())}
    idx = {n: i for i, n in enumerate(names)}
    hit, fdp = [], []
    for k, sim in enumerate(truth["simulations"]):
        reg = sim["region"]
        inside = (chroms == str(reg["chromosome"])) & (pos >= reg["start"]) & (pos < reg["stop"])
        sig = P_real[:, k] < thr
        hit.extend(bool(P_real[idx[v["variant_name"]], k] < thr) for v in sim["variants"])
        if sig.any():
            fdp.append(float((sig & ~inside).sum() / sig.sum()))
    out["power_variant"] = float(np.mean(hit))
    out["false_discovery_proportion"] = float(np.nanmean(fdp)) if fdp else float("nan")
    return out


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--bgen", required=True)
    ap.add_argument("--bed", required=True)
    ap.add_argument("--chr", default="1", help="chromosome the causal windows are on")
    ap.add_argument("--n-chr", type=int, default=34, help="use autosomes 1..N for the analysis")
    ap.add_argument("--n-sim", type=int, default=100)
    ap.add_argument("--h2", type=float, default=0.02)
    ap.add_argument("--backgrounds", default="0.2,0.5", help="background heritabilities (> 0)")
    ap.add_argument("--sources", default="matrix,variants",
                    help="how the background is generated: matrix (--kinship_file) and/or variants "
                         "(--background_variants)")
    ap.add_argument("--background-variants", type=int, default=20000)
    ap.add_argument("--outdir", default="workflows/results/kinship_deer")
    ap.add_argument("--seed", type=int, default=11)
    a = ap.parse_args(argv)
    os.makedirs(os.path.join(a.outdir, "raw"), exist_ok=True)
    parts = [q for q in (load_genotypes(a.bgen, str(c)) for c in range(1, a.n_chr + 1))
             if len(q[1])]                                              # autosomes (diploid)
    G = np.vstack([q[0] for q in parts])
    names = sum((q[1] for q in parts), [])
    chroms = np.concatenate([q[2] for q in parts])
    pos = np.concatenate([q[3] for q in parts])
    samples = parts[0][4]
    print(f"{G.shape[1]} individuals, {G.shape[0]} variants")
    K = grm(G.astype(np.float32))
    kin = os.path.join(a.outdir, "raw", "deer.rel")
    np.savetxt(kin, K, fmt="%.6g", delimiter="\t")
    pd.DataFrame({"#IID": samples}).to_csv(kin + ".id", sep="\t", index=False)
    mm = MixedModel(K, G)
    Gf = G.astype(np.float64)
    data = {}
    scenarios = [(0.0, "none")] + [(hb, src) for src in a.sources.split(",")
                                    for hb in (float(x) for x in a.backgrounds.split(",")) if hb > 0]
    autosomes = ",".join(sorted(set(chroms), key=int))
    for si, (hb, src) in enumerate(scenarios):
        name = f"background_{src}_{hb:g}"
        S = Settings(bgen_file_path=a.bgen, bed_regions_path=a.bed, my_chr=a.chr, num_rare=2,
                     num_common=0, h2=a.h2, num_sim=a.n_sim, n_null=a.n_sim, seed=a.seed + si,
                     out=os.path.join(a.outdir, "raw", name), name=name, h2_background=hb,
                     kinship_file=kin if src == "matrix" and hb > 0 else "",
                     background_variants=a.background_variants if src == "variants" and hb > 0 else 0,
                     background_chr=autosomes)
        json_path, csv_path = run(S)
        data[(hb, src)] = (json.load(open(json_path)),
                           pd.read_csv(csv_path).drop(columns="IID").to_numpy(),
                           pd.read_csv(csv_path.replace(".csv", ".null.csv")).drop(columns="IID").to_numpy())

    # leave-one-chromosome-out: the matrix used to test a chromosome is built without it
    keep = np.minimum(G.mean(1) / 2, 1 - G.mean(1) / 2) >= 0.01
    pall = G.mean(1) / 2
    sd = np.sqrt(np.maximum(2 * pall * (1 - pall), 1e-12))
    Z = ((G - 2 * pall[:, None]) / sd[:, None]).astype(np.float32)
    Z[~keep] = 0
    S_all = Z.T @ Z
    loco = {key: {"null": np.ones((len(names), a.n_sim)), "real": np.ones((len(names), a.n_sim)),
                 "h": []} for key in data}
    for c in sorted(set(chroms), key=lambda x: int(x)):
        idx = chroms == c
        Zc = Z[idx]
        K_loco = (S_all - Zc.T @ Zc) / (keep.sum() - keep[idx].sum())
        mc = MixedModel(K_loco.astype(np.float64), G[idx])
        for key, (_, Y, N) in data.items():
            loco[key]["null"][idx], hn = mc.scan(N)
            loco[key]["real"][idx], _ = mc.scan(Y)
            loco[key]["h"].append(hn.mean())
        print(f"LOCO chromosome {c} done", flush=True)

    rows = []
    for (hb, src), (truth, Y, N) in data.items():
        Pn_all, hn_all = mm.scan(N)
        Pr_all, _ = mm.scan(Y)
        analyses = [("marginal", marginal_scan(Gf, N)[1], marginal_scan(Gf, Y)[1], None),
                    ("mixed, matrix from all chromosomes", Pn_all, Pr_all, float(hn_all.mean())),
                    ("mixed, leave-one-chromosome-out", loco[(hb, src)]["null"], loco[(hb, src)]["real"],
                     float(np.mean(loco[(hb, src)]["h"])))]
        for label, Pn, Pr, hmean in analyses:
            res = summarise(Pn, Pr, truth, names, chroms, pos)
            res.update({"background_source": src, "h2_background": hb, "analysis": label, "n_sim": a.n_sim,
                        "n_variants": len(names), "mean_h2_estimate_null": hmean})
            rows.append(res)
            print({k: (round(v, 4) if isinstance(v, float) else v) for k, v in res.items()})
    table = pd.DataFrame(rows)[["background_source", "h2_background", "analysis", "n_sim",
                                "n_variants", "lambda_gc", "type_I_p005", "fwer_bonferroni", "power_variant",
                                "false_discovery_proportion", "mean_h2_estimate_null"]]
    table.to_csv(os.path.join(a.outdir, "kinship_validation.tsv"), sep="\t", index=False,
                 float_format="%.4g")
    print(table.to_string(index=False))
    return table


if __name__ == "__main__":
    main()
