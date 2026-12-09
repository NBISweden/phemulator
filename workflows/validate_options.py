#!/usr/bin/env python
"""Validation of the binary-trait, coding and variant-class options on real genotypes (red deer).

Each block simulates from the real genotypes and checks the output against what the option promises:

* ``mendelian``: carriers of any causal allele are cases with probability ``penetrance``, the others
  with ``phenocopy``. The realised case rates, pooled over phenotypes, are compared with the settings
  (z score against the binomial standard error).
* ``ascertainment``: ``n_cases`` and ``n_controls`` are sampled exactly, everyone else is NA.
* ``coding``: one common causal variant with a known effect, tiny noise. The mean phenotype difference
  between genotype classes is 1 and 1 (additive), 1 and 0 (dominant) or 0 and 1 (recessive) effect units.
* ``nonadditive``: an overdominant causal variant (coding ``0:1:0``) and a pure interaction between two
  common variants; the realised additive and epistatic shares of the genetic variance are compared with
  Hardy-Weinberg theory (real genotypes deviate a little: LD between the pair, departures from HWE).
* ``epistasis_detection``: a pure interaction between two common variants, found with a pairwise scan
  within the windows (``pair_scan.py``) and scored with ``phemulator score --pairs``; the marginal scan of
  the same phenotypes shows whether the interacting variants are visible one by one.
* ``classes``: with a synthetic annotation table (labels assigned to variants at random), every causal
  variant must carry its class's label, lie in its MAF range, and each class must get its ``num``.

    python workflows/validate_options.py --outdir workflows/results/options_deer
"""
import argparse
import json
import os
import sys

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.join(HERE, "..")
sys.path.insert(0, os.path.join(ROOT, "src"))
sys.path.insert(0, HERE)
from phemulator.cli import run  # noqa: E402
from phemulator.genotypes import open_genotypes  # noqa: E402
from phemulator.settings import Settings  # noqa: E402
from phemulator.simulate import fix_gt  # noqa: E402


def base_settings(args, name, **kw):
    return Settings(bgen_file_path=args.bgen, bed_regions_path=args.bed, my_chr="1",
                    out=os.path.join(args.outdir, "raw", name), name=name, seed=args.seed, **kw)


def phenotypes(paths):
    json_path, csv_path = paths
    return json.load(open(json_path)), pd.read_csv(csv_path)


def genotype_of(bgen, name):
    return fix_gt(bgen.get_variant(name)[0][1])


def z_binomial(k, n, p):
    return float((k - n * p) / np.sqrt(n * p * (1 - p)))


def mendelian(args, bgen):
    pen, pheno_copy = 0.6, 0.05
    S = base_settings(args, "mendelian", num_sim=args.n_sim, num_rare=2, num_common=1,
                      penetrance=pen, phenocopy=pheno_copy)
    truth, ph = phenotypes(run(S))
    k = {True: 0, False: 0}
    n = {True: 0, False: 0}
    for sim in truth["simulations"]:
        g = np.array([genotype_of(bgen, v["variant_name"]) for v in sim["variants"]])
        carrier = (g > 0).any(axis=0)
        y = ph[sim["phenotype"]].to_numpy()
        for c in (True, False):
            k[c] += int(y[carrier == c].sum())
            n[c] += int((carrier == c).sum())
    rows = []
    for c, p, lab in ((True, pen, "carriers"), (False, pheno_copy, "non-carriers")):
        rows.append({"block": "mendelian", "check": f"case rate, {lab}", "expected": p,
                     "observed": k[c] / n[c], "z": z_binomial(k[c], n[c], p), "n": n[c]})
    return rows


def ascertainment(args, bgen):
    nc, nn = 300, 600
    S = base_settings(args, "ascertainment", num_sim=args.n_sim, h2=0.2, prevalence=0.1,
                      n_cases=nc, n_controls=nn)
    truth, ph = phenotypes(run(S))
    ys = ph[[s["phenotype"] for s in truth["simulations"]]]
    cases, controls, na = (ys == 1).sum(), (ys == 0).sum(), ys.isna().sum()
    total = len(ys)
    return [{"block": "ascertainment", "check": "cases per phenotype (all equal)", "expected": nc,
             "observed": float(cases.mean()), "z": float(cases.max() - cases.min()), "n": len(cases)},
            {"block": "ascertainment", "check": "controls per phenotype (all equal)", "expected": nn,
             "observed": float(controls.mean()), "z": float(controls.max() - controls.min()),
             "n": len(cases)},
            {"block": "ascertainment", "check": "missing per phenotype", "expected": total - nc - nn,
             "observed": float(na.mean()), "z": float(na.max() - na.min()), "n": len(cases)}]


def coding(args, bgen):
    rows = []
    expect = {"additive": (1, 1), "dominant": (1, 0), "recessive": (0, 1)}
    for mode, (d01, d12) in expect.items():
        S = base_settings(args, f"coding_{mode}", num_sim=args.n_sim, err_mean=0.0, err_sd=0.01,
                          classes=[{"name": "c", "num": 1, "maf_min": 0.25, "eff_mean": 1.0,
                                    "eff_std_dev": 0.0, "coding": mode}])
        truth, ph = phenotypes(run(S))
        m = {0: [], 1: [], 2: []}
        for sim in truth["simulations"]:
            g = genotype_of(bgen, sim["variants"][0]["variant_name"])
            y = ph[sim["phenotype"]].to_numpy()
            if min((g == k).sum() for k in (0, 1, 2)) < 20:
                continue
            for k in (0, 1, 2):
                m[k].append(y[g == k].mean())
        m = {k: np.array(v) for k, v in m.items()}
        d_obs = (float(np.mean(m[1] - m[0])), float(np.mean(m[2] - m[1])))
        for lab, e, o in (("mean(g=1) - mean(g=0)", d01, d_obs[0]), ("mean(g=2) - mean(g=1)", d12, d_obs[1])):
            rows.append({"block": f"coding {mode}", "check": lab, "expected": e, "observed": o,
                         "z": o - e, "n": len(m[0])})
    return rows


def classes(args, bgen):
    ann = os.path.join(args.outdir, "annotation.tsv")
    rng = np.random.default_rng(args.seed)
    with open_genotypes(args.bgen) as b:
        # the scan covers chromosome 1
        infos = [v[0] for v in b.iter_variants_in_region("1", 0, 400_000_000)]
    labels = rng.choice(["lof", "missense", "synonymous"], size=len(infos), p=[0.1, 0.4, 0.5])
    pd.DataFrame({"variant_id": [i.name for i in infos], "class": labels}).to_csv(ann, sep="\t", index=False)
    by_label = dict(zip([i.name for i in infos], labels))
    spec = [{"name": "lof", "num": 1, "label": "lof", "maf_max": 0.05},
            {"name": "mis", "num": 2, "label": "missense", "maf_max": 0.05},
            {"name": "common", "num": 1, "maf_min": 0.05}]
    S = base_settings(args, "classes", num_sim=args.n_sim, h2=0.05, annotation_file=ann, classes=spec)
    truth, _ = phenotypes(run(S))
    want = {c["name"]: c for c in spec}
    ok_label = ok_maf = ok_count = ok_dist = total = 0
    for sim in truth["simulations"]:
        names = [v["variant_name"] for v in sim["variants"]]
        ok_dist += len(set(names)) == len(names)
        counts = pd.Series([v["type"] for v in sim["variants"]]).value_counts()
        ok_count += all(counts.get(c, 0) == want[c]["num"] for c in want)
        for v in sim["variants"]:
            c = want[v["type"]]
            total += 1
            ok_label += c.get("label") is None or by_label[v["variant_name"]] == c["label"]
            ok_maf += c.get("maf_min", 0) < v["maf"] <= c.get("maf_max", 0.5)
    n = len(truth["simulations"])
    return [{"block": "classes", "check": "variants with the class label", "expected": total,
             "observed": ok_label, "z": ok_label - total, "n": total},
            {"block": "classes", "check": "variants inside the class MAF range", "expected": total,
             "observed": ok_maf, "z": ok_maf - total, "n": total},
            {"block": "classes", "check": "phenotypes with the requested number per class", "expected": n,
             "observed": ok_count, "z": ok_count - n, "n": n},
            {"block": "classes", "check": "phenotypes with distinct causal variants", "expected": n,
             "observed": ok_dist, "z": ok_dist - n, "n": n}]


def nonadditive(args, bgen):
    """Overdominant coding and a pure interaction: realised variance shares against Hardy-Weinberg theory."""
    rows = []
    S = base_settings(args, "overdominant", num_sim=args.n_sim, h2=0.1,
                      classes=[{"name": "od", "num": 1, "maf_min": 0.25, "eff_mean": 1.0, "eff_std_dev": 0.0,
                                "coding": "0:1:0"}])
    truth, _ = phenotypes(run(S))
    obs, exp = [], []
    for sim in truth["simulations"]:
        p = sim["variants"][0]["maf"]
        q = 1 - p
        va, vd = 2 * p * q * (q - p) ** 2, (2 * p * q) ** 2       # genotypic values (0, 1, 0)
        exp.append(va / (va + vd))
        obs.append(sim["variance_partition"]["additive"])
    rows.append({"block": "overdominant 0:1:0", "check": "additive share of the genetic variance",
                 "expected": float(np.mean(exp)), "observed": float(np.mean(obs)),
                 "z": float(np.mean(np.array(obs) - np.array(exp))), "n": len(obs)})
    S = base_settings(args, "epistasis", num_sim=args.n_sim, h2=0.1,
                      classes=[{"name": "c", "num": 2, "maf_min": 0.25, "eff_mean": 0.0, "eff_std_dev": 0.0}],
                      epistasis=[{"num": 1, "eff_mean": 1.0, "eff_std_dev": 0.0}])
    truth, _ = phenotypes(run(S))
    obs, exp, tot, broken, r2 = [], [], [], [], []
    rng = np.random.default_rng(args.seed)
    for sim in truth["simulations"]:
        a, c = (genotype_of(bgen, v["variant_name"]) for v in sim["variants"])
        r2.append(np.corrcoef(a, c)[0, 1] ** 2)
        c = rng.permutation(c)                                  # the same pair with LD broken
        g = a * c
        X = np.column_stack([np.ones(len(a)), a, c, a == 1, c == 1]).astype(float)
        broken.append(1 - np.var(X @ np.linalg.lstsq(X, g, rcond=None)[0]) / np.var(g))
        (pa, pb) = (v["maf"] for v in sim["variants"])
        ma, mb, sa, sb = 2 * pa, 2 * pb, 2 * pa * (1 - pa), 2 * pb * (1 - pb)
        exp.append(sa * sb / (sa * sb + mb ** 2 * sa + ma ** 2 * sb))     # independent loci
        part = sim["variance_partition"]
        obs.append(part["epistasis"])
        tot.append(part["additive"] + part["dominance"] + part["epistasis"])
    rows.append({"block": "pure epistasis", "check": "epistatic share (independent-loci theory)",
                 "expected": float(np.mean(exp)), "observed": float(np.mean(obs)),
                 "z": float(np.mean(np.array(obs) - np.array(exp))), "n": len(obs)})
    rows.append({"block": "pure epistasis", "check": "same pairs with LD broken (permuted partner)",
                 "expected": float(np.mean(exp)), "observed": float(np.mean(broken)),
                 "z": float(np.mean(np.array(broken) - np.array(exp))), "n": len(broken)})
    rows.append({"block": "pure epistasis", "check": "mean r^2 between the two variants (LD)",
                 "expected": 0.0, "observed": float(np.mean(r2)), "z": float(np.mean(r2)), "n": len(r2)})
    rows.append({"block": "pure epistasis", "check": "shares sum to one", "expected": 1.0,
                 "observed": float(np.mean(tot)), "z": float(np.max(np.abs(np.array(tot) - 1))),
                 "n": len(tot)})
    return rows


def epistasis_detection(args, bgen):
    """Introduce a pure interaction and score a within-window pair scan (and the marginal scan) against it."""
    import pair_scan
    from validate_simulator import bonferroni, load_genotypes, marginal_scan

    from phemulator.score import read_truth, score_pairs
    G, names, chroms, pos, _ = load_genotypes(args.bgen, "1")
    index = {n: i for i, n in enumerate(names)}
    rows = []
    for h2 in (0.02, 0.05):
        S = base_settings(args, f"epistasis_scan_{h2:g}", num_sim=args.n_sim, h2=h2, n_null=args.n_sim,
                          classes=[{"name": "c", "num": 2, "maf_min": 0.05, "eff_mean": 0.0,
                                    "eff_std_dev": 0.0}],
                          epistasis=[{"num": 1, "eff_mean": 1.0, "eff_std_dev": 0.0}])
        json_path, csv_path = run(S)
        truth = read_truth(json_path)
        prefix = os.path.join(args.outdir, "raw", S.name)
        for stem, csv in (("real", csv_path), ("null", csv_path.replace(".csv", ".null.csv"))):
            pair_scan.main(["--bgen", args.bgen, "--bed", args.bed, "--pheno", csv, "--out",
                            f"{prefix}.{stem}", "--maf-min", "0.05", "--chr", "1"])
        table, _ = score_pairs(truth, f"{prefix}.real.{{phenotype}}.tsv", "tsv",
                               null=f"{prefix}.null.n_{{index}}.tsv", id1_col="id1", id2_col="id2",
                               p_col="p")
        r = table.iloc[0]
        # marginal scan on all chromosome-1 variants: are the interacting variants seen one by one?
        Y = pd.read_csv(csv_path).drop(columns="IID").to_numpy()
        _, p_marg = marginal_scan(G, Y)
        alpha = bonferroni(G.shape[0])
        member = [p_marg[index[v], k] < alpha for k, s_ in enumerate(truth["sims"])
                  for pair in s_["pairs"] for v in pair]
        lab = f"h2 {h2:g}"
        for check, exp, obs in (
                ("pairs tested per phenotype", r.n_pairs_tested, r.n_pairs_tested),
                ("pair power at Bonferroni over the tested pairs", np.nan, r.power_pair),
                ("pair power at the null-calibrated threshold", np.nan, r.power_pair_calibrated),
                ("AUC of introduced pairs among tested pairs", np.nan, r.auc_pair),
                ("type I error of the pair test, P < 0.05", 0.05, r.type_I_pair_p005),
                ("marginal power of the interacting variants (Bonferroni, chr 1)", np.nan,
                 float(np.mean(member)))):
            rows.append({"block": f"epistasis scan, {lab}", "check": check, "expected": exp,
                         "observed": float(obs), "z": np.nan, "n": args.n_sim})
    return rows


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--bgen", default=os.path.join(ROOT, "data", "Rum_recoded_repos.bgen"))
    ap.add_argument("--bed", default=os.path.join(HERE, "results", "tool_comparison", "windows.bed"))
    ap.add_argument("--outdir", default=os.path.join(HERE, "results", "options_deer"))
    ap.add_argument("--n-sim", type=int, default=200)
    ap.add_argument("--seed", type=int, default=1)
    args = ap.parse_args(argv)
    os.makedirs(args.outdir, exist_ok=True)
    rows = []
    with open_genotypes(args.bgen) as bgen:
        for block in (mendelian, ascertainment, coding, classes, nonadditive, epistasis_detection):
            rows += block(args, bgen)
    table = pd.DataFrame(rows)
    table.to_csv(os.path.join(args.outdir, "options_validation.tsv"), sep="\t", index=False,
                 float_format="%.4g")
    print(table.to_string(index=False, float_format=lambda x: f"{x:.4g}"))
    return table


if __name__ == "__main__":
    main()
