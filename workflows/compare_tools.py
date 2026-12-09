#!/usr/bin/env python
"""Do standard GWAS tools find what phemulator introduces?

Simulates phenotypes on real (or synthetic) genotypes with phemulator, then analyses them
with PLINK 2 (``--glm``, single variant) and rvtests (CMC burden and SKAT on windows), and
compares with the built-in marginal scan used in ``validate_simulator.py``.

Per scenario it reports (``results/tool_comparison/tool_comparison.tsv``):

* ``concordance``: max |difference| of -log10 p between PLINK 2 and the built-in scan
  (the two should agree, i.e. the introduced signal does not depend on the tool);
* power of each method at Bonferroni level: PLINK 2 single variant (causal variant's own p),
  PLINK 2 locus (smallest p in the causal window), rvtests CMC and SKAT on the causal window
  (Bonferroni over windows);
* type I error of each method on windows/variants that carry no causal variant, and on
  phenotypes permuted within replicate;
* ``power_cal_*``: power of the three methods **at the same unit (the window) and the same
  family-wise error rate**, calibrated by permutation: for every method the window statistic is
  -log10 p (PLINK 2: smallest p among the variants of the window), the threshold is the 95th
  percentile over the permuted phenotypes of the largest statistic across all windows, and a
  replicate is a hit when the statistic of the causal window exceeds it. This removes the
  dependence on Bonferroni conservatism and on the number of tests each method corrects over.
  The window-by-phenotype P values are saved in ``window_pvalues_<scenario>.tsv.gz``.

Tools are looked up in ``workflows/.env/<tool>/bin`` (see README) or on the PATH.

    python workflows/compare_tools.py --bgen data/Rum_recoded_repos.bgen --chr 1
"""
import argparse
import json
import os
import shutil
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, "..", "src"))

import validate_simulator as vs  # noqa: E402

from phemulator import cli  # noqa: E402
from phemulator.score import calibrated_power  # noqa: E402,F401  (kept here for the tests and scripts)
from phemulator.settings import Settings  # noqa: E402

SCENARIOS = {                                  # name: (num_rare, num_common, h2[, extra settings])
    "rare_only_h2_0.01": (2, 0, 0.01),
    "rare_only_h2_0.02": (2, 0, 0.02),
    "mixed_h2_0.05": (1, 2, 0.05),
    # effects of mixed sign (each rare effect protective with probability 0.5): burden tests lose
    # power through cancellation, SKAT does not
    "rare_only_signs_h2_0.02": (3, 0, 0.02, {"rare_protective_fraction": 0.5}),
}
DEFAULT_SCENARIOS = ["rare_only_h2_0.01", "rare_only_h2_0.02", "mixed_h2_0.05"]


def tool(name, exe=None):
    exe = exe or name
    local = os.path.join(HERE, ".env", name, "bin", exe)
    found = local if os.path.exists(local) else shutil.which(exe)
    if not found:
        sys.exit(f"{exe} not found: install it into workflows/.env/{name} or put it on PATH")
    return found


def run(cmd, **kw):
    res = subprocess.run(cmd, capture_output=True, text=True, **kw)
    if res.returncode:
        sys.exit(f"command failed: {' '.join(cmd)}\n{res.stdout[-1500:]}\n{res.stderr[-1500:]}")
    return res


def write_vcf(path, geno, names, chroms, pos, samples):
    """bgzipped + tabix-indexed VCF of the genotypes phemulator sees, with true positions."""
    order = [i for i in np.lexsort((pos, chroms)) if not np.isnan(pos[i])]
    code = np.array(["0/0", "0/1", "1/1"])
    plain = path[:-3]
    with open(plain, "w") as fh:
        fh.write("##fileformat=VCFv4.2\n##FORMAT=<ID=GT,Number=1,Type=String,Description=\"GT\">\n")
        fh.write("\t".join(["#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT"]
                           + list(samples)) + "\n")
        for i in order:
            fh.write("\t".join([chroms[i], str(int(pos[i])), names[i], "A", "G", ".", ".", ".", "GT"])
                     + "\t" + "\t".join(code[geno[i].astype(int)]) + "\n")
    run([tool("htslib", "bgzip"), "-f", plain])
    run([tool("htslib", "tabix"), "-f", "-p", "vcf", path])
    return [names[i] for i in order]


def plink_glm(vcf, pheno_df, prefix):
    """PLINK 2 linear GLM for every phenotype column; returns {phenotype: DataFrame(ID, P)}."""
    pheno_df.rename(columns={"IID": "#IID"}).to_csv(prefix + ".pheno", sep="\t", index=False)
    run([tool("plink2"), "--vcf", vcf, "--pheno", prefix + ".pheno", "--glm", "allow-no-covars",
         "--out", prefix])
    out = {}
    for col in pheno_df.columns[1:]:
        t = pd.read_csv(f"{prefix}.{col}.glm.linear", sep="\t")
        out[col] = t.set_index("ID")["P"].astype(float)
    return out


def rvtests(vcf, sets, iids, y, prefix, freq_upper):
    """rvtests burden (Zeggini allele-count sum) and SKAT p-values per set for one phenotype.

    Only variants with MAF <= ``freq_upper`` enter the tests (phemulator's rare threshold).
    """
    with open(prefix + ".ped", "w") as fh:
        fh.write("fid iid fatid matid sex y\n")
        fh.writelines(f"{i} {i} 0 0 0 {float(v):.10g}\n" for i, v in zip(iids, y))
    run([tool("rvtests", "rvtest"), "--inVcf", vcf, "--pheno", prefix + ".ped",
         "--pheno-name", "y", "--setFile", sets, "--burden", "zeggini", "--kernel", "skat",
         "--freqUpper", str(freq_upper), "--noweb", "--out", prefix])
    res = {}
    for key, suffix in (("burden", "Zeggini"), ("skat", "Skat")):
        t = pd.read_csv(f"{prefix}.{suffix}.assoc", sep="\t")
        res[key] = t.set_index("Range")["Pvalue"].astype(float)
    for ext in (".ped", ".Zeggini.assoc", ".Skat.assoc", ".log"):
        if os.path.exists(prefix + ext):
            os.remove(prefix + ext)
    return res


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--bgen", required=True)
    ap.add_argument("--chr", default="1")
    ap.add_argument("--n-sim", type=int, default=50)
    ap.add_argument("--jobs", type=int, default=8, help="parallel rvtests runs")
    ap.add_argument("--window-mb", type=float, default=1.0)
    ap.add_argument("--seed", type=int, default=2024)
    ap.add_argument("--scenarios", help="comma-separated subset of the built-in scenarios (default: all)")
    ap.add_argument("--outdir", default=os.path.join(HERE, "results", "tool_comparison"))
    args = ap.parse_args(argv)
    work = os.path.join(args.outdir, "raw")
    os.makedirs(work, exist_ok=True)

    geno, names, chroms, pos, samples = vs.load_genotypes(args.bgen, args.chr)
    geno = geno.astype(np.float32)
    bed = vs.make_windows(chroms, pos, int(args.window_mb * 1e6), os.path.join(args.outdir, "windows.bed"))
    windows = [ln.split("\t") for ln in open(bed).read().splitlines()]
    sets = os.path.join(work, "windows.set")
    with open(sets, "w") as fh:
        fh.writelines(f"{w[3]} {w[0]}:{int(w[1])}-{int(w[2])}\n" for w in windows)
    vcf = os.path.join(work, "cohort.vcf.gz")
    vcf_names = write_vcf(vcf, geno, names, chroms, pos, samples)
    m = len(vcf_names)
    win_of = {nm: None for nm in vcf_names}
    for w in windows:
        for i in np.where((chroms == w[0]) & (pos >= int(w[1])) & (pos < int(w[2])))[0]:
            win_of[names[i]] = w[3]
    print(f"{len(samples)} samples, {m} variants, {len(windows)} windows")

    rows = []
    chosen = args.scenarios.split(",") if args.scenarios else DEFAULT_SCENARIOS
    for si, (scen, spec) in enumerate(SCENARIOS.items()):
        nr, nc, h2 = spec[:3]
        extra = spec[3] if len(spec) > 3 else {}
        if scen not in chosen:
            continue
        S = Settings(bgen_file_path=args.bgen, bed_regions_path=bed, my_chr=args.chr, h2=h2,
                     num_rare=nr, num_common=nc, num_sim=args.n_sim, seed=args.seed + si,
                     out=os.path.join(work, scen), name=scen, **extra)
        json_path, csv_path = cli.run(S)
        sims = json.load(open(json_path))["simulations"]
        ydf = pd.read_csv(csv_path)
        Y = ydf.drop(columns="IID").to_numpy()
        rng = np.random.default_rng(args.seed + 50 + si)
        Yperm = np.column_stack([rng.permutation(Y[:, k]) for k in range(Y.shape[1])])
        allpheno = ydf.copy()
        for k in range(Y.shape[1]):
            allpheno[f"n_{k + 1}"] = Yperm[:, k]
        print(f"[{scen}] PLINK 2 on {allpheno.shape[1] - 1} phenotypes")
        pl = plink_glm(vcf, allpheno, os.path.join(work, scen + "_p2"))

        # concordance of -log10 p with the built-in scan (first 10 phenotypes)
        kc = min(10, Y.shape[1])
        _, p_own = vs.marginal_scan(geno, Y[:, :kc])
        diffs = []
        for k in range(kc):
            ref = pd.Series(p_own[:, k], index=names).reindex(pl[f"y_{k + 1}"].index)
            a = -np.log10(np.clip(ref.to_numpy(), 1e-300, 1))
            b = -np.log10(np.clip(pl[f"y_{k + 1}"].to_numpy(), 1e-300, 1))
            keep = b < 8        # beyond p = 1e-8 the normal approximation of the scan diverges
            diffs.append(np.nanmax(np.abs(a - b)[keep]))
        concord = float(np.max(diffs))

        alpha_v, alpha_w = 0.05 / m, 0.05 / len(windows)
        n = Y.shape[1]
        jobs = [("real", k) for k in range(n)] + [("null", k) for k in range(n)]
        print(f"[{scen}] rvtests on {len(jobs)} phenotypes ({args.jobs} in parallel)")

        def job(item):
            kind, k = item
            y = Y[:, k] if kind == "real" else Yperm[:, k]
            return rvtests(vcf, sets, ydf["IID"], y, os.path.join(work, f"rv_{kind}_{k}"),
                           S.threshold)
        with ThreadPoolExecutor(args.jobs) as ex:
            rv = dict(zip(jobs, ex.map(job, jobs)))

        # window-level P values for the permutation-calibrated comparison
        wmap = pd.Series(win_of)
        wins = [w[3] for w in windows]

        def win_min(series):
            return series.groupby(wmap.reindex(series.index)).min().reindex(wins)
        mats = {"single": {}, "burden": {}, "skat": {}}
        for kind, src in (("real", "y_{}"), ("null", "n_{}")):
            for k in range(n):
                mats["single"][(kind, k)] = win_min(pl[src.format(k + 1)])
                for key in ("burden", "skat"):
                    mats[key][(kind, k)] = rv[(kind, k)][key].reindex(wins)
        causal_win = [sim["region"]["region_name"] for sim in sims]
        pd.DataFrame({"phenotype": [f"y_{k + 1}" for k in range(n)], "window": causal_win}).to_csv(
            os.path.join(args.outdir, f"causal_windows_{scen}.tsv"), sep="\t", index=False)
        cal = {}
        for key, d in mats.items():
            real = pd.DataFrame({k: d[("real", k)] for k in range(n)})
            nul = pd.DataFrame({k: d[("null", k)] for k in range(n)})
            cal[key] = calibrated_power(real, nul, causal_win)
            both = pd.concat([real.add_prefix("real_"), nul.add_prefix("null_")], axis=1)
            both.index.name = "window"
            both.to_csv(os.path.join(args.outdir, f"window_pvalues_{key}_{scen}.tsv.gz"),
                        sep="\t", float_format="%.6g")

        hit = {"single": [], "locus": [], "burden": [], "skat": []}
        null = {"single": [], "burden": [], "skat": []}
        ld = {"single": [], "burden": [], "skat": []}      # non-causal windows, real phenotype
        for k, sim in enumerate(sims):
            causal = {v["variant_name"] for v in sim["variants"]}
            cwin = sim["region"]["region_name"]
            p = pl[f"y_{k + 1}"]
            hit["single"].extend(bool(p[c] < alpha_v) for c in causal)
            inwin = [nm for nm in p.index if win_of.get(nm) == cwin]
            hit["locus"].append(bool(p[inwin].min() < alpha_v))
            r = rv[("real", k)]
            hit["burden"].append(bool(r["burden"].get(cwin, 1.0) < alpha_w))
            hit["skat"].append(bool(r["skat"].get(cwin, 1.0) < alpha_w))
            other = [nm for nm in p.index if win_of.get(nm) not in (cwin, None)]
            ld["single"].extend((p[other] < 0.05).tolist())
            null["single"].extend((pl[f"n_{k + 1}"] < 0.05).tolist())
            for key in ("burden", "skat"):
                ld[key].extend((r[key].drop(cwin, errors="ignore") < 0.05).tolist())
                null[key].extend((rv[("null", k)][key] < 0.05).tolist())
        row = {"scenario": scen, "n_sim": n, "n_variants": m, "n_windows": len(windows),
               "concordance_max_dlog10p": round(concord, 4)}
        for key in hit:
            row[f"power_{key}"] = round(float(np.mean(hit[key])), 3)
        for key, (pw, thr) in cal.items():
            row[f"power_cal_{key}"] = round(pw, 3)
            row[f"cal_threshold_{key}"] = round(thr, 2)
        for key in null:
            row[f"typeI_permuted_{key}"] = round(float(np.nanmean(null[key])), 4)
            row[f"assoc_noncausal_{key}"] = round(float(np.nanmean(ld[key])), 4)
        rows.append(row)
        print(pd.Series(row).to_string())
    table = pd.DataFrame(rows)
    path = os.path.join(args.outdir, "tool_comparison.tsv")
    table.to_csv(path, sep="\t", index=False)
    print("Wrote", path)


if __name__ == "__main__":
    main()
