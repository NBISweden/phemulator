"""Score association results against the truth that phemulator wrote.

``phemulator score`` takes the JSON of a simulation run (the introduced causal variants and regions)
and the result files of an association tool (one per simulated phenotype), and reports

* **power** at a Bonferroni threshold: the causal variant's own P value, and the smallest P value
  in the causal region (``power_variant``, ``power_region``);
* the **false-discovery proportion** among significant variants outside the causal region;
* **power at the same unit and the same family-wise error rate**: for every method the statistic is
  -log10 P of a region (a variant-level method contributes the smallest P among its variants), the
  threshold is the 95th percentile, over null phenotypes, of the largest statistic across regions,
  and a replicate is a hit when the causal region exceeds it (``power_calibrated``);
* **type I error** on null phenotypes (rejection at P < 0.05, and the family-wise rate at the
  Bonferroni threshold).

With ``--pairs`` (for runs with ``--epistasis``) the results of a pairwise interaction scan are scored
against the introduced pairs (``power_pair``, ``fdp_pair``, ``auc_pair``, and with null phenotypes the
calibrated power and type I error of the pair test); see :func:`score_pairs`.

Formats: ``plink2`` (``.glm.linear`` / ``.glm.logistic``; one P value per variant), ``rvtests``
(``.assoc``; one P value per set, the set name must be the BED region name), ``tsv`` (generic
table, columns chosen with ``--id-col``, ``--p-col`` and optionally ``--chrom-col``/``--pos-col``).
The regions are the BED regions the simulation used (the path stored in the JSON, or ``--regions``).
"""
import argparse
import json
import os
import sys

import numpy as np
import pandas as pd

from . import curves as cv

LEVEL = {"plink2": "variant", "tsv": "variant", "rvtests": "region"}


# ---------------------------------------------------------------------------------- inputs
def read_truth(path):
    """Settings and, per simulated phenotype, the region and the causal variants."""
    with open(path) as fh:
        data = json.load(fh)
    sims = []
    for sim in data["simulations"]:
        sims.append({"phenotype": sim["phenotype"],
                     "region": sim["region"]["region_name"],
                     "causal": [v["variant_name"] for v in sim["variants"]],
                     "pairs": [pair_key(q["a"], q["b"]) for q in sim.get("epistatic_pairs", [])]})
    return {"settings": data["settings"], "sims": sims}


def pair_key(a, b):
    """Unordered pair of variant ids."""
    return tuple(sorted((str(a), str(b))))


def read_pair_results(path, fmt="plink1", id1_col=None, id2_col=None, p_col=None):
    """One row per tested pair: key (unordered id pair) and p.

    ``plink1``: PLINK 1.9 ``--epistasis`` / ``--fast-epistasis`` output (whitespace-delimited, columns
    ``SNP1``, ``SNP2``, ``P``); ``tsv``: a table with the columns named by ``id1_col``, ``id2_col``
    and ``p_col``.
    """
    if fmt == "plink1":
        t = pd.read_csv(path, sep=r"\s+", engine="python")
        id1_col, id2_col, p_col = "SNP1", "SNP2", "P"
    else:
        if not (id1_col and id2_col and p_col):
            raise ValueError("--id1-col, --id2-col and --p-col are required for the tsv pair format")
        t = pd.read_csv(path, sep=None, engine="python")
    p = pd.to_numeric(t[p_col], errors="coerce")
    keys = [pair_key(a, b) for a, b in zip(t[id1_col], t[id2_col])]
    return pd.Series(p.to_numpy(), index=pd.Index(keys, tupleize_cols=False)).groupby(level=0).min()


def read_regions(path):
    """BED regions as a DataFrame (name, chrom, start, stop)."""
    rows = []
    with open(path) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) >= 4 and not line.startswith(("#", "track", "browser")):
                rows.append((f[3], str(f[0]), int(f[1]), int(f[2])))
    return pd.DataFrame(rows, columns=["name", "chrom", "start", "stop"])


def read_variant_results(path, fmt="plink2", id_col=None, p_col=None, chrom_col=None, pos_col=None):
    """One row per variant: id, chrom, pos, p."""
    # PLINK 2 files are tab-delimited: the fast C parser; other tables are sniffed
    t = pd.read_csv(path, sep="\t") if fmt == "plink2" else pd.read_csv(path, sep=None, engine="python")
    if fmt == "plink2":
        t = t.rename(columns={"#CHROM": "chrom", "POS": "pos", "ID": "id", "P": "p"})
        if "TEST" in t:
            t = t[t["TEST"] == "ADD"]
    else:
        if not (id_col and p_col):
            raise ValueError("--id-col and --p-col are required for the tsv format")
        t = t.rename(columns={id_col: "id", p_col: "p", **({chrom_col: "chrom"} if chrom_col else {}),
                              **({pos_col: "pos"} if pos_col else {})})
    out = pd.DataFrame({"id": t["id"].astype(str),
                        "chrom": t["chrom"].astype(str) if "chrom" in t else "",
                        "pos": pd.to_numeric(t["pos"], errors="coerce") if "pos" in t else np.nan,
                        "p": pd.to_numeric(t["p"], errors="coerce")})
    return out.drop_duplicates("id").reset_index(drop=True)


def read_region_results(path):
    """rvtests set-based results: P value per set (column ``Range``)."""
    t = pd.read_csv(path, sep="\t")
    return t.set_index("Range")["Pvalue"].astype(float)


# ---------------------------------------------------------------------------------- statistics
def region_of_variants(table, regions):
    """Name of the BED region each variant falls in (None outside all regions)."""
    out = pd.Series([None] * len(table), index=table.index, dtype=object)
    for r in regions.itertuples():
        m = (table["chrom"] == r.chrom) & (table["pos"] >= r.start) & (table["pos"] < r.stop)
        out[m & out.isna()] = r.name
    return out


def region_min_p(table, regions):
    """Smallest P value among the variants of each region (1 where a region has none)."""
    tagged = table.assign(region=region_of_variants(table, regions)).dropna(subset=["region"])
    return tagged.groupby("region")["p"].min().reindex(regions["name"]).fillna(1.0)


def calibrated_power(real, null, causal_region, level=0.05):
    """Power at a permutation-calibrated family-wise error rate.

    ``real`` and ``null`` are DataFrames (regions x phenotypes) of P values; ``causal_region[k]``
    is the region holding the causal variants of real phenotype ``k``. The threshold on -log10 p is
    the ``1 - level`` quantile (``higher`` interpolation, so the size is at most ``level``) of the
    per-phenotype maximum over regions of the null; a replicate is a hit when its causal region
    exceeds the threshold. Returns (power, threshold).
    """
    stat_null = -np.log10(null.clip(lower=1e-300, upper=1.0).fillna(1.0))
    thr = float(np.quantile(stat_null.max(axis=0).to_numpy(), 1 - level, method="higher"))
    stat_real = -np.log10(real.clip(lower=1e-300, upper=1.0).fillna(1.0))
    hits = [bool(stat_real.at[w, c] > thr) for c, w in zip(real.columns, causal_region)]
    return float(np.mean(hits)), thr


def score_pairs(truth, results, fmt="plink1", null=None, alpha=0.05, **cols):
    """Score a pairwise interaction scan against the introduced pairs.

    ``results`` (and ``null``) are path patterns as in :func:`score`; every file lists the tested
    pairs with a P value. For each phenotype the threshold is ``alpha`` over the number of tested
    pairs. Returns ``(table, curves)``: a one-row DataFrame with ``power_pair`` (share of introduced
    pairs below the threshold), ``fdp_pair`` (share of significant pairs that are not an introduced
    pair; pairs that contain a causal variant but are not the introduced pair count as false), ``auc_pair``
    (ranking of introduced pairs among all tested pairs), ``n_pairs_tested``, ``n_pairs_not_tested`` and,
    with null phenotypes, ``power_pair_calibrated`` (threshold from the 95th percentile of the largest
    null statistic), ``type_I_pair_p005`` and ``fwer_pair_bonferroni``.
    """
    sims = truth["sims"]
    if not any(s["pairs"] for s in sims):
        raise ValueError("the truth file has no epistatic pairs (run phemulator with --epistasis)")
    real = [read_pair_results(pth, fmt, **cols) for pth in _paths(results, sims)]
    hits, fdps, stats, labels, n_missing, pos_stat = [], [], [], [], 0, []
    for res, s in zip(real, sims):
        p = res.dropna()
        thr = alpha / len(p)
        present = [q for q in s["pairs"] if q in p.index]
        n_missing += len(s["pairs"]) - len(present)
        hits.extend(bool(p[q] < thr) for q in present)
        pos_stat.extend(float(cv.stat_from_p(p[q])) for q in present)
        sig = p.index[(p < thr).to_numpy()]
        fdps.append(float(np.mean([k not in set(s["pairs"]) for k in sig])) if len(sig) else np.nan)
        stats.append(cv.stat_from_p(p.to_numpy()))
        truth_set = set(s["pairs"])
        labels.append(np.array([k in truth_set for k in p.index]))
    row = {"n_pairs_tested": int(real[0].notna().sum()), "n_pairs_not_tested": n_missing,
           "power_pair": float(np.mean(hits)) if hits else np.nan,
           "fdp_pair": float(np.nanmean(fdps)) if not np.all(np.isnan(fdps)) else np.nan,
           "auc_pair": float(np.nanmean([cv.auc(a, b) for a, b in zip(stats, labels)]))}
    curves = {"roc_pair": cv.roc(stats, labels)}
    if null:
        null_sims = [{"phenotype": f"n_{i + 1}"} for i in range(_n_null(null))]
        nul = [read_pair_results(pth, fmt, **cols).dropna() for pth in _paths(null, null_sims)]
        null_max = np.array([cv.stat_from_p(x.to_numpy()).max() for x in nul])
        thr = float(np.quantile(null_max, 0.95, method="higher"))
        row["power_pair_calibrated"] = float(np.mean([x > thr for x in pos_stat])) if pos_stat else np.nan
        row["pair_calibration_threshold_log10p"] = round(thr, 3)
        allp = np.concatenate([x.to_numpy() for x in nul])
        row["type_I_pair_p005"] = float((allp < 0.05).mean())
        row["fwer_pair_bonferroni"] = float(np.mean([(x < alpha / len(x)).any() for x in nul]))
        curves["power_pair_fwer"] = cv.power_vs_fwer(np.array(pos_stat), null_max)
    return pd.DataFrame([row]), curves


def _n_null(pattern):
    """Number of null files that exist for a pattern with {index} (1, 2, ...)."""
    n = 0
    while os.path.exists(pattern.format(phenotype=f"n_{n + 1}", index=n + 1)):
        n += 1
    if n == 0:
        raise ValueError(f"no null pair results found for {pattern!r}")
    return n


def _paths(pattern, sims):
    return [pattern.format(phenotype=s["phenotype"], index=s["phenotype"].split("_")[-1]) for s in sims]


def score(truth, results, fmt="plink2", null=None, regions=None, alpha=0.05, curves=False, **cols):
    """Score a set of result files against ``truth`` (output of :func:`read_truth`).

    ``results`` and ``null`` are path patterns with ``{phenotype}`` (``y_1``) and/or ``{index}``
    (``1``) placeholders; ``null`` is optional and enables the calibrated power and type I error.
    Returns a one-row DataFrame, or ``(table, curves)`` with ``curves=True`` (a dict of DataFrames: ROC
    at variant and region level, power against threshold and, with ``null``, against family-wise error
    rate; see :mod:`phemulator.curves`).
    """
    if regions is None:
        regions = read_regions(truth["settings"]["bed_regions_path"])
    sims = truth["sims"]
    level = LEVEL[fmt]

    def load(pattern):
        out = []
        for path in _paths(pattern, sims):
            if level == "variant":
                tab = read_variant_results(path, fmt, **cols)
                out.append((tab, region_min_p(tab, regions)))
            else:
                out.append((None, read_region_results(path).reindex(regions["name"]).fillna(1.0)))
        return out

    real = load(results)
    row = {"format": fmt, "n_phenotypes": len(sims), "n_regions": len(regions), "alpha": alpha}
    real_reg = pd.DataFrame({k: r[1] for k, r in enumerate(real)})
    n_reg = real_reg.shape[0]
    causal_region = [s["region"] for s in sims]
    row["power_region_bonferroni"] = float(np.mean(
        [real_reg.at[w, k] < alpha / n_reg for k, w in enumerate(causal_region)]))
    stat_reg = cv.stat_from_p(real_reg.to_numpy())                 # regions x phenotypes
    region_pos = np.array([stat_reg[real_reg.index.get_loc(w), k] for k, w in enumerate(causal_region)])
    region_labels = [(real_reg.index == w) for w in causal_region]
    row["auc_region"] = float(np.nanmean([cv.auc(stat_reg[:, k], region_labels[k])
                                          for k in range(len(sims))]))
    curve_set = {"roc_region": cv.roc([stat_reg[:, k] for k in range(len(sims))], region_labels),
                 "power_threshold": cv.power_vs_threshold(region_pos)}
    if level == "variant":
        hits, region_hits, fdps, n_missing, member_hits = [], [], [], 0, []
        v_stats, v_labels = [], []
        for (tab, rmin), s in zip(real, sims):
            m = tab["p"].notna().sum()
            thr = alpha / m
            p = tab.set_index("id")["p"]
            present = [c for c in s["causal"] if c in p.index]      # masked variants cannot be tested
            n_missing += len(s["causal"]) - len(present)
            hits.extend(bool(p[c] < thr) for c in present)
            members = {x for q in s["pairs"] for x in q}
            member_hits.extend(bool(p[c] < thr) for c in present if c in members)
            v_stats.append(cv.stat_from_p(p.to_numpy()))
            v_labels.append(p.index.isin(s["causal"]))
            reg = region_of_variants(tab, regions)
            in_region = (reg == s["region"]).to_numpy()
            region_hits.append(bool(tab.loc[in_region, "p"].min() < thr) if in_region.any() else False)
            sig = (tab["p"] < thr).to_numpy()
            fdps.append(float((sig & ~in_region).sum() / sig.sum()) if sig.any() else np.nan)
        row["auc_variant"] = float(np.nanmean([cv.auc(a, b) for a, b in zip(v_stats, v_labels)]))
        curve_set["roc_variant"] = cv.roc(v_stats, v_labels)
        row["n_variants_tested"] = int(real[0][0]["p"].notna().sum())
        row["n_causal_not_tested"] = n_missing
        row["power_variant"] = float(np.mean(hits)) if hits else np.nan
        if member_hits:        # runs with epistasis: are the interacting variants seen one by one?
            row["power_variant_pair_members"] = float(np.mean(member_hits))
        row["power_region_variant_bonferroni"] = float(np.mean(region_hits))
        row["false_discovery_proportion"] = float(np.nanmean(fdps)) if not np.all(np.isnan(fdps)) else np.nan
    if null:
        nul = load(null)
        null_reg = pd.DataFrame({k: r[1] for k, r in enumerate(nul)})
        pw, thr = calibrated_power(real_reg, null_reg, causal_region)
        row["power_calibrated"], row["calibration_threshold_log10p"] = pw, round(thr, 3)
        null_max = cv.stat_from_p(null_reg.to_numpy()).max(axis=0)
        curve_set["power_fwer"] = cv.power_vs_fwer(region_pos, null_max)
        row["n_null_phenotypes"] = null_reg.shape[1]
        if level == "variant":
            allp = np.concatenate([t[0]["p"].dropna().to_numpy() for t in nul])
            row["type_I_p005"] = float((allp < 0.05).mean())
            row["fwer_bonferroni"] = float(np.mean([(t[0]["p"] < alpha / t[0]["p"].notna().sum()).any()
                                                    for t in nul]))
        else:
            vals = null_reg.to_numpy().ravel()
            row["type_I_p005"] = float(np.nanmean(vals < 0.05))
            row["fwer_bonferroni"] = float((null_reg.min(axis=0) < alpha / n_reg).mean())
    table = pd.DataFrame([row])
    return (table, curve_set) if curves else table


# ---------------------------------------------------------------------------------- CLI
def build_parser():
    p = argparse.ArgumentParser(prog="phemulator score", description=__doc__.split("\n\n")[0])
    p.add_argument("--truth", required=True, help="JSON written by a phemulator run.")
    p.add_argument("--results", required=True,
                   help="Result files, one per phenotype, with {phenotype} (y_1) and/or {index} (1) "
                        'in the path, e.g. "res/{phenotype}.glm.linear".')
    p.add_argument("--format", choices=sorted(LEVEL), default="plink2")
    p.add_argument("--null", help="Same pattern for results on null (e.g. permuted) phenotypes; "
                                  "enables calibrated power and type I error.")
    p.add_argument("--regions", help="BED file of regions (default: the path in the truth JSON).")
    p.add_argument("--alpha", type=float, default=0.05, help="Family-wise level (default 0.05).")
    for name in ("--id-col", "--p-col", "--chrom-col", "--pos-col"):
        p.add_argument(name, help="tsv format: column name.")
    p.add_argument("--out", help="Write the summary here (TSV); it is always printed.")
    p.add_argument("--pairs", help="Pattern for pairwise interaction scan results (one file per phenotype, "
                                   "as --results); scores the introduced epistatic pairs.")
    p.add_argument("--pair-format", choices=["plink1", "tsv"], default="plink1",
                   help="plink1: PLINK 1.9 --epistasis/--fast-epistasis output; tsv: --id1-col, --id2-col, "
                        "--p-col.")
    p.add_argument("--pair-null", help="Pattern for pair scans of the null phenotypes, with {index}.")
    p.add_argument("--id1-col")
    p.add_argument("--id2-col")
    p.add_argument("--curves", metavar="PREFIX",
                   help="Also write ROC, power-against-threshold and power-against-error-rate curves "
                        "to PREFIX.<curve>.tsv (and a PNG with --plot).")
    p.add_argument("--plot", action="store_true", help="With --curves: draw PREFIX.png (needs matplotlib).")
    return p


def main(argv=None):
    a = build_parser().parse_args(argv)
    truth = read_truth(a.truth)
    regions = read_regions(a.regions) if a.regions else None
    cols = {k: v for k, v in (("id_col", a.id_col), ("p_col", a.p_col),
                              ("chrom_col", a.chrom_col), ("pos_col", a.pos_col)) if v}
    try:
        table, curve_set = score(truth, a.results, a.format, a.null, regions, a.alpha, curves=True, **cols)
    except (OSError, ValueError, KeyError) as exc:
        sys.exit(f"score failed: {exc}")
    if a.pairs:
        try:
            pair_table, pair_curves = score_pairs(truth, a.pairs, a.pair_format, a.pair_null, a.alpha,
                                                  **{k: v for k, v in (("id1_col", a.id1_col),
                                                                       ("id2_col", a.id2_col),
                                                                       ("p_col", a.p_col)) if v})
        except (OSError, ValueError, KeyError) as exc:
            sys.exit(f"pair scoring failed: {exc}")
        table = pd.concat([table, pair_table], axis=1)
        curve_set.update(pair_curves)
    print(table.T.to_string(header=False))
    if a.out:
        os.makedirs(os.path.dirname(os.path.abspath(a.out)), exist_ok=True)
        table.to_csv(a.out, sep="\t", index=False)
    if a.curves:
        os.makedirs(os.path.dirname(os.path.abspath(a.curves)), exist_ok=True)
        cv.write_curves(curve_set, a.curves)
        if a.plot:
            try:
                print("Wrote", cv.plot_curves({os.path.basename(a.curves): curve_set}, a.curves + ".png"))
            except ImportError as exc:
                sys.exit(str(exc))
    return 0


def plot_main(argv=None):
    ap = argparse.ArgumentParser(prog="phemulator plot", description="Overlay the curves of several "
                                 "methods written by `phemulator score --curves`.")
    ap.add_argument("--curves", nargs="+", required=True, metavar="NAME=PREFIX",
                    help="One entry per method, e.g. plink2=out/plink burden=out/rvtests.")
    ap.add_argument("--out", required=True, help="Figure file (.png or .pdf).")
    ap.add_argument("--title")
    a = ap.parse_args(argv)
    methods = {}
    for item in a.curves:
        name, _, prefix = item.partition("=")
        if not prefix:
            sys.exit(f"{item!r}: expected NAME=PREFIX")
        methods[name] = cv.read_curves(prefix)
        if not methods[name]:
            sys.exit(f"no curve files found for prefix {prefix!r}")
    try:
        print("Wrote", cv.plot_curves(methods, a.out, a.title))
    except ImportError as exc:
        sys.exit(str(exc))
    return 0


if __name__ == "__main__":
    main()

