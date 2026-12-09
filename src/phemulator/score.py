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
                     "causal": [v["variant_name"] for v in sim["variants"]]})
    return {"settings": data["settings"], "sims": sims}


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
    t = pd.read_csv(path, sep=None, engine="python")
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


def _paths(pattern, sims):
    return [pattern.format(phenotype=s["phenotype"], index=s["phenotype"].split("_")[-1]) for s in sims]


def score(truth, results, fmt="plink2", null=None, regions=None, alpha=0.05, **cols):
    """Score a set of result files against ``truth`` (output of :func:`read_truth`).

    ``results`` and ``null`` are path patterns with ``{phenotype}`` (``y_1``) and/or ``{index}``
    (``1``) placeholders; ``null`` is optional and enables the calibrated power and type I error.
    Returns a one-row DataFrame.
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
    if level == "variant":
        hits, region_hits, fdps, n_missing = [], [], [], 0
        for (tab, rmin), s in zip(real, sims):
            m = tab["p"].notna().sum()
            thr = alpha / m
            p = tab.set_index("id")["p"]
            present = [c for c in s["causal"] if c in p.index]      # masked variants cannot be tested
            n_missing += len(s["causal"]) - len(present)
            hits.extend(bool(p[c] < thr) for c in present)
            reg = region_of_variants(tab, regions)
            in_region = (reg == s["region"]).to_numpy()
            region_hits.append(bool(tab.loc[in_region, "p"].min() < thr) if in_region.any() else False)
            sig = (tab["p"] < thr).to_numpy()
            fdps.append(float((sig & ~in_region).sum() / sig.sum()) if sig.any() else np.nan)
        row["n_variants_tested"] = int(real[0][0]["p"].notna().sum())
        row["n_causal_not_tested"] = n_missing
        row["power_variant"] = float(np.mean(hits)) if hits else np.nan
        row["power_region_variant_bonferroni"] = float(np.mean(region_hits))
        row["false_discovery_proportion"] = float(np.nanmean(fdps)) if not np.all(np.isnan(fdps)) else np.nan
    if null:
        nul = load(null)
        null_reg = pd.DataFrame({k: r[1] for k, r in enumerate(nul)})
        pw, thr = calibrated_power(real_reg, null_reg, causal_region)
        row["power_calibrated"], row["calibration_threshold_log10p"] = pw, round(thr, 3)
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
    return pd.DataFrame([row])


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
    return p


def main(argv=None):
    a = build_parser().parse_args(argv)
    truth = read_truth(a.truth)
    regions = read_regions(a.regions) if a.regions else None
    cols = {k: v for k, v in (("id_col", a.id_col), ("p_col", a.p_col),
                              ("chrom_col", a.chrom_col), ("pos_col", a.pos_col)) if v}
    try:
        table = score(truth, a.results, a.format, a.null, regions, a.alpha, **cols)
    except (OSError, ValueError, KeyError) as exc:
        sys.exit(f"score failed: {exc}")
    print(table.T.to_string(header=False))
    if a.out:
        os.makedirs(os.path.dirname(os.path.abspath(a.out)), exist_ok=True)
        table.to_csv(a.out, sep="\t", index=False)
    return table


if __name__ == "__main__":
    main()

