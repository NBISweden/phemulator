"""Core simulation logic: MAF handling, region validation, variant selection, phenotypes."""
import sys

import numpy as np
import pandas as pd


def get_maf(variant):
    """Minor allele frequency from a PyBGEN ``(info, dosages)`` tuple.

    Handles fractional dosages and ignores NaN; returns NaN if all are missing.
    """
    gt = np.asarray(variant[1], dtype=float)
    if np.all(np.isnan(gt)):
        return float("nan")
    p = np.nanmean(gt) / 2.0
    return float(min(p, 1.0 - p))


def classify_maf(maf, threshold):
    """'rare' (0 < maf <= threshold), 'common' (maf > threshold), else None (monomorphic/NaN)."""
    if not maf > 0:
        return None
    return "rare" if maf <= threshold else "common"


def variant_position(info):
    """Variant position; if the BGEN stores 0, use the trailing numeric token of the name
    (e.g. ``cela1_red_15_13697173``). Returns None if undeterminable."""
    if info.pos != 0:
        return info.pos
    token = info.name.split("_")[-1]
    return int(token) if token.isdigit() else None


def fix_gt(gt):
    """Return integer genotypes in {0,1,2}: impute missing with the modal genotype,
    then flip (``2 - gt``) if allele coding is reversed."""
    gt = np.asarray(gt, dtype=float)
    gt = np.where(np.isin(gt, (0.0, 1.0, 2.0)), gt, np.nan)
    counts = np.array([np.sum(gt == v) for v in (0.0, 1.0, 2.0)])
    gt[np.isnan(gt)] = np.argmax(counts)
    gt = gt.astype(int)
    if counts[2] > counts[0]:
        gt = 2 - gt
    return gt


def validate_regions(bgen, regions, S):
    """Scan the BGEN once and return regions with enough rare and common variants."""
    chrom, position = None, None
    while True:
        try:
            variant = bgen.next()
            chrom = variant[0].chrom
            position = variant_position(variant[0])
            if position is None:
                continue
            kind = classify_maf(get_maf(variant), S.threshold)
            if kind is None:
                continue
            for region in regions:
                if region["chromosome"] == chrom and region["start"] <= position <= region["stop"]:
                    region["num_" + kind] += 1
                    if region["num_common"] >= S.num_common and region["num_rare"] >= S.num_rare:
                        region["is_valid"] = "yes"
        except StopIteration:
            break
        except Exception as e:  # keep scanning on malformed variants
            sys.stderr.write(f"ERROR. Chromosome {chrom}, position {position}: {e}. Skipping over...\n")
    return [r for r in regions if r["is_valid"] != "no"]


def select_variants(bgen, region, S, rng):
    """Randomly pick ``num_rare`` rare and ``num_common`` common variants in a region."""
    rare, common = [], []
    for variant in bgen.iter_variants_in_region(region["chromosome"], region["start"], region["stop"]):
        kind = classify_maf(get_maf(variant), S.threshold)
        if kind == "rare":
            rare.append(variant[0].name)
        elif kind == "common":
            common.append(variant[0].name)
    if len(rare) < S.num_rare or len(common) < S.num_common:
        raise ValueError(
            f"Region {region['region_name']} has {len(rare)} rare and {len(common)} common variants; "
            f"{S.num_rare} and {S.num_common} requested.")
    sel_rare = [str(v) for v in rng.choice(rare, size=S.num_rare, replace=False)]
    sel_common = [str(v) for v in rng.choice(common, size=S.num_common, replace=False)]
    return {"region": region, "selected_variants": sel_rare + sel_common}


_PENETRANCE_COLUMNS = ["n_g0", "n_g1", "n_g2", "penetrance_g0", "penetrance_g1", "penetrance_g2",
                       "odds_ratio_carrier"]


def realised_penetrance(gt, case):
    """Realised penetrance of a causal variant in the simulated cohort.

    ``gt`` are the genotypes (0/1/2 copies of the minor allele) and ``case`` the 0/1 status.
    Returns the number of individuals and the proportion of cases for each genotype, and the odds
    ratio for carrying at least one minor allele versus none. Values that cannot be computed
    (empty genotype class, zero cell) are None.
    """
    g = np.rint(np.asarray(gt)).astype(int)
    out = {}
    for k in (0, 1, 2):
        m = g == k
        out[f"n_g{k}"] = int(m.sum())
        out[f"penetrance_g{k}"] = float(case[m].mean()) if m.any() else None
    car, non = case[g >= 1], case[g == 0]
    a, b, c, d = car.sum(), len(car) - car.sum(), non.sum(), len(non) - non.sum()
    out["odds_ratio_carrier"] = float(a * d / (b * c)) if min(b, c) > 0 and len(car) and len(non) else None
    return out


def simulate_phenotype(bgen, variants, S, rng):
    """y = sum(effect * genotype) + per-individual noise; returns region, variants table, y."""
    for label, val in (("h2", S.h2), ("prevalence", S.prevalence)):
        if val is not None and not 0 < val < 1:
            raise ValueError(f"{label} must be strictly between 0 and 1, got {val}")
    rows = []
    genotypes = []
    y = np.zeros(bgen.nb_samples)
    for name in variants["selected_variants"]:
        variant = bgen.get_variant(name)[0]
        info = variant[0]
        maf = get_maf(variant)
        kind = classify_maf(maf, S.threshold)
        if kind == "rare":
            eff = rng.normal(S.rare_eff_mean, S.rare_eff_std_dev)
        else:
            eff = rng.normal(S.common_eff_mean, S.common_eff_std_dev)
        if S.alpha is not None:
            eff *= (2.0 * maf * (1.0 - maf)) ** (S.alpha / 2.0)
        rows.append({"variant_name": info.name, "chr": info.chrom, "pos": variant_position(info),
                     "type": kind, "eff": float(eff), "maf": maf})
        gt = fix_gt(variant[1])
        genotypes.append(gt)
        y = y + eff * gt
    columns = ["variant_name", "chr", "pos", "type", "eff", "maf"]
    if S.h2 is not None:
        sd_g = y.std()
        if sd_g == 0:
            raise ValueError("Genetic value has zero variance; cannot scale to the requested h2.")
        scale = np.sqrt(S.h2) / sd_g
        for r in rows:
            r["eff_scaled"] = r["eff"] * scale
        columns.append("eff_scaled")
        y = (y - y.mean()) * scale + rng.normal(0.0, np.sqrt(1.0 - S.h2), size=y.shape[0])
    else:
        y = y + rng.normal(S.err_mean, S.err_sd, size=y.shape[0])
    if S.prevalence is not None:
        y = (y > np.quantile(y, 1.0 - S.prevalence)).astype(int)
        for r, gt in zip(rows, genotypes):
            r.update(realised_penetrance(gt, y))
        columns += _PENETRANCE_COLUMNS
    table = pd.DataFrame(rows, columns=columns)
    for c in _PENETRANCE_COLUMNS:
        if c in table:
            table[c] = table[c].astype(object).where(table[c].notna(), None)
    return {"region": variants["region"], "variants_data": table, "y": y}
