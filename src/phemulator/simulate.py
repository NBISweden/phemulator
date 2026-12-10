"""Core simulation logic: MAF handling, region validation, variant selection, phenotypes."""
import sys

import numpy as np
import pandas as pd

from . import classes as cls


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


def class_specs(S):
    """Normalised class definitions of ``S``, or None in the default rare/common mode."""
    return cls.normalise_classes(S.classes) if S.classes else None


def validate_regions(bgen, regions, S, annotation=None):
    """Scan the BGEN once and return regions with enough rare and common variants (or, with
    ``S.classes``, enough eligible variants for every class)."""
    specs = class_specs(S)
    if specs:
        for region in regions:
            region["class_counts"] = {c["name"]: 0 for c in specs}
    chrom, position = None, None
    while True:
        try:
            variant = bgen.next()
            chrom = variant[0].chrom
            position = variant_position(variant[0])
            if position is None:
                continue
            if specs:
                label = cls.annotation_label(variant[0], annotation, position) if annotation else None
                hits = cls.eligible_classes(specs, label, get_maf(variant))
                for region in regions:
                    if region["chromosome"] == chrom and region["start"] <= position <= region["stop"]:
                        for i in hits:
                            region["class_counts"][specs[i]["name"]] += 1
                        if all(region["class_counts"][c["name"]] >= c["num"] for c in specs):
                            region["is_valid"] = "yes"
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
            if "unphased" in str(e).lower():
                sys.exit(f"{e}\nThe BGEN holds phased genotypes, which pybgen cannot read. Erase the phase "
                         "first, e.g. `plink2 --pfile x --make-pgen erase-phase --out y` followed by "
                         "`plink2 --pfile y --export bgen-1.2 bits=8 --out z`, or use a VCF.")
            sys.stderr.write(f"ERROR. Chromosome {chrom}, position {position}: {e}. Skipping over...\n")
    return [r for r in regions if r["is_valid"] != "no"]


def select_variants(bgen, region, S, rng, annotation=None):
    """Randomly pick ``num_rare`` rare and ``num_common`` common variants in a region (or ``num``
    variants for every class of ``S.classes``)."""
    specs = class_specs(S)
    if specs:
        pools = [[] for _ in specs]
        for variant in bgen.iter_variants_in_region(region["chromosome"], region["start"], region["stop"]):
            label = (cls.annotation_label(variant[0], annotation, variant_position(variant[0]))
                     if annotation else None)
            for i in cls.eligible_classes(specs, label, get_maf(variant)):
                pools[i].append((str(variant[0].name), label))
        try:
            names, classes, labels = cls.select_from_pools(specs, pools, rng)
        except ValueError as exc:
            raise ValueError(f"Region {region['region_name']}: {exc}") from None
        return {"region": region, "selected_variants": names, "classes": classes, "labels": labels}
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


def load_base_phenotype(path, column, samples, iid_column="IID"):
    """Real phenotype aligned to ``samples`` (NaN where an individual has no value)."""
    t = pd.read_csv(path, sep=None, engine="python")
    for c in (iid_column, column):
        if c not in t.columns:
            raise ValueError(f"{path}: column {c!r} not found (columns: {', '.join(map(str, t.columns))})")
    t = t.drop_duplicates(iid_column).set_index(t[iid_column].astype(str))
    base = pd.to_numeric(t[column], errors="coerce").reindex([str(x) for x in samples]).to_numpy(float)
    n_ok = int(np.isfinite(base).sum())
    if n_ok == 0:
        raise ValueError(f"{path}: none of the {len(samples)} genotyped individuals has a value in "
                         f"{column!r} (check --pheno_iid_column)")
    if n_ok < len(samples):
        print(f"Real phenotype available for {n_ok} of {len(samples)} individuals; the rest get NA.")
    if np.nanstd(base) == 0:
        raise ValueError(f"{path}: the phenotype {column!r} is constant")
    return base


def code_genotype(gt, coding):
    """Genotype as it enters the genetic value (``coding``: see :func:`phemulator.classes.parse_coding`)."""
    if coding == "additive":
        return gt
    return np.asarray(cls.coding_values(coding))[gt]


def variance_partition(coded, genotypes, g):
    """Split the variance of the genetic value ``g`` into additive, dominance and epistatic shares.

    The shares are realised in the cohort: the genetic value is regressed on the centred 0/1/2
    genotypes of the causal variants (additive share), then on the heterozygote indicators as well
    (the increase is the dominance share); what no single-locus function explains is attributed to
    interactions. Returns None when the genetic value has no variance.
    """
    g = np.asarray(g, dtype=float)
    total = float(np.var(g))
    if total <= 0 or not np.isfinite(total):
        return None
    gc = g - g.mean()
    add = np.column_stack([np.asarray(x, dtype=float) - np.mean(x) for x in genotypes])
    het = np.column_stack([(np.asarray(x) == 1).astype(float) - np.mean(np.asarray(x) == 1)
                           for x in genotypes])

    def r2(design):
        coef = np.linalg.lstsq(design, gc, rcond=None)[0]
        return float(np.clip(np.var(design @ coef) / total, 0.0, 1.0))
    r_add, r_full = r2(add), r2(np.hstack([add, het]))
    return {"additive": r_add, "dominance": max(r_full - r_add, 0.0), "epistasis": max(1.0 - r_full, 0.0)}


def ascertain(y, n_cases, n_controls, rng):
    """Keep ``n_cases`` cases and ``n_controls`` controls (random); everyone else becomes NaN."""
    cases, controls = np.flatnonzero(y == 1), np.flatnonzero(y == 0)
    if len(cases) < n_cases or len(controls) < n_controls:
        raise ValueError(f"cannot ascertain {n_cases} cases and {n_controls} controls: the cohort has "
                         f"{len(cases)} cases and {len(controls)} controls")
    out = np.full(len(y), np.nan)
    out[rng.choice(cases, n_cases, replace=False)] = 1.0
    out[rng.choice(controls, n_controls, replace=False)] = 0.0
    return out


def simulate_phenotype(bgen, variants, S, rng, base=None, background=None, confounder=None):
    """y = sum(effect * genotype) + per-individual noise; returns region, variants table, y.

    With ``base`` (a real phenotype aligned to the samples, see :func:`load_base_phenotype`) the
    introduced genetic value is added to it instead of to simulated noise (spike-in mode).
    """
    if background is not None:
        if S.h2 is None:
            raise ValueError("--h2_background needs --h2")
        if base is not None:
            raise ValueError("--kinship_file cannot be combined with --phenotype_file "
                             "(a real phenotype already carries its relatedness)")
        if not 0 <= S.h2_background < 1 - S.h2:
            raise ValueError("h2 + h2_background must be below 1")
    if confounder is not None:
        if S.h2 is None or base is not None or S.penetrance is not None:
            raise ValueError("--h2_confound needs --h2 and cannot be combined with --phenotype_file "
                             "or --penetrance")
        bg = S.h2_background if background is not None else 0.0
        if not 0 < S.h2_confound < 1 - S.h2 - bg:
            raise ValueError("h2 + h2_background + h2_confound must be below 1")
    if base is not None and S.prevalence is not None:
        raise ValueError("spike-in on a real phenotype cannot be combined with --prevalence")
    for label, val in (("h2", S.h2), ("prevalence", S.prevalence)):
        if val is not None and not 0 < val < 1:
            raise ValueError(f"{label} must be strictly between 0 and 1, got {val}")
    for label, val in (("rare_protective_fraction", S.rare_protective_fraction),
                       ("common_protective_fraction", S.common_protective_fraction)):
        if not 0 <= val <= 1:
            raise ValueError(f"{label} must be between 0 and 1, got {val}")
    for label, val in (("rare_coding", S.rare_coding), ("common_coding", S.common_coding)):
        if not S.classes:
            try:
                cls.parse_coding(val)
            except ValueError as exc:
                raise ValueError(f"{label}: {exc}") from None
    epistasis = cls.normalise_epistasis(S.epistasis)
    if epistasis and S.penetrance is not None:
        raise ValueError("epistasis cannot be combined with --penetrance (the genetic value is not used)")
    if S.penetrance is not None:
        if not 0 < S.penetrance <= 1 or not 0 <= S.phenocopy < 1:
            raise ValueError("penetrance must be in (0, 1] and phenocopy in [0, 1)")
        if S.prevalence is not None or S.h2 is not None or background is not None or base is not None:
            raise ValueError("a Mendelian trait (--penetrance) cannot be combined with --prevalence, "
                             "--h2, a background or --phenotype_file")
    if S.n_cases or S.n_controls:
        if not (S.n_cases > 0 and S.n_controls > 0):
            raise ValueError("n_cases and n_controls must both be positive")
        if not S.binary:
            raise ValueError("--n_cases/--n_controls need a binary trait (--prevalence or --penetrance)")
    specs = {c["name"]: c for c in class_specs(S)} if S.classes else None
    if specs:
        signed = any(c["protective_fraction"] > 0 for c in specs.values())
    else:
        signed = S.rare_protective_fraction > 0 or S.common_protective_fraction > 0
    rows = []
    genotypes = []
    coded = []
    codings = []
    y = np.zeros(bgen.nb_samples)
    for n_var, name in enumerate(variants["selected_variants"]):
        variant = bgen.get_variant(name)[0]
        info = variant[0]
        maf = get_maf(variant)
        kind = classify_maf(maf, S.threshold)
        coding = S.rare_coding if kind == "rare" else S.common_coding
        if specs:
            spec = specs[variants["classes"][n_var]]
            kind, coding = spec["name"], spec["coding"]
            eff = rng.normal(spec["eff_mean"], spec["eff_std_dev"])
            frac = spec["protective_fraction"]
        elif kind == "rare":
            eff = rng.normal(S.rare_eff_mean, S.rare_eff_std_dev)
            frac = S.rare_protective_fraction
        else:
            eff = rng.normal(S.common_eff_mean, S.common_eff_std_dev)
            frac = S.common_protective_fraction
        protective = False
        if frac > 0:            # no random number is drawn when off, so seeded runs are unchanged
            protective = bool(rng.random() < frac)
            if protective:
                eff = -eff
        if S.alpha is not None:
            eff *= (2.0 * maf * (1.0 - maf)) ** (S.alpha / 2.0)
        row = {"variant_name": info.name, "chr": info.chrom, "pos": variant_position(info),
               "type": kind, "eff": float(eff), "maf": maf}
        if specs:
            row["annotation"] = variants["labels"][n_var]
        if signed:
            row["protective"] = protective
        rows.append(row)
        gt = fix_gt(variant[1])
        genotypes.append(gt)
        coding = cls.parse_coding(coding)
        codings.append(coding)
        coded.append(code_genotype(gt, coding))
        y = y + eff * coded[-1]
    pairs = []
    for spec in epistasis:             # drawn after the main effects, so those do not change
        pool = [i for i, r in enumerate(rows) if spec["among"] is None or r["type"] in spec["among"]]
        taken = {(q["a"], q["b"]) for q in pairs}
        free = [(a, b) for k, a in enumerate(pool) for b in pool[k + 1:]
                if (rows[a]["variant_name"], rows[b]["variant_name"]) not in taken]
        if len(free) < spec["num"]:
            raise ValueError(f"epistasis: {len(free)} variant pair(s) available, {spec['num']} requested "
                             "(a pair needs two causal variants of the chosen classes)")
        chosen = rng.choice(len(free), size=spec["num"], replace=False)
        effs = rng.normal(spec["eff_mean"], spec["eff_std_dev"], size=spec["num"])
        for k, e in zip(chosen, effs):
            a, b = free[int(k)]
            pairs.append({"a": rows[a]["variant_name"], "b": rows[b]["variant_name"], "eff": float(e)})
            y = y + e * coded[a] * coded[b]
    nonadditive = bool(pairs) or any(c != "additive" for c in codings)
    partition = variance_partition(coded, genotypes, y) if nonadditive else None
    if nonadditive:
        for r, c in zip(rows, codings):
            r["coding"] = c
    columns = (["variant_name", "chr", "pos", "type", "eff", "maf"] + (["annotation"] if specs else [])
               + (["protective"] if signed else []) + (["coding"] if nonadditive else []))
    introduced_fraction = None
    if base is not None:
        ok = np.isfinite(base)
        if S.h2 is not None:
            sd_g = y[ok].std()
            if sd_g == 0:
                raise ValueError("Genetic value has zero variance; cannot scale to the requested h2.")
            zb = (base - base[ok].mean()) / base[ok].std()
            introduced = np.sqrt(S.h2) * (y - y[ok].mean()) / sd_g
            for r in rows + pairs:            # effects in standard deviations of the final phenotype
                r["eff_scaled"] = r["eff"] * np.sqrt(S.h2) / sd_g
            columns.append("eff_scaled")
            y_out = np.sqrt(1.0 - S.h2) * zb + introduced
        else:
            introduced = y - y[ok].mean()        # raw effects, in the units of the real phenotype
            y_out = base + introduced
        y_out[~ok] = np.nan
        introduced_fraction = float(np.var(introduced[ok]) / np.var(y_out[ok]))
        y = y_out
    elif S.penetrance is not None:
        carrier = np.any(np.array(genotypes) > 0, axis=0)
        y = (rng.random(y.shape[0]) < np.where(carrier, S.penetrance, S.phenocopy)).astype(int)
    elif S.h2 is not None:
        sd_g = y.std()
        if sd_g == 0:
            raise ValueError("Genetic value has zero variance; cannot scale to the requested h2.")
        scale = np.sqrt(S.h2) / sd_g
        for r in rows + pairs:
            r["eff_scaled"] = r["eff"] * scale
        columns.append("eff_scaled")
        h2_bg = S.h2_background if background is not None else 0.0
        h2_cf = S.h2_confound if confounder is not None else 0.0
        y = (y - y.mean()) * scale + rng.normal(0.0, np.sqrt(1.0 - S.h2 - h2_bg - h2_cf), size=y.shape[0])
        if background is not None:
            y = y + np.sqrt(h2_bg) * background.draw(rng)
        if confounder is not None:
            c, weights = confounder.draw(rng)
            y = y + np.sqrt(h2_cf) * c
            confounder_out = {"confounder_weights": [float(w) for w in weights],
                              "confounder_share": float(h2_cf * np.var(c) / np.var(y))}
    else:
        y = y + rng.normal(S.err_mean, S.err_sd, size=y.shape[0])
    if S.prevalence is not None:
        y = (y > np.quantile(y, 1.0 - S.prevalence)).astype(int)
    if S.binary:
        for r, gt in zip(rows, genotypes):
            r.update(realised_penetrance(gt, y))
        columns += _PENETRANCE_COLUMNS
        if S.n_cases:
            y = ascertain(y, S.n_cases, S.n_controls, rng)
    table = pd.DataFrame(rows, columns=columns)
    for c in _PENETRANCE_COLUMNS:
        if c in table:
            table[c] = table[c].astype(object).where(table[c].notna(), None)
    out = {"region": variants["region"], "variants_data": table, "y": y}
    if introduced_fraction is not None:
        out["introduced_fraction"] = introduced_fraction
    if partition is not None:
        out["variance_partition"] = partition
    if confounder is not None:
        out.update(confounder_out)
    if pairs:
        out["epistatic_pairs"] = pairs
    return out
