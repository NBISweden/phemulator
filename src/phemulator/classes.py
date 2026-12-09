"""Variant classes defined by an annotation table and/or a MAF range.

Instead of the fixed rare/common pair, ``--class`` (or a ``classes`` list in the configuration)
defines any number of classes, each with its own number of causal variants and effect
distribution. A variant belongs to a class when its annotation label is one of the class labels
(if the class has labels) and its MAF is above ``maf_min`` and at most ``maf_max``.

Annotation table (``--annotation_file``, CSV or TSV): one row per annotated variant, with a
``class`` column (any label, for example ``lof``, ``missense``, ``synonymous``, ``enhancer``) and
either a ``variant_id`` column matching the variant ids of the genotype file or ``chrom`` and
``pos`` columns. Variants that are not in the table have no label; a class with the label
``unannotated`` selects them.
"""
import numpy as np
import pandas as pd

NAMED_CODINGS = {"additive": (0.0, 1.0, 2.0), "dominant": (0.0, 1.0, 1.0), "recessive": (0.0, 0.0, 1.0)}
CODINGS = tuple(NAMED_CODINGS)
_FIELDS = {"name", "num", "label", "maf_min", "maf_max", "eff_mean", "eff_std_dev",
           "protective_fraction", "coding"}
_ALIASES = {"eff_sd": "eff_std_dev", "labels": "label"}
UNANNOTATED = "unannotated"


def parse_coding(value):
    """Canonical genotype coding: a name (additive, dominant, recessive) or three genotype values.

    The values are those of genotypes 0, 1 and 2 (copies of the effect allele) in the genetic value,
    written ``0:1:0`` (overdominant), ``0:0.5:1`` ... or given as a list of three numbers. A triplet
    that equals a named coding is returned under its name.
    """
    if isinstance(value, str) and value.strip() in NAMED_CODINGS:
        return value.strip()
    try:
        parts = value.replace(":", " ").split() if isinstance(value, str) else list(value)
        vals = tuple(float(x) for x in parts)
    except (TypeError, ValueError):
        vals = ()
    if len(vals) != 3 or not all(np.isfinite(vals)):
        raise ValueError(f"coding {value!r}: use additive, dominant, recessive or three genotype "
                         "values such as 0:1:0")
    if vals[0] == vals[1] == vals[2]:
        raise ValueError(f"coding {value!r}: the three values must not all be equal")
    for name, named in NAMED_CODINGS.items():
        if vals == named:
            return name
    return ":".join(format(v, "g") for v in vals)


def coding_values(coding):
    """The three genotype values (for 0, 1, 2 copies) of a coding."""
    c = parse_coding(coding)
    return NAMED_CODINGS.get(c) or tuple(float(x) for x in c.split(":"))


def normalise_epistasis(entries):
    """Validate epistasis definitions (a list of dicts); returns a list of dicts."""
    out = []
    for e in entries or []:
        e = {_ALIASES.get(k, k): v for k, v in dict(e).items()}
        unknown = sorted(set(e) - {"num", "eff_mean", "eff_std_dev", "among"})
        if unknown:
            raise ValueError(f"epistasis: unknown field(s) {', '.join(unknown)}")
        among = e.get("among")
        if isinstance(among, str):
            among = [x.strip() for x in among.split("|") if x.strip()]
        try:
            spec = {"num": int(float(e.get("num", 1))), "eff_mean": float(e.get("eff_mean", 1.0)),
                    "eff_std_dev": float(e.get("eff_std_dev", 0.1)), "among": list(among) if among else None}
        except (TypeError, ValueError):
            raise ValueError("epistasis: num, eff_mean and eff_std_dev must be numbers") from None
        if spec["num"] < 1 or spec["eff_std_dev"] < 0:
            raise ValueError("epistasis: num must be >= 1 and eff_std_dev >= 0")
        out.append(spec)
    return out


def normalise_classes(classes):
    """Validate and complete class definitions (a list of dicts); returns a list of dicts."""
    if not classes:
        raise ValueError("classes: at least one class is required")
    out, names = [], set()
    for c in classes:
        c = {_ALIASES.get(k, k): v for k, v in dict(c).items()}
        unknown = sorted(set(c) - _FIELDS)
        if unknown:
            raise ValueError(f"class {c.get('name', '?')!r}: unknown field(s) {', '.join(unknown)}")
        name = str(c.get("name", "")).strip()
        if not name or name in names:
            raise ValueError(f"class names must be non-empty and unique (got {name!r})")
        names.add(name)
        labels = c.get("label")
        if isinstance(labels, str):
            labels = [x.strip() for x in labels.split("|") if x.strip()]
        spec = {"name": name, "num": int(c.get("num", 1)),
                "label": list(labels) if labels else None,
                "maf_min": float(c.get("maf_min", 0.0)), "maf_max": float(c.get("maf_max", 0.5)),
                "eff_mean": float(c.get("eff_mean", 1.0)), "eff_std_dev": float(c.get("eff_std_dev", 0.1)),
                "protective_fraction": float(c.get("protective_fraction", 0.0)),
                "coding": c.get("coding", "additive")}
        if spec["num"] < 0:
            raise ValueError(f"class {name!r}: num must be >= 0")
        if not 0 <= spec["maf_min"] < spec["maf_max"] <= 0.5:
            raise ValueError(f"class {name!r}: need 0 <= maf_min < maf_max <= 0.5")
        if not 0 <= spec["protective_fraction"] <= 1:
            raise ValueError(f"class {name!r}: protective_fraction must be between 0 and 1")
        try:
            spec["coding"] = parse_coding(spec["coding"])
        except ValueError as exc:
            raise ValueError(f"class {name!r}: {exc}") from None
        out.append(spec)
    if sum(s["num"] for s in out) < 1:
        raise ValueError("classes: choose at least one causal variant")
    return out


def parse_class_option(text):
    """``name=lof,num=2,label=lof|stop,eff_mean=1.5,maf_max=0.05`` -> dict."""
    out = {}
    for part in text.split(","):
        key, sep, value = part.partition("=")
        if not sep:
            raise ValueError(f"--class: expected key=value, got {part!r}")
        out[key.strip()] = value.strip()
    return out


def load_annotation(path):
    """Annotation table -> ({variant_id: label}, {(chrom, pos): label})."""
    t = pd.read_csv(path, sep=None, engine="python", dtype=str)
    t.columns = [c.strip().lstrip("#").lower() for c in t.columns]
    if "class" not in t.columns:
        raise ValueError(f"{path}: needs a 'class' column (columns: {', '.join(t.columns)})")
    t = t.dropna(subset=["class"])
    by_id, by_pos = {}, {}
    id_col = next((c for c in ("variant_id", "id", "variant", "rsid") if c in t.columns), None)
    if id_col:
        by_id = dict(zip(t[id_col].astype(str), t["class"].astype(str)))
    if "chrom" in t.columns and "pos" in t.columns:
        by_pos = {(str(c), int(p)): lab for c, p, lab in
                  zip(t["chrom"], t["pos"], t["class"].astype(str))}
    if not by_id and not by_pos:
        raise ValueError(f"{path}: needs a 'variant_id' column or 'chrom' and 'pos' columns")
    return by_id, by_pos


def annotation_label(info, annotation, pos):
    """Label of a variant, or None when it is not in the table."""
    by_id, by_pos = annotation
    if info.name in by_id:
        return by_id[info.name]
    if pos is not None and (str(info.chrom), int(pos)) in by_pos:
        return by_pos[(str(info.chrom), int(pos))]
    return None


def eligible_classes(specs, label, maf):
    """Indices of the classes a variant with this label and MAF can be drawn for."""
    if not maf > 0:
        return []
    hits = []
    for i, c in enumerate(specs):
        if not c["maf_min"] < maf <= c["maf_max"]:
            continue
        if c["label"] is not None:
            want = c["label"]
            if not ((label is None and UNANNOTATED in want) or (label is not None and label in want)):
                continue
        hits.append(i)
    return hits


def select_from_pools(specs, pools, rng):
    """Choose ``num`` variants for each class in turn from its pool, never reusing a variant.

    ``pools[i]`` lists (name, label) pairs eligible for class ``i``. Returns (names, classes, labels).
    """
    chosen, classes, labels, used = [], [], [], set()
    for spec, pool in zip(specs, pools):
        free = [p for p in pool if p[0] not in used]
        if len(free) < spec["num"]:
            raise ValueError(f"class {spec['name']!r}: {len(free)} eligible variant(s), "
                             f"{spec['num']} requested")
        if spec["num"] == 0:
            continue
        idx = rng.choice(len(free), size=spec["num"], replace=False)
        for i in idx:
            name, label = free[int(i)]
            used.add(name)
            chosen.append(name)
            classes.append(spec["name"])
            labels.append(label)
    return chosen, classes, labels

