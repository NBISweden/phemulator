"""Command-line interface."""
import argparse
import json
import os
import sys
import time
from dataclasses import fields
from datetime import datetime

import numpy as np
import pandas as pd

from . import __version__, classes
from .bed import read_bed_file
from .confound import PCConfounder
from .genotypes import open_genotypes
from .kinship import KinshipSampler, VariantBackground, read_background_variants, read_kinship
from .settings import Settings
from .simulate import load_base_phenotype, select_variants, simulate_phenotype, validate_regions

SCHEMA_VERSION = 2  # 1: files written before this key existed; 2: adds schema_version


def build_parser():
    d = Settings()
    p = argparse.ArgumentParser(prog="phemulator", description="Simulate phenotypes on real genotypes.")
    p.add_argument("--version", action="version", version=f"%(prog)s {__version__}")
    p.add_argument("--name", default=d.name, help="Name of the simulation.")
    p.add_argument("--bed_regions_path", default=d.bed_regions_path, help="Path to the BED file.")
    p.add_argument("--config", help="JSON file with settings (same names as the options below). "
                   "Command-line options override it. A phemulator output .json can be used as is "
                   "to reproduce a run. The Shiny explorer exports such a file.")
    p.add_argument("--bgen_file_path", default=d.bgen_file_path,
                   help="Path to the BGEN file (required, here or in --config).")
    p.add_argument("--threshold", type=float, default=d.threshold, help="MAF threshold rare vs. common.")
    p.add_argument("--my_chr", default=d.my_chr, help='Chromosome of interest or "all".')
    p.add_argument("--num_common", type=int, default=d.num_common, help="Common causal variants.")
    p.add_argument("--num_rare", type=int, default=d.num_rare, help="Rare causal variants.")
    p.add_argument("--rare_eff_mean", type=float, default=d.rare_eff_mean)
    p.add_argument("--rare_eff_std_dev", type=float, default=d.rare_eff_std_dev)
    p.add_argument("--common_eff_mean", type=float, default=d.common_eff_mean)
    p.add_argument("--common_eff_std_dev", type=float, default=d.common_eff_std_dev)
    p.add_argument("--rare_protective_fraction", type=float, default=d.rare_protective_fraction,
                   help="Probability (0-1) that a rare variant's effect has its sign reversed "
                        "(protective). Default 0: effects keep the sign they were drawn with.")
    p.add_argument("--common_protective_fraction", type=float, default=d.common_protective_fraction,
                   help="Same for common variants.")
    p.add_argument("--err_mean", type=float, default=d.err_mean, help="Mean of per-individual noise.")
    p.add_argument("--err_sd", type=float, default=d.err_sd, help="Std. dev. of per-individual noise.")
    p.add_argument("--num_sim", type=int, default=d.num_sim, help="Number of simulations.")
    p.add_argument("--n_null", type=int, default=d.n_null,
                   help="Also write this many null phenotypes (permuted simulated phenotypes) to "
                        "*.null.csv / *.null.pheno, for calibration with `phemulator score`.")
    p.add_argument("--phenotype_file", default=d.phenotype_file,
                   help="Spike-in mode: CSV/TSV with a real phenotype; the introduced genetic value is "
                        "added to it (needs --pheno_column; with --h2 the introduced part explains h2 of "
                        "the variance of the result, otherwise raw effects are added).")
    p.add_argument("--pheno_column", default=d.pheno_column, help="Column of the real phenotype.")
    p.add_argument("--pheno_iid_column", default=d.pheno_iid_column,
                   help="Column with individual ids matching the BGEN samples (default IID).")
    p.add_argument("--kinship_file", default=d.kinship_file,
                   help="Kinship/relationship matrix (PLINK 2 --make-rel output, or square CSV/TSV with "
                        "ids as header and first column). With --h2_background adds a polygenic "
                        "background shared among relatives.")
    p.add_argument("--background_variants", type=int, default=d.background_variants,
                   help="Alternative to --kinship_file: build the background from this many random "
                        "variants (normal effects on standardised genotypes).")
    p.add_argument("--background_chr", default=d.background_chr,
                   help="Chromosomes the background variants are drawn from (comma-separated, "
                        "default all).")
    p.add_argument("--h2_confound", type=float, default=d.h2_confound,
                   help="Share of the variance that follows the genotype principal components "
                        "(confounding by population structure; needs --h2 and --confound_pcs; "
                        "h2 + h2_background + h2_confound < 1). Writes <name>.pcs.txt.")
    p.add_argument("--confound_pcs", type=int, default=d.confound_pcs,
                   help="Number of principal components the confounder is built from.")
    p.add_argument("--confound_variants", type=int, default=d.confound_variants,
                   help="Random variants the principal components are computed from (default 10000).")
    p.add_argument("--confound_chr", default=d.confound_chr,
                   help="Chromosomes these variants are drawn from (default all).")
    p.add_argument("--confound_ld_prune", type=float, default=d.confound_ld_prune,
                   help="LD-prune the variants at this r^2 before the PCA (0 = off, default). Makes the "
                        "PCs reflect ancestry rather than local LD, as in a standard PCA.")
    p.add_argument("--h2_background", type=float, default=d.h2_background,
                   help="Share of the variance explained by the kinship background (needs --h2 and "
                        "--kinship_file; h2 + h2_background < 1).")
    p.add_argument("--mask_causal", action="store_true", default=d.mask_causal,
                   help="Also write <name>.causal_variants.txt (variant ids, one per line, for "
                        "`plink2 --exclude`) to analyse without the causal variants.")
    p.add_argument("--out", default=d.out, help="Output directory (created if missing).")
    p.add_argument("--seed", type=int, default=d.seed, help="Random seed for reproducibility.")
    p.add_argument("--h2", type=float, default=d.h2,
                   help="Target variance explained (0-1); overrides err_mean/err_sd and rescales effects.")
    p.add_argument("--prevalence", type=float, default=d.prevalence,
                   help="Make the trait binary: this fraction of individuals (top liability) are cases.")
    p.add_argument("--penetrance", type=float, default=d.penetrance,
                   help="Mendelian binary trait: carriers of any causal allele are cases with this "
                        "probability (non-carriers: --phenocopy). Excludes --h2/--prevalence.")
    p.add_argument("--phenocopy", type=float, default=d.phenocopy,
                   help="Case probability of non-carriers in the Mendelian mode (default 0).")
    p.add_argument("--n_cases", type=int, default=d.n_cases,
                   help="Ascertainment: sample this many cases (with --n_controls) per binary "
                        "phenotype; the rest of the cohort gets NA.")
    p.add_argument("--n_controls", type=int, default=d.n_controls, help="See --n_cases.")
    p.add_argument("--rare_coding", default=d.rare_coding, type=_coding_arg, metavar="CODING",
                   help="Genotype coding of rare causal variants in the genetic value: additive, dominant, "
                        "recessive, or the values of genotypes 0/1/2 as 0:1:0 (overdominant), 0:0.5:1, ...")
    p.add_argument("--common_coding", default=d.common_coding, type=_coding_arg, metavar="CODING",
                   help="Same for common variants.")
    p.add_argument("--epistasis", dest="epistasis", action="append", type=_class_arg, default=None,
                   metavar="SPEC",
                   help="Interaction between pairs of causal variants, repeatable: num=1,eff_mean=0.5,"
                        "eff_std_dev=0.1,among=common (classes the pair is drawn from, `|`-separated; "
                        "default all). The coded genotypes of the pair multiply.")
    p.add_argument("--annotation_file", default=d.annotation_file,
                   help="CSV/TSV with a `class` label per variant (columns variant_id, or chrom and pos).")
    p.add_argument("--class", dest="classes", action="append", type=_class_arg, default=None,
                   metavar="SPEC",
                   help="Variant class, repeatable; replaces the rare/common pair. "
                        "SPEC: name=lof,num=2,label=lof|stop,maf_max=0.05,eff_mean=1.5,eff_std_dev=0.2,"
                        "protective_fraction=0.1,coding=additive (label and maf_* optional).")
    p.add_argument("--alpha", type=float, default=d.alpha,
                   help="Scale each effect by (2p(1-p))^(alpha/2), p = allele frequency; "
                        "-1 gives every variant about the same variance. Default: off.")
    return p


def _coding_arg(text):
    try:
        return classes.parse_coding(text)
    except ValueError as exc:
        raise argparse.ArgumentTypeError(str(exc)) from None


def _class_arg(text):
    if isinstance(text, dict):
        return text
    try:
        return classes.parse_class_option(text)
    except ValueError as exc:
        raise argparse.ArgumentTypeError(str(exc)) from None


def load_config(path):
    """Read settings from JSON: a flat object, or a phemulator output file (its "settings" block)."""
    with open(path) as fh:
        cfg = json.load(fh)
    if isinstance(cfg, dict) and isinstance(cfg.get("settings"), dict):
        cfg = cfg["settings"]
    if not isinstance(cfg, dict):
        raise ValueError("expected a JSON object")
    unknown = sorted(set(cfg) - {f.name for f in fields(Settings)})
    if unknown:
        raise ValueError("unknown setting(s): " + ", ".join(unknown))
    return cfg


def apply_config(parser, cfg):
    """Use ``cfg`` as parser defaults (so explicit command-line options win), type-checked."""
    types = {a.dest: a.type for a in parser._actions}
    for key, value in cfg.items():
        convert = types.get(key)
        if key in ("classes", "epistasis"):
            continue                       # a list of class definitions, validated when the run starts
        if value is not None and convert is not None:
            if convert is int and isinstance(value, float) and not value.is_integer():
                parser.error(f"--config: {key} must be an integer, got {value}")
            try:
                cfg[key] = convert(value)
            except (TypeError, ValueError, argparse.ArgumentTypeError):
                parser.error(f"--config: invalid value for {key}: {value!r}")
    parser.set_defaults(**cfg)


def write_pheno(path, phenos, binary):
    """PLINK2-style phenotype file (#IID + one column per simulation); binary is coded 1=control, 2=case."""
    out = phenos.rename(columns={"IID": "#IID"}).copy()
    if binary:
        out.iloc[:, 1:] = out.iloc[:, 1:] + 1
    out.to_csv(path, sep="\t", index=False, na_rep="NA")


def run(S):
    """Run the simulation for settings ``S``; returns (json_path, csv_path)."""

    rng = np.random.default_rng(S.seed)
    os.makedirs(S.out, exist_ok=True)
    if not S.name:
        S.name = "_".join(["simulation", os.path.basename(S.bgen_file_path),
                           os.path.basename(S.bed_regions_path), datetime.now().strftime("%m-%d-%Y")])

    regions = read_bed_file(S.bed_regions_path, S.my_chr)
    print(f"Read {len(regions)} region(s) from {S.bed_regions_path}.")
    with open_genotypes(S.bgen_file_path) as bgen:
        annotation = None
        if S.annotation_file:
            try:
                annotation = classes.load_annotation(S.annotation_file)
            except (OSError, ValueError) as exc:
                sys.exit(f"--annotation_file: {exc}")
        t = time.time()
        valid = validate_regions(bgen, regions, S, annotation)
        print(f"Validated regions in {time.time() - t:.2f}s; {len(valid)} match the criteria.")
        if not valid:
            sys.exit("No region satisfies the simulation criteria (num_common/num_rare/threshold).")
        samples = list(bgen.samples)
        base = None
        if S.phenotype_file:
            if not S.pheno_column:
                sys.exit("--phenotype_file needs --pheno_column")
            try:
                base = load_base_phenotype(S.phenotype_file, S.pheno_column, samples, S.pheno_iid_column)
            except (OSError, ValueError) as exc:
                sys.exit(f"--phenotype_file: {exc}")
        background = None
        if S.h2_background > 0 or S.kinship_file or S.background_variants:
            if S.kinship_file and S.background_variants:
                sys.exit("give either --kinship_file or --background_variants, not both")
            if not (S.h2_background > 0 and (S.kinship_file or S.background_variants > 0)):
                sys.exit("--h2_background (> 0) must be given together with --kinship_file or "
                         "--background_variants")
            if S.h2 is None or S.h2 + S.h2_background >= 1:
                sys.exit("--h2_background needs --h2, with h2 + h2_background < 1")
            if S.phenotype_file:
                sys.exit("a background cannot be combined with --phenotype_file")
            try:
                if S.kinship_file:
                    background = KinshipSampler(read_kinship(S.kinship_file, samples))
                    print(f"Kinship background: {background.n} individuals, h2_background = "
                          f"{S.h2_background} ({100 * background.clipped_fraction:.2f}% negative "
                          "eigenvalue mass set to 0).")
                else:
                    background = VariantBackground(read_background_variants(
                        S.bgen_file_path, S.background_variants, S.background_chr, rng))
                    print(f"Background from {background.n_variants} random variants, "
                          f"h2_background = {S.h2_background}.")
            except (OSError, ValueError) as exc:
                sys.exit(f"background: {exc}")
        confounder = None
        if S.h2_confound > 0 or S.confound_pcs:
            if not (S.h2_confound > 0 and S.confound_pcs > 0):
                sys.exit("--h2_confound (> 0) must be given together with --confound_pcs (>= 1)")
            if S.h2 is None or S.h2 + S.h2_background + S.h2_confound >= 1:
                sys.exit("--h2_confound needs --h2, with h2 + h2_background + h2_confound < 1")
            if S.phenotype_file or S.penetrance is not None:
                sys.exit("--h2_confound cannot be combined with --phenotype_file or --penetrance")
            try:
                confounder = PCConfounder(read_background_variants(
                    S.bgen_file_path, S.confound_variants, S.confound_chr, rng), S.confound_pcs,
                    S.confound_ld_prune)
            except (OSError, ValueError) as exc:
                sys.exit(f"confounder: {exc}")
            print(f"Confounder: {confounder.k} principal components of {confounder.n_variants} variants "
                  f"({100 * sum(confounder.explained):.1f}% of the genotype variance), "
                  f"h2_confound = {S.h2_confound}.")
        picks = rng.integers(len(valid), size=S.num_sim)
        ycols = {}
        sims = []
        for i, idx in enumerate(picks, start=1):
            region = valid[idx]
            print(f"Simulation {i} of {S.num_sim}: region {region['region_name']}")
            res = simulate_phenotype(bgen, select_variants(bgen, region, S, rng, annotation), S, rng,
                                     base=base, background=background, confounder=confounder)
            ycols[f"y_{i}"] = res["y"]
            sim = {"phenotype": f"y_{i}", "region": region,
                   "variants": res["variants_data"].to_dict(orient="records"),
                   "y_mean": float(np.nanmean(res["y"])), "y_sd": float(np.nanstd(res["y"]))}
            for key in ("variance_partition", "epistatic_pairs", "confounder_weights",
                        "confounder_share"):
                if key in res:
                    sim[key] = res[key]
            if "introduced_fraction" in res:
                sim["introduced_fraction"] = res["introduced_fraction"]
            sims.append(sim)

    phenos = pd.DataFrame({"IID": samples, **ycols})
    json_path = os.path.join(S.out, S.name + ".json")
    csv_path = os.path.join(S.out, "phenotypes_" + S.name + ".csv")
    record = {"schema_version": SCHEMA_VERSION, "phemulator_version": __version__,
              "settings": S.to_dict(), "simulations": sims}
    if confounder is not None:
        record["confounder"] = {"n_pcs": confounder.k, "n_variants": confounder.n_variants,
                                "ld_prune_r2": S.confound_ld_prune, "h2_confound": S.h2_confound,
                                "pc_variance_share": confounder.explained,
                                "pcs_file": S.name + ".pcs.txt"}
        pcs = pd.DataFrame(confounder.pcs, columns=[f"PC{j + 1}" for j in range(confounder.k)])
        pcs.insert(0, "#IID", samples)
        pcs.to_csv(os.path.join(S.out, S.name + ".pcs.txt"), sep="\t", index=False, float_format="%.6g")
    with open(json_path, "w") as fh:
        json.dump(record, fh, indent=2)
    phenos.to_csv(csv_path, index=False)
    pheno_path = os.path.join(S.out, S.name + ".pheno")
    write_pheno(pheno_path, phenos, binary=S.binary)
    print(f"Wrote {json_path}, {csv_path} and {pheno_path}")
    if S.mask_causal:
        causal = sorted({v["variant_name"] for sim in sims for v in sim["variants"]})
        mask_path = os.path.join(S.out, S.name + ".causal_variants.txt")
        with open(mask_path, "w") as fh:
            fh.writelines(f"{c}\n" for c in causal)
        print(f"Wrote {len(causal)} causal variant ids to {mask_path}")
    if S.n_null > 0:
        if background is not None or confounder is not None:
            # same relatedness and structure, no causal variants (permuting would destroy them)
            nulls = {}
            h2_bg = S.h2_background if background is not None else 0.0
            h2_cf = S.h2_confound if confounder is not None else 0.0
            for i in range(1, S.n_null + 1):
                liab = rng.normal(0.0, np.sqrt(1.0 - h2_bg - h2_cf), size=len(samples))
                if background is not None:
                    liab = liab + np.sqrt(h2_bg) * background.draw(rng)
                if confounder is not None:
                    liab = liab + np.sqrt(h2_cf) * confounder.draw(rng)[0]
                nulls[f"n_{i}"] = ((liab > np.quantile(liab, 1.0 - S.prevalence)).astype(int)
                                   if S.prevalence is not None else liab)
        else:
            nulls = {f"n_{i}": rng.permutation(ycols[f"y_{(i - 1) % S.num_sim + 1}"])
                     for i in range(1, S.n_null + 1)}
        null_df = pd.DataFrame({"IID": samples, **nulls})
        null_df.to_csv(os.path.join(S.out, "phenotypes_" + S.name + ".null.csv"), index=False)
        write_pheno(os.path.join(S.out, S.name + ".null.pheno"), null_df, binary=S.binary)
        print(f"Wrote {S.n_null} null phenotypes to {S.name}.null.csv / .null.pheno")
    return json_path, csv_path


def main(argv=None):
    argv = sys.argv[1:] if argv is None else list(argv)
    if argv and argv[0] == "score":           # `phemulator score ...`: score results against the truth
        from .score import main as score_main
        return score_main(argv[1:])
    if argv and argv[0] == "plot":            # `phemulator plot --curves a=PREFIX b=PREFIX --out fig.png`
        from .score import plot_main
        return plot_main(argv[1:])
    if argv and argv[0] == "index":           # `phemulator index FILE.bgen ...`: write the .bgi index
        from .bgen_index import main as index_main
        return index_main(argv[1:])
    if argv and argv[0] == "simulate":        # explicit name for the default command
        argv = argv[1:]
    parser = build_parser()
    pre = argparse.ArgumentParser(add_help=False)
    pre.add_argument("--config")
    config_path = pre.parse_known_args(argv)[0].config
    if config_path:
        try:
            cfg = load_config(config_path)
        except (OSError, ValueError) as e:  # ValueError includes JSON syntax errors
            parser.error(f"--config {config_path}: {e}")
        apply_config(parser, cfg)
    args = parser.parse_args(argv)
    if not args.bgen_file_path:
        parser.error("--bgen_file_path is required (on the command line or in --config)")
    del args.config
    if args.epistasis:
        try:
            args.epistasis = classes.normalise_epistasis(args.epistasis)    # typed, complete records
        except ValueError as exc:
            parser.error(str(exc))
    if args.classes:
        try:
            args.classes = classes.normalise_classes(args.classes)
        except ValueError as exc:
            parser.error(str(exc))
        if not args.annotation_file and any(c.get("label") for c in args.classes):
            parser.error("a class with a label needs --annotation_file")
    if args.n_null < 0:
        parser.error("--n_null must be >= 0")
    for label in ("h2", "prevalence"):
        val = getattr(args, label)
        if val is not None and not 0 < val < 1:
            parser.error(f"--{label} must be strictly between 0 and 1")
    run(Settings(**vars(args)))
