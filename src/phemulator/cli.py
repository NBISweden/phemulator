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

from . import __version__
from .bed import read_bed_file
from .settings import Settings
from .simulate import select_variants, simulate_phenotype, validate_regions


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
    p.add_argument("--err_mean", type=float, default=d.err_mean, help="Mean of per-individual noise.")
    p.add_argument("--err_sd", type=float, default=d.err_sd, help="Std. dev. of per-individual noise.")
    p.add_argument("--num_sim", type=int, default=d.num_sim, help="Number of simulations.")
    p.add_argument("--out", default=d.out, help="Output directory (created if missing).")
    p.add_argument("--seed", type=int, default=d.seed, help="Random seed for reproducibility.")
    p.add_argument("--h2", type=float, default=d.h2,
                   help="Target variance explained (0-1); overrides err_mean/err_sd and rescales effects.")
    p.add_argument("--prevalence", type=float, default=d.prevalence,
                   help="Make the trait binary: this fraction of individuals (top liability) are cases.")
    p.add_argument("--alpha", type=float, default=d.alpha,
                   help="Scale each effect by (2p(1-p))^(alpha/2), p = allele frequency; "
                        "-1 gives every variant about the same variance. Default: off.")
    return p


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
        if value is not None and convert is not None:
            if convert is int and isinstance(value, float) and not value.is_integer():
                parser.error(f"--config: {key} must be an integer, got {value}")
            try:
                cfg[key] = convert(value)
            except (TypeError, ValueError):
                parser.error(f"--config: invalid value for {key}: {value!r}")
    parser.set_defaults(**cfg)


def write_pheno(path, phenos, binary):
    """PLINK2-style phenotype file (#IID + one column per simulation); binary is coded 1=control, 2=case."""
    out = phenos.rename(columns={"IID": "#IID"}).copy()
    if binary:
        out.iloc[:, 1:] = out.iloc[:, 1:] + 1
    out.to_csv(path, sep="\t", index=False)


def run(S):
    """Run the simulation for settings ``S``; returns (json_path, csv_path)."""
    from pybgen import PyBGEN  # imported lazily so --help works without pybgen

    rng = np.random.default_rng(S.seed)
    os.makedirs(S.out, exist_ok=True)
    if not S.name:
        S.name = "_".join(["simulation", os.path.basename(S.bgen_file_path),
                           os.path.basename(S.bed_regions_path), datetime.now().strftime("%m-%d-%Y")])

    regions = read_bed_file(S.bed_regions_path, S.my_chr)
    print(f"Read {len(regions)} region(s) from {S.bed_regions_path}.")
    with PyBGEN(S.bgen_file_path) as bgen:
        t = time.time()
        valid = validate_regions(bgen, regions, S)
        print(f"Validated regions in {time.time() - t:.2f}s; {len(valid)} match the criteria.")
        if not valid:
            sys.exit("No region satisfies the simulation criteria (num_common/num_rare/threshold).")
        samples = list(bgen.samples)
        picks = rng.integers(len(valid), size=S.num_sim)
        ycols = {}
        sims = []
        for i, idx in enumerate(picks, start=1):
            region = valid[idx]
            print(f"Simulation {i} of {S.num_sim}: region {region['region_name']}")
            res = simulate_phenotype(bgen, select_variants(bgen, region, S, rng), S, rng)
            ycols[f"y_{i}"] = res["y"]
            sims.append({"phenotype": f"y_{i}", "region": region,
                         "variants": res["variants_data"].to_dict(orient="records"),
                         "y_mean": float(np.mean(res["y"])), "y_sd": float(np.std(res["y"]))})

    phenos = pd.DataFrame({"IID": samples, **ycols})
    json_path = os.path.join(S.out, S.name + ".json")
    csv_path = os.path.join(S.out, "phenotypes_" + S.name + ".csv")
    with open(json_path, "w") as fh:
        json.dump({"phemulator_version": __version__, "settings": S.to_dict(), "simulations": sims},
                  fh, indent=2)
    phenos.to_csv(csv_path, index=False)
    pheno_path = os.path.join(S.out, S.name + ".pheno")
    write_pheno(pheno_path, phenos, binary=S.prevalence is not None)
    print(f"Wrote {json_path}, {csv_path} and {pheno_path}")
    return json_path, csv_path


def main(argv=None):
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
    for label in ("h2", "prevalence"):
        val = getattr(args, label)
        if val is not None and not 0 < val < 1:
            parser.error(f"--{label} must be strictly between 0 and 1")
    run(Settings(**vars(args)))
