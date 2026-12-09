import importlib.util
import os

import numpy as np
import pandas as pd
import pytest

from phemulator.cli import run
from phemulator.score import pair_key, read_pair_results, read_truth, score, score_pairs

HERE = os.path.dirname(__file__)


def _pair_scan():
    path = os.path.join(HERE, "..", "workflows", "pair_scan.py")
    spec = importlib.util.spec_from_file_location("pair_scan", path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def _fake_pair_files(tmp_path, truth, rng, prefix, names, causal_p=1e-12, extra=60):
    """Pair results with the introduced pairs always on top; ``extra`` random other pairs."""
    sims = {s["phenotype"]: s for s in truth["sims"]}
    for name in names:
        pairs = [pair_key(f"x{i}", f"y{i}") for i in range(extra)]
        s = sims.get(name)
        keys = pairs + (s["pairs"] if s else [])
        p = list(rng.uniform(0.01, 1, extra)) + [causal_p] * (len(keys) - extra)
        pd.DataFrame({"id1": [k[0] for k in keys], "id2": [k[1] for k in keys], "p": p}).to_csv(
            tmp_path / f"{prefix}.{name}.tsv", sep="\t", index=False)


def test_pair_key_is_unordered_and_read_pair_results_formats(tmp_path):
    assert pair_key("b", "a") == pair_key("a", "b")
    (tmp_path / "e.epi.qt").write_text(" CHR1 SNP1 CHR2 SNP2 BETA STAT P\n 1 v2 1 v1 0.5 9.0 1e-5\n"
                                       " 1 v3 1 v1 0.1 0.2 0.7\n")
    r = read_pair_results(str(tmp_path / "e.epi.qt"), "plink1")
    assert r[("v1", "v2")] == pytest.approx(1e-5) and len(r) == 2
    with pytest.raises(ValueError):
        read_pair_results(str(tmp_path / "e.epi.qt"), "tsv")


def test_score_pairs_end_to_end_with_synthetic_results(settings, tmp_path):
    settings.num_sim, settings.num_rare, settings.num_common, settings.h2 = 8, 0, 3, 0.1
    settings.epistasis = [{"num": 1, "eff_mean": 1.0, "eff_std_dev": 0.0}]
    json_path, _ = run(settings)
    truth = read_truth(json_path)
    assert all(len(s["pairs"]) == 1 for s in truth["sims"])
    rng = np.random.default_rng(0)
    _fake_pair_files(tmp_path, truth, rng, "real", [s["phenotype"] for s in truth["sims"]])
    _fake_pair_files(tmp_path, truth, rng, "null", [f"n_{i}" for i in range(1, 21)])
    table, curves = score_pairs(truth, str(tmp_path / "real.{phenotype}.tsv"), "tsv",
                                null=str(tmp_path / "null.n_{index}.tsv"),
                                id1_col="id1", id2_col="id2", p_col="p")
    r = table.iloc[0]
    assert r.power_pair == 1.0 and r.auc_pair == 1.0 and r.fdp_pair == 0.0
    assert r.power_pair_calibrated == 1.0 and r.n_pairs_not_tested == 0
    assert 0.9 < r.type_I_pair_p005 + 0.95 < 1.1 and r.fwer_pair_bonferroni == 0.0
    assert {"roc_pair", "power_pair_fwer"} <= set(curves)
    # a pair that is not among the results counts as not tested; wrong pairs raise the FDP
    for s in truth["sims"][:2]:
        (tmp_path / f"real.{s['phenotype']}.tsv").write_text("id1\tid2\tp\nx0\ty0\t1e-12\nx1\ty1\t0.5\n")
    t2 = score_pairs(truth, str(tmp_path / "real.{phenotype}.tsv"), "tsv", id1_col="id1", id2_col="id2",
                     p_col="p")[0].iloc[0]
    assert t2.n_pairs_not_tested == 2 and t2.fdp_pair > 0
    with pytest.raises(ValueError, match="epistatic"):
        score_pairs({"sims": [{"pairs": [], "phenotype": "y_1"}]}, "x", "tsv")


def test_pair_scan_finds_a_planted_interaction(settings, tmp_path):
    """Our within-region scan, scored by phemulator: pure epistasis between two common variants."""
    ps = _pair_scan()
    settings.num_sim, settings.h2 = 12, 0.6
    settings.classes = [{"name": "c", "num": 2, "maf_min": 0.1, "maf_max": 0.5, "eff_mean": 0.0,
                         "eff_std_dev": 0.0}]
    settings.epistasis = [{"num": 1, "eff_mean": 1.0, "eff_std_dev": 0.0}]
    settings.n_null = 10
    json_path, csv_path = run(settings)
    truth = read_truth(json_path)
    for stem, csv in (("real", csv_path), ("null", csv_path.replace(".csv", ".null.csv"))):
        ps.main(["--bgen", settings.bgen_file_path, "--bed", settings.bed_regions_path, "--pheno", csv,
                 "--out", str(tmp_path / stem)])
    table, _ = score_pairs(truth, str(tmp_path / "real.{phenotype}.tsv"), "tsv",
                           null=str(tmp_path / "null.n_{index}.tsv"), id1_col="id1", id2_col="id2",
                           p_col="p")
    r = table.iloc[0]
    assert r.auc_pair > 0.8 and r.n_pairs_tested > 10


def test_score_reports_marginal_power_of_pair_members(settings, tmp_path):
    settings.num_sim, settings.num_rare, settings.num_common = 3, 0, 2
    settings.epistasis = [{"num": 1, "eff_mean": 1.0, "eff_std_dev": 0.0}]
    json_path, _ = run(settings)
    truth = read_truth(json_path)
    from phemulator.score import read_regions
    regions = read_regions(truth["settings"]["bed_regions_path"])
    from pybgen import PyBGEN

    from phemulator.simulate import variant_position
    with PyBGEN(settings.bgen_file_path) as b:
        rows = [(i.name, str(i.chrom), variant_position(i)) for i, _ in b.iter_variants()]
    tab = pd.DataFrame(rows, columns=["ID", "#CHROM", "POS"])
    for s in truth["sims"]:
        p = np.full(len(tab), 0.5)
        p[tab["ID"].isin(s["causal"]).to_numpy()] = 1e-12
        out = tab.assign(TEST="ADD", P=p)
        out.to_csv(tmp_path / f"r.{s['phenotype']}.glm.linear", sep="\t", index=False)
    t = score(truth, str(tmp_path / "r.{phenotype}.glm.linear"), "plink2", regions=regions)
    assert t.iloc[0]["power_variant_pair_members"] == 1.0
