import json
import os

import numpy as np
import pandas as pd
import pytest
from pybgen import PyBGEN

from phemulator.bed import read_bed_file
from phemulator.cli import main, run
from phemulator.simulate import fix_gt, select_variants, simulate_phenotype, validate_regions


def test_validate_regions_only_keeps_eligible(settings):
    with PyBGEN(settings.bgen_file_path) as bgen:
        valid = validate_regions(bgen, read_bed_file(settings.bed_regions_path), settings)
    assert sorted(r["region_name"] for r in valid) == ["REG_A", "REG_C"]
    reg_a = next(r for r in valid if r["region_name"] == "REG_A")
    assert (reg_a["num_rare"], reg_a["num_common"]) == (10, 10)


def test_select_variants_counts_and_chromosome(settings):
    settings.num_rare, settings.num_common = 3, 2
    region = next(r for r in read_bed_file(settings.bed_regions_path) if r["region_name"] == "REG_C")
    with PyBGEN(settings.bgen_file_path) as bgen:
        sel = select_variants(bgen, region, settings, np.random.default_rng(0))
    names = sel["selected_variants"]
    assert len(names) == 5 == len(set(names))
    assert all(n.startswith("v_2_") for n in names)  # picked on the region's chromosome


def test_select_variants_raises_when_region_too_small(settings):
    settings.num_rare = 50
    region = read_bed_file(settings.bed_regions_path)[0]
    with PyBGEN(settings.bgen_file_path) as bgen, pytest.raises(ValueError, match="requested"):
        select_variants(bgen, region, settings, np.random.default_rng(0))


def _read(path):
    with open(path) as fh:
        return json.load(fh)


def test_phenotype_equals_ground_truth_without_noise(settings):
    """y must be exactly sum(effect * genotype): checks flip, imputation and effects together."""
    settings.err_mean = settings.err_sd = 0.0
    settings.num_rare, settings.num_common = 3, 2
    json_path, csv_path = run(settings)
    truth = _read(json_path)["simulations"][0]
    y = pd.read_csv(csv_path)["y_1"].to_numpy()
    expected = np.zeros_like(y)
    with PyBGEN(settings.bgen_file_path) as bgen:
        for v in truth["variants"]:
            expected += v["eff"] * fix_gt(bgen.get_variant(v["variant_name"])[0][1])
    np.testing.assert_allclose(y, expected)
    assert {v["type"] for v in truth["variants"]} == {"rare", "common"}


def test_noise_is_per_individual(settings):
    """Regression: noise used to be one scalar added to everyone."""
    settings.rare_eff_mean = settings.common_eff_mean = 0.0
    settings.rare_eff_std_dev = settings.common_eff_std_dev = 0.0
    settings.err_mean, settings.err_sd = 0.0, 1.0
    _, csv_path = run(settings)
    y = pd.read_csv(csv_path)["y_1"].to_numpy()
    assert y.std() == pytest.approx(1.0, abs=0.3) and len(np.unique(y)) == len(y)


def test_same_seed_is_reproducible_and_different_seed_differs(settings, tmp_path):
    settings.num_sim = 3
    _, a = run(settings)
    settings.out = str(tmp_path / "again")
    _, b = run(settings)
    assert open(a).read() == open(b).read()
    settings.out, settings.seed = str(tmp_path / "other"), settings.seed + 1
    _, c = run(settings)
    assert open(a).read() != open(c).read()


def test_outputs(settings):
    settings.num_sim = 2
    json_path, csv_path = run(settings)
    doc = _read(json_path)  # real JSON now
    assert doc["settings"]["seed"] == 11 and len(doc["simulations"]) == 2
    csv = pd.read_csv(csv_path)
    assert list(csv.columns) == ["IID", "y_1", "y_2"] and len(csv) == 50
    pheno = pd.read_csv(json_path.replace(".json", ".pheno"), sep="\t")
    assert list(pheno.columns) == ["#IID", "y_1", "y_2"]
    np.testing.assert_allclose(pheno["y_1"], csv["y_1"])


def test_h2_scaled_effects_have_exact_variance(settings):
    """With --h2 the genetic component sum(eff_scaled * genotype) has variance exactly h2."""
    settings.h2 = 0.4
    json_path, _ = run(settings)
    g = np.zeros(50)
    with PyBGEN(settings.bgen_file_path) as bgen:
        for v in _read(json_path)["simulations"][0]["variants"]:
            g += v["eff_scaled"] * fix_gt(bgen.get_variant(v["variant_name"])[0][1])
    assert g.var() == pytest.approx(0.4)


def test_h2_total_variance_is_one_on_average(settings):
    """Var(y) = h2 + (1 - h2) = 1. With n = 50 a single draw is noisy (sd ~ 0.2), so average."""
    settings.h2 = 0.4
    variances = []
    for seed in range(20):
        settings.seed = seed
        _, csv_path = run(settings)
        variances.append(pd.read_csv(csv_path)["y_1"].var(ddof=0))
    assert np.mean(variances) == pytest.approx(1.0, abs=0.2)


def test_prevalence_gives_binary_trait(settings, tmp_path):
    settings.prevalence = 0.2
    json_path, csv_path = run(settings)
    y = pd.read_csv(csv_path)["y_1"]
    assert set(y.unique()) == {0, 1} and y.mean() == pytest.approx(0.2, abs=0.02)
    pheno = pd.read_csv(json_path.replace(".json", ".pheno"), sep="\t")
    assert set(pheno["y_1"].unique()) == {1, 2}  # PLINK coding


def test_realised_penetrance_known_values():
    from phemulator.simulate import realised_penetrance
    gt = np.array([0, 0, 0, 0, 1, 1, 2, 2], dtype=float)
    case = np.array([0, 0, 0, 1, 0, 1, 1, 1])
    out = realised_penetrance(gt, case)
    assert [out[f"n_g{k}"] for k in (0, 1, 2)] == [4, 2, 2]
    assert [out[f"penetrance_g{k}"] for k in (0, 1, 2)] == [0.25, 0.5, 1.0]
    assert out["odds_ratio_carrier"] == pytest.approx((3 / 1) / (1 / 3))  # 3 of 4 carriers vs 1 of 4
    assert realised_penetrance(np.zeros(4), np.array([0, 1, 0, 1]))["penetrance_g1"] is None


def test_json_reports_penetrance_only_for_binary_traits(settings):
    import json
    settings.prevalence = 0.2
    json_path, csv_path = run(settings)
    with open(json_path) as fh:  # must be strict JSON: no NaN
        data = json.load(fh, parse_constant=lambda c: pytest.fail(f"non-JSON constant {c}"))
    y = pd.read_csv(csv_path)["y_1"].to_numpy()
    for v in data["simulations"][0]["variants"]:
        n = [v[f"n_g{k}"] for k in (0, 1, 2)]
        assert sum(n) == len(y)
        cases = sum(v[f"n_g{k}"] * v[f"penetrance_g{k}"] for k in (0, 1, 2)
                    if v[f"penetrance_g{k}"] is not None)
        assert cases == pytest.approx(y.sum())
    settings.prevalence = None
    settings.name = "quantitative"
    json_path, _ = run(settings)
    assert "penetrance_g0" not in _read(json_path)["simulations"][0]["variants"][0]


def test_all_chromosomes_vs_single(settings):
    settings.my_chr, settings.num_sim = "2", 3
    json_path, _ = run(settings)
    assert {s["region"]["region_name"] for s in _read(json_path)["simulations"]} == {"REG_C"}


def test_no_eligible_region_exits_cleanly(settings):
    settings.num_rare = 99
    with pytest.raises(SystemExit, match="No region"):
        run(settings)


def test_out_directory_is_created(settings):
    assert not os.path.exists(settings.out)
    run(settings)
    assert os.path.isdir(settings.out)


@pytest.mark.parametrize("flag", ["--h2", "--prevalence"])
@pytest.mark.parametrize("value", ["0", "1", "1.5", "-0.1"])
def test_cli_rejects_out_of_range(flag, value, toy):
    with pytest.raises(SystemExit) as e:
        main(["--bgen_file_path", toy["bgen"], flag, value])
    assert e.value.code == 2


def test_cli_end_to_end(toy, tmp_path, capsys):
    main(["--bgen_file_path", toy["bgen"], "--bed_regions_path", toy["bed"], "--my_chr", "all",
          "--seed", "5", "--out", str(tmp_path), "--name", "cli"])
    assert (tmp_path / "cli.json").exists() and (tmp_path / "phenotypes_cli.csv").exists()
    assert "Wrote" in capsys.readouterr().out


def test_simulate_phenotype_rejects_bad_h2(settings):
    settings.h2 = 2.0
    with PyBGEN(settings.bgen_file_path) as bgen, pytest.raises(ValueError):
        simulate_phenotype(bgen, {"region": {}, "selected_variants": []}, settings,
                           np.random.default_rng(0))


def test_alpha_scales_effects_by_frequency(settings, tmp_path):
    """--alpha only rescales the drawn effects: same seed -> same variants, eff * (2p(1-p))^(alpha/2)."""
    settings.num_rare, settings.num_common = 3, 2
    base = _read(run(settings)[0])["simulations"][0]["variants"]
    settings.alpha = -1.0
    settings.out = str(tmp_path / "alpha")
    scaled = _read(run(settings)[0])["simulations"][0]["variants"]
    assert [v["variant_name"] for v in base] == [v["variant_name"] for v in scaled]
    for b, s in zip(base, scaled):
        factor = (2 * b["maf"] * (1 - b["maf"])) ** -0.5
        assert s["eff"] == pytest.approx(b["eff"] * factor)
    # rare variants (small 2p(1-p)) are boosted more than common ones
    rare = [s["eff"] / b["eff"] for b, s in zip(base, scaled) if b["type"] == "rare"]
    common = [s["eff"] / b["eff"] for b, s in zip(base, scaled) if b["type"] == "common"]
    assert min(rare) > max(common)


def test_alpha_zero_changes_nothing(settings, tmp_path):
    base = _read(run(settings)[0])["simulations"][0]["variants"]
    settings.alpha = 0.0
    settings.out = str(tmp_path / "zero")
    zero = _read(run(settings)[0])["simulations"][0]["variants"]
    assert [v["eff"] for v in base] == pytest.approx([v["eff"] for v in zero])


def test_cli_accepts_alpha(toy, tmp_path):
    main(["--bgen_file_path", toy["bgen"], "--bed_regions_path", toy["bed"], "--my_chr", "all",
          "--alpha", "-1", "--seed", "3", "--out", str(tmp_path / "o")])
    out = next((tmp_path / "o").glob("*.json"))
    assert json.load(open(out))["settings"]["alpha"] == -1.0
