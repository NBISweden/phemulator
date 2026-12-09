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


def _effects(json_path):
    return [v for s in _read(json_path)["simulations"] for v in s["variants"]]


def test_protective_fraction_zero_changes_nothing(settings):
    """Switching the option off must not consume random numbers: same seed, same output."""
    settings.num_sim = 3
    a, _ = run(settings)
    settings.out += "_b"
    settings.rare_protective_fraction = settings.common_protective_fraction = 0.0
    b, _ = run(settings)
    assert _effects(a) == _effects(b)
    assert "protective" not in _effects(a)[0]


def test_protective_fraction_one_reverses_every_effect(settings):
    settings.num_sim, settings.num_rare, settings.num_common = 4, 2, 1
    settings.rare_protective_fraction = settings.common_protective_fraction = 1.0
    eff = _effects(run(settings)[0])
    assert eff and all(v["protective"] and v["eff"] < 0 for v in eff)  # default means are positive


def test_protective_fraction_gives_mixed_signs_and_is_recorded(settings):
    settings.num_sim, settings.num_rare, settings.num_common = 30, 2, 0
    settings.rare_protective_fraction = 0.5
    eff = _effects(run(settings)[0])
    prot = np.array([v["protective"] for v in eff])
    assert 0.25 < prot.mean() < 0.75
    assert all((v["eff"] < 0) == v["protective"] for v in eff)


def test_protective_fraction_must_be_a_probability(settings):
    settings.rare_protective_fraction = 1.5
    with pytest.raises(ValueError, match="rare_protective_fraction"):
        run(settings)


def test_cli_accepts_protective_fractions(toy, tmp_path):
    main(["--bgen_file_path", toy["bgen"], "--bed_regions_path", toy["bed"], "--my_chr", "all",
          "--rare_protective_fraction", "0.3", "--common_protective_fraction", "0.1", "--seed", "3",
          "--out", str(tmp_path / "o")])
    cfg = json.load(open(next((tmp_path / "o").glob("*.json"))))["settings"]
    assert cfg["rare_protective_fraction"] == 0.3 and cfg["common_protective_fraction"] == 0.1


def test_null_phenotypes_are_permutations_and_do_not_change_the_simulation(settings):
    settings.num_sim = 3
    a_json, a_csv = run(settings)
    settings.out += "_n"
    settings.n_null = 5
    b_json, b_csv = run(settings)
    assert _effects(a_json) == _effects(b_json)                  # same seed, same truth
    pd.testing.assert_frame_equal(pd.read_csv(a_csv), pd.read_csv(b_csv))
    null = pd.read_csv(b_csv.replace(".csv", ".null.csv"))
    real = pd.read_csv(b_csv)
    assert list(null.columns) == ["IID"] + [f"n_{i}" for i in range(1, 6)]
    for i in range(1, 6):                                         # n_i permutes y_((i-1) % 3 + 1)
        src = real[f"y_{(i - 1) % 3 + 1}"]
        assert sorted(null[f"n_{i}"]) == pytest.approx(sorted(src)) and not (null[f"n_{i}"] == src).all()
    pheno = pd.read_csv(b_json.replace(".json", ".null.pheno"), sep="\t")
    assert list(pheno.columns)[0] == "#IID" and pheno.shape[1] == 6


def _base_file(tmp_path, samples, structure=True, seed=0):
    rng = np.random.default_rng(seed)
    cov = rng.normal(size=len(samples))
    y = 3.0 + 2.0 * cov + rng.normal(size=len(samples)) if structure else rng.normal(size=len(samples))
    path = tmp_path / "real.csv"
    pd.DataFrame({"IID": samples, "protein": y, "cov": cov}).to_csv(path, index=False)
    return str(path), y


def _samples(settings):
    from pybgen import PyBGEN
    with PyBGEN(settings.bgen_file_path) as bgen:
        return list(bgen.samples)


def test_spike_in_with_h2_introduces_the_requested_share_on_the_real_phenotype(settings, tmp_path):
    path, real = _base_file(tmp_path, _samples(settings))
    settings.phenotype_file, settings.pheno_column = path, "protein"
    settings.h2, settings.num_sim = 0.3, 10
    json_path, csv_path = run(settings)
    y = pd.read_csv(csv_path).drop(columns="IID").to_numpy()
    sims = _read(json_path)["simulations"]
    z = (real - real.mean()) / real.std()
    shares = np.array([s["introduced_fraction"] for s in sims])
    # introduced share of the variance; with 50 individuals the chance correlation between the real
    # phenotype and the genetic value moves single replicates by a few percent
    assert abs(shares.mean() - 0.3) < 0.03 and np.all(np.abs(shares - 0.3) < 0.1)
    # the real phenotype (with its structure) is the rest: y ~ sqrt(1-h2) z + introduced
    for k in range(y.shape[1]):
        assert np.corrcoef(y[:, k], z)[0, 1] == pytest.approx(np.sqrt(0.7), abs=0.12)
    # effects reported in sd of the final phenotype reproduce the introduced part exactly
    from pybgen import PyBGEN
    with PyBGEN(settings.bgen_file_path) as bgen:
        g = np.zeros(len(real))
        for v in sims[0]["variants"]:
            g += v["eff_scaled"] * fix_gt(bgen.get_variant(v["variant_name"])[0][1])
    introduced_expected = g - g.mean()
    resid = y[:, 0] - np.sqrt(0.7) * z
    assert np.allclose(resid, introduced_expected, atol=1e-8)


def test_spike_in_without_h2_adds_raw_effects_in_the_phenotype_units(settings, tmp_path):
    path, real = _base_file(tmp_path, _samples(settings), structure=False)
    settings.phenotype_file, settings.pheno_column = path, "protein"
    settings.num_sim = 2
    json_path, csv_path = run(settings)
    y = pd.read_csv(csv_path)["y_1"].to_numpy()
    from pybgen import PyBGEN
    with PyBGEN(settings.bgen_file_path) as bgen:
        g = np.zeros(len(real))
        for v in _read(json_path)["simulations"][0]["variants"]:
            g += v["eff"] * fix_gt(bgen.get_variant(v["variant_name"])[0][1])
    assert np.allclose(y - real, g - g.mean(), atol=1e-8)


def test_spike_in_keeps_missing_phenotypes_as_na(settings, tmp_path):
    samples = _samples(settings)
    path, _ = _base_file(tmp_path, samples)
    t = pd.read_csv(path)
    t.loc[:4, "protein"] = np.nan
    t.to_csv(path, index=False)
    settings.phenotype_file, settings.pheno_column, settings.h2 = path, "protein", 0.2
    json_path, csv_path = run(settings)
    y = pd.read_csv(csv_path)["y_1"]
    assert y.iloc[:5].isna().all() and y.iloc[5:].notna().all()
    assert "NA" in open(json_path.replace(".json", ".pheno")).read()


def test_spike_in_errors_are_clear(settings, tmp_path):
    path, _ = _base_file(tmp_path, _samples(settings))
    settings.phenotype_file = path
    with pytest.raises(SystemExit, match="pheno_column"):
        run(settings)
    settings.pheno_column = "nope"
    with pytest.raises(SystemExit, match="column 'nope' not found"):
        run(settings)
    settings.pheno_column, settings.pheno_iid_column = "protein", "cov"   # ids that match nothing
    with pytest.raises(SystemExit, match="none of the"):
        run(settings)
    settings.pheno_iid_column, settings.prevalence = "IID", 0.2
    with pytest.raises(ValueError, match="prevalence"):
        run(settings)


def _genotypes_of(settings, sim):
    from pybgen import PyBGEN
    with PyBGEN(settings.bgen_file_path) as bgen:
        return np.array([fix_gt(bgen.get_variant(v["variant_name"])[0][1]) for v in sim["variants"]])


def test_mendelian_trait_follows_carrier_status(settings):
    settings.penetrance, settings.phenocopy, settings.num_sim = 0.8, 0.05, 6
    json_path, csv_path = run(settings)
    Y = pd.read_csv(csv_path).drop(columns="IID")
    for k, sim in enumerate(_read(json_path)["simulations"], start=1):
        carrier = (_genotypes_of(settings, sim) > 0).any(axis=0)
        y = Y[f"y_{k}"].to_numpy()
        assert set(np.unique(y)) <= {0, 1}
        n_c, n_n = carrier.sum(), (~carrier).sum()
        if n_c >= 20:
            assert abs(y[carrier].mean() - 0.8) < 4 * np.sqrt(0.16 / n_c) + 0.02
        assert abs(y[~carrier].mean() - 0.05) < 4 * np.sqrt(0.05 * 0.95 / n_n) + 0.02
        assert "penetrance_g0" in sim["variants"][0]
    assert "2" in open(json_path.replace(".json", ".pheno")).read()      # coded 1/2


def test_mendelian_trait_rejects_incompatible_options(settings):
    settings.penetrance, settings.h2 = 0.5, 0.1
    with pytest.raises(ValueError, match="Mendelian"):
        run(settings)
    settings.h2, settings.penetrance = None, 1.5
    with pytest.raises(ValueError, match="penetrance"):
        run(settings)


def test_ascertainment_keeps_exact_numbers_and_na_elsewhere(settings):
    settings.prevalence, settings.h2, settings.num_sim = 0.3, 0.3, 4
    settings.n_cases, settings.n_controls = 8, 12
    json_path, csv_path = run(settings)
    Y = pd.read_csv(csv_path).drop(columns="IID")
    assert ((Y == 1).sum() == 8).all() and ((Y == 0).sum() == 12).all()
    assert Y.notna().sum().eq(20).all()
    text = open(json_path.replace(".json", ".pheno")).read()
    assert "NA" in text and "\t2" in text
    # penetrance in the JSON describes the whole cohort, whose case fraction is the prevalence
    v = _read(json_path)["simulations"][0]["variants"][0]
    assert v["n_g0"] + v["n_g1"] + v["n_g2"] == len(Y)
    settings.n_cases = 10_000
    with pytest.raises(ValueError, match="cannot ascertain"):
        run(settings)
    settings.n_cases, settings.prevalence, settings.h2 = 5, None, None
    with pytest.raises(ValueError, match="binary"):
        run(settings)


def test_dominant_and_recessive_coding_change_the_genetic_value(settings):
    settings.num_sim, settings.num_rare, settings.num_common = 3, 0, 2
    base_json, base_csv = run(settings)
    outs = {}
    for coding in ("dominant", "recessive"):
        settings.out = settings.out + "_" + coding
        settings.common_coding = coding
        outs[coding] = run(settings)
    sim0 = _read(base_json)["simulations"][0]
    gt = _genotypes_of(settings, sim0)
    eff = np.array([v["eff"] for v in sim0["variants"]])
    y_add = pd.read_csv(base_csv)["y_1"].to_numpy()
    for coding, fn in (("dominant", lambda g: (g > 0) * 1.0), ("recessive", lambda g: (g == 2) * 1.0)):
        y = pd.read_csv(outs[coding][1])["y_1"].to_numpy()
        expected = y_add - (eff[:, None] * gt).sum(0) + (eff[:, None] * fn(gt)).sum(0)
        assert np.allclose(y, expected, atol=1e-9)
    settings.common_coding = "codominant"
    with pytest.raises(ValueError, match="common_coding"):
        run(settings)


def _write_vcf_from_bgen(settings, path, gz=False):
    import gzip

    from pybgen import PyBGEN
    opener = gzip.open if gz else open
    with PyBGEN(settings.bgen_file_path) as bgen, opener(path, "wt") as fh:
        fh.write("##fileformat=VCFv4.2\n")
        fh.write("\t".join(["#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT"]
                           + list(bgen.samples)) + "\n")
        code = ["0|0", "0|1", "1|1"]
        for info, d in bgen.iter_variants():
            cells = [".|." if np.isnan(x) else code[int(round(x))] for x in d]
            fh.write("\t".join([str(info.chrom), str(info.pos), info.name, "A", "G", ".", ".", ".", "GT"]
                               + cells) + "\n")


@pytest.mark.parametrize("gz", [False, True])
def test_vcf_input_gives_the_same_phenotypes_as_bgen(settings, tmp_path, gz):
    settings.num_sim, settings.h2 = 4, 0.2
    ref_json, ref_csv = run(settings)
    vcf = str(tmp_path / ("toy.vcf.gz" if gz else "toy.vcf"))
    _write_vcf_from_bgen(settings, vcf, gz)
    settings.bgen_file_path, settings.out = vcf, settings.out + "_vcf"
    vcf_json, vcf_csv = run(settings)
    assert _effects(ref_json) == _effects(vcf_json)
    pd.testing.assert_frame_equal(pd.read_csv(ref_csv), pd.read_csv(vcf_csv))


def test_vcf_reader_skips_what_it_cannot_use(tmp_path):
    from phemulator.genotypes import VcfGenotypes
    path = tmp_path / "x.vcf"
    path.write_text("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ta\tb\n"
                    "1\t10\trs1\tA\tG\t.\t.\t.\tGT\t0/1\t1/1\n"
                    "1\t20\trs2\tA\tG,T\t.\t.\t.\tGT\t0/1\t1/1\n"      # multi-allelic
                    "1\t30\t.\tA\tG\t.\t.\t.\tGT:DP\t0|0:5\t./.:3\n"
                    "1\t40\trs4\tA\tG\t.\t.\t.\tGT\t1\t0\n")             # haploid
    with VcfGenotypes(str(path)) as g:
        assert g.samples == ["a", "b"] and g.skipped == 2
        (info, d), = g.get_variant("rs1")
        assert list(d) == [1.0, 2.0] and info.pos == 10
        (_, d3), = g.get_variant("1_30")
        assert d3[0] == 0 and np.isnan(d3[1])
        assert [i.name for i, _ in g.iter_variants_in_region("1", 25, 35)] == ["1_30"]


def test_phemulator_index_subcommand_writes_a_usable_index(settings, tmp_path):
    import shutil

    from phemulator.cli import main
    shutil.copy(settings.bgen_file_path, tmp_path / "copy.bgen")
    main(["index", str(tmp_path / "copy.bgen")])
    assert (tmp_path / "copy.bgen.bgi").exists()
    settings.bgen_file_path, settings.out = str(tmp_path / "copy.bgen"), settings.out + "_i"
    run(settings)
