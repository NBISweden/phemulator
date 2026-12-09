import json

import numpy as np
import pytest

from phemulator import classes as cls
from phemulator.cli import main, run
from phemulator.simulate import code_genotype, variance_partition


def test_parse_coding_names_triplets_and_errors():
    assert cls.parse_coding("additive") == "additive"
    assert cls.parse_coding("0:1:2") == "additive" and cls.parse_coding([0, 1, 1]) == "dominant"
    assert cls.parse_coding("0:0:1") == "recessive"
    assert cls.parse_coding("0:1:0") == "0:1:0" and cls.parse_coding("0:0.5:1") == "0:0.5:1"
    assert cls.coding_values("0:1:0") == (0.0, 1.0, 0.0)
    for bad in ("x", "1:1", "1:1:1", "0:1:nan", "0:1:2:3", [1, 2]):
        with pytest.raises(ValueError):
            cls.parse_coding(bad)


def test_code_genotype_lookup():
    gt = np.array([0, 1, 2, 1, 0])
    assert (code_genotype(gt, "additive") == gt).all()
    assert (code_genotype(gt, "dominant") == [0, 1, 1, 1, 0]).all()
    assert (code_genotype(gt, "recessive") == [0, 0, 1, 0, 0]).all()
    assert (code_genotype(gt, "0:1:0") == [0, 1, 0, 1, 0]).all()
    assert (code_genotype(gt, "0:0.5:1") == [0, 0.5, 1, 0.5, 0]).all()


def _geno(rng, n=4000, maf=(0.3, 0.2)):
    return [rng.binomial(2, p, n) for p in maf]


def test_variance_partition_additive_is_all_additive():
    g = _geno(np.random.default_rng(0))
    out = variance_partition(g, g, 0.5 * g[0] + 1.5 * g[1])
    assert out["additive"] > 0.999 and out["dominance"] < 1e-6 and out["epistasis"] < 1e-6


def test_variance_partition_overdominance_matches_hwe_theory():
    rng = np.random.default_rng(1)
    p = 0.3
    gt = rng.binomial(2, p, 200000)
    v = variance_partition([gt], [gt], (gt == 1).astype(float))
    # genotypic values (0, d, 0): additive variance 2pq(a + d(q - p))^2 with a = 0, dominance (2pqd)^2
    q, d = 1 - p, 1.0
    va, vd = 2 * p * q * (d * (q - p)) ** 2, (2 * p * q * d) ** 2
    assert v["additive"] == pytest.approx(va / (va + vd), abs=0.01)
    assert v["epistasis"] < 1e-6


def test_variance_partition_pure_interaction_is_epistatic():
    rng = np.random.default_rng(2)
    a, b = rng.binomial(2, 0.5, 20000), rng.binomial(2, 0.5, 20000)
    assert variance_partition([a, b], [a, b], (a - 1) * (b - 1))["epistasis"] > 0.95


def test_default_run_has_no_new_keys_and_identical_main_effects_with_epistasis(settings):
    plain = json.load(open(run(settings)[0]))
    assert "variance_partition" not in plain["simulations"][0]
    assert "coding" not in plain["simulations"][0]["variants"][0]
    settings.epistasis = [{"num": 1, "eff_mean": 0.7, "eff_std_dev": 0.0}]
    with_epi = json.load(open(run(settings)[0]))
    for a, b in zip(plain["simulations"], with_epi["simulations"]):
        assert [(v["variant_name"], v["eff"]) for v in a["variants"]] == \
               [(v["variant_name"], v["eff"]) for v in b["variants"]]       # same seed, same main effects
        assert len(b["epistatic_pairs"]) == 1 and b["epistatic_pairs"][0]["eff"] == 0.7


def test_epistasis_changes_the_phenotype_and_scales_with_h2(settings):
    settings.h2, settings.num_sim = 0.2, 3
    out = json.load(open(run(settings)[0]))
    settings.epistasis = [{"num": 2, "eff_mean": 1.0, "eff_std_dev": 0.0, "among": "rare|common"}]
    settings.out += "_epi"
    epi = json.load(open(run(settings)[0]))
    for sim in epi["simulations"]:
        s = sim["variance_partition"]
        assert s["additive"] + s["dominance"] + s["epistasis"] == pytest.approx(1.0, abs=1e-6)
        assert s["epistasis"] > 0
        assert all("eff_scaled" in p for p in sim["epistatic_pairs"])
        assert all(v["coding"] == "additive" for v in sim["variants"])
    assert "epistatic_pairs" not in out["simulations"][0]


def test_epistasis_input_errors(settings):
    settings.epistasis = [{"num": 50}]
    with pytest.raises(ValueError, match="pair"):
        run(settings)
    settings.epistasis = [{"num": 1, "bogus": 1}]
    with pytest.raises(ValueError, match="unknown"):
        run(settings)
    settings.epistasis, settings.penetrance = [{"num": 1}], 0.5
    with pytest.raises(ValueError, match="penetrance"):
        run(settings)


def test_overdominant_coding_in_a_run_and_class(settings):
    settings.rare_coding = "0:1:0"
    settings.h2, settings.num_sim = 0.1, 2
    out = json.load(open(run(settings)[0]))
    sim = out["simulations"][0]
    assert {v["type"]: v["coding"] for v in sim["variants"]}["rare"] == "0:1:0"
    assert sim["variance_partition"]["dominance"] >= 0
    settings.rare_coding, settings.out = "additive", settings.out + "_c"
    settings.classes = [{"name": "od", "num": 2, "maf_min": 0.1, "coding": "0:1:0"}]
    out = json.load(open(run(settings)[0]))
    assert all(v["coding"] == "0:1:0" for v in out["simulations"][0]["variants"])


def test_cli_coding_and_epistasis_options(toy, tmp_path):
    base = ["--bgen_file_path", toy["bgen"], "--bed_regions_path", toy["bed"], "--my_chr", "all",
            "--seed", "3", "--h2", "0.1", "--num_sim", "2"]
    main(base + ["--out", str(tmp_path / "o"), "--name", "e", "--common_coding", "0:1:0",
                 "--epistasis", "num=1,eff_mean=1,eff_std_dev=0,among=rare|common"])
    t = json.load(open(tmp_path / "o" / "e.json"))
    assert t["settings"]["common_coding"] == "0:1:0" and t["settings"]["epistasis"][0]["num"] == 1
    main(["--config", str(tmp_path / "o" / "e.json"), "--out", str(tmp_path / "o2"), "--name", "e"])
    again = json.load(open(tmp_path / "o2" / "e.json"))
    assert again["simulations"][0]["epistatic_pairs"] == t["simulations"][0]["epistatic_pairs"]
    with pytest.raises(SystemExit):
        main(base + ["--rare_coding", "banana"])
    with pytest.raises(SystemExit):
        main(base + ["--epistasis", "num=0"])
