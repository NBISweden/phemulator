import json
import os

import pandas as pd
import pytest

from phemulator.cli import main

# Written by the Shiny explorer's default parameters (shiny/R/model.R::make_config); the R tests
# check that the explorer still produces exactly this file.
GOLDEN = os.path.join(os.path.dirname(__file__), "data", "shiny_default_config.json")


def _settings(out_dir):
    (path,) = [p for p in os.listdir(out_dir) if p.endswith(".json")]
    with open(os.path.join(out_dir, path)) as fh:
        return json.load(fh)["settings"]


def _data_args(toy, out):
    return ["--bgen_file_path", toy["bgen"], "--bed_regions_path", toy["bed"], "--my_chr", "all",
            "--out", str(out)]


def test_shiny_config_is_accepted_by_the_cli(toy, tmp_path):
    """Contract: what the R explorer exports runs unchanged, and its values reach the simulation."""
    main(["--config", GOLDEN, "--num_sim", "2", "--seed", "1"] + _data_args(toy, tmp_path))
    s = _settings(tmp_path)
    exported = json.load(open(GOLDEN))
    assert {k: s[k] for k in exported if k != "num_sim"} == {k: v for k, v in exported.items()
                                                             if k != "num_sim"}
    assert s["num_sim"] == 2  # command line wins over the config's 30


def test_config_values_are_used_and_cli_overrides(toy, tmp_path):
    cfg = tmp_path / "c.json"
    cfg.write_text(json.dumps({"num_rare": 3, "num_common": 2, "h2": 0.5}))
    out1, out2 = tmp_path / "a", tmp_path / "b"
    main(["--config", str(cfg), "--seed", "1"] + _data_args(toy, out1))
    s = _settings(out1)
    assert (s["num_rare"], s["num_common"], s["h2"]) == (3, 2, 0.5)
    main(["--config", str(cfg), "--num_rare", "1", "--seed", "1"] + _data_args(toy, out2))
    assert _settings(out2)["num_rare"] == 1


def test_config_can_supply_the_genotype_files(toy, tmp_path):
    cfg = tmp_path / "c.json"
    cfg.write_text(json.dumps({"bgen_file_path": toy["bgen"], "bed_regions_path": toy["bed"],
                               "my_chr": "all"}))
    main(["--config", str(cfg), "--out", str(tmp_path / "o"), "--seed", "1"])
    assert _settings(tmp_path / "o")["bgen_file_path"] == toy["bgen"]


def test_output_json_reproduces_the_run(toy, tmp_path):
    """The settings block of an output file (incl. the seed) is a valid --config."""
    first, second = tmp_path / "first", tmp_path / "second"
    main(["--seed", "42", "--h2", "0.3", "--name", "one"] + _data_args(toy, first))
    main(["--config", str(first / "one.json"), "--out", str(second), "--name", "two"])
    a = pd.read_csv(first / "phenotypes_one.csv")
    b = pd.read_csv(second / "phenotypes_two.csv")
    pd.testing.assert_frame_equal(a, b)


@pytest.mark.parametrize("content,message", [
    ("{not json", "--config"),
    ('["a list"]', "expected a JSON object"),
    ('{"num_rar": 2}', "unknown setting"),
    ('{"num_rare": "many"}', "invalid value"),
    ('{"num_rare": 2.5}', "must be an integer"),
])
def test_bad_config_is_a_clean_error(content, message, toy, tmp_path, capsys):
    cfg = tmp_path / "bad.json"
    cfg.write_text(content)
    with pytest.raises(SystemExit) as e:
        main(["--config", str(cfg), "--bgen_file_path", toy["bgen"]])
    assert e.value.code == 2
    assert message in capsys.readouterr().err


def test_missing_config_file(toy, capsys):
    with pytest.raises(SystemExit) as e:
        main(["--config", "/nonexistent/c.json", "--bgen_file_path", toy["bgen"]])
    assert e.value.code == 2 and "--config" in capsys.readouterr().err


def test_bgen_is_still_required(tmp_path, capsys):
    cfg = tmp_path / "c.json"
    cfg.write_text("{}")
    with pytest.raises(SystemExit) as e:
        main(["--config", str(cfg)])
    assert e.value.code == 2 and "--bgen_file_path is required" in capsys.readouterr().err


def test_explorer_config_with_the_newer_options_runs(toy, tmp_path):
    """The options the explorer can export beyond the defaults are accepted by --config."""
    cfg = {"num_rare": 1, "num_common": 1, "num_sim": 3, "common_coding": "recessive",
           "rare_coding": "dominant", "penetrance": 0.7, "phenocopy": 0.02, "n_cases": 5,
           "n_controls": 6, "n_null": 4, "mask_causal": True, "common_protective_fraction": 0.5}
    path = tmp_path / "c.json"
    path.write_text(json.dumps(cfg))
    out = tmp_path / "o"
    main(["--config", str(path), "--bgen_file_path", toy["bgen"], "--bed_regions_path", toy["bed"],
          "--my_chr", "all", "--seed", "1", "--out", str(out)])
    assert list(out.glob("*.causal_variants.txt")) and list(out.glob("*.null.pheno"))


def test_explorer_config_with_custom_classes_runs(toy, tmp_path):
    """The `classes` block the explorer exports (MAF-defined, no labels) is accepted by --config."""
    cfg = {"num_sim": 3, "h2": 0.1,
           "classes": [{"name": "rare", "num": 2, "maf_min": 0, "maf_max": 0.05, "eff_mean": 2,
                        "eff_std_dev": 0.3},
                       {"name": "common", "num": 1, "maf_min": 0.05, "maf_max": 0.5, "eff_mean": 0.3,
                        "eff_std_dev": 0.01, "protective_fraction": 0.5, "coding": "dominant"}]}
    path = tmp_path / "c.json"
    path.write_text(json.dumps(cfg))
    out = tmp_path / "o"
    main(["--config", str(path), "--bgen_file_path", toy["bgen"], "--bed_regions_path", toy["bed"],
          "--my_chr", "all", "--seed", "1", "--out", str(out)])
    truth = json.load(open(next(out.glob("*.json"))))
    assert {v["type"] for s in truth["simulations"] for v in s["variants"]} == {"rare", "common"}
