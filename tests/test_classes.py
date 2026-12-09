import json

import pandas as pd
import pytest
from pybgen import PyBGEN

from phemulator import classes as cls
from phemulator.cli import main, run


def test_normalise_defaults_and_errors():
    out = cls.normalise_classes([{"name": "lof", "num": 2, "label": "lof|stop", "eff_sd": 0.2}])
    assert out[0]["label"] == ["lof", "stop"] and out[0]["eff_std_dev"] == 0.2
    assert out[0]["maf_max"] == 0.5 and out[0]["coding"] == "additive"
    for bad in ([], [{"name": ""}], [{"name": "a"}, {"name": "a"}], [{"name": "a", "nope": 1}],
                [{"name": "a", "maf_min": 0.3, "maf_max": 0.2}], [{"name": "a", "coding": "x"}],
                [{"name": "a", "protective_fraction": 2}], [{"name": "a", "num": 0}]):
        with pytest.raises(ValueError):
            cls.normalise_classes(bad)


def test_parse_class_option():
    assert cls.parse_class_option("name=a,num=2,label=x|y") == {"name": "a", "num": "2", "label": "x|y"}
    with pytest.raises(ValueError):
        cls.parse_class_option("name")


def test_eligibility_rules():
    specs = cls.normalise_classes([{"name": "rare_lof", "label": "lof", "maf_max": 0.05},
                                   {"name": "any_unannotated", "label": "unannotated"}])
    assert cls.eligible_classes(specs, "lof", 0.01) == [0]
    assert cls.eligible_classes(specs, "lof", 0.2) == []              # too common for class 0
    assert cls.eligible_classes(specs, None, 0.2) == [1]
    assert cls.eligible_classes(specs, "missense", 0.01) == []
    assert cls.eligible_classes(specs, None, 0.0) == []               # monomorphic


def _annotation(toy, tmp_path, by="id"):
    with PyBGEN(toy["bgen"]) as b:
        infos = [i for i, _ in b.iter_variants()]
    labels = ["lof" if k % 3 == 0 else "missense" if k % 3 == 1 else "synonymous"
              for k in range(len(infos))]
    if by == "id":
        t = pd.DataFrame({"variant_id": [i.name for i in infos], "class": labels})
    else:
        from phemulator.simulate import variant_position
        t = pd.DataFrame({"chrom": [i.chrom for i in infos], "pos": [variant_position(i) for i in infos],
                          "class": labels})
    path = tmp_path / "ann.tsv"
    t.to_csv(path, sep="\t", index=False)
    return str(path), dict(zip([i.name for i in infos], labels))


@pytest.mark.parametrize("by", ["id", "pos"])
def test_load_annotation_both_keys(toy, tmp_path, by):
    path, _ = _annotation(toy, tmp_path, by)
    by_id, by_pos = cls.load_annotation(path)
    assert (len(by_id) > 0) == (by == "id") and (len(by_pos) > 0) == (by == "pos")


def test_annotation_needs_class_column(tmp_path):
    (tmp_path / "x.tsv").write_text("variant_id\tfoo\nv1\ta\n")
    with pytest.raises(ValueError, match="class"):
        cls.load_annotation(str(tmp_path / "x.tsv"))


@pytest.mark.parametrize("by", ["id", "pos"])
def test_run_with_classes_draws_each_class_from_its_label(settings, toy, tmp_path, by):
    path, truth = _annotation(toy, tmp_path, by)
    settings.annotation_file = path
    settings.num_sim = 6
    settings.classes = [{"name": "lof", "num": 1, "label": "lof", "eff_mean": 3.0, "eff_std_dev": 0.01},
                        {"name": "mis", "num": 1, "label": "missense", "eff_mean": 0.5,
                         "eff_std_dev": 0.01, "coding": "dominant"}]
    out = json.load(open(run(settings)[0]))
    assert out["settings"]["classes"][0]["name"] == "lof"
    for sim in out["simulations"]:
        by_type = {v["type"]: v for v in sim["variants"]}
        assert set(by_type) == {"lof", "mis"}
        assert by_type["lof"]["annotation"] == "lof" and by_type["mis"]["annotation"] == "missense"
        if by == "id":
            assert truth[by_type["lof"]["variant_name"]] == "lof"
        assert abs(by_type["lof"]["eff"] - 3.0) < 0.1 and abs(by_type["mis"]["eff"] - 0.5) < 0.1


def test_classes_without_annotation_use_maf_only_and_match_per_class_counts(settings):
    settings.classes = [{"name": "rare", "num": 2, "maf_max": 0.05},
                        {"name": "common", "num": 1, "maf_min": 0.05}]
    settings.num_sim = 4
    out = json.load(open(run(settings)[0]))
    for sim in out["simulations"]:
        types = [v["type"] for v in sim["variants"]]
        assert types.count("rare") == 2 and types.count("common") == 1
        assert all((v["maf"] <= 0.05) == (v["type"] == "rare") for v in sim["variants"])
        assert len({v["variant_name"] for v in sim["variants"]}) == 3


def test_protective_fraction_and_h2_apply_per_class(settings):
    settings.classes = [{"name": "up", "num": 2, "maf_max": 0.5, "eff_mean": 1.0, "eff_std_dev": 0.01},
                        {"name": "down", "num": 2, "maf_max": 0.5, "eff_mean": 1.0, "eff_std_dev": 0.01,
                         "protective_fraction": 1.0}]
    settings.num_rare, settings.num_common, settings.h2, settings.num_sim = 1, 1, 0.1, 3
    out = json.load(open(run(settings)[0]))
    for sim in out["simulations"]:
        for v in sim["variants"]:
            assert v["protective"] == (v["type"] == "down")
            assert (v["eff"] < 0) == (v["type"] == "down")
            assert "eff_scaled" in v


def test_too_few_eligible_variants_is_a_clear_error(settings, toy, tmp_path):
    path, _ = _annotation(toy, tmp_path)
    settings.annotation_file = path
    settings.classes = [{"name": "lof", "num": 10_000, "label": "lof"}]
    with pytest.raises(SystemExit, match="No region"):
        run(settings)


def test_default_mode_is_unchanged_when_no_classes(settings):
    a = json.load(open(run(settings)[0]))
    assert "classes" not in a["simulations"][0]["variants"][0]
    assert a["settings"]["classes"] is None


def test_cli_class_option_and_config(toy, tmp_path):
    path, _ = _annotation(toy, tmp_path)
    args = ["--bgen_file_path", toy["bgen"], "--bed_regions_path", toy["bed"], "--my_chr", "all",
            "--out", str(tmp_path / "o"), "--seed", "3", "--annotation_file", path, "--name", "c",
            "--class", "name=lof,num=1,label=lof,eff_mean=2", "--class", "name=other,num=1,maf_max=0.5"]
    main(args)
    out = json.load(open(tmp_path / "o" / "c.json"))
    assert [c["name"] for c in out["settings"]["classes"]] == ["lof", "other"]
    # the output file doubles as a config that reproduces the run
    main(["--config", str(tmp_path / "o" / "c.json"), "--out", str(tmp_path / "o2"), "--name", "c"])
    again = json.load(open(tmp_path / "o2" / "c.json"))
    assert again["simulations"][0]["variants"] == out["simulations"][0]["variants"]
    with pytest.raises(SystemExit):                       # a labelled class needs an annotation file
        main(["--bgen_file_path", toy["bgen"], "--bed_regions_path", toy["bed"],
              "--class", "name=a,label=lof"])
