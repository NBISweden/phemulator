import numpy as np
import pandas as pd
import pytest
from pybgen import PyBGEN

from phemulator.cli import main, run
from phemulator.score import calibrated_power, read_regions, read_truth, region_of_variants, score
from phemulator.simulate import variant_position


def _variants(bgen_path):
    with PyBGEN(bgen_path) as bgen:
        return [(info.name, str(info.chrom), variant_position(info)) for info, _ in bgen.iter_variants()]


@pytest.fixture
def run_dir(settings, tmp_path):
    settings.num_sim, settings.num_rare, settings.num_common = 12, 2, 1
    json_path, _ = run(settings)
    return json_path, tmp_path


def _write_plink2(path, variants, causal, p_causal=1e-12, p_other=0.5):
    rows = [("#CHROM POS ID REF ALT A1 TEST OBS_CT BETA SE T_STAT P ERRCODE").split()]
    for name, chrom, pos in variants:
        rows.append([chrom, int(pos), name, "A", "G", "G", "ADD", 50, 0, 1, 0,
                     p_causal if name in causal else p_other, "."])
    pd.DataFrame(rows[1:], columns=rows[0]).to_csv(path, sep="\t", index=False)


def test_score_plink2_perfect_results(run_dir, settings):
    json_path, tmp = run_dir
    truth = read_truth(json_path)
    variants = _variants(settings.bgen_file_path)
    rng = np.random.default_rng(0)
    for s in truth["sims"]:
        k = s["phenotype"].split("_")[-1]
        _write_plink2(tmp / f"{s['phenotype']}.glm.linear", variants, set(s["causal"]))
        # null phenotypes: nothing is significant
        _write_plink2(tmp / f"n_{k}.glm.linear", variants, set(), p_other=0.5)
        t = pd.read_csv(tmp / f"n_{k}.glm.linear", sep="\t")
        t["P"] = rng.uniform(0.01, 1, len(t))
        t.to_csv(tmp / f"n_{k}.glm.linear", sep="\t", index=False)
    out = score(truth, str(tmp / "{phenotype}.glm.linear"), "plink2",
                null=str(tmp / "n_{index}.glm.linear"))
    r = out.iloc[0]
    assert r.power_variant == 1.0 and r.power_region_variant_bonferroni == 1.0
    assert r.false_discovery_proportion == 0.0
    assert r.power_calibrated == 1.0 and r.calibration_threshold_log10p < 12
    assert 0.0 <= r.type_I_p005 <= 0.2 and r.fwer_bonferroni == 0.0


def test_score_detects_missed_and_false_discoveries(run_dir, settings):
    json_path, tmp = run_dir
    truth = read_truth(json_path)
    variants = _variants(settings.bgen_file_path)
    regions = read_regions(truth["settings"]["bed_regions_path"])
    tab = pd.DataFrame(variants, columns=["name", "chrom", "pos"])
    tab["region"] = region_of_variants(tab, regions)
    for s in truth["sims"]:
        outside = tab[tab["region"] != s["region"]]["name"]      # outside the causal region
        _write_plink2(tmp / f"{s['phenotype']}.glm.linear", variants, {sorted(outside)[0]})
    r = score(truth, str(tmp / "{phenotype}.glm.linear"), "plink2").iloc[0]
    assert r.power_variant == 0.0
    assert r.false_discovery_proportion == 1.0   # the one significant variant is not causal


def test_score_rvtests_region_results(run_dir):
    json_path, tmp = run_dir
    truth = read_truth(json_path)
    regions = read_regions(truth["settings"]["bed_regions_path"])
    for s in truth["sims"]:
        k = s["phenotype"].split("_")[-1]
        for kind, fname in (("real", f"{s['phenotype']}.assoc"), ("null", f"n_{k}.assoc")):
            p = [1e-9 if (kind == "real" and n == s["region"]) else 0.4 for n in regions["name"]]
            pd.DataFrame({"Range": regions["name"], "Pvalue": p}).to_csv(tmp / fname, sep="\t", index=False)
    r = score(truth, str(tmp / "{phenotype}.assoc"), "rvtests", null=str(tmp / "n_{index}.assoc")).iloc[0]
    assert r.power_region_bonferroni == 1.0 and r.power_calibrated == 1.0
    assert "power_variant" not in r.index        # a set-level method has no per-variant power


def test_calibrated_power_has_the_right_size_and_detects_signal():
    rng = np.random.default_rng(0)
    n_win, n = 40, 400
    wins = [f"w{i}" for i in range(n_win)]
    null = pd.DataFrame(rng.uniform(size=(n_win, n)), index=wins)
    causal = [wins[k % n_win] for k in range(n)]
    real0 = pd.DataFrame(rng.uniform(size=(n_win, n)), index=wins)
    power0, thr = calibrated_power(real0, null, causal)
    assert power0 < 0.02 and thr > 0
    real1 = real0.copy()
    for k, w in enumerate(causal):
        real1.at[w, k] = 1e-12
    assert calibrated_power(real1, null, causal)[0] == 1.0


def test_region_assignment_uses_chromosome_and_position(toy):
    regions = read_regions(toy["bed"])
    first = regions.iloc[0]
    tab = pd.DataFrame({"chrom": [first.chrom, first.chrom, "99"],
                        "pos": [first.start, first.stop, first.start]})
    got = region_of_variants(tab, regions)
    assert got.iloc[0] == first["name"] and got.iloc[1] != first["name"] and got.iloc[2] is None


def test_score_cli_and_missing_file(run_dir, settings, capsys):
    json_path, tmp = run_dir
    variants = _variants(settings.bgen_file_path)
    for s in read_truth(json_path)["sims"]:
        _write_plink2(tmp / f"{s['phenotype']}.glm.linear", variants, set(s["causal"]))
    out = tmp / "score.tsv"
    main(["score", "--truth", json_path, "--results", str(tmp / "{phenotype}.glm.linear"),
          "--out", str(out)])
    assert pd.read_csv(out, sep="\t").loc[0, "power_variant"] == 1.0
    with pytest.raises(SystemExit):
        main(["score", "--truth", json_path, "--results", str(tmp / "missing_{phenotype}.txt")])


def test_explicit_simulate_subcommand_is_the_default(toy, tmp_path):
    main(["simulate", "--bgen_file_path", toy["bgen"], "--bed_regions_path", toy["bed"],
          "--my_chr", "all", "--seed", "2", "--out", str(tmp_path / "o")])
    assert list((tmp_path / "o").glob("*.json"))


def test_masked_causal_variants_are_reported_and_region_power_uses_neighbours(run_dir, settings):
    json_path, tmp = run_dir
    truth = read_truth(json_path)
    regions = read_regions(truth["settings"]["bed_regions_path"])
    variants = _variants(settings.bgen_file_path)
    tab = pd.DataFrame(variants, columns=["name", "chrom", "pos"])
    tab["region"] = region_of_variants(tab, regions)
    for s in truth["sims"]:
        neighbour = next(n for n, r in zip(tab["name"], tab["region"])
                         if r == s["region"] and n not in s["causal"])
        keep = [v for v in variants if v[0] not in s["causal"]]            # causal variants masked
        _write_plink2(tmp / f"{s['phenotype']}.glm.linear", keep, {neighbour})
    r = score(truth, str(tmp / "{phenotype}.glm.linear"), "plink2").iloc[0]
    assert r.n_causal_not_tested == sum(len(s["causal"]) for s in truth["sims"])
    assert np.isnan(r.power_variant)
    assert r.power_region_variant_bonferroni == 1.0          # found through a variant in the region


def test_schema_version_and_causal_variant_list(settings):
    import json
    settings.mask_causal, settings.num_sim = True, 3
    json_path, _ = run(settings)
    data = json.load(open(json_path))
    assert data["schema_version"] == 2
    listed = open(json_path.replace(".json", ".causal_variants.txt")).read().split()
    expected = sorted({v["variant_name"] for s in data["simulations"] for v in s["variants"]})
    assert listed == expected
    settings.mask_causal, settings.out = False, settings.out + "_n"
    json2, _ = run(settings)
    import os
    assert not os.path.exists(json2.replace(".json", ".causal_variants.txt"))
