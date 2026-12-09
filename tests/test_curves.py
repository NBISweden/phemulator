import numpy as np
import pandas as pd
import pytest

from phemulator import curves as cv
from phemulator.cli import main


def test_auc_known_values():
    assert cv.auc([5, 4, 1, 0], [1, 1, 0, 0]) == 1.0
    assert cv.auc([0, 1, 4, 5], [1, 1, 0, 0]) == 0.0
    assert cv.auc([1, 1, 1, 1], [1, 0, 1, 0]) == 0.5                       # ties count half
    assert cv.auc([3, 2, 2, 1], [1, 1, 0, 0]) == pytest.approx(0.875)      # (3>2, 3>1, 2=2, 2>1) = 3.5 / 4
    assert np.isnan(cv.auc([1, 2], [1, 1])) and np.isnan(cv.auc([1, 2], [0, 0]))
    rng = np.random.default_rng(0)
    assert abs(cv.auc(rng.normal(size=4000), rng.random(4000) < 0.3) - 0.5) < 0.04
    assert cv.auc([np.nan, 5, 1], [0, 1, 0]) == 1.0                         # NaN statistics are dropped


def test_roc_is_monotone_starts_at_zero_ends_at_one_and_matches_auc():
    rng = np.random.default_rng(1)
    stats = [np.r_[rng.normal(1.5, 1, 5), rng.normal(0, 1, 300)] for _ in range(20)]
    labels = [np.r_[np.ones(5, bool), np.zeros(300, bool)] for _ in range(20)]
    r = cv.roc(stats, labels)
    assert r["fpr"].iloc[0] == 0 and r["tpr"].iloc[0] == 0
    assert r["fpr"].iloc[-1] == 1 and r["tpr"].iloc[-1] == 1
    assert (np.diff(r["fpr"]) >= 0).all() and (np.diff(r["tpr"]) >= 0).all()
    area = np.trapezoid(r["tpr"], r["fpr"]) if hasattr(np, "trapezoid") else np.trapz(r["tpr"], r["fpr"])
    pooled = cv.auc(np.concatenate(stats), np.concatenate(labels))
    assert area == pytest.approx(pooled, abs=0.01)
    assert len(cv.roc(stats, labels, max_points=50)) <= 52


def test_power_curves_are_monotone_and_consistent_with_calibrated_power():
    rng = np.random.default_rng(2)
    null_max = np.abs(rng.normal(size=500)) + 1
    pos = rng.normal(3, 1, 400)
    f = cv.power_vs_fwer(pos, null_max)
    assert (np.diff(f["power"]) >= -1e-12).all() and (np.diff(f["alpha"]) > 0).all()
    at05 = f[np.isclose(f["alpha"], 0.05)].iloc[0]
    thr = np.quantile(null_max, 0.95, method="higher")
    assert at05["threshold_log10p"] == thr and at05["power"] == pytest.approx((pos > thr).mean())
    t = cv.power_vs_threshold(pos)
    assert (np.diff(t["power"]) <= 1e-12).all() and t["power"].iloc[0] >= 0.99


def test_score_curves_and_auc_end_to_end(tmp_path, settings):
    from pybgen import PyBGEN

    from phemulator.cli import run
    from phemulator.score import read_regions, read_truth, region_of_variants, score
    from phemulator.simulate import variant_position

    settings.num_sim, settings.num_rare, settings.num_common = 10, 2, 1
    json_path, _ = run(settings)
    truth = read_truth(json_path)
    regions = read_regions(truth["settings"]["bed_regions_path"])
    with PyBGEN(settings.bgen_file_path) as bgen:
        variants = [(i.name, str(i.chrom), variant_position(i)) for i, _ in bgen.iter_variants()]
    tab = pd.DataFrame(variants, columns=["name", "chrom", "pos"])
    tab["region"] = region_of_variants(tab, regions)
    rng = np.random.default_rng(0)
    for kind, n in (("real", len(truth["sims"])), ("null", 10)):
        for k in range(n):
            causal = set(truth["sims"][k]["causal"]) if kind == "real" else set()
            p = rng.uniform(0.05, 1, len(tab))
            p[tab["name"].isin(causal)] = 1e-10                         # causal variants always on top
            name = truth["sims"][k]["phenotype"] if kind == "real" else f"n_{k + 1}"
            pd.DataFrame({"#CHROM": tab["chrom"], "POS": tab["pos"], "ID": tab["name"], "TEST": "ADD",
                          "P": p}).to_csv(tmp_path / f"{kind}.{name}.glm.linear", sep="\t", index=False)
    table, curves = score(truth, str(tmp_path / "real.{phenotype}.glm.linear"), "plink2",
                          null=str(tmp_path / "null.n_{index}.glm.linear"), curves=True)
    r = table.iloc[0]
    assert r.auc_variant == 1.0 and r.auc_region == 1.0
    assert set(curves) == {"roc_variant", "roc_region", "power_threshold", "power_fwer"}
    assert curves["power_fwer"]["power"].iloc[-1] == 1.0
    prefix = str(tmp_path / "c")
    main(["score", "--truth", json_path, "--results", str(tmp_path / "real.{phenotype}.glm.linear"),
          "--null", str(tmp_path / "null.n_{index}.glm.linear"), "--curves", prefix])
    back = cv.read_curves(prefix)
    assert set(back) == set(curves)
    pd.testing.assert_frame_equal(back["roc_region"], curves["roc_region"], check_exact=False,
                                  check_dtype=False, rtol=1e-4)
    # without null phenotypes there is no error-rate curve
    _, no_null = score(truth, str(tmp_path / "real.{phenotype}.glm.linear"), "plink2", curves=True)
    assert "power_fwer" not in no_null


def test_plot_writes_a_figure_and_overlays_methods(tmp_path):
    pytest.importorskip("matplotlib")
    rng = np.random.default_rng(3)
    methods = {}
    for name, shift in (("a", 3.0), ("b", 1.0)):
        stats = [np.r_[rng.normal(shift, 1, 2), rng.normal(0, 1, 100)] for _ in range(30)]
        labels = [np.r_[np.ones(2, bool), np.zeros(100, bool)] for _ in range(30)]
        pos = np.array([s[:2].max() for s in stats])
        methods[name] = {"roc_region": cv.roc(stats, labels), "power_threshold": cv.power_vs_threshold(pos),
                         "power_fwer": cv.power_vs_fwer(pos, np.array([s[2:].max() for s in stats]))}
        cv.write_curves(methods[name], str(tmp_path / name))
    main(["plot", "--curves", f"a={tmp_path / 'a'}", f"b={tmp_path / 'b'}", "--out", str(tmp_path / "f.png")])
    assert (tmp_path / "f.png").stat().st_size > 5000
    with pytest.raises(SystemExit):
        main(["plot", "--curves", f"a={tmp_path / 'nothing'}", "--out", str(tmp_path / "g.png")])
