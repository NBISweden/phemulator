import importlib.util
import os

import pandas as pd

HERE = os.path.dirname(__file__)


def _load():
    path = os.path.join(HERE, "..", "workflows", "validate_simulator.py")
    spec = importlib.util.spec_from_file_location("validate_simulator", path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def test_validation_workflow_is_calibrated_and_reproducible(tmp_path):
    v = _load()
    argv = ["--n-sim", "40", "--n-samples", "1000", "--outdir"]
    v.main(argv + [str(tmp_path / "a")])
    v.main(argv + [str(tmp_path / "b")])
    a = pd.read_csv(tmp_path / "a" / "validation_summary.tsv", sep="\t")
    b = pd.read_csv(tmp_path / "b" / "validation_summary.tsv", sep="\t")
    pd.testing.assert_frame_equal(a, b)                       # seeded -> identical
    assert (a["realised_R2_mean"] - a["h2"]).abs().max() < 0.03   # introduced h2 is realised
    assert a["effect_ratio"].between(0.7, 1.3).all()              # effects recovered
    assert a["null_p<0.05"].between(0.03, 0.07).all()             # type I error ~ nominal
    assert a["null_lambda_GC"].between(0.85, 1.15).all()


def test_penetrance_matches_liability_model(tmp_path):
    path = os.path.join(HERE, "..", "workflows", "validate_penetrance.py")
    spec = importlib.util.spec_from_file_location("validate_penetrance", path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    mod.main(["--n-sim", "40", "--n-samples", "2000", "--outdir", str(tmp_path)])
    t = pd.read_csv(tmp_path / "penetrance_validation.tsv", sep="\t")
    pen = t[t.quantity.str.startswith("penetrance")]
    assert len(pen) >= 6 and pen["abs_diff"].max() < 0.04


def test_calibrated_power_has_the_right_size_and_detects_signal():
    import numpy as np

    path = os.path.join(HERE, "..", "workflows", "compare_tools.py")
    spec = importlib.util.spec_from_file_location("compare_tools", path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)

    rng = np.random.default_rng(0)
    n_win, n = 40, 400
    wins = [f"w{i}" for i in range(n_win)]
    null = pd.DataFrame(rng.uniform(size=(n_win, n)), index=wins)
    causal = [wins[k % n_win] for k in range(n)]

    # signal-free "real" phenotypes: the hit rate of the causal window is at most ~ level / windows
    real0 = pd.DataFrame(rng.uniform(size=(n_win, n)), index=wins)
    power0, thr = mod.calibrated_power(real0, null, causal)
    assert power0 < 0.02 and thr > 0

    # a clear signal in the causal window is detected, however many windows there are
    real1 = real0.copy()
    for k, w in enumerate(causal):
        real1.at[w, k] = 1e-12
    assert mod.calibrated_power(real1, null, causal)[0] == 1.0


def test_mixed_model_is_calibrated_under_a_kinship_background():
    import sys

    import numpy as np
    sys.path.insert(0, os.path.join(HERE, "..", "workflows"))
    import validate_kinship as mod
    rng = np.random.default_rng(3)
    n, m = 300, 200
    K = np.eye(n)
    for s in range(0, n, 6):
        K[s:s + 6, s:s + 6] = 0.7
        K[np.arange(s, s + 6), np.arange(s, s + 6)] = 1.0
    G = rng.binomial(2, 0.3, size=(m, n)).astype(float)
    fam = np.repeat(rng.binomial(2, 0.3, size=(m, n // 6)), 6, axis=1)      # genotypes follow families
    G = np.where(rng.random((m, n)) < 0.7, fam, G)
    from phemulator.kinship import KinshipSampler
    smp = KinshipSampler(K)
    Y = np.array([np.sqrt(0.5) * smp.draw(rng) + np.sqrt(0.5) * rng.normal(size=n) for _ in range(150)]).T
    p_lmm, h = mod.MixedModel(K, G).scan(Y)
    p_naive = mod.marginal_scan(G, Y)[1]
    assert abs(np.mean(p_lmm < 0.05) - 0.05) < 0.02 and abs(h.mean() - 0.5) < 0.1
    assert np.mean(p_naive < 0.05) > 0.08
