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
    assert (a["realised_R2_mean"] - a["h2"]).abs().max() < 0.03   # planted h2 is realised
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
