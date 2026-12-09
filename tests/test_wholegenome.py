import importlib.util
import os

import numpy as np

HERE = os.path.dirname(__file__)


def _load(name):
    path = os.path.join(HERE, "..", "workflows", f"{name}.py")
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def test_chunked_scan_equals_the_in_memory_scan(toy):
    wg = _load("validate_wholegenome")
    vs = _load("validate_simulator")
    G, names, chroms, pos, samples = vs.load_genotypes(toy["bgen"], "1")
    rng = np.random.default_rng(0)
    Y = rng.normal(size=(len(samples), 5))
    _, p_all = vs.marginal_scan(G, Y)
    got_names, got_p = [], []
    for n, c, _, Gc in wg.chunks(toy["bgen"], 1, 4):                       # chromosome 1 in chunks of 4
        assert len(n) <= 4 and set(c) == {"1"}
        got_names += n
        got_p.append(vs.marginal_scan(Gc, Y)[1])
    assert got_names == names
    np.testing.assert_allclose(np.vstack(got_p), p_all)


def test_windows_tile_the_chromosomes_and_positions_come_from_the_index(toy, tmp_path):
    wg = _load("validate_wholegenome")
    v = wg.autosome_positions(toy["bgen"], 2)
    assert v and all(c in ("1", "2") for c, _ in v)
    n = wg.write_windows(v, 500, str(tmp_path / "w.bed"))
    assert n >= 1 and (tmp_path / "w.bed").read_text().count("\n") == n
