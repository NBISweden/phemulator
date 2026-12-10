import json

import numpy as np
import pandas as pd
import pytest

from phemulator.cli import main, run
from phemulator.confound import PCConfounder


def _structured_genotypes(rng, n=600, m=400):
    """Two populations with different allele frequencies: PC1 separates them."""
    group = np.arange(n) % 2
    base = rng.uniform(0.1, 0.5, m)
    shift = rng.normal(0, 0.12, m)
    freq = np.clip(base[:, None] + np.where(group[None, :] == 1, shift[:, None], -shift[:, None]), 0.02, 0.98)
    return rng.binomial(2, freq).astype(np.int8), group


def test_pc_confounder_recovers_structure_and_fixes_signs():
    rng = np.random.default_rng(0)
    G, group = _structured_genotypes(rng)
    pc = PCConfounder(G, 3)
    assert pc.pcs.shape == (600, 3)
    assert np.allclose(pc.pcs.std(axis=0), 1) and np.allclose(pc.pcs.mean(axis=0), 0)
    assert abs(np.corrcoef(pc.pcs[:, 0], group)[0, 1]) > 0.9           # PC1 separates the groups
    assert pc.explained[0] > pc.explained[1]
    for j in range(3):                                                  # sign convention
        assert pc.pcs[np.argmax(np.abs(pc.pcs[:, j])), j] > 0
    again = PCConfounder(G, 3)
    np.testing.assert_allclose(pc.pcs, again.pcs)                       # deterministic
    c, w = pc.draw(np.random.default_rng(1))
    assert c.mean() == pytest.approx(0, abs=1e-9) and c.std() == pytest.approx(1)
    assert np.sum(w ** 2) == pytest.approx(1)
    with pytest.raises(ValueError):
        PCConfounder(G, 0)
    with pytest.raises(ValueError):
        PCConfounder(G[:5], 5)


def test_confounded_run_writes_pcs_weights_and_null_phenotypes_with_the_confounder(settings, toy):
    settings.h2, settings.h2_confound, settings.confound_pcs, settings.confound_variants = 0.05, 0.5, 2, 200
    settings.num_sim, settings.n_null = 6, 30
    json_path, csv_path = run(settings)
    truth = json.load(open(json_path))
    assert truth["confounder"]["n_pcs"] == 2 and len(truth["confounder"]["pc_variance_share"]) == 2
    for sim in truth["simulations"]:
        assert len(sim["confounder_weights"]) == 2 and sim["confounder_share"] > 0
    assert 0.2 < np.mean([s["confounder_share"] for s in truth["simulations"]]) < 1.0   # n = 50: noisy
    pcs = pd.read_csv(csv_path.replace("phenotypes_", "").replace(".csv", ".pcs.txt"), sep="\t")
    assert list(pcs.columns) == ["#IID", "PC1", "PC2"]
    # the null phenotypes carry the confounder: they correlate with the PCs, unlike permuted ones
    nulls = pd.read_csv(csv_path.replace(".csv", ".null.csv")).drop(columns="IID").to_numpy()
    X = np.column_stack([np.ones(len(pcs)), pcs[["PC1", "PC2"]].to_numpy()])
    r2 = [1 - np.var(nulls[:, k] - X @ np.linalg.lstsq(X, nulls[:, k], rcond=None)[0]) / np.var(nulls[:, k])
          for k in range(nulls.shape[1])]
    assert 0.3 < np.mean(r2) < 0.7                                       # about h2_confound / (1 - h2)


def test_default_run_has_no_confounder_keys_and_is_unchanged(settings):
    out = json.load(open(run(settings)[0]))
    assert "confounder" not in out and "confounder_weights" not in out["simulations"][0]
    assert out["settings"]["h2_confound"] == 0.0


def test_confounder_option_errors(toy, tmp_path):
    base = ["--bgen_file_path", toy["bgen"], "--bed_regions_path", toy["bed"], "--my_chr", "all",
            "--out", str(tmp_path / "o"), "--seed", "1"]
    for extra in (["--h2_confound", "0.2"], ["--confound_pcs", "2"],
                  ["--h2", "0.5", "--h2_confound", "0.6", "--confound_pcs", "2"],
                  ["--penetrance", "0.5", "--h2_confound", "0.1", "--confound_pcs", "2"]):
        with pytest.raises(SystemExit):
            main(base + extra)


def test_cli_roundtrip_through_config(toy, tmp_path):
    args = ["--bgen_file_path", toy["bgen"], "--bed_regions_path", toy["bed"], "--my_chr", "all",
            "--seed", "5", "--h2", "0.1", "--h2_confound", "0.3", "--confound_pcs", "2",
            "--confound_variants", "150", "--num_sim", "3", "--name", "c"]
    main(args + ["--out", str(tmp_path / "a")])
    main(["--config", str(tmp_path / "a" / "c.json"), "--out", str(tmp_path / "b"), "--name", "c"])
    a = json.load(open(tmp_path / "a" / "c.json"))
    b = json.load(open(tmp_path / "b" / "c.json"))
    assert [s["confounder_weights"] for s in a["simulations"]] == \
           [s["confounder_weights"] for s in b["simulations"]]


def test_ld_prune_removes_redundant_variants_and_keeps_structure():
    from phemulator.confound import ld_prune
    rng = np.random.default_rng(3)
    G, group = _structured_genotypes(rng, n=600, m=200)
    dup = np.repeat(G, 3, axis=0)                     # every variant appears three times in a row
    kept = ld_prune(dup, 0.5)
    assert 150 <= len(kept) <= 200 and np.all(kept % 3 == 0)   # one copy of each (a few drop by chance)
    pc = PCConfounder(dup, 2, ld_prune_r2=0.5)
    assert 150 <= pc.n_variants <= 200
    assert abs(np.corrcoef(pc.pcs[:, 0], group)[0, 1]) > 0.9
