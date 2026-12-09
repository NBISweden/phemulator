import numpy as np
import pandas as pd
import pytest

from phemulator.cli import run
from phemulator.kinship import KinshipSampler, read_kinship


def _samples(settings):
    from pybgen import PyBGEN
    with PyBGEN(settings.bgen_file_path) as bgen:
        return list(bgen.samples)


def _family_matrix(n, block=5, rho=0.5):
    """Blocks of `block` relatives with correlation rho."""
    K = np.eye(n)
    for s in range(0, n, block):
        K[s:s + block, s:s + block] = rho
        K[np.arange(s, min(s + block, n)), np.arange(s, min(s + block, n))] = 1.0
    return K


def _write_csv(path, K, ids):
    pd.DataFrame(K, index=ids, columns=ids).to_csv(path)
    return str(path)


def test_sampler_reproduces_the_covariance():
    rng = np.random.default_rng(0)
    K = _family_matrix(20)
    smp = KinshipSampler(K)
    U = np.array([smp.draw(rng) for _ in range(20000)])
    assert np.abs(np.cov(U.T) - K).max() < 0.06
    assert smp.clipped_fraction < 1e-9


def test_plink_rel_and_csv_formats_agree_and_align_to_samples(settings, tmp_path):
    ids = _samples(settings)
    K = _family_matrix(len(ids))
    csv = _write_csv(tmp_path / "k.csv", K, ids)
    np.savetxt(tmp_path / "k.rel", K, delimiter="\t")
    pd.DataFrame({"#FID": ids, "IID": ids}).to_csv(tmp_path / "k.rel.id", sep="\t", index=False)
    assert np.allclose(read_kinship(csv, ids), read_kinship(str(tmp_path / "k.rel"), ids))
    perm = list(reversed(ids))                     # alignment follows the requested order
    assert np.allclose(read_kinship(csv, perm), K[::-1, ::-1])
    with pytest.raises(ValueError, match="missing"):
        read_kinship(csv, ids + ["nobody"])


def test_background_is_shared_among_relatives_and_keeps_total_variance(settings, tmp_path):
    ids = _samples(settings)
    n = len(ids)
    settings.kinship_file = _write_csv(tmp_path / "k.csv", _family_matrix(n, 5, 0.8), ids)
    settings.h2, settings.h2_background, settings.num_sim = 0.1, 0.6, 1500
    _, csv = run(settings)
    Y = pd.read_csv(csv).drop(columns="IID").to_numpy()
    assert Y.shape[0] == n
    var = Y.var(axis=0).mean()
    assert var == pytest.approx(1.0, abs=0.15)
    within = np.mean([np.corrcoef(Y[0], Y[1])[0, 1], np.corrcoef(Y[5], Y[6])[0, 1]])
    cov01 = np.mean(Y[0] * Y[1] - Y[0].mean() * Y[1].mean())
    assert cov01 == pytest.approx(0.6 * 0.8, abs=0.15)         # about 5 standard errors          # h2_background * K[0, 1]
    cov_between = np.mean(Y[0] * Y[7] - Y[0].mean() * Y[7].mean())
    assert abs(cov_between) < 0.15 and within > 0.3


def test_null_phenotypes_follow_the_background_not_permutation(settings, tmp_path):
    ids = _samples(settings)
    settings.kinship_file = _write_csv(tmp_path / "k.csv", _family_matrix(len(ids), 5, 0.8), ids)
    settings.h2, settings.h2_background, settings.num_sim, settings.n_null = 0.1, 0.6, 2, 2000
    _, csv = run(settings)
    N = pd.read_csv(csv.replace(".csv", ".null.csv")).drop(columns="IID").to_numpy()
    assert N.shape[1] == 2000
    assert np.mean(N[0] * N[1] - N[0].mean() * N[1].mean()) == pytest.approx(0.6 * 0.8, abs=0.15)
    assert N.var(axis=0).mean() == pytest.approx(1.0, abs=0.15)


def test_default_run_is_unchanged_and_misuse_is_an_error(settings, tmp_path):
    ids = _samples(settings)
    settings.num_sim = 3
    settings.h2 = 0.2
    a = pd.read_csv(run(settings)[1])
    settings.out += "_k"
    settings.kinship_file = _write_csv(tmp_path / "k.csv", np.eye(len(ids)), ids)
    with pytest.raises(SystemExit, match="together"):          # file without a background share
        run(settings)
    settings.h2_background = 0.3
    settings.h2 = None
    with pytest.raises(SystemExit, match="needs --h2"):
        run(settings)
    settings.h2, settings.h2_background = 0.8, 0.3
    with pytest.raises(SystemExit, match="needs --h2"):         # h2 + background >= 1
        run(settings)
    settings.out = settings.out + "_2"
    settings.kinship_file = ""
    settings.h2_background = 0.0
    settings.h2 = 0.2
    pd.testing.assert_frame_equal(a, pd.read_csv(run(settings)[1]))


def test_variant_background_covariance_is_the_genomic_relationship_matrix():
    from phemulator.kinship import VariantBackground

    rng = np.random.default_rng(1)
    m, n = 400, 30
    fam = np.repeat(rng.binomial(2, 0.4, size=(m, n // 6)), 6, axis=1)
    geno = np.where(rng.random((m, n)) < 0.8, fam, rng.binomial(2, 0.4, size=(m, n)))
    bg = VariantBackground(geno)
    U = np.array([bg.draw(rng) for _ in range(20000)])
    p = geno.mean(1) / 2
    Z = (geno - 2 * p[:, None]) / np.sqrt(2 * p * (1 - p))[:, None]
    assert np.abs(np.cov(U.T) - Z.T @ Z / m).max() < 0.08
    assert abs(np.diag(np.cov(U.T)).mean() - 1) < 0.1


def test_background_from_random_variants_end_to_end(settings):
    settings.h2, settings.h2_background, settings.background_variants = 0.1, 0.5, 40
    settings.num_sim, settings.n_null = 200, 50
    _, csv = run(settings)
    Y = pd.read_csv(csv).drop(columns="IID").to_numpy()
    assert Y.var(axis=0).mean() == pytest.approx(1.0, abs=0.2)
    assert pd.read_csv(csv.replace(".csv", ".null.csv")).shape[1] == 51


def test_background_options_are_exclusive(settings, tmp_path):
    ids = _samples(settings)
    settings.h2, settings.h2_background, settings.background_variants = 0.1, 0.3, 10
    settings.kinship_file = _write_csv(tmp_path / "k.csv", np.eye(len(ids)), ids)
    with pytest.raises(SystemExit, match="either"):
        run(settings)
    settings.kinship_file, settings.background_chr = "", "99"
    with pytest.raises(SystemExit, match="not in the BGEN index"):
        run(settings)
