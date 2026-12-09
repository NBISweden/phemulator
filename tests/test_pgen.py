import json
import os

import numpy as np
import pytest

pytest.importorskip("pgenlib")

from phemulator.cli import run  # noqa: E402
from phemulator.genotypes import PgenGenotypes, chromosome_counts, open_genotypes  # noqa: E402

EXAMPLES = os.path.join(os.path.dirname(__file__), "..", "examples")
PGEN = os.path.join(EXAMPLES, "toy.pgen")


def test_pgen_matches_the_bgen_it_was_made_from(toy):
    with open_genotypes(PGEN) as pg, open_genotypes(toy["bgen"]) as bg:
        assert pg.samples == list(bg.samples) and pg.nb_samples == bg.nb_samples
        a, b = list(pg.iter_variants()), list(bg.iter_variants())
        assert [i.name for i, _ in a] == [i.name for i, _ in b]
        for (ia, da), (ib, db) in zip(a, b):
            assert (ia.chrom, ia.pos) == (str(ib.chrom), ib.pos)
            np.testing.assert_array_equal(da, np.asarray(db, dtype=float))


def test_pgen_lookup_region_and_counts(toy):
    with open_genotypes(PGEN) as pg:
        info, d = pg.get_variant("v_1_1000")[0]
        assert info.pos == 1000 and len(d) == pg.nb_samples
        inside = [i.name for i, _ in pg.iter_variants_in_region("1", 1000, 1100)]
        assert inside and all(n.startswith("v_1_") for n in inside)
        first = pg.next()[0]
        assert first.name == pg.infos[0].name
        with pytest.raises(ValueError):
            pg.get_variant("nope")
    assert chromosome_counts(PGEN) == chromosome_counts_from(toy)


def chromosome_counts_from(toy):
    c = chromosome_counts(toy["bgen"])
    return {str(k): v for k, v in c.items()}


def test_run_on_pgen_gives_the_same_simulation_as_on_bgen(settings, toy, tmp_path):
    settings.h2, settings.num_sim = 0.1, 4
    a = json.load(open(run(settings)[0]))
    settings.bgen_file_path, settings.out = PGEN, str(tmp_path / "pg")
    b = json.load(open(run(settings)[0]))
    for x, y in zip(a["simulations"], b["simulations"]):
        assert x["region"] == y["region"]
        assert [(v["variant_name"], v["eff"], v["maf"]) for v in x["variants"]] == \
               [(v["variant_name"], v["eff"], v["maf"]) for v in y["variants"]]
        assert x["y_mean"] == pytest.approx(y["y_mean"]) and x["y_sd"] == pytest.approx(y["y_sd"])


def test_missing_companion_file_is_a_clear_error(tmp_path):
    import shutil
    shutil.copy(PGEN, tmp_path / "x.pgen")
    with pytest.raises(FileNotFoundError, match="pvar"):
        PgenGenotypes(str(tmp_path / "x.pgen"))
