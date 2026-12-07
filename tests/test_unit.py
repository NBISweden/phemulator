from types import SimpleNamespace

import numpy as np
import pytest
from pybgen import PyBGEN

from phemulator.bed import read_bed_file
from phemulator.simulate import classify_maf, fix_gt, get_maf, variant_position


def test_writer_roundtrip(toy):
    with PyBGEN(toy["bgen"]) as bgen:
        assert (bgen.nb_variants, bgen.nb_samples) == (38, 50)
        info, dosage = bgen.get_variant("v_1_1025")[0]
        assert info.pos == 1025 and len(dosage) == 50
        assert set(np.unique(dosage)) <= {0.0, 1.0, 2.0}


def test_get_maf_dosages_and_missing():
    assert get_maf((None, [0, 0, 0, 1.0])) == pytest.approx(0.125)
    assert get_maf((None, [2, 2, 2, 1.0])) == pytest.approx(0.125)       # minor allele is folded
    assert get_maf((None, [0, 1, np.nan, np.nan])) == pytest.approx(0.25)  # NaN ignored
    assert get_maf((None, [0.5, 0.5])) == pytest.approx(0.25)             # fractional dosage
    assert np.isnan(get_maf((None, [np.nan, np.nan])))


@pytest.mark.parametrize("maf,expected", [(0.0, None), (np.nan, None), (0.01, "rare"),
                                          (0.05, "rare"), (0.0501, "common"), (0.5, "common")])
def test_classify_maf(maf, expected):
    assert classify_maf(maf, 0.05) == expected


def test_fix_gt_flips_reversed_coding():
    # Regression: the old code collapsed homozygotes to 0 instead of swapping them
    assert list(fix_gt([2, 2, 2, 1, 0])) == [0, 0, 0, 1, 2]


def test_fix_gt_keeps_correct_coding():
    assert list(fix_gt([0, 0, 1, 2])) == [0, 0, 1, 2]


def test_fix_gt_imputes_with_modal_genotype_before_flip():
    # modal genotype is 2 (reversed coding); NaN -> 2 -> 0 after the flip
    assert list(fix_gt([2, 2, 2, np.nan, 0])) == [0, 0, 0, 0, 2]
    assert list(fix_gt([0, 0, 1, np.nan])) == [0, 0, 1, 0]


def test_variant_position_fallback():
    assert variant_position(SimpleNamespace(pos=123, name="x_1_9")) == 123
    assert variant_position(SimpleNamespace(pos=0, name="cela1_red_15_13697173")) == 13697173
    assert variant_position(SimpleNamespace(pos=0, name="rs123abc")) is None


def test_read_bed_file_filters_by_chromosome(toy):
    assert [r["region_name"] for r in read_bed_file(toy["bed"], "1")] == ["REG_A", "REG_B"]
    assert len(read_bed_file(toy["bed"], "all")) == 3
    assert read_bed_file(toy["bed"], "7") == []


def test_read_bed_file_skips_malformed_lines(tmp_path):
    bed = tmp_path / "x.bed"
    bed.write_text("1\t1\t10\tR1\nbad line\n1\t5\t9\n")
    assert [r["region_name"] for r in read_bed_file(str(bed))] == ["R1"]
