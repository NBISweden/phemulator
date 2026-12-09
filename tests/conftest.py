import os
import sys

import pytest

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "examples"))

import toy_data  # noqa: E402


@pytest.fixture(scope="session")
def toy(tmp_path_factory):
    """Paths of a synthetic BGEN (+ index) and a BED file."""
    return toy_data.make_toy_dataset(tmp_path_factory.mktemp("toy"))


@pytest.fixture
def settings(toy, tmp_path):
    from phemulator.settings import Settings
    return Settings(bgen_file_path=toy["bgen"], bed_regions_path=toy["bed"], my_chr="all",
                    out=str(tmp_path / "out"),
                    seed=int(os.environ.get("PHEMULATOR_TEST_SEED", 11)))   # vary to stress statistical tests
