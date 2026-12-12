from types import SimpleNamespace

import numpy as np
import pytest

from ocelot.task.pkid import PackingIdentifier


def dimer(*, overlap=0, angle=0, slip=2, distance=1, close=True):
    return SimpleNamespace(
        vslipnorm=1, is_not_identical=True, is_close=close,
        oslip=slip, oangle=angle,
        bone_overlap=lambda algo: (overlap, None, None, distance),
    )


@pytest.mark.parametrize(
    "dimers,classification",
    [
        ([], "sparse"),
        ([dimer(overlap=1, distance=0)], "dimerized"),
        ([dimer(overlap=1, distance=0)] * 2, "slipped_stack"),
        ([dimer(overlap=1, distance=0)] * 3, "brickwork"),
        ([dimer(overlap=1, angle=45, distance=0)], "herringbone"),
        ([dimer(angle=45)], "edge_herringbone"),
        ([dimer(close=False)], "sparse"),
    ],
)
def test_packing_categories(dimers, classification):
    array = np.empty((1, len(dimers)), dtype=object)
    array[0, :] = dimers
    config = SimpleNamespace(z=1, get_dimers_array=lambda maxfold, fast: (array, None))
    result = PackingIdentifier(config).identify_heuristic()
    assert result[0]["packing"] == classification


def test_packing_counts_overlap_and_slip():
    item = dimer(overlap=1, slip=1)
    array = np.empty((1, 1), dtype=object)
    array[0, 0] = item
    config = SimpleNamespace(z=1, get_dimers_array=lambda maxfold, fast: (array, None))
    result = PackingIdentifier(config).identify_heuristic()[0]
    assert result["n_close_azm_and_parallel"] == 1
    assert result["n_parallel_and_overlap"] == 1
