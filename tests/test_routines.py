import numpy as np
import pytest

from ocelot.routines import fileop, geometry, mathop


def test_coordinate_conversion_round_trip():
    lattice = np.array([[3.0, 0, 0], [1, 4, 0], [0, 1, 5]])
    fractional = np.array([[0.1, 0.2, 0.3], [0.8, 0.4, 0.6]])
    np.testing.assert_allclose(
        geometry.cart2frac(geometry.frac2cart(fractional, lattice), lattice),
        fractional,
    )


def test_rotation_and_geometry():
    np.testing.assert_allclose(
        geometry.rotate_along_axis([1, 0, 0], "z", 90), [0, 1, 0], atol=1e-12
    )
    assert geometry.angle_btw(np.array([1, 0, 0]), np.array([0, 1, 0]), "degree") == pytest.approx(90)
    assert geometry.norm([3, 4, 0]) == 5


def test_alpha_shape_with_current_shapely():
    polygon, edges = geometry.alpha_shape([(0, 0), (1, 0), (1, 1), (0, 1)], alpha=0.5)
    assert polygon.area == pytest.approx(1)
    assert edges


@pytest.mark.parametrize("index", [0, 4, 8])
def test_finite_difference_for_parabola(index):
    x = np.arange(9, dtype=float)
    assert mathop.fd_reci_2ndder(x**2, x, index) == pytest.approx(0.5)


def test_energy_and_reciprocal_unit_conversions():
    assert mathop.ev_to_ha([0, 27.21138505]) == pytest.approx([0, 1])
    assert mathop.ra_to_rb([0, 1.8897259885789]) == pytest.approx([0, 1])


def test_file_helpers(tmp_path):
    obj = {"a": [1, 2]}
    path = tmp_path / "object.pkl"
    fileop.write_obj(obj, path)
    assert fileop.read_obj(path) == obj
    assert fileop.intkey(fileop.stringkey({1: "x"})) == {1: "x"}
    assert list(fileop.nonblank_lines(["first\n", "\n", "second\n"])) == ["first", "second"]
    assert fileop.check_path([str(tmp_path)]) == 1
    assert fileop.check_path([str(tmp_path / "missing")]) == 0


@pytest.mark.parametrize("contents,expected", [("Normal termination\n", 1), ("error\n", 0)])
def test_gaussian_log_detection(tmp_path, contents, expected):
    log = tmp_path / "gaussian.log"
    log.write_text(contents)
    assert fileop.check_gausslog(log) == expected
