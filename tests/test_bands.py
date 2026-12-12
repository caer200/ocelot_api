import numpy as np
import pytest

from ocelot.task.bzcal import DispersionRelationLine, LineSegment


@pytest.fixture
def band_data():
    k = np.linspace(0, 1, 9)
    kcoords = np.column_stack((k, np.zeros((len(k), 2))))
    values = np.column_stack((-(k - 0.5) ** 2, 1 + (k - 0.5) ** 2))
    occupancies = np.tile([1, 0], (len(k), 1))
    eigens = np.stack((values, occupancies), axis=-1)
    line = {"kline_density": 9, "segs_label": ["G-X"], "xticks": [0.0, 1.0], "xtickslabel": ["G", "X"]}
    return DispersionRelationLine("line", np.eye(3), kcoords, eigens, None, 0, 1, line, efermi=0)


def test_segment_properties_and_spline_fit(band_data):
    segment = band_data.parse2linsegs(band_data.linekdata, 1, band_data.eigens_up, band_data.kcoords, np.eye(3))[0]
    assert segment.length == pytest.approx(1)
    assert segment.frac_direction == pytest.approx(1)
    assert segment.min_wi == (1, 4)
    assert segment.max_wi[0] == pytest.approx(1.25)
    xfit, yfit, x, y = segment.fit(20)
    assert len(xfit) == len(yfit) == 20
    np.testing.assert_allclose(yfit, 1 + (np.array(xfit) - 0.5) ** 2, atol=1e-12)
    assert x == pytest.approx(np.linspace(0, 1, 9))
    assert y[4] == 1


def test_dispersion_fits_spin_and_effective_mass(band_data):
    fit = band_data.fit_linedata(fitdensity=20, nexbands=0)
    assert set(fit) == {0, 1}
    assert len(fit[0]["fitks"]) == 20
    with pytest.raises(TypeError, match="down spin"):
        band_data.fit_linedata(nexbands=0, channel="down")
    with pytest.raises(ValueError, match="bandtype"):
        band_data.get_line_ems("bad")
    with pytest.raises(ValueError, match="channel"):
        band_data.get_line_ems("cb", "bad")
    ems = band_data.get_line_ems("cb")
    assert any(point == 4 and mass > 0 for point, _, mass, _, _ in ems)
    valence = band_data.get_line_ems("vb")
    assert any(point == 4 and mass < 0 for point, _, mass, _, _ in valence)


def test_segment_rejects_mismatched_inputs():
    with pytest.raises(ValueError, match="kcoords len"):
        LineSegment("G", "X", np.zeros((3, 3)), np.zeros(2), 0, np.eye(3))


def test_kpoints_line_parser(tmp_path):
    kpoints = tmp_path / "KPOINTS"
    kpoints.write_text("path from G-X-M\n3\nLine-mode\nReciprocal\n0 0 0\n0.5 0 0\n0.5 0 0\n0.5 0.5 0\n")
    result = DispersionRelationLine.read_kpoints_line(kpoints, np.eye(3))
    assert result["segs_label"] == ["G-X", "X-M"]
    assert result["xticks"] == pytest.approx([0, 0.5, 1])
    assert result["xtickslabel"] == ["|G", "X", "M"]
    np.testing.assert_allclose(result["x"], [0, 0.25, 0.5, 0.5, 0.75, 1])
