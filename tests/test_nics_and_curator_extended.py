from types import SimpleNamespace

import numpy as np
import pytest
from pymatgen.core import Site

from ocelot.curator.Contribution import (
    clear_cif_from_crystalmaker, get_property_basename, get_unique_files,
    read_and_trim, readfile, trim_diffraction,
)
from ocelot.routines.disparser_functions import CifFileError
from ocelot.schema.conformer import RingConformer
from ocelot.task.nics import NICSjob
from ocelot.task.readcif import ReadCif


def test_curator_file_deduplication(tmp_path):
    a = tmp_path / "a.cif"
    b = tmp_path / "b.cif"
    c = tmp_path / "c.cif"
    for path, text in [(a, "same"), (b, "same"), (c, "different")]:
        path.write_text(text)
    paths, props, duplicates, errors = get_unique_files([str(c), str(b), str(a)])
    assert paths == [str(a), str(c)]
    assert duplicates == {str(a): [str(a), str(b)]}
    assert props[str(a)] != props[str(c)]
    assert not errors
    assert readfile(str(a)) == "same"
    assert get_property_basename(str(a)) == "a.cif"
    _, _, _, errors = get_unique_files([str(tmp_path / "missing")])
    assert len(errors) == 1
    with pytest.raises(NotImplementedError):
        get_unique_files([], unique_property="unknown")


def test_trim_and_read_cif(tmp_path):
    content = "\n".join(["data_example"] + ["# metadata"] * 21 +
                        ["loop_", "_atom_site_aniso_label", "C1", "extra"])
    path = tmp_path / "input.cif"
    path.write_text(content)
    assert "_atom_site_aniso_label" not in read_and_trim(str(path))
    assert trim_diffraction(content).count("\n") == 21
    with pytest.raises(CifFileError):
        read_and_trim(str(tmp_path / "missing.cif"))


def test_clear_crystalmaker_preserves_ordinary_cif():
    text = """data_test
_test_key 'other software'
loop_
_atom_site_label
_atom_site_type_symbol
_atom_site_fract_x
_atom_site_fract_y
_atom_site_fract_z
C1 C 0 0 0
"""
    assert clear_cif_from_crystalmaker(text) == text


def make_ring(x):
    angles = np.arange(6) * np.pi / 3
    sites = [Site("C", [x + 1.4 * np.cos(a), 1.4 * np.sin(a), 0]) for a in angles]
    return RingConformer(sites, siteids=None)


def test_nics_path_and_gaussian_ghost_atoms():
    rings = [make_ring(i * 2.4) for i in range(3)]
    molecule = SimpleNamespace(is_solvent=False, backbone=SimpleNamespace(rings=rings))
    job = NICSjob(molecule)
    points, ring_indices, positions, ticks = job.nics_line_scan_path(0.5, 3)
    assert len(points) == len(ring_indices) == len(positions) > 5
    assert set(ring_indices) == {0, 1, 2}
    assert all(point[2] == pytest.approx(1.7) for point in points)
    assert all(b >= a for a, b in zip(positions, positions[1:]))
    assert all(b >= a for a, b in zip(ticks, ticks[1:]))
    out = job.add_bqlines("input\n\n", [[1, 2, 3], [4, 5, 6]])
    assert "bq\t1\t2\t3" in out
    assert out.count("bq\t") == 2


def test_nics_magnetic_shielding_parser():
    log = """ Charge = 0 Multiplicity = 1
 C 0 0 0
 Bq 1 1 1

 GIAO Magnetic shielding tensor
 C
 line
 line
 ZZ 4.0
 line
 Bq
 line
 line
 ZZ -12.5
 line
"""
    assert NICSjob.get_zzmstensor(log) == [12.5]


def test_readcif_disorder_location():
    class Conformer(list):
        def __init__(self, sites, backbone):
            super().__init__(sites)
            self.backbone = backbone

    sites = [Site("C", [0, 0, 0], properties={"siteid": 0, "occu": 0.5}),
             Site("C", [1, 0, 0], properties={"siteid": 1, "occu": 1})]
    config = SimpleNamespace(molconformers=[
        Conformer(sites, SimpleNamespace(siteids=[0])),
        Conformer(sites, SimpleNamespace(siteids=[1])),
        Conformer([sites[1]], None),
        Conformer([Site("C", [0, 0, 0])], None),
    ])
    with pytest.warns(UserWarning, match="occu"):
        assert ReadCif.where_is_disorder(config) == {
            "0": "bone disorder", "1": "sc disorder", "2": "no disorder", "3": "not sure"
        }
