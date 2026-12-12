import numpy as np
import pytest
from pymatgen.core import Lattice, Structure
from pymatgen.core.operations import SymmOp
from pymatgen.core.sites import PeriodicSite

from ocelot.routines.disparser_functions import (
    apply_symmop,
    braket2float,
    get_connected_pblock,
    get_pmg_dict,
    get_symmop,
)
from ocelot.routines.pbc import PBCparser
from ocelot.routines import disparser_functions
from ocelot.routines.disparser import AtomLabel, DisParser


def test_shortest_periodic_distance_and_translations():
    lattice = Lattice.cubic(10)
    distance, translation = PBCparser.get_dist_and_trans(lattice, [0.95, 0, 0], [0.05, 0, 0])
    assert distance.item() == pytest.approx(1)
    np.testing.assert_allclose(translation, [1, 0, 0])
    distances, translations = PBCparser.get_dist_and_trans(
        lattice, np.array([[0.95, 0, 0], [0.5, 0, 0]]), np.array([[0.05, 0, 0]])
    )
    np.testing.assert_allclose(distances[:, 0], [1, 4.5])
    np.testing.assert_allclose(translations[:, 0, :], [[1, 0, 0], [0, 0, 0]], atol=1e-12)


def test_unwrap_molecule_across_periodic_boundary():
    structure = Structure(Lattice.cubic(10), ["C", "C", "He"], [[0.95, 0, 0], [0.05, 0, 0], [0.5, 0.5, 0.5]])
    molecules, unwrapped, blocks = PBCparser.unwrap(structure)
    assert [len(mol) for mol in molecules] == [2, 1]
    assert molecules[0].get_distance(0, 1) == pytest.approx(1)
    assert [site.properties["imol"] for site in unwrapped] == [0, 0, 1]
    assert [len(block) for block in blocks] == [2, 1]


def test_symmetry_expansion_and_duplicate_operations():
    site = PeriodicSite("C", [0.2, 0.1, 0.3], Lattice.cubic(10), properties={"label": "C1"})
    parser = getattr(SymmOp, "from_xyz_str", None) or SymmOp.from_xyz_string
    identity = parser("x,y,z")
    inversion = parser("-x,-y,-z")
    sites, ops = apply_symmop([site], [identity, identity, inversion])
    assert len(ops) == len(sites) == 2
    np.testing.assert_allclose(sites[1].frac_coords, [0.8, 0.9, 0.7])
    assert [s.properties["iasym"] for s in sites] == [0, 1]
    assert all(s.properties["label"] == "C1" for s in sites)


def test_symmetry_from_cif_and_fallback():
    with pytest.warns(UserWarning, match="1-line symmetry"):
        operations = get_symmop({"_space_group_symop_operation_xyz": "x,y,z"})
    np.testing.assert_allclose(operations[0].operate([0.1, 0.2, 0.3]), [0.1, 0.2, 0.3])
    with pytest.warns(UserWarning, match="Defaulting to P1"):
        default = get_symmop({})
    assert len(default) == 1
    assert braket2float("1.234(5)") == pytest.approx(1.234)


def test_symmetry_parser_supports_legacy_pymatgen(monkeypatch):
    class LegacySymmOp:
        @staticmethod
        def from_xyz_string(value):
            return value

    monkeypatch.setattr(disparser_functions, "SymmOp", LegacySymmOp)
    assert disparser_functions.get_symmop({"_symmetry_equiv_pos_as_xyz": ["x,y,z"]}) == ["x,y,z"]


def test_parse_cif_and_connect_blocks():
    cif = """data_test
_cell_length_a 10
_cell_length_b 10
_cell_length_c 10
_cell_angle_alpha 90
_cell_angle_beta 90
_cell_angle_gamma 90
loop_
_atom_site_type_symbol
_atom_site_fract_x
_atom_site_fract_y
_atom_site_fract_z
C 0 0 0
O 0.1 0 0
"""
    with pytest.warns(UserWarning, match="_atom_site_label not found"):
        identifier, data = get_pmg_dict(cif)
    assert identifier == "test"
    assert data["_atom_site_label"] == ["C0", "O1"]
    lattice = Lattice.cubic(10)
    blocks = [[PeriodicSite("C", [x, 0, 0], lattice)] for x in [0, 0.1, 0.6]]
    assert sorted(map(len, get_connected_pblock(blocks, cutoff=1.5))) == [1, 2]


def test_cif_initialization_and_classification(tmp_path):
    cif = """data_test
_cell_length_a 10
_cell_length_b 10
_cell_length_c 10
_cell_angle_alpha 90
_cell_angle_beta 90
_cell_angle_gamma 90
loop_
_atom_site_label
_atom_site_type_symbol
_atom_site_fract_x
_atom_site_fract_y
_atom_site_fract_z
C1 C 0 0 0
C2 C 0.1 0 0
"""
    path = tmp_path / "structure.cif"
    path.write_text(cif)
    parser = DisParser.from_ciffile(path)
    assert parser.identifier == "test"
    assert parser.classify() == "nodis-0"
    assert parser.lattice.abc == pytest.approx((10, 10, 10))
    assert [parser.data[label][4:] for label in parser.labels] == [[1, "."], [1, "."]]


def test_atom_labels_and_disorder_pairing():
    labels = [AtomLabel("C12"), AtomLabel("C12?"), AtomLabel("O3")]
    assert labels[1].element == "C"
    assert labels[1].index == 12
    assert labels[1].tag == "?"
    assert labels[1].get_labels_with_same_ei(labels) == [labels[0]]
    assert AtomLabel.get_labels_with_tag("?", labels) == [labels[1]]
