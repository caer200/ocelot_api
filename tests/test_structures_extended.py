import numpy as np
import pytest
from pymatgen.core import Lattice, Site, Structure
from rdkit import Chem
from rdkit.Chem import AllChem

from ocelot.routines.geometry import rotation_matrix
from ocelot.schema.configuration import Config
from ocelot.schema.conformer import (
    BasicConformer, BondConformer, ConformerDimer, ConformerError,
    DimerCollection, MolConformer, RingConformer,
)


@pytest.fixture
def benzene_sites():
    molecule = Chem.AddHs(Chem.MolFromSmiles("c1ccccc1"))
    assert AllChem.EmbedMolecule(molecule, randomSeed=42) == 0
    AllChem.UFFOptimizeMolecule(molecule)
    conf = molecule.GetConformer()
    return [Site(atom.GetSymbol(), list(conf.GetAtomPosition(atom.GetIdx()))) for atom in molecule.GetAtoms()]


def test_basic_conformer_geometry_and_graph(benzene_sites, tmp_path):
    conf = BasicConformer(benzene_sites, siteids=None)
    assert conf.symbols.count("C") == 6
    assert conf.atomic_numbers[:6] == (6,) * 6
    assert conf.siteid2index[3] == 3
    assert conf.get_site_by_coords(conf[3].coords) is conf[3]
    assert conf.get_site_by_coords([100, 100, 100]) is None
    assert conf.bondmat.shape == (12, 12)
    assert len(conf.nbrmap[0]) == 3
    assert conf.get_nbrmap_based_on_siteid() == conf.nbrmap
    graph = conf.to_graph()
    assert len(graph) == 12
    assert len(graph.rings) == 1
    mol, _, _, _ = conf.to_rdmol()
    assert mol.GetNumAtoms() == 12
    assert conf.can_rdmol
    assert conf.is_missing_hydrogen() == 0
    assert Chem.MolToSmiles(Chem.RemoveHs(mol)) == "c1ccccc1"
    restored = BasicConformer.from_dict(conf.as_dict())
    np.testing.assert_allclose(restored.cart_coords, conf.cart_coords)
    assert restored.issubset(conf)
    xyz_file = tmp_path / "benzene.xyz"
    conf.to("xyz", str(xyz_file))
    assert xyz_file.read_text().splitlines()[0] == "12"


def test_conformer_rotations_and_distance(benzene_sites):
    conf = BasicConformer(benzene_sites, siteids=None)
    before = conf.distmat.copy()
    conf.rotate_along(90, [0, 0, 0], [0, 0, 1])
    np.testing.assert_allclose(conf.distmat, before, atol=1e-10)
    rotation = conf.rotate_along_de_matrix(-90, [0, 0, 0], [0, 0, 1])
    conf.rotate_along_with_matrix(rotation, [0, 0, 0])
    np.testing.assert_allclose(conf.distmat, before, atol=1e-10)


@pytest.mark.parametrize("axis", [[0, 0, 0], [1, 2], [np.nan, 0, 1], "invalid"])
def test_rotation_rejects_invalid_axes(axis):
    with pytest.raises(ValueError, match="axis"):
        rotation_matrix(axis, 90)


@pytest.mark.parametrize("smiles", ["C", "CC", "C=C", "C#N", "O", "c1ccncc1"])
def test_neutral_molecule_bond_orders(smiles):
    molecule = Chem.AddHs(Chem.MolFromSmiles(smiles))
    assert AllChem.EmbedMolecule(molecule, randomSeed=42) == 0
    AllChem.UFFOptimizeMolecule(molecule)
    positions = molecule.GetConformer()
    sites = [Site(a.GetSymbol(), list(positions.GetAtomPosition(a.GetIdx()))) for a in molecule.GetAtoms()]
    conformer = BasicConformer(sites, siteids=None)
    recovered, _, _, _ = conformer.to_rdmol()
    assert Chem.MolToSmiles(Chem.RemoveHs(recovered)) == Chem.MolToSmiles(Chem.RemoveHs(molecule))
    assert conformer.is_missing_hydrogen() == 0


def test_ring_and_bond_conformers(benzene_sites):
    ring = RingConformer(benzene_sites[:6], siteids=None)
    assert len(ring.bonds_in_ring) == 6
    assert ring.iscoplane_with(ring)
    assert ring.iscoplane_with_norm(ring.n1)
    assert ring.normal_along(ring.n1) == pytest.approx(ring.n1)
    assert abs(np.linalg.norm(ring.get_avg_norms([ring])[0]) - 1) < 1e-8
    bond = BondConformer.from_sites(ring.sites[:2])
    assert bond.length == pytest.approx(1.4, abs=0.1)
    with pytest.raises(ConformerError):
        BondConformer.from_sites(ring.sites[:3])
    with pytest.raises(ConformerError):
        RingConformer.from_sites(ring.sites[:2])


def test_molecular_configuration_and_dimers(benzene_sites):
    conformer = MolConformer.from_sites(benzene_sites, siteids=None)
    structure = Structure(Lattice.cubic(20), [s.specie for s in benzene_sites],
                          [s.coords + [10, 10, 10] for s in benzene_sites],
                          coords_are_cartesian=True)
    config = Config([conformer], structure, occu=0.8)
    assert config.z == 1
    assert config.occu == 0.8
    assert len(config.molgraph_set()) == 1
    assert config.molconformers_all_legit()
    assert len(config.hashconfig()) == 64
    assert config.as_dict()["occu"] == 0.8
    dimers, translations = config.get_dimers_array(maxfold=0, fast=True)
    assert dimers.shape == (1, 1, 1)
    np.testing.assert_allclose(translations, [[0, 0, 0]])
    assert dimers[0, 0, 0].label == "0_0_0"


def test_stacked_molecular_dimer_overlap_and_export(benzene_sites, tmp_path):
    a = MolConformer.from_sites(benzene_sites, siteids=None)
    shifted = [Site(s.specie, s.coords + [0, 0, 3.5]) for s in benzene_sites]
    b = MolConformer.from_sites(shifted, siteids=None)
    dimer = ConformerDimer(a, b, label="stack")
    assert dimer.vslipnorm == pytest.approx(3.5)
    assert dimer.oslip == pytest.approx(3.5, abs=0.01)
    assert dimer.is_bone_close and dimer.is_not_identical
    intersection, refarea, vararea = dimer.mol_overlap(algo="convex")
    assert 0.9 * refarea < intersection <= refarea
    assert refarea == pytest.approx(vararea, rel=1e-5)
    overlap, refarea, _, distance = dimer.bone_overlap(algo="convex")
    assert 0.9 * refarea < overlap <= refarea
    assert distance == pytest.approx(0)
    assert len(dimer.sites) == 24
    assert dimer.as_dict()["label"] == "stack"
    assert dimer.to_xyzstring().splitlines()[0] == "24"
    path = tmp_path / "pair.xyz"
    dimer.to_xyz(str(path))
    assert path.read_text().splitlines()[0] == "24"
    collection = DimerCollection([dimer])
    assert collection.get_xyz_string(lalabel=True).splitlines()[0] == "24"
    with pytest.raises(ConformerError):
        dimer.bone_overlap(algo="invalid")
