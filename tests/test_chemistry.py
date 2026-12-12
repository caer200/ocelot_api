import networkx as nx
import numpy as np
import pytest
from pymatgen.core import Molecule
from rdkit import Chem

from ocelot.schema.graph import BasicGraph, GraphError, MolGraph
from ocelot.schema.rdfunc import RdFunc
from ocelot.task.confgen import ConfGen, ConfGenError
from ocelot.task.zindo import ZindoJob, conver2zindo


@pytest.mark.parametrize("graph_type,smiles", [(BasicGraph, "C"), (BasicGraph, "CCO"), (MolGraph, "c1ccccc1")])
def test_graph_round_trip(graph_type, smiles):
    original = graph_type.from_smiles(smiles)
    restored = graph_type.from_dict(original.as_dict())
    assert nx.is_isomorphic(original.graph, restored.graph, node_match=lambda a, b: a["symbol"] == b["symbol"])
    mol, _, atom_to_node, node_to_atom = restored.to_rdmol()
    assert mol.GetNumAtoms() == len(original)
    assert all(node_to_atom[node] == atom for atom, node in atom_to_node.items())


def test_disconnected_graph_rejected():
    with pytest.raises(GraphError, match="not connected"):
        BasicGraph.from_rdmol(Chem.MolFromSmiles("C.C"))


def test_fingerprint_legacy_bits_and_similarity():
    benzene = Chem.MolFromSmiles("c1ccccc1")
    fingerprint = RdFunc.fingerprint(benzene)
    assert fingerprint.GetNumBits() == 64
    assert list(fingerprint.GetOnBits()) == [2, 7, 10, 24, 33, 38, 39, 51, 56]
    assert RdFunc.fp_similarity(benzene, benzene) == 1
    assert RdFunc.fp_similarity(benzene, Chem.MolFromSmiles("CCO")) < 1


def test_conformer_generation_and_energy():
    molecule = Chem.AddHs(Chem.MolFromSmiles("CCO"))
    generator = ConfGen(molecule, nconf=3, rngseed=42, nthread=1, prune_in_gen=-1, ff="UFF")
    result, energies = generator.genconfs_prune_by_energy()
    assert result.GetNumConformers() == len(energies) > 0
    assert np.isfinite(energies).all()


def test_confgen_rejects_bad_force_field():
    with pytest.raises(ConfGenError, match="force field"):
        ConfGen(Chem.MolFromSmiles("C"), nconf=1, prune_in_gen=-1, ff="invalid")


def test_zindo_electrons_and_element_conversion():
    methane = Molecule(["C", "H", "H", "H", "H"], [[0, 0, 0], [1, 0, 0], [-1, 0, 0], [0, 1, 0], [0, -1, 0]])
    assert ZindoJob.get_valence_electrons(methane) == 8
    iodine = Molecule(["I"], [[0, 0, 0]])
    assert conver2zindo(iodine)[0].species_string == "Br"


@pytest.mark.parametrize("flavor", ["prune", "cluster"])
def test_conformer_pruning_workflows(flavor):
    molecule = Chem.AddHs(Chem.MolFromSmiles("CCO"))
    generator = ConfGen(molecule, nconf=5, rngseed=42, nthread=1, prune_in_gen=-1, ff="UFF")
    result, energies = generator.genconfs(flavor=flavor, rmsd_threshold=0.25)
    assert 0 < result.GetNumConformers() == len(energies) <= 5
    assert np.isfinite(energies).all()


def test_unknown_conformer_workflow():
    molecule = Chem.AddHs(Chem.MolFromSmiles("CC"))
    generator = ConfGen(molecule, nconf=1, rngseed=42, nthread=1, prune_in_gen=-1, ff="UFF")
    with pytest.raises(ConfGenError, match="flavor"):
        generator.genconfs(flavor="invalid")
