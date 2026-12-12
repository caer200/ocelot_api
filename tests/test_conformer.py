import numpy as np
import pytest
from pymatgen.core import Site
from rdkit import Chem

from ocelot.schema.conformer import BasicConformer, SiteidError, SiteidOperation
from ocelot.schema.rdfunc import RdFunc


def test_site_ids_assign_select_copy_and_validate():
    sites = [Site("C", [0, 0, 0]), Site("O", [1.2, 0, 0])]
    conformer = BasicConformer(sites, siteids=[7, 3])
    assert conformer.siteids == [7, 3]
    assert conformer.get_site_byid(3).species_string == "O"
    copied = conformer.get_sites_byids([3, 7], copy=True)
    assert [s.properties["siteid"] for s in copied] == [3, 7]
    assert copied[0] is not sites[1]
    with pytest.raises(SiteidError, match="not a subset"):
        conformer.get_sites_byids([10])
    with pytest.raises(SiteidError, match="not legit"):
        conformer.assign_siteid([1])
    conformer.assign_siteid(None)
    assert conformer.siteids == [0, 1]


def test_site_status_and_duplicate_rejection():
    operation = SiteidOperation([Site("C", [0, 0, 0], properties={"siteid": None}),
                                 Site("C", [1, 0, 0], properties={"siteid": 2})])
    assert "partially none" in operation.status
    with pytest.raises(SiteidError, match="unique ids"):
        BasicConformer([Site("C", [0, 0, 0]), Site("C", [1, 0, 0])], siteids=[1, 1])


@pytest.mark.parametrize("smiles,order", [("CC", 1), ("C=C", 2), ("C#N", 3), ("c1ccccc1", 1.5)])
def test_bond_orders(smiles, order):
    assert RdFunc.get_bond_order(Chem.MolFromSmiles(smiles), 0, 1) == order


def test_rdkit_submolecule_and_json_roundtrip():
    mol = Chem.MolFromSmiles("CC=O")
    submol, mapping = RdFunc.get_sub_rdmol(mol, [1, 2])
    assert mapping == {1: 0, 2: 1}
    assert submol.GetBondWithIdx(0).GetBondType() == Chem.BondType.DOUBLE
    restored = RdFunc.mol_from_json(RdFunc.mol_as_json(mol))
    assert Chem.MolToSmiles(restored) == "CC=O"
    assert RdFunc.get_aids(mol) == [0, 1, 2]


def test_graphical_bone_overlap():
    from ocelot.task.pkidopt import ModelBone, ModelBoneDimer

    points = np.array([[0, 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0]], dtype=float)
    axes = np.eye(3)
    ref = ModelBone(points, *axes)
    var = ModelBone(points + [0.5, 0, 2], *axes)
    dimer = ModelBoneDimer(ref, var)
    assert dimer.oslip == pytest.approx(2)
    assert dimer.oangle == pytest.approx(0)
    assert dimer.is_close and not dimer.is_identical
    assert dimer.overlap(algo="convex") == pytest.approx((0.5, 1, 1, 0))
