import importlib
import pkgutil
import unittest
from types import SimpleNamespace

import ocelot
from pymatgen.core import Element
from rdkit import Chem

from ocelot.routines.conformerparser import valence_electron
from ocelot.schema.graph import MolGraph


class ReleaseSmokeTests(unittest.TestCase):
    def test_import_all_modules(self):
        for module in pkgutil.walk_packages(ocelot.__path__, ocelot.__name__ + "."):
            with self.subTest(module=module.name):
                importlib.import_module(module.name)

    def test_valence_electrons(self):
        for symbol, expected in [("H", 1), ("C", 4), ("N", 5), ("O", 6), ("S", 6), ("Cl", 7), ("Fe", 8)]:
            with self.subTest(element=symbol):
                self.assertEqual(valence_electron(Element(symbol)), expected)
        legacy = SimpleNamespace(electronic_structure="[He].2s<sup>2</sup>.2p<sup>2</sup>")
        self.assertEqual(valence_electron(legacy), 4)

    def test_graph_conversion(self):
        graph = MolGraph.from_smiles("c1ccccc1")
        molecule, _, _, _ = graph.to_rdmol()
        self.assertEqual(len(graph), 12)
        self.assertEqual(molecule.GetNumAtoms(), 12)
        self.assertEqual(sum(atom.GetAtomicNum() == 6 for atom in molecule.GetAtoms()), 6)
        self.assertIsNotNone(Chem.MolToSmiles(molecule))

    def test_abstract_properties(self):
        from ocelot.curator.DatabaseSchema import DbSchema, OcelotResult

        self.assertIn("_id", DbSchema.__abstractmethods__)
        self.assertTrue({"check", "descriptors"} <= OcelotResult.__abstractmethods__)


if __name__ == "__main__":
    unittest.main()
