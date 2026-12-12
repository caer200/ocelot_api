import json
from types import SimpleNamespace

import numpy as np
import pytest
from pymatgen.core import Composition
from rdkit import Chem
from rdkit.Chem import AllChem

from ocelot.curator.Contribution import curate_cifstring
from ocelot.routines.disparser import DisParser
from ocelot.routines.loop import Loopsearcher
from ocelot.task.hop import Hop
from ocelot.task.readcif import ReadCif
from ocelot.task.wtuning import WtuningJob
import ocelot.task.wtuning as wtuning


@pytest.fixture
def simple_cif():
    return """data_example
_cell_length_a 10
_cell_length_b 10
_cell_length_c 10
_cell_angle_alpha 90
_cell_angle_beta 90
_cell_angle_gamma 90
_space_group_symop_operation_xyz 'x,y,z'
loop_
_atom_site_label
_atom_site_type_symbol
_atom_site_fract_x
_atom_site_fract_y
_atom_site_fract_z
C1 C 0.1 0.1 0.1
C2 C 0.2 0.1 0.1
"""


@pytest.fixture
def benzene_cif(simple_cif):
    molecule = Chem.AddHs(Chem.MolFromSmiles("c1ccccc1"))
    assert AllChem.EmbedMolecule(molecule, randomSeed=42) == 0
    AllChem.UFFOptimizeMolecule(molecule)
    positions = molecule.GetConformer()
    header = simple_cif[:simple_cif.index("C1 C")]
    rows = []
    for atom in molecule.GetAtoms():
        xyz = np.array(positions.GetAtomPosition(atom.GetIdx())) / 10 + 0.5
        rows.append("{}{} {} {:.8f} {:.8f} {:.8f}".format(
            atom.GetSymbol(), atom.GetIdx() + 1, atom.GetSymbol(), *xyz))
    return header + "\n".join(rows) + "\n_chemical_formula_sum 'C6 H6'\n_chemical_formula_moiety 'C6 H6'\n"


def test_cif_to_vanilla_configurations(simple_cif):
    parser = DisParser(simple_cif)
    with pytest.warns(UserWarning):
        wrapped, unwrapped, molecules, configs = parser.to_configs()
    assert parser.classification == "nodis-0"
    assert len(wrapped) == len(unwrapped) == 2
    assert len(molecules) == len(configs) == 1
    structure, occupancy = configs[0]
    assert occupancy == 1
    assert len(structure) == 2
    assert {s.properties["siteid"] for s in structure} == {0, 1}


def test_cif_exports_configuration_files(simple_cif, tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    with pytest.warns(UserWarning):
        _, _, _, configs = DisParser(simple_cif).to_configs(write_files=True)
    assert len(configs) == 1
    for name in ("dp_wrapcell.cif", "dp_unwrapunit.cif", "dp_supercell.cif", "vconf_0.cif"):
        assert (tmp_path / name).is_file()
        assert "_cell_length_a" in (tmp_path / name).read_text()


def test_ordered_cif_non_vanilla(simple_cif):
    with pytest.warns(UserWarning):
        _, _, _, configs = DisParser(simple_cif).to_configs(vanilla=False, supressdisorder=False)
    assert len(configs) == 1
    assert len(configs[0][0]) == 2
    assert configs[0][1] == 1


def test_readcif_full_workflow(benzene_cif, tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    path = tmp_path / "input.cif"
    path.write_text(benzene_cif)
    reader = ReadCif.from_ciffile(str(path), source="fixture")
    with pytest.warns(UserWarning):
        reader.read()
    assert reader.results["cif_sum_composition"] == Composition("C6H6")
    assert reader.results["sum_composition_match"]
    assert reader.results["moiety_composition_match"]
    assert len(reader.results["configurations"]) == 1
    assert reader.results["n_molconformers"] == 1
    assert reader.results["disorder_location"] == {"0": "no disorder"}


def test_curate_simple_cif(benzene_cif, tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    with pytest.warns(UserWarning):
        integrity, outputs, schemas, identifier = curate_cifstring(benzene_cif)
    assert integrity == 3
    assert schemas["configuration"]["@class"] == "Config"
    assert len(schemas["molgraphs"]) == 1
    assert len(identifier) == 64
    assert all((tmp_path / output).is_file() for output in outputs)


def test_hopping_projection_and_connected_network(tmp_path):
    trans = np.array([[-1, 0, 0], [0, 0, 0], [1, 0, 0]])
    dimers = np.empty((1, 1, 3), dtype=object)
    for k in range(3):
        dimers[0, 0, k] = SimpleNamespace(to_xyzstring=lambda: "xyz")
    data = {"0_0_0": [0.2, 0.03, "xyz"]}
    sym = Hop.applysym_to_coupling_data(data, dimers, str(tmp_path))
    assert sym["0_0_2"][:2] == [0.2, 0.03]
    assert json.loads((tmp_path / "symdata2.json").read_text()) == sym
    mesh, matrix = Hop.supercell_proj(dimers, trans, sym, (1, 0, 0), "hh", str(tmp_path))
    assert matrix.shape == (3, 3, 1, 1)
    assert matrix[0, 1, 0, 0] == pytest.approx(0.2)
    network = Hop.hopping(matrix, mesh, 0.1, str(tmp_path), "hh")
    assert set(map(tuple, network[0])) == {(0, 0), (1, 0), (2, 0)}
    stored = json.loads((tmp_path / "hh_netdata4.json").read_text())
    assert len(stored["0"]) == 3


def test_hopping_screen_group_and_symmetry():
    unique = Hop.unique_ijk(1, 1, 3)
    assert len(unique) == 2
    arr = np.empty((1, 1, 3), dtype=object)
    for k in range(3):
        arr[0, 0, k] = SimpleNamespace(
            label=f"0_0_{k}", is_bone_close=k != 1, is_not_identical=k != 1
        )
    assert len(Hop.screen_dimers(arr, unique=False)) == 2
    assert len(Hop.screen_dimers(arr, unique=True)) == 1
    assert len(Hop.group_dimers(Hop.screen_dimers(arr, unique=False))[0]) == 2


@pytest.mark.parametrize(
    "scheme,expected",
    [("Jh", 1), ("Jl", 5), ("J2", 10), ("Jn2", 26), ("O2", 13)],
)
def test_omega_objective_schemes(monkeypatch, scheme, expected):
    job = WtuningJob(scheme=scheme, rps={})
    job.n_e, job.c_e, job.a_e = -10, -8, -11
    job.n_homo, job.n_lumo = -3, 4
    job.c_lumo, job.a_homo = 0, 2
    monkeypatch.setattr(job, "log_add", lambda data: None)
    assert job.omega_FindC() == pytest.approx(expected)


def test_tuning_parameter_formatting():
    job = WtuningJob(name="test", rps={})
    job.omega, job.alpha, job.beta = 0.2, 0.25, 0.75
    job.omega_format()
    assert job.omega_iopstr == "0200000000"
    assert job.n_input_fn == "n_omega_0200000000_0.com"
    old = job.iop_route_paramw
    job.omega = 0.3
    job.omega_format()
    assert old not in job.route_params
    job.alpha_format()
    assert job.alpha_iopstr == "0250000000"
    assert job.beta_iopstr == "0750000000"


@pytest.mark.parametrize("scheme,charges", [("Jh", [0, 1]), ("Jl", [0, -1]), ("J2", [0, 1, -1])])
def test_tuning_runs_only_required_charge_states(monkeypatch, scheme, charges):
    seen = []
    logs = []
    def generate(**kwargs):
        seen.append(kwargs["charge"])
        return str(kwargs["charge"])

    monkeypatch.setattr(wtuning, "gauss_in_gen", generate)
    job = WtuningJob(scheme=scheme, rps={})
    monkeypatch.setattr(job, "gauss_run", lambda fn, cmd: fn)
    monkeypatch.setattr(job, "omega_extract", lambda fn: (float(fn), 2., 3.))
    monkeypatch.setattr(job, "log_add", logs.append)
    job.omega_gauss_do()
    assert seen == charges
    assert job.cycle == 1
    assert ("c_e" in logs[0]) == (1 in charges)
    assert ("a_e" in logs[0]) == (-1 in charges)


def test_tuning_extract_closed_and_open_shell(tmp_path):
    log = tmp_path / "gaussian.log"
    log.write_text(" SCF Done: E(RHF) = -10.0 A.U.\n"
                   " Alpha  occ. eigenvalues -- -0.5 -0.3\n"
                   " Alpha virt. eigenvalues -- 0.1 0.2\n"
                   " Beta  occ. eigenvalues -- -0.2\n"
                   " Beta virt. eigenvalues -- 0.05\n"
                   " Normal termination\n")
    assert WtuningJob.omega_extract(str(log)) == pytest.approx(
        [-10 * 27.211396132, -0.2 * 27.211396132, 0.05 * 27.211396132])
    log.write_text("calculation failed\n")
    assert WtuningJob.omega_extract(str(log)) is None


def test_legacy_ring_search_detects_cycles():
    graph = Loopsearcher({0: [1, 2], 1: [0, 2], 2: [0, 1, 3], 3: [2]})
    assert [set(ring) for ring in graph.alex_method(3)] == [{0, 1, 2}]
    assert [set(ring) for ring in graph.sssr_alex(3, 5)] == [{0, 1, 2}]
    assert graph.loop2edges([0, 1, 2]) == [{0, 1}, {1, 2}, {0, 2}]
