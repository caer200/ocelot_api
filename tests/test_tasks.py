import numpy as np
import pytest

from ocelot.task.dftd3 import DFTD3
from ocelot.task.calec import ElectronicCoupling
from ocelot.task.emtensor import EmTensor, fd_effmass_st3, fd_effmass_st5, st3, st5
from ocelot.task.reorg import Reorganization


@pytest.mark.parametrize("stencil,calculation", [(st3, fd_effmass_st3), (st5, fd_effmass_st5)])
def test_effective_mass_stencils_for_quadratic(stencil, calculation):
    h = 0.1
    hessian = np.array([[2, 0.5, 0.25], [0.5, 4, 0.75], [0.25, 0.75, 6]])
    points = np.asarray(stencil) * h
    energies = np.array([0.5 * p @ hessian @ p for p in points])
    np.testing.assert_allclose(calculation(energies, h), hessian, atol=1e-12)


def test_effective_mass_kmesh():
    tensor = EmTensor([0, 0, 0], 0, 0.1, np.eye(3), st=3)
    assert tensor.kmesh.shape == (19, 3)
    np.testing.assert_allclose(tensor.kmesh[1], [-0.1, 0, 0])


def test_dftd3_options_and_output():
    job = DFTD3("job", None, func="pbe", damping="bj", dftd2=True)
    assert "-func pbe -bj" in job.cmd_option_string
    assert job.cmd_option_string.endswith("-old")
    output = "\n".join([
        "s6       : 1.0", "s8       : 2.0", "a1       : 0.4", "a2       : 5.0",
        "Edisp /kcal,au,eV: -0.5", "E6    /kcal -2.0",
        "E8    /kcal -1.0", "E6(ABC) -0.2",
    ])
    result = DFTD3.parse_results(output)
    assert result["edisp_ev"] == -0.5
    assert result["e6_ev"] == pytest.approx(-2 * 0.04336)
    assert DFTD3.parse_results("") is None


def test_reorganization_reads_last_scf_energy(tmp_path):
    log = tmp_path / "job.log"
    log.write_text("SCF Done: E(RHF) = -10.0 A.U.\nSCF Done: E(RHF) = -11.0 A.U.\n")
    assert Reorganization.extract_energy(log) == -11.0
    with pytest.raises(FileNotFoundError):
        Reorganization(nopt=str(tmp_path / "missing"))


def test_electronic_coupling_matrices():
    coefficients = np.eye(2)
    energies = np.array([[-0.4, 0.3]])
    fock = ElectronicCoupling.g09_calculate_fock(coefficients, np.eye(2), 2, energies)
    np.testing.assert_allclose(fock, np.diag(energies[0]))
    coefficients = np.array([[1.0, 0.2], [0.1, 1.0]])
    overlap = np.array([[1.0, 0.1], [0.1, 1.0]])
    expected = np.linalg.solve(coefficients, energies.reshape(2, 1) * (coefficients @ overlap))
    np.testing.assert_allclose(ElectronicCoupling.g09_calculate_fock(coefficients, overlap, 2, energies), expected)
    fragments = ElectronicCoupling.g09_build_cfrag(2, 1, 1, np.ones((1, 1)), np.ones((1, 1)))
    np.testing.assert_allclose(fragments, np.eye(2))
    diagonal_fock = np.diag(energies[0])
    result = ElectronicCoupling.g09_calculate_coupling(1, 1, 1, 1, 1, diagonal_fock, np.eye(2), fragments)
    assert len(result) == 1
    assert result[0][2:6] == pytest.approx((-0.4 * 27.2116, 0.3 * 27.2116, 0, 0))


def test_electronic_coupling_parses_arrays():
    energies = ElectronicCoupling.g09_get_alpha_orbital_energies(["Alpha Orbital Energies", "-0.4 0.3"], 2)
    coefficients = ElectronicCoupling.g09_get_mo_coefficients(["Alpha MO coefficients", "1 0 0 1"], 2)
    np.testing.assert_allclose(energies, [[-0.4, 0.3]])
    np.testing.assert_allclose(coefficients, np.eye(2))
    overlap = ElectronicCoupling.get_overlap("Overlap *** 1.0E+00 0.2E+00 1.0E+00 *** Kinetic", 2)
    np.testing.assert_allclose(overlap, [[1, 0.2], [0.2, 1]])
