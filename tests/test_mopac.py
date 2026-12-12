import pytest
from pymatgen.core import Site

from ocelot.routines.mopac import MopacInput, MopacOutput, mop2siteobjs


def test_mopac_input_round_trip(tmp_path):
    path = tmp_path / "test.mop"
    sites = [Site("C", [0, 1, 2]), Site("O", [1.2, 0, -1])]
    MopacInput(sites, mopheader="PM7 CHARGE=0", comment_line="example").write_mopinput(path)
    result = MopacInput.from_mopinput(path)
    assert result.mopheader == "PM7 CHARGE=0"
    assert result.comment_line == "example"
    assert [site.species_string for site in result.sites] == ["C", "O"]
    assert result.sites[1].coords == pytest.approx([1.2, 0, -1])
    assert len(mop2siteobjs(path)) == 2


def test_mopac_relaxation_parser():
    text = "\n".join(["header", "FINAL HEAT OF FORMATION = -12.0",
                       "TOTAL ENERGY = -50.0", "GRADIENT NORM = 0.2",
                       "CARTESIAN COORDINATES", "header", "1 C 0.0 0.0 0.0",
                       "2 O 1.2 0.0 0.0", ""])
    result = MopacOutput(text, "relax").parse_rlx_or_sp()
    assert result["heat_of_formation"] == pytest.approx(-12 * 0.04336)
    assert result["total_energy"] == -50
    assert result["gnorm"] == 0.2
    assert len(result["sites"]) == 2
    assert MopacOutput("unfinished", "relax").parse_rlx_or_sp() is None
