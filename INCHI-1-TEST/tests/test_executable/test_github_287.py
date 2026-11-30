"""GH #287: warn on physically impossible ring stereo, keep the InChI.

In/out bridgeheads (bridge sum <= 7) and trans fusion of a 3-ring to a
ring below 6 or of a 4-ring to a ring below 5 cannot exist. InChI must
warn and still identify what was drawn (spec impossible-ring-stereo,
RS-R1..RS-R3).

Limits from the literature: trans-bicyclo[4.1.0]heptanes are known
(Paukstelis & Kao, JACS 1972, 94, 4783, doi:10.1021/ja00768a086), as is the
trans-fused bicyclo[3.2.0]heptane core of humilisin E (Verma et al., JOC 2024,
doi:10.1021/acs.joc.4c00358); in,out-bicyclo[4.3.1]decan-10-one, bridge sum 8,
is known (Winkler, Hey & Williard, Tetrahedron Lett. 1988, 29, 4691,
doi:10.1016/S0040-4039(00)80582-1).

Only isolated bicycles are checked: a bridge that branches into a further
ring ends the search (known limitation, see test_polycycle_not_checked).
"""

from pathlib import Path

import pytest

DATA = Path(__file__).parent.absolute().joinpath("data/github_287")

WARNING = "Impossible ring stereo"

# file stem: (InChI, impossible?)
CASES = {
    # in/out bridgeheads
    "inout_bicyclononane_287": (
        "InChI=1S/C8H16N2O3S/c1-14(11,12)10-7-2-6(9)3-8(10)5-13-4-7"
        "/h6-8H,2-5,9H2,1H3/t7-,8-/m0/s1",
        True,
    ),
    "outout_bicyclononane_287": (
        "InChI=1S/C8H16N2O3S/c1-14(11,12)10-7-2-6(9)3-8(10)5-13-4-7"
        "/h6-8H,2-5,9H2,1H3/t6-,7+,8-",
        False,
    ),
    "inout_bicyclo321": (
        "InChI=1S/C8H14/c1-2-7-4-5-8(3-1)6-7/h7-8H,1-6H2/t7-,8-/m0/s1",
        True,
    ),
    "outout_bicyclo321": (
        "InChI=1S/C8H14/c1-2-7-4-5-8(3-1)6-7/h7-8H,1-6H2/t7-,8+",
        False,
    ),
    # trans fusion: 3-ring needs a partner >= 6, 4-ring a partner >= 5
    "trans_bicyclo310": (
        "InChI=1S/C6H10/c1-2-5-4-6(5)3-1/h5-6H,1-4H2/t5-,6-/m0/s1",
        True,
    ),
    "cis_bicyclo310": (
        "InChI=1S/C6H10/c1-2-5-4-6(5)3-1/h5-6H,1-4H2/t5-,6+",
        False,
    ),
    "trans_bicyclo410": (
        "InChI=1S/C7H12/c1-2-4-7-5-6(7)3-1/h6-7H,1-5H2/t6-,7-/m0/s1",
        False,
    ),
    "cis_bicyclo410": (
        "InChI=1S/C7H12/c1-2-4-7-5-6(7)3-1/h6-7H,1-5H2/t6-,7+",
        False,
    ),
    "trans_bicyclo510": (
        "InChI=1S/C8H14/c1-2-4-7-6-8(7)5-3-1/h7-8H,1-6H2/t7-,8-/m0/s1",
        False,
    ),
    "trans_bicyclo220": (
        "InChI=1S/C6H10/c1-2-6-4-3-5(1)6/h5-6H,1-4H2/t5-,6-",
        True,
    ),
    "cis_bicyclo220": (
        "InChI=1S/C6H10/c1-2-6-4-3-5(1)6/h5-6H,1-4H2/t5-,6+",
        False,
    ),
    "trans_bicyclo320": (
        "InChI=1S/C7H12/c1-2-6-4-5-7(6)3-1/h6-7H,1-5H2/t6-,7-/m0/s1",
        False,
    ),
    "trans_decalin": (
        "InChI=1S/C10H18/c1-2-6-10-8-4-3-7-9(10)5-1/h9-10H,1-8H2/t9-,10-",
        False,
    ),
    # unsubstituted norbornane: bridgeheads still carry /t
    "inout_norbornane": (
        "InChI=1S/C7H12/c1-2-7-4-3-6(1)5-7/h6-7H,1-5H2/t6-,7-",
        True,
    ),
    "outout_norbornane": (
        "InChI=1S/C7H12/c1-2-7-4-3-6(1)5-7/h6-7H,1-5H2/t6-,7+",
        False,
    ),
    # bridgeheads stereogenic only through a ring substituent
    "inout_me_norbornane": (
        "InChI=1S/C8H14/c1-6-4-7-2-3-8(6)5-7/h6-8H,2-5H2,1H3/t6-,7+,8-/m1/s1",
        True,
    ),
    "outout_me_norbornane": (
        "InChI=1S/C8H14/c1-6-4-7-2-3-8(6)5-7/h6-8H,2-5H2,1H3/t6-,7-,8-/m1/s1",
        False,
    ),
    "inout_me_bco222": (
        "InChI=1S/C9H16/c1-7-6-8-2-4-9(7)5-3-8/h7-9H,2-6H2,1H3/t7-,8-,9-/m1/s1",
        True,
    ),
    "outout_me_bco222": (
        "InChI=1S/C9H16/c1-7-6-8-2-4-9(7)5-3-8/h7-9H,2-6H2,1H3/t7-,8-,9+/m1/s1",
        False,
    ),
    # bridge sum 7 warns; sum 8 does not: in,out-[4.3.1] is a known compound
    "inout_bicyclo421": (
        "InChI=1S/C9H16/c1-2-4-9-6-5-8(3-1)7-9/h8-9H,1-7H2/t8-,9-/m0/s1",
        True,
    ),
    "inout_bicyclo431": (
        "InChI=1S/C10H18/c1-2-5-10-7-3-6-9(4-1)8-10/h9-10H,1-8H2/t9-,10-/m0/s1",
        False,
    ),
    "inout_bicyclo432": (
        "InChI=1S/C11H20/c1-2-5-11-7-3-6-10(4-1)8-9-11/h10-11H,1-9H2/t10-,11-/m0/s1",
        False,
    ),
    # heavy exo substituent on one bridgehead, H on the other
    "trans_me1_bicyclo410": (
        "InChI=1S/C8H14/c1-8-5-3-2-4-7(8)6-8/h7H,2-6H2,1H3/t7-,8-/m1/s1",
        False,
    ),
    "cis_me1_bicyclo410": (
        "InChI=1S/C8H14/c1-8-5-3-2-4-7(8)6-8/h7H,2-6H2,1H3/t7-,8+/m1/s1",
        False,
    ),
    "inout_me1_bicyclo321": (
        "InChI=1S/C9H16/c1-9-5-2-3-8(7-9)4-6-9/h8H,2-7H2,1H3/t8-,9-/m0/s1",
        True,
    ),
    "outout_me1_bicyclo321": (
        "InChI=1S/C9H16/c1-9-5-2-3-8(7-9)4-6-9/h8H,2-7H2,1H3/t8-,9+/m0/s1",
        False,
    ),
    # 3D with explicit H: one bridgehead H moved into the cage
    "inout_bicyclo321_3d": (
        "InChI=1S/C8H14/c1-2-7-4-5-8(3-1)6-7/h7-8H,1-6H2/t7-,8-/m0/s1",
        True,
    ),
    "outout_bicyclo321_3d": (
        "InChI=1S/C8H14/c1-2-7-4-5-8(3-1)6-7/h7-8H,1-6H2/t7-,8+",
        False,
    ),
}


def _inchi(output: str) -> str:
    return next(line for line in output.splitlines() if line.startswith("InChI="))


@pytest.mark.parametrize("stem", CASES)
def test_impossible_ring_stereo(stem, run_inchi_exe):
    inchi, impossible = CASES[stem]
    molfile = DATA.joinpath(f"{stem}.mol").read_text()

    result = run_inchi_exe(molfile)

    # RS-R3: the check never changes the InChI
    assert _inchi(result.output) == inchi

    # RS-R1, RS-R2: warn exactly for the impossible drawings
    assert (WARNING in result.log) == impossible


def test_warning_names_bridgeheads(run_inchi_exe):
    # Gate G1: the #287 molfile names its bridgeheads, atoms 2 and 8
    molfile = DATA.joinpath("inout_bicyclononane_287.mol").read_text()

    result = run_inchi_exe(molfile)

    assert f"{WARNING}: atoms 2,8" in result.log


def test_two_components(run_inchi_exe):
    # each component reports its own bridgeheads
    molfile = DATA.joinpath("two_components.mol").read_text()

    result = run_inchi_exe(molfile)

    assert _inchi(result.output) == (
        "InChI=1S/C8H14.C6H10/c1-2-7-4-5-8(3-1)6-7;1-2-5-4-6(5)3-1"
        "/h7-8H,1-6H2;5-6H,1-4H2/t7-,8-;5-,6-/m00/s1"
    )
    assert f"{WARNING}: atoms 9,12; {WARNING}: atoms 3,5" in result.log


def test_label_per_component(run_inchi_exe):
    # an ambiguous centre in the second component must not separate its
    # atom list from the label
    molfile = DATA.joinpath("ambiguous_second.mol").read_text()

    result = run_inchi_exe(molfile)

    assert _inchi(result.output) == (
        "InChI=1S/C12H22.C7H9BrClF/c1-3-12(4-2)10-6-5-7-11(12)9-8-10;"
        "8-7(9,10)6-2-4-1-5(4)3-6/h10-11H,3-9H2,1-2H3;4-6H,1-3H2"
        "/t10-,11-;4-,5-,7+/m01/s1"
    )
    assert (
        f"{WARNING}: atoms 9,12; Ambiguous stereo: center(s); "
        f"{WARNING}: atoms 3,5"
    ) in result.log


@pytest.mark.xfail(strict=True, reason="polycycles are not checked (RS-R4)")
def test_polycycle_not_checked(run_inchi_exe):
    # cyclopropane trans-fused inside a tricycle: no 3D structure, no warning yet
    molfile = DATA.joinpath("limit_tricycle.mol").read_text()

    result = run_inchi_exe(molfile)

    assert _inchi(result.output) == (
        "InChI=1S/C10H16/c1-2-7-4-5-8-6-10(8)9(7)3-1"
        "/h7-10H,1-6H2/t7-,8+,9-,10+/m1/s1"
    )
    assert WARNING in result.log
