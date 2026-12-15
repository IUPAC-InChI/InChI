import pytest
from helpers import parse_inchi_from_executable_output


@pytest.fixture
def molfile():
    return """10793634
  -OEChem-10111004112D

 82 83  0     1  0  0  0  0  0999 V2000
    6.9282    1.0000    0.0000 Sn  0  0  0  0  0  0  0  0  0  0  0  0
   10.6608   -1.7320    0.0000 O   0  0  0  0  0  0  0  0  0  0  0  0
    8.4282   -3.5981    0.0000 O   0  0  0  0  0  0  0  0  0  0  0  0
    9.4282   -3.5981    0.0000 O   0  0  0  0  0  0  0  0  0  0  0  0
    9.4282    0.1340    0.0000 O   0  0  0  0  0  0  0  0  0  0  0  0
    6.3301   -1.2320    0.0000 O   0  0  0  0  0  0  0  0  0  0  0  0
    7.1962   -2.7320    0.0000 N   0  0  0  0  0  0  0  0  0  0  0  0
    9.7942   -1.2320    0.0000 C   0  0  1  0  0  0  0  0  0  0  0  0
    9.7942   -2.2320    0.0000 C   0  0  2  0  0  0  0  0  0  0  0  0
    8.9282   -0.7321    0.0000 C   0  0  1  0  0  0  0  0  0  0  0  0
    8.9282   -2.7320    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    8.0622   -2.2320    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    8.0622   -1.2320    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    8.4282    0.1340    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    7.4282    0.1340    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    6.4282    1.8660    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    6.0622    0.5000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    7.7942    1.5000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    6.9282    2.7320    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    5.1962    1.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    7.7942    2.5000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    8.9282   -4.4641    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
   10.4282   -3.5981    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    8.6602    3.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    4.3301    0.5000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    6.4282    3.5981    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    6.3301   -2.2320    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    6.9282    4.4641    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    8.6602    4.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    3.4641    1.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    5.4641   -2.7320    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    4.5981   -2.2320    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    3.7320   -2.7320    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    2.8660   -2.2320    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    2.0000   -2.7320    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
   10.1042   -0.6951    0.0000 H   0  0  0  0  0  0  0  0  0  0  0  0
   10.1042   -2.7690    0.0000 H   0  0  0  0  0  0  0  0  0  0  0  0
    7.5252   -0.9221    0.0000 H   0  0  0  0  0  0  0  0  0  0  0  0
    8.7382    0.6709    0.0000 H   0  0  0  0  0  0  0  0  0  0  0  0
    7.1182   -0.4030    0.0000 H   0  0  0  0  0  0  0  0  0  0  0  0
    5.9533    2.2646    0.0000 H   0  0  0  0  0  0  0  0  0  0  0  0
    5.9533    1.4675    0.0000 H   0  0  0  0  0  0  0  0  0  0  0  0
    5.6636    0.0251    0.0000 H   0  0  0  0  0  0  0  0  0  0  0  0
    6.4607    0.0251    0.0000 H   0  0  0  0  0  0  0  0  0  0  0  0
    8.0063    0.9174    0.0000 H   0  0  0  0  0  0  0  0  0  0  0  0
    8.4048    1.6077    0.0000 H   0  0  0  0  0  0  0  0  0  0  0  0
   10.0482    0.1340    0.0000 H   0  0  0  0  0  0  0  0  0  0  0  0
    7.1962   -3.3520    0.0000 H   0  0  0  0  0  0  0  0  0  0  0  0
    7.5822    3.0826    0.0000 H   0  0  0  0  0  0  0  0  0  0  0  0
    7.1836    2.3923    0.0000 H   0  0  0  0  0  0  0  0  0  0  0  0
    5.5947    1.4750    0.0000 H   0  0  0  0  0  0  0  0  0  0  0  0
    4.7976    1.4750    0.0000 H   0  0  0  0  0  0  0  0  0  0  0  0
    7.4032    2.3335    0.0000 H   0  0  0  0  0  0  0  0  0  0  0  0
    7.4032    3.1306    0.0000 H   0  0  0  0  0  0  0  0  0  0  0  0
    8.3913   -4.7741    0.0000 H   0  0  0  0  0  0  0  0  0  0  0  0
    9.2382   -5.0010    0.0000 H   0  0  0  0  0  0  0  0  0  0  0  0
   10.4282   -4.2181    0.0000 H   0  0  0  0  0  0  0  0  0  0  0  0
   11.0482   -3.5981    0.0000 H   0  0  0  0  0  0  0  0  0  0  0  0
   10.4282   -2.9781    0.0000 H   0  0  0  0  0  0  0  0  0  0  0  0
    9.4651   -4.1541    0.0000 H   0  0  0  0  0  0  0  0  0  0  0  0
    5.9533    3.9966    0.0000 H   0  0  0  0  0  0  0  0  0  0  0  0
    5.9533    3.1996    0.0000 H   0  0  0  0  0  0  0  0  0  0  0  0
    3.9316    0.0251    0.0000 H   0  0  0  0  0  0  0  0  0  0  0  0
    4.7287    0.0251    0.0000 H   0  0  0  0  0  0  0  0  0  0  0  0
    8.8723    2.4174    0.0000 H   0  0  0  0  0  0  0  0  0  0  0  0
    9.2708    3.1077    0.0000 H   0  0  0  0  0  0  0  0  0  0  0  0
    7.4651    4.1541    0.0000 H   0  0  0  0  0  0  0  0  0  0  0  0
    7.2382    5.0010    0.0000 H   0  0  0  0  0  0  0  0  0  0  0  0
    6.3913    4.7741    0.0000 H   0  0  0  0  0  0  0  0  0  0  0  0
    3.7741    1.5369    0.0000 H   0  0  0  0  0  0  0  0  0  0  0  0
    2.9272    1.3100    0.0000 H   0  0  0  0  0  0  0  0  0  0  0  0
    3.1541    0.4631    0.0000 H   0  0  0  0  0  0  0  0  0  0  0  0
    9.2802    4.0000    0.0000 H   0  0  0  0  0  0  0  0  0  0  0  0
    8.6602    4.6200    0.0000 H   0  0  0  0  0  0  0  0  0  0  0  0
    8.0402    4.0000    0.0000 H   0  0  0  0  0  0  0  0  0  0  0  0
    5.4641   -3.3520    0.0000 H   0  0  0  0  0  0  0  0  0  0  0  0
    4.5981   -1.6120    0.0000 H   0  0  0  0  0  0  0  0  0  0  0  0
    3.7320   -3.3520    0.0000 H   0  0  0  0  0  0  0  0  0  0  0  0
    2.8660   -1.6120    0.0000 H   0  0  0  0  0  0  0  0  0  0  0  0
    1.6900   -2.1951    0.0000 H   0  0  0  0  0  0  0  0  0  0  0  0
    1.4631   -3.0420    0.0000 H   0  0  0  0  0  0  0  0  0  0  0  0
    2.3100   -3.2690    0.0000 H   0  0  0  0  0  0  0  0  0  0  0  0
  1 15  1  0  0  0  0
  1 16  1  0  0  0  0
  1 17  1  0  0  0  0
  1 18  1  0  0  0  0
  8  2  1  1  0  0  0
  9  2  1  1  0  0  0
  3 11  1  0  0  0  0
  3 22  1  0  0  0  0
  4 11  1  0  0  0  0
  4 23  1  0  0  0  0
 10  5  1  1  0  0  0
  5 47  1  0  0  0  0
  6 27  2  0  0  0  0
  7 12  1  0  0  0  0
  7 27  1  0  0  0  0
  7 48  1  0  0  0  0
  8  9  1  0  0  0  0
  8 10  1  0  0  0  0
  8 36  1  0  0  0  0
  9 11  1  0  0  0  0
  9 37  1  0  0  0  0
 10 13  1  0  0  0  0
 10 14  1  0  0  0  0
 11 12  1  0  0  0  0
 12 13  2  0  0  0  0
 13 38  1  0  0  0  0
 14 15  2  0  0  0  0
 14 39  1  0  0  0  0
 15 40  1  0  0  0  0
 16 19  1  0  0  0  0
 16 41  1  0  0  0  0
 16 42  1  0  0  0  0
 17 20  1  0  0  0  0
 17 43  1  0  0  0  0
 17 44  1  0  0  0  0
 18 21  1  0  0  0  0
 18 45  1  0  0  0  0
 18 46  1  0  0  0  0
 19 26  1  0  0  0  0
 19 53  1  0  0  0  0
 19 54  1  0  0  0  0
 20 25  1  0  0  0  0
 20 51  1  0  0  0  0
 20 52  1  0  0  0  0
 21 24  1  0  0  0  0
 21 49  1  0  0  0  0
 21 50  1  0  0  0  0
 22 55  1  0  0  0  0
 22 56  1  0  0  0  0
 22 60  1  0  0  0  0
 23 57  1  0  0  0  0
 23 58  1  0  0  0  0
 23 59  1  0  0  0  0
 24 29  1  0  0  0  0
 24 65  1  0  0  0  0
 24 66  1  0  0  0  0
 25 30  1  0  0  0  0
 25 63  1  0  0  0  0
 25 64  1  0  0  0  0
 26 28  1  0  0  0  0
 26 61  1  0  0  0  0
 26 62  1  0  0  0  0
 27 31  1  0  0  0  0
 28 67  1  0  0  0  0
 28 68  1  0  0  0  0
 28 69  1  0  0  0  0
 29 73  1  0  0  0  0
 29 74  1  0  0  0  0
 29 75  1  0  0  0  0
 30 70  1  0  0  0  0
 30 71  1  0  0  0  0
 30 72  1  0  0  0  0
 31 32  2  0  0  0  0
 31 76  1  0  0  0  0
 32 33  1  0  0  0  0
 32 77  1  0  0  0  0
 33 34  2  0  0  0  0
 33 78  1  0  0  0  0
 34 35  1  0  0  0  0
 34 79  1  0  0  0  0
 35 80  1  0  0  0  0
 35 81  1  0  0  0  0
 35 82  1  0  0  0  0
M  END
"""


@pytest.mark.xfail(strict=True, raises=AssertionError)
def test_roundtrip_legacy_metal_handling(molfile, run_inchi_exe):
    result = run_inchi_exe(molfile, "-LegacyMetalHandling")
    inchi = parse_inchi_from_executable_output(result.output)

    result_roundtripped = run_inchi_exe(inchi, "-InChI2Struct -LegacyMetalHandling")
    inchi_roundtripped = parse_inchi_from_executable_output(result_roundtripped.output)

    assert inchi == inchi_roundtripped


def test_roundtrip(molfile, run_inchi_exe):
    result = run_inchi_exe(molfile)
    inchi = parse_inchi_from_executable_output(result.output)

    result_roundtripped = run_inchi_exe(inchi, "-InChI2Struct")
    inchi_roundtripped = parse_inchi_from_executable_output(result_roundtripped.output)

    assert inchi == inchi_roundtripped


def test_inchi2inchi_legacy_metal_handling_rejects_mi_input_and_continues(
    run_inchi_exe,
):
    inchis = "InChI=1S/H2O/h1H2\nInChI=1BB/CH3Li/c1-2/h1H3\nInChI=1S/CH4/h1H4\n"

    result = run_inchi_exe(inchis, "-InChI2InChI -LegacyMetalHandling -OutErrInChI")

    assert result.output.splitlines()[-3:] == [
        "InChI=1N/H2O/h1H2",
        "InChI=1N//",
        "InChI=1N/CH4/h1H4",
    ]
    assert "LegacyMetalHandling cannot be used with InChI2InChI" in result.log
    assert "Finished processing 3 structures: 1 error" in result.log


def test_inchi2inchi_unknown_class_letter_gets_no_mi_marker(run_inchi_exe):
    result = run_inchi_exe("InChI=1XB/H2O/h1H2\n", "-InChI2InChI")

    assert "InChI=1N/H2O/h1H2" in result.output


# GitHub issue #254: Round-trip reconstruction of multi-ended SRUs.
@pytest.mark.parametrize(
    "inchi, options",
    [
        pytest.param(
            "InChI=1B/C3H6NOZz3/c6-5-2-1-4(8)3-7/h1-3H2"
            "/z101-3-4(1-4,7-3,8-4);101-1-2,5(6-5,4-1)",
            "-Polymers -NPZz",
            id="mixed_sru",
        ),
        pytest.param(
            "InChI=1B/C6H5O7Zz3/c7-3(11-14)1-6(10,5(9)13-16)2-4(8)12-15"
            "/h10H,1-2H2/z101-1-13(14-11,15-12,16-13)",
            "-Polymers -NPZz",
            id="three_crossing_bonds",
        ),
        pytest.param(
            "InChI=1B/C6H14.C3H6NOZz3/c1-3-5-6-4-2;6-5-2-1-4(8)3-7"
            "/h3-6H2,1-2H3;1-3H2"
            "/z101-9-10(7-10,13-9,14-10);101-7-8,11(12-11,10-7)",
            "-Polymers -NPZz",
            id="mixed_sru_component_offset",
        ),
        pytest.param(
            "InChI=1N/C4H6NO3Zz3/c6-4(7)3(1-8-9)5(11)2-10"
            "/h3H,1-2H2,(H,6,7)"
            "/z101-2,5(3-5,10-2,11-5);101-1,3-4,6-8(9-8,5-3)"
            "/f/h6H",
            "-Polymers -NPZz -FixedH",
            id="mixed_sru_fixed_h",
        ),
        pytest.param(
            "InChI=1N/C4H10N2O.C2H4OZz2/c1-2-3(7)4(5)6;4-2-1-3-5"
            "/h3,7H,2H2,1H3,(H3,5,6);1-2H2"
            "/z101-2-3(1-2,4-3,7-3);101-8-10(12-10,11-9)"
            "/f/h5H,6H2;",
            "-Polymers -NPZz -FixedH",
            id="multi_ended_fixed_h_second_polymer_component",
        ),
        pytest.param(
            "InChI=1N/2C4H10N2O.C2H4OZz2/c2*1-2-3(7)4(5)6;4-2-1-3-5"
            "/h2*3,7H,2H2,1H3,(H3,5,6);1-2H2"
            "/z101-2-3(1-2,4-3,7-3);101-15-17(19-17,18-16)"
            "/i5+1;5-1;"
            "/f/h2*5H,6H2;/i6-1;5+1;/o(1,2)",
            "-Polymers -NPZz -FixedH",
            id="multi_ended_fixed_h_component_transposition",
        ),
        pytest.param(
            "InChI=1B/C3H6NOZz3/c6-1-3(8)5-4-2-7/h3-4H,1-2H2"
            "/z101-2,4(5-4,7-2);101-1,3,5,8(4-5,6-1)",
            "-Polymers -NPZz",
            id="two_ended_sru_with_mixed_caps",
        ),
        pytest.param(
            "InChI=1B/C6H2Zz4/c7-3-1-4(8)6(10)2-5(3)9/h1-2H/z101-1-6(7-3,8-4,9-5,10-6)",
            "-Polymers -NPZz",
            id="four_ended_sru_internal_ring",
        ),
    ],
)
def test_ghi_254_polymer_roundtrip(inchi, options, run_inchi_exe):
    # Reconstruct the structure and preserve its polymer SGroups.
    reverse = run_inchi_exe(inchi + "\n", "-InChI2Struct -OutputSDF")

    assert reverse.output.strip()
    assert "M  END" in reverse.output
    assert "Conversion failed" not in reverse.log
    assert "Problems/mismatches" not in reverse.log
    assert "Finished processing 1 structure: 0 errors" in reverse.log

    # Regenerate the InChI from the reconstructed structure.
    forward = run_inchi_exe(reverse.output, options)

    assert "Finished processing 1 structure: 0 errors" in forward.log

    inchi_roundtripped = parse_inchi_from_executable_output(forward.output)

    assert inchi_roundtripped == inchi


# GitHub issue #254: Multi-ended SRUs are not supported in legacy mode.
def test_ghi_254_legacy_polymer_rejection(run_inchi_exe):
    inchi = "InChI=1B/C6H5O7Zz3/c7-3(11-14)1-6(10,5(9)13-16)2-4(8)12-15/h10H,1-2H2/z101-1-13(14-11,15-12,16-13)"

    # Reconstruct a valid SRU with three crossing bonds.
    reverse = run_inchi_exe(inchi + "\n", "-InChI2Struct -OutputSDF")

    assert "M  END" in reverse.output
    assert "Problems/mismatches" not in reverse.log
    assert "Finished processing 1 structure: 0 errors" in reverse.log

    # Legacy polymer mode must reject the multi-ended SRU.
    result = run_inchi_exe(reverse.output, "-Polymers105 -NPZz")

    assert (
        "Error 9003 (Unsupported number of crossing bonds in polymer unit)"
        in result.log
    )
    assert "Finished processing 1 structure: 1 error" in result.log


@pytest.mark.parametrize(
    "polymer_layer, expected_error",
    [
        pytest.param(
            "/z101-1-13(14-11,14-11,16-13)",
            "Syntax error (-2) in POLYMER_LAYER (36)",
            id="duplicate_cap",
        ),
        pytest.param(
            "/z101-1-13(1-11,15-12,16-13)",
            "Syntax error (-2) in POLYMER_LAYER (36)",
            id="cap_inside_sru",
        ),
        pytest.param(
            "/z101-1-13(14-15,15-12,16-13)",
            "Syntax error (-2) in POLYMER_LAYER (36)",
            id="end_outside_sru",
        ),
        pytest.param(
            "/z101-1-13(17-11,15-12,16-13)",
            "Syntax error (-2) in POLYMER_LAYER (36)",
            id="cap_out_of_range",
        ),
        pytest.param(
            "/z101-1-13(0-11,15-12,16-13)",
            "Syntax error (-2) in POLYMER_LAYER (36)",
            id="zero_cap",
        ),
        pytest.param(
            "/z101-1-13(14-11:15-12,16-13)",
            "Syntax error (-2) in POLYMER_LAYER (36)",
            id="invalid_separator",
        ),
        pytest.param(
            "/z101-1-13(14-11,15-12,16-13",
            "Syntax error (-2) in POLYMER_LAYER (36)",
            id="missing_closing_parenthesis",
        ),
        # A nonexistent crossing bond is detected during component merging, not parsing.
        pytest.param(
            "/z101-1-13(14-11,15-12,16-12)",
            "Merge Components error; *Conversion failed*",
            id="nonexistent_crossing_bond",
        ),
    ],
)
def test_ghi_254_invalid_polymer_layer(polymer_layer, expected_error, run_inchi_exe):
    inchi = (
        "InChI=1B/C6H5O7Zz3/c7-3(11-14)1-6(10,5(9)13-16)2-4(8)12-15/h10H,1-2H2"
        + polymer_layer
    )

    result = run_inchi_exe(inchi + "\n", "-InChI2Struct -OutputSDF")
    assert not result.output.strip(), result.output
    assert "Finished processing" in result.log, result.log
    assert expected_error in result.log, result.log


# GitHub issue #255: Connected copolymers with shared SRU crossing bonds
# and external COP crossing bonds.
GHI_255_CONNECTED_COP_INCHI = (
    "InChI=1B/C5H10O2Zz2/c1-5(4-8)6-2-3-7-9/h5H,2-4H2,1H3"
    "/z101-2-3,7(9-7,6-2);101-1,4-6(2-6,8-4);331-1-7(9-7,8-4)"
)


@pytest.mark.parametrize(
    "inchi, options",
    [
        pytest.param(
            GHI_255_CONNECTED_COP_INCHI,
            "-Polymers -NPZz",
            id="undefined_caps",
        ),
        pytest.param(
            "InChI=1B/C7H16O2/c1-4-7(2)9-6-5-8-3"
            "/h7H,4-6H2,1-3H3"
            "/z101-5-6,8(3-8,9-6);101-2,4,7,9(6-9,1-4);331-2,4-9(3-8,1-4)",
            "-Polymers -NPZz",
            id="defined_caps",
        ),
        pytest.param(
            "InChI=1B/C6H13O2Zz/c1-6(5-9)8-4-3-7-2"
            "/h6H,3-5H2,1-2H3"
            "/z101-3-4,7(2-7,8-4);101-1,5-6,8(4-8,9-5);331-1,3-8(2-7,9-5)",
            "-Polymers -NPZz",
            id="mixed_caps",
        ),
        pytest.param(
            "InChI=1B/C6H14N2.C5H10O2Zz2"
            "/c1-2-3-4-5-6(7)8;1-5(4-8)6-2-3-7-9"
            "/h2-5H2,1H3,(H3,7,8);5H,2-4H2,1H3"
            "/z101-10-11,15(17-15,14-10);101-9,12-14(10-14,16-12);"
            "331-9-15(17-15,16-12)",
            "-Polymers -NPZz",
            id="component_offset",
        ),
        pytest.param(
            "InChI=1N/C6H14N2.C5H10O2Zz2"
            "/c1-2-3-4-5-6(7)8;1-5(4-8)6-2-3-7-9"
            "/h2-5H2,1H3,(H3,7,8);5H,2-4H2,1H3"
            "/z101-10-11,15(17-15,14-10);101-9,12-14(10-14,16-12);"
            "331-9-15(17-15,16-12)"
            "/f/h7H,8H2;",
            "-Polymers -NPZz -FixedH",
            id="fixed_h_second_polymer_component",
        ),
    ],
)
def test_ghi_255_polymer_roundtrip(inchi, options, run_inchi_exe):
    # Reconstruct the connected copolymer without AuxInfo.
    reverse = run_inchi_exe(inchi + "\n", "-InChI2Struct -OutputSDF")

    assert reverse.output.strip()
    assert "M  END" in reverse.output
    assert "Conversion failed" not in reverse.log
    assert "Problems/mismatches" not in reverse.log
    assert "Finished processing 1 structure: 0 errors" in reverse.log

    # Regenerate the InChI and verify preservation of the polymer layer.
    forward = run_inchi_exe(reverse.output, options)

    assert "Finished processing 1 structure: 0 errors" in forward.log

    inchi_roundtripped = parse_inchi_from_executable_output(forward.output)

    assert inchi_roundtripped == inchi


def test_ghi_255_legacy_polymer_rejection(run_inchi_exe):
    inchi = GHI_255_CONNECTED_COP_INCHI

    # Reconstruct a valid connected copolymer.
    reverse = run_inchi_exe(inchi + "\n", "-InChI2Struct -OutputSDF")

    assert "M  END" in reverse.output
    assert "Conversion failed" not in reverse.log
    assert "Problems/mismatches" not in reverse.log
    assert "Finished processing 1 structure: 0 errors" in reverse.log

    # COP units with crossing bonds are not supported in legacy mode.
    result = run_inchi_exe(reverse.output, "-Polymers105 -NPZz")

    assert (
        "Error 9026 (Polymer COP unit contains bracket-crossing bonds, "
        "not supported in legacy polymer mode)" in result.log
    )
    assert "Finished processing 1 structure: 1 error" in result.log
    assert not any(
        line.lstrip().startswith("InChI=") for line in result.output.splitlines()
    )


# GitHub issue #255: Legacy CRU editing must not modify connected copolymers.
@pytest.mark.parametrize(
    "options",
    [
        pytest.param("-NoEdits", id="no_edits"),
        pytest.param("-FoldCRU", id="fold_cru"),
        pytest.param("-FrameShift:Cyclize", id="cyclize"),
        pytest.param("-FrameShift:MoveStars", id="move_stars"),
        pytest.param("-FrameShift:MoveBrackets", id="move_brackets"),
        pytest.param(
            "-FoldCRU -FrameShift:MoveBrackets",
            id="fold_cru_and_move_brackets",
        ),
        pytest.param("-LegacyMetalHandling", id="legacy_metal_handling"),
    ],
)
def test_ghi_255_cru_editing_options(options, run_inchi_exe):
    inchi = GHI_255_CONNECTED_COP_INCHI

    # Reconstruct a connected copolymer with undefined external caps.
    reverse = run_inchi_exe(inchi + "\n", "-InChI2Struct -OutputSDF")

    assert "M  END" in reverse.output
    assert "Conversion failed" not in reverse.log
    assert "Problems/mismatches" not in reverse.log
    assert "Finished processing 1 structure: 0 errors" in reverse.log

    # The connected copolymer must remain unchanged regardless of
    # the requested CRU folding or frame-shift options.
    forward = run_inchi_exe(
        reverse.output,
        f"-Polymers -NPZz {options}",
    )

    assert "Unrecognized option" not in forward.log
    assert "Frame shift analysis failed" not in forward.log, forward.log
    assert "Finished processing 1 structure: 0 errors" in forward.log

    if "-FoldCRU" in options:
        assert "CRU folding enabled" in forward.log

    # Legacy metal handling produces a non-standard InChI prefix.
    expected_inchi = inchi
    if "-LegacyMetalHandling" in options.split():
        expected_inchi = inchi.replace("InChI=1B/", "InChI=1N/", 1)

    assert parse_inchi_from_executable_output(forward.output) == expected_inchi


def test_inchi2inchi_enhanced_stereo_keeps_stereo(run_inchi_exe):
    """-InChI2InChI has no input structure; the /s printer must not need one."""
    inchi = "InChI=1S/C4H9Br/c1-3-4(2)5/h4H,3H2,1-2H3/t4-/m0/s1"

    result = run_inchi_exe(inchi + "\n", "-InChI2InChI -EnhancedStereochemistry")

    assert result.output.splitlines()[-1] == inchi.replace("InChI=1S/", "InChI=1B/")
