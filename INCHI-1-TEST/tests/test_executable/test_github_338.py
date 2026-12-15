import pytest

# Structure from issue #338, as posted (no trailing blank line or $$$$)
SDF_ISSUE_338 = """1111


  6  4  0  0  0  0  0  0  0  0999 V2000
   19.4944   13.1375    0.0000 K   0  3  0  0  0  0  0  0  0  0  0  0
   17.0592   13.1472    0.0000 O   0  5  0  0  0  0  0  0  0  0  0  0
   10.5056   16.7941    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
   12.6901   15.5785    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
   17.0197   15.6469    0.0000 N   0  0  0  0  1  0  0  0  0  0  0  0
   14.8352   16.8625    0.0000 N   0  0  0  0  1  0  0  0  0  0  0  0
  4  3  1  0  0  0  0
  2  5  1  0  0  0  0
  6  4  1  0  0  0  0
  5  6  2  0  0  0  0
M  CHG  2   1   1   2  -1
M  END
> <name>
1111
"""


@pytest.mark.parametrize(
    "header",
    ["> <name>", "> < name >", "> <NAME>"],
)
def test_sdf_label_value_in_output(header, run_inchi_exe):
    sdf = SDF_ISSUE_338.replace("> <name>", header)

    result = run_inchi_exe(sdf, "-SDF:name")

    assert "Structure: 1. name=1111" in result.output
    assert "name is missing" not in result.output + result.log
