from unittest.mock import Mock

import pytest
from inchi_tests import consumers


@pytest.mark.parametrize(
    "status,log,key_status,error",
    [
        (0, "", 0, ""),
        (1, "warning", 0, ""),
        (2, "invalid input", 0, "invalid input"),
        (2, "", 0, "Failed to generate InChI (exit code 2)."),
        (1, "warning", 3, "Failed to generate InChI key (exit_code=3)."),
    ],
)
def test_regression_consumer_errors(monkeypatch, status, log, key_status, error):
    lib = Mock()
    monkeypatch.setattr(consumers.ctypes, "CDLL", Mock(return_value=lib))
    monkeypatch.setattr(
        consumers,
        "make_inchi_from_molfile_text",
        Mock(return_value=(status, "inchi", log, "message", "aux")),
    )
    key = Mock(return_value=(key_status, "key" if not key_status else ""))
    monkeypatch.setattr(consumers, "get_inchi_key_from_inchi", key)

    result = consumers.regression_consumer("mol", lambda _: "id", "lib", "")

    assert result.error == error
    assert result.result == {
        "inchi": "inchi",
        "key": "" if error else "key",
        "aux": "aux",
        "log": log,
        "message": "message",
        "exit": status,
    }
    if status in (0, 1):
        key.assert_called_once_with(lib, "inchi")
    else:
        key.assert_not_called()


@pytest.fixture
def stable_molfile():
    return """
  test

  2  1  0  0  0  0  0  0  0  0999 V2000
    0.0000    0.0000    0.0000 C   0  0  0  0  0 15  0  0  0  0  0  0
    1.0000    0.0000    0.0000 C   0  0  0  0  0 15  0  0  0  0  0  0
  1  2  1  0  0  0  0
M  END
"""


def test_invariance_consumer_separates_errors_from_successful_variants(
    inchi_lib_path, stable_molfile
):
    result = consumers.invariance_consumer(
        stable_molfile,
        lambda _: "id",
        inchi_lib_path,
        "",
        10,
    )

    assert result.error == ""
    assert len(result.result["variants"]) == 1
    variant = result.result["variants"][0]
    assert variant["inchi"].startswith("InChI=1")
    assert variant["key"]
    assert "M  END" in variant["molfile"]


def test_invariance_consumer_collects_all_repeated_errors_without_variants(
    inchi_lib_path,
):
    result = consumers.invariance_consumer(
        "not a molfile",
        lambda _: "id",
        inchi_lib_path,
        "",
        10,
    )

    errors = result.error.splitlines()
    assert len(errors) == 10
    assert len(set(errors)) == 1
    assert result.result["variants"] == []


def test_invariance_consumer_preserves_successful_variants(
    inchi_lib_path, stable_molfile
):
    first = consumers.invariance_consumer(
        stable_molfile,
        lambda _: "id",
        inchi_lib_path,
        "",
        10,
    )
    second = consumers.invariance_consumer(
        stable_molfile,
        lambda _: "id",
        inchi_lib_path,
        "",
        10,
    )

    assert first.error == ""
    assert second.error == ""
    assert first.result["variants"] == second.result["variants"]
