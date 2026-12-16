import ctypes
from typing import Callable
from sdf_pipeline import drivers
from inchi_tests.inchi_api import (
    make_inchi_from_molfile_text,
    get_inchi_key_from_inchi,
    permute_molfile_text,
)


def _get_inchi_key_from_inchi(
    inchi_lib: ctypes.CDLL, exit_code: int, inchi_string: str, log: str
) -> tuple[str, str]:
    if exit_code not in (0, 1):  # 1 signals Warning
        return log or f"Failed to generate InChI (exit code {exit_code}).", ""

    key_status, key = get_inchi_key_from_inchi(inchi_lib, inchi_string)
    if key_status != 0:
        return f"Failed to generate InChI key (exit_code={key_status}).", key

    return "", key


def regression_consumer(
    molfile: str,
    get_molfile_id: Callable,
    inchi_lib_path: str,
    inchi_api_parameters: str,
) -> drivers.ConsumerResult:
    inchi_lib = ctypes.CDLL(inchi_lib_path)
    exit_code, inchi_string, log, message, aux_info = make_inchi_from_molfile_text(
        inchi_lib, molfile, inchi_api_parameters
    )
    error, inchi_key = _get_inchi_key_from_inchi(
        inchi_lib, exit_code, inchi_string, log
    )

    return drivers.ConsumerResult(
        molfile_id=get_molfile_id(molfile),
        info=drivers.ConsumerInfo(
            consumer="regression", parameters=inchi_api_parameters
        ),
        error=error,
        result={
            "inchi": inchi_string,
            "key": inchi_key,
            "aux": aux_info,
            "log": log,
            "message": message,
            "exit": exit_code,
        },
    )


def invariance_consumer(
    molfile: str,
    get_molfile_id: Callable,
    inchi_lib_path: str,
    inchi_api_parameters: str,
    n_invariance_runs: int,
) -> drivers.ConsumerResult:
    inchi_lib = ctypes.CDLL(inchi_lib_path)
    libc = ctypes.CDLL(None)
    variants: list[dict[str, str | int]] = []
    inchi_string_variants = set()
    inchi_key_variants = set()
    errors: list[str] = []

    # Seed the random number generation that's used for molfile permutation.
    libc.srand(ctypes.c_uint(0))

    for _ in range(n_invariance_runs):
        exit_code, molfile_permuted = permute_molfile_text(inchi_lib, molfile)
        if exit_code:
            errors.append(f"Failed to permute molfile (exit code {exit_code}).")
            continue

        exit_code, inchi_string, log, message, aux_info = make_inchi_from_molfile_text(
            inchi_lib, molfile_permuted, inchi_api_parameters
        )
        error, inchi_key = _get_inchi_key_from_inchi(
            inchi_lib, exit_code, inchi_string, log
        )
        if error:
            errors.append(error)
            continue

        if (inchi_string not in inchi_string_variants) or (
            inchi_key not in inchi_key_variants
        ):
            # Explicitly check for variance in string or key,
            # since log, message, or aux_info differ across runs,
            # even when string or key don't differ.
            inchi_string_variants.add(inchi_string)
            inchi_key_variants.add(inchi_key)
            variants.append(
                {
                    "inchi": inchi_string,
                    "key": inchi_key,
                    "molfile": molfile_permuted,
                    "aux": aux_info,
                    "log": log,
                    "message": message,
                },
            )

    return drivers.ConsumerResult(
        molfile_id=get_molfile_id(molfile),
        info=drivers.ConsumerInfo(
            consumer="invariance",
            parameters=inchi_api_parameters + f"; number_of_runs={n_invariance_runs}",
        ),
        error="\n".join(errors),
        result={
            "variants": variants,
        },
    )
