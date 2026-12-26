import os
import sys
import subprocess
import re
import csv
import pytest

OPENSN = os.environ.get("OPENSN")
EXAMPLES_ROOT = os.path.dirname(os.path.abspath(__file__))

# Test cases
TEST_CASES = [
    (
        os.path.join("HEU_MET_FAST_003", "HEU_MET_FAST_003.py"),  # Directory name, input file name
        {"k-eigenvalue:": 1.001655},                              # key, value to test or None
        12,                                                       # Number of MPI ranks
        1.0e-4,                                                   # Tolerance or None
        None,                                                     # Extra check command or None
    ),
    (
        os.path.join("OpenSn_Logo_CAD", "opensn.py"),
        None,
        8,
        None,
        None,
    ),
    (
        # Low-resolution version of the urban source example. The setup run computes the
        # uncollided flux on one rank, and the case computes the collided flux. Values much
        # smaller than 1 are printed in scaled units, because the tolerance is also absolute.
        # Results on 24 and 32 ranks differ by less than 4e-7.
        os.path.join("Urban_Source", "urban_source_coarse.py"),
        {
            "converged:": "yes",
            "balance-ok:": "yes",
            "air-dose-x1e-4:": 1.70301402,
            "air-flux-x1e-3:": 9.68584972,
            "streets-dose-x1e-1:": 1.59108579,
            "plaza-dose:": 1.71468075,
            "building-r20-dose-x1e-1:": 4.74598146,
            "leakage-x10:": 3.13895556,
        },
        32,
        1.0e-4,
        None,
        ("urban_source_coarse.py", 1),
    ),
    (
        os.path.join("Kobayashi_Time_Dependent", "kobayashi_td.py"),
        {"time-integral-identity-max-rel-error:": 0.0},
        8,
        1.0e-4,
        [
            sys.executable,
            os.path.join(EXAMPLES_ROOT, "Kobayashi_Time_Dependent", "compare_openmc.py"),
            "--check",
            os.path.join(EXAMPLES_ROOT, "Kobayashi_Time_Dependent", "kobayashi_td_results.csv"),
            os.path.join(EXAMPLES_ROOT, "Kobayashi_Time_Dependent", "openmc_reference.csv"),
        ],
    ),
    (
        os.path.join("Coiled_Wire_Electron_Photon", "coil.py"),
        None,
        32,
        None,
        [
            sys.executable,
            os.path.join(EXAMPLES_ROOT, "Coiled_Wire_Electron_Photon", "check_results.py"),
            os.path.join(EXAMPLES_ROOT, "Coiled_Wire_Electron_Photon", "coil_results.json"),
        ],
    ),
    (
        # Low-resolution version of the tokamak example. Values much smaller than 1 are printed
        # in scaled units, because the tolerance is also absolute. At the iteration tolerance of
        # 1e-8 the deep regions can still change by about 1e-4, so the tolerance is 1e-3 and the
        # absorption in the shield and the flux in the coils are not compared.
        os.path.join("Tokamak_Fusion_Engineering", "tokamak_coarse.py"),
        {
            "converged:": "yes",
            "balance-ok:": "yes",
            "first-wall-flux:": 136.764713,
            "first-wall-absorption:": 1.3588459,
            "blanket-flux:": 23.1514675,
            "vessel-flux-x1e2:": 2.31695402,
            "shield-flux-x1e3:": 1.61001363,
            "leakage-x1e7:": 8.95543276,
        },
        32,
        1.0e-3,
        None,
    ),
    (
        # Low-resolution version of the hohlraum example, both stages on one rank. Values much
        # smaller than 1 are printed in scaled units, because the tolerance is also absolute. The
        # iteration error of the collided flux is about 1e-7, well below the tolerance of 1e-4.
        os.path.join("ICF_Fusion_Engineering", "hohlraum_coarse.py"),
        {
            "converged:": "yes",
            "balance-ok:": "yes",
            "leakage-excess-x1e4:": 5.72885223,
            "fill-gas-flux-x10:": 2.5020275,
            "wall-flux-x1e3:": 5.72050201,
            "tmp-flux-x1e2:": 1.14940864,
            "wall-collided-flux-x1e5:": 3.04444356,
            "tmp-collided-flux-x1e5:": 6.06448986,
            "exterior-collided-flux-x1e4:": 1.59048201,
            "wall-n2n-x1e4:": 7.16725596,
            "tmp-absorption-x1e4:": 1.46897176,
        },
        1,
        1.0e-4,
        None,
    ),
    (
        # Trace-Hull on Kobayashi problem 3 with eight point sources and image sources for the
        # three reflecting planes, the case kobayashi3_uncollided_C of the example. The
        # uncollided flux at six points of the benchmark, printed in scaled units, because the
        # tolerance is also absolute.
        os.path.join("Uncollided_Flux_Material_Hull", "regression_kobayashi3_th.py"),
        {
            "flux-3A-5-x1:": 3.12799716,
            "flux-3A-35-x1e2:": 25.1594094,
            "flux-3A-55-x1e3:": 99.0627829,
            "flux-3B-35-x1e4:": 14.2547752,
            "flux-3A-95-x1e5:": 94.6122557,
            "flux-3C-35-x1e6:": 34.7414741,
        },
        32,
        1.0e-6,
        None,
    ),
    (
        # Trace-Hull on the cube made of cubes of 3 cm of two materials. The input writes its
        # mesh, and checks that the uncollided flux at six points is within 5% of the exact flux.
        os.path.join("Uncollided_Flux_Material_Hull", "regression_blocks_th.py"),
        {
            "error-ok:": "yes",
            "flux-a-x1e2:": 1.42248319,
            "flux-b-x1e3:": 0.366798096,
            "flux-c-x1e4:": 0.295233741,
            "flux-d-x1e5:": 0.633531036,
            "flux-e-x1e5:": 0.542395336,
            "flux-f-x1e6:": 0.545750702,
        },
        16,
        1.0e-6,
        None,
    ),
    (
        os.path.join("Six_1g_spherical_benchmarks", "Problem_1.py"),
        {"end-radius:": 1.00, "avg-value:": 8.212354},
        12,
        1.0e-6,
        None,
    ),
    (
        os.path.join("Six_1g_spherical_benchmarks", "Problem_2.py"),
        {"end-radius:": 1.00, "avg-value:": 0.047223},
        12,
        1.0e-6,
        None,
    ),
    (
        os.path.join("Six_1g_spherical_benchmarks", "Problem_3.py"),
        {"end-radius:": 1.00, "avg-value:": 0.105997},
        12,
        1.0e-6,
        None,
    ),
    (
        os.path.join("Six_1g_spherical_benchmarks", "Problem_4.py"),
        {"end-radius:": 1.00, "avg-value:": 12.144526},
        12,
        1.0e-6,
        None,
    ),
    (
        os.path.join("Six_1g_spherical_benchmarks", "Problem_5.py"),
        {"end-radius:": 1.00, "avg-value:": 11.660929},
        12,
        1.0e-6,
        None,
    ),
    (
        os.path.join("Six_1g_spherical_benchmarks", "Problem_6.py"),
        {"end-radius:": 1.00, "avg-value:": 0.033569},
        12,
        1.0e-6,
        None,
    ),
]


def load_casl_2d_test_cases():
    """CASL cases get a 5th tuple element, extra_check_cmd: a command run (and required to exit 0)
    after the main solve succeeds. For these cases it points at CASL_VERA_2D/check_pin_powers.py
    --skip-run (the case was already run by this same test, so no need to run it again) -- test.py
    itself never reads power.txt, imports numpy, or otherwise knows anything about pin powers or
    normalization; that entire concern is delegated to check_pin_powers.py, which owns it.
    """
    reference_file = os.path.join(EXAMPLES_ROOT, "CASL_VERA_2D", "casl_reference_k.csv")
    if not os.path.isfile(reference_file):
        return []

    check_script = os.path.join(EXAMPLES_ROOT, "CASL_VERA_2D", "check_pin_powers.py")

    selected_cases_text = os.environ.get("CASL_CASES")
    selected_cases = None
    if selected_cases_text:
        selected_cases = {
            case.strip() for case in selected_cases_text.split(",") if case.strip()
        }

    cases = []
    available_cases = set()
    with open(reference_file, newline="", encoding="utf-8") as csv_file:
        for row in csv.DictReader(csv_file):
            case = row["case"]
            available_cases.add(case)
            if selected_cases is not None and case not in selected_cases:
                continue
            extra_check_cmd = (
                [sys.executable, check_script, case, "--skip-run"]
                if os.path.isfile(check_script) else None
            )
            cases.append(
                (
                    os.path.join("CASL_VERA_2D", case, f"{case}.py"),
                    {"PI": "final", "k_eff": float(row["k"])},
                    48,
                    1.0e-6,
                    extra_check_cmd,
                )
            )
    if selected_cases is not None:
        unknown_cases = selected_cases - available_cases
        if unknown_cases:
            raise ValueError(f"Unknown CASL_CASES: {', '.join(sorted(unknown_cases))}")

    return cases


def select_test_cases(cases):
    """Restrict the cases to those named in EXAMPLE_CASES.

    EXAMPLE_CASES is a comma-separated list of input files, written relative to this directory as
    in TEST_CASES. When it is not set, every case runs. When it is set but empty, no case runs. For
    a pull request or a push to main, the workflow sets it to the cases that the change adds or
    affects.
    """
    selected_cases_text = os.environ.get("EXAMPLE_CASES")
    if selected_cases_text is None:
        return cases

    selected_cases = {
        os.path.normpath(case.strip()) for case in selected_cases_text.split(",") if case.strip()
    }
    available_cases = {os.path.normpath(case[0]) for case in cases}
    unknown_cases = selected_cases - available_cases
    if unknown_cases:
        raise ValueError(f"Unknown EXAMPLE_CASES: {', '.join(sorted(unknown_cases))}")

    return [case for case in cases if os.path.normpath(case[0]) in selected_cases]


TEST_CASES.extend(load_casl_2d_test_cases())
TEST_CASES = select_test_cases(TEST_CASES)


def case_parameters(case):
    """Return the parameters of a case. The sixth element, a setup run, is optional."""
    return tuple(case) + (None,) * (6 - len(case))


@pytest.mark.parametrize("input_file, expected, mpi_ranks, rel_tol, extra_check_cmd, setup",
                         [case_parameters(case) for case in TEST_CASES])
def test_application_output(input_file, expected, mpi_ranks, rel_tol, extra_check_cmd, setup):
    # Ensure OPENSN is set and executable
    assert OPENSN, "OPENSN environment variable must be set"
    assert os.path.isfile(OPENSN) and os.access(OPENSN, os.X_OK), \
        f"OPENSN '{OPENSN}' not found or not executable"

    # Input files and working directory
    abs_input = input_file if os.path.isabs(input_file) else os.path.join(EXAMPLES_ROOT, input_file)
    assert os.path.isfile(abs_input), f"Input file not found: {abs_input}"
    cwd = os.path.dirname(abs_input)
    inp = os.path.basename(abs_input)

    # Validate mpi_ranks
    assert isinstance(mpi_ranks, int) and mpi_ranks > 0, \
        f"mpi_ranks must be a positive integer, got {mpi_ranks}"

    # Optional setup run, an (input file, MPI ranks) pair run in the same directory before the
    # case. Urban_Source, for example, computes the uncollided flux on one rank first.
    if setup is not None:
        setup_input, setup_ranks = setup
        setup_result = subprocess.run(
            ["mpirun", "-n", str(setup_ranks), OPENSN, "-i", setup_input],
            cwd=cwd, capture_output=True, text=True)
        assert setup_result.returncode == 0, (
            f"Setup run of {setup_input} exited with code {setup_result.returncode}\n"
            f"stdout:\n{setup_result.stdout}\n"
            f"stderr:\n{setup_result.stderr}\n"
        )

    # Run opensn
    cmd = ["mpirun", "-n", str(mpi_ranks), OPENSN, "-i", inp]
    result = subprocess.run(cmd, cwd=cwd, capture_output=True, text=True)
    assert result.returncode == 0, (
        f"Application exited with code {result.returncode}\n"
        f"stdout:\n{result.stdout}\n"
        f"stderr:\n{result.stderr}\n"
    )

    # Optional extra check (e.g. CASL_VERA_2D's check_pin_powers.py) -- run unconditionally,
    # independent of the expected/rel_tol text check below, since some cases may want only this.
    if extra_check_cmd is not None:
        extra_result = subprocess.run(extra_check_cmd, capture_output=True, text=True)
        assert extra_result.returncode == 0, (
            f"Extra check command failed (exit {extra_result.returncode}): "
            f"{' '.join(extra_check_cmd)}\n"
            f"stdout:\n{extra_result.stdout}\n"
            f"stderr:\n{extra_result.stderr}\n"
        )

    if expected is None or rel_tol is None:
        return

    # Validate rel_tol
    assert isinstance(rel_tol, float) and rel_tol > 0.0, \
        f"rel_tol must be a positive float, got {rel_tol}"

    # Combine outputs and process line-by-line attempting to match key/value pairs
    lines = (result.stdout + result.stderr).splitlines()
    matched = False
    for line in lines:
        tokens = [tok for tok in re.split(r"[ ,]+", line.strip()) if tok]
        ok = True
        for key, exp_val in expected.items():
            try:
                idx = tokens.index(key)
            except ValueError:
                ok = False
                break
            if idx + 1 >= len(tokens):
                ok = False
                break
            value_index = idx + 1
            if tokens[value_index] == "=":
                value_index += 1
            if value_index >= len(tokens):
                ok = False
                break
            next_tok = tokens[value_index]
            if isinstance(exp_val, (int, float)):
                try:
                    val = float(next_tok)
                except ValueError:
                    ok = False
                    break
                if not (val == pytest.approx(exp_val, rel=rel_tol, abs=rel_tol)):
                    ok = False
                    break
            else:
                if next_tok != exp_val:
                    ok = False
                    break
        if ok:
            matched = True
            break
    if not matched:
        full_output = result.stdout + " " + result.stderr
        pytest.fail(f"No line matches expected key/value pairs: {expected}\n {full_output}")


if __name__ == "__main__":
    if not OPENSN or not os.path.isfile(OPENSN) or not os.access(OPENSN, os.X_OK):
        print(f"Error: OPENSN '{OPENSN}' not found or not executable", file=sys.stderr)
        sys.exit(1)
    ret = pytest.main([os.path.abspath(__file__)])
    sys.exit(0 if ret == 0 else 1)
