#!/usr/bin/env python3
"""Adversarial tamper test suite for Physics Commons PC-1302 (24 tests).

Every test mutates a single invariant in an isolated copy of inputs (or runs
python3 -O) and asserts that verification rejects with the EXACT expected error
substring.
"""

from __future__ import annotations

if not __debug__:
    raise SystemExit("REFUSED: python3 -O disables integrity assertions")

import copy
import json
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT))
import verify as V  # noqa: E402


def _expect_fail(name: str, fn, expected_substr: str) -> None:
    try:
        fn()
    except (ValueError, SystemExit, AssertionError) as exc:
        msg = str(exc)
        if expected_substr not in msg:
            raise AssertionError(f"TAMPER {name}: wrong error! expected {expected_substr!r}, got {msg!r}")
        print(f"  PASS {name}: rejected with {expected_substr!r}")
        return
    raise AssertionError(f"TAMPER {name}: unexpectedly PASSED instead of raising {expected_substr!r}")


def main() -> None:
    certs_orig = json.loads((ROOT / "data" / "certificates.json").read_text(encoding="utf-8"))
    cpp_orig = json.loads((ROOT / "data" / "cpp_output.json").read_text(encoding="utf-8"))

    tests = []

    # 1. python3 -O refusal
    def t01_opt_flag():
        p = subprocess.run(
            [sys.executable, "-O", "-B", str(ROOT / "verify.py"), "--cpp-json", str(ROOT / "data" / "cpp_output.json")],
            capture_output=True, text=True,
        )
        if p.returncode == 0:
            return
        raise SystemExit(p.stderr.strip() or p.stdout.strip())
    tests.append(("01_python_O_refused", t01_opt_flag, "REFUSED: python3 -O"))

    # 2. Hardcoded verified=true flag forbidden
    def t02_hardcoded_verified():
        c = copy.deepcopy(certs_orig)
        c["verified"] = True
        V.run_verification(c, cpp_orig, check_manifest=False)
    tests.append(("02_hardcoded_verified_flag", t02_hardcoded_verified, "HARDCODED_FLAG_FORBIDDEN"))

    # 3. Hardcoded confirmed=true flag forbidden
    def t03_hardcoded_confirmed():
        c = copy.deepcopy(certs_orig)
        c["primary_sources"]["chen2013_1305_2950v1"]["confirmed"] = True
        V.run_verification(c, cpp_orig, check_manifest=False)
    tests.append(("03_hardcoded_confirmed_flag", t03_hardcoded_confirmed, "HARDCODED_FLAG_FORBIDDEN"))

    # 4. Manifest SHA-256 mismatch
    def t04_manifest_sha():
        with tempfile.TemporaryDirectory() as td:
            dst = Path(td) / "repo"
            shutil.copytree(ROOT, dst, ignore=shutil.ignore_patterns(".git", "__pycache__", "*.pyc"))
            (dst / "README.md").write_text((dst / "README.md").read_text() + "X", encoding="utf-8")
            V.verify_manifest(dst)
    tests.append(("04_manifest_sha256_tamper", t04_manifest_sha, "MANIFEST_BYTES_MISMATCH"))

    # 5. Manifest same-length byte flip
    def t05_manifest_flip():
        with tempfile.TemporaryDirectory() as td:
            dst = Path(td) / "repo"
            shutil.copytree(ROOT, dst, ignore=shutil.ignore_patterns(".git", "__pycache__", "*.pyc"))
            b = bytearray((dst / "README.md").read_bytes())
            b[0] ^= 0x01
            (dst / "README.md").write_bytes(bytes(b))
            V.verify_manifest(dst)
    tests.append(("05_manifest_bitflip", t05_manifest_flip, "MANIFEST_SHA256_MISMATCH"))

    # 6. Manifest missing file
    def t06_manifest_missing_file():
        with tempfile.TemporaryDirectory() as td:
            dst = Path(td) / "repo"
            shutil.copytree(ROOT, dst, ignore=shutil.ignore_patterns(".git", "__pycache__", "*.pyc"))
            (dst / "README.md").unlink()
            V.verify_manifest(dst)
    tests.append(("06_manifest_missing_file", t06_manifest_missing_file, "MANIFEST_SET_MISMATCH"))

    # 7. Manifest extra file
    def t07_manifest_extra_file():
        with tempfile.TemporaryDirectory() as td:
            dst = Path(td) / "repo"
            shutil.copytree(ROOT, dst, ignore=shutil.ignore_patterns(".git", "__pycache__", "*.pyc"))
            (dst / "rogue.txt").write_text("hi", encoding="utf-8")
            V.verify_manifest(dst)
    tests.append(("07_manifest_extra_file", t07_manifest_extra_file, "MANIFEST_SET_MISMATCH"))

    # 8. Manifest schema bad
    def t08_manifest_schema():
        with tempfile.TemporaryDirectory() as td:
            dst = Path(td) / "repo"
            shutil.copytree(ROOT, dst, ignore=shutil.ignore_patterns(".git", "__pycache__", "*.pyc"))
            m = json.loads((dst / "manifest.json").read_text())
            m["schema"] = "bad/0"
            (dst / "manifest.json").write_text(json.dumps(m))
            V.verify_manifest(dst)
    tests.append(("08_manifest_schema_bad", t08_manifest_schema, "MANIFEST_SCHEMA_BAD"))

    # 9. Forbidden .pyc artifact detected
    def t09_pyc_leak():
        with tempfile.TemporaryDirectory() as td:
            dst = Path(td) / "repo"
            shutil.copytree(ROOT, dst, ignore=shutil.ignore_patterns(".git", "__pycache__", "*.pyc"))
            (dst / "stale.pyc").write_bytes(b"\x00")
            V.verify_manifest(dst)
    tests.append(("09_pyc_artifact_leak", t09_pyc_leak, "PYC_LEAK"))

    # 10. Theorem 1: Chen whistler printed bound tampered
    def t10_whistler_bound():
        c = copy.deepcopy(certs_orig)
        c["primary_sources"]["chen2013_1305_2950v1"]["checked_by_calculation"]["whistler_density_ratio_printed_bound"] = "0.50"
        V.check_theorem1(c)
    tests.append(("10_thm1_whistler_bound", t10_whistler_bound, "THM1_WHISTLER_CERT_BAD"))

    # 11. Theorem 1: Chen Fig. 1 k_par rho_i tampered
    def t11_c13_kpar():
        c = copy.deepcopy(certs_orig)
        c["primary_sources"]["chen2013_1305_2950v1"]["checked_by_calculation"]["fig1_kpar_rho_i_printed"] = "0.99"
        V.check_theorem1(c)
    tests.append(("11_thm1_c13_kpar", t11_c13_kpar, "THM1_C13_KPAR_BAD"))

    # 12. Theorem 2: C++ Faddeeva ODE self-test failure
    def t12_cpp_faddeeva():
        d = copy.deepcopy(cpp_orig)
        d["self_tests"]["faddeeva_ode_err"] = 1e-2
        V.check_theorem2(certs_orig, d)
    tests.append(("12_thm2_cpp_faddeeva_ode", t12_cpp_faddeeva, "CPP_FADDEEVA_ODE_BAD"))

    # 13. Theorem 2: C++ longitudinal dielectric identity failure
    def t13_cpp_long():
        d = copy.deepcopy(cpp_orig)
        d["self_tests"]["max_longitudinal_err"] = 1e-4
        V.check_theorem2(certs_orig, d)
    tests.append(("13_thm2_cpp_long_err", t13_cpp_long, "CPP_LONG_ERR_BAD"))

    # 14. Theorem 2: C++ root shifted against 80-dps mpmath cross-check
    def t14_mpmath_mismatch():
        d = copy.deepcopy(cpp_orig)
        for m in d["modes"]:
            if m["group"] == "roberts2020_omni_88p4" and m["branch"] == "IBW" and m["n"] == 3 and abs(m["kp"] - 5.0) < 0.05:
                m["wr"] += 1e-3
                break
        V.check_theorem2(certs_orig, d)
    tests.append(("14_thm2_mpmath_root_mismatch", t14_mpmath_mismatch, "THM2_MPMATH_CPP_MISMATCH"))

    # 15. Theorem 3: Langevin exact_E tampered
    def t15_langevin_exact():
        d = copy.deepcopy(cpp_orig)
        d["langevin_rk4"][0]["exact_E"] *= 1.05
        V.check_theorem3(certs_orig, d)
    tests.append(("15_thm3_langevin_exact", t15_langevin_exact, "THM3_LANGEVIN_EXACT_MISMATCH"))

    # 16. Theorem 3: Langevin RK4 deviation exceeds tolerance
    def t16_langevin_rk4():
        d = copy.deepcopy(cpp_orig)
        d["langevin_rk4"][1]["rk4_E"] *= 1.50
        V.check_theorem3(certs_orig, d)
    tests.append(("16_thm3_langevin_rk4_drift", t16_langevin_rk4, "THM3_LANGEVIN_RK4_ERR_HIGH"))

    # 17. Theorem 4: Cramér-Rao lower bound tampered
    def t17_crb_mismatch():
        d = copy.deepcopy(cpp_orig)
        d["mix_mc"][2]["crb_std"] *= 1.10
        V.check_theorem4(certs_orig, d)
    tests.append(("17_thm4_crb_mismatch", t17_crb_mismatch, "THM4_CRB_MISMATCH"))

    # 18. Theorem 4: Empirical MLE std exceeds CRB band
    def t18_emp_std():
        d = copy.deepcopy(cpp_orig)
        d["mix_mc"][2]["emp_std"] *= 2.0
        V.check_theorem4(certs_orig, d)
    tests.append(("18_thm4_emp_std_bad", t18_emp_std, "THM4_EMP_STD_BAD"))

    # 19. Theorem 5: Roberts 2020 c_s FPI mismatch
    def t19_r20_cs():
        c = copy.deepcopy(certs_orig)
        c["primary_sources"]["roberts2020_2010_12240v1"]["checked_by_calculation"]["cs_printed_km_s"] = "99.0"
        V.check_theorem5(c)
    tests.append(("19_thm5_r20_cs_mismatch", t19_r20_cs, "THM5_R20_CS_FPI_MISMATCH"))

    # 20. Theorem 5: Roberts 2020 window count tampered
    def t20_r20_windows():
        c = copy.deepcopy(certs_orig)
        c["primary_sources"]["roberts2020_2010_12240v1"]["checked_by_calculation"]["n_samples"] = 1048576
        V.check_theorem5(c)
    tests.append(("20_thm5_r20_windows_bad", t20_r20_windows, "THM5_R20_WINDOWS_BAD"))

    # 21. Theorem 3: Counterexample forcing amplitude tampered (fails detuned-bound violation check)
    def t21_thm3_ce():
        c = copy.deepcopy(certs_orig)
        c["coupling_scenarios"]["counterexample_A"] = "0.01"
        V.check_theorem3(c, cpp_orig)
    tests.append(("21_thm3_counterexample_bad", t21_thm3_ce, "THM3_COUNTEREXAMPLE_FAIL"))

    # 22. Theorem 3: Reference KAW mode at kp=7 missing
    def t22_thm3_kaw7():
        d = copy.deepcopy(cpp_orig)
        for m in d["modes"]:
            if m["group"] == "roberts2020_omni_88p4" and m["branch"] == "KAW" and abs(m["kp"] - 7.0) < 0.05:
                m["kp"] = 8.0
                break
        V.check_theorem3(certs_orig, d)
    tests.append(("22_thm3_ref_kaw7_missing", t22_thm3_kaw7, "THM3_REF_KAW7_MISSING"))

    # 23. PYTHONOPTIMIZE=1 refusal
    def t23_pyopt_env():
        import os
        env = dict(os.environ)
        env["PYTHONOPTIMIZE"] = "1"
        p = subprocess.run(
            [sys.executable, "-B", str(ROOT / "verify.py"), "--cpp-json", str(ROOT / "data" / "cpp_output.json")],
            capture_output=True, text=True, env=env,
        )
        if p.returncode == 0:
            return
        raise SystemExit(p.stderr.strip() or p.stdout.strip())
    tests.append(("23_PYTHONOPTIMIZE_1_refused", t23_pyopt_env, "REFUSED: python3 -O"))

    # 24. Theorem 3: 89.9 deg IBW angle-sensitivity mode missing
    def t24_thm3_angle_missing():
        d = copy.deepcopy(cpp_orig)
        for m in d["modes"]:
            if m["group"] == "roberts2020_omni_89p9" and m["branch"] == "IBW" and m["n"] == 3 and abs(m["kp"] - 10.0) < 0.05:
                m["kp"] = 11.0
                break
        V.check_theorem3(certs_orig, d)
    tests.append(("24_thm3_angle_mode_missing", t24_thm3_angle_missing, "THM3_ANGLE_MODE_MISSING"))

    print(f"Running {len(tests)} adversarial tamper tests...")
    for name, fn, substr in tests:
        _expect_fail(name, fn, substr)
    print(f"TAMPER_TESTS_REJECTED={len(tests)}/{len(tests)}")


if __name__ == "__main__":
    main()
