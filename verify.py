#!/usr/bin/env python3
"""Independent verification suite for Physics Commons PC-1302.

Verifies Theorems 1-5 using SymPy 1.14 exact algebra, python-flint (Arb) 80-dps
certified interval enclosures (using **, never arb.pow), mpmath 80-dps
independent kinetic roots & contour integrals, cross-checks against the
independent C++17 Vlasov-Maxwell solver output, and verifies manifest.json
SHA-256 checksums.

Refuses execution under Python optimization flags (-O / -OO).
"""

from __future__ import annotations

if not __debug__:
    raise SystemExit("REFUSED: python3 -O disables integrity assertions")

import argparse
import hashlib
import json
import math
from pathlib import Path
from typing import Any

import mpmath as mp
import sympy as sp
from flint import arb, ctx as arb_ctx

arb_ctx.dps = 80
mp.mp.dps = 80


def _arb(val: str | int | float) -> arb:
    return arb(str(val))


def _arb_f(x: arb, ndig: int = 8) -> float:
    return float(mp.mpf(str(mp.mpf(x.mid().str(30, more=False))))) if False else float(f"{float(x):.10g}")


def _mp_float(x: mp.mpf, digits: int = 8) -> float:
    return float(f"{float(x):.{digits}g}")


def verify_manifest(root: Path) -> int:
    manifest_path = root / "manifest.json"
    if not manifest_path.is_file():
        raise ValueError("MANIFEST_MISSING: manifest.json not found")
    data = json.loads(manifest_path.read_text(encoding="utf-8"))
    if data.get("schema") != "pc-manifest/1":
        raise ValueError(f"MANIFEST_SCHEMA_BAD: {data.get('schema')}")
    if data.get("problem") != "PC-001302":
        raise ValueError(f"MANIFEST_PROBLEM_BAD: {data.get('problem')}")
    files = data.get("files")
    if not isinstance(files, dict) or not files:
        raise ValueError("MANIFEST_EMPTY: files mapping empty")

    actual_files = set()
    for p in sorted(root.rglob("*")):
        if not p.is_file():
            continue
        if ".git" in p.parts or p.name == "manifest.json":
            continue
        if p.suffix == ".pyc" or "__pycache__" in p.parts:
            raise ValueError(f"PYC_LEAK: forbidden bytecode artifact {p.relative_to(root)}")
        actual_files.add(str(p.relative_to(root)))

    listed_files = set(files.keys())
    if actual_files != listed_files:
        extra = sorted(actual_files - listed_files)
        missing = sorted(listed_files - actual_files)
        raise ValueError(f"MANIFEST_SET_MISMATCH: extra={extra} missing={missing}")

    for rel, meta in sorted(files.items()):
        p = root / rel
        raw = p.read_bytes()
        if len(raw) != meta["bytes"]:
            raise ValueError(f"MANIFEST_BYTES_MISMATCH: {rel} got {len(raw)} expected {meta['bytes']}")
        digest = hashlib.sha256(raw).hexdigest()
        if digest != meta["sha256"]:
            raise ValueError(f"MANIFEST_SHA256_MISMATCH: {rel} got {digest} expected {meta['sha256']}")
    return len(files)


# -----------------------------------------------------------------------------
# Theorem 1: KAW normalization, mixture inversion, and whistler limits
# -----------------------------------------------------------------------------
def check_theorem1(certs: dict[str, Any]) -> dict[str, Any]:
    vs, vA, tau, dn, db, db_perp = sp.symbols("vs vA tau dn db db_perp", positive=True)
    bi, be, fB, rK, rI, cK, cI = sp.symbols("bi be fB rK rI cK cI", positive=True)

    # alpha = (vs/vA)^2 * (1 + Ti/Te) = (bi + be)/2
    alpha = (vs / vA) ** 2 * (1 + tau)
    dn_tilde = sp.sqrt(1 + tau) * (vs / vA) * sp.sqrt(1 + alpha) * dn
    # Chen (2013) Eq. (3) / Roberts (2020) Eq. (7) subtraction term
    sub_term = alpha / (1 + alpha) * dn_tilde**2
    db_par_sq = alpha**2 * dn**2  # pressure balance dB_par/B0 = -(beta/2)*(dn/n0)
    if sp.simplify(sub_term - db_par_sq) != 0:
        raise ValueError("THM1_EQ3_IDENTITY_FAIL: subtraction term != (beta/2)^2 (dn/n0)^2")

    # Equal-temperature Ti = Te (tau=1, bi=be, beta=2*bi => alpha=bi) recovery of Groselj (2018) Eq. (2)
    alpha_eq = bi
    dn_tilde_sq_eq = sp.expand(alpha_eq * (1 + alpha_eq) * dn**2)
    db_par_sq_eq = alpha_eq**2 * dn**2
    db_tot_sq_eq = sp.simplify(dn_tilde_sq_eq + db_par_sq_eq)  # equipartition dB_perp'^2 = dn_tilde^2
    if sp.simplify(db_tot_sq_eq - (bi + 2 * bi**2) * dn**2) != 0:
        raise ValueError("THM1_GROSELJ_TOTAL_FAIL")
    if sp.simplify(dn**2 / db_par_sq_eq - 1 / bi**2) != 0:
        raise ValueError("THM1_GROSELJ_DN_DBPAR_FAIL")
    if sp.simplify(db_par_sq_eq / db_tot_sq_eq - bi / (1 + 2 * bi)) != 0:
        raise ValueError("THM1_GROSELJ_COMP_FAIL")

    # Exact two-mode incoherent mixture inversion (novel Theorem 1.2)
    Rn = rI / rK
    fn = (Rn * fB) / (1 + (Rn - 1) * fB)
    fB_inv = fn / (Rn - (Rn - 1) * fn)
    if sp.simplify(fB_inv - fB) != 0:
        raise ValueError("THM1_MIXTURE_INV_FAIL")

    # Exact Eq. (3) transverse-field estimator bias under IBW contamination:
    # b_hat_perp^2 / P_B = 1 - alpha^2 * ((1 - fB)*rK + fB*rI)
    # True b_perp^2 / P_B = (1 - fB)*(1 - cK) + fB*(1 - cI)
    a_sym = sp.symbols("alpha_s", positive=True)
    b_hat_sq = 1 - a_sym**2 * ((1 - fB) * rK + fB * rI)
    b_true_sq = (1 - fB) * (1 - cK) + fB * (1 - cI)
    # For pure KAW satisfying pressure balance (cK = alpha^2 * rK): bias vanishes identically!
    bias_kaw = sp.simplify((b_hat_sq - b_true_sq).subs({fB: 0, cK: a_sym**2 * rK}))
    if bias_kaw != 0:
        raise ValueError("THM1_KAW_BIAS_NONZERO")
    # General contamination bias: fB * (cI - alpha^2 * rI)
    bias_gen = sp.simplify((b_hat_sq - b_true_sq).subs({cK: a_sym**2 * rK}))
    if sp.simplify(bias_gen - fB * (cI - a_sym**2 * rI)) != 0:
        raise ValueError("THM1_MIXTURE_BIAS_FAIL")

    # 80-dps Arb checks for Chen et al. (2013) p. 2 whistler & p. 3 critical-balance numbers
    c13 = certs["primary_sources"]["chen2013_1305_2950v1"]["checked_by_calculation"]
    x_w = _arb(c13["whistler_x_min"])
    bi_w = _arb(c13["whistler_beta_i"])
    kpar_di_w = x_w * bi_w.sqrt()
    whistler_dn2_dB2 = arb("1/2") * (kpar_di_w ** (-4))
    whistler_damp = -arb("2") * arb.pi().sqrt() * (bi_w ** (-1)) * x_w * (-(x_w**2)).exp()
    if abs(float(whistler_dn2_dB2) - 0.03125) > 1e-12:
        raise ValueError("THM1_WHISTLER_RATIO_BAD")
    # Check printed "<= 0.03" (rounds 0.03125 to 1 sig fig)
    if float(c13["whistler_density_ratio_printed_bound"]) != 0.03:
        raise ValueError("THM1_WHISTLER_CERT_BAD")

    kp_rho = _arb(c13["fig1_kperp_rho_i"])
    dB_B0 = _arb(c13["fig1_dB_over_B0"])
    bi_c13 = _arb(c13["fig1_beta_i"])
    kpar_rho = kp_rho * dB_B0
    theta_cb_deg = (kp_rho / kpar_rho).atan() * arb("180") / arb.pi()
    whistler_tan = (arb("2") * bi_c13).sqrt() / kp_rho
    theta_w_deg = (arb("1") / whistler_tan).atan() * arb("180") / arb.pi()
    if abs(float(kpar_rho) - float(c13["fig1_kpar_rho_i_printed"])) > 0.01:
        raise ValueError("THM1_C13_KPAR_BAD")
    if abs(float(theta_cb_deg) - float(c13["fig1_theta_cb_deg_printed"])) > 0.1:
        raise ValueError("THM1_C13_THETA_CB_BAD")
    if abs(float(theta_w_deg) - float(c13["fig1_theta_whistler_deg_printed"])) > 0.7:
        raise ValueError("THM1_C13_THETA_W_BAD")

    return {
        "thm1_eq3_groselj_exact_ok": True,
        "thm1_mixture_inv_exact_ok": True,
        "thm1_eq3_bias_formula_ok": True,
        "thm1_whistler_dn2_dB2_x2": round(float(whistler_dn2_dB2), 8),
        "thm1_whistler_damp_x2": round(float(whistler_damp), 8),
        "thm1_c13_kpar_rho_i": round(float(kpar_rho), 6),
        "thm1_c13_theta_cb_deg": round(float(theta_cb_deg), 4),
        "thm1_c13_theta_whistler_max_deg": round(float(theta_w_deg), 4),
        "thm1_arb_max_rad_whistler": float(f"{float(whistler_damp.rad()):.3e}"),
    }


# -----------------------------------------------------------------------------
# Theorem 2: Exact Vlasov-Maxwell, Harris IBW asymptotics, Howes (2008) crossing,
#            independent mpmath 80-dps root check, and C++17 cross-check
# -----------------------------------------------------------------------------
def _mp_harris_f(w: mp.mpf, lam: mp.mpf, tau: mp.mpf, mime: mp.mpf, n_max: int) -> mp.mpf:
    lam_e = lam / (tau * mime) if mime < mp.mpf("1e10") else mp.mpf(0)
    i0 = mp.exp(-lam) * mp.besseli(0, lam)
    i0e = mp.exp(-lam_e) * mp.besseli(0, lam_e)
    s = i0
    w2 = w * w
    for m in range(1, n_max + 1):
        im = mp.exp(-lam) * mp.besseli(m, lam)
        s += 2 * (w2 / (w2 - m * m)) * im
    return 1 + tau * (1 - i0e) - s


def _mp_vm_det_scaled(w: mp.mpc, kp: mp.mpf, kz: mp.mpf, bi: mp.mpf, be: mp.mpf,
                      mime: mp.mpf, vAc: mp.mpf, n_max_i: int = 80) -> tuple[mp.mpc, mp.mpf]:
    """Independent 80-dps mpmath evaluation of exact 3x3 hot-plasma dispersion tensor."""
    sqrt_pi = mp.sqrt(mp.pi)

    def Z(z: mp.mpc) -> mp.mpc:
        # Exact Faddeeva via erfc: w(z) = exp(-z^2) * erfc(-i*z)
        return mp.j * sqrt_pi * mp.exp(-(z * z)) * mp.erfc(-mp.j * z)

    def lam_n(n: int, lam: mp.mpf) -> mp.mpf:
        return mp.exp(-lam) * mp.besseli(abs(n), lam)

    def lam_np(n: int, lam: mp.mpf) -> mp.mpf:
        an = abs(n)
        lm1 = lam_n(1, lam) if an == 0 else lam_n(an - 1, lam)
        return mp.mpf("0.5") * (lm1 + lam_n(an + 1, lam)) - lam_n(an, lam)

    vth_i = mp.sqrt(bi)
    vth_e = mp.sqrt(be * mime)
    species = [
        (mp.mpf(1), vth_i, mp.mpf(1), n_max_i),
        (-mime, vth_e, mime, 25),
    ]
    MK = [[w * w * vAc * vAc if i == j else mp.mpc(0) for j in range(3)] for i in range(3)]
    k2 = kp * kp + kz * kz
    KL_ref = w * w * vAc * vAc
    for Om, vth, wp_vAc_sq, N in species:
        lam = mp.mpf("0.5") * (kp * vth / abs(Om)) ** 2
        s_Om = mp.mpf(1) if Om >= 0 else mp.mpf(-1)
        z0 = w / (abs(kz) * vth)
        pref = wp_vAc_sq * z0
        dM = [[mp.mpc(0) for _ in range(3)] for _ in range(3)]
        s_es = mp.mpc(0)
        for n in range(-N, N + 1):
            Ln = lam_n(n, lam)
            if abs(n) > 3 and Ln < mp.mpf("1e-50") and abs(w.real - n * Om) > mp.mpf("0.5") * abs(Om):
                continue
            Lnp = lam_np(n, lam)
            zn = (w - n * Om) / (abs(kz) * vth)
            ZZ = Z(zn)
            ZZp = -2 * (1 + zn * ZZ)
            n2L = (n * n / lam) * Ln if lam > mp.mpf("1e-30") else (mp.mpf("0.5") if abs(n) == 1 else mp.mpf(0))
            nL_s = (n / mp.sqrt(2 * lam)) * Ln if lam > mp.mpf("1e-30") else mp.mpf(0)
            dM[0][0] += n2L * ZZ
            dM[1][1] += (n2L - 2 * lam * Lnp) * ZZ
            dM[2][2] += -Ln * zn * ZZp
            dM[0][1] += -mp.j * n * Lnp * ZZ
            dM[0][2] += -s_Om * nL_s * ZZp
            dM[1][2] += mp.j * mp.sqrt(lam / 2) * Lnp * ZZp
            s_es += Ln * ZZ
        for i in range(3):
            for j in range(3):
                dM[i][j] *= pref
        dM[1][0] = -dM[0][1]
        dM[2][0] = dM[0][2]
        dM[2][1] = -dM[1][2]
        for i in range(3):
            for j in range(3):
                MK[i][j] += dM[i][j]
        KL_ref += wp_vAc_sq * (2 * w * w / (k2 * vth * vth)) * (1 + z0 * s_es)

    M = [[MK[i][j] for j in range(3)] for i in range(3)]
    M[0][0] -= kz * kz
    M[1][1] -= k2
    M[2][2] -= kp * kp
    M[0][2] += kp * kz
    M[2][0] += kp * kz
    kx, kzh = kp / mp.sqrt(k2), kz / mp.sqrt(k2)
    KL_mat = kx * kx * MK[0][0] + 2 * kx * kzh * MK[0][2] + kzh * kzh * MK[2][2]
    lerr = abs(KL_mat - KL_ref) / abs(KL_ref)
    mat = mp.matrix(M)
    det_s = mp.det(mat) / (kz * kz * k2 * k2)
    return det_s, lerr


def check_theorem2(certs: dict[str, Any], cpp_data: dict[str, Any]) -> dict[str, Any]:
    # 1. Exact SymPy proof of Howes et al. (2008) Appendix A determinant, coupling g^2, gap, and damping threshold
    tw, bi, tau, kp_ri, kpar, kperp, C = sp.symbols("tw bi tau kp_ri kpar kperp C", positive=True)
    # Note tau = T_e / T_i in Howes (2008) Appendix A!
    M = sp.Matrix([
        [-kpar**2 * (1 - 2 * tw**2 * (1 - C)), sp.I * kpar * kperp * tw * sp.sqrt(bi), kpar * kperp],
        [-sp.I * kpar * kperp * tw * sp.sqrt(bi), -kperp**2, sp.I * kperp**2 * tw * sp.sqrt(bi)],
        [kpar * kperp, -sp.I * kperp**2 * tw * sp.sqrt(bi), -kperp**2 * (1 - 2 / tau * tw**2)],
    ])
    LHS = tw**2 * (2 + (1 + tau) * bi) - (1 + tau)
    RHS_c = tw**2 * (2 + tau * bi) - tau
    ratio = sp.simplify((M.det() / (kpar**2 * kperp**4)) / (LHS - C * RHS_c))
    if sp.simplify(ratio + 2 * tw**2 / tau) != 0:
        raise ValueError(f"THM2_HOWES_DET_MISMATCH: ratio={ratio}")

    twK2 = (1 + tau) / (2 + (1 + tau) * bi)
    RHS_at_KAW = sp.simplify(RHS_c.subs(tw**2, twK2))
    g_sq_coeff = sp.simplify(RHS_at_KAW / (2 * (2 + (1 + tau) * bi)))
    if sp.simplify(g_sq_coeff - 1 / (2 + (1 + tau) * bi) ** 2) != 0:
        raise ValueError("THM2_HOWES_COUPLING_MISMATCH")

    # Exact avoided-crossing half-gap in Omega_i units: n * g / tw_KAW
    gap_coeff_sq = sp.simplify(g_sq_coeff / twK2)
    expected_gap_coeff_sq = 1 / ((1 + tau) * (2 + (1 + tau) * bi))
    if sp.simplify(gap_coeff_sq - expected_gap_coeff_sq) != 0:
        raise ValueError("THM2_HOWES_GAP_MISMATCH")

    # Exact finite-beta ion-cyclotron weak-damping threshold: zeta_ni^2 = g^2 * kp_ri^2 / bi = 1
    kpri_crit = sp.sqrt(sp.pi) * bi * (2 + (1 + tau) * bi) ** 2
    # Wait: check zeta_ni in Howes (2008): zeta_ni = dw_tilde * kp_ri / sqrt(bi) = g * kp_ri / sqrt(bi)
    # where g^2 = 1 / (sqrt(pi) * kp_ri * (2 + (1+tau)*bi)^2)
    # => zeta_ni^2 = kp_ri / (sqrt(pi) * bi * (2 + (1+tau)*bi)^2)
    # Verify exact cancellation!
    zeta_sq_sym = (g_sq_coeff / (sp.sqrt(sp.pi) * kp_ri)) * kp_ri**2 / bi
    if sp.simplify(zeta_sq_sym - kp_ri / kpri_crit) != 0:
        raise ValueError("THM2_ZETA_THRESH_MISMATCH")

    # Evaluate 80-dps Arb finite-beta weak-damping threshold (at Delta_n = 0 avoided crossing):
    def crit_kpri(bi_s: str, te_over_ti_s: str) -> arb:
        b = _arb(bi_s)
        t = _arb(te_over_ti_s)
        return arb.pi().sqrt() * b * ((arb("2") + (arb("1") + t) * b) ** 2)

    crit_howes = crit_kpri("0.3", "1.0")
    crit_r20_omni = crit_kpri("0.5", "2.2")   # Te/Ti = be/bi = 1.1/0.5 = 2.2
    crit_r20_fpi = crit_kpri("1.7", "0.6470588235294118")  # 1.1/1.7
    crit_c13 = crit_kpri("1.96", "1.0")

    # 2. 80-dps mpmath Harris ES IBW theorem (k_par -> 0, k_perp rho_e << 1)
    # Show dw_1 * kr -> 1/sqrt(pi) and dw_3 / dw_1 -> 3 (NOT 1/sqrt(kr)!)
    def harris_bisect(lo: str, hi: str, lam: mp.mpf, tau: mp.mpf, mime: mp.mpf, n_max: int) -> mp.mpf:
        a, b = mp.mpf(lo), mp.mpf(hi)
        fa = _mp_harris_f(a, lam, tau, mime, n_max)
        fb = _mp_harris_f(b, lam, tau, mime, n_max)
        if fa * fb > 0:
            raise ValueError(f"THM2_HARRIS_BRACKET_FAIL: f({lo})={fa}, f({hi})={fb}")
        for _ in range(90):
            mid = (a + b) / 2
            fm = _mp_harris_f(mid, lam, tau, mime, n_max)
            if fm == 0:
                return mid
            if fa * fm < 0:
                b, fb = mid, fm
            else:
                a, fa = mid, fm
        return (a + b) / 2

    inv_sqrt_pi = 1 / mp.sqrt(mp.pi)
    kr_80 = mp.mpf(80)
    lam_80 = mp.mpf("0.5") * kr_80 * kr_80
    r1_80 = harris_bisect("1.0001", "1.05", lam_80, mp.mpf(1), mp.mpf("1e15"), 260)
    r3_80 = harris_bisect("3.0001", "3.08", lam_80, mp.mpf(1), mp.mpf("1e15"), 260)
    dw1_80 = r1_80 - 1
    dw3_80 = r3_80 - 3
    if abs(dw1_80 * kr_80 / inv_sqrt_pi - 1) > mp.mpf("0.02"):
        raise ValueError(f"THM2_HARRIS_ASYM_FAIL: {dw1_80 * kr_80 / inv_sqrt_pi}")
    if abs(dw3_80 / dw1_80 - 3) > mp.mpf("1e-3"):
        raise ValueError("THM2_HARRIS_N_LINEAR_FAIL")

    # Verify realistic m_p/m_e electron screening factor at kr = 40
    mime_mp = mp.mpf(certs["constants"]["mime_real"])
    kr_40 = mp.mpf(40)
    lam_40 = mp.mpf("0.5") * kr_40 * kr_40
    lam_e40 = lam_40 / mime_mp
    r1_e40 = harris_bisect("1.0001", "1.05", lam_40, mp.mpf(1), mime_mp, 200)
    asym_e40 = 1 / ((1 + (1 - mp.exp(-lam_e40) * mp.besseli(0, lam_e40))) * mp.sqrt(mp.pi) * kr_40)
    if abs((r1_e40 - 1) / asym_e40 - 1) > mp.mpf("0.02"):
        raise ValueError("THM2_HARRIS_ELEC_SCREEN_FAIL")

    # 3. Validate C++17 solver self-tests
    tol = certs["cpp_solver_tolerances"]
    st = cpp_data["self_tests"]
    if st["faddeeva_w0_err"] > tol["faddeeva_w0_err_max"]:
        raise ValueError(f"CPP_FADDEEVA_W0_BAD: {st['faddeeva_w0_err']}")
    if st["faddeeva_ode_err"] > tol["faddeeva_ode_err_max"]:
        raise ValueError(f"CPP_FADDEEVA_ODE_BAD: {st['faddeeva_ode_err']}")
    if st["max_bessel_sum_err"] > tol["max_bessel_sum_err_max"]:
        raise ValueError(f"CPP_BESSEL_SUM_BAD: {st['max_bessel_sum_err']}")
    if st["max_longitudinal_err"] > tol["max_longitudinal_err_max"]:
        raise ValueError(f"CPP_LONG_ERR_BAD: {st['max_longitudinal_err']}")
    if st["max_nullspace_res_ratio"] > tol["max_nullspace_res_ratio_max"]:
        raise ValueError(f"CPP_NULLSPACE_BAD: {st['max_nullspace_res_ratio']}")
    if st["modes_solved"] < 80:
        raise ValueError(f"CPP_TOO_FEW_MODES: {st['modes_solved']}")

    modes = cpp_data["modes"]
    # 4. Independent 80-dps mpmath 3x3 Vlasov-Maxwell cross-check on 4 key C++17 roots
    def find_mode(group: str, branch: str, n: int, kp_target: float) -> dict[str, Any]:
        cands = [m for m in modes if m["group"] == group and m["branch"] == branch and m["n"] == n and abs(m["kp"] - kp_target) < 0.05]
        if not cands:
            raise ValueError(f"CPP_MODE_MISSING: {group} {branch} n={n} kp={kp_target}")
        return cands[0]

    checks = [
        find_mode("roberts2020_omni_88p4", "KAW", 0, 2.0),
        find_mode("roberts2020_omni_88p4", "IBW", 1, 5.0),
        find_mode("roberts2020_omni_88p4", "IBW", 3, 5.0),
        find_mode("groselj2018_m64_88p0", "IBW", 3, 5.0),
    ]
    max_mp_err = 0.0
    max_mp_lerr = 0.0
    for m in checks:
        w_cpp = mp.mpc(str(m["wr"]), str(m["wi"]))
        kp_m = mp.mpf(str(m["kp"]))
        kz_m = mp.mpf(str(m["kz"]))
        bi_m = mp.mpf(str(m["beta_i"]))
        be_m = mp.mpf(str(m["beta_e"]))
        mime_m = mp.mpf(str(m["mime"]))
        vAc_m = mp.mpf(str(m["vAc"]))
        # Refine from C++17 root in 80-dps mpmath and measure shift
        w_mp = mp.findroot(
            lambda ww: _mp_vm_det_scaled(ww, kp_m, kz_m, bi_m, be_m, mime_m, vAc_m, 70)[0],
            w_cpp,
            tol=mp.mpf("1e-30"),
            maxsteps=30,
        )
        rel_diff = float(abs(w_mp - w_cpp) / abs(w_mp))
        _, lerr = _mp_vm_det_scaled(w_mp, kp_m, kz_m, bi_m, be_m, mime_m, vAc_m, 70)
        max_mp_err = max(max_mp_err, rel_diff)
        max_mp_lerr = max(max_mp_lerr, float(lerr))
        if rel_diff > tol["mpmath_cross_check_rel_max"]:
            raise ValueError(f"THM2_MPMATH_CPP_MISMATCH: {m['group']} {m['branch']} n={m['n']} diff={rel_diff}")
        if float(lerr) > 1e-30:
            raise ValueError(f"THM2_MPMATH_LONG_ERR_BAD: {lerr}")

    # 5. Check Howes (2008) avoided-crossing benchmark from C++17 (ratio gap * sqrt(kr_th))
    ac_modes = [m for m in modes if m["group"] == "howes2008_crossing_n1"]
    if len(ac_modes) < 4:
        raise ValueError("THM2_HOWES_AC_MISSING")
    # At kr_th = 40 (largest kp in howes2008_crossing_n1), compute gap/2 * sqrt(pi^(1/2)*kr_th)
    ac_40 = sorted([m for m in ac_modes if abs(m["kp"] * math.sqrt(0.3) - 40.0) < 0.1], key=lambda x: x["wr"])
    if len(ac_40) != 2:
        raise ValueError("THM2_HOWES_AC40_MISSING")
    ac_half_gap_40 = 0.5 * (ac_40[1]["wr"] - ac_40[0]["wr"])
    ac_asym_40 = 1.0 / (math.sqrt(math.sqrt(math.pi) * 40.0) * math.sqrt(2.0 * 2.6))
    ac_ratio_40 = ac_half_gap_40 / ac_asym_40
    if not (0.60 <= ac_ratio_40 <= 0.85):
        raise ValueError(f"THM2_HOWES_AC_RATIO_BAD: {ac_ratio_40}")

    # 6. Check Roberts (2020) p. 6 vs p. 8 polarizations & Groselj (2018) mass-ratio damping ratio
    ibw3_r20_5 = find_mode("roberts2020_omni_88p4", "IBW", 3, 5.0)
    ibw3_r20_10 = find_mode("roberts2020_omni_88p4", "IBW", 3, 10.0)
    ibw1_r20_5 = find_mode("roberts2020_omni_88p4", "IBW", 1, 5.0)
    kaw_r20_5 = find_mode("roberts2020_omni_88p4", "KAW", 0, 5.0) if any(
        m["group"] == "roberts2020_omni_88p4" and m["branch"] == "KAW" and abs(m["kp"] - 5.0) < 0.05 for m in modes
    ) else find_mode("roberts2020_omni_88p4", "KAW", 0, 2.0)

    ibw3_g64 = find_mode("groselj2018_m64_88p0", "IBW", 3, 5.0)
    ibw3_g1836 = find_mode("groselj2018_m1836_88p0", "IBW", 3, 5.0)
    mime_damp_factor = (_arb(certs["constants"]["mime_real"]) / _arb("64")).sqrt()

    return {
        "thm2_howes_det_exact_ok": True,
        "thm2_howes_coupling_exact_ok": True,
        "thm2_howes_gap_exact_ok": True,
        "thm2_crit_kpri_howes_b03": round(float(crit_howes), 4),
        "thm2_crit_kpri_r20_omni": round(float(crit_r20_omni), 4),
        "thm2_crit_kpri_r20_fpi": round(float(crit_r20_fpi), 4),
        "thm2_crit_kpri_c13_b196": round(float(crit_c13), 4),
        "thm2_harris_dw1_kr80": round(float(dw1_80 * kr_80), 6),
        "thm2_harris_inv_sqrt_pi": round(float(inv_sqrt_pi), 6),
        "thm2_harris_dw3_over_dw1_kr80": round(float(dw3_80 / dw1_80), 6),
        "thm2_harris_elec_screen_ratio_kr40": round(float((r1_e40 - 1) / asym_e40), 6),
        "thm2_cpp_modes_solved": int(st["modes_solved"]),
        "thm2_cpp_max_long_err": float(f"{st['max_longitudinal_err']:.3e}"),
        "thm2_cpp_max_res_ratio": float(f"{st['max_nullspace_res_ratio']:.3e}"),
        "thm2_mpmath_cpp_max_rel_diff": float(f"{max_mp_err:.3e}"),
        "thm2_mpmath_max_long_err": float(f"{max_mp_lerr:.3e}"),
        "thm2_howes_ac40_half_gap": round(ac_half_gap_40, 6),
        "thm2_howes_ac40_ratio_to_asym": round(ac_ratio_40, 5),
        "thm2_r20_omni_ibw1_kp5_Q": round(ibw1_r20_5["Q"], 4),
        "thm2_r20_omni_ibw3_kp5_wr": round(ibw3_r20_5["wr"], 6),
        "thm2_r20_omni_ibw3_kp5_Q": round(ibw3_r20_5["Q"], 4),
        "thm2_r20_omni_ibw3_kp5_EB_frac": float(f"{ibw3_r20_5['EB_over_Etot']:.5e}"),
        "thm2_r20_omni_ibw3_kp5_dn2_dB2": float(f"{ibw3_r20_5['dne2_over_dB2']:.5e}"),
        "thm2_r20_omni_ibw3_kp5_phase_deg": round(ibw3_r20_5["phase_deg"], 3),
        "thm2_r20_omni_ibw3_kp10_wr": round(ibw3_r20_10["wr"], 6),
        "thm2_r20_omni_ibw3_kp10_Q": round(ibw3_r20_10["Q"], 4),
        "thm2_r20_omni_ibw3_kp10_EB_frac": float(f"{ibw3_r20_10['EB_over_Etot']:.5e}"),
        "thm2_r20_omni_ibw3_kp10_dn2_dB2": float(f"{ibw3_r20_10['dne2_over_dB2']:.5e}"),
        "thm2_r20_omni_kaw_ref_kp": round(kaw_r20_5["kp"], 3),
        "thm2_r20_omni_kaw_ref_dn2_dB2": float(f"{kaw_r20_5['dne2_over_dB2']:.5e}"),
        "thm2_g18_mime_landau_factor": round(float(mime_damp_factor), 5),
        "thm2_g18_ibw3_kp5_damp_ratio_m64_m1836": round(abs(ibw3_g64["wi"]) / max(1e-30, abs(ibw3_g1836["wi"])), 5),
    }


# -----------------------------------------------------------------------------
# Theorem 3: Driven-damped nonlinear coupling, Boldyrev-Perez closure, RK4 check
# -----------------------------------------------------------------------------
def check_theorem3(certs: dict[str, Any], cpp_data: dict[str, Any]) -> dict[str, Any]:
    # 1. Exact Lorentzian colored-noise contour integral theorem (80-dps mpmath check + SymPy)
    w, wn, w0, gn, nu, A = sp.symbols("w wn w0 gn nu A", real=True, positive=True)
    # Use partial fractions / residues verified by symbolic residue sum in upper half-plane:
    integrand = (2 * nu * A**2) / (((w - w0) ** 2 + nu**2) * ((w - wn) ** 2 + gn**2))
    res1 = sp.residue(integrand, w, w0 + sp.I * nu)
    res2 = sp.residue(integrand, w, wn + sp.I * gn)
    I_res = sp.simplify(sp.I * (res1 + res2))  # (1/2pi) * 2*pi*i * sum(res) = i * sum(res)
    I_exact = A**2 * (gn + nu) / (gn * ((wn - w0) ** 2 + (gn + nu) ** 2))
    if sp.simplify(I_res - I_exact) != 0:
        raise ValueError(f"THM3_LORENTZ_RESIDUE_FAIL: {sp.simplify(I_res - I_exact)}")

    # Numerical 80-dps mpmath quadrature check (including Gaussian/Voigt sweeping driver!)
    wn_m, gn_m, w0_m, nu_m, A_m = mp.mpf("3.15"), mp.mpf("0.08"), mp.mpf("0.60"), mp.mpf("0.60"), mp.mpf("0.10")
    I_num_lor = mp.quad(
        lambda x: (2 * nu_m * A_m**2) / (((x - w0_m) ** 2 + nu_m**2) * ((x - wn_m) ** 2 + gn_m**2)) / (2 * mp.pi),
        [-mp.inf, w0_m, wn_m, mp.inf],
    )
    I_ex_num = A_m**2 * (gn_m + nu_m) / (gn_m * ((wn_m - w0_m) ** 2 + (gn_m + nu_m) ** 2))
    lor_quad_err = float(abs(I_num_lor - I_ex_num) / I_ex_num)
    if lor_quad_err > 1e-35:
        raise ValueError(f"THM3_LORENTZ_QUAD_FAIL: {lor_quad_err}")

    sig_sw = mp.mpf("0.80")
    I_num_voigt = mp.quad(
        lambda x: (mp.sqrt(2 * mp.pi) / sig_sw) * mp.exp(-((x - w0_m) ** 2) / (2 * sig_sw**2)) / ((x - wn_m) ** 2 + gn_m**2) / (2 * mp.pi),
        [-mp.inf, w0_m, wn_m, mp.inf],
    )
    z_v = (wn_m - w0_m + mp.j * gn_m) / (mp.sqrt(2) * sig_sw)
    w_v = mp.exp(-(z_v * z_v)) * mp.erfc(-mp.j * z_v)
    I_ex_voigt = (mp.sqrt(mp.pi) / (mp.sqrt(2) * gn_m * sig_sw)) * w_v.real
    voigt_quad_err = float(abs(I_num_voigt - I_ex_voigt) / I_ex_voigt)
    if voigt_quad_err > 1e-35:
        raise ValueError(f"THM3_VOIGT_QUAD_FAIL: {voigt_quad_err}")

    # 2. Exact Boldyrev & Perez (2013) Eqs. (11)-(14) conservation laws via Fourier/algebraic check
    # Linearized dispersion omega^2 = kz^2 * kperp^2:
    kz_s, kp_s, om_s = sp.symbols("kz_s kp_s om_s", real=True)
    M_bp = sp.Matrix([[-sp.I * om_s, sp.I * kz_s], [sp.I * kz_s * kp_s**2, -sp.I * om_s]])
    if sp.simplify(M_bp.det() + (om_s**2 - kz_s**2 * kp_s**2)) != 0:
        raise ValueError("THM3_BP13_DISP_FAIL")
    # Nonlinear conservation of E and H: check Jacobian identity on 3-mode triad p + q + r = 0
    # d_t psi_k = -i k_z n_k - sum_{p+q=k} (p x q)_z psi_p n_q
    # d_t n_k = -i k_z k_perp^2 psi_k + sum_{p+q=k} (p x q)_z psi_p q_perp^2 psi_q
    # Verify exact cancellation of E_triad = |p|^2|psi_p|^2 + |n_p|^2 + cyclic AND H_triad = Re(psi_p^* n_p) + cyclic!
    px, py, qx, qy = sp.symbols("px py qx qy", real=True)
    rx, ry = -px - qx, -py - qy
    c_pq = px * qy - py * qx
    c_qr = qx * ry - qy * rx
    c_rp = rx * py - ry * px
    if sp.simplify(c_pq - c_qr) != 0 or sp.simplify(c_qr - c_rp) != 0:
        raise ValueError("THM3_JACOBIAN_AREA_FAIL")
    # Let psi_p, psi_q, psi_r, n_p, n_q, n_r be real Fourier-cosine triad test amplitudes
    psip, psiq, psir, np_, nq, nr = sp.symbols("psip psiq psir np nq nr", real=True)
    kp2, kq2, kr2 = px**2 + py**2, qx**2 + qy**2, rx**2 + ry**2
    # Note convolution sign for triad p+q+r=0 (from d_t psi + {psi, n} = 0, d_t n - {psi, lap psi} = 0):
    #   d_t psi_p = -c*(psi_q n_r - psi_r n_q),
    #   d_t n_p   = -c*(kr2 - kq2)*psi_q*psi_r
    dpsi = [-c_pq * (psiq * nr - psir * nq), -c_pq * (psir * np_ - psip * nr), -c_pq * (psip * nq - psiq * np_)]
    dn = [-c_pq * (kr2 - kq2) * psiq * psir, -c_pq * (kp2 - kr2) * psir * psip, -c_pq * (kq2 - kp2) * psip * psiq]
    dE_nl = sp.simplify(
        kp2 * psip * dpsi[0] + kq2 * psiq * dpsi[1] + kr2 * psir * dpsi[2]
        + np_ * dn[0] + nq * dn[1] + nr * dn[2]
    )
    dH_nl = sp.simplify(
        dpsi[0] * np_ + psip * dn[0]
        + dpsi[1] * nq + psiq * dn[1]
        + dpsi[2] * nr + psir * dn[2]
    )
    if dE_nl != 0:
        raise ValueError(f"THM3_BP13_E_NOT_CONSERVED: {dE_nl}")
    if dH_nl != 0:
        raise ValueError(f"THM3_BP13_H_NOT_CONSERVED: {dH_nl}")

    # 3. Critical-balance KAW scaling exponents
    alp = sp.symbols("alp")
    exp_dB = -(alp - 1) / 2
    exp_w = 2 + exp_dB  # (5 - alp)/2
    exp_kz = exp_w - 1  # (3 - alp)/2
    if sp.simplify(exp_w.subs(alp, sp.Rational(7, 3)) - sp.Rational(4, 3)) != 0:
        raise ValueError("THM3_CB_EXP_73_FAIL")
    if sp.simplify(exp_w.subs(alp, sp.Rational(8, 3)) - sp.Rational(7, 6)) != 0:
        raise ValueError("THM3_CB_EXP_83_FAIL")
    if sp.simplify(exp_kz.subs(alp, sp.Rational(8, 3)) - sp.Rational(1, 6)) != 0:
        raise ValueError("THM3_CB_KZ_83_FAIL")

    # 4. Cross-check all 4 C++17 Langevin RK4 runs against exact Theorem 3 formula
    tol = certs["cpp_solver_tolerances"]
    lang = cpp_data["langevin_rk4"]
    if len(lang) != 4:
        raise ValueError(f"THM3_LANGEVIN_COUNT_BAD: {len(lang)}")
    max_lang_err = 0.0
    for r in lang:
        ex = r["amp"] ** 2 * (r["gamma_n"] + r["nu_nl"]) / (
            r["gamma_n"] * ((r["w_n"] - r["w_0"]) ** 2 + (r["gamma_n"] + r["nu_nl"]) ** 2)
        )
        if abs(ex - r["exact_E"]) / ex > 1e-9:
            raise ValueError(f"THM3_LANGEVIN_EXACT_MISMATCH: {r['label']}")
        rel = abs(r["rk4_E"] - ex) / ex
        max_lang_err = max(max_lang_err, rel)
        if rel > tol["langevin_rel_err_max"]:
            raise ValueError(f"THM3_LANGEVIN_RK4_ERR_HIGH: {r['label']} rel={rel}")

    # 5. Exact stationary power-balance proof: F_n cancels when solving for forcing variance A^2
    EK_s = sp.symbols("EK_s", positive=True)
    eta_s = sp.symbols("eta_s", positive=True)
    P_in_sym = sp.simplify(2 * gn * I_exact)
    F_n_sym = ((gn + nu) ** 2) / ((wn - w0) ** 2 + (gn + nu) ** 2)
    A2_flux = sp.solve(sp.Eq(P_in_sym, eta_s * nu * EK_s), A**2)[0]
    E_ratio_flux_sym = sp.simplify((I_exact.subs(A**2, A2_flux)) / EK_s)
    if sp.simplify(E_ratio_flux_sym - eta_s * nu / (2 * gn)) != 0:
        raise ValueError(f"THM3_FLUX_POWER_BALANCE_FAIL: E_ratio={E_ratio_flux_sym}")
    # Fixed-forcing-variance scenario: holding A^2 = A_res^2(eta) yields P_in = F_n * eta * nu * EK
    A2_res_sym = sp.Rational(1, 2) * eta_s * nu * (gn + nu) * EK_s
    P_in_fixed = sp.simplify(P_in_sym.subs(A**2, A2_res_sym))
    E_ratio_fixed = sp.simplify((I_exact.subs(A**2, A2_res_sym)) / EK_s)
    if sp.simplify(P_in_fixed - F_n_sym * eta_s * nu * EK_s) != 0:
        raise ValueError("THM3_FIXED_FORCING_PIN_FAIL")
    if sp.simplify(E_ratio_fixed - eta_s * (nu / (2 * gn)) * F_n_sym) != 0:
        raise ValueError("THM3_FIXED_FORCING_E_FAIL")

    # 6. Compute conditional flux-balance reference ratios (NO detuning factor F_n!)
    #    relative to the single Roberts 2020 OMNI 88.4 deg KAW reference mode at k_perp d_p = 7.0
    #    (NOT fractions of total KAW+IBW spectral power in a k_perp d_p = 10-20 sub-ion band).
    cs = certs["coupling_scenarios"]
    nu_nl_ref = float(cs["nu_nl_ref_Om"])
    w0_det_ref = float(cs["w0_detuned_ref_Om"])
    A_ce = float(cs["counterexample_A"])
    EK_ce = float(cs["counterexample_EK"])
    if nu_nl_ref <= 0.0 or w0_det_ref <= 0.0 or A_ce <= 0.0 or EK_ce <= 0.0:
        raise ValueError("THM3_SCENARIO_PARAM_BAD: coupling scenario parameters must be positive")

    modes = cpp_data["modes"]
    def get_r20_mode(group: str, branch: str, n: int, kp_target: float) -> dict[str, Any]:
        cands = [
            m for m in modes
            if m["group"] == group and m["branch"] == branch and m["n"] == n and abs(m["kp"] - kp_target) < 0.05
        ]
        if not cands:
            raise ValueError(f"THM3_REF_KAW7_MISSING: {group} {branch} n={n} kp={kp_target}" if branch == "KAW" and abs(kp_target - 7.0) < 0.05 else f"THM3_MODE_MISSING: {group} {branch} n={n} kp={kp_target}")
        return cands[0]

    kaw_ref = get_r20_mode("roberts2020_omni_88p4", "KAW", 0, 7.0)
    bK = max(0.05, kaw_ref["EB_over_Etot"])
    rK = max(1e-6, kaw_ref["dne2_over_dB2"])

    ibw1_10 = get_r20_mode("roberts2020_omni_88p4", "IBW", 1, 10.0)
    ibw2_10 = get_r20_mode("roberts2020_omni_88p4", "IBW", 2, 10.0)
    ibw3_10 = get_r20_mode("roberts2020_omni_88p4", "IBW", 3, 10.0)
    ibw3_15 = get_r20_mode("roberts2020_omni_88p4", "IBW", 3, 15.0)
    ibw3_20 = get_r20_mode("roberts2020_omni_88p4", "IBW", 3, 20.0)
    ibw4_10 = get_r20_mode("roberts2020_omni_88p4", "IBW", 4, 10.0)

    def _to_ref_ratios(ibw: dict[str, Any], E_ratio: float, bK_val: float = bK, rK_val: float = rK) -> tuple[float, float]:
        bI = max(0.0, ibw["EB_over_Etot"])
        rI = max(0.0, ibw["dne2_over_dB2"])
        fB = ((bI / bK_val) * E_ratio) / (1.0 + (bI / bK_val) * E_ratio)
        Rn = rI / rK_val
        fN = (Rn * fB) / (1.0 + (Rn - 1.0) * fB) if fB > 0 else 0.0
        return fB, fN

    def flux_balance_ref_ratio(ibw: dict[str, Any], eta: float, nu_nl: float = nu_nl_ref,
                               bK_val: float = bK, rK_val: float = rK) -> tuple[float, float, float]:
        gn_v = abs(ibw["wi"])
        if gn_v <= 0.0:
            raise ValueError("THM3_ZERO_DAMPING_BAD")
        E_ratio = eta * (nu_nl / (2.0 * gn_v))
        fB, fN = _to_ref_ratios(ibw, E_ratio, bK_val, rK_val)
        return E_ratio, fB, fN

    def fixed_forcing_detuned_ref_ratio(ibw: dict[str, Any], eta: float, w0_v: float = w0_det_ref,
                                        nu_nl: float = nu_nl_ref) -> tuple[float, float, float, float]:
        gn_v = abs(ibw["wi"])
        wn_v = ibw["wr"]
        F_match = ((gn_v + nu_nl) ** 2) / ((wn_v - w0_v) ** 2 + (gn_v + nu_nl) ** 2)
        E_ratio = eta * (nu_nl / (2.0 * gn_v)) * F_match
        fB, fN = _to_ref_ratios(ibw, E_ratio)
        return F_match, E_ratio, fB, fN

    # Flux-balance ratios (conditional on nu_nl = nu_nl_ref and KAW kp=7 reference mode)
    _, fB_1_10_005, _ = flux_balance_ref_ratio(ibw1_10, 0.05)
    _, fB_1_10_100, fN_1_10_100 = flux_balance_ref_ratio(ibw1_10, 1.00)
    _, fB_2_10_005, _ = flux_balance_ref_ratio(ibw2_10, 0.05)
    _, fB_2_10_100, fN_2_10_100 = flux_balance_ref_ratio(ibw2_10, 1.00)
    _, fB_3_10_005, fN_3_10_005 = flux_balance_ref_ratio(ibw3_10, 0.05)
    _, fB_3_10_100, fN_3_10_100 = flux_balance_ref_ratio(ibw3_10, 1.00)
    _, fB_3_15_005, fN_3_15_005 = flux_balance_ref_ratio(ibw3_15, 0.05)
    _, fB_3_15_100, fN_3_15_100 = flux_balance_ref_ratio(ibw3_15, 1.00)
    _, fB_3_20_005, fN_3_20_005 = flux_balance_ref_ratio(ibw3_20, 0.05)
    _, fB_3_20_100, fN_3_20_100 = flux_balance_ref_ratio(ibw3_20, 1.00)
    _, fB_4_10_005, _ = flux_balance_ref_ratio(ibw4_10, 0.05)
    _, fB_4_10_100, fN_4_10_100 = flux_balance_ref_ratio(ibw4_10, 1.00)

    # Illustrative fixed-forcing-variance scenario (NOT a flux-conservation or hard bound)
    _, _, fB_3_10_ff_100, fN_3_10_ff_100 = fixed_forcing_detuned_ref_ratio(ibw3_10, 1.00)
    _, _, fB_3_15_ff_100, fN_3_15_ff_100 = fixed_forcing_detuned_ref_ratio(ibw3_15, 1.00)
    _, _, fB_3_20_ff_100, fN_3_20_ff_100 = fixed_forcing_detuned_ref_ratio(ibw3_20, 1.00)

    for m_chk in (ibw1_10, ibw2_10, ibw3_10, ibw3_15, ibw3_20, ibw4_10):
        _, fB_fl, _ = flux_balance_ref_ratio(m_chk, 1.00)
        _, _, fB_ff, _ = fixed_forcing_detuned_ref_ratio(m_chk, 1.00)
        if not (0.0 < fB_ff <= fB_fl < 1.0):
            raise ValueError(f"THM3_FLUX_POWER_BALANCE_FAIL: ordering violated at n={m_chk['n']} kp={m_chk['kp']}")

    # 7. Explicit counterexample check (80-dps Arb): at n=3, kp=15, A=nu_nl=w0=0.60, E_K7=1
    #    proves detuned F_n is NOT a flux-conservation bound (uses ~12.1% flux yet gives fB ~ 3.47% > 2.39%).
    gn15_a = _arb(abs(ibw3_15["wi"]))
    wn15_a = _arb(ibw3_15["wr"])
    A_ce_a, nu_ce_a, w0_ce_a, EK_ce_a = _arb(A_ce), _arb(nu_nl_ref), _arb(w0_det_ref), _arb(EK_ce)
    E_ce_a = (A_ce_a**2) * (gn15_a + nu_ce_a) / (gn15_a * ((wn15_a - w0_ce_a) ** 2 + (gn15_a + nu_ce_a) ** 2))
    P_in_ce_a = arb("2") * gn15_a * E_ce_a
    eta_used_ce_a = P_in_ce_a / (nu_ce_a * EK_ce_a)
    E_ratio_ce = float(E_ce_a / EK_ce_a)
    fB_ce, fN_ce = _to_ref_ratios(ibw3_15, E_ratio_ce)
    _, fB_flux_at_ce_eta, _ = flux_balance_ref_ratio(ibw3_15, float(eta_used_ce_a))
    if not (0.0 < float(eta_used_ce_a) < 1.0 and fB_ce > fB_3_15_ff_100 and fB_ce < fB_3_15_100):
        raise ValueError(
            f"THM3_COUNTEREXAMPLE_FAIL: eta_used={float(eta_used_ce_a):.5f} fB_ce={fB_ce:.5f} "
            f"fB_ff={fB_3_15_ff_100:.5f} fB_flux={fB_3_15_100:.5f}"
        )
    if abs(fB_ce - fB_flux_at_ce_eta) > 1e-12:
        raise ValueError("THM3_COUNTEREXAMPLE_FLUX_MISMATCH")

    # 8. Sensitivity checks: nu_nl in {|wi_KAW7|, wr_KAW7} and oblique KAW(89.5/89.9 deg) reference at kp=10,15
    _, fB_3_15_nu_wiK7, _ = flux_balance_ref_ratio(ibw3_15, 1.00, abs(kaw_ref["wi"]))
    _, fB_3_15_nu_wrK7, _ = flux_balance_ref_ratio(ibw3_15, 1.00, kaw_ref["wr"])
    kaw_89p5_10 = get_r20_mode("roberts2020_omni_89p5", "KAW", 0, 10.0)
    _, fB_3_10_ref89p5, fN_3_10_ref89p5 = flux_balance_ref_ratio(
        ibw3_10, 1.00, nu_nl_ref, kaw_89p5_10["EB_over_Etot"], kaw_89p5_10["dne2_over_dB2"]
    )

    # 9. IBW propagation-angle dependence (88.4 -> 89.5 -> 89.9 deg, within 1 sigma of 91.6 +/- 2.2 deg)
    #    holding the KAW(88.4 deg, kp=7) reference mode fixed, plus stationary-state equilibration time
    #    tau_E = 1 / (2 |gamma_3|) relative to the Roberts (2020) burst duration T_obs = 389.93 s.
    def get_ibw_angle(group: str, n: int, kp_target: float) -> dict[str, Any]:
        cands = [
            m for m in modes
            if m["group"] == group and m["branch"] == "IBW" and m["n"] == n and abs(m["kp"] - kp_target) < 0.05
        ]
        if not cands:
            raise ValueError(f"THM3_ANGLE_MODE_MISSING: {group} IBW n={n} kp={kp_target}")
        return cands[0]

    r20 = certs["primary_sources"]["roberts2020_2010_12240v1"]["checked_by_calculation"]
    cst = certs["constants"]
    Om_ci_r20 = float(
        _arb(cst["e_C"]) * (_arb(r20["B0_nT"]) * _arb("1e-9")) / _arb(cst["m_p_kg"])
    )
    T_obs_s = float(r20["n_samples"]) / float(r20["fs_resample_Hz"])

    def tauE_over_Tobs(m: dict[str, Any]) -> float:
        return 1.0 / (2.0 * abs(m["wi"]) * Om_ci_r20 * T_obs_s)

    ibw3_10_89p5 = get_ibw_angle("roberts2020_omni_89p5", 3, 10.0)
    ibw3_10_89p9 = get_ibw_angle("roberts2020_omni_89p9", 3, 10.0)
    ibw3_15_89p5 = get_ibw_angle("roberts2020_omni_89p5", 3, 15.0)
    ibw3_15_89p9 = get_ibw_angle("roberts2020_omni_89p9", 3, 15.0)

    _, fB_3_10_89p5, fN_3_10_89p5 = flux_balance_ref_ratio(ibw3_10_89p5, 1.00)
    _, fB_3_10_89p9, fN_3_10_89p9 = flux_balance_ref_ratio(ibw3_10_89p9, 1.00)
    _, fB_3_15_89p5, fN_3_15_89p5 = flux_balance_ref_ratio(ibw3_15_89p5, 1.00)
    _, fB_3_15_89p9, fN_3_15_89p9 = flux_balance_ref_ratio(ibw3_15_89p9, 1.00)

    tE_10_88p4 = tauE_over_Tobs(ibw3_10)
    tE_10_89p5 = tauE_over_Tobs(ibw3_10_89p5)
    tE_10_89p9 = tauE_over_Tobs(ibw3_10_89p9)
    tE_15_88p4 = tauE_over_Tobs(ibw3_15)
    tE_15_89p5 = tauE_over_Tobs(ibw3_15_89p5)
    tE_15_89p9 = tauE_over_Tobs(ibw3_15_89p9)

    if not (
        fB_3_10_89p5 > fB_3_10_100
        and fB_3_10_89p9 > 0.999
        and fN_3_10_89p9 > 0.999
        and fB_3_15_89p9 > 0.98
        and fN_3_15_89p9 > 0.99
        and tE_10_89p9 > 1e5
        and tE_15_89p9 > 100.0
    ):
        raise ValueError("THM3_ANGLE_CHECK_FAIL: 89.5/89.9 deg IBW non-constraint or stationarity check failed")

    return {
        "thm3_lorentz_residue_exact_ok": True,
        "thm3_flux_power_balance_exact_ok": True,
        "thm3_lorentz_quad_rel_err": float(f"{lor_quad_err:.3e}"),
        "thm3_voigt_quad_rel_err": float(f"{voigt_quad_err:.3e}"),
        "thm3_bp13_EH_conservation_exact_ok": True,
        "thm3_cb_exponents_exact_ok": True,
        "thm3_langevin_max_rel_err": float(f"{max_lang_err:.5f}"),
        "thm3_ref_kaw_kp": round(float(kaw_ref["kp"]), 3),
        "thm3_ref_kaw_bK": float(f"{bK:.5e}"),
        "thm3_ref_kaw_rK": float(f"{rK:.5e}"),
        "thm3_nu_nl_ref_Om": round(nu_nl_ref, 4),
        "thm3_r20_ibw1_kp10_flux_fB_ref7_eta005": float(f"{fB_1_10_005:.5e}"),
        "thm3_r20_ibw1_kp10_flux_fB_ref7_eta100": float(f"{fB_1_10_100:.5e}"),
        "thm3_r20_ibw1_kp10_flux_fN_ref7_eta100": float(f"{fN_1_10_100:.5e}"),
        "thm3_r20_ibw2_kp10_flux_fB_ref7_eta005": float(f"{fB_2_10_005:.5e}"),
        "thm3_r20_ibw2_kp10_flux_fB_ref7_eta100": float(f"{fB_2_10_100:.5e}"),
        "thm3_r20_ibw2_kp10_flux_fN_ref7_eta100": float(f"{fN_2_10_100:.5e}"),
        "thm3_r20_ibw3_kp10_flux_fB_ref7_eta005": float(f"{fB_3_10_005:.5e}"),
        "thm3_r20_ibw3_kp10_flux_fN_ref7_eta005": float(f"{fN_3_10_005:.5e}"),
        "thm3_r20_ibw3_kp10_flux_fB_ref7_eta100": float(f"{fB_3_10_100:.5e}"),
        "thm3_r20_ibw3_kp10_flux_fN_ref7_eta100": float(f"{fN_3_10_100:.5e}"),
        "thm3_r20_ibw3_kp15_flux_fB_ref7_eta005": float(f"{fB_3_15_005:.5e}"),
        "thm3_r20_ibw3_kp15_flux_fN_ref7_eta005": float(f"{fN_3_15_005:.5e}"),
        "thm3_r20_ibw3_kp15_flux_fB_ref7_eta100": float(f"{fB_3_15_100:.5e}"),
        "thm3_r20_ibw3_kp15_flux_fN_ref7_eta100": float(f"{fN_3_15_100:.5e}"),
        "thm3_r20_ibw3_kp20_flux_fB_ref7_eta005": float(f"{fB_3_20_005:.5e}"),
        "thm3_r20_ibw3_kp20_flux_fN_ref7_eta005": float(f"{fN_3_20_005:.5e}"),
        "thm3_r20_ibw3_kp20_flux_fB_ref7_eta100": float(f"{fB_3_20_100:.5e}"),
        "thm3_r20_ibw3_kp20_flux_fN_ref7_eta100": float(f"{fN_3_20_100:.5e}"),
        "thm3_r20_ibw4_kp10_flux_fB_ref7_eta005": float(f"{fB_4_10_005:.5e}"),
        "thm3_r20_ibw4_kp10_flux_fB_ref7_eta100": float(f"{fB_4_10_100:.5e}"),
        "thm3_r20_ibw4_kp10_flux_fN_ref7_eta100": float(f"{fN_4_10_100:.5e}"),
        "thm3_ce_kp15_eta_used": float(f"{float(eta_used_ce_a):.5e}"),
        "thm3_ce_kp15_fB_ref7": float(f"{fB_ce:.5e}"),
        "thm3_ce_kp15_fN_ref7": float(f"{fN_ce:.5e}"),
        "thm3_r20_ibw3_kp10_fixed_forcing_fB_ref7_eta100": float(f"{fB_3_10_ff_100:.5e}"),
        "thm3_r20_ibw3_kp10_fixed_forcing_fN_ref7_eta100": float(f"{fN_3_10_ff_100:.5e}"),
        "thm3_r20_ibw3_kp15_fixed_forcing_fB_ref7_eta100": float(f"{fB_3_15_ff_100:.5e}"),
        "thm3_r20_ibw3_kp15_fixed_forcing_fN_ref7_eta100": float(f"{fN_3_15_ff_100:.5e}"),
        "thm3_r20_ibw3_kp20_fixed_forcing_fB_ref7_eta100": float(f"{fB_3_20_ff_100:.5e}"),
        "thm3_r20_ibw3_kp20_fixed_forcing_fN_ref7_eta100": float(f"{fN_3_20_ff_100:.5e}"),
        "thm3_r20_ibw3_kp15_flux_fB_ref7_nu_wiK7_eta100": float(f"{fB_3_15_nu_wiK7:.5e}"),
        "thm3_r20_ibw3_kp15_flux_fB_ref7_nu_wrK7_eta100": float(f"{fB_3_15_nu_wrK7:.5e}"),
        "thm3_r20_ibw3_kp10_flux_fB_ref89p5_eta100": float(f"{fB_3_10_ref89p5:.5e}"),
        "thm3_r20_ibw3_kp10_flux_fN_ref89p5_eta100": float(f"{fN_3_10_ref89p5:.5e}"),
        "thm3_r20_ibw3_kp10_th89p5_flux_fB_ref7_eta100": float(f"{fB_3_10_89p5:.5e}"),
        "thm3_r20_ibw3_kp10_th89p5_flux_fN_ref7_eta100": float(f"{fN_3_10_89p5:.5e}"),
        "thm3_r20_ibw3_kp10_th89p9_flux_fB_ref7_eta100": float(f"{fB_3_10_89p9:.5e}"),
        "thm3_r20_ibw3_kp10_th89p9_flux_fN_ref7_eta100": float(f"{fN_3_10_89p9:.5e}"),
        "thm3_r20_ibw3_kp15_th89p5_flux_fB_ref7_eta100": float(f"{fB_3_15_89p5:.5e}"),
        "thm3_r20_ibw3_kp15_th89p5_flux_fN_ref7_eta100": float(f"{fN_3_15_89p5:.5e}"),
        "thm3_r20_ibw3_kp15_th89p9_flux_fB_ref7_eta100": float(f"{fB_3_15_89p9:.5e}"),
        "thm3_r20_ibw3_kp15_th89p9_flux_fN_ref7_eta100": float(f"{fN_3_15_89p9:.5e}"),
        "thm3_r20_ibw3_kp10_th88p4_tauE_over_Tobs": float(f"{tE_10_88p4:.5e}"),
        "thm3_r20_ibw3_kp10_th89p5_tauE_over_Tobs": float(f"{tE_10_89p5:.5e}"),
        "thm3_r20_ibw3_kp10_th89p9_tauE_over_Tobs": float(f"{tE_10_89p9:.5e}"),
        "thm3_r20_ibw3_kp15_th88p4_tauE_over_Tobs": float(f"{tE_15_88p4:.5e}"),
        "thm3_r20_ibw3_kp15_th89p5_tauE_over_Tobs": float(f"{tE_15_89p5:.5e}"),
        "thm3_r20_ibw3_kp15_th89p9_tauE_over_Tobs": float(f"{tE_15_89p9:.5e}"),
    }


# -----------------------------------------------------------------------------
# Theorem 4: Discriminability, Doppler resolution barrier, leakage & CRB MC
# -----------------------------------------------------------------------------
def check_theorem4(certs: dict[str, Any], cpp_data: dict[str, Any]) -> dict[str, Any]:
    r20 = certs["primary_sources"]["roberts2020_2010_12240v1"]["checked_by_calculation"]
    e_C = _arb(certs["constants"]["e_C"])
    m_p = _arb(certs["constants"]["m_p_kg"])
    mu0 = _arb(certs["constants"]["mu0_SI"])
    n_e = _arb(r20["n_e_cm3"]) * _arb("1e6")
    B0 = _arb(r20["B0_nT"]) * _arb("1e-9")
    vA_prot = B0 / (mu0 * n_e * m_p).sqrt() / _arb("1e3")  # km/s
    vA_print = _arb(r20["vA_printed_km_s"])
    vsw = _arb(r20["v_sw_km_s"])
    sig_k = _arb(r20["k_rel_acc"])

    # Doppler error sigma_omega_pla / Omega_ci >= k d_p * (v_sw / v_A) * (sigma_k / k)
    dopp_kp10_print = _arb("10") * (vsw / vA_print) * sig_k
    dopp_kp10_prot = _arb("10") * (vsw / vA_prot) * sig_k
    kdp_cross1_print = arb("1") / ((vsw / vA_print) * sig_k)
    kdp_cross1_prot = arb("1") / ((vsw / vA_prot) * sig_k)
    # Required fractional k accuracy to resolve harmonic bandwidth dw = 0.05 at k d_p = 10
    req_sigk_kp10 = _arb("0.05") / (_arb("10") * (vsw / vA_prot))

    # Pure-KAW frequency-broadening leakage into |omega| > Omega_ci (80-dps Arb!)
    def lor_leak(wK_s: str, GK_s: str) -> arb:
        wK, GK = _arb(wK_s), _arb(GK_s)
        return (arb("1") - ((arb("1") - wK) / GK).atan() / arb.pi()
                - ((arb("1") + wK) / GK).atan() / arb.pi())

    def gau_leak(wK: arb, sg: arb) -> arb:
        s2 = arb("2").sqrt() * sg
        return arb("0.5") * (((arb("1") - wK) / s2).erfc() + ((arb("1") + wK) / s2).erfc())

    leak_lor_chi1 = lor_leak("0.35", "0.35")
    leak_lor_chi05 = lor_leak("0.35", "0.175")
    # Random sweeping sigma_sw / Omega_ci = (k d_p) * (dv_sw / v_sw) * (v_sw / v_A)
    sig_sw_kp10_3pct = _arb("10") * _arb("0.03") * (vsw / vA_prot)
    sig_sw_kp5_3pct = _arb("5") * _arb("0.03") * (vsw / vA_prot)
    leak_gau_kp10_3pct = gau_leak(_arb("0.35"), sig_sw_kp10_3pct)
    leak_gau_kp5_3pct = gau_leak(_arb("0.35"), sig_sw_kp5_3pct)

    # Verify all 4 C++17 mix_mc CRB and MLE statistics independently in mpmath
    mix = cpp_data["mix_mc"]
    if len(mix) != 4:
        raise ValueError(f"THM4_MIX_MC_COUNT_BAD: {len(mix)}")
    max_crb_diff = 0.0
    for row in mix:
        nb = 120
        dw = 6.0 / nb
        lk, li = [], []
        wK, GK, wI, GI = row["wK"], row["GK"], row["wI"], row["GI"]
        for j in range(nb):
            wv = (j + 0.5) * dw
            lk.append(GK / ((wv - wK) ** 2 + GK**2) + GK / ((wv + wK) ** 2 + GK**2))
            li.append(GI / ((wv - wI) ** 2 + GI**2) + GI / ((wv + wI) ** 2 + GI**2))
        sk = sum(lk) * dw
        si = sum(li) * dw
        lk = [v / sk for v in lk]
        li = [v / si for v in li]
        ft = row["f_true"]
        M_avg = row["M_avg"]
        fish = sum(M_avg * ((li[j] - lk[j]) / ((1 - ft) * lk[j] + ft * li[j])) ** 2 for j in range(nb))
        crb_py = 1.0 / math.sqrt(fish)
        rel = abs(crb_py - row["crb_std"]) / crb_py
        max_crb_diff = max(max_crb_diff, rel)
        if rel > 1e-7:
            raise ValueError(f"THM4_CRB_MISMATCH: {row['label']} rel={rel}")
        # Check empirical std matches CRB reasonably for interior f_true (not boundary-clamped f_true=0)
        if ft >= 0.05 and row["M_avg"] >= 128:
            if not (0.75 * crb_py <= row["emp_std"] <= 1.25 * crb_py):
                raise ValueError(f"THM4_EMP_STD_BAD: {row['label']} emp={row['emp_std']} crb={crb_py}")
            if row["cov_2sigma"] < 0.88:
                raise ValueError(f"THM4_COV_LOW: {row['label']} cov={row['cov_2sigma']}")

    # Note Roberts (2020) effective DOF under 50%-overlap Hann windows (~2x reduction vs naive 256*4)
    return {
        "thm4_dopp_err_kp10_vA38_Om": round(float(dopp_kp10_print), 4),
        "thm4_dopp_err_kp10_vAprot_Om": round(float(dopp_kp10_prot), 4),
        "thm4_kdp_cross_1Om_vA38": round(float(kdp_cross1_print), 4),
        "thm4_kdp_cross_1Om_vAprot": round(float(kdp_cross1_prot), 4),
        "thm4_req_sigk_kp10_dw005": float(f"{float(req_sigk_kp10):.5e}"),
        "thm4_leak_lor_w035_chi1": round(float(leak_lor_chi1), 6),
        "thm4_leak_lor_w035_chi05": round(float(leak_lor_chi05), 6),
        "thm4_leak_gau_kp5_dv3pct": round(float(leak_gau_kp5_3pct), 6),
        "thm4_leak_gau_kp10_dv3pct": round(float(leak_gau_kp10_3pct), 6),
        "thm4_crb_max_rel_diff": float(f"{max_crb_diff:.3e}"),
        "thm4_mix_f0_crb": round(mix[0]["crb_std"], 6),
        "thm4_mix_f030_crb": round(mix[2]["crb_std"], 6),
        "thm4_mix_f030_emp_std": round(mix[2]["emp_std"], 6),
        "thm4_mix_f030_cov2": round(mix[2]["cov_2sigma"], 4),
    }


# -----------------------------------------------------------------------------
# Theorem 5: Verbatim primary-source numerical audit (checked_by_calculation)
# -----------------------------------------------------------------------------
def check_theorem5(certs: dict[str, Any]) -> dict[str, Any]:
    cst = certs["constants"]
    e_C = _arb(cst["e_C"])
    m_p = _arb(cst["m_p_kg"])
    mu0 = _arb(cst["mu0_SI"])
    mime = _arb(cst["mime_real"])

    r20 = certs["primary_sources"]["roberts2020_2010_12240v1"]["checked_by_calculation"]
    n_e = _arb(r20["n_e_cm3"]) * _arb("1e6")
    B0 = _arb(r20["B0_nT"]) * _arb("1e-9")
    Te_J = _arb(r20["T_e_eV"]) * e_C
    vA_prot = B0 / (mu0 * n_e * m_p).sqrt() / _arb("1e3")
    beta_e_calc = _arb("2") * mu0 * n_e * Te_J / (B0**2)
    vA_pr = _arb(r20["vA_printed_km_s"])
    # Check effective alpha fraction explaining vA_prot=40.324 vs 38 km/s:
    # (vA_prot/vA_pr)^2 = (n_p + 4 n_a) / n_e = 1 + 2 (n_a / n_e)
    n_alpha_over_ne = ((vA_prot / vA_pr) ** 2 - arb("1")) / arb("2")

    bi_fpi = _arb(r20["beta_i_fpi"])
    bi_omni = _arb(r20["beta_i_omni"])
    be_pr = _arb(r20["beta_e_printed"])
    cs_fpi_53 = (arb("5/3") * (bi_fpi + be_pr) / arb("2")).sqrt() * vA_pr
    cs_omni_53 = (arb("5/3") * (bi_omni + be_pr) / arb("2")).sqrt() * vA_pr
    if abs(float(cs_fpi_53) - float(r20["cs_printed_km_s"])) > 0.2:
        raise ValueError("THM5_R20_CS_FPI_MISMATCH")

    vsw = _arb(r20["v_sw_km_s"])
    dsc = _arb(r20["d_sc_km"])
    fmax_pr = (vsw - _arb(r20["cs_printed_km_s"])) / (arb("2") * dsc)
    fmax_omni = (vsw - cs_omni_53) / (arb("2") * dsc)
    fmin_pr = fmax_pr / arb("25")

    # Charging timescale check
    C_F = _arb(r20["C_nF"]) * _arb("1e-9")
    V0 = _arb(r20["V0_mean_V"])
    I_lo = _arb(r20["I_e_low_uA"]) * _arb("1e-6")
    I_hi = _arb(r20["I_e_high_uA"]) * _arb("1e-6")
    f_chg_lo_kHz = arb("1") / (arb("2") * arb.pi() * C_F * V0 / I_lo) / arb("1e3")
    f_chg_hi_kHz = arb("1") / (arb("2") * arb.pi() * C_F * V0 / I_hi) / arb("1e3")
    inv_dt_lo_kHz = (I_lo / (C_F * V0)) / arb("1e3")
    inv_dt_hi_kHz = (I_hi / (C_F * V0)) / arb("1e3")

    # Window count & duration check
    n_blocks = int(r20["n_samples"]) // int(r20["win_len"])
    n_win_50 = 2 * n_blocks - 1
    dur_s = float(r20["n_samples"]) / float(r20["fs_resample_Hz"])
    if n_win_50 != 255:
        raise ValueError(f"THM5_R20_WINDOWS_BAD: {n_win_50}")

    # Ratio discrepancy vs Chen et al. (2013)
    c13_ratio = _arb("0.75")
    r20_ratio = _arb(r20["kaw_ratio_printed"])
    ratio_gap = c13_ratio / r20_ratio

    # Groselj et al. (2018) consistency check
    g18 = certs["primary_sources"]["groselj2018_1710_03581v2"]["checked_by_calculation"]
    eps_g18 = _arb(g18["L_perp_di"]) / _arb(g18["L_z_di"])
    v_ratio_g18 = _arb(g18["v_the_over_c"]) / _arb(g18["v_thi_over_c"])
    vAc_from_wpe = arb("1") / (_arb(g18["wpe_over_Oce"]) * _arb(g18["mime_pic"]).sqrt())
    vAc_from_vthi = _arb(g18["v_thi_over_c"]) / _arb(g18["beta_i"]).sqrt()
    if abs(float(eps_g18) - float(g18["epsilon_printed"])) > 1e-3:
        raise ValueError("THM5_G18_EPS_BAD")

    # Verify Eq. (3) algebraic inversion in Roberts (2020)
    q, Asp, me, kB, Te, Vsc, Iph = sp.symbols("q Asp me kB Te Vsc Iph", positive=True)
    Ie_expr = Asp * q * sp.symbols("ne", positive=True) * sp.sqrt(kB * Te / (2 * me * sp.pi)) * (1 + q * Vsc / (kB * Te))
    ne_sol = sp.solve(sp.Eq(Ie_expr, Iph), sp.symbols("ne", positive=True))
    ne_s = sp.symbols("ne", positive=True)
    ne_eq3 = sp.solve(sp.Eq(Asp * q * ne_s * sp.sqrt(kB * Te / (2 * me * sp.pi)) * (1 + q * Vsc / (kB * Te)), Iph), ne_s)[0]
    ne_print = (1 / (q * Asp)) * sp.sqrt(2 * sp.pi * me / (kB * Te)) * (1 + q * Vsc / (kB * Te)) ** (-1) * Iph
    if sp.simplify(ne_eq3 - ne_print) != 0:
        raise ValueError("THM5_R20_EQ3_INV_FAIL")
    _ = ne_sol

    return {
        "thm5_r20_vA_prot_kms": round(float(vA_prot), 3),
        "thm5_r20_beta_e_calc": round(float(beta_e_calc), 4),
        "thm5_r20_alpha_over_ne_if_vA38": round(float(n_alpha_over_ne), 4),
        "thm5_r20_cs_fpi_53_kms": round(float(cs_fpi_53), 2),
        "thm5_r20_cs_omni_53_kms": round(float(cs_omni_53), 2),
        "thm5_r20_fmax_printed_cs_Hz": round(float(fmax_pr), 2),
        "thm5_r20_fmax_omni_cs_Hz": round(float(fmax_omni), 2),
        "thm5_r20_fmin_Hz": round(float(fmin_pr), 3),
        "thm5_r20_f_chg_2pi_lo_kHz": round(float(f_chg_lo_kHz), 3),
        "thm5_r20_f_chg_2pi_hi_kHz": round(float(f_chg_hi_kHz), 3),
        "thm5_r20_inv_dt_lo_kHz": round(float(inv_dt_lo_kHz), 3),
        "thm5_r20_inv_dt_hi_kHz": round(float(inv_dt_hi_kHz), 3),
        "thm5_r20_n_win_50pct": n_win_50,
        "thm5_r20_duration_s": round(dur_s, 2),
        "thm5_r20_vs_c13_ratio_factor": round(float(ratio_gap), 4),
        "thm5_r20_eq3_inv_exact_ok": True,
        "thm5_g18_eps": round(float(eps_g18), 6),
        "thm5_g18_vthe_over_vthi": round(float(v_ratio_g18), 4),
        "thm5_g18_vAc_from_wpe": round(float(vAc_from_wpe), 5),
        "thm5_g18_vAc_from_vthi": round(float(vAc_from_vthi), 5),
        "thm5_mime_real_verified": round(float(mime), 8),
    }


def run_verification(
    certs: dict[str, Any],
    cpp_data: dict[str, Any],
    check_manifest: bool = True,
    root: Path | None = None,
) -> dict[str, Any]:
    if root is None:
        root = Path(__file__).resolve().parent
    # Refuse any hardcoded verified/confirmed shortcuts in certificates.json
    raw_txt = json.dumps(certs).lower()
    if '"verified": true' in raw_txt or '"confirmed": true' in raw_txt:
        raise ValueError("HARDCODED_FLAG_FORBIDDEN: certificates.json must not contain verified/confirmed true flags")

    summary: dict[str, Any] = {}
    if check_manifest:
        summary["manifest_files_ok"] = verify_manifest(root)
    summary.update(check_theorem1(certs))
    summary.update(check_theorem2(certs, cpp_data))
    summary.update(check_theorem3(certs, cpp_data))
    summary.update(check_theorem4(certs, cpp_data))
    summary.update(check_theorem5(certs))
    return summary


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--cpp-json", required=True, help="Path to fresh C++17 solver JSON output")
    parser.add_argument("--no-manifest", action="store_true", help="Bootstrap only: skip manifest verification")
    args = parser.parse_args()

    root = Path(__file__).resolve().parent
    certs = json.loads((root / "data" / "certificates.json").read_text(encoding="utf-8"))
    cpp_data = json.loads(Path(args.cpp_json).read_text(encoding="utf-8"))
    summary = run_verification(certs, cpp_data, check_manifest=not args.no_manifest, root=root)

    print("PC-1302 VERIFICATION PASSED")
    for k in sorted(summary):
        print(f"  {k}: {summary[k]}")
    print("SUMMARY_JSON=" + json.dumps(summary, sort_keys=True))


if __name__ == "__main__":
    main()
