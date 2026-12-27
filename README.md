# PC-1302: Amplitude of Ion-Bernstein Fluctuations Excited by Subproton-Scale Kinetic Alfvén Turbulence

This repository presents a **partial result** toward Physics Commons [**PC-1302**](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1302) (*"Amplitude of ion-Bernstein fluctuations excited by subproton-scale kinetic Alfven turbulence"*).

## Scope

- **Not claimed:** A new full-box 3D driven realistic-$m_p/m_e$ kinetic PIC/Vlasov simulation of solar-wind turbulence, or a raw MMS waveform re-analysis. The nonlinear three-wave coupling efficiency $\eta_{\mathrm{coup},n} \in (0, 1]$ from the KAW cascade into IBW harmonic $n$ remains an explicit parameter.
- **Established rigorously here:**
  - **A. Reproductions / independent checks:** Chen et al. (`arXiv:1305.2950v1`) Eqs. (1)–(3) and pp. 2–3 whistler/critical-balance checks; Grošelj et al. (`arXiv:1710.03581v2`) Eq. (2) and PIC parameter checks; Howes et al. (`arXiv:0707.3147v1`) Appendix A Eqs. (A1)–(A26); Boldyrev & Perez (`arXiv:1305.0582v1`) Eqs. (11)–(15); Roberts et al. (`arXiv:2010.12240v1`) Eqs. (1)–(3), (5)–(7).
  - **B. New results:**
    1. **Theorem 1:** Exact two-mode KAW+IBW mixture inversion ($f_B \leftrightarrow f_n$) and exact Eq. (3)/Eq. (7) contamination bias $f_B(c_I - \alpha^2 r_I)$, with 80-dps Arb certificates.
    2. **Theorem 2:** Self-contained C++17 exact 3×3 magnetized Maxwellian Vlasov–Maxwell dispersion, polarization, and Brillouin energy solver (**134 modes**, nullspace residual $\le 1.61\times 10^{-14}$, Bessel sum error $3.33\times 10^{-16}$, Faddeeva $w(0)$ error $2.22\times 10^{-16}$), cross-checked against independent 80-dps `mpmath`; exact unification of far-from-crossing Harris IBW scaling $\propto n/(k_\perp\rho_{i,\mathrm{th}})$ with Howes (2008) Eq. (A23) avoided-crossing gap $\propto n/\sqrt{k_\perp\rho_i}$; exact finite-$\beta_i$ ion-cyclotron weak-damping threshold; quantitative resolution of Roberts et al. (2020) p. 6 vs. p. 8 wording and Grošelj et al. (2018) $m_i/m_e=64$ damping inflation (`4.67×` at $k_\perp d_p = 5$).
    3. **Theorem 3:** Exact SymPy + 80-dps `mpmath` Lorentzian colored-noise (`rel_err = 0.0`) and Gaussian/Voigt (`rel_err = 2.96e-81`) forced-mode theorems, verified by 4 independent C++17 RK4 Langevin simulations (`1.04%–3.01%`); exact Boldyrev–Perez triad $E,H$ conservation; thermodynamic energy-flux upper bounds for Roberts et al. (2020) OMNI $88.4^\circ$ yielding **$f_{B,3} \le 0.64\%\text{–}2.39\%$** (detuned $\omega_0 = \nu_{\mathrm{nl}} = 0.60\,\Omega_{ci}$, hard bound $\eta=1.00$; **$0.032\%\text{–}0.122\%$** at $\eta=0.05$) with density power amplified up to $12.56\times$ at $k_\perp d_p = 20$ ($f_{n,3} \le 7.52\%$).
    4. **Theorem 4:** Doppler-shift harmonic-resolution barrier ($\sigma_{\omega_{\mathrm{pla}}} = 1\,\Omega_{ci}$ crossed at $k d_p = 1.09\text{–}1.15$; **$9.21\,\Omega_{ci}$** at $k d_p = 10$; requires $\sigma_k/k \le 5.76\times 10^{-4}$ to resolve $\delta\omega = 0.05\,\Omega_{ci}$); pure-KAW leakage into $|\omega|>\Omega_{ci}$ (**`23.80%`** Lorentzian $\chi=1$, **`45.87%–70.35%`** Gaussian random sweeping); exact Fisher/CRB verified against 4 C++17 MLE Monte Carlo runs (`crb_diff = 1.24e-11`, 2σ coverage `95.08%–97.50%`); 4-term attribution uncertainty decomposition.
    5. **Theorem 5:** Verbatim primary-source audit separating `checked_by_calculation` from `manual_reading_only` using printed PDF locators (catching Roberts et al. 2020 FPI vs. OMNI $c_s = 58.05$ vs. `43.88 km/s`, `255` vs. `256` windows, `1.26–1.68` vs. `7.90–10.53 kHz` charging scale, `0.13` vs. `0.75` `5.77×` gap, Fig. 2 caption (b)/(c) swap, and p. 6 typo).

## Quickstart (Deterministic Replay)

Requires `g++` (C++17), `python3` (3.13+), `sympy`, `mpmath`, `python-flint`.

```bash
PYTHONDONTWRITEBYTECODE=1 bash verify.sh
python3 -B tamper_test.py
```

`verify.sh` compiles `cpp/vm_ibw_solver.cpp` into a temporary directory (`-std=c++17 -O2 -fno-fast-math -ffp-contract=off -Wall -Wextra -Werror`), checks byte-identity of the regenerated JSON against `data/cpp_output.json`, runs `verify.py` (SymPy + 80-dps Arb/`mpmath` + `manifest.json` SHA-256 verification), and prints the canonical `SUMMARY_JSON` matching `check_output.txt` byte-for-byte. `verify.py` refuses `python3 -O`.

## Repository Layout

- `proof.md` — Complete derivations of Theorems 1–5, numerical tables, and limitations
- `log.md` — Chronological research & self-correction log
- `cpp/vm_ibw_solver.cpp` — Independent C++17 Vlasov–Maxwell, Langevin RK4, and MLE/CRB solver
- `verify.py`, `verify.sh` — Verification suite and clean-temp deterministic runner
- `tamper_test.py` — 20 adversarial tamper tests with exact error assertions (including `python3 -O` refusal)
- `data/certificates.json` — Input parameters and primary-source quoted constants (no hardcoded verified flags)
- `data/cpp_output.json` — Canonical output from `cpp/vm_ibw_solver.cpp`
- `summary.json`, `check_output.txt`, `manifest.json` — Verified outputs and SHA-256 file manifest
- `trace/events.jsonl` — Redacted `pc-trace/1` timestamped research trajectory

## License & Citation

Text and data: **CC BY 4.0**. Code: **Apache-2.0**.  
Author: Xiao Huang, Duke University (`https://orcid.org/0000-0002-8680-7029`, GitHub `xiaohuang-6`).
