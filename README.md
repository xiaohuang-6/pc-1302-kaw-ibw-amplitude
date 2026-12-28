# PC-1302: Amplitude of Ion-Bernstein Fluctuations Excited by Subproton-Scale Kinetic Alfvén Turbulence

This repository presents a **partial result** toward Physics Commons [**PC-1302**](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1302) (*"Amplitude of ion-Bernstein fluctuations excited by subproton-scale kinetic Alfven turbulence"*).

## Scope

- **Not claimed:** A new full-box 3D driven realistic-$m_p/m_e$ kinetic PIC/Vlasov simulation of solar-wind turbulence, or a raw MMS waveform re-analysis. The nonlinear three-wave coupling efficiency $\eta_{\mathrm{coup},n} \in (0, 1]$ from the KAW cascade into IBW harmonic $n$ remains an explicit parameter.
- **Established rigorously here:**
  - **A. Reproductions / independent checks:** Chen et al. (`arXiv:1305.2950v1`) Eqs. (1)–(3) and pp. 2–3 whistler/critical-balance checks; Grošelj et al. (`arXiv:1710.03581v2`) Eq. (2) and PIC parameter checks; Howes et al. (`arXiv:0707.3147v1`) Appendix A Eqs. (A1)–(A26); Boldyrev & Perez (`arXiv:1305.0582v1`) Eqs. (11)–(15); Roberts et al. (`arXiv:2010.12240v1`) Eqs. (1)–(3), (5)–(7).
  - **B. New results:**
    1. **Theorem 1:** Exact two-mode KAW+IBW mixture inversion ($f_B \leftrightarrow f_n$) and exact Eq. (3)/Eq. (7) contamination bias $f_B(c_I - \alpha^2 r_I)$, with 80-dps Arb certificates.
    2. **Theorem 2:** Self-contained C++17 exact 3×3 magnetized Maxwellian Vlasov–Maxwell dispersion, polarization, and Brillouin energy solver (**134 modes**, nullspace residual $\le 1.61\times 10^{-14}$, Bessel sum error $3.33\times 10^{-16}$, Faddeeva $w(0)$ error $2.22\times 10^{-16}$), cross-checked against independent 80-dps `mpmath`; exact unification of far-from-crossing Harris IBW scaling $\propto n/(k_\perp\rho_{i,\mathrm{th}})$ with Howes (2008) Eq. (A23) avoided-crossing gap $\propto n/\sqrt{k_\perp\rho_i}$; exact finite-$\beta_i$ ion-cyclotron weak-damping threshold; quantitative resolution of Roberts et al. (2020) p. 6 vs. p. 8 wording and Grošelj et al. (2018) $m_i/m_e=64$ damping inflation (`4.67×` at $k_\perp d_p = 5$).
    3. **Theorem 3:** Exact SymPy + 80-dps `mpmath` Lorentzian colored-noise (`rel_err = 0.0`) and Gaussian/Voigt (`rel_err = 2.96e-81`) forced-mode theorems, verified by 4 independent C++17 RK4 Langevin simulations (`1.04%–3.01%`); exact Boldyrev–Perez triad $E,H$ conservation; exact SymPy proof that in stationary balance $P_{\mathrm{in},n} = 2|\gamma_n|E_{\mathrm{IBW},n} = \eta_{\mathrm{coup},n}\nu_{\mathrm{nl}}E_{K,7}$ the detuning factor $\mathcal{F}_n$ cancels identically, giving conditional flux-balance upper ratios **strictly at $\theta_{kB} = 88.4^\circ$** (fixed $\nu_{\mathrm{nl}} = 0.60\,\Omega_{ci}$, relative to the single `88.4°` **KAW reference mode at $k_\perp d_p = 7$**, **not** sub-ion-band spectral power fractions) for $n=3$ at $k_\perp d_p = 10, 15, 20$ of **$f_{B,3}^{\mathrm{ref7}} \le 17.7\%,\;22.9\%,\;5.60\%$** and **$f_{n,3}^{\mathrm{ref7}} \le 3.27\%,\;42.7\%,\;42.7\%$** at $\eta=1.00$ (`1.06%`, `1.46%`, `0.296%` and `0.169%`, `3.59%`, `3.59%` at $\eta=0.05$). **Angle dependence (Table 3.3):** these $88.4^\circ$ ratios **do not constrain the IBW level over Roberts et al.'s $91.6^\circ \pm 2.2^\circ$ angular uncertainty** — evaluating the IBW mode itself at $89.5^\circ$ and $89.9^\circ$ (both within $1\sigma$) lifts $f_{B,3}^{\mathrm{ref7}}(\eta=1)$ at $k_\perp d_p = 10$ to **`27.4%` and `100.0%`** ($f_{n,3}^{\mathrm{ref7}}$: `31.0%` and `100.0%`) and at $k_\perp d_p = 15$ to **`17.8%` and `98.6%`** (`9.21%` and `99.2%`), while making the stationary-state assumption invalid at $89.9^\circ$ ($\tau_E = 1/(2|\gamma_3|) \approx 14.3\,\mathrm{h}\text{–}11.1\,\mathrm{yr} = 132\text{–}9.0\times 10^5\,T_{\mathrm{obs}}$). Detuned $\mathcal{F}_n$ values (e.g. `1.12%`, `2.39%`, `0.644%`) are segregated as an illustrative fixed-forcing-variance scenario (not a flux or hard bound), with the explicit $k_\perp d_p = 15$ counterexample ($A=\nu_{\mathrm{nl}}=\omega_0=0.60, E_{K,7}=1 \Rightarrow \eta_{\mathrm{used}}=12.12\%$, $f_{B,3}^{\mathrm{ref7}}=3.472\% > 2.391\%$).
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
- `tamper_test.py` — 24 adversarial tamper tests with exact error assertions (including `python3 -O` and `PYTHONOPTIMIZE=1` refusal, Theorem 3 counterexample, reference KAW mode, and `89.9°` angle-mode checks)
- `data/certificates.json` — Input parameters and primary-source quoted constants (no hardcoded verified flags)
- `data/cpp_output.json` — Canonical output from `cpp/vm_ibw_solver.cpp`
- `summary.json`, `check_output.txt`, `manifest.json` — Verified outputs and SHA-256 file manifest
- `trace/events.jsonl` — Redacted `pc-trace/1` timestamped research trajectory

## License & Citation

Text and data: **CC BY 4.0**. Code: **Apache-2.0**.  
Author: Xiao Huang, Duke University (`https://orcid.org/0000-0002-8680-7029`, GitHub `xiaohuang-6`).
