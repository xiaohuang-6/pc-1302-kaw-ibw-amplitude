# PC-1302 — Analytical, Certified-Numerical, and Kinetic-Dispersion Bounds on Ion-Bernstein Fluctuations Excited by Subproton-Scale Kinetic Alfvén Turbulence

**Status / Scope:** **Partial result** toward Physics Commons **PC-1302** (`PC-001302`). This work does **not** perform a new full-box 3D driven fully kinetic PIC or Vlasov–Maxwell turbulence simulation at realistic mass ratio ($m_p/m_e = 1836.15267343$), nor does it re-analyze raw MMS four-spacecraft burst waveforms. Consequently, the unmeasured nonlinear three-wave coupling efficiency $\eta_{\mathrm{coup},n} \in (0, 1]$ from the critically balanced kinetic Alfvén wave (KAW) cascade into each ion-Bernstein wave (IBW) harmonic $n$ remains an explicit parameter. Within this scope, we establish rigorous exact theorems, 80-digit Arb/`mpmath` certificates, an independent self-contained C++17 3×3 hot-plasma Vlasov–Maxwell dispersion and Langevin/MLE solver (134 solved modes), and a primary-source errata audit separating `checked_by_calculation` from `manual_reading_only`.

---

## A. Reproductions / Independent Checks of Published Results

1. **Chen et al. (`arXiv:1305.2950v1`, *Phys. Rev. Lett.* **110**, 225002 (2013)):** Re-derived Eqs. (1)–(3) (PDF pp. 2–3), verified the p. 2 whistler compressibility bound $\tfrac{1}{2}(k_\parallel d_i)^{-4} = 1/32 = 0.03125$ (printed `<= 0.03`) and damping rate $\gamma/\omega_0 = -2\sqrt{\pi}\beta_i^{-1} x e^{-x^2} = -0.1298545$ at $x=2,\beta_i=1$, and verified the p. 3 critical-balance propagation angles at $k_\perp\rho_i=7.1$, $\delta B/B_0=0.026$, $\beta_i=1.96$ ($k_\parallel\rho_i = 0.1846$ vs. `0.18`; $\theta_{\mathrm{CB}} = 88.5106^\circ$ vs. `88.5°`; $\theta_{\mathrm{whistler,max}} = 74.4184^\circ$ vs. `75°`).
2. **Grošelj et al. (`arXiv:1710.03581v2`, *Phys. Rev. Lett.* **120**, 105101 (2018)):** Re-derived Eq. (2) (PDF p. 3) as the exact $T_i = T_e$ limit of Chen et al. Eqs. (1)–(3), and verified box critical balance $L_\perp/L_z = 0.399953$ vs. `0.4`, $v_{\mathrm{th},e}/v_{\mathrm{th},i} = 8.0645$ vs. $\sqrt{64}=8$, and $v_A/c = 0.04417$ (from $\omega_{pe}/\Omega_{ce}=2.83$) vs. $0.04384$ (from $v_{\mathrm{th},i}/\sqrt{0.5}\,c$).
3. **Howes et al. (`arXiv:0707.3147v1`, *J. Geophys. Res.* **113**, A05103 (2008), Appendix A):** Re-verified Eqs. (A1)–(A26) (PDF pp. X-14 to X-15) symbolically in SymPy from the reduced 3×3 determinant, confirming the exact coupling constant $g^2 = 1/(\sqrt{\pi}\,k_\perp\rho_i[2+(1+T_e/T_i)\beta_i]^2)$ and avoided-crossing relation Eq. (A23).
4. **Boldyrev & Perez (`arXiv:1305.0582v1`, ASP Conf. Ser. 2013):** Re-verified the linearized dispersion Eq. (15) ($\omega = k_z k_\perp$) and exact nonlinear triad conservation of $E$ (Eq. (13)) and $H$ (Eq. (14)).
5. **Roberts et al. (`arXiv:2010.12240v1`, *Phys. Rev. Research* **2**, 043253 (2020)):** Re-verified the algebraic inversion Eq. (3) (PDF p. 3) from Eqs. (1)–(2) (PDF p. 2) and Eqs. (5)–(7) (PDF p. 6) as identical to Chen et al. Eqs. (1)–(3).

---

## B. New Theorems, Quantitative Bounds, and Audits

### Theorem 1: KAW Normalization, Exact Two-Mode Mixture Inversion, and Eq. (3) Contamination Bias

Define the plasma-beta parameter
$$\alpha \equiv \left(\frac{v_s}{v_A}\right)^2\left(1 + \frac{T_i}{T_e}\right) = \frac{\beta_i + \beta_e}{2} = \frac{\beta}{2},$$
with $v_s = \sqrt{T_e/m_i}$ and $\beta_s = 2\mu_0 n_0 T_s/B_0^2$. Under the pressure-balance relation $\delta\tilde{b}_\parallel = -\alpha(\delta n/n_0)$ and the normalization $\delta\tilde{n} = \sqrt{\alpha(1+\alpha)}\,(\delta n/n_0)$ (Chen et al. 2013 Eqs. (1)–(2); Roberts et al. 2020 Eqs. (5)–(6)):

1. **Exact subtraction identity:**
   $$\frac{\alpha}{1+\alpha}\,\delta\tilde{n}^2 = \alpha^2\left(\frac{\delta n}{n_0}\right)^2 = \delta\tilde{b}_\parallel^2 \implies \delta\tilde{b}^2 - \frac{\alpha}{1+\alpha}\,\delta\tilde{n}^2 = \delta\tilde{b}_\perp^2.$$
   Setting $T_i = T_e$ ($\beta = 2\beta_i$, $\alpha = \beta_i$) and imposing equipartition $\delta\tilde{b}_\perp^2 = \delta\tilde{n}^2$ yields $(\beta_i + 2\beta_i^2)(\delta n/n_0)^2 = (\delta B/B_0)^2$, $(\delta n/n_0)^2/(\delta B_\parallel/B_0)^2 = 1/\beta_i^2$, and $|\delta B_\parallel|^2/|\delta B|^2 = \beta_i/(1+2\beta_i)$, identically recovering Grošelj et al. (2018) Eq. (2) (SymPy residual `0`).

2. **Exact incoherent KAW + IBW mixture map (magnetic vs. density power fraction):**
   Let $P_B = P_{B,K} + P_{B,I}$ with IBW magnetic power fraction $f_B \equiv P_{B,I}/P_B \in [0, 1]$. For mode $M \in \{K, I\}$ let $r_M \equiv (|\delta n_e/n_0|^2/|\delta B/B_0|^2)_M$ and $c_M \equiv (|\delta B_\parallel|^2/|\delta B|^2)_M$. With density-amplification factor $R_n \equiv r_I/r_K$:
   $$f_n = \frac{R_n f_B}{1 + (R_n - 1)f_B}, \qquad f_B = \frac{f_n}{R_n - (R_n - 1)f_n}.$$
   The inverse composition satisfies $f_B(f_n(f_B)) - f_B \equiv 0$ identically in SymPy.

3. **Exact bias of Eq. (3) / Eq. (7) under IBW contamination:**
   Applying the KAW-calibrated estimator $\hat{b}_\perp^2/P_B \equiv 1 - \alpha^2[(1-f_B)r_K + f_B r_I]$ when the true transverse fraction is $b_{\perp,\mathrm{true}}^2/P_B = (1-f_B)(1-c_K) + f_B(1-c_I)$ yields (for pressure-balanced KAWs with $c_K = \alpha^2 r_K$):
   $$\frac{\hat{b}_\perp^2 - b_{\perp,\mathrm{true}}^2}{P_B} = f_B\,(c_I - \alpha^2 r_I).$$
   The bias vanishes identically for pure KAW ($f_B = 0$), and otherwise shifts the inferred transverse magnetic energy whenever the IBW branch departs from KAW pressure balance ($c_I \neq \alpha^2 r_I$).

4. **80-dps Arb certificates:** At $x = 2$, $\beta_i = 1$, $\tfrac{1}{2}(k_\parallel d_i)^{-4} = 0.03125$ and $\gamma/\omega_0 = -0.1298545$ (Arb enclosure radius $\le 6.961\times 10^{-82}$). At Chen et al. (2013) Fig. 1 parameters ($k_\perp\rho_i = 7.1$, $\delta B/B_0 = 0.026$, $\beta_i = 1.96$), $k_\parallel\rho_i = 0.1846$, $\theta_{\mathrm{CB}} = 88.5106^\circ$, and $\theta_{\mathrm{whistler,max}} = 74.4184^\circ$.

---

### Theorem 2: Exact 3×3 Vlasov–Maxwell Eigenmodes, Asymptotic Scaling Unification, and Polarizations

We implement from scratch the exact nonrelativistic magnetized Maxwellian 3×3 dispersion matrix $\mathbf{M}(\omega) = \mathbf{k}\mathbf{k} - k^2\mathbf{I} + (\omega^2/c^2)\mathbf{K}(\omega)$ (in units $\Omega_{ci} = d_i = v_A = 1$, $v_{\mathrm{th},s} = \sqrt{2T_s/m_s}$, $\lambda_s = \tfrac{1}{2}k_\perp^2 v_{\mathrm{th},s}^2/\Omega_s^2$) in both:
- an independent **C++17 solver** (`cpp/vm_ibw_solver.cpp`) using an exact contour-residue Weideman ($N=40$) Faddeeva function for $|z|\le 8$ (verified to $2.22\times 10^{-16}$ at $z=0$ and ODE FD error $9.83\times 10^{-10}$), a 24-level Laplace continued fraction for $|z| > 8$, and Miller backward-recurrence scaled modified Bessel functions $\Lambda_n(\lambda) = e^{-\lambda} I_n(\lambda)$ (sum identity error $3.33\times 10^{-16}$);
- an independent **80-dps `mpmath` verifier** inside `verify.py` (with harmonic cutoff `1e-50`).

Across all **134 solved modes**, the maximum nullspace residual ratio is $\|\mathbf{M}\mathbf{E}\|_2/\|\mathbf{M}\|_F \le 1.610\times 10^{-14}$ and the maximum exact longitudinal identity residual $|\hat{\mathbf{k}}\cdot\mathbf{M}_K\cdot\hat{\mathbf{k}} - M_{K,L}|/|M_{K,L}| \le 1.380\times 10^{-9}$. On the 4 cross-checked benchmark roots (Roberts 2020 OMNI KAW $k_\perp d_p = 2$, IBW $n=1,3$ at $k_\perp d_p = 5$, and Grošelj 2018 $m_i/m_e=64$ IBW $n=3$ at $k_\perp d_p = 5$), the independent 80-dps `mpmath` roots match C++17 (checked in `verify.py` at tolerance `1e-7`; see `check_output.txt` for exact `thm2_mpmath_cpp_max_rel_diff` and `thm2_mpmath_max_long_err`).

#### 2.1 Unification of the $1/(k_\perp\rho_i)$ and $1/\sqrt{k_\perp\rho_i}$ IBW Scalings

1. **Far-from-crossing electrostatic Harris IBW limit ($k_\parallel \to 0$, $k_\perp\rho_{i,\mathrm{th}} \gg 1$):**
   From $1 + \tau[1 - \Lambda_0(\lambda_e)] + k_\perp^2\lambda_{Di}^2 - \Lambda_0(\lambda_i) - 2\sum_{m=1}^\infty \frac{\omega^2}{\omega^2 - m^2\Omega_{ci}^2}\Lambda_m(\lambda_i) = 0$ ($\tau = T_i/T_e$) and Hankel's asymptotic $\Lambda_n(\lambda_i) \sim (2\pi\lambda_i)^{-1/2} = (\sqrt{\pi}\,k_\perp\rho_{i,\mathrm{th}})^{-1}$:
   $$\frac{\omega_n(k_\perp) - n\Omega_{ci}}{\Omega_{ci}} \;\sim\; \frac{n}{\bigl[1 + \tau(1 - \Lambda_0(\lambda_e)) + k_\perp^2\lambda_{Di}^2\bigr]\sqrt{\pi}\,k_\perp\rho_{i,\mathrm{th}}}.$$
   Crucially, for $1/\rho_i \ll k_\perp \ll 1/\rho_e$ we have $1 - \Lambda_0(\lambda_e) \to 0$, so the denominator is **`1` (not $1+\tau$)**. At 80 dps (`mpmath` bracketed bisection) for $k_\perp\rho_{i,\mathrm{th}} = 80$, $\tau=1$, $k_\perp\rho_e \ll 1$: $(\omega_1 - \Omega_{ci}) k_\perp\rho_{i,\mathrm{th}} = 0.568215$ vs. $1/\sqrt{\pi} = 0.564190$ (`+0.71%`), and $(\omega_3-\Omega_{ci}\cdot 3)/(\omega_1-\Omega_{ci}) = 2.99982$ (exact $n$-linearity). With realistic $m_p/m_e = 1836.15267343$ at $k_\perp\rho_{i,\mathrm{th}} = 40$, electron screening matches the exact factor $1 + \tau(1-\Lambda_0(\lambda_e))$ to within `2%` (`thm2_harris_elec_screen_ratio_kr40` in `check_output.txt`).

2. **At the KAW–IBW avoided crossing ($\omega_{\mathrm{KAW}} \simeq n\Omega_{ci}$, Howes et al. 2008 Eqs. (A17)–(A26)):**
   From SymPy verification of Eqs. (A9)–(A17) with $\tau_H = T_e/T_i$, $\det(\mathbf{D})/(k_\parallel^2 k_\perp^4) = -(2\tilde{\omega}^2/\tau_H)[\mathrm{LHS} - C\cdot\mathrm{RHS}]$ identically, giving coupling $g^2 = 1/(\sqrt{\pi}\,k_\perp\rho_i [2+(1+\tau_H)\beta_i]^2)$. At exact crossing ($\Delta_n = 0$), the physical half-gap scales as:
   $$\frac{|\delta\omega_{\mathrm{gap},n}|}{\Omega_{ci}} = \frac{n}{\pi^{1/4}\sqrt{k_\perp\rho_i}\,\sqrt{(1+\tau_H)[2+(1+\tau_H)\beta_i]}},$$
   reconciling Chen et al. (2013) p. 4's $\omega - \Omega_i \sim \Omega_i/\sqrt{k_\perp\rho_i}$ as the **mode-conversion gap at crossing**, rather than the far-from-crossing Harris bandwidth $\propto n/(k_\perp\rho_i)$. Direct 3×3 Vlasov–Maxwell roots in `howes2008_crossing_n1` ($\beta_i=\beta_e=0.3$, $n=1$) give `AC_minus = 0.94540 - 0.05252i`, `AC_plus = 1.02070 - 0.00646i` at $k_\perp\rho_{i,\mathrm{th}} = 40$ (half-gap `0.03765`, ratio `0.7228` to the asymptotic Eq. (A23) half-gap `0.05209`, with finite-$k_\perp\rho_i$ asymmetry below/above $\Omega_{ci}$).

3. **Finite-$\beta_i$ ion-cyclotron weak-damping threshold:**
   From $\zeta_{ni}^2 = g^2 (k_\perp\rho_i)^2/\beta_i \gg 1$ at the avoided crossing:
   $$k_\perp\rho_i \gg (k_\perp\rho_i)_{\mathrm{crit}} \equiv \sqrt{\pi}\,\beta_i\,[2 + (1 + T_e/T_i)\beta_i]^2.$$
   80-dps Arb evaluations give:
   - Howes (2008) ($\beta_i=0.3, T_e/T_i=1$): $(k_\perp\rho_i)_{\mathrm{crit}} = 3.5945$ (weak damping holds for $k_\perp\rho_i \gtrsim 10$).
   - Roberts (2020) OMNI ($\beta_i=0.5, \beta_e=1.1$): $(k_\perp\rho_i)_{\mathrm{crit}} = 11.4855$ (marginal across $k_\perp d_p \sim 5\text{–}15$).
   - Roberts (2020) FPI ($\beta_i=1.7, \beta_e=1.1$): $(k_\perp\rho_i)_{\mathrm{crit}} = 69.4235$ (strongly damped throughout the sub-ion band).
   - Chen (2013) Fig. 1 ($\beta_i=1.96, T_e/T_i=1$): $(k_\perp\rho_i)_{\mathrm{crit}} = 121.7515$ (**17× above** $k_\perp\rho_i = 7.1$).

#### 2.2 Selected Exact Vlasov–Maxwell Benchmarks (C++17 Solver)

| Benchmark ($\theta_{kB}$) | Mode | $k_\perp d_p$ | $\omega_r/\Omega_{ci}$ | $\gamma/\Omega_{ci}$ | $Q$ | $|\delta n_e/n_0|^2/|\delta B/B_0|^2$ | $|\delta n_e/n_0|^2/|\delta B_\parallel/B_0|^2$ | $|\delta B_\parallel|^2/|\delta B|^2$ | $\delta\tilde{n}^2/\delta\tilde{b}_\perp^2$ | $\angle(\delta n_e,\delta B_\parallel)$ | $\mathcal{E}_B/\mathcal{E}_{\mathrm{tot}}$ |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Roberts 2020 OMNI ($88.4^\circ$) | KAW | 3.0 | 0.17792 | -0.01005 | 8.85 | 0.4353 | 1.443 | 0.302 | 0.8977 | $177.4^\circ$ | 0.6974 |
| Roberts 2020 OMNI ($88.4^\circ$) | KAW | 5.0 | 0.46780 | -0.04363 | 5.36 | 0.4745 | 1.553 | 0.306 | 0.9839 | $175.4^\circ$ | 0.7020 |
| Roberts 2020 OMNI ($88.4^\circ$) | KAW | 7.0 | 0.80878 | -0.10076 | 4.01 | 0.6753 | 2.546 | 0.265 | 1.324 | $171.4^\circ$ | 0.7271 |
| Roberts 2020 OMNI ($88.4^\circ$) | IBW $n=1$ | 5.0 | 1.20525 | -0.00782 | 77.10 | 0.3957 | 0.6065 | 0.652 | 1.639 | $2.1^\circ$ | 0.01808 |
| Roberts 2020 OMNI ($88.4^\circ$) | IBW $n=1$ | 10.0 | 1.19912 | -0.16287 | 3.68 | 3.864 | 17.02 | 0.227 | 7.198 | $136.5^\circ$ | 0.2395 |
| Roberts 2020 OMNI ($88.4^\circ$) | IBW $n=2$ | 10.0 | 2.28538 | -0.07050 | 16.21 | 0.1248 | 0.3348 | 0.373 | 0.2865 | $123.8^\circ$ | 0.1083 |
| Roberts 2020 OMNI ($88.4^\circ$) | IBW $n=3$ | 5.0 | 3.48045 | -0.01287 | 135.25 | 0.8772 | 0.9595 | 0.914 | 14.73 | $0.5^\circ$ | 0.01022 |
| Roberts 2020 OMNI ($88.4^\circ$) | IBW $n=3$ | 10.0 | 3.31713 | -0.04016 | 41.30 | 0.1061 | 0.2059 | 0.515 | 0.3153 | $24.1^\circ$ | 0.02092 |
| Roberts 2020 OMNI ($88.4^\circ$) | IBW $n=3$ | 15.0 | 3.32468 | -0.21721 | 7.65 | 1.694 | 6.419 | 0.264 | 3.314 | $125.5^\circ$ | 0.1562 |
| Roberts 2020 OMNI ($88.4^\circ$) | IBW $n=3$ | 20.0 | 3.31805 | -0.35107 | 4.73 | 8.481 | 38.15 | 0.222 | 15.70 | $111.1^\circ$ | 0.05052 |
| Roberts 2020 OMNI ($88.4^\circ$) | IBW $n=4$ | 10.0 | 4.36446 | -0.02461 | 88.68 | 0.3012 | 0.4852 | 0.621 | 1.143 | $9.1^\circ$ | 0.00966 |
| Roberts 2020 OMNI ($89.9^\circ$) | IBW $n=3$ | 10.0 | 3.22932 | $-2\times 10^{-9}$ | $>10^8$ | 1.138 | 1.147 | 0.992 | 216.3 | $0.0^\circ$ | 0.00355 |
| Roberts 2020 FPI ($88.4^\circ$) | IBW $n=3$ | 10.0 | 3.29310 | -0.26501 | 6.21 | 0.04081 | 0.08054 | 0.507 | 0.2780 | $-4.4^\circ$ | 0.2819 |
| Chen 2013 Fig. 1 ($88.5^\circ$) | KAW | 5.07 | 0.54799 | -0.06720 | 4.08 | 0.1085 | 0.2771 | 0.392 | 1.035 | $171.9^\circ$ | 0.7907 |
| Chen 2013 Fig. 1 ($88.5^\circ$) | IBW $n=1$ | 5.07 | 1.16737 | -0.13460 | 4.34 | 0.4396 | 0.6729 | 0.653 | 7.356 | $-25.2^\circ$ | 0.2931 |
| Grošelj 2018 $m_i/m_e=64$ ($88.0^\circ$) | KAW | 5.0 | 0.46482 | -0.15148 | 1.53 | 1.119 | 4.900 | 0.228 | 1.087 | $166.2^\circ$ | 0.7618 |
| Grošelj 2018 $m_p/m_e=1836$ ($88.0^\circ$) | KAW | 5.0 | 0.50220 | -0.03242 | 7.74 | 0.9992 | 4.051 | 0.247 | 0.9948 | $176.9^\circ$ | 0.6241 |

**Key physical conclusions from Table 2.2:**
1. **Why $n=1$ is absent and $n=3$ appears in Roberts et al. (2020) Fig. 4c:** At $k_\perp d_p = 10$, $\theta_{kB} = 88.4^\circ$ (OMNI), the quality factor increases **11.2×** from $n=1$ ($Q=3.68$) to $n=3$ ($Q=41.30$) and **24.1×** to $n=4$ ($Q=88.68$).
2. **Resolution of Roberts et al. (2020) p. 6 vs. p. 8 wording:** At moderate $k_\perp d_p \sim 3\text{–}7$, IBW magnetic compressibility is high ($0.65\text{–}0.99$) with $|\delta n_e/n_0|^2/|\delta B_\parallel/B_0|^2 \approx 0.6\text{–}1.0$. Deep in the sub-ion range ($k_\perp d_p = 15\text{–}20$), compressibility falls to $0.22\text{–}0.26$ while $|\delta n_e/n_0|^2/|\delta B_\parallel/B_0|^2$ jumps to **$6.42\text{–}38.15$** and $|\delta n_e/n_0|^2/|\delta B/B_0|^2$ reaches **$1.69\text{–}8.48$** ($2.5\text{–}12.6\times$ larger than the `88.4°` reference KAW mode `0.6753` at $k_\perp d_p = 7$, and $3.6\text{–}17.9\times$ larger than KAW at $k_\perp d_p = 5$). By Theorem 1.2, comparing `IBW n=3` at $k_\perp d_p = 20$ against the single **reference KAW mode at $k_\perp d_p = 7$** ($R_n^{\mathrm{ref7}} = 12.56$) maps $f_B^{\mathrm{ref7}} = 1\% \to f_n^{\mathrm{ref7}} = 11.3\%$ and $5\% \to 39.8\%$ (vs. $R_n^{\mathrm{ref5}} = 17.87$, $15.3\% / 48.5\%$ relative to `KAW` at $k_\perp d_p = 5$); these are reference-mode ratios, not fractions of total spectral power in a $k_\perp d_p = 20$ sub-ion band.
3. **Ion-beta sensitivity (OMNI vs. FPI):** Switching $\beta_i = 0.5 \to 1.7$ at $k_\perp d_p = 10$ reduces IBW $n=3$ quality factor by **6.65×** ($Q = 41.30 \to 6.21$).
4. **Reduced-mass-ratio artifact in Grošelj et al. (2018):** Using $m_i/m_e = 64$ inflates KAW electron Landau damping by **4.67×** at $k_\perp d_p = 5.0$ ($4.42\times$ at $k_\perp d_p = 2.0$), close to the asymptotic $\sqrt{1836.15267/64} = 5.3563\times$.
5. **Brillouin validity note:** For `roberts2020_omni_88p4`, `IBW n=4, kp=1.0`, the central FD Brillouin derivative flags `EB_over_Etot = -1.0` near a strongly dispersive cyclotron/fast crossing pole; Theorem 3 reference ratios use only $k_\perp d_p \ge 10$ well away from this pole. For `89.9°` modes where $|\gamma|/\Omega_{ci} < 10^{-14}$, `wi` sits at IEEE-754 roundoff floor.

---

### Theorem 3: Driven-Damped Nonlinear KAW→IBW Coupling and Conditional Flux-Balance Reference Ratios

1. **Exact colored-noise forced-mode steady-state theorem:**
   For a linear IBW eigenmode $\dot{a} = (-i\omega_n - |\gamma_n|)a + \xi(t)$ forced by an Ornstein–Uhlenbeck KAW beat driver with Lorentzian PSD $S_\xi(\omega) = 2\nu_{\mathrm{nl}} A^2/[(\omega-\omega_0)^2 + \nu_{\mathrm{nl}}^2]$ ($\mathbb{E}[|\xi|^2] = A^2$):
   $$\mathbb{E}[|a|^2] = \int_{-\infty}^{\infty}\frac{d\omega}{2\pi}\frac{S_\xi(\omega)}{(\omega-\omega_n)^2 + \gamma_n^2} = \frac{A^2(\,|\gamma_n|+\nu_{\mathrm{nl}}\,)}{|\gamma_n|\,[(\omega_n-\omega_0)^2 + (|\gamma_n|+\nu_{\mathrm{nl}})^2]}.$$
   Proved by SymPy upper-half-plane residues (`0` residual) and confirmed at 80 dps in `mpmath` (`rel_err = 0.0`). For a Gaussian random-sweeping driver $\propto \exp(-(\omega-\omega_0)^2/(2\sigma_{\mathrm{sw}}^2))$, the exact integral is $\frac{\sqrt{\pi}}{\sqrt{2}|\gamma_n|\sigma_{\mathrm{sw}}}\operatorname{Re}w\!\left(\frac{\omega_n-\omega_0+i|\gamma_n|}{\sqrt{2}\sigma_{\mathrm{sw}}}\right)$ (`rel_err = 2.959e-81` at 80 dps). Four independent C++17 RK4 Langevin ensemble runs confirm the Lorentzian formula to **1.04%–3.01%**: `resonant_ibw3` (`1.04%`), `detuned_kaw_to_ibw1` (`1.85%`), `detuned_kaw_to_ibw3` (`2.72%`), `weak_damping_ibw3` (`3.01%`).

2. **Two-field KAW closure exclusion & critical-balance frequency scaling:**
   In Boldyrev & Perez (2013) Eqs. (11)–(14), symbolic triad evaluation ($\mathbf{p}+\mathbf{q}+\mathbf{r}=0$) confirms $\dot{E}_{\mathrm{NL}} \equiv 0$ and $\dot{H}_{\mathrm{NL}} \equiv 0$ identically; its Boltzmann-ion closure ($\omega \ll k v_{\mathrm{th},i}$) yields only $\omega = \pm k_z k_\perp$ and strictly omits all $\omega \approx n\Omega_{ci}$ IBW modes. For a critically balanced sub-ion KAW spectrum $E_B(k_\perp) \propto k_\perp^{-\alpha}$, $\delta B/B_0 \propto k_\perp^{-(\alpha-1)/2}$, $\omega_{\mathrm{KAW}} \propto k_\perp^{(5-\alpha)/2}$ ($k_\perp^{4/3}$ for $\alpha=7/3$, $k_\perp^{7/6}$ for $\alpha=8/3$), and $k_\parallel \propto k_\perp^{(3-\alpha)/2}$.

3. **Corrected stationary flux-balance bound (no detuning factor $\mathcal{F}_n$):**
   In the stationary oscillator state ($\frac{d}{dt}\mathbb{E}[|a|^2] = 0$), the power transferred into mode $n$ is strictly balanced by damping dissipation:
   $$P_{\mathrm{in},n} = 2\operatorname{Re}\mathbb{E}[a^*\xi] = 2|\gamma_n|\,E_{\mathrm{IBW},n} = \frac{2A^2(|\gamma_n|+\nu_{\mathrm{nl}})}{(\omega_n-\omega_0)^2 + (|\gamma_n|+\nu_{\mathrm{nl}})^2}.$$
   If a fraction $\eta_{\mathrm{coup},n} \in (0, 1]$ of the reference cascade flux $\varepsilon \simeq \nu_{\mathrm{nl}} E_{K,7}$ enters IBW harmonic $n$ ($P_{\mathrm{in},n} = \eta_{\mathrm{coup},n}\,\nu_{\mathrm{nl}} E_{K,7}$), solving for $A^2 = \frac{1}{2}\eta_{\mathrm{coup},n}\nu_{\mathrm{nl}} E_{K,7}\,[(\omega_n-\omega_0)^2 + (|\gamma_n|+\nu_{\mathrm{nl}})^2]/(|\gamma_n|+\nu_{\mathrm{nl}})$ and substituting back into $E_{\mathrm{IBW},n}$ causes the detuning factor $\mathcal{F}_n \equiv (|\gamma_n|+\nu_{\mathrm{nl}})^2/[(\omega_n-\omega_0)^2 + (|\gamma_n|+\nu_{\mathrm{nl}})^2]$ to **cancel identically** (verified symbolically in SymPy with `0` residual in `verify.py`):
   $$\frac{E_{\mathrm{IBW},n}}{E_{K,7}} = \eta_{\mathrm{coup},n}\,\frac{\nu_{\mathrm{nl}}}{2|\gamma_n|} \;\le\; \frac{\nu_{\mathrm{nl}}}{2|\gamma_n|} \qquad (\eta_{\mathrm{coup},n} \le 1,\; \text{conditional on fixed }\nu_{\mathrm{nl}}).$$
   Using the single Roberts (2020) OMNI `88.4°` **reference KAW mode at $k_\perp d_p = 7$** ($b_{K,7} = 0.72709$, $r_{K,7} = 0.67533$, the highest solved `88.4°` KAW point below $\Omega_{ci}$), we define the **reference-mode ratios** (explicitly **not** fractions of total KAW+IBW spectral power in a $k_\perp d_p = 10\text{–}20$ sub-ion band):
   $$f_{B,n}^{\mathrm{ref7}} \equiv \frac{(b_I/b_{K,7})(E_{\mathrm{IBW},n}/E_{K,7})}{1 + (b_I/b_{K,7})(E_{\mathrm{IBW},n}/E_{K,7})}, \qquad f_{n,n}^{\mathrm{ref7}} \equiv \frac{R_n^{\mathrm{ref7}}\,f_{B,n}^{\mathrm{ref7}}}{1 + (R_n^{\mathrm{ref7}}-1)f_{B,n}^{\mathrm{ref7}}}, \qquad R_n^{\mathrm{ref7}} \equiv \frac{r_I}{r_{K,7}}.$$

   **Table 3.1 — Conditional flux-balance upper ratios strictly at $\theta_{kB} = 88.4^\circ$, relative to the KAW $k_\perp d_p = 7$ ($88.4^\circ$) reference mode ($\nu_{\mathrm{nl}} = 0.60\,\Omega_{ci}$, no $\mathcal{F}_n$):**

   | IBW Mode ($\theta_{kB} = 88.4^\circ$) | $|\gamma_n|/\Omega_{ci}$ | $E_n/E_{K,7}$ ($\eta=1$) | $f_B^{\mathrm{ref7}}$ ($\eta=0.01$) | $f_B^{\mathrm{ref7}}$ ($\eta=0.05$) | $f_B^{\mathrm{ref7}}$ ($\eta=0.10$) | Flux limit $f_B^{\mathrm{ref7}}$ ($\eta=1.00$) | $f_n^{\mathrm{ref7}}$ ($\eta=0.05$) | Flux limit $f_n^{\mathrm{ref7}}$ ($\eta=1.00$) |
   |---|---:|---:|---:|---:|---:|---:|---:|---:|
   | $n=1, k_\perp d_p=10$ | 0.16287 | 1.842 | 0.603% | 2.94% | 5.72% | **37.8%** | 14.8% | **77.6%** |
   | $n=2, k_\perp d_p=10$ | 0.07050 | 4.256 | 0.630% | 3.07% | 5.96% | **38.8%** | 0.582% | **10.5%** |
   | $n=3, k_\perp d_p=10$ | 0.04016 | 7.470 | 0.214% | 1.06% | 2.10% | **17.7%** | 0.169% | **3.27%** |
   | $n=3, k_\perp d_p=15$ | 0.21721 | 1.381 | 0.296% | 1.46% | 2.88% | **22.9%** | 3.59% | **42.7%** |
   | $n=3, k_\perp d_p=20$ | 0.35107 | 0.855 | 0.0593% | 0.296% | 0.590% | **5.60%** | 3.59% | **42.7%** |
   | $n=4, k_\perp d_p=10$ | 0.02461 | 12.191 | 0.162% | 0.803% | 1.59% | **13.9%** | 0.360% | **6.73%** |

   *(Important caveat: these ratios hold **only at the mean angle $\theta_{kB} = 88.4^\circ$** — see Table 3.3 for the strong divergence across the measured $\pm 2.2^\circ$ angle range — as well as the fixed turnover rate $\nu_{\mathrm{nl}} = 0.60\,\Omega_{ci}$ and the single `KAW kp=7` reference mode. For `n=3` at $\theta_{kB} = 88.4^\circ$ and $\eta = 1.00$, $f_{B,3}^{\mathrm{ref7}} = 17.7\%,\;22.9\%,\;5.60\%$ and $f_{n,3}^{\mathrm{ref7}} = 3.27\%,\;42.7\%,\;42.7\%$ at $k_\perp d_p = 10, 15, 20$. Note also that $f_{n,3}^{\mathrm{ref7}}$ is nearly equal at $k_\perp d_p = 15$ and $20$ (`42.68%` vs. `42.71%`) because $f_n/(1-f_n) = (r_I b_I / r_{K,7} b_{K,7}) E_n/E_{K,7}$ scales with $r_I b_I / |\gamma_3|$, which evaluates to `1.219` at $k_\perp d_p=15$ and `1.220` at $k_\perp d_p=20$.)*

4. **Where $\mathcal{F}_n$ applies — explicit counterexample & illustrative fixed-forcing-variance scenario (NOT a flux-conservation or hard bound):**
   The detuning factor $\mathcal{F}_n$ enters **only** if the forcing variance $A^2$ is held fixed at the value $A_{\mathrm{res},n}^2(\eta) \equiv \frac{1}{2}\eta\,\nu_{\mathrm{nl}}(|\gamma_n|+\nu_{\mathrm{nl}})E_{K,7}$ that would deliver power $\eta\,\nu_{\mathrm{nl}}E_{K,7}$ on resonance ($\omega_0 = \omega_n$), in which case detuning to $\omega_0 \neq \omega_n$ lowers the accepted power to $P_{\mathrm{in},n} = \mathcal{F}_n\,\eta\,\nu_{\mathrm{nl}}E_{K,7}$ and gives $E_{\mathrm{IBW},n}/E_{K,7} = \eta\,\frac{\nu_{\mathrm{nl}}}{2|\gamma_n|}\,\mathcal{F}_n$. It is **not** a hard, model-independent, or flux-conservation bound.

   **Explicit counterexample (verified at 80 dps in `verify.py`):** At `IBW n=3`, $k_\perp d_p = 15$ ($\omega_3 = 3.32468\,\Omega_{ci}$, $|\gamma_3| = 0.21721\,\Omega_{ci}$), take a driver with $A = \nu_{\mathrm{nl}} = \omega_0 = 0.60\,\Omega_{ci}$ and $E_{K,7} = 1$ (so $A^2 = 0.3600 = 1.468\,A_{\mathrm{res},3}^2(1)$). Then:
   - $E_{\mathrm{IBW},3} = 0.16739$,
   - $P_{\mathrm{in},3} = 2|\gamma_3|E_{\mathrm{IBW},3} = 0.07271$, using only $\eta_{\mathrm{used}} = P_{\mathrm{in},3}/(\nu_{\mathrm{nl}}E_{K,7}) = \mathbf{12.12\%}$ of the flux,
   - yet $f_{B,3}^{\mathrm{ref7}} = \mathbf{3.472\%}$ ($f_{n,3}^{\mathrm{ref7}} = 8.277\%$), strictly **above** the fixed-forcing detuned value `2.391%` while matching the corrected flux-balance formula at $\eta = 12.12\%$ identically and sitting well below the $\eta = 1$ flux limit `22.89%`.

   **Table 3.2 — Illustrative fixed-forcing-variance scenario ONLY ($\theta_{kB} = 88.4^\circ$, $\omega_0 = \nu_{\mathrm{nl}} = 0.60\,\Omega_{ci}$, $A^2 = A_{\mathrm{res},n}^2(\eta)$ held fixed; NOT a flux-conservation or hard bound):**

   | IBW Mode ($88.4^\circ$) | $\mathcal{F}_n$ | $A_{\mathrm{res},n}(1)$ | $f_B^{\mathrm{ref7}}$ ($\eta=0.05$) | $f_B^{\mathrm{ref7}}$ ($\eta=1.00$) | $f_n^{\mathrm{ref7}}$ ($\eta=0.05$) | $f_n^{\mathrm{ref7}}$ ($\eta=1.00$) |
   |---|---:|---:|---:|---:|---:|---:|
   | $n=1, k_\perp d_p=10$ | 0.6185 | 0.4784 | 1.84% | 27.3% | 9.70% | 68.2% |
   | $n=2, k_\perp d_p=10$ | 0.1366 | 0.4485 | 0.431% | 7.97% | 0.080% | 1.57% |
   | $n=3, k_\perp d_p=10$ | 0.0526 | 0.4382 | 0.056% | 1.12% | 0.0089% | 0.177% |
   | $n=3, k_\perp d_p=15$ | 0.0825 | 0.4951 | 0.122% | 2.39% | 0.306% | 5.79% |
   | $n=3, k_\perp d_p=20$ | 0.1091 | 0.5342 | 0.032% | 0.644% | 0.405% | 7.52% |
   | $n=4, k_\perp d_p=10$ | 0.0268 | 0.4329 | 0.022% | 0.432% | 0.0097% | 0.193% |

5. **IBW propagation-angle dependence and breakdown of the stationary-state limit across $\theta_{kB} \in [88.4^\circ, 89.9^\circ]$:**
   Roberts et al. (2020) Fig. 4b reports $\langle\theta_{kB_0}\rangle = 91.6^\circ \pm 2.2^\circ$ (folded: $88.4^\circ \pm 2.2^\circ$, whose $1\sigma$ interval reaches $90.0^\circ$). Thus $\theta_{kB} = 89.5^\circ$ (`+0.50σ`), $89.9^\circ$ (`+0.68σ`), and exact perpendicularity $90.0^\circ$ (`+0.73σ`) all lie within one standard deviation of the measured mean angle. Table 3.3 evaluates the **IBW mode itself** at $\theta_{kB} = 88.4^\circ, 89.5^\circ, 89.9^\circ$ using the exact same flux-balance formula ($\eta = 1.00$, $\nu_{\mathrm{nl}} = 0.60\,\Omega_{ci}$) and the same fixed `KAW(88.4°, kp=7)` reference mode ($b_{K,7} = 0.72709, r_{K,7} = 0.67533$), alongside the energy equilibration time $\tau_E \equiv 1/(2|\gamma_3|)$ relative to the MMS burst duration $T_{\mathrm{obs}} = 389.93\,\mathrm{s} = 283.86\,\Omega_{ci}^{-1}$ ($\Omega_{ci} = eB_0/m_p = 0.7280\,\mathrm{rad/s}$ at $B_0 = 7.6\,\mathrm{nT}$).

   **Table 3.3 — IBW $n=3$ flux-balance ratios vs. IBW propagation angle (fixed `KAW(88.4°, kp=7)` reference, $\nu_{\mathrm{nl}} = 0.60\,\Omega_{ci}$, $\eta = 1.00$):**

   | $k_\perp d_p$ | $\theta_{kB}$ | $|\gamma_3|/\Omega_{ci}$ | $\mathcal{E}_B/\mathcal{E}_{\mathrm{tot}}$ | $|\delta n_e/n_0|^2/|\delta B/B_0|^2$ | $f_{B,3}^{\mathrm{ref7}}$ ($\eta=1$) | $f_{n,3}^{\mathrm{ref7}}$ ($\eta=1$) | $\tau_E = 1/(2|\gamma_3|)$ | $\tau_E / T_{\mathrm{obs}}$ | Stationary? |
   |---:|---:|---:|---:|---:|---:|---:|---:|---:|---|
   | 5 | $88.4^\circ$ | $1.287\times 10^{-2}$ | 0.01022 | 0.8772 | 24.7% | 29.9% | 53.4 s | 0.137 | Yes |
   | 5 | $89.5^\circ$ | $1.721\times 10^{-3}$ | 0.00685 | 1.0201 | **62.2%** | **71.3%** | 399 s | 1.02 | Marginal |
   | 5 | $89.9^\circ$ | $2.47\times 10^{-17}$\* | 0.00767 | 1.0399 | **100%** | **100%** | —\* | —\* | No |
   | 10 | $88.4^\circ$ | $4.016\times 10^{-2}$ | 0.02092 | 0.1061 | **17.7%** | **3.27%** | 17.1 s | 0.0439 | Yes |
   | 10 | $89.5^\circ$ | $4.825\times 10^{-3}$ | 0.00440 | 0.8071 | **27.4%** | **31.0%** | 142 s | 0.365 | Marginal |
   | 10 | $89.9^\circ$ | $1.954\times 10^{-9}$ | 0.00355 | 1.1380 | **100.0%** | **100.0%** | 11.1 yr | $9.02\times 10^5$ | No |
   | 15 | $88.4^\circ$ | $2.172\times 10^{-1}$ | 0.15625 | 1.6942 | **22.9%** | **42.7%** | 3.16 s | 0.0081 | Yes |
   | 15 | $89.5^\circ$ | $1.119\times 10^{-2}$ | 0.00587 | 0.3165 | **17.8%** | **9.21%** | 61.4 s | 0.158 | Yes |
   | 15 | $89.9^\circ$ | $1.332\times 10^{-5}$ | 0.00221 | 1.2675 | **98.6%** | **99.2%** | 14.3 h | 132 | No |

   *(\*At $k_\perp d_p = 5, 89.9^\circ$, $|\gamma_3|/\Omega_{ci}$ sits at the IEEE-754 roundoff floor; $k_\perp d_p = 20$ was not solved at $89.5^\circ/89.9^\circ$ in `data/cpp_output.json`. Amplitude damping times $1/|\gamma_3| = 2\tau_E$ are twice the listed $\tau_E$ values. Using same-$(\theta_{kB}, k_\perp d_p)$ KAW reference modes instead of `KAW(88.4°, kp=7)` leaves the $89.9^\circ$ saturation unchanged: $100.0\%/100.0\%$ at $k_\perp d_p = 10$ and $98.4\%/99.4\%$ at $k_\perp d_p = 15$, and gives $27.4\%/37.9\%$ at $(89.5^\circ, 10)$ and $36.7\%/11.2\%$ at $(89.5^\circ, 15)$.)*

   **Consequence:** Because $89.5^\circ$ and $89.9^\circ$ are both within $1\sigma$ of Roberts et al.'s measured angle, the $88.4^\circ$ flux-balance numbers **do not bound the IBW amplitude over the measured $\pm 2.2^\circ$ angular uncertainty**: the $n=3$ magnetic ratio saturates to $\approx 100\%$ (`kp=10`) and `98.6%` (`kp=15`) at $89.9^\circ$ (density: `100.0%` and `99.2%`), where the vanishing cyclotron/Landau damping also renders the stationary-state balance $\frac{d}{dt}\mathbb{E}[|a|^2] = 0$ physically untenable on a $390\,\mathrm{s}$ burst timescale ($\tau_E \approx 14.3\,\mathrm{h}\text{–}11.1\,\mathrm{yr}$).

6. **Additional sensitivity to assumed $\nu_{\mathrm{nl}}$ and KAW-reference-mode polarization (holding IBW fixed at $88.4^\circ$, not a band-integrated spectrum model):**
   - **Turnover rate $\nu_{\mathrm{nl}}$ ($\theta_{kB} = 88.4^\circ$, $\eta=1.00$, `KAW kp=7` ref):** Lowering $\nu_{\mathrm{nl}}$ from `0.60` to $|\gamma_{K,7}| = 0.1008\,\Omega_{ci}$ lowers $f_{B,3}^{\mathrm{ref7}}$ to `3.48%`, `4.75%`, and `0.987%` ($f_{n,3}^{\mathrm{ref7}}$: `0.564%`, `11.11%`, `11.13%`) at $k_\perp d_p = 10, 15, 20$; raising $\nu_{\mathrm{nl}}$ to $\omega_{r,K,7} = 0.8088\,\Omega_{ci}$ raises $f_{B,3}^{\mathrm{ref7}}$ to `22.46%`, `28.58%`, and `7.41%` ($f_{n,3}^{\mathrm{ref7}}$: `4.35%`, `50.09%`, `50.13%`).
   - **Reference KAW polarization $(b_K, r_K)$ only (IBW held fixed at `88.4°` and equal $E_K$):** Replacing `KAW(88.4°, kp=7)` with oblique `KAW` modes in `data/cpp_output.json` at $k_\perp d_p = 10$ (`89.5°`: $b_K=0.7269, r_K=0.4977$; `89.9°`: $b_K=0.7541, r_K=0.4735$) shifts $f_{B,3}(\eta=1)$ only slightly (`17.69%` and `17.17%`; $f_{n,3}$: `4.38%` and `4.44%`). At $k_\perp d_p = 15$, `KAW(89.9°)` gives `21.47%` / `48.15%`, while `KAW(89.5°)` ($\omega_r = 0.8675\,\Omega_{ci}$, near resonance) lowers $b_K$ to `0.2709` and gives `44.34%` / `48.10%`. Unlike Table 3.3, this varies only the KAW reference polarization $(b_K, r_K)$ and does **not** vary the IBW damping rate or derive a band-integrated KAW spectrum.

**Scoped estimate:** Because $\eta_{\mathrm{coup},n}$, $\nu_{\mathrm{nl}}$, $\theta_{kB}$ within $\pm 2.2^\circ$, and the band-integrated KAW spectrum are not fixed by linear theory or single-point observations, the **conditional flux-balance upper ratios strictly at $\theta_{kB} = 88.4^\circ$** ($\eta=1.00$, $\nu_{\mathrm{nl}} = 0.60\,\Omega_{ci}$, built from the single `88.4°` KAW reference mode at $k_\perp d_p = 7$) for $n=3$ at $k_\perp d_p = 10, 15, 20$ are **$f_{B,3}^{\mathrm{ref7}} \le 17.7\%,\;22.9\%,\;5.60\%$** and **$f_{n,3}^{\mathrm{ref7}} \le 3.27\%,\;42.7\%,\;42.7\%$** (with $\eta=0.05$ giving $f_{B,3}^{\mathrm{ref7}} = 1.06\%,\;1.46\%,\;0.296\%$ and $f_{n,3}^{\mathrm{ref7}} = 0.169\%,\;3.59\%,\;3.59\%$). **These $88.4^\circ$ values do not constrain the IBW level across the measured $91.6^\circ \pm 2.2^\circ$ angular range**: moving the IBW mode to $89.5^\circ$ and $89.9^\circ$ (both within $1\sigma$) lifts $f_{B,3}^{\mathrm{ref7}}$ at $k_\perp d_p = 10$ to `27.4%` and `100.0%` (`f_{n,3}^{ref7}`: `31.0%` and `100.0%`) and at $k_\perp d_p = 15$ to `17.8%` and `98.6%` (`f_{n,3}^{ref7}`: `9.21%` and `99.2%`), while breaking stationarity at $89.9^\circ$ ($\tau_E = 132\text{–}9.0\times 10^5\,T_{\mathrm{obs}}$). Converting these mode-normalized ratios to true fractions of sub-ion-band spectral power also requires specifying the KAW wavenumber/angle spectrum and broadening in $k_\perp d_p = 10\text{–}20$.

---

### Theorem 4: Discriminability, Doppler Resolution Barrier, Leakage Bias, and Attribution Uncertainty

1. **Doppler-shift harmonic-resolution barrier:**
   From $\omega_{\mathrm{pla}} = \omega_{\mathrm{sc}} - \mathbf{k}\cdot\mathbf{v}_{\mathrm{sw}}$, $\sigma_{\omega_{\mathrm{pla}}}/\Omega_{ci} \ge k d_p (v_{\mathrm{sw}}/v_A)(\sigma_k/k)$ along $\mathbf{v}_{\mathrm{sw}}$. At Roberts et al. (2020) parameters ($v_{\mathrm{sw}} = 350\,\mathrm{km/s}$, $\sigma_k/k = 0.10$):
   - $\sigma_{\omega_{\mathrm{pla}}}/\Omega_{ci} = 1$ is crossed at **$k d_p = 1.0857$** ($v_A = 38\,\mathrm{km/s}$) or **$1.1521$** (proton-only $v_A = 40.324\,\mathrm{km/s}$);
   - at $k d_p = 10$, $\sigma_{\omega_{\mathrm{pla}}}/\Omega_{ci} = \mathbf{9.2105}$ (or **$8.6796$** proton-only), explaining the multi-harmonic vertical error bars in Roberts et al. Fig. 4a,c;
   - resolving a harmonic shift $\delta\omega/\Omega_{ci} = 0.05$ at $k d_p = 10$ requires **$\sigma_k/k \le 5.76\times 10^{-4}$** (0.058%, **174× tighter** than MMS's 10% plane-wave bound).

2. **Exact pure-KAW leakage into $|\omega| > \Omega_{ci}$ (80-dps Arb):**
   For a pure KAW centered at $\omega_K = 0.35\,\Omega_{ci}$ with **zero** IBW power ($f_{\mathrm{true}} = 0$):
   - Lorentzian critical-balance broadening ($\Gamma_K = \chi\omega_K$): **`12.47%`** ($\chi = 0.5$) and **`23.80%`** ($\chi = 1.0$) of pure-KAW power lies at $|\omega| > \Omega_{ci}$!
   - Gaussian random sweeping ($\delta v_{\mathrm{sw}}/v_{\mathrm{sw}} = 0.03$): **`45.87%`** at $k d_p = 5$ and **`70.35%`** at $k d_p = 10$!
   This quantitatively demonstrates why peak-power MSR splitting at $|\omega_{\mathrm{pla}}| = \Omega_{ci}$ (Roberts et al. Fig. 6) cannot equate comparable "KAW-like" and "IBW-like" peak powers to a 50% IBW magnetic fraction.

3. **Exact Fisher information, Cramér–Rao bound, and non-circular MLE Monte Carlo:**
   For $P(\omega; f) = (1-f)L_K(\omega; 0.35, 0.35) + f L_I(\omega; 3.10, 0.18)$ over $120$ bins on $[0, 6]\,\Omega_{ci}$ with $M$ independent averaged complex FFT windows (`Gamma(M, P_j/M)` statistics), the exact Fisher bound matches the independent C++17 calculation to `1.24e-11` (`1200` seeded trials each):
   - `f_true = 0.00, M = 128`: CRB `0.000512`, empirical mean `0.00020`, std `0.00029`, 2σ coverage `97.50%`, pure-KAW `|ω|>1` leakage **`20.85%`**;
   - `f_true = 0.05, M = 128`: CRB `0.00163`, empirical std `0.00162`, mean `0.04989`, 2σ coverage `95.08%`;
   - `f_true = 0.30, M = 128`: CRB `0.005072`, empirical std `0.005105`, mean `0.30013`, 2σ coverage `95.50%`;
   - `f_true = 0.05, M = 512`: CRB `0.00082`, empirical std `0.00083`, mean `0.05000`, 2σ coverage `95.50%`.
   *(Caveat: this idealizes known $(\omega_K, \Gamma_K, \omega_I, \Gamma_I)$ and zero Doppler broadening; profiling unknown Doppler/width parameters strictly enlarges the true CRB.)*

4. **Four-term attribution uncertainty decomposition:** Any inferred cascade-supplied $f_{B,\mathrm{IBW}}$ carries uncertainty from (i) Doppler/broadening leakage bias (up to `23.8%–70.4%` in density frequency space without 4D dispersion-ridge deconvolution), (ii) finite-DOF CRB estimation variance (further inflated ~$\sqrt{2}$ when accounting for 50% overlapping Hann windows), (iii) polarization-conversion uncertainty ($f_n \to f_B$, sensitive to $\beta_{i,\mathrm{OMNI}} = 0.5$ vs. $\beta_{i,\mathrm{FPI}} = 1.7$, shifting $Q$ by `6.65×` and $r_I$ by `2.6×`), and (iv) unmodeled source attribution (local kinetic instabilities vs. cascade and Nyquist spatial aliasing above $k_{\max} = \pi/\langle d_{\mathrm{sc}}\rangle$, which MMS cannot exclude; Roberts et al. 2020 pp. 11–12).

---

### Theorem 5: Primary-Source Audit (`checked_by_calculation` vs. `manual_reading_only`)

All references are cited strictly by **printed PDF page/equation/figure/table numbers** (no `.tex` line numbers):

| Source | Category | Finding (Printed PDF Locator) |
|---|---|---|
| `arXiv:2010.12240v1` (*Phys. Rev. Res.* **2**, 043253) | `checked_by_calculation` | Proton-only $v_A = 40.324$ vs. printed `38 km/s` (p. 3; consistent with $n_\alpha/n_e \approx 0.063$); $\beta_e = 1.2960$ vs. printed `1.1` (p. 2); $c_s = 58.05\,\mathrm{km/s}$ reproduces printed `58 km/s` using **FPI** $\beta_i = 1.7$, $\gamma = 5/3$, $v_A = 38$, whereas **OMNI** $\beta_i = 0.5$ gives `43.88 km/s` ($f_{\max} = 24.33$ vs. `25.51 Hz`, $f_{\min} = 0.973\,\mathrm{Hz}$); charging $f = 1/(2\pi\delta t) = 1.256\text{–}1.675\,\mathrm{kHz}$ vs. $1/\delta t = 7.895\text{–}10.526\,\mathrm{kHz}$ vs. printed `~7 kHz` (p. 3); $2^{21}/16384 = 128$ blocks with 50% overlap gives **`255`** windows vs. printed `256` (p. 3; duration `389.93 s` vs. `390 s`); ratio `0.13` is **`5.769×` below** Chen et al. (2013) `0.75` (p. 6). |
| `arXiv:2010.12240v1` | `manual_reading_only` | Fig. 2 caption (p. 5) swaps panels (b) `|B|` and (c) `FPI-DES`; p. 6 prints `$\delta\mathbf{B}'^{2}_{\perp} \gg \delta n'^{2}_{e}$ ... is 0.13` (typo for $\delta n_e^{\prime 2}/\delta B_\perp^{\prime 2}$); Fig. 4b reports $\langle\theta_{kB_0}\rangle = 91.6^\circ \pm 2.2^\circ = 180^\circ - 88.4^\circ$; p. 6 vs. p. 8 wording resolved quantitatively by Table 2.2. |
| `arXiv:1305.2950v1` (*PRL* **110**, 225002) | `checked_by_calculation` | Eqs. (1)–(3) exact; p. 2 whistler `1/32 = 0.03125` vs. `<= 0.03`; p. 3 $k_\parallel\rho_i = 0.1846$, $\theta_{\mathrm{CB}} = 88.5106^\circ$, $\theta_{\mathrm{whistler,max}} = 74.4184^\circ$; p. 4 $\Omega_i/\sqrt{k_\perp\rho_i}$ reconciled with Howes (2008) Eq. (A23) avoided-crossing gap. |
| `arXiv:1305.2950v1` | `manual_reading_only` | Table I values (`0.75^{+0.22}_{-0.17}`, `0.786 ± 0.004`, `r = 0.46`, `0.52`); Publisher's Note *PRL* **110**, 259901 (2013) correcting Ref. [59] (paywalled; metadata only via web search). |
| `arXiv:1710.03581v2` (*PRL* **120**, 105101) | `checked_by_calculation` | Eq. (2) exact limit; $L_\perp/L_z = 0.399953$; $v_{\mathrm{th},e}/v_{\mathrm{th},i} = 8.0645$; $v_A/c = 0.04417$ vs. $0.04384$; Landau damping inflation $\sqrt{1836.15267/64} = 5.3563$. |
| `arXiv:0707.3147v1` (*JGR* **113**, A05103) | `checked_by_calculation` | Appendix A Eqs. (A9)–(A26) verified symbolically in SymPy. |
| `arXiv:1305.0582v1` (ASP Conf. Ser. 2013) | `checked_by_calculation` | Eqs. (11)–(15) exact dispersion and triad $E,H$ conservation; Boltzmann-ion closure omits IBWs. |

---

## Limitations and What Remains Open

A complete resolution of `PC-1302` still requires extracting the actual nonlinear coupling efficiency $\eta_{\mathrm{coup},n}(k_\perp, \beta_i, T_i/T_e, \chi)$ and turbulent turnover rate $\nu_{\mathrm{nl}}(k_\perp)$ from one or more 3D driven Vlasov–Maxwell or fully kinetic PIC simulations at realistic $m_p/m_e = 1836.15$ with high-cadence time diagnostics resolving $\omega \gtrsim 4\Omega_{ci}$ (separating IBW dispersion ridges from KAW broadening and local microinstabilities), resolving the IBW propagation angle well away from $90^\circ$ (since the measured $91.6^\circ \pm 2.2^\circ$ uncertainty encompasses $89.9^\circ\text{–}90^\circ$, where flux-balance ratios saturate at $\approx 100\%$ and stationarity fails), modeling the band-integrated KAW wavenumber/angle spectrum and broadening across $k_\perp d_p = 10\text{–}20$ to convert single-mode reference ratios into true sub-ion-band spectral power fractions, and deploying multi-spacecraft constellations (>4 spacecraft) capable of achieving $\sigma_k/k \ll 10^{-3}$ at sub-ion scales.
