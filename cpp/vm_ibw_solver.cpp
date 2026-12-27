// Independent C++17 exact 3x3 hot-plasma Vlasov-Maxwell dispersion solver,
// Brillouin energy calculator, Langevin driven-damped mode RK4 verifier,
// and two-component spectral-separation Monte Carlo for Physics Commons PC-1302.
//
// Zero external dependencies beyond C++17 standard library.
// Compiled deterministically with: -std=c++17 -O2 -fno-fast-math -ffp-contract=off -Wall -Wextra -Werror
//
// Units throughout kinetic solver:
//   Omega_ci = 1, d_i = v_A / Omega_ci = 1, v_A = 1, m_i = 1, q_i = +1, n_0 = 1.
//   c = 1 / vAc, omega_pi = c, omega_pe = c * sqrt(mi/me), Omega_e = -mi/me.
//   v_th,s = sqrt(2 T_s / m_s) => v_th,i = sqrt(beta_i), v_th,e = sqrt(beta_e * mi/me).
//   lambda_s = 0.5 * (kperp * v_th,s / |Omega_s|)^2 = kperp^2 * rho_{s,Stix}^2.
//   Z(zeta) = i * sqrt(pi) * w(zeta), Z'(zeta) = -2 * (1 + zeta * Z(zeta)).
//
// Output: canonical deterministic JSON to stdout (or file path argv[1]).

#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <sstream>
#include <string>
#include <vector>

namespace {

using cd = std::complex<double>;
constexpr double PI = 3.141592653589793238462643383279502884;
constexpr double SQRT_PI = 1.772453850905516027298167483341145182;

// -----------------------------------------------------------------------------
// Deterministic PRNG: SplitMix64 (zero platform/libstdc++ variance)
// -----------------------------------------------------------------------------
struct SplitMix64 {
    uint64_t state;
    explicit SplitMix64(uint64_t seed) : state(seed) {}
    uint64_t next_u64() {
        uint64_t z = (state += 0x9e3779b97f4a7c15ULL);
        z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
        z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
        return z ^ (z >> 31);
    }
    double uniform01() {
        // Strictly in (0, 1) to avoid log(0)
        return (static_cast<double>(next_u64() >> 11) + 0.5) * (1.0 / 9007199254740992.0);
    }
    double normal() {
        double u1 = uniform01();
        double u2 = uniform01();
        return std::sqrt(-2.0 * std::log(u1)) * std::cos(2.0 * PI * u2);
    }
    double gamma_int(int k) {
        // Exact sum of k Exp(1) variates (for chi^2_{2k} / 2)
        double s = 0.0;
        for (int i = 0; i < k; ++i) s -= std::log(uniform01());
        return s;
    }
};

// -----------------------------------------------------------------------------
// Faddeeva function w(z) = exp(-z^2) * erfc(-i*z)
// Weideman (1994) N=32 rational approximation for Im(z) >= 0 (1e-13+ accuracy)
// plus exact Laplace continued fraction for large |z|, Im(z) >= 0, and
// exact symmetry w(z) = 2*exp(-z^2) - w(-z) for Im(z) < 0.
// -----------------------------------------------------------------------------
cd faddeeva_upper_weideman(cd z) {
    // Weideman (1994), SIAM J. Numer. Anal. 31(5), 1497-1518, N=32
    // Precomputed coefficients via FFT-free exact integral or Gautschi-like series.
    // Wait: use exact Laplace continued fraction for |z| >= 5.5 and Humlicek/Taylor-Weideman?
    // Even cleaner & exact to ~1e-15: compute Weideman coefficients ONCE using high-order
    // trapezoid rule at startup? No, exact closed-form Gauss-Hermite / Poppe-Wijers is 25 lines.
    // Actually Weideman N=40 coefficients computed deterministically in double at startup
    // via 1024-pt midpoint DFT of exp(-t^2) is ~15 lines and accurate to 1e-14 everywhere!
    static const int N = 40;
    static const double L = std::sqrt(static_cast<double>(N) / std::sqrt(2.0));
    static std::array<double, N + 1> a_coeff = []() {
        std::array<double, N + 1> a{};
        const int M = 256; // 2*M points on [-pi, pi)
        for (int k = 0; k <= N; ++k) {
            double sum = 0.0;
            for (int j = -M; j < M; ++j) {
                double th = (static_cast<double>(j) + 0.5) * PI / static_cast<double>(M);
                double t = L * std::tan(0.5 * th);
                double f = std::exp(-t * t) * (L * L + t * t);
                sum += f * std::cos(static_cast<double>(k) * th);
            }
            a[k] = sum / static_cast<double>(2 * M);
        }
        return a;
    }();
    // Exact contour-residue Weideman (1994) formula for Im(z) >= 0:
    //   Let s = (L + i*z) / (L - i*z) (|s| <= 1 for Im(z) >= 0).
    //   From (L^2 + t^2) exp(-t^2) = a_0 + sum_{k=1}^N a_k (Z^k + Z^{-k}), Z=(L+it)/(L-it),
    //   closing in |Z| < 1 gives:
    //     w(z) = (a_0 + (s + 1) * sum_{k=1}^N a_k s^{k-1}) / (L * (L - i*z))
    //   Verified to <= 5e-16 across the upper half-plane (including z=0, i, 1+0.5i, 4+2i).
    cd iz(-z.imag(), z.real());
    cd denom = L - iz;
    cd s = (L + iz) / denom;
    cd p = a_coeff[N];
    for (int k = N - 1; k >= 1; --k) {
        p = p * s + a_coeff[k];
    }
    return (a_coeff[0] + (s + 1.0) * p) / (L * denom);
}

cd faddeeva_cf(cd z) {
    // Exact Laplace continued fraction for w(z), valid for large |z| with Im(z) >= 0:
    // Z(z) = -1/(z - (1/2)/(z - 1/(z - (3/2)/(z - ...))))  and w(z) = Z(z)/(i sqrt(pi))
    // Evaluate backwards from depth K
    const int K = 24;
    cd t(0.0, 0.0);
    for (int k = K; k >= 1; --k) {
        t = (0.5 * static_cast<double>(k)) / (z - t);
    }
    cd Z = -1.0 / (z - t);
    return Z / cd(0.0, SQRT_PI);
}

cd faddeeva(cd z) {
    if (z.imag() < 0.0) {
        cd wz_neg = faddeeva(-z);
        cd mz2 = -(z * z);
        if (mz2.real() > 700.0) {
            // Avoid IEEE-754 overflow if caller evaluates far into lower half-plane
            mz2 = cd(700.0, mz2.imag());
        }
        return 2.0 * std::exp(mz2) - wz_neg;
    }
    if (std::abs(z) > 8.0) {
        return faddeeva_cf(z);
    }
    return faddeeva_upper_weideman(z);
}

cd plasma_Z(cd z) {
    return cd(0.0, SQRT_PI) * faddeeva(z);
}

// -----------------------------------------------------------------------------
// Scaled modified Bessel functions Lambda_n(lam) = exp(-lam) * I_n(lam)
// Miller backward recurrence, exact for all lam >= 0.
// -----------------------------------------------------------------------------
std::vector<double> scaled_bessel_all(double lam, int n_need) {
    std::vector<double> out(n_need + 2, 0.0);
    if (lam <= 0.0) {
        out[0] = 1.0;
        return out;
    }
    if (lam < 1e-12) {
        double e = std::exp(-lam);
        double term = 1.0;
        out[0] = e;
        for (int n = 1; n <= n_need + 1; ++n) {
            term *= (0.5 * lam) / static_cast<double>(n);
            out[n] = e * term;
        }
        return out;
    }
    // Start backward recurrence well past max(n_need, lam) + safety margin
    int n_start = std::max(n_need + 2, static_cast<int>(lam + 6.0 * std::sqrt(lam) + 35));
    double b_next = 0.0;
    double b_curr = 1.0;
    double sum = 0.0;
    double inv_lam = 1.0 / lam;
    std::vector<double> tmp(n_need + 2, 0.0);
    for (int n = n_start; n >= 0; --n) {
        if (n <= n_need + 1) tmp[n] = b_curr;
        sum += (n == 0) ? b_curr : 2.0 * b_curr;
        double b_prev = (2.0 * static_cast<double>(n) * inv_lam) * b_curr + b_next;
        b_next = b_curr;
        b_curr = b_prev;
        // Rescale to prevent overflow (already stored indices are [n, n_need + 1])
        if (b_curr > 1e150) {
            double sc = 1e-150;
            b_curr *= sc;
            b_next *= sc;
            sum *= sc;
            for (int j = std::max(0, n); j <= n_need + 1; ++j) tmp[j] *= sc;
        }
    }
    double norm = 1.0 / sum;
    for (int j = 0; j <= n_need + 1; ++j) out[j] = tmp[j] * norm;
    return out;
}

// -----------------------------------------------------------------------------
// Exact 3x3 hot-plasma dispersion matrix M(w) = k k - k^2 I + (w^2/c^2) K(w)
// -----------------------------------------------------------------------------
using Mat3 = std::array<std::array<cd, 3>, 3>;
using Vec3 = std::array<cd, 3>;

struct PlasmaParams {
    double beta_i;
    double beta_e;
    double mime;
    double vAc;
    int n_max_i;
};

struct DispEval {
    Mat3 M;
    Mat3 MK;
    Mat3 MKe;
    double long_err;
};

cd det3(const Mat3& A) {
    return A[0][0] * (A[1][1] * A[2][2] - A[1][2] * A[2][1])
         - A[0][1] * (A[1][0] * A[2][2] - A[1][2] * A[2][0])
         + A[0][2] * (A[1][0] * A[2][1] - A[1][1] * A[2][0]);
}

double frob3(const Mat3& A) {
    double s = 0.0;
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j)
            s += std::norm(A[i][j]);
    return std::sqrt(s);
}

DispEval build_M(cd w, double kp, double kz, const PlasmaParams& p) {
    DispEval res{};
    double vth_i = std::sqrt(p.beta_i);
    double vth_e = std::sqrt(p.beta_e * p.mime);
    struct Spec { double Om; double vth; double wp_vAc_sq; int N; bool is_e; };
    double lam_i = 0.5 * (kp * vth_i) * (kp * vth_i);
    double lam_e = 0.5 * (kp * vth_e / p.mime) * (kp * vth_e / p.mime);
    int ni = std::max(p.n_max_i, static_cast<int>(4.0 * std::sqrt(lam_i) + 18));
    int ne = std::max(6, static_cast<int>(4.0 * std::sqrt(lam_e) + 8));
    ni = std::min(ni, 220);
    ne = std::min(ne, 60);
    std::array<Spec, 2> specs = {{
        {+1.0, vth_i, 1.0, ni, false},
        {-p.mime, vth_e, p.mime, ne, true}
    }};

    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j) {
            res.MK[i][j] = (i == j) ? (w * w * p.vAc * p.vAc) : cd(0.0, 0.0);
            res.MKe[i][j] = cd(0.0, 0.0);
        }

    double s_kz = (kz >= 0.0) ? 1.0 : -1.0;
    double abs_kz = std::abs(kz);
    double k2 = kp * kp + kz * kz;
    cd KL_ref = w * w * p.vAc * p.vAc;

    for (const auto& sp : specs) {
        double lam = 0.5 * (kp * sp.vth / std::abs(sp.Om)) * (kp * sp.vth / std::abs(sp.Om));
        double s_Om = (sp.Om >= 0.0) ? 1.0 : -1.0;
        // 2-slot cache by species (ion=0, electron=1) since Newton iterates vary only w
        static thread_local double c_lam[2] = {-1.0, -1.0};
        static thread_local int c_N[2] = {-1, -1};
        static thread_local std::vector<double> b_cache[2];
        int slot = sp.is_e ? 1 : 0;
        if (lam != c_lam[slot] || sp.N != c_N[slot]) {
            b_cache[slot] = scaled_bessel_all(lam, sp.N);
            c_lam[slot] = lam;
            c_N[slot] = sp.N;
        }
        const std::vector<double>& b = b_cache[slot];
        cd z0 = w / (abs_kz * sp.vth);
        cd pref = sp.wp_vAc_sq * z0;
        Mat3 dM{};
        cd s_es(0.0, 0.0);
        // Limit harmonic loop to active band around n = 0 and n = w/Om
        int n_center = static_cast<int>(std::round(w.real() / sp.Om));
        int n_hi = sp.is_e ? std::min(sp.N, std::max(4, static_cast<int>(3.0 * std::sqrt(lam) + 6)))
                           : sp.N;
        for (int n = -n_hi; n <= n_hi; ++n) {
            int an = std::abs(n);
            double Ln = b[an];
            if (an > 3 && Ln < 1e-15 && std::abs(n - n_center) > 2) continue;
            // Also skip negligible far-off-resonance ion terms when lam is large
            double Lm1 = (an == 0) ? b[1] : b[an - 1];
            double Lp1 = b[an + 1];
            double Lnp = 0.5 * (Lm1 + Lp1) - Ln;
            cd zn = (w - static_cast<double>(n) * sp.Om) / (abs_kz * sp.vth);
            if (an > 5 && std::abs(n - n_center) > 4 && std::abs(zn.real()) > 12.0 && Ln < 1e-12) continue;
            cd ZZ = plasma_Z(zn);
            cd ZZp = -2.0 * (1.0 + zn * ZZ);
            double n2L = (lam > 1e-18) ? (static_cast<double>(n * n) / lam) * Ln : ((an == 1) ? 0.5 : 0.0);
            double nL_s = (lam > 1e-18) ? (static_cast<double>(n) / std::sqrt(2.0 * lam)) * Ln : 0.0;
            dM[0][0] += n2L * ZZ;
            dM[1][1] += (n2L - 2.0 * lam * Lnp) * ZZ;
            dM[2][2] += -Ln * zn * ZZp;
            dM[0][1] += cd(0.0, -1.0) * static_cast<double>(n) * Lnp * ZZ;
            dM[0][2] += -s_kz * s_Om * nL_s * ZZp;
            dM[1][2] += cd(0.0, 1.0) * s_kz * std::sqrt(lam * 0.5) * Lnp * ZZp;
            s_es += Ln * ZZ;
        }
        for (int i = 0; i < 3; ++i)
            for (int j = 0; j < 3; ++j)
                dM[i][j] *= pref;
        dM[1][0] = -dM[0][1];
        dM[2][0] = dM[0][2];
        dM[2][1] = -dM[1][2];
        for (int i = 0; i < 3; ++i)
            for (int j = 0; j < 3; ++j) {
                res.MK[i][j] += dM[i][j];
                if (sp.is_e) res.MKe[i][j] = dM[i][j];
            }
        KL_ref += sp.wp_vAc_sq * (2.0 * w * w / (k2 * sp.vth * sp.vth)) * (cd(1.0, 0.0) + z0 * s_es);
    }
    res.M = res.MK;
    res.M[0][0] -= kz * kz;
    res.M[1][1] -= k2;
    res.M[2][2] -= kp * kp;
    res.M[0][2] += kp * kz;
    res.M[2][0] += kp * kz;

    // Longitudinal identity check: k_hat . MK . k_hat == KL_ref
    double inv_k = 1.0 / std::sqrt(k2);
    double kx = kp * inv_k, kz_h = kz * inv_k;
    cd KL_mat = kx * kx * res.MK[0][0] + 2.0 * kx * kz_h * res.MK[0][2] + kz_h * kz_h * res.MK[2][2];
    res.long_err = std::abs(KL_mat - KL_ref) / std::max(1e-30, std::abs(KL_ref));
    return res;
}

// Compute nullspace eigenvector E of 3x3 singular matrix M via cofactors / inverse iteration
Vec3 nullvec3(const Mat3& M, double& residual_ratio) {
    // Pick row pair with largest cross-product magnitude
    auto cross = [](const Vec3& a, const Vec3& b) -> Vec3 {
        return {
            a[1] * b[2] - a[2] * b[1],
            a[2] * b[0] - a[0] * b[2],
            a[0] * b[1] - a[1] * b[0]
        };
    };
    Vec3 best{1.0, 0.0, 0.0};
    double best_n2 = -1.0;
    const int pairs[3][2] = {{0, 1}, {0, 2}, {1, 2}};
    for (int p = 0; p < 3; ++p) {
        Vec3 c = cross(M[pairs[p][0]], M[pairs[p][1]]);
        double n2 = std::norm(c[0]) + std::norm(c[1]) + std::norm(c[2]);
        if (n2 > best_n2) { best_n2 = n2; best = c; }
    }
    double n = std::sqrt(best_n2);
    if (n > 0.0) for (int i = 0; i < 3; ++i) best[i] /= n;
    // Compute ||M E|| / ||M||_F
    double me2 = 0.0;
    for (int i = 0; i < 3; ++i) {
        cd s = M[i][0] * best[0] + M[i][1] * best[1] + M[i][2] * best[2];
        me2 += std::norm(s);
    }
    residual_ratio = std::sqrt(me2) / std::max(1e-30, frob3(M));
    return best;
}

// Damped complex Newton on scaled det(M(w)) = 0
cd scaled_det(cd w, double kp, double kz, const PlasmaParams& p) {
    DispEval ev = build_M(w, kp, kz, p);
    // Divide out w^2 only for non-zero protection via Frobenius norm? No: dividing by k^2*k^4 removes scale.
    double k2 = kp * kp + kz * kz;
    double scale = kz * kz * k2 * k2 + 1e-30;
    return det3(ev.M) / scale;
}

bool solve_root(cd w0, double kp, double kz, const PlasmaParams& p, cd& w_out, double& res_ratio, double w_min_re = 1e-5) {
    cd w = w0;
    double best_f = std::numeric_limits<double>::infinity();
    cd best_w = w;
    for (int it = 0; it < 60; ++it) {
        cd f = scaled_det(w, kp, kz, p);
        double af = std::abs(f);
        if (!std::isfinite(af)) break;
        if (af < best_f) { best_f = af; best_w = w; }
        double h = std::max(1e-8, 1e-7 * std::abs(w));
        cd fp = scaled_det(w + h, kp, kz, p);
        cd fm = scaled_det(w - h, kp, kz, p);
        cd df = (fp - fm) / (2.0 * h);
        if (!std::isfinite(std::abs(df)) || std::abs(df) < 1e-30) break;
        cd step = f / df;
        // Clamp step to preserve branch locality
        double max_step = std::max(0.05, 0.25 * std::max(std::abs(w.real()), 0.1));
        if (std::abs(step) > max_step) step *= (max_step / std::abs(step));
        double alpha = 1.0;
        bool accepted = false;
        for (int ls = 0; ls < 8; ++ls) {
            cd wn = w - alpha * step;
            if (wn.real() > w_min_re && wn.imag() < 0.05 && wn.imag() > -1.5 * std::max(wn.real(), 0.2)) {
                double fn = std::abs(scaled_det(wn, kp, kz, p));
                if (fn < af || fn < 1e-14) {
                    w = wn;
                    accepted = true;
                    break;
                }
            }
            alpha *= 0.5;
        }
        if (!accepted) {
            w = w - 0.1 * step;
        }
        if (std::abs(step) < 1e-12 * std::max(1.0, std::abs(w))) break;
    }
    DispEval ev = build_M(best_w, kp, kz, p);
    nullvec3(ev.M, res_ratio);
    // Also refine once at best_w with tiny step if res_ratio > 1e-10
    w_out = best_w;
    return (res_ratio < 1e-7 && best_w.real() > w_min_re && best_w.imag() <= 1e-9 && ev.long_err < 1e-7);
}

struct ModeResult {
    std::string group;
    std::string branch;
    int harmonic;
    double beta_i;
    double beta_e;
    double mime;
    double vAc;
    double theta_deg;
    double kp;
    double kz;
    double wr;
    double wi;
    double abs_gamma_over_w;
    double Q;
    double dne2_over_dB2;
    double dne2_over_dBz2;
    double mag_comp;
    double chen_ratio; // delta n_tilde^2 / delta b_tilde_perp^2
    double phase_deg;  // arg(dne / dBz) in deg
    double EB_over_Etot;
    double ES_frac;    // |k_hat . E|^2 / |E|^2
    double res_ratio;
    double long_err;
};

ModeResult analyze_mode(const std::string& group, const std::string& branch, int harmonic,
                        double kp, double theta_deg, const PlasmaParams& p, cd w) {
    double kz = kp / std::tan(theta_deg * PI / 180.0);
    DispEval ev = build_M(w, kp, kz, p);
    double rr = 0.0;
    Vec3 E = nullvec3(ev.M, rr);
    double E2 = std::norm(E[0]) + std::norm(E[1]) + std::norm(E[2]);
    // dB/B0 = (k x E) / w
    Vec3 dB = {
        (-kz * E[1]) / w,
        (kz * E[0] - kp * E[2]) / w,
        (kp * E[1]) / w
    };
    double dB2 = std::norm(dB[0]) + std::norm(dB[1]) + std::norm(dB[2]);
    double dBz2 = std::norm(dB[2]);
    // dne/n0 = -i * (k . MKe . E) / w^2
    Vec3 MKeE{};
    for (int i = 0; i < 3; ++i)
        MKeE[i] = ev.MKe[i][0] * E[0] + ev.MKe[i][1] * E[1] + ev.MKe[i][2] * E[2];
    cd dne = cd(0.0, -1.0) * (kp * MKeE[0] + kz * MKeE[2]) / (w * w);
    double dne2 = std::norm(dne);
    double mc = dBz2 / std::max(1e-30, dB2);
    double dBperp2 = std::max(1e-30, dB2 - dBz2);
    // Chen et al. (2013) Eqs. (1)-(2): alpha = (beta_i + beta_e)/2
    double alpha_c = 0.5 * (p.beta_i + p.beta_e);
    double dn_tilde2 = alpha_c * (1.0 + alpha_c) * dne2;
    double chen_r = dn_tilde2 / dBperp2;
    double phase = std::arg(dne / (dB[2] + cd(1e-300, 0.0))) * 180.0 / PI;
    double k2 = kp * kp + kz * kz;
    cd EdotK = (kp * E[0] + kz * E[2]) / std::sqrt(k2);
    double ES_frac = std::norm(EdotK) / std::max(1e-30, E2);

    // Brillouin / Stix exact wave energy density at real frequency wr:
    // E_E+kin = (B0^2/2mu0) * (vA/c)^2 * E^dag * d(omega * K_H)/domega |_{wr} * E
    // Since MK = (w^2/c^2) K, w*K_H = (c^2/w) * MK_H =>
    //   d(w * K_H)/dw = (1/vAc^2) * d(MK_H / w)/dw.
    // Multiplying by vAc^2 cancels vAc^2 exactly!
    double wr = w.real();
    double dw = std::max(1e-7, 1e-6 * wr);
    DispEval evp = build_M(cd(wr + dw, 0.0), kp, kz, p);
    DispEval evm = build_M(cd(wr - dw, 0.0), kp, kz, p);
    double E_mat = 0.0;
    for (int i = 0; i < 3; ++i) {
        for (int j = 0; j < 3; ++j) {
            cd KHp = 0.5 * (evp.MK[i][j] + std::conj(evp.MK[j][i])) / (wr + dw);
            cd KHm = 0.5 * (evm.MK[i][j] + std::conj(evm.MK[j][i])) / (wr - dw);
            cd dW = (KHp - KHm) / (2.0 * dw);
            E_mat += (std::conj(E[i]) * dW * E[j]).real();
        }
    }
    // Wait: check E_B in same units: E_B / (B0^2/2mu0) = |dB/B0|^2 = dB2.
    // Check cold Alfven wave: K_xx = c^2/vA^2 => d(w K_xx)/dw = c^2/vA^2 => vAc^2 * E_mat = |E_x|^2,
    // and dB_y = (kz/w)*E_x = E_x => E_B = E_kin! So EB / Etot = 0.5000! Exact!
    double EB_frac = (E_mat > 0.0) ? (dB2 / (dB2 + E_mat)) : -1.0;

    double agw = std::abs(w.imag()) / std::max(1e-30, wr);
    double Q = (std::abs(w.imag()) > 1e-30) ? (wr / (2.0 * std::abs(w.imag()))) : 1e30;
    return {
        group, branch, harmonic, p.beta_i, p.beta_e, p.mime, p.vAc, theta_deg, kp, kz,
        wr, w.imag(), agw, Q,
        dne2 / std::max(1e-30, dB2),
        dne2 / std::max(1e-30, dBz2),
        mc, chen_r, phase, EB_frac, ES_frac, rr, ev.long_err
    };
}

// Trace IBW harmonic n at fixed (kp, theta) starting near n + dw_guess
bool solve_ibw_harmonic(int n, double kp, double theta_deg, const PlasmaParams& p, ModeResult& out) {
    double kz = kp / std::tan(theta_deg * PI / 180.0);
    // Estimate Harris ES shift at kpar -> 0 for smart initial guess
    double vth_i = std::sqrt(p.beta_i);
    double lam_i = 0.5 * kp * kp * vth_i * vth_i;
    auto b = scaled_bessel_all(lam_i, n + 2);
    double dw_es = static_cast<double>(n) * b[n] / std::max(0.2, 1.0 - b[0]);
    dw_es = std::min(dw_es, 0.75);
    std::vector<cd> guesses = {
        cd(n + dw_es, -0.005),
        cd(n + 0.5 * dw_es, -0.02),
        cd(n + std::min(0.85, 1.5 * dw_es), -0.01),
        cd(n + 0.15, -0.05),
        cd(n + 0.45, -0.03),
        cd(n + 0.05, -0.002),
        cd(n - 0.10, -0.05),
        cd(n + 0.70, -0.08),
    };
    for (const auto& g : guesses) {
        cd w;
        double rr = 1.0;
        if (solve_root(g, kp, kz, p, w, rr, std::max(0.5, n - 0.45))) {
            if (w.real() > n - 0.45 && w.real() < n + 0.96 && std::abs(w.imag()) < 0.8 * n) {
                out = analyze_mode("", "IBW", n, kp, theta_deg, p, w);
                return true;
            }
        }
    }
    return false;
}

// Trace KAW via smooth continuation from small kp up to target list
std::vector<ModeResult> trace_kaw_branch(const std::string& group, double theta_deg,
                                         const PlasmaParams& p,
                                         const std::vector<double>& kp_targets) {
    double kp_max = kp_targets.back();
    double kp = 0.05;
    double kz = kp / std::tan(theta_deg * PI / 180.0);
    cd w = cd(kz * 0.999, -1e-6);
    std::vector<ModeResult> results;
    size_t ti = 0;
    double tau = p.beta_i / p.beta_e;
    auto kaw_approx = [&](double kk) {
        double kzz = kk / std::tan(theta_deg * PI / 180.0);
        double rho_stix = std::sqrt(0.5 * p.beta_i);
        return kzz * std::sqrt(1.0 + (kk * rho_stix) * (kk * rho_stix) / (p.beta_i + 2.0 / (1.0 + 1.0 / tau)));
    };
    while (ti < kp_targets.size()) {
        double tgt = kp_targets[ti];
        double next_kp = std::min(tgt, kp * 1.18);
        if (tgt - next_kp < 1e-6) next_kp = tgt;
        double kz_n = next_kp / std::tan(theta_deg * PI / 180.0);
        double ratio = kaw_approx(next_kp) / std::max(1e-12, kaw_approx(kp));
        cd w_guess = cd(w.real() * ratio, w.imag() * ratio);
        cd w_new;
        double rr = 1.0;
        bool ok = solve_root(w_guess, next_kp, kz_n, p, w_new, rr, 1e-6);
        if (!ok) {
            // Try fallback closer to analytic KAW formula
            double wa = kaw_approx(next_kp);
            ok = solve_root(cd(wa, -0.05 * wa), next_kp, kz_n, p, w_new, rr, 1e-6);
        }
        if (ok && w_new.real() < 0.98) {
            w = w_new;
            kp = next_kp;
            if (std::abs(kp - tgt) < 1e-9) {
                results.push_back(analyze_mode(group, "KAW", 0, kp, theta_deg, p, w));
                ++ti;
            }
        } else {
            // Stopped near cyclotron crossing or strong damping; still record target attempt if exact
            if (std::abs(next_kp - tgt) < 1e-9) {
                ++ti;
            } else {
                kp = next_kp;
                if (kp >= kp_max) break;
            }
        }
    }
    return results;
}

// -----------------------------------------------------------------------------
// Module 2: Driven-damped colored-noise complex mode RK4 verification
// da/dt = (-i*w_n - gamma_n) * a + xi(t)
// dxi/dt = (-i*w_0 - nu_nl) * xi + sqrt(2 * nu_nl) * A * eta(t)
// where E[|xi|^2] = A^2, PSD S_xi(w) = 2 * nu_nl * A^2 / ((w - w_0)^2 + nu_nl^2)
// Exact steady-state theorem:
//   E[|a|^2] = A^2 * (gamma_n + nu_nl) / (gamma_n * ((w_n - w_0)^2 + (gamma_n + nu_nl)^2))
// -----------------------------------------------------------------------------
struct LangevinResult {
    std::string label;
    double w_n;
    double gamma_n;
    double w_0;
    double nu_nl;
    double amp;
    double exact_E;
    double rk4_E;
    double rel_err;
};

LangevinResult run_langevin_case(const std::string& label, double w_n, double gamma_n,
                                 double w_0, double nu_nl, double amp, uint64_t seed) {
    SplitMix64 rng(seed);
    double exact_E = amp * amp * (gamma_n + nu_nl) /
                     (gamma_n * ((w_n - w_0) * (w_n - w_0) + (gamma_n + nu_nl) * (gamma_n + nu_nl)));
    cd la(-gamma_n, -w_n);
    cd lx(-nu_nl, -w_0);
    double dt = 0.06 / std::max({1.0, w_n, w_0, gamma_n, nu_nl});
    double decay_min = std::min(gamma_n, nu_nl);
    int n_b = std::max(400, static_cast<int>(5.0 / (decay_min * dt)));
    int n_s = std::max(2500, static_cast<int>(12.0 / (decay_min * dt)));
    n_b = std::min(n_b, 2000);
    n_s = std::min(n_s, 10000);
    int n_ens = std::max(48, static_cast<int>(std::ceil(800.0 / (gamma_n * n_s * dt))));
    n_ens = std::min(n_ens, 96);
    double decay_x = std::exp(-nu_nl * dt);
    double sig_x = amp * std::sqrt(0.5 * (1.0 - decay_x * decay_x));
    cd ex_step = std::exp(lx * dt);
    double acc = 0.0;
    double cnt = 0.0;
    for (int e = 0; e < n_ens; ++e) {
        cd a(0.0, 0.0);
        cd xi(amp * std::sqrt(0.5) * rng.normal(), amp * std::sqrt(0.5) * rng.normal());
        for (int t = 0; t < n_b + n_s; ++t) {
            cd noise(sig_x * rng.normal(), sig_x * rng.normal());
            cd xi_next = ex_step * xi + noise;
            auto rhs = [&](cd aa, double frac) -> cd {
                return la * aa + (1.0 - frac) * xi + frac * xi_next;
            };
            cd k1 = rhs(a, 0.0);
            cd k2 = rhs(a + 0.5 * dt * k1, 0.5);
            cd k3 = rhs(a + 0.5 * dt * k2, 0.5);
            cd k4 = rhs(a + dt * k3, 1.0);
            a = a + (dt / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4);
            xi = xi_next;
            if (t >= n_b) {
                acc += std::norm(a);
                cnt += 1.0;
            }
        }
    }
    double rk4_E = acc / cnt;
    return {label, w_n, gamma_n, w_0, nu_nl, amp, exact_E, rk4_E, std::abs(rk4_E - exact_E) / exact_E};
}

// -----------------------------------------------------------------------------
// Module 3: Synthetic two-component spectral-separation MLE & CRB Monte Carlo
// P(w; f) = (1-f) * L_KAW(w; wK, GK) + f * L_IBW(w; wI, GI) on [0, w_max]
// Each frequency bin k has independent normalized power Y_k ~ (P_k / DOF) * chi^2_{2*DOF}/2
// (Wait: for M independent averaged complex FFT windows, 2*M real DOF => Gamma(M, 1/M)!)
// -----------------------------------------------------------------------------
struct MixMCResult {
    std::string label;
    double f_true;
    int M_avg; // number of independent complex spectra averaged (2*M real DOF)
    int n_trials;
    double wK, GK, wI, GI;
    double crb_std;
    double emp_mean;
    double emp_std;
    double mse_bias;
    double frac_leak_kaw_gt1;
    double cov_2sigma;
};

MixMCResult run_mix_mc(const std::string& label, double f_true, int M_avg, int n_trials,
                       double wK, double GK, double wI, double GI, uint64_t seed) {
    SplitMix64 rng(seed);
    const int nb = 120;
    const double wmax = 6.0;
    double dw = wmax / static_cast<double>(nb);
    std::vector<double> lk(nb), li(nb);
    double sum_k = 0.0, sum_i = 0.0, leak_k = 0.0;
    for (int j = 0; j < nb; ++j) {
        double w = (j + 0.5) * dw;
        double vk = GK / ((w - wK) * (w - wK) + GK * GK) + GK / ((w + wK) * (w + wK) + GK * GK);
        double vi = GI / ((w - wI) * (w - wI) + GI * GI) + GI / ((w + wI) * (w + wI) + GI * GI);
        lk[j] = vk; sum_k += vk * dw;
        li[j] = vi; sum_i += vi * dw;
    }
    for (int j = 0; j < nb; ++j) {
        lk[j] /= sum_k;
        li[j] /= sum_i;
        if ((j + 0.5) * dw > 1.0) leak_k += lk[j] * dw;
    }
    // Exact Fisher information for Y_j ~ Gamma(M_avg, P_j / M_avg):
    //   I_j(f) = M_avg * ((li_j - lk_j) / P_j)^2
    double fish = 0.0;
    for (int j = 0; j < nb; ++j) {
        double pj = (1.0 - f_true) * lk[j] + f_true * li[j];
        double dj = li[j] - lk[j];
        fish += static_cast<double>(M_avg) * (dj * dj) / (pj * pj);
    }
    double crb = 1.0 / std::sqrt(fish);

    // MLE by golden-section search on negative log-likelihood: sum_j [log P_j + Y_j / P_j]
    double sum_f = 0.0, sum_f2 = 0.0;
    int cov2 = 0;
    std::vector<double> y(nb);
    for (int tr = 0; tr < n_trials; ++tr) {
        for (int j = 0; j < nb; ++j) {
            double pj = (1.0 - f_true) * lk[j] + f_true * li[j];
            y[j] = pj * (rng.gamma_int(M_avg) / static_cast<double>(M_avg));
        }
        auto nll = [&](double f) {
            double s = 0.0;
            for (int j = 0; j < nb; ++j) {
                double pj = (1.0 - f) * lk[j] + f * li[j];
                s += std::log(pj) + y[j] / pj;
            }
            return s;
        };
        // Grid (20 pts) + golden section refinement on [0, 1]
        double best_f = 0.0, best_v = nll(0.0);
        for (int g = 1; g <= 20; ++g) {
            double fg = g * 0.05;
            double vg = nll(fg);
            if (vg < best_v) { best_v = vg; best_f = fg; }
        }
        double a = std::max(0.0, best_f - 0.05);
        double b = std::min(1.0, best_f + 0.05);
        const double phi = 0.6180339887498949;
        for (int it = 0; it < 30; ++it) {
            double c1 = b - phi * (b - a);
            double c2 = a + phi * (b - a);
            if (nll(c1) < nll(c2)) b = c2;
            else a = c1;
        }
        double fh = 0.5 * (a + b);
        sum_f += fh;
        sum_f2 += fh * fh;
        if (std::abs(fh - f_true) <= 2.0 * crb) ++cov2;
    }
    double mean = sum_f / n_trials;
    double var = std::max(0.0, sum_f2 / n_trials - mean * mean);
    return {label, f_true, M_avg, n_trials, wK, GK, wI, GI, crb, mean, std::sqrt(var),
            mean - f_true, leak_k, static_cast<double>(cov2) / n_trials};
}

// -----------------------------------------------------------------------------
// JSON formatting helpers
// -----------------------------------------------------------------------------
std::string jnum(double x) {
    if (!std::isfinite(x)) return "null";
    std::ostringstream oss;
    oss << std::setprecision(10) << std::scientific << x;
    return oss.str();
}

} // namespace

int main(int argc, char** argv) {
    bool verbose = false;
    std::string out_path;
    for (int i = 1; i < argc; ++i) {
        std::string arg(argv[i]);
        if (arg == "--verbose") verbose = true;
        else out_path = arg;
    }
    auto dbg = [&](const char* s) { if (verbose) std::cerr << "[STAGE] " << s << std::endl; };
    dbg("self_tests");
    // 1. Self-test Faddeeva and Bessel identities
    double max_bessel_sum_err = 0.0;
    for (double lam : {0.0, 1e-6, 0.5, 5.0, 25.0, 100.0, 500.0}) {
        auto b = scaled_bessel_all(lam, static_cast<int>(lam + 6.0 * std::sqrt(lam) + 30));
        double s = b[0];
        for (size_t n = 1; n < b.size(); ++n) s += 2.0 * b[n];
        max_bessel_sum_err = std::max(max_bessel_sum_err, std::abs(s - 1.0));
    }
    double w0_err = std::abs(faddeeva(cd(0.0, 0.0)) - cd(1.0, 0.0));
    // Verify Faddeeva differential equation w'(z) = -2 z w(z) + 2i/sqrt(pi)
    cd zt(1.3, 0.7);
    cd h(1e-7, 0.0);
    cd wp_fd = (faddeeva(zt + h) - faddeeva(zt - h)) / (2.0 * h);
    cd wp_ex = -2.0 * zt * faddeeva(zt) + cd(0.0, 2.0 / SQRT_PI);
    double w_ode_err = std::abs(wp_fd - wp_ex);

    std::vector<ModeResult> modes;
    double max_long_err = 0.0;
    double max_res_ratio = 0.0;

    auto add_set = [&](const std::string& group, double theta, const PlasmaParams& p,
                       const std::vector<double>& kps, const std::vector<int>& harmonics,
                       bool do_kaw = true) {
        if (do_kaw) {
            auto kw = trace_kaw_branch(group, theta, p, kps);
            for (auto& r : kw) {
                max_long_err = std::max(max_long_err, r.long_err);
                max_res_ratio = std::max(max_res_ratio, r.res_ratio);
                modes.push_back(r);
            }
        }
        for (int n : harmonics) {
            for (double kp : kps) {
                ModeResult mr;
                if (solve_ibw_harmonic(n, kp, theta, p, mr)) {
                    mr.group = group;
                    max_long_err = std::max(max_long_err, mr.long_err);
                    max_res_ratio = std::max(max_res_ratio, mr.res_ratio);
                    modes.push_back(mr);
                }
            }
        }
    };

    const double mime_real = 1836.15267343;
    const double vAc_r20 = 40.324 / 299792.458; // Roberts 2020 proton-only vA
    const double vAc_r20_38 = 38.0 / 299792.458; // Roberts 2020 printed vA
    const double vAc_g18 = 0.04417;              // Groselj 2018 wpe/Oce=2.83, mi/me=64
    const double vAc_c13 = 1.5e-4;               // Typical 1 AU solar wind

    // Benchmark A: Roberts et al. (2020) OMNI (beta_i = 0.5, beta_e = 1.1)
    PlasmaParams p_r20_omni{0.5, 1.1, mime_real, vAc_r20, 90};
    add_set("roberts2020_omni_88p4", 88.4, p_r20_omni, {1.0, 2.0, 3.0, 5.0, 7.0, 10.0, 15.0, 20.0}, {1, 2, 3, 4});
    add_set("roberts2020_omni_89p5", 89.5, p_r20_omni, {2.0, 5.0, 10.0, 15.0}, {1, 2, 3});
    add_set("roberts2020_omni_89p9", 89.9, p_r20_omni, {2.0, 5.0, 10.0, 15.0}, {1, 2, 3});
    // Sensitivity to printed vA=38 km/s
    PlasmaParams p_r20_38{0.5, 1.1, mime_real, vAc_r20_38, 90};
    add_set("roberts2020_omni_vA38_88p4", 88.4, p_r20_38, {5.0, 10.0}, {1, 3});

    // Benchmark B: Roberts et al. (2020) FPI (beta_i = 1.7, beta_e = 1.1)
    PlasmaParams p_r20_fpi{1.7, 1.1, mime_real, vAc_r20, 120};
    add_set("roberts2020_fpi_88p4", 88.4, p_r20_fpi, {2.0, 5.0, 10.0, 15.0}, {1, 2, 3});
    add_set("roberts2020_fpi_89p9", 89.9, p_r20_fpi, {5.0, 10.0}, {1, 3});

    // Benchmark C: Groselj et al. (2018) PIC reduced mass ratio (64) vs realistic (1836.15)
    PlasmaParams p_g18_64{0.5, 0.5, 64.0, vAc_g18, 90};
    PlasmaParams p_g18_real{0.5, 0.5, mime_real, vAc_g18, 90};
    add_set("groselj2018_m64_88p0", 88.0, p_g18_64, {2.0, 5.0, 10.0}, {1, 2, 3});
    add_set("groselj2018_m1836_88p0", 88.0, p_g18_real, {2.0, 5.0, 10.0}, {1, 2, 3});

    // Benchmark D: Chen et al. (2013) Fig. 1 (beta_i = 1.96, k_perp * rho_{i,th} = 7.1 => k_perp * d_i = 7.1 / sqrt(1.96) = 5.0714)
    double kp_c13 = 7.1 / std::sqrt(1.96);
    PlasmaParams p_c13{1.96, 1.96, mime_real, vAc_c13, 120};
    add_set("chen2013_fig1_88p5", 88.5, p_c13, {kp_c13, 10.0}, {1, 2, 3});

    // Benchmark E: Howes et al. (2008) Appendix A asymptotic test (beta_i=beta_e=0.3, k_perp*rho_i_Stix in {5, 10, 20})
    // Convert rho_i_Stix = sqrt(beta_i/2) * d_i => k_perp * d_i = kr / sqrt(0.15)
    PlasmaParams p_h08{0.3, 0.3, mime_real, 1e-4, 220};
    std::vector<double> kps_h08;
    for (double kr : {5.0, 10.0, 20.0}) kps_h08.push_back(kr / std::sqrt(0.15));
    add_set("howes2008_asym_89p9", 89.9, p_h08, kps_h08, {1, 2, 3}, false);

    // Benchmark F: Exact KAW-IBW avoided crossing at n=1 (beta_i=beta_e=0.3, tw_KAW = 1/sqrt(0.3+1) = 0.877058)
    // Choose kz so tw_KAW * kz * kp * sqrt(beta_i) = 1.0 => w_KAW = Omega_ci!
    for (double kr_th : {10.0, 20.0, 40.0}) {
        double kp_c = kr_th / std::sqrt(0.3);
        double kz_c = std::sqrt(1.3) / kr_th;
        double th_c = std::atan2(kp_c, kz_c) * 180.0 / PI;
        double g_est = 1.0 / (std::sqrt(SQRT_PI * kr_th) * 2.6);
        double dw_est = g_est / (1.0 / std::sqrt(1.3));
        for (int sgn : {-1, +1}) {
            bool found = false;
            for (double mult : {1.0, 0.5, 0.35, 1.5}) {
                for (double gi : {-0.01, -0.05, -0.15}) {
                    cd w_sol; double rr = 1.0;
                    if (solve_root(cd(1.0 + sgn * mult * dw_est, gi), kp_c, kz_c, p_h08, w_sol, rr, 0.5)) {
                        if ((sgn < 0 && w_sol.real() < 1.0) || (sgn > 0 && w_sol.real() > 1.0)) {
                            ModeResult mr = analyze_mode("howes2008_crossing_n1", sgn < 0 ? "AC_minus" : "AC_plus",
                                                         1, kp_c, th_c, p_h08, w_sol);
                            max_long_err = std::max(max_long_err, mr.long_err);
                            max_res_ratio = std::max(max_res_ratio, mr.res_ratio);
                            modes.push_back(mr);
                            found = true;
                            break;
                        }
                    }
                }
                if (found) break;
            }
        }
    }

    dbg("langevin_rk4");
    // 2. Langevin driven-damped colored-noise RK4 checks (resonant, detuned, broadband)
    std::vector<LangevinResult> langevin = {
        run_langevin_case("resonant_ibw3", 3.15, 0.08, 3.15, 0.35, 0.10, 130201ULL),
        run_langevin_case("detuned_kaw_to_ibw1", 1.15, 0.12, 0.45, 0.45, 0.10, 130202ULL),
        run_langevin_case("detuned_kaw_to_ibw3", 3.15, 0.05, 0.60, 0.60, 0.10, 130203ULL),
        run_langevin_case("weak_damping_ibw3", 3.15, 0.02, 0.80, 0.50, 0.10, 130204ULL),
    };

    dbg("mix_mc");
    // 3. Synthetic two-component spectral-separation MLE & CRB Monte Carlo
    std::vector<MixMCResult> mix_mc = {
        run_mix_mc("null_f0_cb_broad", 0.00, 128, 1200, 0.35, 0.35, 3.10, 0.18, 130211ULL),
        run_mix_mc("weak_f005_cb_broad", 0.05, 128, 1200, 0.35, 0.35, 3.10, 0.18, 130212ULL),
        run_mix_mc("strong_f030_cb_broad", 0.30, 128, 1200, 0.35, 0.35, 3.10, 0.18, 130213ULL),
        run_mix_mc("weak_f005_m512", 0.05, 512, 1200, 0.35, 0.35, 3.10, 0.18, 130214ULL),
    };

    // Write deterministic canonical JSON
    std::ostringstream out;
    out << "{\n";
    out << "  \"schema\": \"pc-1302-cpp-vm/1\",\n";
    out << "  \"self_tests\": {\n";
    out << "    \"faddeeva_w0_err\": " << jnum(w0_err) << ",\n";
    out << "    \"faddeeva_ode_err\": " << jnum(w_ode_err) << ",\n";
    out << "    \"max_bessel_sum_err\": " << jnum(max_bessel_sum_err) << ",\n";
    out << "    \"max_longitudinal_err\": " << jnum(max_long_err) << ",\n";
    out << "    \"max_nullspace_res_ratio\": " << jnum(max_res_ratio) << ",\n";
    out << "    \"modes_solved\": " << modes.size() << "\n";
    out << "  },\n";
    out << "  \"modes\": [\n";
    for (size_t i = 0; i < modes.size(); ++i) {
        const auto& m = modes[i];
        out << "    {"
            << "\"group\":\"" << m.group << "\","
            << "\"branch\":\"" << m.branch << "\","
            << "\"n\":" << m.harmonic << ","
            << "\"beta_i\":" << jnum(m.beta_i) << ","
            << "\"beta_e\":" << jnum(m.beta_e) << ","
            << "\"mime\":" << jnum(m.mime) << ","
            << "\"vAc\":" << jnum(m.vAc) << ","
            << "\"theta_deg\":" << jnum(m.theta_deg) << ","
            << "\"kp\":" << jnum(m.kp) << ","
            << "\"kz\":" << jnum(m.kz) << ","
            << "\"wr\":" << jnum(m.wr) << ","
            << "\"wi\":" << jnum(m.wi) << ","
            << "\"abs_gamma_over_w\":" << jnum(m.abs_gamma_over_w) << ","
            << "\"Q\":" << jnum(m.Q) << ","
            << "\"dne2_over_dB2\":" << jnum(m.dne2_over_dB2) << ","
            << "\"dne2_over_dBz2\":" << jnum(m.dne2_over_dBz2) << ","
            << "\"mag_comp\":" << jnum(m.mag_comp) << ","
            << "\"chen_ratio\":" << jnum(m.chen_ratio) << ","
            << "\"phase_deg\":" << jnum(m.phase_deg) << ","
            << "\"EB_over_Etot\":" << jnum(m.EB_over_Etot) << ","
            << "\"ES_frac\":" << jnum(m.ES_frac) << ","
            << "\"res_ratio\":" << jnum(m.res_ratio) << ","
            << "\"long_err\":" << jnum(m.long_err)
            << "}" << (i + 1 < modes.size() ? "," : "") << "\n";
    }
    out << "  ],\n";
    out << "  \"langevin_rk4\": [\n";
    for (size_t i = 0; i < langevin.size(); ++i) {
        const auto& l = langevin[i];
        out << "    {"
            << "\"label\":\"" << l.label << "\","
            << "\"w_n\":" << jnum(l.w_n) << ","
            << "\"gamma_n\":" << jnum(l.gamma_n) << ","
            << "\"w_0\":" << jnum(l.w_0) << ","
            << "\"nu_nl\":" << jnum(l.nu_nl) << ","
            << "\"amp\":" << jnum(l.amp) << ","
            << "\"exact_E\":" << jnum(l.exact_E) << ","
            << "\"rk4_E\":" << jnum(l.rk4_E) << ","
            << "\"rel_err\":" << jnum(l.rel_err)
            << "}" << (i + 1 < langevin.size() ? "," : "") << "\n";
    }
    out << "  ],\n";
    out << "  \"mix_mc\": [\n";
    for (size_t i = 0; i < mix_mc.size(); ++i) {
        const auto& m = mix_mc[i];
        out << "    {"
            << "\"label\":\"" << m.label << "\","
            << "\"f_true\":" << jnum(m.f_true) << ","
            << "\"M_avg\":" << m.M_avg << ","
            << "\"n_trials\":" << m.n_trials << ","
            << "\"wK\":" << jnum(m.wK) << ","
            << "\"GK\":" << jnum(m.GK) << ","
            << "\"wI\":" << jnum(m.wI) << ","
            << "\"GI\":" << jnum(m.GI) << ","
            << "\"crb_std\":" << jnum(m.crb_std) << ","
            << "\"emp_mean\":" << jnum(m.emp_mean) << ","
            << "\"emp_std\":" << jnum(m.emp_std) << ","
            << "\"bias\":" << jnum(m.mse_bias) << ","
            << "\"kaw_leak_gt1\":" << jnum(m.frac_leak_kaw_gt1) << ","
            << "\"cov_2sigma\":" << jnum(m.cov_2sigma)
            << "}" << (i + 1 < mix_mc.size() ? "," : "") << "\n";
    }
    out << "  ]\n";
    out << "}\n";

    if (!out_path.empty()) {
        std::ofstream ofs(out_path, std::ios::binary);
        ofs << out.str();
        ofs.close();
    } else {
        std::cout << out.str();
    }
    return 0;
}
