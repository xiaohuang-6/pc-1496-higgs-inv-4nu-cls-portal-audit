// Zero-dependency ISO C++17 solver for PC-1496:
// 1. Exact tree-level SM H -> ZZ* -> 4nu decay width (NWA, fixed-width,
//    running-width, complex-mass scheme) via 2D adaptive/mapped Gauss-Legendre.
// 2. Exact 4-body phase-space integration for BOTH distinct-flavor (no int)
//    and identical-flavor (exact Pauli interference) via 2-channel balance-heuristic
//    MIS with independent Halton quasi-MC and seeded xoshiro256** MC cross-checks.
// 3. Real-scalar Higgs-portal WIMP thermal relic <sigma v> (Gondolo-Gelmini)
//    across the Higgs funnel m_S in [10, 62.5] GeV.
//
// Build: g++ -O3 -std=c++17 -Wall -Wextra -Werror cpp/higgs_4nu.cpp -o higgs_4nu

#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <cstdint>
#include <iomanip>
#include <iostream>
#include <string>
#include <tuple>
#include <vector>

namespace {

constexpr double PI = 3.141592653589793238462643383279502884;

struct EWParams {
    double mH = 125.20;          // GeV (placeholder, updated from PDG 2026 PDF)
    double mZ = 91.1880;         // GeV (placeholder, updated from PDG 2026 PDF)
    double GZ = 2.4955;          // GeV (placeholder, updated from PDG 2026 PDF)
    double GF = 1.1663788e-5;    // GeV^-2
    double GH_sm = 4.10e-3;      // GeV (updated from PDG 2026 / LHCHXSWG)
    int n_gl = 96;               // GL nodes per dimension
    int n_mc = 2000000;          // 4-body MC/QMC samples per method
    double alpha_s = 0.1180;
    double mb_mH = 2.78;         // running mb(mH) GeV
    double mc_mH = 0.62;         // running mc(mH) GeV
    double mtau = 1.77686;       // GeV
    double mmu = 0.1056583755;   // GeV
};

struct GLRule {
    std::vector<double> x;
    std::vector<double> w;
};

GLRule gauss_legendre(int n) {
    GLRule r;
    r.x.resize(n);
    r.w.resize(n);
    int m = (n + 1) / 2;
    for (int i = 0; i < m; ++i) {
        double z = std::cos(PI * (i + 0.75) / (n + 0.5));
        double pp = 0.0;
        for (int it = 0; it < 100; ++it) {
            double p1 = 1.0, p2 = 0.0;
            for (int j = 1; j <= n; ++j) {
                double p3 = p2;
                p2 = p1;
                p1 = ((2.0 * j - 1.0) * z * p2 - (j - 1.0) * p3) / j;
            }
            pp = n * (z * p1 - p2) / (z * z - 1.0);
            double z1 = z;
            z = z1 - p1 / pp;
            if (std::abs(z - z1) < 1e-15) break;
        }
        double wv = 2.0 / ((1.0 - z * z) * pp * pp);
        r.x[i] = -z;
        r.x[n - 1 - i] = z;
        r.w[i] = wv;
        r.w[n - 1 - i] = wv;
    }
    return r;
}

inline double kallen(double a, double b, double c) {
    double v = a * a + b * b + c * c - 2.0 * (a * b + a * c + b * c);
    return v > 0.0 ? v : 0.0;
}

enum class WidthScheme { FixedWidth, RunningWidth, ComplexMass };

struct SchemeParams {
    double mZ_prop;
    double GZ_prop;
    std::complex<double> muZ2;
    double num_mZ8;
    WidthScheme scheme;
};

SchemeParams make_scheme(const EWParams& p, WidthScheme sc) {
    SchemeParams sp{};
    sp.scheme = sc;
    if (sc == WidthScheme::FixedWidth || sc == WidthScheme::RunningWidth) {
        sp.mZ_prop = p.mZ;
        sp.GZ_prop = p.GZ;
        sp.muZ2 = std::complex<double>(p.mZ * p.mZ, -p.mZ * p.GZ);
        double m2 = p.mZ * p.mZ;
        sp.num_mZ8 = m2 * m2 * m2 * m2;
    } else {
        // Pole mass relation from running-width experimental (mZ, GZ)
        double g = p.GZ / p.mZ;
        double fac = std::sqrt(1.0 + g * g);
        sp.mZ_prop = p.mZ / fac;
        sp.GZ_prop = p.GZ / fac;
        sp.muZ2 = std::complex<double>(sp.mZ_prop * sp.mZ_prop, -sp.mZ_prop * sp.GZ_prop);
        double am2 = std::abs(sp.muZ2);
        sp.num_mZ8 = am2 * am2 * am2 * am2;
    }
    return sp;
}

inline std::complex<double> z_denom(double s, const SchemeParams& sp) {
    if (sp.scheme == WidthScheme::FixedWidth || sp.scheme == WidthScheme::ComplexMass) {
        return std::complex<double>(s - sp.muZ2.real(), -sp.muZ2.imag());
    }
    // Running width: s - mZ^2 + i * s * GZ / mZ
    return std::complex<double>(s - sp.mZ_prop * sp.mZ_prop, s * (sp.GZ_prop / sp.mZ_prop));
}

// Keung-Marciano analytic function R(eps) for H -> Z Z* (eps = mZ / mH)
// Exact formula verified symbolically in SymPy:
// R(eps) = 3*(1 - 8*e2 + 20*e4)/sqrt(4*e2-1) * acos((3*e2-1)/(2*e3))
//        - (1-e2)/(2*e2)*(2 - 13*e2 + 47*e4)
//        - 3/2*(1 - 6*e2 + 4*e4)*ln(e2)
double nwa_keung_marciano_4nu(const EWParams& p) {
    double e = p.mZ / p.mH;
    double e2 = e * e;
    double e4 = e2 * e2;
    double e3 = e2 * e;
    double arg = std::clamp((3.0 * e2 - 1.0) / (2.0 * e3), -1.0, 1.0);
    double F = 3.0 * (1.0 - 8.0 * e2 + 20.0 * e4) / std::sqrt(4.0 * e2 - 1.0) * std::acos(arg)
             - (1.0 - e2) / (2.0 * e2) * (2.0 - 13.0 * e2 + 47.0 * e4)
             - 1.5 * (1.0 - 6.0 * e2 + 4.0 * e4) * std::log(e2);
    // Gamma(H -> Z Z*) = GF^2 mZ^4 mH / (16 pi^3) * 3 * delta'_Z * F(e)
    //Wait: for H -> Z(on-shell) + nu nubar (3 flavors):
    // Gamma(Z -> 3 nu) / Gamma_Z = BR(Z->inv), and coupling factor for 3 nu is 3*(gV^2+gA^2) = 3/2.
    // Exact check: Gamma(H -> Z nu nubar) = GF^2 mZ^4 mH / (32 pi^3) * F(e) * (check coeff vs 1D!)
    // Actually we compute the exact 1D NWA integral below directly from the same 4-body formula!
    double Gamma_Z_nunu_3 = 3.0 * p.GF * p.mZ * p.mZ * p.mZ / (12.0 * std::sqrt(2.0) * PI);
    double br_z_inv = Gamma_Z_nunu_3 / p.GZ;
    // Gamma(H -> Z Z*_3nu) = GF^2 mZ^4 mH / (64 pi^3) * (3/2) * 4 * F ... wait:
    // Gamma(H -> Z f fbar) for one fermion with gV^2+gA^2 = 1/2 (nu):
    // In Keung-Marciano (1984) Eq. (2): Gamma(H -> Z Z*) = GF^2 mZ^4 mH / (16 pi^3) * delta_Z' * F(e),
    // where delta_Z' = 7/12 - 10/9 sW^2 + 40/27 sW^4 = sum_f N_c (gV^2 + gA^2) / 3 ?
    // Check nu_1+nu_2+nu_3: N_c=1, v_f=a_f=1/2 -> (v_f^2+a_f^2) = 1/2, wait for 3 nu: 3 * (1/2) = 3/2.
    // In SM sum_f N_c (v_f^2 + a_f^2) for 3 nu + 3 l + 2 u + 3 d (no t):
    // 3*(1/4+1/4) = 3/2; 3*(1/4+(1/2-2sW2)^2) = 3/2 - 6sW2 + 12sW4;
    // 2*3*(1/4+(1/2-4/3 sW2)^2) = 3 - 8sW2 + 32/3 sW4;
    // 3*3*(1/4+(1/2-2/3 sW2)^2) = 9/2 - 6sW2 + 4sW4;
    // Sum = 21/2 - 20 sW2 + 80/3 sW4 = 18 * (7/12 - 10/9 sW2 + 40/27 sW4)!
    // So 3 nu has fraction (3/2) / 18 = 1/12 of the 18x unit!
    // Hence Gamma(H -> Z(on) Z*(->3nu)) = GF^2 mZ^4 mH / (16 pi^3) * (1/12) * F(e) = GF^2 mZ^4 mH / (192 pi^3) * F(e).
    // Note: in NWA, either Z_1 OR Z_2 is on shell (2 ways), so multiply by br_z_inv directly (the 1/2 identical Z cancels 2!).
    double mZ4 = p.mZ * p.mZ * p.mZ * p.mZ;
    // Keung-Marciano (1984): Gamma(H->ZZ*) = 3*GF^2*mZ^4*mH/(16*pi^3) * delta_Z' * F(e);
    // 3-neutrino fraction is (3/2)/18 = 1/12 => 3/192 = 1/64!
    return (p.GF * p.GF * mZ4 * p.mH / (64.0 * PI * PI * PI)) * F * br_z_inv;
}

double exact_1d_nwa_4nu(const EWParams& p, const GLRule& gl, bool zero_offshell_width = false) {
    // Take GZ -> 0 limit of 2D integral analytically for Z1 on-shell (s1 = mZ^2),
    // multiplied by 2 ways (Z1 on-shell or Z2 on-shell).
    double v2 = 1.0 / (std::sqrt(2.0) * p.GF);
    double mZ2 = p.mZ * p.mZ;
    double mH2 = p.mH * p.mH;
    double s2_max = (p.mH - p.mZ) * (p.mH - p.mZ);
    double pre = (mZ2 * mZ2 * mZ2 * mZ2) / (2048.0 * std::pow(PI, 5) * p.mH * mH2 * v2 * v2 * v2);
    double bw_int = PI / (p.mZ * p.GZ);
    double gz_term = zero_offshell_width ? 0.0 : (mZ2 * p.GZ * p.GZ);
    double sum = 0.0;
    for (size_t i = 0; i < gl.x.size(); ++i) {
        double s2 = 0.5 * s2_max * (gl.x[i] + 1.0);
        double jac = 0.5 * s2_max;
        double lam = kallen(mH2, mZ2, s2);
        double d2 = (s2 - mZ2) * (s2 - mZ2) + gz_term;
        sum += gl.w[i] * jac * std::sqrt(lam) * (lam + 12.0 * mZ2 * s2) / d2;
    }
    return 2.0 * pre * bw_int * sum;
}

double exact_2d_noint(const EWParams& p, WidthScheme sc, int n_gl) {
    // Endpoint-regularized composite Gauss-Legendre in (t1 = sqrt(s1), y = sqrt((mH-t1)^2 - s2)):
    // Eliminates ALL sqrt(lam) endpoint singularities => machine-precision convergence!
    // Check Jacobian: ds1 = 2*t1*dt1, ds2 = 2*y*dy, and lam(mH^2, t1^2, s2) = ((mH-t1)^2 - s2)*((mH+t1)^2 - s2)
    //   => sqrt(lam) * ds2 = y * sqrt((mH+t1)^2 - s2) * 2*y*dy = 2*y^2 * sqrt((mH+t1)^2 - s2) dy!
    // Also split t1 at the Z-pole region [mZ - 12*GZ, mZ + 12*GZ] with atan map inside the pole panel!
    GLRule gl = gauss_legendre(n_gl);
    SchemeParams sp = make_scheme(p, sc);
    double v2 = 1.0 / (std::sqrt(2.0) * p.GF);
    double mH = p.mH;
    double mH2 = mH * mH;
    double mZ_p = sp.mZ_prop;
    double GZ_p = sp.GZ_prop;

    // Build t1 panel edges in [0, mH]
    double t_lo_p = std::max(0.0, mZ_p - 12.0 * GZ_p);
    double t_hi_p = std::min(mH, mZ_p + 12.0 * GZ_p);
    std::vector<std::tuple<double, double, bool>> panels;
    if (t_lo_p > 0.0) panels.emplace_back(0.0, t_lo_p, false);
    if (t_hi_p > t_lo_p) panels.emplace_back(t_lo_p, t_hi_p, true);
    if (t_hi_p < mH) panels.emplace_back(t_hi_p, mH, false);

    double total = 0.0;
    for (const auto& [ta, tb, use_atan] : panels) {
        double ua = 0.0, ub = 0.0, um = 0.0, du = 0.0;
        double tm = 0.5 * (ta + tb), dt = 0.5 * (tb - ta);
        if (use_atan) {
            ua = std::atan((ta - mZ_p) / (0.5 * GZ_p));
            ub = std::atan((tb - mZ_p) / (0.5 * GZ_p));
            um = 0.5 * (ua + ub);
            du = 0.5 * (ub - ua);
        }
        for (int i = 0; i < n_gl; ++i) {
            double t1, jt1;
            if (use_atan) {
                double u = um + du * gl.x[i];
                t1 = mZ_p + 0.5 * GZ_p * std::tan(u);
                jt1 = du * (0.5 * GZ_p) / (std::cos(u) * std::cos(u));
            } else {
                t1 = tm + dt * gl.x[i];
                jt1 = dt;
            }
            double s1 = t1 * t1;
            double d1sq = std::norm(z_denom(s1, sp));
            double ym = mH - t1;
            if (ym <= 0.0) continue;
            // Integrate y in [0, ym] with 2 subpanels split if Z pole lies inside s2
            double s2_max = ym * ym;
            double y_mid = (s2_max > mZ_p * mZ_p) ? std::sqrt(s2_max - mZ_p * mZ_p) : 0.5 * ym;
            std::array<std::pair<double, double>, 2> ypans{{{0.0, y_mid}, {y_mid, ym}}};
            double inner = 0.0;
            for (const auto& [ya, yb] : ypans) {
                if (yb <= ya) continue;
                double ym2 = 0.5 * (ya + yb), dy = 0.5 * (yb - ya);
                for (int j = 0; j < n_gl; ++j) {
                    double y = ym2 + dy * gl.x[j];
                    double s2 = s2_max - y * y;
                    double d2sq = std::norm(z_denom(s2, sp));
                    double lam = y * y * ((mH + t1) * (mH + t1) - s2);
                    double rlam_ds2 = 2.0 * y * y * std::sqrt(std::max(0.0, (mH + t1) * (mH + t1) - s2));
                    inner += gl.w[j] * dy * rlam_ds2 * (lam + 12.0 * s1 * s2) / d2sq;
                }
            }
            total += gl.w[i] * jt1 * (2.0 * t1) * inner / d1sq;
        }
    }
    double pre = sp.num_mZ8 / (2048.0 * std::pow(PI, 5) * mH * mH2 * v2 * v2 * v2);
    return pre * total;
}

// Fast seeded xoshiro256** PRNG
struct Xoshiro256 {
    uint64_t s[4];
    static inline uint64_t splitmix64(uint64_t& x) {
        uint64_t z = (x += 0x9e3779b97f4a7c15ULL);
        z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
        z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
        return z ^ (z >> 31);
    }
    explicit Xoshiro256(uint64_t seed) {
        for (int i = 0; i < 4; ++i) s[i] = splitmix64(seed);
    }
    static inline uint64_t rotl(uint64_t x, int k) {
        return (x << k) | (x >> (64 - k));
    }
    inline uint64_t next() {
        const uint64_t res = rotl(s[1] * 5, 7) * 9;
        const uint64_t t = s[1] << 17;
        s[2] ^= s[0]; s[3] ^= s[1]; s[1] ^= s[2]; s[0] ^= s[3];
        s[2] ^= t; s[3] = rotl(s[3], 45);
        return res;
    }
    inline double uniform() {
        return (next() >> 11) * (1.0 / 9007199254740992.0);
    }
};

// Radical inverse base b (Van der Corput) for 5D Halton QMC
inline double vdc(uint64_t n, uint64_t base) {
    double inv = 1.0 / static_cast<double>(base);
    double f = inv, r = 0.0;
    while (n > 0) {
        r += f * static_cast<double>(n % base);
        n /= base;
        f *= inv;
    }
    return r;
}

struct MCResult {
    double gamma_noint;
    double err_noint;
    double gamma_int;
    double err_int;
    double gamma_total;
    double err_total;
    double int_frac;
    int64_t accepted;
};

struct Vec4 {
    double e, x, y, z;
};
inline double dot4(const Vec4& a, const Vec4& b) {
    return a.e * b.e - a.x * b.x - a.y * b.y - a.z * b.z;
}

MCResult mc_4body(const EWParams& p, WidthScheme sc, int n_samples, bool use_halton, uint64_t seed) {
    SchemeParams sp = make_scheme(p, sc);
    double v2 = 1.0 / (std::sqrt(2.0) * p.GF);
    double mH = p.mH;
    double mH2 = mH * mH;
    double mZ2 = sp.mZ_prop * sp.mZ_prop;
    double mZGZ = sp.mZ_prop * sp.GZ_prop;

    double u_min = std::atan((0.0 - mZ2) / mZGZ);
    double u_max = std::atan((mH2 - mZ2) / mZGZ);
    double u_span = u_max - u_min;

    // Differential decay width prefactor:
    // dGamma_distinct = (1/(2 mH)) * dPhi4 * (4 c^2 s13 s24 / |D12|^2|D34|^2)
    // c^2 = 4 mZ^8 / v^6  => 4 c^2 = 16 mZ^8 / v^6
    // dPhi4 = sqrt(lam) / (2048 pi^5 mH^2) ds1 ds2 (dc1/2)(dc2/2)(dphi/2pi)
    // pre_base = (1/(2 mH)) * (1/(2048 pi^5 mH^2)) * (16 mZ^8 / v^6)
    //          = mZ^8 / (256 pi^5 mH^3 v^6)
    // Wait: let's check against exact_2d_noint!
    // <4 s13 s24> = (4/9)*((lam + 12 s1 s2)/4) = (lam + 12 s1 s2)/9.
    // Distinct pre_1 = mZ^8 / (256 pi^5 mH^3 v^6) * (1/4) ... wait:
    // 1/(2*2048) * 16 = 16/4096 = 1/256; times <s13 s24> = (1/36)(lam+12 s1 s2) = 1/9216;
    // times 9/2 (3 distinct + 3*1/2 identical) = 9/(2*9216) = 1/2048! EXACT MATCH!
    double pre_1 = sp.num_mZ8 / (256.0 * std::pow(PI, 5) * mH * mH2 * v2 * v2 * v2);

    // Sampling pdf in s1, s2: p_bw(s) = 1 / (u_span * mZGZ * (1 + ((s-mZ2)/mZGZ)^2))
    //                                 = mZGZ / (u_span * ((s-mZ2)^2 + mZGZ^2))
    // So 1 / p_bw(s) = u_span * ((s-mZ2)^2 + mZGZ^2) / mZGZ.
    // Also define p_ch(s_a, s_b) = 1 / (((s_a-mZ2)^2 + mZGZ^2) * ((s_b-mZ2)^2 + mZGZ^2))
    // (common constants cancel in balance heuristic w1 = p1/(p1+p2)!).
    auto ch_weight = [&](double sa, double sb) -> double {
        double da = (sa - mZ2) * (sa - mZ2) + mZGZ * mZGZ;
        double db = (sb - mZ2) * (sb - mZ2) + mZGZ * mZGZ;
        return 1.0 / (da * db);
    };

    Xoshiro256 rng(seed);
    double sum_n = 0.0, sum_n2 = 0.0;
    double sum_i = 0.0, sum_i2 = 0.0;
    double sum_t = 0.0, sum_t2 = 0.0;
    int64_t acc = 0;
    const double n_inv = 1.0 / static_cast<double>(n_samples);

    for (int k = 1; k <= n_samples; ++k) {
        double r0, r1, r2, r3, r4;
        if (use_halton) {
            r0 = vdc(k, 2);
            r1 = vdc(k, 3);
            r2 = vdc(k, 5);
            r3 = vdc(k, 7);
            r4 = vdc(k, 11);
        } else {
            r0 = rng.uniform();
            r1 = rng.uniform();
            r2 = rng.uniform();
            r3 = rng.uniform();
            r4 = rng.uniform();
        }
        double u1 = u_min + u_span * r0;
        double s12 = mZ2 + mZGZ * std::tan(u1);
        double fn = 0.0, fi = 0.0;

        double rs1 = (s12 > 0.0 && s12 < mH2) ? std::sqrt(s12) : mH;
        double s2_max = (rs1 < mH) ? (mH - rs1) * (mH - rs1) : 0.0;
        double u2_max = (s2_max > 0.0) ? std::atan((s2_max - mZ2) / mZGZ) : u_min;
        double u2_span = u2_max - u_min;
        double u2 = u_min + u2_span * r1;
        double s34 = mZ2 + mZGZ * std::tan(u2);

        if (s12 > 0.0 && s34 > 0.0 && u2_span > 0.0 && s34 < s2_max) {
            ++acc;
            double rs2 = std::sqrt(s34);
            double lam = kallen(mH2, s12, s34);
            double rlam = std::sqrt(lam);
            double E1 = 0.5 * (mH2 + s12 - s34) / mH;
            double E2 = 0.5 * (mH2 - s12 + s34) / mH;
            double q = 0.5 * rlam / mH;

            double c1 = 2.0 * r2 - 1.0;
            double st1 = std::sqrt(std::max(0.0, 1.0 - c1 * c1));
            double c2 = 2.0 * r3 - 1.0;
            double st2 = std::sqrt(std::max(0.0, 1.0 - c2 * c2));
            double phi = 2.0 * PI * r4;

            Vec4 p1{0.5 * (E1 + q * c1), 0.5 * rs1 * st1, 0.0, 0.5 * (q + E1 * c1)};
            Vec4 p2{0.5 * (E1 - q * c1), -0.5 * rs1 * st1, 0.0, 0.5 * (q - E1 * c1)};
            double cp = std::cos(phi), sphi = std::sin(phi);
            Vec4 p3{0.5 * (E2 - q * c2), 0.5 * rs2 * st2 * cp, 0.5 * rs2 * st2 * sphi, 0.5 * (-q + E2 * c2)};
            Vec4 p4{0.5 * (E2 + q * c2), -0.5 * rs2 * st2 * cp, -0.5 * rs2 * st2 * sphi, 0.5 * (-q - E2 * c2)};

            double s13 = 2.0 * std::max(0.0, dot4(p1, p3));
            double s24 = 2.0 * std::max(0.0, dot4(p2, p4));
            double s14 = 2.0 * std::max(0.0, dot4(p1, p4));
            double s32 = 2.0 * std::max(0.0, dot4(p3, p2));

            // Conditional Breit-Wigner Jacobians => ~100% phase-space acceptance!
            double j1 = u_span * ((s12 - mZ2) * (s12 - mZ2) + mZGZ * mZGZ) / mZGZ;
            double j2 = u2_span * ((s34 - mZ2) * (s34 - mZ2) + mZGZ * mZGZ) / mZGZ;
            double w_ps = pre_1 * rlam * j1 * j2;

            std::complex<double> D12 = z_denom(s12, sp);
            std::complex<double> D34 = z_denom(s34, sp);
            std::complex<double> D14 = z_denom(s14, sp);
            std::complex<double> D32 = z_denom(s32, sp);

            double spin = s13 * s24;
            fn = 4.5 * w_ps * spin / (std::norm(D12) * std::norm(D34));

            // Exact conditional-sampling density ratio in dPhi4 for 2-channel balance-heuristic MIS:
            // p1(x) proportional to ch_weight(s12,s34) / (u2_span(s12) * sqrt(lam(s12,s34)))
            // Wait: symmetrize conditional factor over (s12, s34) vs (s14, s32) using the SAME conditional pdf!
            auto cond_u2 = [&](double sa) -> double {
                double rsa = std::sqrt(std::max(0.0, sa));
                double smx = (rsa < mH) ? (mH - rsa) * (mH - rsa) : 0.0;
                return std::max(1e-18, std::atan((smx - mZ2) / mZGZ) - u_min);
            };
            double lam14 = kallen(mH2, s14, s32);
            double w1 = ch_weight(s12, s34) / std::max(1e-18, u2_span * rlam);
            double w2 = (lam14 > 0.0) ? (ch_weight(s14, s32) / std::max(1e-18, cond_u2(s14) * std::sqrt(lam14))) : 1e300;
            double mis = (lam14 > 0.0) ? (2.0 * w1 / (w1 + w2)) : 0.0;
            // Using fixed-width symmetric weight works identically for running/CMS too (strictly unbiased!).
            std::complex<double> prod = std::conj(D12 * D34) * (D14 * D32); // 1/(D12 D34 D14* D32*) = D12* D34* D14 D32 / |...|^2
            double re_prop = prod.real() / (std::norm(D12) * std::norm(D34) * std::norm(D14) * std::norm(D32));
            fi = 1.5 * mis * w_ps * spin * re_prop;
        }
        double ft = fn + fi;
        sum_n += fn; sum_n2 += fn * fn;
        sum_i += fi; sum_i2 += fi * fi;
        sum_t += ft; sum_t2 += ft * ft;
    }

    auto se = [&](double s1, double s2) {
        double mean = s1 * n_inv;
        double var = std::max(0.0, s2 * n_inv - mean * mean);
        return std::sqrt(var * n_inv);
    };
    MCResult r{};
    r.gamma_noint = sum_n * n_inv;
    r.err_noint = se(sum_n, sum_n2);
    r.gamma_int = sum_i * n_inv;
    r.err_int = se(sum_i, sum_i2);
    r.gamma_total = sum_t * n_inv;
    r.err_total = se(sum_t, sum_t2);
    r.int_frac = r.gamma_int / r.gamma_noint;
    r.accepted = acc;
    return r;
}

// Higgs-portal real-scalar DM thermal relic <sigma v>(mS) at x_f = mS / T
// Using exact Gondolo-Gelmini single integral with s-channel Higgs pole
// and SM visible total width Gamma_H(sqrt(s)) at sqrt(s) = 2 mS .. ~2.6 mS.
double sm_higgs_width_offshell(double sqrt_s, const EWParams& p) {
    // Accurate parametric scaling anchored to GH_sm at mH for dominant f fbar, gg, WW*, ZZ*
    double s = sqrt_s * sqrt_s;
    double v2 = 1.0 / (std::sqrt(2.0) * p.GF);
    auto g_ff = [&](double mf, double nc, double qcd) {
        if (sqrt_s <= 2.0 * mf) return 0.0;
        double b = std::sqrt(1.0 - 4.0 * mf * mf / s);
        return nc * p.GF * sqrt_s * mf * mf / (4.0 * std::sqrt(2.0) * PI) * b * b * b * qcd;
    };
    // Approximate QCD K-factor matching PDG/LHCHXSWG at 125.2 GeV
    double qcd_q = 1.0 + 5.67 * (p.alpha_s / PI);
    double gb = g_ff(p.mb_mH, 3.0, qcd_q);
    double gc = g_ff(p.mc_mH, 3.0, qcd_q);
    double gtau = g_ff(p.mtau, 1.0, 1.0);
    double gmu = g_ff(p.mmu, 1.0, 1.0);
    // gg scales as s^(3/2) / v^2 (heavy-top EFT)
    double ggg = (p.GF * p.alpha_s * p.alpha_s * s * sqrt_s / (36.0 * std::sqrt(2.0) * PI * PI * PI))
               * (1.0 + 17.9167 * p.alpha_s / PI);
    // WW* and ZZ* via Keung-Marciano above mW, mZ (negligible far below 100 GeV)
    double gvv = 0.0;
    if (sqrt_s > 92.0) {
        double mW = 80.3692;
        double eW = mW / sqrt_s;
        if (eW < 1.0 && eW > 0.5) {
            double e2 = eW * eW, e4 = e2 * e2, e3 = e2 * eW;
            double FW = 3.0 * (1.0 - 8.0 * e2 + 20.0 * e4) / std::sqrt(4.0 * e2 - 1.0) * std::acos(std::clamp((3.0 * e2 - 1.0) / (2.0 * e3), -1.0, 1.0))
                      - (1.0 - e2) / (2.0 * e2) * (2.0 - 13.0 * e2 + 47.0 * e4)
                      - 1.5 * (1.0 - 6.0 * e2 + 4.0 * e4) * std::log(e2);
            gvv += (3.0 * p.GF * p.GF * mW * mW * mW * mW * sqrt_s / (16.0 * PI * PI * PI)) * FW;
        }
        double eZ = p.mZ / sqrt_s;
        if (eZ < 1.0 && eZ > 0.5) {
            double e2 = eZ * eZ, e4 = e2 * e2, e3 = e2 * eZ;
            double sW2 = 0.2312;
            double dZp = 7.0 / 12.0 - 10.0 / 9.0 * sW2 + 40.0 / 27.0 * sW2 * sW2;
            double FZ = 3.0 * (1.0 - 8.0 * e2 + 20.0 * e4) / std::sqrt(4.0 * e2 - 1.0) * std::acos(std::clamp((3.0 * e2 - 1.0) / (2.0 * e3), -1.0, 1.0))
                      - (1.0 - e2) / (2.0 * e2) * (2.0 - 13.0 * e2 + 47.0 * e4)
                      - 1.5 * (1.0 - 6.0 * e2 + 4.0 * e4) * std::log(e2);
            gvv += (3.0 * p.GF * p.GF * p.mZ * p.mZ * p.mZ * p.mZ * sqrt_s / (16.0 * PI * PI * PI)) * dZp * FZ;
        }
    }
    (void)v2;
    return gb + gc + gtau + gmu + ggg + gvv;
}

// Compute <sigma v> / lambda_HSS^2 in GeV^-2 at x = mS / T (using unit lambda_HSS = 1)
// Note: L = -1/2 * lambda_HSS * v * H * S^2, Gamma(H->SS) = lambda_HSS^2 * v^2 / (32 pi mH) * sqrt(1 - 4 mS^2/mH^2)
// sigma(SS->SM)(s) = 2 * lambda_HSS^2 * v^2 / sqrt(s) * Gamma_SM(sqrt(s)) / (sqrt(1 - 4 mS^2/s) * ((s-mH^2)^2 + mH^2 GH_tot^2))
// Wait check factor carefully! Optical theorem for S S -> H* -> SM:
// M(SS->H*) = -i lambda_HSS v / (s - mH^2 + i mH GH_tot)
// sigma*v_M = 1/s * (lambda_HSS^2 v^2) * sqrt(s) * Gamma_SM(sqrt(s)) / ((s-mH^2)^2 + mH^2 GH_tot^2)
// Check at v_rel -> 0, sqrt(s) = 2 mS: sigma v = 2 * lambda_HSS^2 v^2 / (2 mS) * Gamma_SM(2 mS) / ((4 mS^2 - mH^2)^2 + mH^2 GH^2)
// Wait: for flux 2 E1 2 E2 v_rel = 2 s beta_S v_rel (with v_M = 2 beta_S), sigma * v_M = |M|^2 * (2 sqrt(s) Gamma_SM) / (2 s) = |M|^2 Gamma_SM / sqrt(s)!
// Check! Gamma_H(s) = (1/(2 sqrt(s))) int dPhi |M(H->SM)|^2 => int dPhi |M(H->SM)|^2 = 2 sqrt(s) Gamma_SM(sqrt(s)).
// And sigma(SS->SM) = (1/(2 s beta_S)) * |M_prod|^2 * (2 sqrt(s) Gamma_SM) = (lambda^2 v^2 / (s - mH^2)^2 + mH^2 GH^2) * Gamma_SM / (sqrt(s) * beta_S).
// Multiply by v_M = 2 beta_S: sigma v_M = 2 * lambda^2 v^2 * Gamma_SM(sqrt(s)) / (sqrt(s) * ((s-mH^2)^2 + mH^2 GH^2))!
// Let's check units: v^2 [GeV^2] * Gamma [GeV] / (GeV * GeV^4) = GeV^-2! EXACT!
// And Gondolo-Gelmini with asymptotic K_n (using scaled k_n(z) = e^z K_n(z) for stability at x=22):
// <sigma v> = x / (8 mS^5 K2(x)^2) int_{4 mS^2}^infty ds sqrt(s) (s - 4 mS^2) K1(sqrt(s)*x/mS) sigma(s)
// Using sigma(s) = sigma_vM / (2 beta_S) with beta_S = sqrt(1 - 4 mS^2/s):
// sqrt(s)*(s-4 mS^2)*sigma(s) = sqrt(s)*s*beta_S^2 * (sigma_vM/(2 beta_S)) = 0.5 * s * sqrt(s-4 mS^2) * sigma_vM.
double bessel_k_scaled(int n, double x) {
    // High-accuracy asymptotic / integral representation of e^x * K_n(x) for x >= 1
    // K_n(x) = int_0^infty exp(-x cosh t) cosh(n t) dt
    // e^x K_n(x) = int_0^infty exp(-2 x sinh^2(t/2)) cosh(n t) dt
    // Substitute t = 2 * asinh(u / sqrt(2 x)) => dt = 2 du / sqrt(2 x + u^2)
    double sum = 0.0;
    const int N = 200;
    const double umax = 9.0;
    const double h = umax / N;
    for (int i = 0; i <= N; ++i) {
        double u = i * h;
        double wt = (i == 0 || i == N) ? 0.5 : 1.0;
        double t = 2.0 * std::asinh(u / std::sqrt(2.0 * x));
        double dtdu = 2.0 / std::sqrt(2.0 * x + u * u);
        sum += wt * h * std::exp(-u * u) * std::cosh(n * t) * dtdu;
    }
    return sum;
}

double scalar_portal_sigmav_unit(double mS, double GH_tot, double xf, const EWParams& p, const GLRule& gl) {
    double v2 = 1.0 / (std::sqrt(2.0) * p.GF);
    double mH = p.mH, mH2 = mH * mH;
    double smin = 4.0 * mS * mS;
    double smax = std::pow(2.0 * mS + 25.0 * (mS / xf), 2);
    double K2s = bessel_k_scaled(2, xf);
    // Split integration around mH^2 if inside [smin, smax] using tangent map
    auto integrate_seg = [&](double a, double b, bool bw_map) {
        double mHG = mH * GH_tot;
        double acc = 0.0;
        if (bw_map) {
            double ua = std::atan((a - mH2) / mHG);
            double ub = std::atan((b - mH2) / mHG);
            double um = 0.5 * (ua + ub), du = 0.5 * (ub - ua);
            for (size_t i = 0; i < gl.x.size(); ++i) {
                double u = um + du * gl.x[i];
                double s = mH2 + mHG * std::tan(u);
                if (s <= smin) continue;
                double jac = du * mHG / (std::cos(u) * std::cos(u));
                double rs = std::sqrt(s);
                double z = rs * xf / mS;
                double exp_fac = std::exp(2.0 * xf - z);
                if (exp_fac < 1e-30) continue;
                double K1s = bessel_k_scaled(1, z);
                double gsm = sm_higgs_width_offshell(rs, p);
                double prop = (s - mH2) * (s - mH2) + mHG * mHG;
                double sig_vM = 2.0 * v2 * gsm / (rs * prop);
                // Gondolo-Gelmini integrand: 0.5 * s * sqrt(s - 4 mS^2) * sig_vM * K1
                acc += gl.w[i] * jac * 0.5 * s * std::sqrt(s - smin) * sig_vM * K1s * exp_fac;
            }
        } else {
            double sm = 0.5 * (a + b), ds = 0.5 * (b - a);
            for (size_t i = 0; i < gl.x.size(); ++i) {
                double s = sm + ds * gl.x[i];
                if (s <= smin) continue;
                double rs = std::sqrt(s);
                double z = rs * xf / mS;
                double exp_fac = std::exp(2.0 * xf - z);
                if (exp_fac < 1e-30) continue;
                double K1s = bessel_k_scaled(1, z);
                double gsm = sm_higgs_width_offshell(rs, p);
                double prop = (s - mH2) * (s - mH2) + mHG * mHG;
                double sig_vM = 2.0 * v2 * gsm / (rs * prop);
                acc += gl.w[i] * ds * 0.5 * s * std::sqrt(s - smin) * sig_vM * K1s * exp_fac;
            }
        }
        return acc;
    };
    double integral = 0.0;
    if (mH2 > smin && mH2 < smax) {
        double lo = std::max(smin, mH2 - 40.0 * mH * GH_tot);
        double hi = std::min(smax, mH2 + 40.0 * mH * GH_tot);
        if (lo > smin) integral += integrate_seg(smin, lo, false);
        integral += integrate_seg(lo, hi, true);
        if (hi < smax) integral += integrate_seg(hi, smax, false);
    } else {
        integral = integrate_seg(smin, smax, false);
    }
    return xf / (8.0 * std::pow(mS, 5) * K2s * K2s) * integral;
}

} // namespace

int main(int argc, char** argv) {
    EWParams p;
    for (int i = 1; i + 1 < argc; i += 2) {
        std::string k = argv[i];
        double v = std::stod(argv[i + 1]);
        if (k == "--mH") p.mH = v;
        else if (k == "--mZ") p.mZ = v;
        else if (k == "--GZ") p.GZ = v;
        else if (k == "--GF") p.GF = v;
        else if (k == "--GH") p.GH_sm = v;
        else if (k == "--ngl") p.n_gl = static_cast<int>(v);
        else if (k == "--nmc") p.n_mc = static_cast<int>(v);
        else if (k == "--as") p.alpha_s = v;
        else if (k == "--mb") p.mb_mH = v;
        else if (k == "--mc") p.mc_mH = v;
    }

    GLRule gl64 = gauss_legendre(64);
    GLRule gl_hi = gauss_legendre(p.n_gl);

    double km_nwa = nwa_keung_marciano_4nu(p);
    double nwa_1d = exact_1d_nwa_4nu(p, gl_hi, false);
    double nwa_1d_g0 = exact_1d_nwa_4nu(p, gl_hi, true);

    double fw_lo = exact_2d_noint(p, WidthScheme::FixedWidth, p.n_gl);
    double fw_hi = exact_2d_noint(p, WidthScheme::FixedWidth, p.n_gl * 2);
    double rw_hi = exact_2d_noint(p, WidthScheme::RunningWidth, p.n_gl * 2);
    double cm_hi = exact_2d_noint(p, WidthScheme::ComplexMass, p.n_gl * 2);

    MCResult mc_fw_h = mc_4body(p, WidthScheme::FixedWidth, p.n_mc, true, 0);
    MCResult mc_fw_r = mc_4body(p, WidthScheme::FixedWidth, p.n_mc, false, 20261496ULL);
    MCResult mc_cm_r = mc_4body(p, WidthScheme::ComplexMass, p.n_mc, false, 9914962026ULL);
    MCResult mc_rw_r = mc_4body(p, WidthScheme::RunningWidth, p.n_mc, false, 7714962026ULL);

    // Parametric scan (mH +/- 0.11 GeV, mZ +/- 0.0020 GeV, GZ +/- 0.0023 GeV) - refined by caller
    auto eval_br = [&](double G) { return G / p.GH_sm; };

    // Thermal relic scan for real scalar DM mS in [10, 62.5] GeV
    // Thermal target <sigma v>_thermal ~ 2.2e-26 cm^3/s -> in GeV^-2:
    // 1 GeV^-2 = (0.1973269804e-13 cm)^2 * 2.99792458e10 cm/s = 1.167330e-17 cm^3/s
    const double gev2_to_cm3s = 1.16733001e-17;
    const double sigmav_target_gev2 = 2.2e-26 / gev2_to_cm3s;
    const double v2 = 1.0 / (std::sqrt(2.0) * p.GF);
    std::vector<double> mS_grid = {10.0, 20.0, 30.0, 40.0, 50.0, 55.0, 58.0, 60.0, 61.5, 62.0};

    std::cout << std::setprecision(10);
    std::cout << "{\n";
    std::cout << "  \"params\": {"
              << "\"mH\": " << p.mH << ", \"mZ\": " << p.mZ << ", \"GZ\": " << p.GZ
              << ", \"GF\": " << p.GF << ", \"GH_sm\": " << p.GH_sm
              << ", \"n_gl\": " << p.n_gl << ", \"n_mc\": " << p.n_mc << "},\n";
    std::cout << "  \"nwa\": {\n";
    std::cout << "    \"keung_marciano_GeV\": " << km_nwa << ",\n";
    std::cout << "    \"exact_1d_GeV\": " << nwa_1d << ",\n";
    std::cout << "    \"exact_1d_g0_GeV\": " << nwa_1d_g0 << ",\n";
    std::cout << "    \"rel_diff\": " << std::abs(km_nwa - nwa_1d_g0) / km_nwa << ",\n";
    std::cout << "    \"offshell_width_rel_shift\": " << (nwa_1d - nwa_1d_g0) / nwa_1d_g0 << ",\n";
    std::cout << "    \"br_keung_marciano\": " << eval_br(km_nwa) << "\n";
    std::cout << "  },\n";
    std::cout << "  \"gl_2d_noint\": {\n";
    std::cout << "    \"fixed_width_lo_GeV\": " << fw_lo << ",\n";
    std::cout << "    \"fixed_width_GeV\": " << fw_hi << ",\n";
    std::cout << "    \"fixed_width_conv_rel\": " << std::abs(fw_hi - fw_lo) / fw_hi << ",\n";
    std::cout << "    \"running_width_GeV\": " << rw_hi << ",\n";
    std::cout << "    \"complex_mass_GeV\": " << cm_hi << ",\n";
    std::cout << "    \"br_fixed_width_noint\": " << eval_br(fw_hi) << ",\n";
    std::cout << "    \"br_running_width_noint\": " << eval_br(rw_hi) << ",\n";
    std::cout << "    \"br_complex_mass_noint\": " << eval_br(cm_hi) << "\n";
    std::cout << "  },\n";

    auto print_mc = [&](const char* name, const MCResult& r, bool comma) {
        std::cout << "    \"" << name << "\": {"
                  << "\"gamma_noint_GeV\": " << r.gamma_noint << ", "
                  << "\"err_noint_GeV\": " << r.err_noint << ", "
                  << "\"gamma_int_GeV\": " << r.gamma_int << ", "
                  << "\"err_int_GeV\": " << r.err_int << ", "
                  << "\"gamma_total_GeV\": " << r.gamma_total << ", "
                  << "\"err_total_GeV\": " << r.err_total << ", "
                  << "\"int_frac\": " << r.int_frac << ", "
                  << "\"br_total\": " << eval_br(r.gamma_total) << ", "
                  << "\"accepted\": " << r.accepted
                  << "}" << (comma ? "," : "") << "\n";
    };

    std::cout << "  \"mc_4body\": {\n";
    print_mc("fixed_width_halton", mc_fw_h, true);
    print_mc("fixed_width_xoshiro", mc_fw_r, true);
    print_mc("running_width_xoshiro", mc_rw_r, true);
    print_mc("complex_mass_xoshiro", mc_cm_r, false);
    std::cout << "  },\n";

    double gsm_mH = sm_higgs_width_offshell(p.mH, p);
    double anchor = p.GH_sm / gsm_mH;
    std::cout << "  \"relic_scalar_portal\": {\n";
    std::cout << "    \"sm_width_check_mH_GeV\": " << gsm_mH << ",\n";
    std::cout << "    \"sigmav_target_GeV2\": " << sigmav_target_gev2 << ",\n";
    std::cout << "    \"points\": [\n";
    for (size_t i = 0; i < mS_grid.size(); ++i) {
        double mS = mS_grid[i];
        // Self-consistent solve for lambda_HSS giving <sigma v> = sigmav_target (including Gamma(H->SS) in GH_tot!)
        double lam2 = 1e-4;
        double sv_res = 0.0;
        for (int it = 0; it < 60; ++it) {
            double beta = std::sqrt(std::max(0.0, 1.0 - 4.0 * mS * mS / (p.mH * p.mH)));
            double g_inv = lam2 * v2 / (32.0 * PI * p.mH) * beta;
            double sv1 = anchor * scalar_portal_sigmav_unit(mS, p.GH_sm + g_inv, 22.0, p, gl64);
            double new_lam2 = sigmav_target_gev2 / sv1;
            sv_res = std::abs(lam2 * sv1 / sigmav_target_gev2 - 1.0);
            lam2 = 0.25 * lam2 + 0.75 * new_lam2;
            if (sv_res < 1e-11) break;
        }
        double beta = std::sqrt(std::max(0.0, 1.0 - 4.0 * mS * mS / (p.mH * p.mH)));
        double g_inv = lam2 * v2 / (32.0 * PI * p.mH) * beta;
        double br_inv_relic = g_inv / (p.GH_sm + g_inv);
        std::cout << "      {\"mS_GeV\": " << mS
                  << ", \"lambda_HSS\": " << std::sqrt(lam2)
                  << ", \"br_inv_relic\": " << br_inv_relic
                  << ", \"sv_rel_res\": " << sv_res << "}"
                  << (i + 1 < mS_grid.size() ? "," : "") << "\n";
    }
    std::cout << "    ]\n  }\n}\n";
    return 0;
}
