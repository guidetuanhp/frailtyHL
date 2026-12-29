#pragma once

#include "fhl_core_cpp.h"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <string>
#include <utility>
#include <vector>

namespace fhl::aft {

using fhl::DoubleDouble;

constexpr double kTwoPi = 6.283185307179586476925286766559;
constexpr double kHalfLog2Pi = 0.9189385332046727417803297364056;
constexpr double kInvSqrt2 = 0.70710678118654752440084436210485;

inline std::size_t sz(int k) noexcept { return static_cast<std::size_t>(k); }
inline double log_surv_norm(double x) noexcept;

// Thread-safe inverse Mills ratio jet: V(x) = phi(x)/(1-Phi(x)), xi(x) = V(V-x), and xi'(x).
inline void mills_jet(double x, double &v_out, double &xi_out, double *dxi_out) noexcept {
    if (x <= 4.0) {
        if (x < -38.5) {
            v_out = 0.0;
            xi_out = 0.0;
            if (dxi_out) *dxi_out = 0.0;
            return;
        }
        const double log_phi = -kHalfLog2Pi - 0.5 * x * x;
        const double vm = std::exp(log_phi - log_surv_norm(x));
        if (vm == 0.0 || !std::isfinite(vm)) {
            v_out = 0.0;
            xi_out = 0.0;
            if (dxi_out) *dxi_out = 0.0;
            return;
        }
        const double xim = vm * (vm - x);
        v_out = vm;
        xi_out = xim;
        if (dxi_out) *dxi_out = (2.0 * vm - x) * xim - vm;
        return;
    }

    if (x <= 18.0) {
        double u_cf = 0.0;
        for (int k = 60; k >= 4; --k) u_cf = static_cast<double>(k) / (x + u_cf);
        const double c3 = 3.0 / (x + u_cf);
        const double c2 = 2.0 / (x + c3);
        const double r = 1.0 / (x + c2);
        const double vm = x + r;
        v_out = vm;
        xi_out = vm * r;
        if (dxi_out) *dxi_out = r * (c2 * c3 - 3.0 * r * c2 + 2.0 * r * r);
        return;
    }

    static constexpr double b_coef[12] = {
        1.0, -2.0, 10.0, -74.0, 706.0, -8162.0,
        110410.0, -1708394.0, 29752066.0, -576037442.0,
        12277827850.0, -285764591114.0
    };
    static constexpr double xi_coef[11] = {
        -1.0, 6.0, -50.0, 518.0, -6354.0, 89782.0,
        -1435330.0, 25625910.0, -505785122.0,
        10944711398.0, -257834384850.0
    };
    const double z = 1.0 / (x * x);
    double pv = b_coef[11];
    for (int k = 10; k >= 0; --k) pv = b_coef[k] + z * pv;
    v_out = x + pv / x;

    double pxi = xi_coef[10];
    for (int k = 9; k >= 0; --k) pxi = xi_coef[k] + z * pxi;
    xi_out = 1.0 + z * pxi;
    if (dxi_out) {
        double pxip = -22.0 * xi_coef[10];
        for (int k = 9; k >= 0; --k) pxip = (-2.0 * static_cast<double>(k + 1)) * xi_coef[k] + z * pxip;
        *dxi_out = pxip / (x * x * x);
    }
}

// Thread-safe log(1 - Phi(x)) = log(Phi(-x)) without underflow or negative-tail loss.
inline double log_surv_norm(double x) noexcept {
    if (x < -4.0) {
        double vm = 0.0, xim = 0.0;
        mills_jet(-x, vm, xim, nullptr);
        return std::log1p(-std::exp(-kHalfLog2Pi - 0.5 * x * x) / vm);
    }
    if (x <= 0.0) return std::log1p(-0.5 * std::erfc(-x * kInvSqrt2));
    if (x <= 4.0) return std::log(0.5 * std::erfc(x * kInvSqrt2));
    double vm = 0.0, xim = 0.0;
    mills_jet(x, vm, xim, nullptr);
    return -kHalfLog2Pi - 0.5 * x * x - std::log(vm);
}

inline void check_finite_vec(const double *v, std::size_t len, const char *name, const char *fn_name) {
    for (std::size_t i = 0; i < len; ++i) {
        if (!std::isfinite(v[i])) {
            fhl::throw_error("%s contains non-finite values in %s", name, fn_name);
        }
    }
}

// Fast scale trigger for mlmfit QR preconditioning.
inline bool need_precond(int nn, int pp, const double *x) noexcept {
    const std::size_t tot = sz(nn) * sz(pp);
    for (std::size_t idx = 0; idx < tot; ++idx) {
        if (std::fabs(x[idx]) > 100.0) return true;
    }
    return false;
}

// Extended scale + QR diagonal-ratio trigger used by Joint AFT solvers.
inline bool need_precond_qr(int nn, int pp, const double *x) {
    if (need_precond(nn, pp, x)) return true;
    if (pp >= 2 && nn >= pp) {
        Eigen::Map<const Eigen::MatrixXd> Xm(x, nn, pp);
        Eigen::HouseholderQR<Eigen::MatrixXd> qr(Xm);
        const auto &R = qr.matrixQR();
        double min_r = std::numeric_limits<double>::infinity();
        double max_r = 0.0;
        for (int j = 0; j < pp; ++j) {
            const double rjj = std::fabs(R(j, j));
            if (!std::isfinite(rjj)) return true;
            if (rjj < min_r) min_r = rjj;
            if (rjj > max_r) max_r = rjj;
        }
        if (max_r > 0.0 && min_r < 1e-3 * max_r) return true;
    }
    return false;
}

// Upper-triangular in-place transform beta <- U * beta (used with R or R_inv).
inline void tri_mul_inplace(int pp, const std::vector<DoubleDouble> &U, double *beta) noexcept {
    if (!beta || U.empty()) return;
    const std::size_t p_sz = sz(pp);
    for (int i = 0; i < pp; ++i) {
        DoubleDouble s{};
        for (int j = i; j < pp; ++j) s = s + DoubleDouble::mul_d(U[sz(i) + p_sz * sz(j)], beta[j]);
        beta[i] = s.to_double();
    }
}

// Modified Gram-Schmidt QR in DoubleDouble: X = X_tilde * R with ||X_tilde_j||_2 = sqrt(n).
inline bool precond_qr(
    int nn, int pp, const double *x,
    std::vector<double> &x_tilde, std::vector<DoubleDouble> &R_inv, double *beta_inout,
    std::vector<DoubleDouble> *R_out = nullptr
) {
    const std::size_t n_sz = sz(nn), p_sz = sz(pp);
    std::vector<DoubleDouble> Q(n_sz * p_sz), R(p_sz * p_sz);
    x_tilde.resize(n_sz * p_sz);
    R_inv.assign(p_sz * p_sz, DoubleDouble{});

    const DoubleDouble dd_n{static_cast<double>(nn), 0.0};
    const DoubleDouble sqrt_n = DoubleDouble::sqrt(dd_n);

    for (int j = 0; j < pp; ++j) {
        const double *xcol = x + sz(j) * n_sz;
        DoubleDouble *qcol = Q.data() + sz(j) * n_sz;
        DoubleDouble raw_ss{};
        for (int r = 0; r < nn; ++r) {
            const DoubleDouble v{xcol[r], 0.0};
            qcol[r] = v;
            raw_ss = raw_ss + DoubleDouble::mul(v, v);
        }
        const DoubleDouble raw_norm = DoubleDouble::sqrt(raw_ss);
        if (!std::isfinite(raw_norm.hi) || raw_norm.hi <= 0.0) return false;

        for (int pass = 0; pass < 2; ++pass) {
            for (int k = 0; k < j; ++k) {
                const DoubleDouble *qk = Q.data() + sz(k) * n_sz;
                DoubleDouble dot{};
                for (int r = 0; r < nn; ++r) dot = dot + DoubleDouble::mul(qk[r], qcol[r]);
                const DoubleDouble rk = DoubleDouble::div(dot, dd_n);
                const std::size_t ridx = sz(k) + p_sz * sz(j);
                R[ridx] = R[ridx] + rk;
                for (int r = 0; r < nn; ++r) qcol[r] = qcol[r] - DoubleDouble::mul(rk, qk[r]);
            }
        }

        DoubleDouble ss{};
        for (int r = 0; r < nn; ++r) ss = ss + DoubleDouble::mul(qcol[r], qcol[r]);
        const DoubleDouble qnorm = DoubleDouble::sqrt(ss);
        if (!std::isfinite(qnorm.hi) || qnorm.hi <= 1e-12 * raw_norm.hi) return false;

        const DoubleDouble diag_r = DoubleDouble::div(qnorm, sqrt_n);
        R[sz(j) + p_sz * sz(j)] = diag_r;
        const DoubleDouble inv_diag = DoubleDouble::div(DoubleDouble{1.0, 0.0}, diag_r);
        double *xt_col = x_tilde.data() + sz(j) * n_sz;
        for (int r = 0; r < nn; ++r) {
            qcol[r] = DoubleDouble::mul(qcol[r], inv_diag);
            xt_col[r] = qcol[r].to_double();
        }
    }

    if (beta_inout) tri_mul_inplace(pp, R, beta_inout);

    for (int j = 0; j < pp; ++j) {
        R_inv[sz(j) + p_sz * sz(j)] = DoubleDouble::div(DoubleDouble{1.0, 0.0}, R[sz(j) + p_sz * sz(j)]);
        for (int i = j - 1; i >= 0; --i) {
            DoubleDouble s{};
            for (int k = i + 1; k <= j; ++k) {
                s = s + DoubleDouble::mul(R[sz(i) + p_sz * sz(k)], R_inv[sz(k) + p_sz * sz(j)]);
            }
            R_inv[sz(i) + p_sz * sz(j)] = DoubleDouble::div(-s, R[sz(i) + p_sz * sz(i)]);
        }
    }
    if (R_out) *R_out = std::move(R);
    return true;
}

inline bool eval_se_from_hinv(
    int pp, const std::vector<DoubleDouble> *R_inv, const double *Hinv, std::size_t ld_h, double *se_beh
) noexcept {
    bool ok = true;
    const std::size_t p_sz = sz(pp);
    for (int i = 0; i < pp; ++i) {
        double vdiag = 0.0;
        if (!R_inv || R_inv->empty()) {
            vdiag = Hinv[sz(i) + ld_h * sz(i)];
        } else {
            DoubleDouble acc{};
            for (int j = i; j < pp; ++j) {
                const DoubleDouble rij = (*R_inv)[sz(i) + p_sz * sz(j)];
                for (int k = i; k < pp; ++k) {
                    const DoubleDouble rik = (*R_inv)[sz(i) + p_sz * sz(k)];
                    acc = acc + DoubleDouble::mul(DoubleDouble::mul_d(rij, Hinv[sz(j) + ld_h * sz(k)]), rik);
                }
            }
            vdiag = acc.to_double();
        }
        if (!std::isfinite(vdiag) || vdiag <= 0.0) {
            se_beh[i] = NA_REAL;
            ok = false;
        } else {
            se_beh[i] = std::sqrt(vdiag);
        }
    }
    return ok;
}

} // namespace fhl::aft
