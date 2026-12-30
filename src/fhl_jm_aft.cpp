// Joint AFT + AFT solver via exact adjusted profile h-likelihood p_{beta,v}(h)
// and penalized variable selection (LASSO / SCAD / HL).

#include "fhl_aft_common.h"
#include "fhl_native_api_cpp.h"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <exception>
#include <limits>
#include <vector>

namespace {

using namespace fhl::aft;

constexpr double kEtaLb[4] = {-16.0, -16.0, -16.0, -20.0};
constexpr double kEtaUb[4] = { 16.0,  16.0,  16.0,  20.0};

inline Eigen::Vector4d clamp_eta(const Eigen::Vector4d &e) noexcept {
    Eigen::Vector4d out;
    for (int j = 0; j < 4; ++j) out[j] = std::clamp(e[j], kEtaLb[j], kEtaUb[j]);
    return out;
}

inline double r_minus_log1p(double r) noexcept {
    return (r < 1e-4) ? (r * r * (0.5 - r * (1.0 / 3.0 - r * (0.25 - 0.2 * r))))
                      : (r - std::log1p(r));
}

struct JmPenEval {
    double val = 0.0;   // Smooth penalty P_j(|beta_j|) with P_j'(|beta_j|) = diag * |beta_j|
    double diag = 0.0;  // LQA diagonal D_{pen,j} >= 0
    double d2 = 0.0;    // Exact second derivative P_j''(|beta_j|)
};

// Smooth LQA penalty: LASSO/SCAD scale by n_k; HL uses unscaled 1/(lam*(u+eps))
// matching Lee & Oh (2014) and Hao & Ha (2026).
inline JmPenEval eval_jm_penalty_j(
    int pen_type, double t, double lam, double pen_param, double eps, double n_k
) noexcept {
    JmPenEval out;
    if (lam <= 0.0) return out;

    if (pen_type == 0 || (pen_type == 1 && t <= lam)) {
        const double denom = t + eps;
        out.val = n_k * lam * eps * r_minus_log1p(t / eps);
        out.diag = (n_k * lam) / denom;
        out.d2 = (n_k * lam * eps) / (denom * denom);
        return out;
    }

    if (pen_type == 1) {
        const double a = pen_param, inv_am1 = 1.0 / (a - 1.0);
        const double al = a * lam, al_e = al + eps;
        const double tc = std::min(t, al), dt = tc - lam;
        const double p_lam = n_k * lam * eps * r_minus_log1p(lam / eps);
        out.val = p_lam + n_k * inv_am1 * (-0.5 * dt * (tc + lam) + al_e * dt - eps * al_e * std::log1p(dt / (lam + eps)));
        if (t < al) {
            const double denom = t + eps;
            out.diag = (n_k * (al - t) * inv_am1) / denom;
            out.d2 = n_k * inv_am1 * (-1.0 + (eps * al_e) / (denom * denom));
        }
        return out;
    }

    // HL (b = pen_param > 0, no factor of n_k): D_pen = 1 / (lam * (u(t) + eps))
    const double b = pen_param, bm2 = b - 2.0, abm2 = std::fabs(bm2);
    const double u0 = (b < 2.0) ? (0.5 * (2.0 - b)) : 0.0;
    double du = 0.0, rad = abm2;
    if (b == 2.0) {
        // Closed-form b = 2 avoids 0/0 when t^2/lam underflows.
        du = t / std::sqrt(lam);
        rad = 4.0 * du;
    } else if (t > 0.0) {
        const double t2_over_lam = (t * t) / lam;
        if (!std::isfinite(t2_over_lam)) {
            rad = std::sqrt(8.0 * b) * (t / std::sqrt(lam));
            du = std::fmax(0.0, 0.25 * (rad - abm2));
        } else {
            rad = std::sqrt(8.0 * b * t2_over_lam + bm2 * bm2);
            const double denom_du = rad + abm2;
            du = (denom_du > 0.0) ? ((2.0 * b * t2_over_lam) / denom_du) : 0.0;
        }
    }
    const double u = u0 + du, ue = u + eps, r = du / (u0 + eps);
    out.val = (r < 1e-4)
        ? ((abm2 / (2.0 * b)) * r + ((4.0 * eps - bm2) / (2.0 * b)) * r_minus_log1p(r))
        : ((2.0 / b) * du + ((bm2 - 4.0 * eps) / (2.0 * b)) * std::log1p(r));
    out.diag = 1.0 / (lam * ue);
    out.d2 = (b == 2.0) ? (out.diag * (eps / ue))
           : (t == 0.0 || rad <= 0.0) ? out.diag
           : (out.diag * ((eps - bm2 * (u / rad)) / ue));
    return out;
}

inline void build_equil_sym(const Eigen::MatrixXd &M, const Eigen::VectorXd &eq, Eigen::MatrixXd &Ms) {
    const int p = static_cast<int>(M.rows());
    Ms.resize(p, p);
    for (int c = 0; c < p; ++c) {
        const double ec = eq[c];
        for (int r = 0; r <= c; ++r) {
            const double val = 0.5 * (M(r, c) + M(c, r)) * eq[r] * ec;
            Ms(r, c) = Ms(c, r) = val;
        }
    }
}

inline bool factor_spd_equil(
    const Eigen::MatrixXd &M, Eigen::LLT<Eigen::MatrixXd> &llt_out,
    Eigen::VectorXd &eq_out, bool allow_ridge, double *logdet_out
) {
    const int p = static_cast<int>(M.rows());
    if (p == 0) { if (logdet_out) *logdet_out = 0.0; return true; }
    if (!M.allFinite()) return false;

    eq_out.resize(p);
    double max_diag = 0.0;
    for (int j = 0; j < p; ++j) {
        if (!std::isfinite(M(j, j))) return false;
        max_diag = std::max(max_diag, M(j, j));
    }
    const double floor_d = std::max(1e-30, 1e-18 * std::max(1.0, max_diag));
    for (int j = 0; j < p; ++j) {
        if (!allow_ridge && M(j, j) <= 0.0) return false;
        eq_out[j] = 1.0 / std::sqrt(std::max(M(j, j), floor_d));
    }

    Eigen::MatrixXd Ms;
    build_equil_sym(M, eq_out, Ms);
    auto try_chol = [&](const Eigen::MatrixXd &A) -> bool {
        llt_out.compute(A);
        if (llt_out.info() != Eigen::Success) return false;
        const auto &L = llt_out.matrixL();
        for (int j = 0; j < p; ++j) if (!std::isfinite(L(j, j)) || L(j, j) <= 0.0) return false;
        return true;
    };

    if (try_chol(Ms)) {
        if (logdet_out) {
            double ld = 0.0;
            const auto &L = llt_out.matrixL();
            for (int j = 0; j < p; ++j) ld += 2.0 * (std::log(L(j, j)) - std::log(eq_out[j]));
            if (!std::isfinite(ld)) return false;
            *logdet_out = ld;
        }
        return true;
    }
    if (!allow_ridge) return false;

    Eigen::MatrixXd Mreg = Ms;
    for (double lam = 1e-10; lam <= 1e3; lam *= 10.0) {
        Mreg = Ms;
        Mreg.diagonal().array() += lam;
        if (try_chol(Mreg)) return true;
    }
    return false;
}

inline void solve_spd_equil_vec(
    const Eigen::LLT<Eigen::MatrixXd> &llt, const Eigen::VectorXd &eq,
    const Eigen::VectorXd &rhs, Eigen::Ref<Eigen::VectorXd> sol
) {
    if (rhs.size() == 0) return;
    sol.array() = eq.array() * rhs.array();
    llt.solveInPlace(sol);
    sol.array() *= eq.array();
}

inline bool invert_spd_equil(const Eigen::MatrixXd &M, Eigen::MatrixXd &Minv_out) {
    const int p = static_cast<int>(M.rows());
    Minv_out.resize(p, p);
    if (p == 0) return true;
    Eigen::LLT<Eigen::MatrixXd> llt;
    Eigen::VectorXd eq;
    if (!factor_spd_equil(M, llt, eq, false, nullptr)) return false;
    Minv_out = Eigen::MatrixXd::Identity(p, p);
    llt.solveInPlace(Minv_out);
    for (int c = 0; c < p; ++c) {
        const double ec = eq[c];
        for (int r = 0; r < p; ++r) Minv_out(r, c) *= eq[r] * ec;
    }
    Minv_out = 0.5 * (Minv_out + Minv_out.transpose());
    return Minv_out.allFinite();
}

inline double compute_latent_corr(double phi1, double phi2, double alpha, double gamma) noexcept {
    const double denom = std::sqrt((alpha + phi1) * (gamma * gamma * alpha + phi2));
    return (denom > 0.0) ? (gamma * alpha / denom) : NA_REAL;
}

struct JmAftOuterDiag {
    double raw_grad_inf = R_PosInf, proj_grad_inf = R_PosInf, hessian_min_eig = NA_REAL;
    bool boundary_active[4] = {false, false, false, false};
    const char *convergence_status = "Not converged";
};

struct JmAftFitResult {
    std::vector<double> beta, se_b, v, se_v;
    double phi1 = NA_REAL, phi2 = NA_REAL, alpha = NA_REAL, gamma = NA_REAL, corr = NA_REAL;
    double h1 = NA_REAL, h = NA_REAL, pbvh = NA_REAL, cAIC = NA_REAL, rAIC = NA_REAL, conv_val = R_PosInf;
    int iter = 0, converged = 0;
    bool sep_suspected = false;
    JmAftOuterDiag diag;
};

struct JmAftVsGridPoint {
    bool ok = false;
    int iter = 0, converged = 0, valid = 0, inner_indef = 0, n_sel1 = 0, n_sel2 = 0;
    double conv_val = R_PosInf;
    double phi1 = NA_REAL, phi2 = NA_REAL, alpha = NA_REAL, gamma = NA_REAL, corr = NA_REAL;
    double h1 = NA_REAL, h = NA_REAL, pv_h = NA_REAL, pbvh = NA_REAL, df = NA_REAL, bic = R_PosInf;
    std::vector<double> beta, se, cov_beta, v, se_v;
    char err_buf[256]{};
};

struct JmAftRawInputs {
    int n[2] = {0, 0}, p[2] = {0, 0}, qq = 0;
    const double *y[2] = {nullptr, nullptr}, *X[2] = {nullptr, nullptr}, *del[2] = {nullptr, nullptr};
    const int *grp[2] = {nullptr, nullptr};
};

struct AftSubmodel {
    int n = 0, p = 0, p_off = 0;
    const double *y = nullptr, *x = nullptr, *del = nullptr;
    std::vector<int> g;
    bool use_pc = false;
    std::vector<double> x_pc;
    std::vector<DoubleDouble> R, R_inv;
    Eigen::VectorXd mu, m, a, w, dw, W, q_lev, u_tmp;
    Eigen::MatrixXd X_w;

    void init(
        int n_, int p_, int p_off_, const double *y_, const double *x_raw, const double *del_,
        const int *grp_1b, bool allow_precond, double &logdet_R_tot,
        Eigen::VectorXd &col_scale, Eigen::VectorXd &col_max_raw
    ) {
        n = n_; p = p_; p_off = p_off_;
        y = y_; del = del_; x = x_raw;
        g.resize(sz(n));
        for (int i = 0; i < n; ++i) g[sz(i)] = grp_1b[i] - 1;

        use_pc = false;
        R.clear();
        R_inv.clear();
        if (allow_precond && need_precond_qr(n, p, x_raw) && precond_qr(n, p, x_raw, x_pc, R_inv, nullptr, &R)) {
            use_pc = true;
            x = x_pc.data();
            for (int j = 0; j < p; ++j) logdet_R_tot -= std::log(R_inv[sz(j) + sz(p) * sz(j)].to_double());
        }

        mu.resize(n); m.resize(n); a.resize(n); w.resize(n);
        dw.resize(n); W.resize(n); q_lev.resize(n); u_tmp.resize(n);
        X_w.resize(n, p);

        for (int j = 0; j < p; ++j) {
            const double *xj = x + sz(j) * sz(n);
            double ma = 0.0;
            for (int i = 0; i < n; ++i) ma = std::fmax(ma, std::fabs(xj[i]));
            col_scale[p_off + j] = std::fmax(1.0, ma);
            col_max_raw[p_off + j] = (ma > 0.0) ? ma : 1.0;
        }
    }

    Eigen::Map<const Eigen::MatrixXd> X_map() const noexcept { return Eigen::Map<const Eigen::MatrixXd>(x, n, p); }
};

class JmAftSolver {
public:
    void init(const JmAftRawInputs &inp, bool allow_precond = true) {
        p = inp.p[0] + inp.p[1];
        q = inp.qq;
        logdet_R_tot = 0.0;
        col_scale.resize(p);
        col_max_raw.resize(p);
        for (int k = 0; k < 2; ++k) {
            sub[k].init(inp.n[k], inp.p[k], k == 0 ? 0 : inp.p[0], inp.y[k], inp.X[k], inp.del[k],
                        inp.grp[k], allow_precond, logdet_R_tot, col_scale, col_max_raw);
        }

        pen_active = false;
        spen_mode = SpenSolverMode::LLT;
        last_inner_indef = false;
        pen_diag.setZero(p);
        pen_d2.setZero(p);

        d_vec.resize(q); hvv_diag.resize(q); w2_sum.resize(q); u2_sum.resize(q);
        Hbb.resize(p, p); Hbv.resize(p, q); U2v.resize(sub[1].p, q);
        K.resize(p, q); S.resize(p, p); S_pen.resize(p, p); L_inv.resize(p, p); S_inv.resize(p, p);
        VK.resize(p, q); QK.resize(p, q); eq_S.resize(p); eq_Spen.resize(p);
        g_beta.resize(p); g_v.resize(q); step_b.resize(p); step_v.resize(q);
        rhs_b.resize(p); rhs_v.resize(q); tmp_p.resize(p);
        b_try_in.resize(p); v_try_in.resize(q); b_fd.resize(p); v_fd.resize(q);
        b_try_out.resize(p); v_try_out.resize(q);
        dtau_b.resize(p, 4); dtau_v.resize(q, 4);
        saved_dtau_b.resize(p, 4); saved_dtau_v.resize(q, 4);
    }

    void set_penalty_config(int type, double param, double eps, const std::vector<int> &mask) {
        pen_type = type; pen_param = param; pen_eps = eps; pen_mask = mask;
        any_pen_mask = std::any_of(mask.begin(), mask.end(), [](int m) { return m != 0; });
        set_lambda(0.0);
    }

    void set_lambda(double lam) noexcept {
        pen_lam = lam;
        pen_active = (lam > 0.0 && any_pen_mask);
    }

    void default_init(Eigen::Vector4d &eta, Eigen::VectorXd &beta, Eigen::VectorXd &v) const {
        beta.setZero(p);
        v.setZero(q);
        double phi0[2] = {1.0, 1.0};
        for (int k = 0; k < 2; ++k) init_submodel_ols(sub[k], beta.segment(sub[k].p_off, sub[k].p), phi0[k]);
        eta = clamp_eta(Eigen::Vector4d(std::log(phi0[0]), std::log(phi0[1]), std::log(0.1), 0.0));
    }

    void unprecond_beta(double *beta_ptr) const noexcept {
        for (int k = 0; k < 2; ++k) if (sub[k].use_pc) tri_mul_inplace(sub[k].p, sub[k].R_inv, beta_ptr + sub[k].p_off);
    }

    void precond_beta(double *beta_ptr) const noexcept {
        for (int k = 0; k < 2; ++k) if (sub[k].use_pc) tri_mul_inplace(sub[k].p, sub[k].R, beta_ptr + sub[k].p_off);
    }

    template <bool AllowInterrupt>
    bool optimize_outer(
        Eigen::Vector4d &eta, Eigen::VectorXd &beta, Eigen::VectorXd &v,
        int maxiter, double outer_tol,
        int &iter_done, double &conv_val, int &converged,
        double &f_cur, double &h1_cur, double &h_cur, double &pbvh_cur,
        JmAftOuterDiag *diag_out = nullptr
    ) {
        eta = clamp_eta(eta);
        const double inner_tol = std::min(1e-11, outer_tol * 1e-3);
        const double fd_tol = std::min(inner_tol, 1e-12);
        const double max_d_inf = pen_active ? 1.0 : 2.0;

        Eigen::Vector4d g_cur;
        if (!eval_profile_and_grad(eta, beta, v, inner_tol, true, f_cur, &g_cur, &h1_cur, &h_cur, &pbvh_cur)) {
            return false;
        }
        iter_done = 0;
        converged = 0;
        conv_val = R_PosInf;

        for (int it = 0; it < maxiter; ++it) {
            if constexpr (AllowInterrupt) fhl::check_interrupt();

            bool free_mask[4];
            const Eigen::Vector4d gp = project_grad(eta, g_cur, free_mask);
            conv_val = gp.lpNorm<Eigen::Infinity>();
            saved_dtau_b = dtau_b;
            saved_dtau_v = dtau_v;

            bool is_saddle = false;
            Eigen::Vector4d dir_full = Eigen::Vector4d::Zero();
            if (conv_val < outer_tol) {
                int nc = 0;
                double lmin_c = NA_REAL;
                Eigen::Vector4d saddle_dir = Eigen::Vector4d::Zero();
                if (!eval_crit_curv(eta, g_cur, beta, v, outer_tol, fd_tol, nc, lmin_c, saddle_dir)) break;
                if (nc == 0 || (std::isfinite(lmin_c) && lmin_c >= -1e-6)) { converged = 1; break; }
                is_saddle = true;
                dir_full = saddle_dir * 0.25;
            } else if (!compute_outer_step(eta, g_cur, gp, free_mask, beta, v, fd_tol, max_d_inf, dir_full)) {
                break;
            }

            Eigen::Vector4d eta_next = eta;
            double f_next = f_cur;
            bool accepted = try_outer_ls(eta, g_cur, f_cur, beta, v, dir_full, is_saddle, inner_tol, eta_next, f_next);
            if (!accepted && is_saddle) {
                accepted = try_outer_ls(eta, g_cur, f_cur, beta, v, -dir_full, true, inner_tol, eta_next, f_next);
            }
            if (!accepted && !is_saddle) {
                const Eigen::Vector4d sd = gp / std::max(1.0, gp.lpNorm<Eigen::Infinity>());
                accepted = try_outer_ls(eta, g_cur, f_cur, beta, v, sd, false, inner_tol, eta_next, f_next);
            }
            if (!accepted && !is_saddle && pen_active && conv_val < 1e-3) {
                // Near stationarity, Armijo gain can fall below FP noise; accept a damped step halving ||g_proj||_inf.
                const double f_floor = f_cur - 1e-10 * (1.0 + std::fabs(f_cur));
                for (double sp = 1.0; sp >= 0.125; sp *= 0.5) {
                    const Eigen::Vector4d eta_try = clamp_eta(eta + sp * dir_full);
                    b_try_out = beta; v_try_out = v;
                    double f_try = 0.0;
                    Eigen::Vector4d g_try;
                    if (eval_profile_and_grad(eta_try, b_try_out, v_try_out, fd_tol, true, f_try, &g_try, nullptr, nullptr) &&
                        f_try >= f_floor) {
                        bool fm_try[4];
                        const double g_next = project_grad(eta_try, g_try, fm_try).lpNorm<Eigen::Infinity>();
                        if (std::isfinite(g_next) && g_next < 0.5 * conv_val) {
                            eta_next = eta_try; f_next = f_try; accepted = true; break;
                        }
                    }
                }
            }

            ++iter_done;
            if (!accepted) break;
            eta = eta_next; beta = b_try_out; v = v_try_out;
            if (!eval_profile_and_grad(eta, beta, v, inner_tol, true, f_cur, &g_cur, &h1_cur, &h_cur, &pbvh_cur)) {
                return false;
            }
        }

        return finalize_outer_check(eta, beta, v, outer_tol, fd_tol, conv_val, converged, f_cur, h1_cur, h_cur, pbvh_cur, diag_out);
    }

    JmAftFitResult fit_unpenalized(int maxiter) {
        Eigen::Vector4d eta;
        Eigen::VectorXd beta(p), v(q);
        default_init(eta, beta, v);

        JmAftFitResult res;
        double f_cur = 0.0, h1_cur = 0.0, h_cur = 0.0, pbvh_cur = 0.0;
        if (!optimize_outer<true>(eta, beta, v, maxiter, 1e-8, res.iter, res.conv_val, res.converged,
                                  f_cur, h1_cur, h_cur, pbvh_cur, &res.diag)) {
            fhl::throw_error("fhl_fit_jm_aft: failed to evaluate profile h-likelihood");
        }

        res.phi1 = std::exp(eta[0]); res.phi2 = std::exp(eta[1]);
        res.alpha = std::exp(eta[2]); res.gamma = eta[3];
        res.corr = compute_latent_corr(res.phi1, res.phi2, res.alpha, res.gamma);
        res.h1 = h1_cur; res.h = h_cur; res.pbvh = f_cur;

        res.beta.assign(beta.data(), beta.data() + p);
        unprecond_beta(res.beta.data());
        res.se_b.assign(sz(p), NA_REAL);
        eval_block_se(S_inv, res.se_b.data());

        res.v.assign(v.data(), v.data() + q);
        res.se_v.resize(sz(q));
        for (int c = 0; c < q; ++c) {
            res.se_v[sz(c)] = (std::isfinite(hvv_diag[c]) && hvv_diag[c] > 0.0) ? std::sqrt(hvv_diag[c]) : NA_REAL;
        }

        double max_abs_beta = 0.0, max_se_beta = 0.0;
        bool any_nonfin = false;
        for (int j = 0; j < p; ++j) {
            if (std::isfinite(res.beta[sz(j)])) max_abs_beta = std::fmax(max_abs_beta, std::fabs(res.beta[sz(j)]));
            else any_nonfin = true;
            if (std::isfinite(res.se_b[sz(j)])) max_se_beta = std::fmax(max_se_beta, res.se_b[sz(j)]);
            else any_nonfin = true;
        }
        res.sep_suspected = (!res.converged && (max_abs_beta > 50.0 || max_se_beta > 1e6 || any_nonfin)) ||
                            (max_se_beta > 1e10);
        res.cAIC = -2.0 * h1_cur + 2.0 * (static_cast<double>(p + q) - hvv_diag.sum() / res.alpha);
        res.rAIC = -2.0 * f_cur + 8.0;
        return res;
    }

    template <bool AllowInterrupt>
    bool fit_vs_point(
        const Eigen::Vector4d &eta_init, const Eigen::VectorXd &beta_init, const Eigen::VectorXd &v_init,
        int maxiter, double tol, double zero_tol, JmAftVsGridPoint &out,
        Eigen::Vector4d *eta_final_out = nullptr, Eigen::VectorXd *beta_final_out = nullptr,
        Eigen::VectorXd *v_final_out = nullptr
    ) {
        out = JmAftVsGridPoint{};
        out.beta.assign(sz(p), NA_REAL);
        out.se.assign(sz(p), 0.0);
        out.cov_beta.assign(sz(p) * sz(p), 0.0);
        out.v.assign(sz(q), NA_REAL);
        out.se_v.assign(sz(q), NA_REAL);

        Eigen::Vector4d eta = eta_init;
        Eigen::VectorXd beta = beta_init, v = v_init;
        precond_beta(beta.data());

        int iter_done = 0, converged = 0;
        double conv_val = R_PosInf, f_cur = 0.0, h1_cur = 0.0, h_cur = 0.0, pbvh_cur = 0.0;
        if (!optimize_outer<AllowInterrupt>(eta, beta, v, maxiter, tol, iter_done, conv_val, converged,
                                            f_cur, h1_cur, h_cur, pbvh_cur)) {
            std::snprintf(out.err_buf, sizeof(out.err_buf), "Outer optimization failed at lambda=%.6g", pen_lam);
            return false;
        }
        const int final_indef_flag = last_inner_indef ? 1 : 0;

        Eigen::VectorXd beta_orig = beta;
        unprecond_beta(beta_orig.data());
        if (eta_final_out) *eta_final_out = eta;
        if (beta_final_out) *beta_final_out = beta_orig;
        if (v_final_out) *v_final_out = v;

        const double phi1_h = std::exp(eta[0]), phi2_h = std::exp(eta[1]);
        const double alpha_h = std::exp(eta[2]), gamma_h = eta[3];

        std::vector<int> act_idx;
        act_idx.reserve(sz(p));
        int n_sel[2] = {0, 0};
        for (int j = 0; j < p; ++j) {
            if (pen_active && pen_mask[sz(j)] != 0 && std::fabs(beta[j]) < zero_tol) {
                beta[j] = beta_orig[j] = 0.0;
            } else {
                act_idx.push_back(j);
            }
            if (beta_orig[j] != 0.0) ++n_sel[(j < sub[0].p) ? 0 : 1];
        }

        double h1_f = 0.0, h_f = 0.0;
        if (!eval_h_grad_hess(beta, v, phi1_h, phi2_h, alpha_h, gamma_h, false, h1_f, h_f) || !compute_unpen_schur()) {
            std::snprintf(out.err_buf, sizeof(out.err_buf), "Final unpenalized evaluation failed at lambda=%.6g", pen_lam);
            return false;
        }

        double logdet_Hvv = 0.0;
        for (int c = 0; c < q; ++c) logdet_Hvv += std::log(d_vec[c]);
        const double pv_h = h_f - 0.5 * (logdet_Hvv - static_cast<double>(q) * std::log(kTwoPi));

        double ld_S = 0.0, pbvh_f = pbvh_cur;
        Eigen::LLT<Eigen::MatrixXd> llt_unpen;
        Eigen::VectorXd eq_unpen;
        if (factor_spd_equil(S, llt_unpen, eq_unpen, false, &ld_S)) {
            pbvh_f = h_f - 0.5 * (logdet_Hvv + ld_S) + 0.5 * static_cast<double>(p + q) * std::log(kTwoPi) - logdet_R_tot;
        }

        double df_eff = 0.0;
        bool se_finite = true;
        if (!compute_active_sandwich(beta, act_idx, out.cov_beta, out.se, out.se_v, df_eff, se_finite, out.err_buf, sizeof(out.err_buf))) {
            return false;
        }

        const double bic_val = -2.0 * pv_h + df_eff * std::log(0.5 * static_cast<double>(sub[0].n + sub[1].n));
        std::copy_n(beta_orig.data(), p, out.beta.data());
        std::copy_n(v.data(), q, out.v.data());
        out.phi1 = phi1_h; out.phi2 = phi2_h; out.alpha = alpha_h; out.gamma = gamma_h;
        out.corr = compute_latent_corr(phi1_h, phi2_h, alpha_h, gamma_h);
        out.h1 = h1_f; out.h = h_f; out.pv_h = pv_h; out.pbvh = pbvh_f;
        out.df = df_eff; out.bic = bic_val;
        out.iter = iter_done; out.conv_val = conv_val; out.converged = converged;
        out.inner_indef = final_indef_flag; out.n_sel1 = n_sel[0]; out.n_sel2 = n_sel[1];
        out.ok = true;
        out.valid = (std::isfinite(bic_val) && std::isfinite(pv_h) && std::isfinite(df_eff) &&
                     beta_orig.allFinite() && v.allFinite() && se_finite) ? 1 : 0;
        return true;
    }

private:
    enum class SpenSolverMode { LLT, LDLT, LU };

    int p = 0, q = 0;
    AftSubmodel sub[2];
    double logdet_R_tot = 0.0;

    bool any_pen_mask = false, pen_active = false, last_inner_indef = false;
    int pen_type = 0;
    double pen_lam = 0.0, pen_param = 3.7, pen_eps = 1e-8;
    std::vector<int> pen_mask;
    Eigen::VectorXd pen_diag, pen_d2;
    SpenSolverMode spen_mode = SpenSolverMode::LLT;

    Eigen::VectorXd d_vec, hvv_diag, w2_sum, u2_sum;
    Eigen::MatrixXd Hbb, Hbv, U2v, K, S, S_pen, L_inv, S_inv, VK, QK;
    Eigen::LLT<Eigen::MatrixXd> llt_S, llt_Spen;
    Eigen::LDLT<Eigen::MatrixXd> ldlt_Spen;
    Eigen::PartialPivLU<Eigen::MatrixXd> lu_Spen;
    Eigen::VectorXd eq_S, eq_Spen, col_scale, col_max_raw;
    Eigen::VectorXd g_beta, g_v, step_b, step_v, rhs_b, rhs_v, tmp_p;
    Eigen::VectorXd b_try_in, v_try_in, b_fd, v_fd, b_try_out, v_try_out;
    Eigen::MatrixXd dtau_b, dtau_v, saved_dtau_b, saved_dtau_v;

    static void init_submodel_ols(const AftSubmodel &sm, Eigen::Ref<Eigen::VectorXd> beta_out, double &phi_out) {
        int n_ev = 0;
        for (int i = 0; i < sm.n; ++i) if (sm.del[i] > 0.5) ++n_ev;
        Eigen::MatrixXd Xev(n_ev, sm.p);
        Eigen::VectorXd yev(n_ev);
        for (int i = 0, row = 0; i < sm.n; ++i) {
            if (sm.del[i] > 0.5) {
                yev[row] = sm.y[i];
                for (int j = 0; j < sm.p; ++j) Xev(row, j) = sm.x[sz(i) + sz(sm.n) * sz(j)];
                ++row;
            }
        }
        Eigen::VectorXd b = Eigen::CompleteOrthogonalDecomposition<Eigen::MatrixXd>(Xev).solve(yev);
        for (int j = 0; j < sm.p; ++j) if (!std::isfinite(b[j])) b[j] = 0.0;
        beta_out = b;
        const double rss = (yev - Xev * b).squaredNorm();
        phi_out = (std::isfinite(rss) && n_ev > 0) ? std::max(rss / static_cast<double>(n_ev), 0.1) : 1.0;
    }

    double eval_pen_sum(const Eigen::VectorXd &beta, Eigen::VectorXd *diag_out, Eigen::VectorXd *d2_out) const noexcept {
        if (!pen_active) {
            if (diag_out) diag_out->setZero(p);
            if (d2_out) d2_out->setZero(p);
            return 0.0;
        }
        double total = 0.0;
        for (int j = 0; j < p; ++j) {
            if (pen_mask[sz(j)] == 0) {
                if (diag_out) (*diag_out)[j] = 0.0;
                if (d2_out) (*d2_out)[j] = 0.0;
                continue;
            }
            const double nk = static_cast<double>((j < sub[0].p) ? sub[0].n : sub[1].n);
            const JmPenEval pe = eval_jm_penalty_j(pen_type, std::fabs(beta[j]), pen_lam, pen_param, pen_eps, nk);
            total += pe.val;
            if (diag_out) (*diag_out)[j] = pe.diag;
            if (d2_out) (*d2_out)[j] = pe.d2;
        }
        return total;
    }

    bool eval_h_only(
        const Eigen::VectorXd &beta, const Eigen::VectorXd &v,
        double phi1, double phi2, double alpha, double gamma, double &h_out
    ) {
        const double phis[2] = {phi1, phi2}, gams[2] = {1.0, gamma};
        DoubleDouble h1_dd{};
        for (int k = 0; k < 2; ++k) {
            AftSubmodel &sm = sub[k];
            const double inv_s = 1.0 / std::sqrt(phis[k]), ck = -0.5 * std::log(kTwoPi * phis[k]);
            sm.mu.noalias() = sm.X_map() * beta.segment(sm.p_off, sm.p);
            for (int i = 0; i < sm.n; ++i) {
                const double mr = (sm.y[i] - (sm.mu[i] + gams[k] * v[sm.g[sz(i)]])) * inv_s;
                if (!std::isfinite(mr)) return false;
                h1_dd.add((sm.del[i] > 0.5) ? (ck - 0.5 * mr * mr) : log_surv_norm(mr));
            }
        }
        const double lv = -0.5 * static_cast<double>(q) * std::log(kTwoPi * alpha) - 0.5 * v.squaredNorm() / alpha;
        const double h = h1_dd.to_double() + lv;
        if (!std::isfinite(h)) return false;
        h_out = h;
        return true;
    }

    bool eval_h_grad_hess(
        const Eigen::VectorXd &beta, const Eigen::VectorXd &v,
        double phi1, double phi2, double alpha, double gamma,
        bool need_dxi, double &h1_out, double &h_out
    ) {
        const double phis[2] = {phi1, phi2}, gams[2] = {1.0, gamma}, inv_alpha = 1.0 / alpha;
        g_v.setZero(q); d_vec.setConstant(q, inv_alpha);
        w2_sum.setZero(q); u2_sum.setZero(q);
        Hbb.setZero(p, p); Hbv.setZero(p, q); U2v.setZero(sub[1].p, q);

        DoubleDouble h1_dd{};
        for (int k = 0; k < 2; ++k) {
            AftSubmodel &sm = sub[k];
            const double inv_phi = 1.0 / phis[k], inv_s = 1.0 / std::sqrt(phis[k]);
            const double ck = -0.5 * std::log(kTwoPi * phis[k]), gk = gams[k], gk_sq = gk * gk;
            const auto Xm = sm.X_map();

            sm.mu.noalias() = Xm * beta.segment(sm.p_off, sm.p);
            for (int i = 0; i < sm.n; ++i) {
                const int c = sm.g[sz(i)];
                const double mr = (sm.y[i] - (sm.mu[i] + gk * v[c])) * inv_s;
                if (!std::isfinite(mr)) return false;
                sm.m[i] = mr;
                if (sm.del[i] > 0.5) {
                    sm.a[i] = mr; sm.w[i] = 1.0; sm.dw[i] = 0.0;
                    h1_dd.add(ck - 0.5 * mr * mr);
                } else {
                    double vr = 0.0, xir = 0.0, dxir = 0.0;
                    mills_jet(mr, vr, xir, need_dxi ? &dxir : nullptr);
                    sm.a[i] = vr; sm.w[i] = xir; sm.dw[i] = dxir;
                    h1_dd.add(log_surv_norm(mr));
                }
                const double ui = sm.a[i] * inv_s, Wi = sm.w[i] * inv_phi;
                sm.u_tmp[i] = ui; sm.W[i] = Wi;
                if (k == 1) { u2_sum[c] += ui; w2_sum[c] += Wi; }
                g_v[c] += gk * ui;
                d_vec[c] += gk_sq * Wi;
            }

            g_beta.segment(sm.p_off, sm.p).noalias() = Xm.transpose() * sm.u_tmp;
            sm.X_w.array() = Xm.array().colwise() * sm.W.array();
            Hbb.block(sm.p_off, sm.p_off, sm.p, sm.p).noalias() = Xm.transpose() * sm.X_w;

            Eigen::MatrixXd &target = (k == 0) ? Hbv : U2v;
            for (int j = 0; j < sm.p; ++j) {
                const double *xj = sm.x + sz(j) * sz(sm.n);
                for (int i = 0; i < sm.n; ++i) target(j, sm.g[sz(i)]) += sm.W[i] * xj[i];
            }
            if (k == 1) Hbv.bottomRows(sm.p).noalias() = gamma * U2v;
        }
        g_v.noalias() -= inv_alpha * v;

        const double h1 = h1_dd.to_double();
        const double lv = -0.5 * static_cast<double>(q) * std::log(kTwoPi * alpha) - 0.5 * inv_alpha * v.squaredNorm();
        const double h = h1 + lv;
        if (!std::isfinite(h)) return false;
        h1_out = h1; h_out = h;
        return true;
    }

    bool compute_unpen_schur() {
        for (int c = 0; c < q; ++c) {
            if (!std::isfinite(d_vec[c]) || d_vec[c] <= 0.0) return false;
            K.col(c).noalias() = Hbv.col(c) / d_vec[c];
        }
        S.noalias() = Hbb - K * Hbv.transpose();
        S = 0.5 * (S + S.transpose());
        return S.allFinite();
    }

    bool factor_H(bool allow_ridge, double *logdet_H_out) {
        if (!compute_unpen_schur()) return false;
        double ld_S = 0.0;
        if (!factor_spd_equil(S, llt_S, eq_S, allow_ridge, logdet_H_out ? &ld_S : nullptr)) return false;
        if (logdet_H_out) {
            double ld = ld_S;
            for (int c = 0; c < q; ++c) ld += std::log(d_vec[c]);
            if (!std::isfinite(ld)) return false;
            *logdet_H_out = ld;
        }
        return true;
    }

    void solve_H(const Eigen::VectorXd &rb, const Eigen::VectorXd &rv,
                 Eigen::Ref<Eigen::VectorXd> sb, Eigen::Ref<Eigen::VectorXd> sv) {
        tmp_p.noalias() = rb - K * rv;
        solve_spd_equil_vec(llt_S, eq_S, tmp_p, sb);
        sv.array() = rv.array() / d_vec.array();
        sv.noalias() -= K.transpose() * sb;
    }

    void solve_H_pen(const Eigen::VectorXd &rb, const Eigen::VectorXd &rv,
                     Eigen::Ref<Eigen::VectorXd> sb, Eigen::Ref<Eigen::VectorXd> sv) {
        tmp_p.noalias() = rb - K * rv;
        if (spen_mode == SpenSolverMode::LLT) {
            solve_spd_equil_vec(llt_Spen, eq_Spen, tmp_p, sb);
        } else {
            tmp_p.array() *= eq_Spen.array();
            if (spen_mode == SpenSolverMode::LDLT) sb.noalias() = ldlt_Spen.solve(tmp_p);
            else sb.noalias() = lu_Spen.solve(tmp_p);
            sb.array() *= eq_Spen.array();
        }
        sv.array() = rv.array() / d_vec.array();
        sv.noalias() -= K.transpose() * sb;
    }

    bool eval_inner_state(
        const Eigen::VectorXd &beta, const Eigen::VectorXd &v,
        double phi1, double phi2, double alpha, double gamma,
        double &h1, double &h, double &hp, double &grad_inf
    ) {
        if (!eval_h_grad_hess(beta, v, phi1, phi2, alpha, gamma, false, h1, h)) return false;
        if (pen_active) {
            hp = h - eval_pen_sum(beta, &pen_diag, &pen_d2);
            g_beta.noalias() -= pen_diag.cwiseProduct(beta);
        } else {
            hp = h;
        }
        // Penalized coordinates use raw max|X_j| so small-scale covariates are not under-weighted.
        const Eigen::VectorXd &g_scale = pen_active ? col_max_raw : col_scale;
        grad_inf = std::max((g_beta.array().abs() / g_scale.array()).maxCoeff(), g_v.lpNorm<Eigen::Infinity>());
        return std::isfinite(grad_inf) && std::isfinite(hp);
    }

    bool try_inner_armijo(
        Eigen::VectorXd &beta, Eigen::VectorXd &v, double phi1, double phi2, double alpha, double gamma,
        double dir_in, double hp_cur, double grad_inf_cur, double &step_lp_out
    ) {
        if (!std::isfinite(dir_in) || dir_in <= 0.0 || !step_b.allFinite() || !step_v.allFinite()) return false;
        const double step_inf = std::max(step_b.lpNorm<Eigen::Infinity>(), step_v.lpNorm<Eigen::Infinity>());
        step_lp_out = pen_active
            ? std::max((step_b.array().abs() * col_max_raw.array()).maxCoeff(), step_v.lpNorm<Eigen::Infinity>())
            : step_inf;
        if (!std::isfinite(step_inf) || !std::isfinite(step_lp_out) || step_inf == 0.0) return false;

        double t = (step_lp_out > 25.0) ? (25.0 / step_lp_out) : 1.0;
        const double hp_scale = 1.0 + std::fabs(hp_cur);
        const double h_tol = (grad_inf_cur < 1e-6 || dir_in < 1e-8 * hp_scale) ? (1e-12 * hp_scale) : 0.0;
        for (int ls = 0; ls < 40; ++ls) {
            b_try_in.noalias() = beta + t * step_b;
            v_try_in.noalias() = v + t * step_v;
            double h_try = 0.0;
            if (eval_h_only(b_try_in, v_try_in, phi1, phi2, alpha, gamma, h_try)) {
                const double hp_try = pen_active ? (h_try - eval_pen_sum(b_try_in, nullptr, nullptr)) : h_try;
                if (std::isfinite(hp_try) && hp_try >= hp_cur + 1e-4 * t * dir_in - ((ls == 0) ? h_tol : 0.0)) {
                    beta = b_try_in; v = v_try_in;
                    return true;
                }
            }
            t *= 0.5;
            if (t * step_lp_out < 1e-15) break;
        }
        return false;
    }

    bool solve_inner(
        const Eigen::Vector4d &eta, Eigen::VectorXd &beta, Eigen::VectorXd &v,
        double tol, int max_inner,
        double &h1_out, double &h_out, double &hp_out, double &logdet_H_out
    ) {
        const double phi1 = std::exp(eta[0]), phi2 = std::exp(eta[1]);
        const double alpha = std::exp(eta[2]), gamma = eta[3];
        if (!std::isfinite(phi1) || !std::isfinite(phi2) || !std::isfinite(alpha) || !std::isfinite(gamma) ||
            phi1 <= 0.0 || phi2 <= 0.0 || alpha <= 0.0) {
            return false;
        }

        spen_mode = SpenSolverMode::LLT;
        double h1 = 0.0, h = 0.0, hp = 0.0, grad_inf = R_PosInf, ld = 0.0;

        for (int it = 0; it < max_inner; ++it) {
            if (!eval_inner_state(beta, v, phi1, phi2, alpha, gamma, h1, h, hp, grad_inf)) return false;
            if (grad_inf < tol) {
                if (!factor_H(false, &ld)) return false;
                h1_out = h1; h_out = h; hp_out = hp; logdet_H_out = ld;
                return true;
            }

            bool accepted = false;
            double last_dir = R_PosInf, last_step_lp = R_PosInf;
            if (!pen_active) {
                if (!factor_H(true, nullptr)) return false;
                solve_H(g_beta, g_v, step_b, step_v);
                last_dir = g_beta.dot(step_b) + g_v.dot(step_v);
                accepted = try_inner_armijo(beta, v, phi1, phi2, alpha, gamma, last_dir, hp, grad_inf, last_step_lp);
            } else {
                if (!compute_unpen_schur()) return false;
                // 1) Exact Newton (S + P'') near convergence (angle-guarded); 2) guaranteed-SPD LQA MM (S + D_pen).
                if (grad_inf < 0.5) {
                    S_pen = S; S_pen.diagonal() += pen_d2;
                    if (factor_spd_equil(S_pen, llt_Spen, eq_Spen, false, nullptr)) {
                        solve_H_pen(g_beta, g_v, step_b, step_v);
                        const double dir = g_beta.dot(step_b) + g_v.dot(step_v);
                        const double gn = std::hypot(g_beta.norm(), g_v.norm());
                        const double sn = std::hypot(step_b.norm(), step_v.norm());
                        if (std::isfinite(dir) && dir > 1e-8 * gn * sn) {
                            last_dir = dir;
                            accepted = try_inner_armijo(beta, v, phi1, phi2, alpha, gamma, dir, hp, grad_inf, last_step_lp);
                        }
                    }
                }
                if (!accepted) {
                    S_pen = S; S_pen.diagonal() += pen_diag;
                    if (!factor_spd_equil(S_pen, llt_Spen, eq_Spen, true, nullptr)) return false;
                    solve_H_pen(g_beta, g_v, step_b, step_v);
                    last_dir = g_beta.dot(step_b) + g_v.dot(step_v);
                    accepted = try_inner_armijo(beta, v, phi1, phi2, alpha, gamma, last_dir, hp, grad_inf, last_step_lp);
                }
            }

            if (std::isfinite(last_step_lp) && last_step_lp < (pen_active ? 1e-14 : 1e-12) &&
                std::isfinite(last_dir) && last_dir < (pen_active ? 1e-15 : 1e-13) * (1.0 + std::fabs(hp))) {
                if (!eval_h_grad_hess(beta, v, phi1, phi2, alpha, gamma, false, h1, h)) return false;
                hp = pen_active ? (h - eval_pen_sum(beta, nullptr, nullptr)) : h;
                if (!factor_H(false, &ld)) return false;
                h1_out = h1; h_out = h; hp_out = hp; logdet_H_out = ld;
                return true;
            }

            if (!accepted) {
                if (pen_active) {
                    for (int j = 0; j < p; ++j) {
                        step_b[j] = g_beta[j] / std::max(S(j, j) + pen_diag[j], 1e-12 * col_max_raw[j] * col_max_raw[j]);
                    }
                    step_v.array() = g_v.array() / d_vec.array();
                } else {
                    const double s = std::max(1.0, grad_inf);
                    step_b = g_beta / s; step_v = g_v / s;
                }
                double dummy_lp = 0.0;
                accepted = try_inner_armijo(beta, v, phi1, phi2, alpha, gamma,
                                            g_beta.dot(step_b) + g_v.dot(step_v), hp, grad_inf, dummy_lp);
            }
            if (!accepted) {
                if ((grad_inf < 1e-8 || (std::isfinite(last_step_lp) && last_step_lp < (pen_active ? 1e-13 : 1e-11))) &&
                    factor_H(false, &ld)) {
                    h1_out = h1; h_out = h; hp_out = hp; logdet_H_out = ld;
                    return true;
                }
                return false;
            }
        }

        if (!eval_inner_state(beta, v, phi1, phi2, alpha, gamma, h1, h, hp, grad_inf)) return false;
        if (grad_inf < std::max(tol * 100.0, 1e-9) && factor_H(false, &ld)) {
            h1_out = h1; h_out = h; hp_out = hp; logdet_H_out = ld;
            return true;
        }
        return false;
    }

    // Factor H_pen = H_unpen + diag(P'', 0) via LLT -> LDLT -> LU, falling back to SPD LQA (S + D_pen) if singular.
    bool factor_pen_hessian(const Eigen::VectorXd &beta) {
        last_inner_indef = false;
        spen_mode = SpenSolverMode::LLT;
        if (!pen_active) return true;

        eval_pen_sum(beta, &pen_diag, &pen_d2);
        S_pen = S; S_pen.diagonal() += pen_d2;
        if (factor_spd_equil(S_pen, llt_Spen, eq_Spen, false, nullptr)) return true;

        last_inner_indef = true;
        eq_Spen.resize(p);
        double max_ent = 0.0;
        for (int c = 0; c < p; ++c) {
            const double cm = S_pen.col(c).cwiseAbs().maxCoeff();
            if (std::isfinite(cm) && cm > max_ent) max_ent = cm;
        }
        const double floor_e = std::max(1e-30, 1e-18 * std::max(1.0, max_ent));
        for (int j = 0; j < p; ++j) {
            const double d_abs = std::fabs(S_pen(j, j));
            eq_Spen[j] = 1.0 / std::sqrt((d_abs > floor_e) ? d_abs : std::max(S_pen.col(j).cwiseAbs().maxCoeff(), floor_e));
        }

        Eigen::MatrixXd Ms;
        build_equil_sym(S_pen, eq_Spen, Ms);
        if (Ms.allFinite()) {
            ldlt_Spen.compute(Ms);
            if (ldlt_Spen.info() == Eigen::Success && ldlt_Spen.vectorD().allFinite()) {
                const double max_d = ldlt_Spen.vectorD().cwiseAbs().maxCoeff();
                if (max_d > 0.0 && ldlt_Spen.vectorD().cwiseAbs().minCoeff() > 1e-12 * max_d) {
                    spen_mode = SpenSolverMode::LDLT;
                    return true;
                }
            }
            lu_Spen.compute(Ms);
            if (std::isfinite(lu_Spen.rcond()) && lu_Spen.rcond() > 1e-12) {
                spen_mode = SpenSolverMode::LU;
                return true;
            }
        }
        spen_mode = SpenSolverMode::LLT;
        S_pen = S; S_pen.diagonal() += pen_diag;
        return factor_spd_equil(S_pen, llt_Spen, eq_Spen, true, nullptr);
    }

    // Exact leverage quadratic forms q_{k,i} = z_{k,i}^T H_unpen^{-1} z_{k,i} without cancellation.
    void compute_leverages(double gamma) {
        L_inv.noalias() = llt_S.matrixL().solve(Eigen::MatrixXd(eq_S.asDiagonal()));
        S_inv.noalias() = L_inv.transpose() * L_inv;
        VK.noalias() = L_inv * K;
        QK.noalias() = llt_S.matrixU().solve(VK);
        QK.array().colwise() *= eq_S.array();
        for (int c = 0; c < q; ++c) hvv_diag[c] = 1.0 / d_vec[c] + VK.col(c).squaredNorm();

        const double gams[2] = {1.0, gamma};
        for (int k = 0; k < 2; ++k) {
            AftSubmodel &sm = sub[k];
            const double gk = gams[k], gk_sq = gk * gk;
            // L_inv is lower-triangular, so columns p_off..p_off+p-1 vanish in rows 0..p_off-1.
            const int rem = p - sm.p_off;
            for (int i = 0; i < sm.n; ++i) {
                const int c = sm.g[sz(i)];
                tmp_p.noalias() = -gk * VK.col(c);
                for (int j = 0; j < sm.p; ++j) {
                    tmp_p.tail(rem).noalias() +=
                        sm.x[sz(i) + sz(sm.n) * sz(j)] * L_inv.block(sm.p_off, sm.p_off + j, rem, 1);
                }
                sm.q_lev[i] = gk_sq / d_vec[c] + tmp_p.squaredNorm();
            }
        }
    }

    double trace_dW(int r, double phi1, double phi2, double gamma, const Eigen::VectorXd &v) {
        const double phis[2] = {phi1, phi2}, gams[2] = {1.0, gamma};
        const auto db = dtau_b.col(r);
        const auto dv = dtau_v.col(r);
        DoubleDouble tr{};
        for (int k = 0; k < 2; ++k) {
            AftSubmodel &sm = sub[k];
            const double inv_phi = 1.0 / phis[k], inv_s = 1.0 / std::sqrt(phis[k]);
            sm.mu.noalias() = sm.X_map() * db.segment(sm.p_off, sm.p);
            for (int i = 0; i < sm.n; ++i) {
                const int c = sm.g[sz(i)];
                double dmu = sm.mu[i] + gams[k] * dv[c] + ((k == 1 && r == 3) ? v[c] : 0.0);
                double dm = -inv_s * dmu - ((r == k) ? 0.5 * sm.m[i] : 0.0);
                double dW = ((r == k) ? -sm.W[i] : 0.0) + inv_phi * sm.dw[i] * dm;
                tr.add(dW * sm.q_lev[i]);
            }
        }
        return tr.to_double();
    }

    bool eval_profile_and_grad(
        const Eigen::Vector4d &eta, Eigen::VectorXd &beta, Eigen::VectorXd &v,
        double inner_tol, bool need_grad,
        double &f_out, Eigen::Vector4d *g_out,
        double *h1_out, double *h_out, double *pbvh_out = nullptr
    ) {
        double h1 = 0.0, h = 0.0, hp = 0.0, ld = 0.0;
        if (!solve_inner(eta, beta, v, inner_tol, pen_active ? 200 : 100, h1, h, hp, ld)) return false;

        const double const_term = 0.5 * static_cast<double>(p + q) * std::log(kTwoPi) - logdet_R_tot;
        const double pbvh = h - 0.5 * ld + const_term, f_val = hp - 0.5 * ld + const_term;
        if (!std::isfinite(pbvh) || !std::isfinite(f_val)) return false;
        f_out = f_val;
        if (h1_out) *h1_out = h1;
        if (h_out) *h_out = h;
        if (pbvh_out) *pbvh_out = pbvh;
        if (!need_grad) return true;

        const double phi1 = std::exp(eta[0]), phi2 = std::exp(eta[1]);
        const double alpha = std::exp(eta[2]), gamma = eta[3];
        if (!eval_h_grad_hess(beta, v, phi1, phi2, alpha, gamma, true, h1, h) ||
            !factor_H(false, &ld) || !factor_pen_hessian(beta)) {
            return false;
        }
        compute_leverages(gamma);

        auto solve_dtau = [&](int col) {
            if (pen_active) solve_H_pen(rhs_b, rhs_v, dtau_b.col(col), dtau_v.col(col));
            else solve_H(rhs_b, rhs_v, dtau_b.col(col), dtau_v.col(col));
        };

        Eigen::Vector4d grad;
        const double phis[2] = {phi1, phi2}, gams[2] = {1.0, gamma};
        for (int k = 0; k < 2; ++k) {
            AftSubmodel &sm = sub[k];
            const double inv_s = 1.0 / std::sqrt(phis[k]);
            DoubleDouble dh{};
            rhs_b.setZero(p); rhs_v.setZero(q);
            for (int i = 0; i < sm.n; ++i) {
                dh.add(0.5 * (sm.a[i] * sm.m[i] - sm.del[i]));
                const double bi = -0.5 * inv_s * (sm.a[i] + sm.w[i] * sm.m[i]);
                sm.u_tmp[i] = bi;
                rhs_v[sm.g[sz(i)]] += gams[k] * bi;
            }
            rhs_b.segment(sm.p_off, sm.p).noalias() = sm.X_map().transpose() * sm.u_tmp;
            solve_dtau(k);
            grad[k] = dh.to_double() - 0.5 * trace_dW(k, phi1, phi2, gamma, v);
        }

        const double inv_alpha = 1.0 / alpha;
        rhs_b.setZero(p); rhs_v.noalias() = inv_alpha * v;
        solve_dtau(2);
        grad[2] = (-0.5 * static_cast<double>(q) + 0.5 * inv_alpha * v.squaredNorm())
                  - 0.5 * (trace_dW(2, phi1, phi2, gamma, v) - inv_alpha * hvv_diag.sum());

        rhs_b.setZero(p); rhs_b.tail(sub[1].p).noalias() = -(U2v * v);
        rhs_v.array() = u2_sum.array() - gamma * v.array() * w2_sum.array();
        solve_dtau(3);
        const double T_gamma = 2.0 * (gamma * hvv_diag.dot(w2_sum) - QK.bottomRows(sub[1].p).cwiseProduct(U2v).sum());
        grad[3] = u2_sum.dot(v) - 0.5 * (trace_dW(3, phi1, phi2, gamma, v) + T_gamma);

        if (!grad.allFinite()) return false;
        if (g_out) *g_out = grad;
        return true;
    }

    static Eigen::Vector4d project_grad(const Eigen::Vector4d &e, const Eigen::Vector4d &g, bool free_mask[4]) noexcept {
        Eigen::Vector4d gp = g;
        for (int j = 0; j < 4; ++j) {
            const bool blocked = (e[j] <= kEtaLb[j] + 1e-12 && g[j] <= 0.0) ||
                                 (e[j] >= kEtaUb[j] - 1e-12 && g[j] >= 0.0);
            free_mask[j] = !blocked;
            if (blocked) gp[j] = 0.0;
        }
        return gp;
    }

    bool compute_hessian_fd(
        const Eigen::Vector4d &e_base, const Eigen::Vector4d &g_base,
        const Eigen::VectorXd &b_base, const Eigen::VectorXd &v_base,
        double fd_tol, const int f_idx[4], int nf_cur, Eigen::MatrixXd &H_ff
    ) {
        H_ff.setZero(nf_cur, nf_cur);
        constexpr double h_fd = 1e-5;
        auto eval_fd = [&](int j, double step, Eigen::Vector4d &g_out) -> bool {
            Eigen::Vector4d e_p = e_base;
            e_p[j] += step;
            b_fd.noalias() = b_base + step * saved_dtau_b.col(j);
            v_fd.noalias() = v_base + step * saved_dtau_v.col(j);
            double f_tmp = 0.0;
            return eval_profile_and_grad(e_p, b_fd, v_fd, fd_tol, true, f_tmp, &g_out, nullptr, nullptr);
        };

        for (int a = 0; a < nf_cur; ++a) {
            const int j = f_idx[a];
            Eigen::Vector4d g_p, g_m;
            if (e_base[j] + h_fd <= kEtaUb[j] && e_base[j] - h_fd >= kEtaLb[j]) {
                if (!eval_fd(j, h_fd, g_p) || !eval_fd(j, -h_fd, g_m)) return false;
                for (int b = 0; b < nf_cur; ++b) H_ff(b, a) = -(g_p[f_idx[b]] - g_m[f_idx[b]]) / (2.0 * h_fd);
            } else {
                const double hj = (e_base[j] + h_fd <= kEtaUb[j]) ? h_fd : -h_fd;
                if (!eval_fd(j, hj, g_p)) return false;
                for (int b = 0; b < nf_cur; ++b) H_ff(b, a) = -(g_p[f_idx[b]] - g_base[f_idx[b]]) / hj;
            }
        }
        H_ff = 0.5 * (H_ff + H_ff.transpose());
        return H_ff.allFinite();
    }

    // Critical-cone curvature on non-strongly-active coordinates; projects candidates onto tangent cone.
    bool eval_crit_curv(
        const Eigen::Vector4d &e_base, const Eigen::Vector4d &g_base,
        const Eigen::VectorXd &b_base, const Eigen::VectorXd &v_base,
        double outer_tol, double fd_tol, int &nc_out, double &lmin_out, Eigen::Vector4d &dir_out
    ) {
        int c_idx[4], nc = 0;
        bool has_weak = false;
        for (int j = 0; j < 4; ++j) {
            const bool strong = (e_base[j] <= kEtaLb[j] + 1e-12 && g_base[j] < -outer_tol) ||
                                (e_base[j] >= kEtaUb[j] - 1e-12 && g_base[j] >  outer_tol);
            if (!strong) {
                c_idx[nc++] = j;
                if (e_base[j] <= kEtaLb[j] + 1e-12 || e_base[j] >= kEtaUb[j] - 1e-12) has_weak = true;
            }
        }
        nc_out = nc;
        dir_out.setZero();
        if (nc == 0) { lmin_out = NA_REAL; return true; }

        Eigen::MatrixXd H_cc;
        if (!compute_hessian_fd(e_base, g_base, b_base, v_base, fd_tol, c_idx, nc, H_cc)) {
            lmin_out = NA_REAL; return false;
        }
        Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd> es_c(H_cc);
        if (es_c.info() != Eigen::Success || !es_c.eigenvalues().allFinite()) {
            lmin_out = NA_REAL; return false;
        }
        const auto &evals = es_c.eigenvalues();
        const auto &evecs = es_c.eigenvectors();
        Eigen::VectorXd gc(nc);
        for (int a = 0; a < nc; ++a) gc[a] = g_base[c_idx[a]];

        if (!has_weak) {
            lmin_out = evals[0];
            Eigen::VectorXd q0 = evecs.col(0);
            if (gc.dot(q0) < 0.0) q0 = -q0;
            for (int a = 0; a < nc; ++a) dir_out[c_idx[a]] = q0[a];
            return true;
        }

        double best_rq = R_PosInf, best_gdot = -R_PosInf;
        Eigen::VectorXd best_v = Eigen::VectorXd::Zero(nc), inward_sum = Eigen::VectorXd::Zero(nc);
        auto test_cand = [&](Eigen::VectorXd cand) {
            for (int a = 0; a < nc; ++a) {
                const int j = c_idx[a];
                if (e_base[j] <= kEtaLb[j] + 1e-12 && cand[a] < 0.0) cand[a] = 0.0;
                if (e_base[j] >= kEtaUb[j] - 1e-12 && cand[a] > 0.0) cand[a] = 0.0;
            }
            const double nrm2 = cand.squaredNorm();
            if (nrm2 <= 1e-24) return;
            const Eigen::VectorXd v_unit = cand / std::sqrt(nrm2);
            const double rq = v_unit.dot(H_cc * v_unit), gd = gc.dot(v_unit);
            if (std::isfinite(rq) && (rq < best_rq - 1e-12 || (std::fabs(rq - best_rq) <= 1e-12 && gd > best_gdot))) {
                best_rq = rq; best_gdot = gd; best_v = v_unit;
            }
        };
        for (int k = 0; k < nc; ++k) { test_cand(evecs.col(k)); test_cand(-evecs.col(k)); }
        for (int a = 0; a < nc; ++a) {
            const int j = c_idx[a];
            Eigen::VectorXd ea = Eigen::VectorXd::Zero(nc);
            ea[a] = (e_base[j] >= kEtaUb[j] - 1e-12) ? -1.0 : 1.0;
            test_cand(ea);
            if (e_base[j] <= kEtaLb[j] + 1e-12) inward_sum[a] = 1.0;
            else if (e_base[j] >= kEtaUb[j] - 1e-12) inward_sum[a] = -1.0;
        }
        test_cand(inward_sum);

        lmin_out = std::isfinite(best_rq) ? best_rq : evals[0];
        for (int a = 0; a < nc; ++a) dir_out[c_idx[a]] = best_v[a];
        return true;
    }

    bool compute_outer_step(
        const Eigen::Vector4d &eta, const Eigen::Vector4d &g_cur, const Eigen::Vector4d &gp,
        const bool free_mask[4], const Eigen::VectorXd &beta, const Eigen::VectorXd &v,
        double fd_tol, double max_d_inf, Eigen::Vector4d &dir_full
    ) {
        int free_idx[4], nf = 0;
        for (int j = 0; j < 4; ++j) if (free_mask[j]) free_idx[nf++] = j;
        if (nf == 0) return false;

        Eigen::MatrixXd H_ff;
        const bool hess_ok = compute_hessian_fd(eta, g_cur, beta, v, fd_tol, free_idx, nf, H_ff);
        Eigen::VectorXd g_f(nf), d_f = Eigen::VectorXd::Zero(nf);
        for (int a = 0; a < nf; ++a) g_f[a] = g_cur[free_idx[a]];

        bool eig_ok = false;
        if (hess_ok) {
            Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd> es(H_ff);
            if (es.info() == Eigen::Success && es.eigenvalues().allFinite()) {
                eig_ok = true;
                const auto &evals = es.eigenvalues();
                const auto &evecs = es.eigenvectors();
                const double lmin = evals[0], lmax = std::max(1.0, evals.cwiseAbs().maxCoeff());
                if (lmin > 1e-8 * lmax) {
                    d_f = evecs * (evals.cwiseInverse().asDiagonal() * (evecs.transpose() * g_f));
                } else {
                    const double mu = std::max(1e-4, -lmin + 1e-3 * lmax);
                    d_f = evecs * ((evals.array() + mu).inverse().matrix().asDiagonal() * (evecs.transpose() * g_f));
                }
            }
        }
        if (!eig_ok) d_f = g_f / std::max(1.0, g_f.lpNorm<Eigen::Infinity>());

        dir_full.setZero();
        for (int a = 0; a < nf; ++a) dir_full[free_idx[a]] = d_f[a];
        const double d_inf = dir_full.lpNorm<Eigen::Infinity>();
        if (d_inf > max_d_inf) dir_full *= (max_d_inf / d_inf);
        if (g_cur.dot(dir_full) <= 0.0) dir_full = gp / std::max(1.0, gp.lpNorm<Eigen::Infinity>());
        return true;
    }

    bool try_outer_ls(
        const Eigen::Vector4d &eta, const Eigen::Vector4d &g_cur, double f_cur,
        const Eigen::VectorXd &beta, const Eigen::VectorXd &v,
        const Eigen::Vector4d &dir, bool strict_inc, double inner_tol,
        Eigen::Vector4d &eta_acc, double &f_acc
    ) {
        bool fm_cur[4];
        const double grad_inf_cur = project_grad(eta, g_cur, fm_cur).lpNorm<Eigen::Infinity>();
        const double f_scale = 1.0 + std::fabs(f_cur);
        // Near convergence, sub-ULP / inner-tol noise in p.bvh can mask tiny true increases.
        const double f_tol = 1e-11 * f_scale;
        double step = 1.0;
        for (int ls = 0; ls < 30; ++ls, step *= 0.5) {
            const Eigen::Vector4d eta_try = clamp_eta(eta + step * dir);
            const Eigen::Vector4d delta = eta_try - eta;
            if (delta.lpNorm<Eigen::Infinity>() < 1e-14) break;
            const double slope = g_cur.dot(delta);
            if (!strict_inc && slope <= 0.0) continue;
            b_try_out = beta; v_try_out = v;
            double f_try = 0.0;
            if (!eval_profile_and_grad(eta_try, b_try_out, v_try_out, inner_tol, false, f_try, nullptr, nullptr, nullptr)) {
                continue;
            }
            if (strict_inc ? (f_try > f_cur + 1e-12) : (f_try >= f_cur + 1e-4 * slope)) {
                eta_acc = eta_try; f_acc = f_try;
                return true;
            }
            if (!strict_inc && slope <= 1e-7 * f_scale && f_try >= f_cur - f_tol) {
                Eigen::Vector4d g_try;
                double f_g = f_try;
                if (eval_profile_and_grad(eta_try, b_try_out, v_try_out, inner_tol, true, f_g, &g_try, nullptr, nullptr)) {
                    bool fm_try[4];
                    if (project_grad(eta_try, g_try, fm_try).lpNorm<Eigen::Infinity>() < grad_inf_cur) {
                        eta_acc = eta_try; f_acc = f_g;
                        return true;
                    }
                }
            }
        }
        return false;
    }

    bool finalize_outer_check(
        const Eigen::Vector4d &eta, Eigen::VectorXd &beta, Eigen::VectorXd &v,
        double outer_tol, double fd_tol, double &conv_val, int &converged,
        double &f_cur, double &h1_cur, double &h_cur, double &pbvh_cur, JmAftOuterDiag *diag_out
    ) {
        Eigen::Vector4d g_cur;
        if (!eval_profile_and_grad(eta, beta, v, fd_tol, true, f_cur, &g_cur, &h1_cur, &h_cur, &pbvh_cur)) return false;

        const Eigen::MatrixXd final_S_inv = S_inv;
        const Eigen::VectorXd final_hvv_diag = hvv_diag;
        const bool final_inner_indef = last_inner_indef;
        saved_dtau_b = dtau_b;
        saved_dtau_v = dtau_v;

        bool fm[4], bound_act[4], any_bound = false;
        conv_val = project_grad(eta, g_cur, fm).lpNorm<Eigen::Infinity>();
        const double raw_grad_inf = g_cur.lpNorm<Eigen::Infinity>();
        for (int j = 0; j < 4; ++j) {
            bound_act[j] = (!fm[j]) || (eta[j] <= kEtaLb[j] + 1e-8) || (eta[j] >= kEtaUb[j] - 1e-8);
            any_bound = any_bound || bound_act[j];
        }

        int nc_f = 0;
        double lmin_f = NA_REAL;
        Eigen::Vector4d unused_dir = Eigen::Vector4d::Zero();
        const bool hess_ok_f = eval_crit_curv(eta, g_cur, beta, v, outer_tol, fd_tol, nc_f, lmin_f, unused_dir);

        // Restore final-point workspaces after FD perturbations.
        S_inv = final_S_inv;
        hvv_diag = final_hvv_diag;
        last_inner_indef = final_inner_indef;

        const bool grad_ok = (conv_val < outer_tol);
        const bool second_order_ok = (nc_f == 0) || (hess_ok_f && std::isfinite(lmin_f) && lmin_f >= -1e-6);
        converged = (grad_ok && second_order_ok) ? 1 : 0;

        if (diag_out) {
            diag_out->raw_grad_inf = raw_grad_inf;
            diag_out->proj_grad_inf = conv_val;
            diag_out->hessian_min_eig = lmin_f;
            for (int j = 0; j < 4; ++j) diag_out->boundary_active[j] = bound_act[j];
            diag_out->convergence_status =
                (converged == 1)
                    ? (any_bound ? "Boundary-active approximate first-order KKT stationarity reached"
                                 : "Approximate first-order KKT stationarity reached; no significant negative curvature detected in the tested free-coordinate subspace")
                    : (grad_ok && nc_f > 0 && hess_ok_f && std::isfinite(lmin_f) && lmin_f < -1e-6)
                        ? "First-order stationarity reached with unresolved negative curvature"
                        : "Not converged";
        }
        return true;
    }

    bool eval_block_se(const Eigen::MatrixXd &cov_mat, double *se_out) const noexcept {
        bool ok = true;
        for (int k = 0; k < 2; ++k) {
            const AftSubmodel &sm = sub[k];
            Eigen::MatrixXd Ckk = cov_mat.block(sm.p_off, sm.p_off, sm.p, sm.p);
            ok = eval_se_from_hinv(sm.p, sm.use_pc ? &sm.R_inv : nullptr, Ckk.data(), sz(sm.p), se_out + sm.p_off) && ok;
        }
        return ok;
    }

    bool compute_active_sandwich(
        const Eigen::VectorXd &beta, const std::vector<int> &act_idx,
        std::vector<double> &cov_out, std::vector<double> &se_out, std::vector<double> &se_v_out,
        double &df_eff_out, bool &se_finite_out, char *err_buf, std::size_t err_cap
    ) {
        const int pA = static_cast<int>(act_idx.size());
        df_eff_out = 0.0; se_finite_out = true;
        if (pA == 0) {
            for (int c = 0; c < q; ++c) {
                const double hvv_c = 1.0 / d_vec[c];
                se_v_out[sz(c)] = (std::isfinite(hvv_c) && hvv_c > 0.0) ? std::sqrt(hvv_c) : NA_REAL;
            }
            return true;
        }

        const bool any_pc = sub[0].use_pc || sub[1].use_pc;
        if (any_pc && pA != p) {
            std::snprintf(err_buf, err_cap, "QR preconditioning requires full active set at lambda=%.6g", pen_lam);
            return false;
        }

        Eigen::MatrixXd S_A(pA, pA), A_pen(pA, pA), M_A(pA, pA);
        for (int b = 0; b < pA; ++b) {
            for (int a = 0; a < pA; ++a) S_A(a, b) = S(act_idx[sz(a)], act_idx[sz(b)]);
        }
        A_pen = S_A;
        if (pen_active) {
            eval_pen_sum(beta, &pen_diag, nullptr);
            for (int a = 0; a < pA; ++a) A_pen(a, a) += pen_diag[act_idx[sz(a)]];
        }
        if (!invert_spd_equil(A_pen, M_A)) {
            std::snprintf(err_buf, err_cap, "Singular penalized active Schur matrix at lambda=%.6g", pen_lam);
            return false;
        }

        const Eigen::MatrixXd MS_A = M_A * S_A;
        df_eff_out = MS_A.trace();
        Eigen::MatrixXd C_A = MS_A * M_A;
        C_A = 0.5 * (C_A + C_A.transpose());

        if (any_pc) {
            Eigen::MatrixXd Rinv_full = Eigen::MatrixXd::Identity(p, p);
            for (int k = 0; k < 2; ++k) {
                const AftSubmodel &sm = sub[k];
                if (!sm.use_pc) continue;
                for (int c = 0; c < sm.p; ++c) {
                    for (int r = 0; r <= c; ++r) {
                        Rinv_full(sm.p_off + r, sm.p_off + c) = sm.R_inv[sz(r) + sz(sm.p) * sz(c)].to_double();
                    }
                }
            }
            Eigen::MatrixXd C_orig = Rinv_full * C_A * Rinv_full.transpose();
            C_orig = 0.5 * (C_orig + C_orig.transpose());
            std::copy_n(C_orig.data(), sz(p) * sz(p), cov_out.data());
            se_finite_out = eval_block_se(C_A, se_out.data());
        } else {
            for (int b = 0; b < pA; ++b) {
                const int jb = act_idx[sz(b)];
                for (int a = 0; a < pA; ++a) cov_out[sz(act_idx[sz(a)]) + sz(p) * sz(jb)] = C_A(a, b);
            }
            for (int a = 0; a < pA; ++a) {
                const int j = act_idx[sz(a)];
                const double v_jj = C_A(a, a);
                if (std::isfinite(v_jj) && v_jj >= 0.0) se_out[sz(j)] = std::sqrt(v_jj);
                else { se_out[sz(j)] = NA_REAL; se_finite_out = false; }
            }
        }

        Eigen::VectorXd kA(pA), MkA(pA);
        for (int c = 0; c < q; ++c) {
            for (int a = 0; a < pA; ++a) kA[a] = K(act_idx[sz(a)], c);
            MkA.noalias() = M_A * kA;
            const double hvv_c = 1.0 / d_vec[c] + kA.dot(MkA);
            se_v_out[sz(c)] = (std::isfinite(hvv_c) && hvv_c > 0.0) ? std::sqrt(hvv_c) : NA_REAL;
        }
        return true;
    }
};

// ============================================================================
// R SEXP Validation and Result Packing Helpers
// ============================================================================

inline SEXP alloc_real_copy(fhl::ProtectGuard &pg, const std::vector<double> &v) {
    SEXP s = pg.protect(Rf_allocVector(REALSXP, static_cast<R_xlen_t>(v.size())));
    std::copy_n(v.data(), v.size(), REAL(s));
    return s;
}

inline void set_list_names(fhl::ProtectGuard &pg, SEXP list_s, const char *const *names, int n) {
    SEXP nms = pg.protect(Rf_allocVector(STRSXP, n));
    for (int k = 0; k < n; ++k) SET_STRING_ELT(nms, k, Rf_mkChar(names[k]));
    Rf_setAttrib(list_s, R_NamesSymbol, nms);
}

JmAftRawInputs validate_jm_aft_inputs(
    SEXP y1_s, SEXP X1_s, SEXP del1_s, SEXP y2_s, SEXP X2_s, SEXP del2_s,
    SEXP grp1_s, SEXP grp2_s, SEXP qq_s, const char *fn
) {
    if (TYPEOF(y1_s) != REALSXP || TYPEOF(X1_s) != REALSXP || !Rf_isMatrix(X1_s) || TYPEOF(del1_s) != REALSXP ||
        TYPEOF(y2_s) != REALSXP || TYPEOF(X2_s) != REALSXP || !Rf_isMatrix(X2_s) || TYPEOF(del2_s) != REALSXP ||
        TYPEOF(grp1_s) != INTSXP || TYPEOF(grp2_s) != INTSXP) {
        fhl::throw_error("Invalid SEXP types in %s", fn);
    }
    if (Rf_length(qq_s) != 1 || (TYPEOF(qq_s) != INTSXP && TYPEOF(qq_s) != REALSXP)) {
        fhl::throw_error("qq_s must be an integer scalar >= 2 in %s", fn);
    }
    const int qq = Rf_asInteger(qq_s);
    if (qq == NA_INTEGER || qq < 2) fhl::throw_error("qq must be >= 2 in %s", fn);

    SEXP y_s[2] = {y1_s, y2_s}, X_s[2] = {X1_s, X2_s}, d_s[2] = {del1_s, del2_s}, g_s[2] = {grp1_s, grp2_s};
    const char *yn[2] = {"y1", "y2"}, *Xn[2] = {"X1", "X2"}, *dn[2] = {"del1", "del2"}, *gn[2] = {"grp1", "grp2"};

    JmAftRawInputs inp;
    inp.qq = qq;
    for (int k = 0; k < 2; ++k) {
        inp.n[k] = Rf_nrows(X_s[k]);
        inp.p[k] = Rf_ncols(X_s[k]);
        if (inp.n[k] < 1 || inp.p[k] < 1 ||
            Rf_length(y_s[k]) != inp.n[k] || Rf_length(d_s[k]) != inp.n[k] || Rf_length(g_s[k]) != inp.n[k]) {
            fhl::throw_error("Invalid dimensions in %s", fn);
        }
        inp.y[k] = REAL(y_s[k]); inp.X[k] = REAL(X_s[k]);
        inp.del[k] = REAL(d_s[k]); inp.grp[k] = INTEGER(g_s[k]);

        check_finite_vec(inp.y[k], sz(inp.n[k]), yn[k], fn);
        check_finite_vec(inp.X[k], fhl::checked_mul_size(sz(inp.n[k]), sz(inp.p[k]), fn), Xn[k], fn);
        check_finite_vec(inp.del[k], sz(inp.n[k]), dn[k], fn);

        int n_ev = 0;
        for (int i = 0; i < inp.n[k]; ++i) {
            if (inp.del[k][i] != 0.0 && inp.del[k][i] != 1.0) fhl::throw_error("%s must contain only 0 and 1 in %s", dn[k], fn);
            if (inp.del[k][i] == 1.0) ++n_ev;
            if (inp.grp[k][i] == NA_INTEGER || inp.grp[k][i] < 1 || inp.grp[k][i] > qq) {
                fhl::throw_error("%s index out of range 1..qq in %s", gn[k], fn);
            }
        }
        if (n_ev < 1) fhl::throw_error("Both submodels require at least one uncensored event in %s", fn);
    }
    if (inp.p[0] > std::numeric_limits<int>::max() - inp.p[1] ||
        (inp.p[0] + inp.p[1]) > std::numeric_limits<int>::max() - qq) {
        fhl::throw_error("Parameter dimension overflow in %s", fn);
    }
    return inp;
}

struct JmAftVsArgs {
    int pen_type = 0, L = 0, maxiter = 200;
    const double *lam_ptr = nullptr;
    double pen_param = 3.7, tol = 1e-8, zero_tol = 1e-4, eps_lqa = 1e-8;
    std::vector<int> pen_mask;
    bool any_pen_mask = false, warm_start = false;
    bool has_init_b = false, has_init_v = false, has_init_t = false;
};

JmAftVsArgs parse_jm_aft_vs_args(
    int p, int q, SEXP pen_type_s, SEXP lambda_s, SEXP pen_param_s, SEXP pen_mask_s,
    SEXP init_beta_s, SEXP init_v_s, SEXP init_theta_s, SEXP control_s, const char *fn
) {
    JmAftVsArgs a;
    if (Rf_length(pen_type_s) != 1 || (TYPEOF(pen_type_s) != INTSXP && TYPEOF(pen_type_s) != REALSXP)) {
        fhl::throw_error("pen_type must be an integer scalar in {0, 1, 2} in %s", fn);
    }
    a.pen_type = Rf_asInteger(pen_type_s);
    if (a.pen_type == NA_INTEGER || a.pen_type < 0 || a.pen_type > 2) {
        fhl::throw_error("pen_type must be 0 (LASSO), 1 (SCAD), or 2 (HL) in %s", fn);
    }
    if (TYPEOF(lambda_s) != REALSXP || Rf_length(lambda_s) < 1) {
        fhl::throw_error("lambda must be a non-empty numeric vector in %s", fn);
    }
    a.L = Rf_length(lambda_s);
    a.lam_ptr = REAL(lambda_s);
    for (int g = 0; g < a.L; ++g) {
        if (!std::isfinite(a.lam_ptr[g]) || a.lam_ptr[g] < 0.0) {
            fhl::throw_error("lambda must contain finite non-negative values in %s", fn);
        }
    }
    if (Rf_length(pen_param_s) != 1 || (TYPEOF(pen_param_s) != REALSXP && TYPEOF(pen_param_s) != INTSXP)) {
        fhl::throw_error("pen_param must be a finite numeric scalar in %s", fn);
    }
    a.pen_param = Rf_asReal(pen_param_s);
    if (!std::isfinite(a.pen_param) || (a.pen_type == 1 && a.pen_param <= 2.0) || (a.pen_type == 2 && a.pen_param <= 0.0)) {
        fhl::throw_error("Invalid pen_param (SCAD requires a > 2; HL requires b > 0) in %s", fn);
    }
    if ((TYPEOF(pen_mask_s) != INTSXP && TYPEOF(pen_mask_s) != LGLSXP) || Rf_length(pen_mask_s) != p) {
        fhl::throw_error("pen_mask must be an integer/logical vector of length p1+p2 in %s", fn);
    }
    a.pen_mask.resize(sz(p));
    const int *pm_raw = (TYPEOF(pen_mask_s) == INTSXP) ? INTEGER(pen_mask_s) : LOGICAL(pen_mask_s);
    for (int j = 0; j < p; ++j) {
        if (pm_raw[j] == NA_INTEGER || (pm_raw[j] != 0 && pm_raw[j] != 1)) {
            fhl::throw_error("pen_mask must contain only 0 or 1 in %s", fn);
        }
        a.pen_mask[sz(j)] = pm_raw[j];
        if (pm_raw[j] != 0) a.any_pen_mask = true;
    }

    if (!Rf_isNull(control_s)) {
        if (TYPEOF(control_s) != REALSXP || Rf_length(control_s) != 5) {
            fhl::throw_error("control must be NULL or numeric length 5 in %s", fn);
        }
        const double *ctrl = REAL(control_s);
        check_finite_vec(ctrl, 5, "control", fn);
        if (ctrl[0] < 1.0 || ctrl[0] > static_cast<double>(std::numeric_limits<int>::max()) ||
            ctrl[1] <= 0.0 || ctrl[2] < 0.0 || ctrl[3] <= 0.0) {
            fhl::throw_error("Invalid control values in %s", fn);
        }
        a.maxiter = static_cast<int>(ctrl[0]);
        a.tol = ctrl[1]; a.zero_tol = ctrl[2]; a.eps_lqa = ctrl[3];
        a.warm_start = (ctrl[4] != 0.0);
    }

    a.has_init_b = !Rf_isNull(init_beta_s);
    a.has_init_v = !Rf_isNull(init_v_s);
    a.has_init_t = !Rf_isNull(init_theta_s);
    if (a.has_init_b && (TYPEOF(init_beta_s) != REALSXP || Rf_length(init_beta_s) != p)) {
        fhl::throw_error("init_beta must be NULL or numeric length p1+p2 in %s", fn);
    }
    if (a.has_init_v && (TYPEOF(init_v_s) != REALSXP || Rf_length(init_v_s) != q)) {
        fhl::throw_error("init_v must be NULL or numeric length qq in %s", fn);
    }
    if (a.has_init_t && (TYPEOF(init_theta_s) != REALSXP || Rf_length(init_theta_s) != 4)) {
        fhl::throw_error("init_theta must be NULL or numeric length 4 in %s", fn);
    }
    if (a.has_init_b) check_finite_vec(REAL(init_beta_s), sz(p), "init_beta", fn);
    if (a.has_init_v) check_finite_vec(REAL(init_v_s), sz(q), "init_v", fn);
    if (a.has_init_t) {
        const double *th = REAL(init_theta_s);
        check_finite_vec(th, 4, "init_theta", fn);
        if (th[0] <= 0.0 || th[1] <= 0.0 || th[2] <= 0.0) {
            fhl::throw_error("init_theta phi1, phi2, alpha must be > 0 in %s", fn);
        }
    }
    return a;
}

SEXP pack_jm_aft_result(const JmAftFitResult &res) {
    fhl::ProtectGuard pg;
    SEXP out = pg.protect(Rf_allocVector(VECSXP, 23));
    SEXP bound_s = pg.protect(Rf_allocVector(LGLSXP, 4));
    for (int j = 0; j < 4; ++j) LOGICAL(bound_s)[j] = res.diag.boundary_active[j] ? 1 : 0;

    SET_VECTOR_ELT(out, 0,  alloc_real_copy(pg, res.beta));
    SET_VECTOR_ELT(out, 1,  alloc_real_copy(pg, res.se_b));
    SET_VECTOR_ELT(out, 2,  alloc_real_copy(pg, res.v));
    SET_VECTOR_ELT(out, 3,  alloc_real_copy(pg, res.se_v));
    SET_VECTOR_ELT(out, 4,  Rf_ScalarReal(res.phi1));
    SET_VECTOR_ELT(out, 5,  Rf_ScalarReal(res.phi2));
    SET_VECTOR_ELT(out, 6,  Rf_ScalarReal(res.alpha));
    SET_VECTOR_ELT(out, 7,  Rf_ScalarReal(res.gamma));
    SET_VECTOR_ELT(out, 8,  Rf_ScalarReal(res.corr));
    SET_VECTOR_ELT(out, 9,  Rf_ScalarReal(res.h1));
    SET_VECTOR_ELT(out, 10, Rf_ScalarReal(res.h));
    SET_VECTOR_ELT(out, 11, Rf_ScalarReal(res.pbvh));
    SET_VECTOR_ELT(out, 12, Rf_ScalarReal(res.cAIC));
    SET_VECTOR_ELT(out, 13, Rf_ScalarReal(res.rAIC));
    SET_VECTOR_ELT(out, 14, Rf_ScalarInteger(res.iter));
    SET_VECTOR_ELT(out, 15, Rf_ScalarReal(res.conv_val));
    SET_VECTOR_ELT(out, 16, Rf_ScalarInteger(res.converged));
    SET_VECTOR_ELT(out, 17, Rf_ScalarReal(res.diag.raw_grad_inf));
    SET_VECTOR_ELT(out, 18, Rf_ScalarReal(res.diag.proj_grad_inf));
    SET_VECTOR_ELT(out, 19, Rf_ScalarReal(res.diag.hessian_min_eig));
    SET_VECTOR_ELT(out, 20, bound_s);
    SET_VECTOR_ELT(out, 21, Rf_mkString(res.diag.convergence_status));
    SET_VECTOR_ELT(out, 22, Rf_ScalarLogical(res.sep_suspected ? 1 : 0));
    return out;
}

SEXP pack_jm_aft_vs_result(
    int p, int L, const double *lam_ptr, int best_g, const std::vector<JmAftVsGridPoint> &results
) {
    const JmAftVsGridPoint &sel = results[sz(best_g)];
    fhl::ProtectGuard pg;

    static const char *const path_names[15] = {
        "lambda", "beta", "bic", "pv_h", "df", "n_sel1", "n_sel2",
        "phi1", "phi2", "alpha", "gamma", "iter", "converged", "valid", "inner_indef"
    };
    SEXP path_s = pg.protect(Rf_allocVector(VECSXP, 15));
    auto alloc_p = [&](int slot, SEXPTYPE type) {
        SEXP v = pg.protect(Rf_allocVector(type, L));
        SET_VECTOR_ELT(path_s, slot, v);
        return v;
    };
    SEXP p_beta_s = pg.protect(Rf_allocMatrix(REALSXP, p, L));
    SET_VECTOR_ELT(path_s, 1, p_beta_s);
    double *p_lam   = REAL(alloc_p(0, REALSXP)),  *p_bic   = REAL(alloc_p(2, REALSXP));
    double *p_pvh   = REAL(alloc_p(3, REALSXP)),  *p_df    = REAL(alloc_p(4, REALSXP));
    int    *p_nsel1 = INTEGER(alloc_p(5, INTSXP)), *p_nsel2 = INTEGER(alloc_p(6, INTSXP));
    double *p_phi1  = REAL(alloc_p(7, REALSXP)),  *p_phi2  = REAL(alloc_p(8, REALSXP));
    double *p_alpha = REAL(alloc_p(9, REALSXP)),  *p_gamma = REAL(alloc_p(10, REALSXP));
    int    *p_iter  = INTEGER(alloc_p(11, INTSXP)), *p_conv  = INTEGER(alloc_p(12, INTSXP));
    int    *p_valid = INTEGER(alloc_p(13, INTSXP)), *p_indef = INTEGER(alloc_p(14, INTSXP));

    for (int g = 0; g < L; ++g) {
        const auto &r = results[sz(g)];
        p_lam[g] = lam_ptr[g];
        double *bcol = REAL(p_beta_s) + sz(g) * sz(p);
        if (r.ok && static_cast<int>(r.beta.size()) == p) std::copy_n(r.beta.data(), p, bcol);
        else std::fill_n(bcol, p, NA_REAL);
        p_bic[g] = r.bic; p_pvh[g] = r.pv_h; p_df[g] = r.df;
        p_nsel1[g] = r.n_sel1; p_nsel2[g] = r.n_sel2;
        p_phi1[g] = r.phi1; p_phi2[g] = r.phi2; p_alpha[g] = r.alpha; p_gamma[g] = r.gamma;
        p_iter[g] = r.iter; p_conv[g] = r.converged; p_valid[g] = r.valid; p_indef[g] = r.inner_indef;
    }
    set_list_names(pg, path_s, path_names, 15);

    static const char *const out_names[23] = {
        "beta", "se", "cov_beta", "v", "se_v",
        "phi1", "phi2", "alpha", "gamma", "corr",
        "h1", "h", "pv_h", "pbvh", "df", "bic",
        "lambda_opt", "opt_idx", "iter", "conv_val", "converged", "inner_indef", "path"
    };
    SEXP out = pg.protect(Rf_allocVector(VECSXP, 23));
    SEXP cov_s = pg.protect(Rf_allocMatrix(REALSXP, p, p));
    std::copy_n(sel.cov_beta.data(), sz(p) * sz(p), REAL(cov_s));

    SET_VECTOR_ELT(out, 0,  alloc_real_copy(pg, sel.beta));
    SET_VECTOR_ELT(out, 1,  alloc_real_copy(pg, sel.se));
    SET_VECTOR_ELT(out, 2,  cov_s);
    SET_VECTOR_ELT(out, 3,  alloc_real_copy(pg, sel.v));
    SET_VECTOR_ELT(out, 4,  alloc_real_copy(pg, sel.se_v));
    SET_VECTOR_ELT(out, 5,  Rf_ScalarReal(sel.phi1));
    SET_VECTOR_ELT(out, 6,  Rf_ScalarReal(sel.phi2));
    SET_VECTOR_ELT(out, 7,  Rf_ScalarReal(sel.alpha));
    SET_VECTOR_ELT(out, 8,  Rf_ScalarReal(sel.gamma));
    SET_VECTOR_ELT(out, 9,  Rf_ScalarReal(sel.corr));
    SET_VECTOR_ELT(out, 10, Rf_ScalarReal(sel.h1));
    SET_VECTOR_ELT(out, 11, Rf_ScalarReal(sel.h));
    SET_VECTOR_ELT(out, 12, Rf_ScalarReal(sel.pv_h));
    SET_VECTOR_ELT(out, 13, Rf_ScalarReal(sel.pbvh));
    SET_VECTOR_ELT(out, 14, Rf_ScalarReal(sel.df));
    SET_VECTOR_ELT(out, 15, Rf_ScalarReal(sel.bic));
    SET_VECTOR_ELT(out, 16, Rf_ScalarReal(lam_ptr[best_g]));
    SET_VECTOR_ELT(out, 17, Rf_ScalarInteger(best_g + 1));
    SET_VECTOR_ELT(out, 18, Rf_ScalarInteger(sel.iter));
    SET_VECTOR_ELT(out, 19, Rf_ScalarReal(sel.conv_val));
    SET_VECTOR_ELT(out, 20, Rf_ScalarInteger(sel.converged));
    SET_VECTOR_ELT(out, 21, Rf_ScalarInteger(sel.inner_indef));
    SET_VECTOR_ELT(out, 22, path_s);
    set_list_names(pg, out, out_names, 23);
    return out;
}

} // namespace

// ============================================================================
// Exported C ABI Entrypoints (wrapped in fhl::fhl_guard_call)
// ============================================================================

extern "C" {

SEXP fhl_fit_jm_aft(
    SEXP y1_s, SEXP X1_s, SEXP del1_s, SEXP y2_s, SEXP X2_s, SEXP del2_s,
    SEXP grp1_s, SEXP grp2_s, SEXP qq_s, SEXP maxiter_s
) {
    return fhl::fhl_guard_call([&]() -> SEXP {
        const char *fn = "fhl_fit_jm_aft";
        const JmAftRawInputs inp = validate_jm_aft_inputs(
            y1_s, X1_s, del1_s, y2_s, X2_s, del2_s, grp1_s, grp2_s, qq_s, fn
        );
        if (Rf_length(maxiter_s) != 1 || (TYPEOF(maxiter_s) != INTSXP && TYPEOF(maxiter_s) != REALSXP)) {
            fhl::throw_error("maxiter_s must be an integer scalar >= 1 in %s", fn);
        }
        const int maxiter = Rf_asInteger(maxiter_s);
        if (maxiter == NA_INTEGER || maxiter < 1) fhl::throw_error("maxiter must be >= 1 in %s", fn);

        JmAftSolver solver;
        solver.init(inp, true);
        return pack_jm_aft_result(solver.fit_unpenalized(maxiter));
    });
}

SEXP fhl_fit_jm_aft_vs(
    SEXP y1_s, SEXP X1_s, SEXP del1_s, SEXP y2_s, SEXP X2_s, SEXP del2_s,
    SEXP grp1_s, SEXP grp2_s, SEXP qq_s,
    SEXP pen_type_s, SEXP lambda_s, SEXP pen_param_s, SEXP pen_mask_s,
    SEXP init_beta_s, SEXP init_v_s, SEXP init_theta_s, SEXP control_s
) {
    return fhl::fhl_guard_call([&]() -> SEXP {
        const char *fn = "fhl_fit_jm_aft_vs";
        const JmAftRawInputs inp = validate_jm_aft_inputs(
            y1_s, X1_s, del1_s, y2_s, X2_s, del2_s, grp1_s, grp2_s, qq_s, fn
        );
        const int p = inp.p[0] + inp.p[1], q = inp.qq;
        const JmAftVsArgs args = parse_jm_aft_vs_args(
            p, q, pen_type_s, lambda_s, pen_param_s, pen_mask_s,
            init_beta_s, init_v_s, init_theta_s, control_s, fn
        );

        bool has_unpen_grid = false, has_pen_grid = false;
        for (int g = 0; g < args.L; ++g) {
            if (args.lam_ptr[g] > 0.0 && args.any_pen_mask) has_pen_grid = true;
            else has_unpen_grid = true;
        }

        // Unpenalized grid points (lambda <= 0) always initialize from this unpenalized state so
        // penalized Step-0 LASSO starts never leak into lambda == 0.
        Eigen::Vector4d eta_unpen, eta_pen;
        Eigen::VectorXd beta_unpen(p), v_unpen(q), beta_pen(p), v_pen(q);
        if (has_unpen_grid || !args.has_init_b || !args.has_init_v || !args.has_init_t) {
            JmAftSolver init_solver;
            init_solver.init(inp, true);
            init_solver.default_init(eta_unpen, beta_unpen, v_unpen);
            int it0 = 0, conv0 = 0;
            double cv0 = 0.0, f0 = 0.0, h10 = 0.0, h0 = 0.0, pbvh0 = 0.0;
            Eigen::Vector4d eta_try = eta_unpen;
            Eigen::VectorXd b_try = beta_unpen, v_try = v_unpen;
            if (init_solver.optimize_outer<true>(eta_try, b_try, v_try, args.maxiter, args.tol,
                                                 it0, cv0, conv0, f0, h10, h0, pbvh0)) {
                eta_unpen = eta_try; beta_unpen = b_try; v_unpen = v_try;
            }
            init_solver.unprecond_beta(beta_unpen.data());
        }

        eta_pen = eta_unpen; beta_pen = beta_unpen; v_pen = v_unpen;
        if (args.has_init_b) beta_pen = Eigen::Map<const Eigen::VectorXd>(REAL(init_beta_s), p);
        if (args.has_init_v) v_pen = Eigen::Map<const Eigen::VectorXd>(REAL(init_v_s), q);
        if (args.has_init_t) {
            const double *th = REAL(init_theta_s);
            eta_pen = clamp_eta(Eigen::Vector4d(std::log(th[0]), std::log(th[1]), std::log(th[2]), th[3]));
        }

        std::vector<JmAftVsGridPoint> results(sz(args.L));
        const int nth = (!args.warm_start && args.L > 1) ? std::min(args.L, fhl::fhl_omp_threads()) : 1;

        auto make_pool = [&](bool allow_pc) {
            std::vector<JmAftSolver> pool(sz(nth));
            for (int i = 0; i < nth; ++i) {
                pool[sz(i)].init(inp, allow_pc);
                pool[sz(i)].set_penalty_config(args.pen_type, args.pen_param, args.eps_lqa, args.pen_mask);
            }
            return pool;
        };
        std::vector<JmAftSolver> pool_unpen = has_unpen_grid ? make_pool(true)  : std::vector<JmAftSolver>{};
        std::vector<JmAftSolver> pool_pen   = has_pen_grid   ? make_pool(false) : std::vector<JmAftSolver>{};

        fhl::check_interrupt();
        if (nth <= 1) {
            Eigen::Vector4d cur_eta = eta_pen;
            Eigen::VectorXd cur_beta = beta_pen, cur_v = v_pen;
            for (int g = 0; g < args.L; ++g) {
                fhl::check_interrupt();
                const bool is_pen_g = (args.lam_ptr[g] > 0.0 && args.any_pen_mask);
                JmAftSolver &sv = is_pen_g ? pool_pen[0] : pool_unpen[0];
                sv.set_lambda(args.lam_ptr[g]);
                const Eigen::Vector4d &e0 = is_pen_g ? (args.warm_start ? cur_eta : eta_pen) : eta_unpen;
                const Eigen::VectorXd &b0 = is_pen_g ? (args.warm_start ? cur_beta : beta_pen) : beta_unpen;
                const Eigen::VectorXd &v0 = is_pen_g ? (args.warm_start ? cur_v : v_pen) : v_unpen;
                Eigen::Vector4d next_eta;
                Eigen::VectorXd next_beta, next_v;
                const bool ok = sv.fit_vs_point<true>(
                    e0, b0, v0, args.maxiter, args.tol, args.zero_tol, results[sz(g)],
                    args.warm_start ? &next_eta : nullptr,
                    args.warm_start ? &next_beta : nullptr,
                    args.warm_start ? &next_v : nullptr
                );
                if (args.warm_start && ok && results[sz(g)].valid) {
                    cur_eta = next_eta; cur_beta = next_beta; cur_v = next_v;
                }
            }
        } else {
            FHL_OMP_FOR(num_threads(nth) schedule(dynamic, 1))
            for (int g = 0; g < args.L; ++g) {
                try {
                    const int tid = omp_get_thread_num();
                    const bool is_pen_g = (args.lam_ptr[g] > 0.0 && args.any_pen_mask);
                    JmAftSolver &sv = is_pen_g ? pool_pen[sz(tid)] : pool_unpen[sz(tid)];
                    sv.set_lambda(args.lam_ptr[g]);
                    sv.fit_vs_point<false>(is_pen_g ? eta_pen : eta_unpen,
                                           is_pen_g ? beta_pen : beta_unpen,
                                           is_pen_g ? v_pen : v_unpen,
                                           args.maxiter, args.tol, args.zero_tol, results[sz(g)]);
                } catch (const std::exception &e) {
                    results[sz(g)].ok = false;
                    std::snprintf(results[sz(g)].err_buf, sizeof(results[sz(g)].err_buf), "%s", e.what());
                } catch (...) {
                    results[sz(g)].ok = false;
                    std::snprintf(results[sz(g)].err_buf, sizeof(results[sz(g)].err_buf), "Unknown C++ error in %s", fn);
                }
            }
        }

        bool has_best = false;
        int best_tier = -1, best_g = 0;
        double best_bic = R_PosInf;
        for (int g = 0; g < args.L; ++g) {
            const auto &r = results[sz(g)];
            if (!r.ok || !r.valid || !std::isfinite(r.bic)) continue;
            const int tier = (r.converged == 1) ? 2 : 1;
            if (!has_best || tier > best_tier || (tier == best_tier && r.bic < best_bic)) {
                has_best = true; best_tier = tier; best_g = g; best_bic = r.bic;
            }
        }
        if (!has_best) {
            const char *msg = "All lambda grid points failed";
            for (int g = 0; g < args.L; ++g) {
                if (results[sz(g)].err_buf[0] != '\0') { msg = results[sz(g)].err_buf; break; }
            }
            fhl::throw_error("%s failed at all %d lambda point(s): %s", fn, args.L, msg);
        }

        return pack_jm_aft_vs_result(p, args.L, args.lam_ptr, best_g, results);
    });
}

} // extern "C"
