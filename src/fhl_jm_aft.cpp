// Joint AFT + AFT solver via exact adjusted profile h-likelihood p_{beta,v}(h).

#include "fhl_aft_common.h"
#include "fhl_native_api_cpp.h"

#include <algorithm>
#include <cmath>
#include <cstddef>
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
    std::vector<DoubleDouble> R_inv;
    Eigen::VectorXd mu, m, a, w, dw, W, q_lev, u_tmp;
    Eigen::MatrixXd X_w;

    void init(
        int n_, int p_, int p_off_, const double *y_, const double *x_raw, const double *del_,
        const int *grp_1b, double &logdet_R_tot, Eigen::VectorXd &col_scale
    ) {
        n = n_; p = p_; p_off = p_off_;
        y = y_; del = del_; x = x_raw;
        g.resize(sz(n));
        for (int i = 0; i < n; ++i) g[sz(i)] = grp_1b[i] - 1;

        use_pc = false;
        R_inv.clear();
        if (need_precond_qr(n, p, x_raw) && precond_qr(n, p, x_raw, x_pc, R_inv, nullptr)) {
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
        }
    }

    Eigen::Map<const Eigen::MatrixXd> X_map() const noexcept { return Eigen::Map<const Eigen::MatrixXd>(x, n, p); }
};

class JmAftSolver {
public:
    void init(const JmAftRawInputs &inp) {
        p = inp.p[0] + inp.p[1];
        q = inp.qq;
        logdet_R_tot = 0.0;
        col_scale.resize(p);
        for (int k = 0; k < 2; ++k) {
            sub[k].init(inp.n[k], inp.p[k], k == 0 ? 0 : inp.p[0], inp.y[k], inp.X[k], inp.del[k],
                        inp.grp[k], logdet_R_tot, col_scale);
        }

        d_vec.resize(q); hvv_diag.resize(q); w2_sum.resize(q); u2_sum.resize(q);
        Hbb.resize(p, p); Hbv.resize(p, q); U2v.resize(sub[1].p, q);
        K.resize(p, q); S.resize(p, p); L_inv.resize(p, p); S_inv.resize(p, p);
        VK.resize(p, q); QK.resize(p, q); eq_S.resize(p);
        g_beta.resize(p); g_v.resize(q); step_b.resize(p); step_v.resize(q);
        rhs_b.resize(p); rhs_v.resize(q); tmp_p.resize(p);
        b_try_in.resize(p); v_try_in.resize(q); b_fd.resize(p); v_fd.resize(q);
        b_try_out.resize(p); v_try_out.resize(q);
        dtau_b.resize(p, 4); dtau_v.resize(q, 4);
        saved_dtau_b.resize(p, 4); saved_dtau_v.resize(q, 4);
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

    bool optimize_outer(
        Eigen::Vector4d &eta, Eigen::VectorXd &beta, Eigen::VectorXd &v,
        int maxiter, double outer_tol,
        int &iter_done, double &conv_val, int &converged,
        double &f_cur, double &h1_cur, double &h_cur,
        JmAftOuterDiag *diag_out = nullptr
    ) {
        eta = clamp_eta(eta);
        const double inner_tol = std::min(1e-11, outer_tol * 1e-3);
        const double fd_tol = std::min(inner_tol, 1e-12);
        const double max_d_inf = 2.0;

        Eigen::Vector4d g_cur;
        if (!eval_profile_and_grad(eta, beta, v, inner_tol, true, f_cur, &g_cur, &h1_cur, &h_cur)) {
            return false;
        }
        iter_done = 0;
        converged = 0;
        conv_val = R_PosInf;

        for (int it = 0; it < maxiter; ++it) {
            fhl::check_interrupt();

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

            ++iter_done;
            if (!accepted) break;
            eta = eta_next; beta = b_try_out; v = v_try_out;
            if (!eval_profile_and_grad(eta, beta, v, inner_tol, true, f_cur, &g_cur, &h1_cur, &h_cur)) {
                return false;
            }
        }

        return finalize_outer_check(eta, beta, v, outer_tol, fd_tol, conv_val, converged, f_cur, h1_cur, h_cur, diag_out);
    }

    JmAftFitResult fit_unpenalized(int maxiter) {
        Eigen::Vector4d eta;
        Eigen::VectorXd beta(p), v(q);
        default_init(eta, beta, v);

        JmAftFitResult res;
        double f_cur = 0.0, h1_cur = 0.0, h_cur = 0.0;
        if (!optimize_outer(eta, beta, v, maxiter, 1e-8, res.iter, res.conv_val, res.converged,
                            f_cur, h1_cur, h_cur, &res.diag)) {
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

private:
    int p = 0, q = 0;
    AftSubmodel sub[2];
    double logdet_R_tot = 0.0;

    Eigen::VectorXd d_vec, hvv_diag, w2_sum, u2_sum;
    Eigen::MatrixXd Hbb, Hbv, U2v, K, S, L_inv, S_inv, VK, QK;
    Eigen::LLT<Eigen::MatrixXd> llt_S;
    Eigen::VectorXd eq_S, col_scale;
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

    bool eval_inner_state(
        const Eigen::VectorXd &beta, const Eigen::VectorXd &v,
        double phi1, double phi2, double alpha, double gamma,
        double &h1, double &h, double &grad_inf
    ) {
        if (!eval_h_grad_hess(beta, v, phi1, phi2, alpha, gamma, false, h1, h)) return false;
        grad_inf = std::max((g_beta.array().abs() / col_scale.array()).maxCoeff(), g_v.lpNorm<Eigen::Infinity>());
        return std::isfinite(grad_inf) && std::isfinite(h);
    }

    bool try_inner_armijo(
        Eigen::VectorXd &beta, Eigen::VectorXd &v, double phi1, double phi2, double alpha, double gamma,
        double dir_in, double h_cur, double grad_inf_cur, double &step_lp_out
    ) {
        if (!std::isfinite(dir_in) || dir_in <= 0.0 || !step_b.allFinite() || !step_v.allFinite()) return false;
        const double step_inf = std::max(step_b.lpNorm<Eigen::Infinity>(), step_v.lpNorm<Eigen::Infinity>());
        step_lp_out = step_inf;
        if (!std::isfinite(step_inf) || step_inf == 0.0) return false;

        double t = (step_lp_out > 25.0) ? (25.0 / step_lp_out) : 1.0;
        const double h_scale = 1.0 + std::fabs(h_cur);
        const double h_tol = (grad_inf_cur < 1e-6 || dir_in < 1e-8 * h_scale) ? (1e-12 * h_scale) : 0.0;
        for (int ls = 0; ls < 40; ++ls) {
            b_try_in.noalias() = beta + t * step_b;
            v_try_in.noalias() = v + t * step_v;
            double h_try = 0.0;
            if (eval_h_only(b_try_in, v_try_in, phi1, phi2, alpha, gamma, h_try)) {
                if (std::isfinite(h_try) && h_try >= h_cur + 1e-4 * t * dir_in - ((ls == 0) ? h_tol : 0.0)) {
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
        double &h1_out, double &h_out, double &logdet_H_out
    ) {
        const double phi1 = std::exp(eta[0]), phi2 = std::exp(eta[1]);
        const double alpha = std::exp(eta[2]), gamma = eta[3];
        if (!std::isfinite(phi1) || !std::isfinite(phi2) || !std::isfinite(alpha) || !std::isfinite(gamma) ||
            phi1 <= 0.0 || phi2 <= 0.0 || alpha <= 0.0) {
            return false;
        }

        double h1 = 0.0, h = 0.0, grad_inf = R_PosInf, ld = 0.0;

        for (int it = 0; it < max_inner; ++it) {
            if (!eval_inner_state(beta, v, phi1, phi2, alpha, gamma, h1, h, grad_inf)) return false;
            if (grad_inf < tol) {
                if (!factor_H(false, &ld)) return false;
                h1_out = h1; h_out = h; logdet_H_out = ld;
                return true;
            }

            if (!factor_H(true, nullptr)) return false;
            solve_H(g_beta, g_v, step_b, step_v);
            const double last_dir = g_beta.dot(step_b) + g_v.dot(step_v);
            double last_step_lp = R_PosInf;
            bool accepted = try_inner_armijo(beta, v, phi1, phi2, alpha, gamma, last_dir, h, grad_inf, last_step_lp);

            if (std::isfinite(last_step_lp) && last_step_lp < 1e-12 &&
                std::isfinite(last_dir) && last_dir < 1e-13 * (1.0 + std::fabs(h))) {
                if (!eval_h_grad_hess(beta, v, phi1, phi2, alpha, gamma, false, h1, h)) return false;
                if (!factor_H(false, &ld)) return false;
                h1_out = h1; h_out = h; logdet_H_out = ld;
                return true;
            }

            if (!accepted) {
                const double s = std::max(1.0, grad_inf);
                step_b = g_beta / s; step_v = g_v / s;
                double dummy_lp = 0.0;
                accepted = try_inner_armijo(beta, v, phi1, phi2, alpha, gamma,
                                            g_beta.dot(step_b) + g_v.dot(step_v), h, grad_inf, dummy_lp);
            }
            if (!accepted) {
                if ((grad_inf < 1e-8 || (std::isfinite(last_step_lp) && last_step_lp < 1e-11)) &&
                    factor_H(false, &ld)) {
                    h1_out = h1; h_out = h; logdet_H_out = ld;
                    return true;
                }
                return false;
            }
        }

        if (!eval_inner_state(beta, v, phi1, phi2, alpha, gamma, h1, h, grad_inf)) return false;
        if (grad_inf < std::max(tol * 100.0, 1e-9) && factor_H(false, &ld)) {
            h1_out = h1; h_out = h; logdet_H_out = ld;
            return true;
        }
        return false;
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
        double *h1_out, double *h_out
    ) {
        double h1 = 0.0, h = 0.0, ld = 0.0;
        if (!solve_inner(eta, beta, v, inner_tol, 100, h1, h, ld)) return false;

        const double const_term = 0.5 * static_cast<double>(p + q) * std::log(kTwoPi) - logdet_R_tot;
        const double f_val = h - 0.5 * ld + const_term;
        if (!std::isfinite(f_val)) return false;
        f_out = f_val;
        if (h1_out) *h1_out = h1;
        if (h_out) *h_out = h;
        if (!need_grad) return true;

        const double phi1 = std::exp(eta[0]), phi2 = std::exp(eta[1]);
        const double alpha = std::exp(eta[2]), gamma = eta[3];
        if (!eval_h_grad_hess(beta, v, phi1, phi2, alpha, gamma, true, h1, h) || !factor_H(false, &ld)) {
            return false;
        }
        compute_leverages(gamma);

        auto solve_dtau = [&](int col) {
            solve_H(rhs_b, rhs_v, dtau_b.col(col), dtau_v.col(col));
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
        double &f_cur, double &h1_cur, double &h_cur, JmAftOuterDiag *diag_out
    ) {
        Eigen::Vector4d g_cur;
        if (!eval_profile_and_grad(eta, beta, v, fd_tol, true, f_cur, &g_cur, &h1_cur, &h_cur)) return false;

        const Eigen::MatrixXd final_S_inv = S_inv;
        const Eigen::VectorXd final_hvv_diag = hvv_diag;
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
};

// ============================================================================
// R SEXP Validation and Result Packing Helpers
// ============================================================================

inline SEXP alloc_real_copy(fhl::ProtectGuard &pg, const std::vector<double> &v) {
    SEXP s = pg.protect(Rf_allocVector(REALSXP, static_cast<R_xlen_t>(v.size())));
    std::copy_n(v.data(), v.size(), REAL(s));
    return s;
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
        solver.init(inp);
        return pack_jm_aft_result(solver.fit_unpenalized(maxiter));
    });
}

} // extern "C"
