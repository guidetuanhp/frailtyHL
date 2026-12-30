// Penalized variable selection for univariate 1-RE and 2-RE log-normal AFT
// models via penalized h-likelihood (Park & Ha 2019, Stat Med 38:878-892).
//
// Penalty diagonal P_diag[j] (applied only when pen_mask[j] != 0 and lam > 0):
//   LASSO (0): n * lam / (|beta_j| + eps)
//   SCAD  (1): n * J'_lam(|beta_j|) / (|beta_j| + eps), param a > 2 (default 3.7)
//   HL    (2): 1 / (lam * (u(|beta_j|) + eps)), param b > 0 (default 30),
//              unscaled (no factor of n), matching Park & Ha (2019) Tables 4 & 6,
//              Lee & Oh (2014), fhl_jm_aft.cpp, and fhl_var_select.cpp.

#include "fhl_aft_common.h"
#include "fhl_native_api_cpp.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <exception>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

namespace {

using namespace fhl::aft;

constexpr std::size_t kPairMapMaxPairs = 2000000;
constexpr double kMinAlpha = 1e-10;
constexpr double kMinPhi = 1e-10;
constexpr int kLassoInnerMax = 15;

inline bool is_dgcmatrix(SEXP s) noexcept { return Rf_isS4(s) && Rf_inherits(s, "dgCMatrix"); }
inline bool is_real_matrix(SEXP s) noexcept { return TYPEOF(s) == REALSXP && Rf_isMatrix(s); }

// ============================================================================
// Equilibrated SPD Cholesky helpers (handles huge LQA penalties stably)
// ============================================================================

bool factor_spd_equil(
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

    Eigen::MatrixXd Ms(p, p);
    for (int c = 0; c < p; ++c) {
        const double ec = eq_out[c];
        for (int r = 0; r <= c; ++r) {
            const double v = 0.5 * (M(r, c) + M(c, r)) * eq_out[r] * ec;
            Ms(r, c) = Ms(c, r) = v;
        }
    }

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
    for (double ridge = 1e-10; ridge <= 1e3; ridge *= 10.0) {
        Mreg = Ms;
        Mreg.diagonal().array() += ridge;
        if (try_chol(Mreg)) return true;
    }
    return false;
}

inline void solve_spd_equil_vec(
    const Eigen::LLT<Eigen::MatrixXd> &llt, const Eigen::VectorXd &eq,
    const Eigen::VectorXd &rhs, Eigen::VectorXd &sol
) {
    sol.array() = eq.array() * rhs.array();
    llt.solveInPlace(sol);
    sol.array() *= eq.array();
}

bool invert_spd_equil(const Eigen::MatrixXd &M, Eigen::MatrixXd &Minv_out, double *logdet_out = nullptr) {
    const int p = static_cast<int>(M.rows());
    Minv_out.resize(p, p);
    if (p == 0) { if (logdet_out) *logdet_out = 0.0; return true; }
    Eigen::LLT<Eigen::MatrixXd> llt;
    Eigen::VectorXd eq;
    if (!factor_spd_equil(M, llt, eq, false, logdet_out)) return false;
    Minv_out = Eigen::MatrixXd::Identity(p, p);
    llt.solveInPlace(Minv_out);
    for (int c = 0; c < p; ++c) {
        const double ec = eq[c];
        for (int r = 0; r < p; ++r) Minv_out(r, c) *= eq[r] * ec;
    }
    Minv_out = 0.5 * (Minv_out + Minv_out.transpose());
    return Minv_out.allFinite();
}

// ============================================================================
// Penalty LQA Diagonal (Park & Ha 2019 Section 2.2)
// ============================================================================

inline double eval_pen_diag_j(
    int pen_type, double abs_b, double lam, double pen_param, double eps, double n_obs
) noexcept {
    if (lam <= 0.0) return 0.0;
    if (pen_type == 0) {
        return (n_obs * lam) / (abs_b + eps);
    }
    if (pen_type == 1) {
        const double a = pen_param;
        if (abs_b <= lam) return (n_obs * lam) / (abs_b + eps);
        const double al = a * lam;
        if (abs_b < al) return (n_obs * (al - abs_b) / (a - 1.0)) / (abs_b + eps);
        return 0.0;
    }
    // HL (b = pen_param > 0, unscaled): 1 / (lam * (u(|beta|) + eps))
    const double b = pen_param;
    const double bm2 = b - 2.0, abm2 = std::fabs(bm2);
    const double u0 = (b < 2.0) ? (0.5 * (2.0 - b)) : 0.0;
    double du = 0.0;
    if (b == 2.0) {
        du = abs_b / std::sqrt(lam);
    } else if (abs_b > 0.0) {
        const double t2_over_lam = (abs_b * abs_b) / lam;
        if (!std::isfinite(t2_over_lam)) {
            const double rad = std::sqrt(8.0 * b) * (abs_b / std::sqrt(lam));
            du = std::fmax(0.0, 0.25 * (rad - abm2));
        } else {
            const double rad = std::sqrt(8.0 * b * t2_over_lam + bm2 * bm2);
            const double denom = rad + abm2;
            du = (denom > 0.0) ? ((2.0 * b * t2_over_lam) / denom) : 0.0;
        }
    }
    return 1.0 / (lam * (u0 + du + eps));
}

// ============================================================================
// Sparse Z Construction & Unified Sparse LDLT + Takahashi Engine (1-RE & 2-RE)
// ============================================================================

struct AftSparseZ {
    int n = 0, q1 = 0, q2 = 0, q = 0, nrand = 1;
    Eigen::SparseMatrix<double, Eigen::ColMajor, int> csc;
    Eigen::SparseMatrix<double, Eigen::RowMajor, int> csr;
};

void validate_dgcmatrix(SEXP s_z, int n_expected, int q_expected, const char *fn_name,
                        const int *&p_out, const int *&i_out, const double *&x_out) {
    SEXP s_dim = R_do_slot(s_z, Rf_install("Dim"));
    if (TYPEOF(s_dim) != INTSXP || Rf_length(s_dim) != 2 ||
        INTEGER(s_dim)[0] != n_expected || INTEGER(s_dim)[1] != q_expected) {
        fhl::throw_error("Invalid dgCMatrix dimensions in %s", fn_name);
    }
    SEXP s_p = R_do_slot(s_z, Rf_install("p"));
    SEXP s_i = R_do_slot(s_z, Rf_install("i"));
    SEXP s_x = R_do_slot(s_z, Rf_install("x"));
    if (TYPEOF(s_p) != INTSXP || q_expected > std::numeric_limits<int>::max() - 1 ||
        static_cast<R_xlen_t>(Rf_xlength(s_p)) != static_cast<R_xlen_t>(q_expected) + 1 ||
        TYPEOF(s_i) != INTSXP || TYPEOF(s_x) != REALSXP) {
        fhl::throw_error("Invalid dgCMatrix slot types or lengths in %s", fn_name);
    }
    const int *pp = INTEGER(s_p);
    if (pp[0] != 0) fhl::throw_error("Invalid dgCMatrix p[0] != 0 in %s", fn_name);
    for (int c = 0; c < q_expected; ++c) {
        if (pp[c] == NA_INTEGER || pp[c + 1] == NA_INTEGER || pp[c + 1] < pp[c] || pp[c] < 0) {
            fhl::throw_error("Invalid dgCMatrix column pointer in %s", fn_name);
        }
    }
    const int nnz = pp[q_expected];
    if (Rf_length(s_i) < nnz || Rf_length(s_x) < nnz) {
        fhl::throw_error("Truncated dgCMatrix @i or @x slot in %s", fn_name);
    }
    const int *ip = INTEGER(s_i);
    const double *xp = REAL(s_x);
    for (int c = 0; c < q_expected; ++c) {
        int prev_row = -1;
        for (int t = pp[c]; t < pp[c + 1]; ++t) {
            if (ip[t] == NA_INTEGER || ip[t] < 0 || ip[t] >= n_expected) {
                fhl::throw_error("dgCMatrix row index out of range in %s", fn_name);
            }
            if (ip[t] <= prev_row) {
                fhl::throw_error("dgCMatrix row indices must be strictly increasing within each column in %s", fn_name);
            }
            prev_row = ip[t];
            if (!std::isfinite(xp[t])) fhl::throw_error("Z contains non-finite values in %s", fn_name);
        }
    }
    p_out = pp; i_out = ip; x_out = xp;
}

AftSparseZ build_sparse_z(
    int nn, SEXP re1_s, int q1, SEXP re2_s, int q2, const char *fn_name
) {
    const int nrand = Rf_isNull(re2_s) ? 1 : 2;
    const SEXP blocks[2] = {re1_s, re2_s};
    const int q_blocks[2] = {q1, q2};
    const int Q = q1 + q2;

    struct BlockRaw {
        int kind = 0, q = 0; // 0 = dense, 1 = dgC, 2 = INTSXP
        const int *p = nullptr, *i = nullptr, *g = nullptr;
        const double *x = nullptr;
    };
    BlockRaw raw[2];
    std::size_t total_nnz = 0;
    std::vector<int> col_counts(sz(Q), 0);

    int col_off = 0;
    for (int b = 0; b < nrand; ++b) {
        SEXP s_b = blocks[b];
        const int qb = q_blocks[b];
        raw[b].q = qb;
        if (TYPEOF(s_b) == INTSXP) {
            if (Rf_length(s_b) != nn) fhl::throw_error("Invalid re%d length in %s", b + 1, fn_name);
            const int *g = INTEGER(s_b);
            for (int r = 0; r < nn; ++r) {
                if (g[r] == NA_INTEGER || g[r] < 1 || g[r] > qb) {
                    fhl::throw_error("Invalid re%d group index in %s", b + 1, fn_name);
                }
                ++col_counts[sz(col_off + (g[r] - 1))];
            }
            raw[b].kind = 2; raw[b].g = g;
            total_nnz += sz(nn);
        } else if (is_dgcmatrix(s_b)) {
            validate_dgcmatrix(s_b, nn, qb, fn_name, raw[b].p, raw[b].i, raw[b].x);
            raw[b].kind = 1;
            for (int c = 0; c < qb; ++c) col_counts[sz(col_off + c)] = raw[b].p[c + 1] - raw[b].p[c];
            total_nnz += sz(raw[b].p[qb]);
        } else if (is_real_matrix(s_b)) {
            if (Rf_nrows(s_b) != nn || Rf_ncols(s_b) != qb) {
                fhl::throw_error("Invalid re%d matrix dimensions in %s", b + 1, fn_name);
            }
            const double *zp = REAL(s_b);
            check_finite_vec(zp, fhl::checked_mul_size(sz(nn), sz(qb), fn_name), b == 0 ? "re1" : "re2", fn_name);
            for (int c = 0; c < qb; ++c) {
                const double *zcol = zp + sz(c) * sz(nn);
                int cnt = 0;
                for (int r = 0; r < nn; ++r) if (zcol[r] != 0.0) ++cnt;
                col_counts[sz(col_off + c)] = cnt;
                total_nnz += sz(cnt);
            }
            raw[b].kind = 0; raw[b].x = zp;
        } else {
            fhl::throw_error("re%d must be an integer group vector, dgCMatrix, or numeric matrix in %s", b + 1, fn_name);
        }
        col_off += qb;
    }

    if (total_nnz > static_cast<std::size_t>(std::numeric_limits<int>::max())) {
        fhl::throw_error("Total sparse Z nonzeros overflow int in %s", fn_name);
    }

    AftSparseZ out;
    out.n = nn; out.q1 = q1; out.q2 = q2; out.q = Q; out.nrand = nrand;
    out.csc.resize(nn, Q);
    out.csc.reserve(Eigen::Map<const Eigen::VectorXi>(col_counts.data(), Q));

    col_off = 0;
    for (int b = 0; b < nrand; ++b) {
        const auto &rb = raw[b];
        if (rb.kind == 1) {
            for (int c = 0; c < rb.q; ++c) {
                for (int t = rb.p[c]; t < rb.p[c + 1]; ++t) out.csc.insert(rb.i[t], col_off + c) = rb.x[t];
            }
        } else if (rb.kind == 2) {
            for (int r = 0; r < nn; ++r) out.csc.insert(r, col_off + (rb.g[r] - 1)) = 1.0;
        } else {
            for (int c = 0; c < rb.q; ++c) {
                const double *zcol = rb.x + sz(c) * sz(nn);
                for (int r = 0; r < nn; ++r) if (zcol[r] != 0.0) out.csc.insert(r, col_off + c) = zcol[r];
            }
        }
        col_off += rb.q;
    }
    out.csc.makeCompressed();
    out.csr = out.csc;
    out.csr.makeCompressed();
    return out;
}

// Handles 1-RE INTSXP (diagonal H_v, nnz(L)=0 -> O(n+q)) and general 1-RE/2-RE sparse Z seamlessly.
struct SparseZEngine {
    using SpMat = Eigen::SparseMatrix<double, Eigen::ColMajor, int>;
    using LdltType = Eigen::SimplicialLDLT<SpMat, Eigen::Lower, Eigen::AMDOrdering<int>>;

    int nn = 0, q1 = 0, q2 = 0, Q = 0, nrand = 1;
    const AftSparseZ *Z = nullptr;
    SpMat H_zz_sp;
    LdltType ldlt_zz;
    std::vector<int> diag_off, perm_p, perm_pinv, mark;
    std::vector<double> col_w, zinv_diag, zinv_lx;

    bool use_pair_map = false, h_map_ready = false;
    std::vector<int> pair_dst, pair_row, obs_pair_ptr, obs_pair_dst, h_to_zinv_off, h_to_diag_p;
    std::vector<double> pair_prod, obs_pair_w, h_inv_vals;

    void init(const AftSparseZ &z_in) {
        Z = &z_in;
        nn = z_in.n; q1 = z_in.q1; q2 = z_in.q2; Q = z_in.q; nrand = z_in.nrand;
        diag_off.resize(sz(Q));
        perm_p.resize(sz(Q));
        perm_pinv.resize(sz(Q));
        mark.assign(sz(Q), -1);
        zinv_diag.resize(sz(Q));
        h_map_ready = false;
        use_pair_map = false;

        const int *rp = Z->csr.outerIndexPtr(), *ci = Z->csr.innerIndexPtr();
        const double *rv = Z->csr.valuePtr();
        std::size_t n_pairs = 0;
        for (int r = 0; r < nn; ++r) {
            const std::size_t k = sz(rp[r + 1] - rp[r]);
            n_pairs += (k * (k + 1)) / 2;
        }

        std::vector<Eigen::Triplet<double>> trips;
        if (n_pairs <= kPairMapMaxPairs) {
            trips.reserve(sz(Q) + n_pairs);
            for (int j = 0; j < Q; ++j) trips.emplace_back(j, j, 1.0);
            for (int r = 0; r < nn; ++r) {
                for (int b = rp[r]; b < rp[r + 1]; ++b) {
                    for (int a = rp[r]; a <= b; ++a) {
                        trips.emplace_back(std::max(ci[a], ci[b]), std::min(ci[a], ci[b]), 1.0);
                    }
                }
            }
        } else {
            SpMat ZtZ = (Z->csc.transpose() * Z->csc).pruned();
            trips.reserve(sz(Q) + static_cast<std::size_t>(ZtZ.nonZeros()));
            for (int j = 0; j < Q; ++j) trips.emplace_back(j, j, 1.0);
            for (int c = 0; c < Q; ++c) {
                for (SpMat::InnerIterator it(ZtZ, c); it; ++it) {
                    if (it.row() >= c) trips.emplace_back(it.row(), c, 1.0);
                }
            }
            col_w.assign(sz(nn), 0.0);
        }
        H_zz_sp.resize(Q, Q);
        H_zz_sp.setFromTriplets(trips.begin(), trips.end());
        H_zz_sp.makeCompressed();

        const int *hp = H_zz_sp.outerIndexPtr(), *hi_ptr = H_zz_sp.innerIndexPtr();
        auto find_h_off = [&](int row, int col) -> int {
            const int *beg = hi_ptr + hp[col], *end = hi_ptr + hp[col + 1];
            const int *it = std::lower_bound(beg, end, row);
            if (it == end || *it != row) throw std::runtime_error("Internal sparsity mismatch in SparseZEngine");
            return static_cast<int>(it - hi_ptr);
        };
        for (int j = 0; j < Q; ++j) diag_off[sz(j)] = find_h_off(j, j);

        if (n_pairs <= kPairMapMaxPairs) {
            use_pair_map = true;
            struct RawPair { int dst; int row; double prod; };
            std::vector<RawPair> rp_vec;
            rp_vec.reserve(n_pairs);
            obs_pair_ptr.resize(sz(nn) + 1);
            obs_pair_dst.clear(); obs_pair_dst.reserve(n_pairs);
            obs_pair_w.clear(); obs_pair_w.reserve(n_pairs);
            obs_pair_ptr[0] = 0;
            for (int r = 0; r < nn; ++r) {
                for (int b = rp[r]; b < rp[r + 1]; ++b) {
                    for (int a = rp[r]; a <= b; ++a) {
                        const int dst = find_h_off(std::max(ci[a], ci[b]), std::min(ci[a], ci[b]));
                        const double pr = rv[a] * rv[b];
                        rp_vec.push_back(RawPair{dst, r, pr});
                        obs_pair_dst.push_back(dst);
                        obs_pair_w.push_back((a == b) ? pr : (2.0 * pr));
                    }
                }
                obs_pair_ptr[sz(r) + 1] = static_cast<int>(obs_pair_dst.size());
            }
            std::sort(rp_vec.begin(), rp_vec.end(), [](const RawPair &x, const RawPair &y) {
                return (x.dst != y.dst) ? (x.dst < y.dst) : (x.row < y.row);
            });
            pair_dst.resize(rp_vec.size());
            pair_row.resize(rp_vec.size());
            pair_prod.resize(rp_vec.size());
            for (std::size_t idx = 0; idx < rp_vec.size(); ++idx) {
                pair_dst[idx] = rp_vec[idx].dst;
                pair_row[idx] = rp_vec[idx].row;
                pair_prod[idx] = rp_vec[idx].prod;
            }
        }

        ldlt_zz.analyzePattern(H_zz_sp);
        if (ldlt_zz.info() != Eigen::Success) {
            throw std::runtime_error("Symbolic AMD/LDLT pattern analysis failed in fhl_fit_aft_vs");
        }
        const bool has_perm = (ldlt_zz.permutationP().size() == Q);
        for (int orig = 0; orig < Q; ++orig) {
            const int p_idx = has_perm ? ldlt_zz.permutationP().indices()[orig] : orig;
            perm_p[sz(orig)] = p_idx;
            perm_pinv[sz(p_idx)] = orig;
        }
    }

    bool factorize_hzz(const double *w1_scaled, const double *alpha) {
        double *vals = H_zz_sp.valuePtr();
        std::fill_n(vals, H_zz_sp.nonZeros(), 0.0);

        if (use_pair_map) {
            for (std::size_t e = 0; e < pair_dst.size(); ++e) {
                vals[pair_dst[e]] += w1_scaled[pair_row[e]] * pair_prod[e];
            }
        } else {
            const int *cp = Z->csc.outerIndexPtr(), *ri = Z->csc.innerIndexPtr();
            const double *cv = Z->csc.valuePtr();
            const int *hp = H_zz_sp.outerIndexPtr(), *hi_ptr = H_zz_sp.innerIndexPtr();
            for (int c = 0; c < Q; ++c) {
                for (int t = cp[c]; t < cp[c + 1]; ++t) col_w[sz(ri[t])] = w1_scaled[ri[t]] * cv[t];
                for (int h_off = hp[c]; h_off < hp[c + 1]; ++h_off) {
                    const int r_col = hi_ptr[h_off];
                    double dot = 0.0;
                    for (int t = cp[r_col]; t < cp[r_col + 1]; ++t) dot += col_w[sz(ri[t])] * cv[t];
                    vals[h_off] = dot;
                }
                for (int t = cp[c]; t < cp[c + 1]; ++t) col_w[sz(ri[t])] = 0.0;
            }
        }

        const double inv_a1 = 1.0 / alpha[0];
        for (int j = 0; j < q1; ++j) vals[diag_off[sz(j)]] += inv_a1;
        if (nrand == 2) {
            const double inv_a2 = 1.0 / alpha[1];
            for (int j = q1; j < Q; ++j) vals[diag_off[sz(j)]] += inv_a2;
        }

        ldlt_zz.factorize(H_zz_sp);
        if (ldlt_zz.info() != Eigen::Success) return false;
        const auto &D = ldlt_zz.vectorD();
        for (int j = 0; j < Q; ++j) if (!std::isfinite(D[j]) || D[j] <= 0.0) return false;
        return true;
    }

    double logdet_hzz() const noexcept {
        const auto &D = ldlt_zz.vectorD();
        double s = 0.0;
        for (int j = 0; j < Q; ++j) s += std::log(D[j]);
        return s;
    }

    void compute_takahashi(double *hzz_quad) {
        const auto &L_mat = ldlt_zz.matrixL().nestedExpression();
        const int *Lp = L_mat.outerIndexPtr(), *Li = L_mat.innerIndexPtr();
        const double *Lx = L_mat.valuePtr();
        const auto &D = ldlt_zz.vectorD();
        const int nnz_L = L_mat.nonZeros();
        if (static_cast<int>(zinv_lx.size()) < nnz_L) zinv_lx.resize(sz(nnz_L));
        std::fill_n(zinv_lx.data(), nnz_L, 0.0);

        for (int j = Q - 1; j >= 0; --j) {
            const int cs = Lp[j], ce = Lp[j + 1];
            for (int p_i = cs; p_i < ce; ++p_i) mark[sz(Li[p_i])] = p_i;
            for (int p_k = cs; p_k < ce; ++p_k) {
                const int k = Li[p_k];
                const double l_kj = Lx[p_k];
                zinv_lx[sz(p_k)] -= l_kj * zinv_diag[sz(k)];
                for (int p_rk = Lp[k]; p_rk < Lp[k + 1]; ++p_rk) {
                    const int p_rj = mark[sz(Li[p_rk])];
                    if (p_rj >= 0) {
                        const double z_rk = zinv_lx[sz(p_rk)];
                        zinv_lx[sz(p_rj)] -= l_kj * z_rk;
                        zinv_lx[sz(p_k)] -= Lx[p_rj] * z_rk;
                    }
                }
            }
            double dj_inv = 1.0 / D[j];
            for (int p_k = cs; p_k < ce; ++p_k) dj_inv -= Lx[p_k] * zinv_lx[sz(p_k)];
            zinv_diag[sz(j)] = dj_inv;
            for (int p_i = cs; p_i < ce; ++p_i) mark[sz(Li[p_i])] = -1;
        }

        if (!hzz_quad) return;
        if (use_pair_map) {
            const int nnz_h = H_zz_sp.nonZeros();
            if (!h_map_ready) {
                h_to_zinv_off.resize(sz(nnz_h));
                h_to_diag_p.resize(sz(nnz_h));
                h_inv_vals.resize(sz(nnz_h));
                const int *hp = H_zz_sp.outerIndexPtr(), *hi_ptr = H_zz_sp.innerIndexPtr();
                for (int c = 0; c < Q; ++c) {
                    const int pc = perm_p[sz(c)];
                    for (int h_off = hp[c]; h_off < hp[c + 1]; ++h_off) {
                        const int pr = perm_p[sz(hi_ptr[h_off])];
                        if (pr == pc) {
                            h_to_zinv_off[sz(h_off)] = -1;
                            h_to_diag_p[sz(h_off)] = pr;
                        } else {
                            const int hi_p = std::max(pr, pc), lo_p = std::min(pr, pc);
                            int found = -1;
                            for (int p_l = Lp[lo_p]; p_l < Lp[lo_p + 1]; ++p_l) {
                                if (Li[p_l] == hi_p) { found = p_l; break; }
                            }
                            if (found < 0) throw std::runtime_error("Takahashi L-pattern lookup failed");
                            h_to_zinv_off[sz(h_off)] = found;
                            h_to_diag_p[sz(h_off)] = -1;
                        }
                    }
                }
                h_map_ready = true;
            }
            for (int h_off = 0; h_off < nnz_h; ++h_off) {
                const int loff = h_to_zinv_off[sz(h_off)];
                h_inv_vals[sz(h_off)] = (loff < 0) ? zinv_diag[sz(h_to_diag_p[sz(h_off)])] : zinv_lx[sz(loff)];
            }
            for (int r = 0; r < nn; ++r) {
                double qval = 0.0;
                for (int e = obs_pair_ptr[sz(r)]; e < obs_pair_ptr[sz(r) + 1]; ++e) {
                    qval += obs_pair_w[sz(e)] * h_inv_vals[sz(obs_pair_dst[sz(e)])];
                }
                hzz_quad[r] = qval;
            }
        } else {
            const int *rp = Z->csr.outerIndexPtr(), *ci = Z->csr.innerIndexPtr();
            const double *rv = Z->csr.valuePtr();
            for (int r = 0; r < nn; ++r) {
                double qval = 0.0;
                for (int a = rp[r]; a < rp[r + 1]; ++a) {
                    const int pa = perm_p[sz(ci[a])];
                    const double va = rv[a];
                    qval += va * va * zinv_diag[sz(pa)];
                    for (int b = rp[r]; b < a; ++b) {
                        const int pb = perm_p[sz(ci[b])], hi_p = std::max(pa, pb), lo_p = std::min(pa, pb);
                        double z_ab = 0.0;
                        for (int p_l = Lp[lo_p]; p_l < Lp[lo_p + 1]; ++p_l) {
                            if (Li[p_l] == hi_p) { z_ab = zinv_lx[sz(p_l)]; break; }
                        }
                        qval += 2.0 * va * rv[b] * z_ab;
                    }
                }
                hzz_quad[r] = qval;
            }
        }
    }
};

// ============================================================================
// Single-Grid-Point Result & Solver
// ============================================================================

struct AftVsGridPoint {
    bool ok = false;
    int iter = 0, converged = 0, valid = 0;
    double conv_val = R_PosInf;
    double phi = NA_REAL, h1 = NA_REAL, h = NA_REAL, pv_h = NA_REAL, pbvh = NA_REAL;
    double df = NA_REAL, bic = R_PosInf;
    std::array<double, 2> alpha = {NA_REAL, NA_REAL};
    std::vector<double> beta, se, cov_beta, v;
    char err_buf[256]{};
};

class AftVsSolver {
public:
    void init(int n_, int p_, const double *y_, const double *x_raw_, const double *delta_,
              const AftSparseZ &Z_in, bool allow_precond) {
        n = n_; p = p_; q = Z_in.q; nrand = Z_in.nrand;
        q_start[0] = 0; q_len[0] = Z_in.q1;
        q_start[1] = Z_in.q1; q_len[1] = Z_in.q2;
        y = y_; delta = delta_; x = x_raw_; Z = &Z_in;

        use_pc = false;
        logdet_R = 0.0;
        R_inv.clear();
        if (allow_precond && need_precond(n, p, x_raw_) && precond_qr(n, p, x_raw_, x_pc, R_inv, nullptr)) {
            use_pc = true;
            x = x_pc.data();
            for (int j = 0; j < p; ++j) logdet_R -= std::log(R_inv[sz(j) + sz(p) * sz(j)].to_double());
        }

        eng.init(Z_in);

        mu.resize(n); mij.resize(n); V_mij.resize(n); xi_mij.resize(n); dxi_mij.resize(n);
        w1.resize(n); W_star.resize(n); rhs_obs.resize(n); dw.resize(n); hzz_quad.resize(n);
        z_dva.resize(n);

        wx_buf.resize(n, p); X_tilde.resize(n, p);
        H_xx.resize(p, p); S_unpen.resize(p, p); S_pen.resize(p, p); S_inv.resize(p, p);
        ktk_buf.resize(p, p); xt_w_xt.resize(p, p);
        rhs_mat.resize(q, p + 1); sol_mat.resize(q, p + 1);
        K_ZX.resize(q, p); H_zx.resize(q, p);
        rhs_X.resize(p); rhs_schur.resize(p); pen_diag.resize(p);
        u_z.resize(q); rhs_dva.resize(q); dva.resize(q); term_q.resize(q);
    }

    // Park & Ha (2019) Section 2.2.3 Step 0: uncensored y* = y, alpha = 1, phi = 1, Sigma = 0.
    bool compute_step0(Eigen::VectorXd &beta0, Eigen::VectorXd &v0,
                       std::array<double, 2> &alpha0, double &phi0) {
        std::fill(W_star.begin(), W_star.end(), 1.0);
        alpha0[0] = 1.0; alpha0[1] = (nrand == 2) ? 1.0 : 0.0;
        if (!eng.factorize_hzz(W_star.data(), alpha0.data())) return false;

        Eigen::Map<const Eigen::MatrixXd> Xm(x, n, p);
        Eigen::Map<const Eigen::VectorXd> ym(y, n);
        H_xx.noalias() = Xm.transpose() * Xm;
        rhs_X.noalias() = Xm.transpose() * ym;

        rhs_mat.leftCols(p).noalias() = Z->csc.transpose() * Xm;
        rhs_mat.col(p).noalias() = Z->csc.transpose() * ym;
        sol_mat = eng.ldlt_zz.solve(rhs_mat);
        if (eng.ldlt_zz.info() != Eigen::Success || !sol_mat.allFinite()) return false;

        K_ZX = sol_mat.leftCols(p);
        u_z = sol_mat.col(p);
        S_unpen.noalias() = H_xx - rhs_mat.leftCols(p).transpose() * K_ZX;
        rhs_schur.noalias() = rhs_X - K_ZX.transpose() * rhs_mat.col(p);

        if (!invert_spd_equil(S_unpen, S_inv)) return false;
        beta0.noalias() = S_inv * rhs_schur;
        v0.noalias() = u_z - K_ZX * beta0;
        if (!beta0.allFinite() || !v0.allFinite()) return false;

        eng.compute_takahashi(nullptr);
        double tr_zz_tot = 0.0;
        for (int rc = 0; rc < nrand; ++rc) {
            const int qs = q_start[rc], ql = q_len[rc];
            double tr_rc = 0.0;
            for (int j = qs; j < qs + ql; ++j) tr_rc += eng.zinv_diag[sz(eng.perm_p[sz(j)])];
            tr_rc += trace_sinv_ktk(qs, ql);
            tr_zz_tot += tr_rc;
            const double ss_v = v0.segment(qs, ql).squaredNorm();
            const double denom = static_cast<double>(ql) - tr_rc;
            if (std::isfinite(denom) && denom > 1e-8 && ss_v > 0.0) {
                alpha0[rc] = std::clamp(ss_v / denom, 1e-4, 1e4);
            } else {
                alpha0[rc] = (rc == 0) ? 0.05 : 0.1;
            }
        }
        Eigen::VectorXd resid = ym - Xm * beta0 - Z->csc * v0;
        const double denom_p = static_cast<double>(n) - (static_cast<double>(p + q) - tr_zz_tot);
        if (std::isfinite(denom_p) && denom_p > 1e-8) {
            phi0 = std::clamp(resid.squaredNorm() / denom_p, 1e-4, 1e6);
        } else {
            phi0 = 1.0;
        }
        return true;
    }

    template <bool AllowInterrupt>
    bool fit_point(
        int pen_type, double lam, double pen_param, const std::vector<int> &pen_mask,
        bool pen_active,
        const Eigen::VectorXd &beta_init, const Eigen::VectorXd &v_init,
        const std::array<double, 2> &alpha_init, double phi_init,
        int maxiter, double tol, double zero_tol, double eps_lqa,
        AftVsGridPoint &out
    ) {
        out = AftVsGridPoint{};
        out.beta.assign(sz(p), NA_REAL);
        out.se.assign(sz(p), 0.0);
        out.cov_beta.assign(sz(p) * sz(p), 0.0);
        out.v.assign(sz(q), NA_REAL);

        Eigen::VectorXd beta = beta_init;
        Eigen::VectorXd v = v_init;
        Eigen::VectorXd beta_new(p), v_new(q), b_sub(p), b_next(p);
        std::array<double, 2> alpha = alpha_init, alpha_new = alpha_init;
        double phi = phi_init;
        const double n_obs = static_cast<double>(n);

        auto fail = [&](const char *msg) -> bool {
            std::snprintf(out.err_buf, sizeof(out.err_buf), "%s (lambda=%.6g)", msg, lam);
            return false;
        };

        auto eval_pen_vec = [&](const Eigen::VectorXd &bv, Eigen::VectorXd &pd) {
            if (!pen_active) { pd.setZero(p); return; }
            for (int j = 0; j < p; ++j) {
                pd[j] = (pen_mask[sz(j)] != 0)
                    ? eval_pen_diag_j(pen_type, std::fabs(bv[j]), lam, pen_param, eps_lqa, n_obs)
                    : 0.0;
            }
        };

        Eigen::Map<const Eigen::MatrixXd> Xm(x, n, p);
        Eigen::LLT<Eigen::MatrixXd> llt_spen;
        Eigen::VectorXd eq_spen(p);

        int iter_done = 0, converged = 0;
        double conv_val = R_PosInf;

        for (int it = 1; it <= maxiter; ++it) {
            if constexpr (AllowInterrupt) fhl::check_interrupt();

            // 1. Linear predictor mu = X*beta + Z*v
            Eigen::Map<Eigen::VectorXd>(mu.data(), n).noalias() = Xm * beta + Z->csc * v;

            // 2. Observation pass (eq. 11-12)
            const double sqrt_phi = std::sqrt(phi), inv_sqrt_phi = 1.0 / sqrt_phi, inv_phi = 1.0 / phi;
            double sum_w1 = 0.0, rss_y = 0.0;
            for (int r = 0; r < n; ++r) {
                const double diff = y[r] - mu[r];
                const double mr = diff * inv_sqrt_phi;
                if (!std::isfinite(mr)) return fail("Non-finite standardized residual");
                double vr = 0.0, xir = 0.0, dxir = 0.0;
                mills_jet(mr, vr, xir, &dxir);
                const double w1r = delta[r] + (1.0 - delta[r]) * xir;
                const double resid_star = delta[r] * diff + (1.0 - delta[r]) * (sqrt_phi * vr);
                const double w1s = w1r * inv_phi;

                mij[r] = mr; V_mij[r] = vr; xi_mij[r] = xir; dxi_mij[r] = dxir;
                w1[r] = w1r; W_star[r] = w1s;
                rhs_obs[r] = w1s * mu[r] + resid_star * inv_phi;
                sum_w1 += w1r;
                rss_y += resid_star * resid_star;
            }

            // H_xx = X' W* X and rhs_X = X' rhs_obs
            for (int a = 0; a < p; ++a) {
                const double *xa = x + sz(a) * sz(n);
                for (int r = 0; r < n; ++r) wx_buf(r, a) = W_star[r] * xa[r];
            }
            H_xx.noalias() = Xm.transpose() * wx_buf;
            rhs_X.noalias() = Xm.transpose() * Eigen::Map<const Eigen::VectorXd>(rhs_obs.data(), n);

            // 3. Sparse LDLT of H_vv = Z' W* Z + Q and unpenalized Schur complement
            if (!eng.factorize_hzz(W_star.data(), alpha.data())) {
                return fail("Singular H_vv matrix in IWLS");
            }
            rhs_mat.leftCols(p).noalias() = Z->csc.transpose() * wx_buf;
            rhs_mat.col(p).noalias() = Z->csc.transpose() * Eigen::Map<const Eigen::VectorXd>(rhs_obs.data(), n);
            sol_mat = eng.ldlt_zz.solve(rhs_mat);
            if (eng.ldlt_zz.info() != Eigen::Success || !sol_mat.allFinite()) {
                return fail("Sparse LDLT solve failed in IWLS");
            }
            K_ZX = sol_mat.leftCols(p);
            u_z = sol_mat.col(p);
            S_unpen.noalias() = H_xx - rhs_mat.leftCols(p).transpose() * K_ZX;
            S_unpen = 0.5 * (S_unpen + S_unpen.transpose());
            rhs_schur.noalias() = rhs_X - K_ZX.transpose() * rhs_mat.col(p);

            // 4. Penalized IWLS solve for (beta_new, v_new) (eq. 11).
            // For strictly convex LASSO, running inner p x p LQA sub-steps on the fixed Schur
            // system accelerates tail convergence on zeroing coordinates with the same fixed point.
            const int n_sub = (pen_active && pen_type == 0) ? kLassoInnerMax : 1;
            b_sub = beta;
            for (int sub_it = 0; sub_it < n_sub; ++sub_it) {
                eval_pen_vec(b_sub, pen_diag);
                S_pen = S_unpen;
                if (pen_active) S_pen.diagonal() += pen_diag;
                if (!factor_spd_equil(S_pen, llt_spen, eq_spen, pen_active, nullptr)) {
                    return fail("Singular penalized Schur matrix in IWLS");
                }
                solve_spd_equil_vec(llt_spen, eq_spen, rhs_schur, b_next);
                if (!b_next.allFinite()) return fail("Non-finite beta update in IWLS");
                const double sub_diff = (b_next - b_sub).lpNorm<1>();
                b_sub = b_next;
                if (sub_diff < 1e-10) break;
            }
            beta_new = b_sub;
            v_new.noalias() = u_z - K_ZX * beta_new;
            if (!v_new.allFinite()) return fail("Non-finite v update in IWLS");

            // 5. Extended REML dispersion update using unpenalized H (eq. 14-15 & Appendix B)
            if (!invert_spd_equil(S_unpen, S_inv)) {
                return fail("Singular unpenalized Schur matrix in REML");
            }
            eng.compute_takahashi(hzz_quad.data());
            X_tilde.noalias() = Xm - Z->csc * K_ZX;

            for (int rc = 0; rc < nrand; ++rc) {
                const int qs = q_start[rc], ql = q_len[rc];
                const double inv_a2 = 1.0 / (alpha[rc] * alpha[rc]);
                rhs_dva.setZero(q);
                for (int j = qs; j < qs + ql; ++j) rhs_dva[j] = inv_a2 * v_new[j];
                dva = eng.ldlt_zz.solve(rhs_dva);
                if (eng.ldlt_zz.info() != Eigen::Success || !dva.allFinite()) {
                    return fail("Sparse LDLT solve failed in REML alpha");
                }
                Eigen::Map<Eigen::VectorXd>(z_dva.data(), n).noalias() = Z->csc * dva;
                for (int r = 0; r < n; ++r) {
                    dw[r] = -inv_phi * inv_sqrt_phi * (1.0 - delta[r]) * z_dva[r] * dxi_mij[r];
                }
                double tr_zz_rc = 0.0;
                for (int j = qs; j < qs + ql; ++j) tr_zz_rc += eng.zinv_diag[sz(eng.perm_p[sz(j)])];
                tr_zz_rc += trace_sinv_ktk(qs, ql);

                const double tr_r = weighted_trace(dw.data()) - inv_a2 * tr_zz_rc;
                const double denom_a = static_cast<double>(ql) + alpha[rc] * tr_r;
                const double ss_v = v_new.segment(qs, ql).squaredNorm();
                if (!std::isfinite(denom_a) || denom_a <= 1e-12) {
                    if (alpha[rc] <= 1e-8 || ss_v <= 1e-10) {
                        alpha_new[rc] = kMinAlpha;
                    } else {
                        return fail("Non-positive REML alpha denominator");
                    }
                } else {
                    const double a_upd = ss_v / denom_a;
                    if (!std::isfinite(a_upd) || a_upd < 0.0) {
                        if (alpha[rc] <= 1e-8 || ss_v <= 1e-10) alpha_new[rc] = kMinAlpha;
                        else return fail("Non-positive REML alpha update");
                    } else {
                        alpha_new[rc] = std::max(a_upd, kMinAlpha);
                    }
                }
            }

            for (int r = 0; r < n; ++r) {
                dw[r] = delta[r] * mij[r] + (1.0 - delta[r]) * V_mij[r] + w1[r] * mij[r];
            }
            term_q.noalias() = Z->csc.transpose() * Eigen::Map<const Eigen::VectorXd>(dw.data(), n);
            rhs_dva.noalias() = (-0.5 * inv_phi * inv_sqrt_phi) * term_q;
            dva = eng.ldlt_zz.solve(rhs_dva);
            if (eng.ldlt_zz.info() != Eigen::Success || !dva.allFinite()) {
                return fail("Sparse LDLT solve failed in REML phi");
            }
            Eigen::Map<Eigen::VectorXd>(z_dva.data(), n).noalias() = Z->csc * dva;
            const double inv_phi2 = inv_phi * inv_phi;
            for (int r = 0; r < n; ++r) {
                const double dp_m = -0.5 * mij[r] * inv_phi - inv_sqrt_phi * z_dva[r];
                dw[r] = -w1[r] * inv_phi2 + inv_phi * (1.0 - delta[r]) * (dp_m * dxi_mij[r]);
            }
            const double denom_p = sum_w1 + phi * weighted_trace(dw.data());
            if (!std::isfinite(denom_p) || denom_p <= 0.0) return fail("Non-positive REML phi denominator");
            const double phi_new = rss_y / denom_p;
            if (!std::isfinite(phi_new) || phi_new <= kMinPhi) return fail("Non-positive REML phi update");

            // 6. Convergence check (matches fhl_aft.cpp HL(0,1))
            double diff = std::fabs(phi_new - phi) + (beta_new - beta).lpNorm<1>();
            for (int rc = 0; rc < nrand; ++rc) diff += std::fabs(alpha_new[rc] - alpha[rc]);
            if (!std::isfinite(diff)) return fail("Non-finite convergence metric");

            beta = beta_new;
            v = v_new;
            alpha = alpha_new;
            phi = phi_new;
            iter_done = it;
            conv_val = diff;
            if (diff <= tol) { converged = 1; break; }
        }

        // Post-convergence coordinate pruning (active set A)
        std::vector<int> act_idx;
        act_idx.reserve(sz(p));
        for (int j = 0; j < p; ++j) {
            if (pen_active && pen_mask[sz(j)] != 0 && std::fabs(beta[j]) < zero_tol) {
                beta[j] = 0.0;
            } else {
                act_idx.push_back(j);
            }
        }

        // Final likelihood, BIC (eq. 16), and sandwich covariance (eq. 17)
        Eigen::Map<Eigen::VectorXd>(mu.data(), n).noalias() = Xm * beta + Z->csc * v;
        const double inv_sqrt_phi = 1.0 / std::sqrt(phi), inv_phi = 1.0 / phi;
        const double c_norm = -0.5 * std::log(kTwoPi * phi);
        DoubleDouble h1_dd{};
        for (int r = 0; r < n; ++r) {
            const double mr = (y[r] - mu[r]) * inv_sqrt_phi;
            if (!std::isfinite(mr)) return fail("Non-finite residual at final evaluation");
            double vr = 0.0, xir = 0.0;
            mills_jet(mr, vr, xir, nullptr);
            W_star[r] = (delta[r] + (1.0 - delta[r]) * xir) * inv_phi;
            h1_dd.add((delta[r] > 0.5) ? (c_norm - 0.5 * mr * mr) : log_surv_norm(mr));
        }
        const double h1_val = h1_dd.to_double();
        double h2_val = 0.0;
        for (int rc = 0; rc < nrand; ++rc) {
            const int qs = q_start[rc], ql = q_len[rc];
            h2_val += -0.5 * (static_cast<double>(ql) * std::log(kTwoPi * alpha[rc]) +
                              v.segment(qs, ql).squaredNorm() / alpha[rc]);
        }
        const double h_val = h1_val + h2_val;

        if (!eng.factorize_hzz(W_star.data(), alpha.data())) {
            return fail("Singular H_vv at final evaluation");
        }
        const double logdet_Hv = eng.logdet_hzz();
        const double pv_h_val = h_val - 0.5 * (logdet_Hv - static_cast<double>(q) * std::log(kTwoPi));

        for (int a = 0; a < p; ++a) {
            const double *xa = x + sz(a) * sz(n);
            for (int r = 0; r < n; ++r) wx_buf(r, a) = W_star[r] * xa[r];
        }
        H_xx.noalias() = Xm.transpose() * wx_buf;
        H_zx.noalias() = Z->csc.transpose() * wx_buf;
        K_ZX = eng.ldlt_zz.solve(H_zx);
        if (eng.ldlt_zz.info() != Eigen::Success || !K_ZX.allFinite()) {
            return fail("Sparse LDLT solve failed at final evaluation");
        }
        S_unpen.noalias() = H_xx - H_zx.transpose() * K_ZX;
        S_unpen = 0.5 * (S_unpen + S_unpen.transpose());

        double ld_S = 0.0, pbvh_val = NA_REAL;
        Eigen::LLT<Eigen::MatrixXd> llt_s;
        Eigen::VectorXd eq_s;
        if (factor_spd_equil(S_unpen, llt_s, eq_s, false, &ld_S)) {
            pbvh_val = h_val - 0.5 * (logdet_Hv + ld_S) +
                       0.5 * static_cast<double>(p + q) * std::log(kTwoPi) - logdet_R;
        }

        // Active-set BIC df e(lam) = tr((H_beta + P)^{-1} H_beta) and sandwich cov (eq. 16-17)
        double df_eff = 0.0;
        bool se_finite = true;
        const int pA = static_cast<int>(act_idx.size());
        eval_pen_vec(beta, pen_diag);

        if (pA > 0) {
            Eigen::MatrixXd H_beta_A(pA, pA), H_bb_A(pA, pA), A_bic(pA, pA), A_cov(pA, pA), M_cov(pA, pA);
            for (int b = 0; b < pA; ++b) {
                const int jb = act_idx[sz(b)];
                for (int a = 0; a < pA; ++a) {
                    const int ja = act_idx[sz(a)];
                    H_beta_A(a, b) = H_xx(ja, jb);
                    H_bb_A(a, b) = S_unpen(ja, jb);
                }
            }
            A_bic = H_beta_A;
            A_cov = H_bb_A;
            if (pen_active) {
                for (int a = 0; a < pA; ++a) {
                    const double pd = pen_diag[act_idx[sz(a)]];
                    A_bic(a, a) += pd;
                    A_cov(a, a) += pd;
                }
            }
            Eigen::MatrixXd A_bic_inv(pA, pA);
            if (!invert_spd_equil(A_bic, A_bic_inv)) return fail("Singular (H_beta + P) for BIC df");
            df_eff = (A_bic_inv * H_beta_A).trace();

            if (!invert_spd_equil(A_cov, M_cov)) return fail("Singular (H_bb + P) for sandwich covariance");
            Eigen::MatrixXd C_A = M_cov * H_bb_A * M_cov;
            C_A = 0.5 * (C_A + C_A.transpose());

            if (use_pc) {
                // Only active when !pen_active (so pA == p).
                Eigen::MatrixXd Rinv_mat = Eigen::MatrixXd::Zero(p, p);
                for (int c = 0; c < p; ++c) {
                    for (int r = 0; r <= c; ++r) Rinv_mat(r, c) = R_inv[sz(r) + sz(p) * sz(c)].to_double();
                }
                Eigen::MatrixXd C_orig = Rinv_mat * C_A * Rinv_mat.transpose();
                C_orig = 0.5 * (C_orig + C_orig.transpose());
                std::copy_n(C_orig.data(), sz(p) * sz(p), out.cov_beta.data());
                se_finite = eval_se_from_hinv(p, &R_inv, C_A.data(), sz(p), out.se.data());
            } else {
                for (int b = 0; b < pA; ++b) {
                    const int jb = act_idx[sz(b)];
                    for (int a = 0; a < pA; ++a) {
                        out.cov_beta[sz(act_idx[sz(a)]) + sz(p) * sz(jb)] = C_A(a, b);
                    }
                }
                for (int a = 0; a < pA; ++a) {
                    const int j = act_idx[sz(a)];
                    const double vjj = C_A(a, a);
                    if (std::isfinite(vjj) && vjj >= 0.0) out.se[sz(j)] = std::sqrt(vjj);
                    else { out.se[sz(j)] = NA_REAL; se_finite = false; }
                }
            }
        }

        std::copy_n(beta.data(), p, out.beta.data());
        if (use_pc) tri_mul_inplace(p, R_inv, out.beta.data());
        std::copy_n(v.data(), q, out.v.data());

        const double bic_val = -2.0 * pv_h_val + df_eff * std::log(n_obs);
        out.alpha = alpha;
        out.phi = phi;
        out.h1 = h1_val;
        out.h = h_val;
        out.pv_h = pv_h_val;
        out.pbvh = pbvh_val;
        out.df = df_eff;
        out.bic = bic_val;
        out.iter = iter_done;
        out.conv_val = conv_val;
        out.converged = converged;
        out.ok = true;
        out.valid = (std::isfinite(bic_val) && std::isfinite(pv_h_val) && std::isfinite(df_eff) &&
                     se_finite && v.allFinite()) ? 1 : 0;
        for (int j = 0; j < p; ++j) if (!std::isfinite(out.beta[sz(j)])) out.valid = 0;
        return true;
    }

private:
    int n = 0, p = 0, q = 0, nrand = 1;
    std::array<int, 2> q_start = {0, 0}, q_len = {0, 0};
    const double *y = nullptr, *x = nullptr, *delta = nullptr;
    const AftSparseZ *Z = nullptr;

    bool use_pc = false;
    double logdet_R = 0.0;
    std::vector<double> x_pc;
    std::vector<DoubleDouble> R_inv;

    SparseZEngine eng;
    std::vector<double> mu, mij, V_mij, xi_mij, dxi_mij, w1, W_star, rhs_obs, dw, hzz_quad, z_dva;
    Eigen::MatrixXd wx_buf, X_tilde, H_xx, S_unpen, S_pen, S_inv, ktk_buf, xt_w_xt;
    Eigen::MatrixXd rhs_mat, sol_mat, K_ZX, H_zx;
    Eigen::VectorXd rhs_X, rhs_schur, pen_diag, u_z, rhs_dva, dva, term_q;

    double trace_sinv_ktk(int qs, int ql) {
        ktk_buf.noalias() = K_ZX.middleRows(qs, ql).transpose() * K_ZX.middleRows(qs, ql);
        return (S_inv.array() * ktk_buf.array()).sum();
    }

    double weighted_trace(const double *dw_vec) {
        double tr = 0.0;
        for (int r = 0; r < n; ++r) tr += dw_vec[r] * hzz_quad[sz(r)];
        const double *xt = X_tilde.data();
        xt_w_xt.setZero(p, p);
        for (int c = 0; c < p; ++c) {
            const double *xc = xt + sz(c) * sz(n);
            for (int r = 0; r < n; ++r) wx_buf(r, c) = dw_vec[r] * xc[r];
        }
        xt_w_xt.noalias() = X_tilde.transpose() * wx_buf;
        tr += (S_inv.array() * xt_w_xt.array()).sum();
        return tr;
    }
};

// ============================================================================
// Result Packing Helpers
// ============================================================================

inline SEXP alloc_real_copy(fhl::ProtectGuard &pg, const std::vector<double> &v) {
    SEXP s = pg.protect(Rf_allocVector(REALSXP, static_cast<R_xlen_t>(v.size())));
    std::copy_n(v.data(), v.size(), REAL(s));
    return s;
}

inline void set_list_names(fhl::ProtectGuard &pg, SEXP list_s, const char *const *names, int n_nm) {
    SEXP nms = pg.protect(Rf_allocVector(STRSXP, n_nm));
    for (int k = 0; k < n_nm; ++k) SET_STRING_ELT(nms, k, Rf_mkChar(names[k]));
    Rf_setAttrib(list_s, R_NamesSymbol, nms);
}

SEXP pack_aft_vs_result(
    int p, int nrand, int L, const double *lam_ptr, int best_g,
    const std::vector<AftVsGridPoint> &results
) {
    const AftVsGridPoint &sel = results[sz(best_g)];
    fhl::ProtectGuard pg;

    static const char *const path_names[6] = {
        "lambda", "bic", "pv_h", "df", "converged", "beta"
    };
    SEXP path_s = pg.protect(Rf_allocVector(VECSXP, 6));
    SEXP p_lam_s  = pg.protect(Rf_allocVector(REALSXP, L));
    SEXP p_bic_s  = pg.protect(Rf_allocVector(REALSXP, L));
    SEXP p_pvh_s  = pg.protect(Rf_allocVector(REALSXP, L));
    SEXP p_df_s   = pg.protect(Rf_allocVector(REALSXP, L));
    SEXP p_conv_s = pg.protect(Rf_allocVector(INTSXP, L));
    SEXP p_beta_s = pg.protect(Rf_allocMatrix(REALSXP, p, L));

    for (int g = 0; g < L; ++g) {
        const auto &r = results[sz(g)];
        REAL(p_lam_s)[g] = lam_ptr[g];
        REAL(p_bic_s)[g] = r.bic;
        REAL(p_pvh_s)[g] = r.pv_h;
        REAL(p_df_s)[g]  = r.df;
        INTEGER(p_conv_s)[g] = r.converged;
        double *bcol = REAL(p_beta_s) + sz(g) * sz(p);
        if (r.ok && static_cast<int>(r.beta.size()) == p) std::copy_n(r.beta.data(), p, bcol);
        else std::fill_n(bcol, p, NA_REAL);
    }
    SET_VECTOR_ELT(path_s, 0, p_lam_s);
    SET_VECTOR_ELT(path_s, 1, p_bic_s);
    SET_VECTOR_ELT(path_s, 2, p_pvh_s);
    SET_VECTOR_ELT(path_s, 3, p_df_s);
    SET_VECTOR_ELT(path_s, 4, p_conv_s);
    SET_VECTOR_ELT(path_s, 5, p_beta_s);
    set_list_names(pg, path_s, path_names, 6);

    static const char *const out_names[17] = {
        "beta", "se", "cov_beta", "v", "alpha", "phi",
        "h1", "h", "pv_h", "pbvh", "df", "bic",
        "lambda_opt", "iter", "conv_val", "converged", "path"
    };
    SEXP out = pg.protect(Rf_allocVector(VECSXP, 17));
    SEXP cov_s = pg.protect(Rf_allocMatrix(REALSXP, p, p));
    std::copy_n(sel.cov_beta.data(), sz(p) * sz(p), REAL(cov_s));
    SEXP alpha_s = pg.protect(Rf_allocVector(REALSXP, nrand));
    for (int rc = 0; rc < nrand; ++rc) REAL(alpha_s)[rc] = sel.alpha[rc];

    SET_VECTOR_ELT(out, 0,  alloc_real_copy(pg, sel.beta));
    SET_VECTOR_ELT(out, 1,  alloc_real_copy(pg, sel.se));
    SET_VECTOR_ELT(out, 2,  cov_s);
    SET_VECTOR_ELT(out, 3,  alloc_real_copy(pg, sel.v));
    SET_VECTOR_ELT(out, 4,  alpha_s);
    SET_VECTOR_ELT(out, 5,  Rf_ScalarReal(sel.phi));
    SET_VECTOR_ELT(out, 6,  Rf_ScalarReal(sel.h1));
    SET_VECTOR_ELT(out, 7,  Rf_ScalarReal(sel.h));
    SET_VECTOR_ELT(out, 8,  Rf_ScalarReal(sel.pv_h));
    SET_VECTOR_ELT(out, 9,  Rf_ScalarReal(sel.pbvh));
    SET_VECTOR_ELT(out, 10, Rf_ScalarReal(sel.df));
    SET_VECTOR_ELT(out, 11, Rf_ScalarReal(sel.bic));
    SET_VECTOR_ELT(out, 12, Rf_ScalarReal(lam_ptr[best_g]));
    SET_VECTOR_ELT(out, 13, Rf_ScalarInteger(sel.iter));
    SET_VECTOR_ELT(out, 14, Rf_ScalarReal(sel.conv_val));
    SET_VECTOR_ELT(out, 15, Rf_ScalarInteger(sel.converged));
    SET_VECTOR_ELT(out, 16, path_s);
    set_list_names(pg, out, out_names, 17);
    return out;
}

} // namespace

// ============================================================================
// Exported C ABI Entrypoint
// ============================================================================

extern "C" {

SEXP fhl_fit_aft_vs(
    SEXP y_s, SEXP X_s, SEXP delta_s,
    SEXP re1_s, SEXP q1_s, SEXP re2_s, SEXP q2_s,
    SEXP pen_type_s, SEXP lambda_s, SEXP pen_param_s, SEXP pen_mask_s,
    SEXP init_beta_s, SEXP init_v_s, SEXP init_theta_s, SEXP control_s
) {
    return fhl::fhl_guard_call([&]() -> SEXP {
        const char *fn = "fhl_fit_aft_vs";
        if (TYPEOF(y_s) != REALSXP || TYPEOF(X_s) != REALSXP || !Rf_isMatrix(X_s) ||
            TYPEOF(delta_s) != REALSXP) {
            fhl::throw_error("y, X (matrix), and delta must be numeric in %s", fn);
        }
        const int n = Rf_nrows(X_s), p = Rf_ncols(X_s);
        if (n < 1 || p < 1 || Rf_length(y_s) != n || Rf_length(delta_s) != n) {
            fhl::throw_error("Invalid dimensions for y, X, or delta in %s", fn);
        }
        const double *y = REAL(y_s), *X = REAL(X_s), *delta = REAL(delta_s);
        check_finite_vec(y, sz(n), "y", fn);
        check_finite_vec(X, fhl::checked_mul_size(sz(n), sz(p), fn), "X", fn);
        check_finite_vec(delta, sz(n), "delta", fn);
        int n_ev = 0;
        for (int i = 0; i < n; ++i) {
            if (delta[i] != 0.0 && delta[i] != 1.0) fhl::throw_error("delta must contain only 0 and 1 in %s", fn);
            if (delta[i] == 1.0) ++n_ev;
        }
        if (n_ev < 1) fhl::throw_error("At least one uncensored event is required in %s", fn);

        if (Rf_length(q1_s) != 1 || Rf_length(q2_s) != 1) {
            fhl::throw_error("q1 and q2 must be scalars in %s", fn);
        }
        const int q1 = Rf_asInteger(q1_s), q2 = Rf_asInteger(q2_s);
        const bool is_2re = !Rf_isNull(re2_s);
        if (q1 == NA_INTEGER || q1 < 1 || q2 == NA_INTEGER || (is_2re ? (q2 < 1) : (q2 != 0))) {
            fhl::throw_error("Invalid q1/q2 in %s", fn);
        }
        if (q1 > std::numeric_limits<int>::max() - q2 || (q1 + q2) > std::numeric_limits<int>::max() - p) {
            fhl::throw_error("Parameter dimension overflow in %s", fn);
        }
        const int q = q1 + q2, nrand = is_2re ? 2 : 1;
        const AftSparseZ Z = build_sparse_z(n, re1_s, q1, re2_s, q2, fn);

        if (Rf_length(pen_type_s) != 1 || (TYPEOF(pen_type_s) != INTSXP && TYPEOF(pen_type_s) != REALSXP)) {
            fhl::throw_error("pen_type must be an integer scalar in {0, 1, 2} in %s", fn);
        }
        const int pen_type = Rf_asInteger(pen_type_s);
        if (pen_type == NA_INTEGER || pen_type < 0 || pen_type > 2) {
            fhl::throw_error("pen_type must be 0 (LASSO), 1 (SCAD), or 2 (HL) in %s", fn);
        }
        if (TYPEOF(lambda_s) != REALSXP || Rf_length(lambda_s) < 1) {
            fhl::throw_error("lambda must be a non-empty numeric vector in %s", fn);
        }
        const int L = Rf_length(lambda_s);
        const double *lam_ptr = REAL(lambda_s);
        for (int g = 0; g < L; ++g) {
            if (!std::isfinite(lam_ptr[g]) || lam_ptr[g] < 0.0) {
                fhl::throw_error("lambda must contain finite non-negative values in %s", fn);
            }
        }
        if (Rf_length(pen_param_s) != 1 || (TYPEOF(pen_param_s) != REALSXP && TYPEOF(pen_param_s) != INTSXP)) {
            fhl::throw_error("pen_param must be a finite numeric scalar in %s", fn);
        }
        const double pen_param = Rf_asReal(pen_param_s);
        if (!std::isfinite(pen_param) || (pen_type == 1 && pen_param <= 2.0) || (pen_type == 2 && pen_param <= 0.0)) {
            fhl::throw_error("Invalid pen_param (SCAD requires a > 2; HL requires b > 0) in %s", fn);
        }
        if ((TYPEOF(pen_mask_s) != INTSXP && TYPEOF(pen_mask_s) != LGLSXP) || Rf_length(pen_mask_s) != p) {
            fhl::throw_error("pen_mask must be an integer/logical vector of length p in %s", fn);
        }
        std::vector<int> pen_mask(sz(p));
        bool any_pen_mask = false;
        const int *pm_raw = (TYPEOF(pen_mask_s) == INTSXP) ? INTEGER(pen_mask_s) : LOGICAL(pen_mask_s);
        for (int j = 0; j < p; ++j) {
            if (pm_raw[j] == NA_INTEGER || (pm_raw[j] != 0 && pm_raw[j] != 1)) {
                fhl::throw_error("pen_mask must contain only 0 or 1 in %s", fn);
            }
            pen_mask[sz(j)] = pm_raw[j];
            if (pm_raw[j] != 0) any_pen_mask = true;
        }

        int maxiter = 200;
        double tol = 1e-6, zero_tol = 1e-4, eps_lqa = 1e-8;
        if (!Rf_isNull(control_s)) {
            if (TYPEOF(control_s) != REALSXP || Rf_length(control_s) != 4) {
                fhl::throw_error("control must be NULL or numeric length 4 in %s", fn);
            }
            const double *ctrl = REAL(control_s);
            check_finite_vec(ctrl, 4, "control", fn);
            if (ctrl[0] < 1.0 || ctrl[0] > static_cast<double>(std::numeric_limits<int>::max()) ||
                ctrl[1] <= 0.0 || ctrl[2] < 0.0 || ctrl[3] <= 0.0) {
                fhl::throw_error("Invalid control values in %s", fn);
            }
            maxiter = static_cast<int>(ctrl[0]);
            tol = ctrl[1]; zero_tol = ctrl[2]; eps_lqa = ctrl[3];
        }

        const bool has_init_b = !Rf_isNull(init_beta_s);
        const bool has_init_v = !Rf_isNull(init_v_s);
        const bool has_init_t = !Rf_isNull(init_theta_s);
        if (has_init_b && (TYPEOF(init_beta_s) != REALSXP || Rf_length(init_beta_s) != p)) {
            fhl::throw_error("init_beta must be NULL or numeric length p in %s", fn);
        }
        if (has_init_v && (TYPEOF(init_v_s) != REALSXP || Rf_length(init_v_s) != q)) {
            fhl::throw_error("init_v must be NULL or numeric length q1+q2 in %s", fn);
        }
        if (has_init_t && (TYPEOF(init_theta_s) != REALSXP || Rf_length(init_theta_s) != nrand + 1)) {
            fhl::throw_error("init_theta must be NULL or numeric length %d in %s", nrand + 1, fn);
        }
        if (has_init_b) check_finite_vec(REAL(init_beta_s), sz(p), "init_beta", fn);
        if (has_init_v) check_finite_vec(REAL(init_v_s), sz(q), "init_v", fn);
        if (has_init_t) {
            const double *th = REAL(init_theta_s);
            check_finite_vec(th, sz(nrand + 1), "init_theta", fn);
            for (int k = 0; k < nrand + 1; ++k) {
                if (th[k] <= 0.0) fhl::throw_error("init_theta values must be strictly positive in %s", fn);
            }
        }

        bool has_unpen_grid = false, has_pen_grid = false;
        for (int g = 0; g < L; ++g) {
            if (lam_ptr[g] > 0.0 && any_pen_mask) has_pen_grid = true;
            else has_unpen_grid = true;
        }

        // Unpenalized init matches fhl_fit_aft_1re / fhl_fit_aft_2re HL(0,1).
        Eigen::VectorXd beta_unpen = Eigen::VectorXd::Zero(p);
        Eigen::VectorXd v_unpen = Eigen::VectorXd::Zero(q);
        std::array<double, 2> alpha_unpen = {0.05, (nrand == 2) ? 0.1 : 0.0};
        double phi_unpen = 1.0;

        // Penalized init defaults to Park & Ha (2019) Section 2.2.3 Step 0.
        Eigen::VectorXd beta_pen = beta_unpen, v_pen = v_unpen;
        std::array<double, 2> alpha_pen = alpha_unpen;
        double phi_pen = phi_unpen;
        if (has_pen_grid && (!has_init_b || !has_init_v || !has_init_t)) {
            AftVsSolver s0_solver;
            s0_solver.init(n, p, y, X, delta, Z, false);
            if (!s0_solver.compute_step0(beta_pen, v_pen, alpha_pen, phi_pen)) {
                beta_pen = beta_unpen; v_pen = v_unpen;
                alpha_pen = alpha_unpen; phi_pen = phi_unpen;
            }
        }
        if (has_init_b) beta_pen = Eigen::Map<const Eigen::VectorXd>(REAL(init_beta_s), p);
        if (has_init_v) v_pen = Eigen::Map<const Eigen::VectorXd>(REAL(init_v_s), q);
        if (has_init_t) {
            const double *th = REAL(init_theta_s);
            for (int rc = 0; rc < nrand; ++rc) alpha_pen[rc] = th[rc];
            phi_pen = th[nrand];
        }

        std::vector<AftVsGridPoint> results(sz(L));
        const int nth = (L > 1) ? std::min(L, fhl::fhl_omp_threads()) : 1;

        auto make_pool = [&](bool allow_pc) {
            std::vector<AftVsSolver> pool(sz(nth));
            for (int i = 0; i < nth; ++i) pool[sz(i)].init(n, p, y, X, delta, Z, allow_pc);
            return pool;
        };
        std::vector<AftVsSolver> pool_unpen = has_unpen_grid ? make_pool(true)  : std::vector<AftVsSolver>{};
        std::vector<AftVsSolver> pool_pen   = has_pen_grid   ? make_pool(false) : std::vector<AftVsSolver>{};

        fhl::check_interrupt();
        if (nth <= 1) {
            for (int g = 0; g < L; ++g) {
                fhl::check_interrupt();
                const bool is_pen = (lam_ptr[g] > 0.0 && any_pen_mask);
                AftVsSolver &sv = is_pen ? pool_pen[0] : pool_unpen[0];
                sv.fit_point<true>(
                    pen_type, lam_ptr[g], pen_param, pen_mask, is_pen,
                    is_pen ? beta_pen : beta_unpen, is_pen ? v_pen : v_unpen,
                    is_pen ? alpha_pen : alpha_unpen, is_pen ? phi_pen : phi_unpen,
                    maxiter, tol, zero_tol, eps_lqa, results[sz(g)]
                );
            }
        } else {
            FHL_OMP_FOR(num_threads(nth) schedule(dynamic, 1))
            for (int g = 0; g < L; ++g) {
                try {
                    const int tid = omp_get_thread_num();
                    const bool is_pen = (lam_ptr[g] > 0.0 && any_pen_mask);
                    AftVsSolver &sv = is_pen ? pool_pen[sz(tid)] : pool_unpen[sz(tid)];
                    sv.fit_point<false>(
                        pen_type, lam_ptr[g], pen_param, pen_mask, is_pen,
                        is_pen ? beta_pen : beta_unpen, is_pen ? v_pen : v_unpen,
                        is_pen ? alpha_pen : alpha_unpen, is_pen ? phi_pen : phi_unpen,
                        maxiter, tol, zero_tol, eps_lqa, results[sz(g)]
                    );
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
        for (int g = 0; g < L; ++g) {
            const auto &r = results[sz(g)];
            if (!r.ok || !r.valid || !std::isfinite(r.bic)) continue;
            const int tier = (r.converged == 1) ? 2 : 1;
            if (!has_best || tier > best_tier || (tier == best_tier && r.bic < best_bic)) {
                has_best = true; best_tier = tier; best_g = g; best_bic = r.bic;
            }
        }
        if (!has_best) {
            const char *msg = "All lambda grid points failed";
            for (int g = 0; g < L; ++g) {
                if (results[sz(g)].err_buf[0] != '\0') { msg = results[sz(g)].err_buf; break; }
            }
            fhl::throw_error("%s failed at all %d lambda point(s): %s", fn, L, msg);
        }

        return pack_aft_vs_result(p, nrand, L, lam_ptr, best_g, results);
    });
}

} // extern "C"
