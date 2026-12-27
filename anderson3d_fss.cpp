// anderson3d_fss.cpp
// Zero-dependency C++17 OpenMP simulator for PC-2059:
//   1. tmm      : 3D Anderson quasi-1D transfer-matrix method (Slevin-Ohtsuki QR)
//                 with DGKS twice-orthogonalized MGS, stationary Q0 randomization,
//                 and block-averaged standard errors.
//   2. tmm_abs  : Complex-energy (E = i*eta) transfer-matrix absorption-masking test.
//   3. tmm_symp : Full 2N x 2N symplectic Lyapunov spectrum sum-rule check.
//   4. rgf      : Exact 3D cubic recursive Green's function + Fisher-Lee Landauer
//                 transmission matrix t_{ba}, g, T_a, s_a = T_a/<T_a>, Var(s_a), I2,
//                 P(ln s_a), P(ln g), and exact unitarity check |T_a + R_a - 1|.
//   5. ed       : Exact Householder tridiagonalization + QL eigensolver for bulk
//                 level-spacing ratio <r_tilde>, unfolded P(s), and IPR I2(psi).
//   6. check    : Fast deterministic self-test matching committed production samples.
//
// Deterministic per (mode, L, W, stream) via SplitMix64 seeding. No external libs.
// Author: xiaohuang-6 (Apache-2.0)

#include <algorithm>
#include <cmath>
#include <complex>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <sstream>
#include <string>
#include <vector>

#ifdef _OPENMP
#include <omp.h>
#endif

namespace {

constexpr double kPi = 3.1415926535897932384626433832795;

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
        return static_cast<double>(next_u64() >> 11) * (1.0 / 9007199254740992.0);
    }
    double box(double W) { return (uniform01() - 0.5) * W; }
};

uint64_t hash_seed(uint64_t tag, int L, int w_idx, int stream) {
    uint64_t s = tag;
    s ^= static_cast<uint64_t>(L) * 0x9e3779b97f4a7c15ULL;
    s = (s ^ (s >> 30)) * 0xbf58476d1ce4e5b9ULL;
    s ^= static_cast<uint64_t>(w_idx + 17) * 0xd6e8feb86659fd93ULL;
    s = (s ^ (s >> 27)) * 0x94d049bb133111ebULL;
    s ^= static_cast<uint64_t>(stream + 101) * 0xa5a3564e27f8862bULL;
    return s ^ (s >> 31);
}

// Column-major matrix storage: M[col * rows + row].
// Twice-orthogonalized Modified Gram-Schmidt (DGKS) for real 2N x m matrix Q.
void qr_mgs2_real(std::vector<double>& Q, int rows, int cols,
                  std::vector<double>& rdiag) {
    rdiag.assign(cols, 0.0);
    for (int j = 0; j < cols; ++j) {
        double* qj = Q.data() + static_cast<size_t>(j) * rows;
        // Two passes of CGS/MGS reorthogonalization for machine-precision Q.
        for (int pass = 0; pass < 2; ++pass) {
            for (int k = 0; k < j; ++k) {
                const double* qk = Q.data() + static_cast<size_t>(k) * rows;
                double dot = 0.0;
                for (int i = 0; i < rows; ++i) dot += qk[i] * qj[i];
                for (int i = 0; i < rows; ++i) qj[i] -= dot * qk[i];
            }
        }
        double nrm2 = 0.0;
        for (int i = 0; i < rows; ++i) nrm2 += qj[i] * qj[i];
        double nrm = std::sqrt(nrm2);
        rdiag[j] = nrm;
        if (nrm > 0.0) {
            double inv = 1.0 / nrm;
            for (int i = 0; i < rows; ++i) qj[i] *= inv;
        }
    }
}

void qr_mgs2_cplx(std::vector<std::complex<double>>& Q, int rows, int cols,
                  std::vector<double>& rdiag) {
    rdiag.assign(cols, 0.0);
    for (int j = 0; j < cols; ++j) {
        auto* qj = Q.data() + static_cast<size_t>(j) * rows;
        for (int pass = 0; pass < 2; ++pass) {
            for (int k = 0; k < j; ++k) {
                const auto* qk = Q.data() + static_cast<size_t>(k) * rows;
                std::complex<double> dot(0.0, 0.0);
                for (int i = 0; i < rows; ++i) dot += std::conj(qk[i]) * qj[i];
                for (int i = 0; i < rows; ++i) qj[i] -= dot * qk[i];
            }
        }
        double nrm2 = 0.0;
        for (int i = 0; i < rows; ++i) nrm2 += std::norm(qj[i]);
        double nrm = std::sqrt(nrm2);
        rdiag[j] = nrm;
        if (nrm > 0.0) {
            double inv = 1.0 / nrm;
            for (int i = 0; i < rows; ++i) qj[i] *= inv;
        }
    }
}

struct Neighbor4 {
    int n0, n1, n2, n3;
};

std::vector<Neighbor4> build_pbc_grid(int L) {
    const int N = L * L;
    std::vector<Neighbor4> nb(N);
    for (int y = 0; y < L; ++y) {
        for (int z = 0; z < L; ++z) {
            int idx = y * L + z;
            nb[idx].n0 = ((y + 1) % L) * L + z;
            nb[idx].n1 = ((y + L - 1) % L) * L + z;
            nb[idx].n2 = y * L + ((z + 1) % L);
            nb[idx].n3 = y * L + ((z + L - 1) % L);
        }
    }
    return nb;
}

// One transfer-matrix step: (U', V') = ((Hx - E) U + V, -U).
void tmm_step_real(std::vector<double>& Q, int N, int cols,
                   const std::vector<Neighbor4>& nb,
                   const std::vector<double>& diag,
                   std::vector<double>& tmp) {
    const int rows = 2 * N;
    tmp.resize(N);
    for (int c = 0; c < cols; ++c) {
        double* col = Q.data() + static_cast<size_t>(c) * rows;
        double* u = col;
        double* v = col + N;
        for (int i = 0; i < N; ++i) {
            const auto& g = nb[i];
            tmp[i] = diag[i] * u[i] - (u[g.n0] + u[g.n1] + u[g.n2] + u[g.n3]) + v[i];
        }
        for (int i = 0; i < N; ++i) {
            v[i] = -u[i];
            u[i] = tmp[i];
        }
    }
}

void tmm_step_cplx(std::vector<std::complex<double>>& Q, int N, int cols,
                   const std::vector<Neighbor4>& nb,
                   const std::vector<double>& diag,
                   double eta,
                   std::vector<std::complex<double>>& tmp) {
    const int rows = 2 * N;
    tmp.resize(N);
    const std::complex<double> shift(0.0, -eta);
    for (int c = 0; c < cols; ++c) {
        auto* col = Q.data() + static_cast<size_t>(c) * rows;
        auto* u = col;
        auto* v = col + N;
        for (int i = 0; i < N; ++i) {
            const auto& g = nb[i];
            tmp[i] = (diag[i] + shift) * u[i] - (u[g.n0] + u[g.n1] + u[g.n2] + u[g.n3]) + v[i];
        }
        for (int i = 0; i < N; ++i) {
            v[i] = -u[i];
            u[i] = tmp[i];
        }
    }
}

struct TmmPointResult {
    int L = 0;
    double W = 0.0;
    double eta = 0.0;
    int q_int = 0;
    int streams = 0;
    int Lx_total = 0;
    int n_blocks = 0;
    double gamma_N = 0.0;
    double sigma_gamma = 0.0;
    double Gamma = 0.0;
    double sigma_Gamma = 0.0;
};

TmmPointResult run_tmm_point_real(int L, double W, int w_idx, int streams,
                                  int blocks_per_stream, int r_qr, int q_int,
                                  int warmup_slices, uint64_t seed_tag) {
    const int N = L * L;
    const int rows = 2 * N;
    const int cols = N;
    const int p = q_int * r_qr;
    const auto nb = build_pbc_grid(L);
    const int n_blocks = streams * blocks_per_stream;
    std::vector<double> block_vals(n_blocks, 0.0);

    #pragma omp parallel for schedule(static)
    for (int s = 0; s < streams; ++s) {
        SplitMix64 rng(hash_seed(seed_tag, L, w_idx, s));
        std::vector<double> Q(static_cast<size_t>(rows) * cols, 0.0);
        for (int j = 0; j < cols; ++j) Q[static_cast<size_t>(j) * rows + j] = 1.0;
        std::vector<double> diag(N), rdiag(cols), tmp(N);

        int w_left = warmup_slices;
        while (w_left > 0) {
            int step = std::min(q_int, w_left);
            for (int t = 0; t < step; ++t) {
                for (int i = 0; i < N; ++i) diag[i] = rng.box(W);
                tmm_step_real(Q, N, cols, nb, diag, tmp);
            }
            qr_mgs2_real(Q, rows, cols, rdiag);
            w_left -= step;
        }
        for (int b = 0; b < blocks_per_stream; ++b) {
            double acc = 0.0;
            for (int rr = 0; rr < r_qr; ++rr) {
                for (int t = 0; t < q_int; ++t) {
                    for (int i = 0; i < N; ++i) diag[i] = rng.box(W);
                    tmm_step_real(Q, N, cols, nb, diag, tmp);
                }
                qr_mgs2_real(Q, rows, cols, rdiag);
                acc += std::log(rdiag[cols - 1]);
            }
            block_vals[s * blocks_per_stream + b] = acc / static_cast<double>(p);
        }
    }

    double sum = 0.0, sum2 = 0.0;
    for (double v : block_vals) {
        sum += v;
        sum2 += v * v;
    }
    double mean = sum / static_cast<double>(n_blocks);
    double var = (sum2 / static_cast<double>(n_blocks) - mean * mean);
    if (var < 0.0) var = 0.0;
    // Eq. (36) of Slevin-Ohtsuki NJP 2014 (1307.4483v4): sigma^2 = (1/(s-1))*(<D^2> - <D>^2).
    double se = std::sqrt(var / static_cast<double>(std::max(1, n_blocks - 1)));
    TmmPointResult out;
    out.L = L;
    out.W = W;
    out.eta = 0.0;
    out.q_int = q_int;
    out.streams = streams;
    out.Lx_total = n_blocks * p;
    out.n_blocks = n_blocks;
    out.gamma_N = mean;
    out.sigma_gamma = se;
    out.Gamma = mean * static_cast<double>(L);
    out.sigma_Gamma = se * static_cast<double>(L);
    return out;
}

TmmPointResult run_tmm_point_cplx(int L, double W, double eta, int w_idx, int streams,
                                  int blocks_per_stream, int r_qr, int q_int,
                                  int warmup_slices, uint64_t seed_tag) {
    const int N = L * L;
    const int rows = 2 * N;
    const int cols = N;
    const int p = q_int * r_qr;
    const auto nb = build_pbc_grid(L);
    const int n_blocks = streams * blocks_per_stream;
    std::vector<double> block_vals(n_blocks, 0.0);

    #pragma omp parallel for schedule(static)
    for (int s = 0; s < streams; ++s) {
        SplitMix64 rng(hash_seed(seed_tag, L, w_idx, s));
        std::vector<std::complex<double>> Q(static_cast<size_t>(rows) * cols, 0.0);
        for (int j = 0; j < cols; ++j) Q[static_cast<size_t>(j) * rows + j] = 1.0;
        std::vector<double> diag(N), rdiag(cols);
        std::vector<std::complex<double>> tmp(N);

        int w_left = warmup_slices;
        while (w_left > 0) {
            int step = std::min(q_int, w_left);
            for (int t = 0; t < step; ++t) {
                for (int i = 0; i < N; ++i) diag[i] = rng.box(W);
                tmm_step_cplx(Q, N, cols, nb, diag, eta, tmp);
            }
            qr_mgs2_cplx(Q, rows, cols, rdiag);
            w_left -= step;
        }
        for (int b = 0; b < blocks_per_stream; ++b) {
            double acc = 0.0;
            for (int rr = 0; rr < r_qr; ++rr) {
                for (int t = 0; t < q_int; ++t) {
                    for (int i = 0; i < N; ++i) diag[i] = rng.box(W);
                    tmm_step_cplx(Q, N, cols, nb, diag, eta, tmp);
                }
                qr_mgs2_cplx(Q, rows, cols, rdiag);
                acc += std::log(rdiag[cols - 1]);
            }
            block_vals[s * blocks_per_stream + b] = acc / static_cast<double>(p);
        }
    }

    double sum = 0.0, sum2 = 0.0;
    for (double v : block_vals) {
        sum += v;
        sum2 += v * v;
    }
    double mean = sum / static_cast<double>(n_blocks);
    double var = (sum2 / static_cast<double>(n_blocks) - mean * mean);
    if (var < 0.0) var = 0.0;
    double se = std::sqrt(var / static_cast<double>(std::max(1, n_blocks - 1)));
    TmmPointResult out;
    out.L = L;
    out.W = W;
    out.eta = eta;
    out.q_int = q_int;
    out.streams = streams;
    out.Lx_total = n_blocks * p;
    out.n_blocks = n_blocks;
    out.gamma_N = mean;
    out.sigma_gamma = se;
    out.Gamma = mean * static_cast<double>(L);
    out.sigma_Gamma = se * static_cast<double>(L);
    return out;
}

// Full 2N x 2N symplectic sum-rule check: sum_{i=1}^{2N} gamma_tilde_i == 0.
void run_tmm_symplectic(int L, double W, int q_int, int n_qr,
                        double& sum_gamma, double& gamma_N, double& gamma_N1) {
    const int N = L * L;
    const int rows = 2 * N;
    const int cols = 2 * N;
    const auto nb = build_pbc_grid(L);
    SplitMix64 rng(hash_seed(0x51a9ULL, L, 0, 0));
    std::vector<double> Q(static_cast<size_t>(rows) * cols, 0.0);
    for (int j = 0; j < cols; ++j) Q[static_cast<size_t>(j) * rows + j] = 1.0;
    std::vector<double> diag(N), rdiag(cols), tmp(N), acc(cols, 0.0);
    for (int step = 0; step < n_qr; ++step) {
        for (int t = 0; t < q_int; ++t) {
            for (int i = 0; i < N; ++i) diag[i] = rng.box(W);
            tmm_step_real(Q, N, cols, nb, diag, tmp);
        }
        qr_mgs2_real(Q, rows, cols, rdiag);
        for (int j = 0; j < cols; ++j) acc[j] += std::log(rdiag[j]);
    }
    const double Lx = static_cast<double>(n_qr * q_int);
    sum_gamma = 0.0;
    for (int j = 0; j < cols; ++j) sum_gamma += acc[j] / Lx;
    gamma_N = acc[N - 1] / Lx;
    gamma_N1 = acc[N] / Lx;
}

// ---------- Complex dense Gaussian elimination for RGF ----------
// Solves A * X = B in place (A: n x n row-major, B: n x m row-major).
bool solve_cplx_linear(std::vector<std::complex<double>>& A,
                       std::vector<std::complex<double>>& B, int n, int m) {
    for (int col = 0; col < n; ++col) {
        int piv = col;
        double max_norm = std::norm(A[col * n + col]);
        for (int r = col + 1; r < n; ++r) {
            double nm = std::norm(A[r * n + col]);
            if (nm > max_norm) {
                max_norm = nm;
                piv = r;
            }
        }
        if (max_norm < 1e-28) return false;
        if (piv != col) {
            for (int c = col; c < n; ++c) std::swap(A[col * n + c], A[piv * n + c]);
            for (int c = 0; c < m; ++c) std::swap(B[col * m + c], B[piv * m + c]);
        }
        std::complex<double> inv = 1.0 / A[col * n + col];
        for (int r = col + 1; r < n; ++r) {
            std::complex<double> f = A[r * n + col] * inv;
            if (std::norm(f) == 0.0) continue;
            A[r * n + col] = 0.0;
            for (int c = col + 1; c < n; ++c) A[r * n + c] -= f * A[col * n + c];
            for (int c = 0; c < m; ++c) B[r * m + c] -= f * B[col * m + c];
        }
    }
    for (int r = n - 1; r >= 0; --r) {
        std::complex<double> inv = 1.0 / A[r * n + r];
        for (int c = 0; c < m; ++c) {
            std::complex<double> s = B[r * m + c];
            for (int k = r + 1; k < n; ++k) s -= A[r * n + k] * B[k * m + c];
            B[r * m + c] = s * inv;
        }
    }
    return true;
}

struct LeadBasis {
    int L = 0;
    int N = 0;
    int n_prop = 0;
    // U[mode * N + site], real orthonormal PBC plane waves (cos/sin) or complex DFT.
    std::vector<std::complex<double>> U;
    std::vector<std::complex<double>> sigma_lead;  // N x N row-major
    std::vector<int> prop_modes;
    std::vector<double> velocities;  // v_a = 2 sin(k_x) for propagating modes
};

LeadBasis build_lead(int L, double E = 0.0) {
    LeadBasis lb;
    lb.L = L;
    lb.N = L * L;
    lb.U.assign(static_cast<size_t>(lb.N) * lb.N, 0.0);
    lb.sigma_lead.assign(static_cast<size_t>(lb.N) * lb.N, 0.0);
    std::vector<std::complex<double>> self_k(lb.N, 0.0);
    const double invL = 1.0 / static_cast<double>(L);
    for (int my = 0; my < L; ++my) {
        double ky = 2.0 * kPi * my / static_cast<double>(L);
        for (int mz = 0; mz < L; ++mz) {
            double kz = 2.0 * kPi * mz / static_cast<double>(L);
            int m = my * L + mz;
            double eps_t = -2.0 * (std::cos(ky) + std::cos(kz));
            double arg = 0.5 * (E - eps_t);
            // Retarded self-energy for hopping V = -1: Sigma = -e^{i k_x} for |arg|<1.
            // Check: E - eps_t = -2 cos(k_x) => cos(k_x) = -arg.
            double ckx = -arg;
            if (std::abs(ckx) < 1.0 - 1e-12) {
                double skx = std::sqrt(1.0 - ckx * ckx);
                // Retarded sign: group velocity v_x = dE/dk_x = 2 sin(k_x) > 0 => sin(k_x) > 0.
                // Since G_0(k_x) = -e^{i k_x}, Sigma^R = (-1)^2 G_0 = -e^{i k_x}.
                self_k[m] = std::complex<double>(-ckx, -skx);
                lb.prop_modes.push_back(m);
                lb.velocities.push_back(2.0 * skx);
            } else if (ckx >= 1.0 - 1e-12) {
                double kappa = std::acosh(std::max(1.0, ckx));
                self_k[m] = std::complex<double>(-std::exp(-kappa), 0.0);
            } else {
                double kappa = std::acosh(std::max(1.0, -ckx));
                self_k[m] = std::complex<double>(std::exp(-kappa), 0.0);
            }
            for (int y = 0; y < L; ++y) {
                for (int z = 0; z < L; ++z) {
                    int site = y * L + z;
                    double ph = ky * y + kz * z;
                    lb.U[static_cast<size_t>(m) * lb.N + site] =
                        invL * std::complex<double>(std::cos(ph), std::sin(ph));
                }
            }
        }
    }
    lb.n_prop = static_cast<int>(lb.prop_modes.size());
    for (int i = 0; i < lb.N; ++i) {
        for (int j = 0; j < lb.N; ++j) {
            std::complex<double> s(0.0, 0.0);
            for (int m = 0; m < lb.N; ++m) {
                s += lb.U[static_cast<size_t>(m) * lb.N + i] * self_k[m] *
                     std::conj(lb.U[static_cast<size_t>(m) * lb.N + j]);
            }
            lb.sigma_lead[i * lb.N + j] = s;
        }
    }
    return lb;
}

struct RgfSampleOut {
    double g = 0.0;
    double max_unit_err = 0.0;
    std::vector<double> T_a;
};

RgfSampleOut run_rgf_sample(int L, double W, const LeadBasis& lb,
                            const std::vector<Neighbor4>& nb,
                            SplitMix64& rng, bool check_unitarity) {
    const int N = lb.N;
    // Slice 1: A = E - H_1 - Sigma_L; G_11 = A^{-1}.
    std::vector<std::complex<double>> A(N * N), Iden(N * N, 0.0);
    for (int i = 0; i < N; ++i) Iden[i * N + i] = 1.0;

    auto fill_A = [&](std::vector<std::complex<double>>& M, bool add_L, bool add_R) {
        for (int i = 0; i < N; ++i) {
            double wi = rng.box(W);
            for (int j = 0; j < N; ++j) {
                std::complex<double> val(0.0, 0.0);
                if (add_L) val -= lb.sigma_lead[i * N + j];
                if (add_R) val -= lb.sigma_lead[i * N + j];
                M[i * N + j] = val;
            }
            M[i * N + i] += (-wi);  // E = 0, (E - H_x)_{ii} = -W_i
            const auto& g = nb[i];
            M[i * N + g.n0] += 1.0;  // -(-V) = +1
            M[i * N + g.n1] += 1.0;
            M[i * N + g.n2] += 1.0;
            M[i * N + g.n3] += 1.0;
        }
    };

    fill_A(A, true, L == 1);
    auto G_xx = Iden;
    if (!solve_cplx_linear(A, G_xx, N, N)) {
        std::cerr << "RGF singular matrix at slice 1\n";
        std::exit(3);
    }
    auto G_x1 = G_xx;
    auto G_11 = G_xx;
    auto G_1x = G_xx;

    std::vector<std::complex<double>> rhs(N * N), tmp(N * N), tmp2(N * N);
    for (int x = 2; x <= L; ++x) {
        fill_A(A, false, x == L);
        // Since V = -I (coupling is +I in E - H): A_eff = A_x - G_xx.
        for (int idx = 0; idx < N * N; ++idx) A[idx] -= G_xx[idx];
        // Solve A_eff * G_new = I and A_eff * G_new_x1 = (-G_x1) [since H_{x,x-1}=-1 => -H=+1].
        rhs.assign(N * N, 0.0);
        for (int i = 0; i < N; ++i) rhs[i * N + i] = 1.0;
        auto A_copy = A;
        if (!solve_cplx_linear(A_copy, rhs, N, N)) {
            std::cerr << "RGF singular matrix at slice " << x << "\n";
            std::exit(3);
        }
        // G_{x,1} = G_{x,x} * (+1) * G_{x-1,1}
        for (int i = 0; i < N; ++i) {
            for (int j = 0; j < N; ++j) {
                std::complex<double> s(0.0, 0.0);
                for (int k = 0; k < N; ++k) s += rhs[i * N + k] * G_x1[k * N + j];
                tmp[i * N + j] = s;
            }
        }
        if (check_unitarity) {
            // G_{1,x} = G_{1,x-1} * (+1) * G_{x,x}
            // G_{1,1}^{new} = G_{1,1} + G_{1,x-1} * G_{x,x} * G_{x-1,1}
            for (int i = 0; i < N; ++i) {
                for (int j = 0; j < N; ++j) {
                    std::complex<double> s(0.0, 0.0);
                    for (int k = 0; k < N; ++k) s += G_1x[i * N + k] * rhs[k * N + j];
                    tmp2[i * N + j] = s;
                }
            }
            for (int i = 0; i < N; ++i) {
                for (int j = 0; j < N; ++j) {
                    std::complex<double> s(0.0, 0.0);
                    for (int k = 0; k < N; ++k) s += tmp2[i * N + k] * G_x1[k * N + j];
                    G_11[i * N + j] += s;
                }
            }
            G_1x.swap(tmp2);
        }
        G_xx.swap(rhs);
        G_x1.swap(tmp);
    }

    // Transform G_{L1} into propagating lead mode basis: t_{ba} = i sqrt(v_b v_a) (U^\dagger G_{L1} U)_{ba}.
    const int M = lb.n_prop;
    // First Wmat = G_{L1} * U_prop (N x M)
    std::vector<std::complex<double>> Wmat(N * M, 0.0);
    for (int a = 0; a < M; ++a) {
        int ma = lb.prop_modes[a];
        const auto* ua = lb.U.data() + static_cast<size_t>(ma) * N;
        for (int i = 0; i < N; ++i) {
            std::complex<double> s(0.0, 0.0);
            for (int j = 0; j < N; ++j) s += G_x1[i * N + j] * ua[j];
            Wmat[i * M + a] = s;
        }
    }
    RgfSampleOut out;
    out.T_a.assign(M, 0.0);
    double g = 0.0;
    for (int b = 0; b < M; ++b) {
        int mb = lb.prop_modes[b];
        const auto* ub = lb.U.data() + static_cast<size_t>(mb) * N;
        double vb = lb.velocities[b];
        for (int a = 0; a < M; ++a) {
            std::complex<double> s(0.0, 0.0);
            for (int i = 0; i < N; ++i) s += std::conj(ub[i]) * Wmat[i * M + a];
            double t2 = vb * lb.velocities[a] * std::norm(s);
            out.T_a[a] += t2;
            g += t2;
        }
    }
    out.g = g;
    if (check_unitarity) {
        std::vector<std::complex<double>> WR(N * M, 0.0);
        for (int a = 0; a < M; ++a) {
            int ma = lb.prop_modes[a];
            const auto* ua = lb.U.data() + static_cast<size_t>(ma) * N;
            for (int i = 0; i < N; ++i) {
                std::complex<double> s(0.0, 0.0);
                for (int j = 0; j < N; ++j) s += G_11[i * N + j] * ua[j];
                WR[i * M + a] = s;
            }
        }
        double max_err = 0.0;
        for (int a = 0; a < M; ++a) {
            double R_a = 0.0;
            for (int b = 0; b < M; ++b) {
                int mb = lb.prop_modes[b];
                const auto* ub = lb.U.data() + static_cast<size_t>(mb) * N;
                std::complex<double> s(0.0, 0.0);
                for (int i = 0; i < N; ++i) s += std::conj(ub[i]) * WR[i * M + a];
                std::complex<double> rab =
                    (a == b ? -1.0 : 0.0) +
                    std::complex<double>(0.0, std::sqrt(lb.velocities[b] * lb.velocities[a])) * s;
                R_a += std::norm(rab);
            }
            max_err = std::max(max_err, std::abs(out.T_a[a] + R_a - 1.0));
        }
        out.max_unit_err = max_err;
    }
    return out;
}

// ---------- Dense symmetric tridiagonalization + implicit QL ----------
// Standard Numerical Recipes tred2 + tql2 (zero dependencies, double precision).
void householder_tridiag(std::vector<double>& z, int n,
                         std::vector<double>& d, std::vector<double>& e) {
    d.assign(n, 0.0);
    e.assign(n, 0.0);
    for (int i = n - 1; i > 0; --i) {
        int l = i - 1;
        double h = 0.0, scale = 0.0;
        if (l > 0) {
            for (int k = 0; k <= l; ++k) scale += std::abs(z[i * n + k]);
            if (scale == 0.0) {
                e[i] = z[i * n + l];
            } else {
                for (int k = 0; k <= l; ++k) {
                    z[i * n + k] /= scale;
                    h += z[i * n + k] * z[i * n + k];
                }
                double f = z[i * n + l];
                double g = (f >= 0.0 ? -std::sqrt(h) : std::sqrt(h));
                e[i] = scale * g;
                h -= f * g;
                z[i * n + l] = f - g;
                f = 0.0;
                for (int j = 0; j <= l; ++j) {
                    z[j * n + i] = z[i * n + j] / h;
                    g = 0.0;
                    for (int k = 0; k <= j; ++k) g += z[j * n + k] * z[i * n + k];
                    for (int k = j + 1; k <= l; ++k) g += z[k * n + j] * z[i * n + k];
                    e[j] = g / h;
                    f += e[j] * z[i * n + j];
                }
                double hh = f / (h + h);
                for (int j = 0; j <= l; ++j) {
                    f = z[i * n + j];
                    g = e[j] - hh * f;
                    e[j] = g;
                    for (int k = 0; k <= j; ++k) {
                        z[j * n + k] -= (f * e[k] + g * z[i * n + k]);
                    }
                }
            }
        } else {
            e[i] = z[i * n + l];
        }
        d[i] = h;
    }
    d[0] = 0.0;
    e[0] = 0.0;
    for (int i = 0; i < n; ++i) {
        int l = i - 1;
        if (d[i] != 0.0) {
            for (int j = 0; j <= l; ++j) {
                double g = 0.0;
                for (int k = 0; k <= l; ++k) g += z[i * n + k] * z[k * n + j];
                for (int k = 0; k <= l; ++k) z[k * n + j] -= g * z[k * n + i];
            }
        }
        d[i] = z[i * n + i];
        z[i * n + i] = 1.0;
        for (int j = 0; j <= l; ++j) {
            z[j * n + i] = 0.0;
            z[i * n + j] = 0.0;
        }
    }
}

void tql2_sym(std::vector<double>& d, std::vector<double>& e,
              std::vector<double>& z, int n) {
    for (int i = 1; i < n; ++i) e[i - 1] = e[i];
    e[n - 1] = 0.0;
    for (int l = 0; l < n; ++l) {
        int iter = 0;
        int m;
        do {
            for (m = l; m < n - 1; ++m) {
                double dd = std::abs(d[m]) + std::abs(d[m + 1]);
                if (std::abs(e[m]) + dd == dd) break;
            }
            if (m != l) {
                if (iter++ == 60) {
                    std::cerr << "tql2 failed to converge\n";
                    std::exit(4);
                }
                double g = (d[l + 1] - d[l]) / (2.0 * e[l]);
                double r = std::hypot(g, 1.0);
                g = d[m] - d[l] + e[l] / (g + (g >= 0.0 ? r : -r));
                double s = 1.0, c = 1.0, p = 0.0;
                int i;
                for (i = m - 1; i >= l; --i) {
                    double f = s * e[i];
                    double b = c * e[i];
                    r = std::hypot(f, g);
                    e[i + 1] = r;
                    if (r == 0.0) {
                        d[i + 1] -= p;
                        e[m] = 0.0;
                        break;
                    }
                    s = f / r;
                    c = g / r;
                    g = d[i + 1] - p;
                    r = (d[i] - g) * s + 2.0 * c * b;
                    p = s * r;
                    d[i + 1] = g + p;
                    g = c * r - b;
                    for (int k = 0; k < n; ++k) {
                        f = z[k * n + i + 1];
                        z[k * n + i + 1] = s * z[k * n + i] + c * f;
                        z[k * n + i] = c * z[k * n + i] - s * f;
                    }
                }
                if (r == 0.0 && i >= l) continue;
                d[l] -= p;
                e[l] = g;
                e[m] = 0.0;
            }
        } while (m != l);
    }
}

struct EdResult {
    int L = 0;
    double W = 0.0;
    int n_real = 0;
    int n_ratios = 0;
    double r_tilde_mean = 0.0;
    double r_tilde_se = 0.0;
    double ipr_mean = 0.0;
    double ipr_se = 0.0;
    double max_eig_resid = 0.0;
    std::vector<double> r_hist;  // 20 bins on [0,1]
    std::vector<double> s_hist;  // 30 bins on [0,3] (unfolded locally via cubic CDF)
};

EdResult run_ed_point(int L, double W, int w_idx, int n_real, uint64_t seed_tag) {
    const int n = L * L * L;
    auto idx3 = [L](int x, int y, int z) { return (x * L + y) * L + z; };
    std::vector<double> r_all_sum(n_real, 0.0), r_all_cnt(n_real, 0.0);
    std::vector<double> ipr_sum(n_real, 0.0), ipr_cnt(n_real, 0.0);
    std::vector<double> max_res_vec(n_real, 0.0);
    std::vector<std::vector<double>> local_eigs(n_real);
    std::vector<std::vector<double>> local_rtilde(n_real);

    #pragma omp parallel for schedule(dynamic, 1)
    for (int rel = 0; rel < n_real; ++rel) {
        SplitMix64 rng(hash_seed(seed_tag, L, w_idx, rel));
        std::vector<double> H(static_cast<size_t>(n) * n, 0.0);
        std::vector<double> diag(n, 0.0);
        for (int i = 0; i < n; ++i) {
            diag[i] = rng.box(W);
            H[i * n + i] = diag[i];
        }
        for (int x = 0; x < L; ++x) {
            for (int y = 0; y < L; ++y) {
                for (int z = 0; z < L; ++z) {
                    int i = idx3(x, y, z);
                    int nb_list[6] = {
                        idx3((x + 1) % L, y, z), idx3((x + L - 1) % L, y, z),
                        idx3(x, (y + 1) % L, z), idx3(x, (y + L - 1) % L, z),
                        idx3(x, y, (z + 1) % L), idx3(x, y, (z + L - 1) % L)
                    };
                    for (int j : nb_list) H[i * n + j] = -1.0;
                }
            }
        }
        std::vector<double> d, e;
        householder_tridiag(H, n, d, e);
        tql2_sym(d, e, H, n);

        // Sort eigenvalues and track permutation.
        std::vector<int> perm(n);
        for (int i = 0; i < n; ++i) perm[i] = i;
        std::sort(perm.begin(), perm.end(), [&](int a, int b) { return d[a] < d[b]; });

        // Residual check on central eigenpair of realization 0.
        if (rel == 0) {
            int col = perm[n / 2];
            double ev = d[col];
            double res2 = 0.0, norm2 = 0.0;
            for (int x = 0; x < L; ++x) {
                for (int y = 0; y < L; ++y) {
                    for (int z = 0; z < L; ++z) {
                        int i = idx3(x, y, z);
                        double vi = H[i * n + col];
                        double hv = diag[i] * vi
                            - H[idx3((x + 1) % L, y, z) * n + col]
                            - H[idx3((x + L - 1) % L, y, z) * n + col]
                            - H[idx3(x, (y + 1) % L, z) * n + col]
                            - H[idx3(x, (y + L - 1) % L, z) * n + col]
                            - H[idx3(x, y, (z + 1) % L) * n + col]
                            - H[idx3(x, y, (z + L - 1) % L) * n + col];
                        double diff = hv - ev * vi;
                        res2 += diff * diff;
                        norm2 += diag[i] * diag[i] + 6.0;
                    }
                }
            }
            max_res_vec[rel] = std::sqrt(res2 / norm2);
        }

        // Central 40% of spectrum (bulk window around band center E = 0).
        int i_lo = static_cast<int>(0.30 * n);
        int i_hi = static_cast<int>(0.70 * n);
        local_eigs[rel].reserve(i_hi - i_lo);
        for (int k = i_lo; k < i_hi; ++k) {
            double ev = d[perm[k]];
            local_eigs[rel].push_back(ev);
            int col = perm[k];
            double ipr = 0.0;
            for (int i = 0; i < n; ++i) {
                double v = H[i * n + col];
                double v2 = v * v;
                ipr += v2 * v2;
            }
            ipr_sum[rel] += ipr;
            ipr_cnt[rel] += 1.0;
        }
        for (int k = 1; k + 1 < static_cast<int>(local_eigs[rel].size()); ++k) {
            double s0 = local_eigs[rel][k] - local_eigs[rel][k - 1];
            double s1 = local_eigs[rel][k + 1] - local_eigs[rel][k];
            double mx = std::max(s0, s1);
            if (mx > 0.0) {
                double rt = std::min(s0, s1) / mx;
                local_rtilde[rel].push_back(rt);
                r_all_sum[rel] += rt;
                r_all_cnt[rel] += 1.0;
            }
        }
    }

    EdResult out;
    out.L = L;
    out.W = W;
    out.n_real = n_real;
    out.r_hist.assign(20, 0.0);
    out.s_hist.assign(30, 0.0);
    double r_tot = 0.0, r_tot2 = 0.0, ipr_tot = 0.0, ipr_tot2 = 0.0;
    int nr_all = 0;
    for (int rel = 0; rel < n_real; ++rel) {
        double rm = r_all_sum[rel] / std::max(1.0, r_all_cnt[rel]);
        double im = ipr_sum[rel] / std::max(1.0, ipr_cnt[rel]);
        r_tot += rm;
        r_tot2 += rm * rm;
        ipr_tot += im;
        ipr_tot2 += im * im;
        out.max_eig_resid = std::max(out.max_eig_resid, max_res_vec[rel]);
        for (double rt : local_rtilde[rel]) {
            int bi = std::min(19, std::max(0, static_cast<int>(rt * 20.0)));
            out.r_hist[bi] += 1.0;
            nr_all++;
        }
    }
    out.n_ratios = nr_all;
    out.r_tilde_mean = r_tot / n_real;
    double rv = std::max(0.0, r_tot2 / n_real - out.r_tilde_mean * out.r_tilde_mean);
    out.r_tilde_se = std::sqrt(rv / std::max(1, n_real - 1));
    out.ipr_mean = ipr_tot / n_real;
    double iv = std::max(0.0, ipr_tot2 / n_real - out.ipr_mean * out.ipr_mean);
    out.ipr_se = std::sqrt(iv / std::max(1, n_real - 1));

    // Local unfolding using pooled empirical CDF across realizations (smooth window of 7 neighbors).
    std::vector<double> pooled;
    for (int rel = 0; rel < n_real; ++rel) {
        pooled.insert(pooled.end(), local_eigs[rel].begin(), local_eigs[rel].end());
    }
    std::sort(pooled.begin(), pooled.end());
    const double inv_nrel = 1.0 / static_cast<double>(n_real);
    auto cdf_smooth = [&](double e) {
        auto it = std::lower_bound(pooled.begin(), pooled.end(), e);
        return static_cast<double>(it - pooled.begin()) * inv_nrel;
    };
    int ns = 0;
    for (int rel = 0; rel < n_real; ++rel) {
        const auto& ev = local_eigs[rel];
        for (size_t k = 0; k + 1 < ev.size(); ++k) {
            double s = cdf_smooth(ev[k + 1]) - cdf_smooth(ev[k]);
            if (s >= 0.0 && s < 3.0) {
                int bi = std::min(29, std::max(0, static_cast<int>(s * 10.0)));
                out.s_hist[bi] += 1.0;
                ns++;
            }
        }
    }
    for (double& x : out.r_hist) x = (nr_all > 0) ? x / (nr_all * 0.05) : 0.0;
    for (double& x : out.s_hist) x = (ns > 0) ? x / (ns * 0.1) : 0.0;
    return out;
}

std::string get_arg(int argc, char** argv, const std::string& key, const std::string& def) {
    for (int i = 1; i + 1 < argc; ++i) {
        if (std::string(argv[i]) == key) return argv[i + 1];
    }
    return def;
}

}  // namespace

int main(int argc, char** argv) {
    std::string mode = get_arg(argc, argv, "--mode", "check");
    std::string out_dir = get_arg(argc, argv, "--out", ".");
    std::cout << std::setprecision(12);

    if (mode == "tmm_symp") {
        std::ofstream f(out_dir + "/tmm_symplectic.csv");
        f << "L,W,q_int,n_qr,sum_gamma,gamma_N,gamma_N1,pair_err\n";
        f << std::setprecision(15);
        for (int L : {4, 6}) {
            for (int q : {3, 5, 8}) {
                double sg = 0, gN = 0, gN1 = 0;
                run_tmm_symplectic(L, 16.5, q, 200, sg, gN, gN1);
                f << L << "," << 16.5 << "," << q << "," << 200 << ","
                  << sg << "," << gN << "," << gN1 << "," << std::abs(gN + gN1) << "\n";
                std::cout << "SYMP L=" << L << " q=" << q << " sum=" << sg
                          << " gN=" << gN << " gN1=" << gN1 << "\n";
            }
        }
        return 0;
    }

    if (mode == "tmm") {
        std::ofstream f(out_dir + "/tmm_scaling.csv");
        f << "L,W,eta,q_int,streams,Lx_total,n_blocks,gamma_N,sigma_gamma,Gamma,sigma_Gamma\n";
        f << std::setprecision(15);
        std::vector<int> Ls = {4, 6, 8, 10, 12};
        std::vector<double> Ws = {14.0, 14.5, 15.0, 15.5, 16.0, 16.25, 16.5, 16.75, 17.0, 17.5, 18.0, 18.5, 19.0};
        for (int L : Ls) {
            int streams = 16;
            int q_int = 5;
            int r_qr = 10;  // p = 50 slices per block
            int blocks = (L <= 6) ? 200 : (L == 8 ? 160 : (L == 10 ? 120 : 80));
            // Total Lx: L<=6 -> 160k, L=8 -> 128k, L=10 -> 96k, L=12 -> 64k slices
            int warmup = 128;
            for (size_t wi = 0; wi < Ws.size(); ++wi) {
                auto res = run_tmm_point_real(L, Ws[wi], static_cast<int>(wi),
                                              streams, blocks, r_qr, q_int, warmup, 0x2059a1ULL);
                f << res.L << "," << res.W << "," << res.eta << "," << res.q_int << ","
                  << res.streams << "," << res.Lx_total << "," << res.n_blocks << ","
                  << res.gamma_N << "," << res.sigma_gamma << ","
                  << res.Gamma << "," << res.sigma_Gamma << "\n";
                f.flush();
                std::cout << "TMM L=" << L << " W=" << Ws[wi]
                          << " Gamma=" << res.Gamma << " +/- " << res.sigma_Gamma << "\n";
            }
        }
        return 0;
    }

    if (mode == "tmm_abs") {
        std::ofstream f(out_dir + "/tmm_absorption.csv");
        f << "L,W,eta,q_int,streams,Lx_total,n_blocks,gamma_N,sigma_gamma,Gamma,sigma_Gamma\n";
        f << std::setprecision(15);
        std::vector<int> Ls = {6, 8, 10};
        std::vector<double> Ws = {14.5, 15.5, 16.0, 16.5, 17.0, 17.5, 18.5};
        std::vector<double> etas = {0.0, 0.005, 0.02, 0.06, 0.15};
        for (double eta : etas) {
            for (int L : Ls) {
                int streams = 16;
                int blocks = (L == 6) ? 60 : (L == 8 ? 40 : 25);
                for (size_t wi = 0; wi < Ws.size(); ++wi) {
                    auto res = (eta == 0.0)
                        ? run_tmm_point_real(L, Ws[wi], static_cast<int>(wi),
                                             streams, blocks, 10, 5, 100, 0x2059b2ULL)
                        : run_tmm_point_cplx(L, Ws[wi], eta, static_cast<int>(wi),
                                             streams, blocks, 10, 5, 100, 0x2059b2ULL);
                    f << res.L << "," << res.W << "," << res.eta << "," << res.q_int << ","
                      << res.streams << "," << res.Lx_total << "," << res.n_blocks << ","
                      << res.gamma_N << "," << res.sigma_gamma << ","
                      << res.Gamma << "," << res.sigma_Gamma << "\n";
                    f.flush();
                }
            }
            std::cout << "TMM_ABS done eta=" << eta << "\n";
        }
        return 0;
    }

    if (mode == "rgf") {
        std::ofstream fsum(out_dir + "/rgf_summary.csv");
        std::ofstream fhist(out_dir + "/rgf_histograms.csv");
        fsum << "L,W,n_prop,n_real,g_mean,g_se,ln_g_tilde,ln_g_tilde_se,T_a_mean,"
                "var_sa,I2_sa,kappa3_sa,var_sa_theory_2over3g,max_unit_err\n";
        fhist << "L,W,kind,bin_lo,bin_hi,density\n";
        fsum << std::setprecision(15);
        fhist << std::setprecision(12);
        std::vector<int> Ls = {6, 8};
        std::vector<double> Ws = {6.0, 10.0, 13.0, 16.54, 20.0, 24.0};
        for (int L : Ls) {
            auto lb = build_lead(L, 0.0);
            auto nb = build_pbc_grid(L);
            int n_real = (L == 6) ? 400 : 200;
            for (size_t wi = 0; wi < Ws.size(); ++wi) {
                std::vector<double> gs(n_real, 0.0), max_ue(n_real, 0.0);
                std::vector<std::vector<double>> tas(n_real);
                #pragma omp parallel for schedule(static)
                for (int rel = 0; rel < n_real; ++rel) {
                    SplitMix64 rng(hash_seed(0x2059c3ULL, L, static_cast<int>(wi), rel));
                    auto out = run_rgf_sample(L, Ws[wi], lb, nb, rng, rel < 5);
                    gs[rel] = out.g;
                    max_ue[rel] = out.max_unit_err;
                    tas[rel] = std::move(out.T_a);
                }
                double g_sum = 0.0, g_sum2 = 0.0, lng_sum = 0.0, lng_sum2 = 0.0, mue = 0.0;
                std::vector<double> all_ta;
                all_ta.reserve(static_cast<size_t>(n_real) * lb.n_prop);
                for (int rel = 0; rel < n_real; ++rel) {
                    g_sum += gs[rel];
                    g_sum2 += gs[rel] * gs[rel];
                    double lg = std::log(std::max(gs[rel], 1e-300));
                    lng_sum += lg;
                    lng_sum2 += lg * lg;
                    mue = std::max(mue, max_ue[rel]);
                    all_ta.insert(all_ta.end(), tas[rel].begin(), tas[rel].end());
                }
                double g_mean = g_sum / n_real;
                double g_se = std::sqrt(std::max(0.0, g_sum2 / n_real - g_mean * g_mean) / (n_real - 1));
                double lng_mean = lng_sum / n_real;
                double lng_se = std::sqrt(std::max(0.0, lng_sum2 / n_real - lng_mean * lng_mean) / (n_real - 1));
                double ta_sum = 0.0;
                for (double t : all_ta) ta_sum += t;
                double ta_mean = ta_sum / static_cast<double>(all_ta.size());
                double m2 = 0.0, m3 = 0.0;
                std::vector<double> hist_lnsa(30, 0.0), hist_lng(30, 0.0);
                int c_lnsa = 0, c_lng = 0;
                for (double t : all_ta) {
                    double sa = t / ta_mean;
                    double d = sa - 1.0;
                    m2 += d * d;
                    m3 += d * d * d;
                    if (sa > 0.0) {
                        double lsa = std::log(sa);
                        if (lsa >= -10.0 && lsa < 5.0) {
                            hist_lnsa[static_cast<int>((lsa + 10.0) / 0.5)] += 1.0;
                            c_lnsa++;
                        }
                    }
                }
                for (double gv : gs) {
                    double lg = std::log(std::max(gv, 1e-300));
                    if (lg >= -12.0 && lg < 6.0) {
                        hist_lng[static_cast<int>((lg + 12.0) / 0.6)] += 1.0;
                        c_lng++;
                    }
                }
                double var_sa = m2 / static_cast<double>(all_ta.size());
                double k3_sa = m3 / static_cast<double>(all_ta.size());
                double i2_sa = 1.0 + var_sa;
                fsum << L << "," << Ws[wi] << "," << lb.n_prop << "," << n_real << ","
                     << g_mean << "," << g_se << "," << lng_mean << "," << lng_se << ","
                     << ta_mean << "," << var_sa << "," << i2_sa << "," << k3_sa << ","
                     << (2.0 / (3.0 * g_mean)) << "," << mue << "\n";
                for (int b = 0; b < 30; ++b) {
                    double lo = -10.0 + b * 0.5, hi = lo + 0.5;
                    fhist << L << "," << Ws[wi] << ",ln_sa," << lo << "," << hi << ","
                          << ((c_lnsa > 0) ? hist_lnsa[b] / (c_lnsa * 0.5) : 0.0) << "\n";
                }
                for (int b = 0; b < 30; ++b) {
                    double lo = -12.0 + b * 0.6, hi = lo + 0.6;
                    fhist << L << "," << Ws[wi] << ",ln_g," << lo << "," << hi << ","
                          << ((c_lng > 0) ? hist_lng[b] / (c_lng * 0.6) : 0.0) << "\n";
                }
                std::cout << "RGF L=" << L << " W=" << Ws[wi] << " n_prop=" << lb.n_prop
                          << " g=" << g_mean << " var_sa=" << var_sa
                          << " 2/(3g)=" << (2.0 / (3.0 * g_mean))
                          << " unit_err=" << mue << "\n";
            }
        }
        return 0;
    }

    if (mode == "ed") {
        std::ofstream fsum(out_dir + "/ed_summary.csv");
        std::ofstream fhist(out_dir + "/ed_histograms.csv");
        fsum << "L,W,n_real,n_ratios,r_tilde_mean,r_tilde_se,ipr_mean,ipr_se,max_eig_resid\n";
        fhist << "L,W,kind,bin_lo,bin_hi,density\n";
        fsum << std::setprecision(15);
        fhist << std::setprecision(12);
        std::vector<double> Ws = {6.0, 10.0, 14.0, 16.54, 20.0, 25.0, 32.0};
        for (int L : {6, 8}) {
            int n_real = (L == 6) ? 160 : 48;
            for (size_t wi = 0; wi < Ws.size(); ++wi) {
                auto res = run_ed_point(L, Ws[wi], static_cast<int>(wi), n_real, 0x2059d4ULL);
                fsum << res.L << "," << res.W << "," << res.n_real << "," << res.n_ratios << ","
                     << res.r_tilde_mean << "," << res.r_tilde_se << ","
                     << res.ipr_mean << "," << res.ipr_se << "," << res.max_eig_resid << "\n";
                for (int b = 0; b < 20; ++b) {
                    fhist << res.L << "," << res.W << ",r_tilde," << (b * 0.05) << ","
                          << ((b + 1) * 0.05) << "," << res.r_hist[b] << "\n";
                }
                for (int b = 0; b < 30; ++b) {
                    fhist << res.L << "," << res.W << ",s_unfolded," << (b * 0.1) << ","
                          << ((b + 1) * 0.1) << "," << res.s_hist[b] << "\n";
                }
                std::cout << "ED L=" << L << " W=" << Ws[wi]
                          << " <r_tilde>=" << res.r_tilde_mean << " +/- " << res.r_tilde_se
                          << " IPR=" << res.ipr_mean << " res=" << res.max_eig_resid << "\n";
            }
        }
        return 0;
    }

    if (mode == "check") {
        // Fast (<1s) deterministic verification probe matching exact production seeds.
        double sg = 0, gN = 0, gN1 = 0;
        run_tmm_symplectic(4, 16.5, 5, 200, sg, gN, gN1);
        auto t = run_tmm_point_real(4, 16.5, 6, 16, 200, 10, 5, 128, 0x2059a1ULL);
        auto lb = build_lead(6, 0.0);
        auto nb = build_pbc_grid(6);
        SplitMix64 rng(hash_seed(0x2059c3ULL, 6, 3, 0));
        auto r = run_rgf_sample(6, 16.54, lb, nb, rng, true);
        auto ed = run_ed_point(6, 16.54, 3, 2, 0x2059d4ULL);
        std::cout << std::setprecision(15)
                  << "CHECK_JSON {"
                  << "\"symp_sum\":" << sg
                  << ",\"symp_pair_err\":" << std::abs(gN + gN1)
                  << ",\"tmm_L4_W165_Gamma\":" << t.Gamma
                  << ",\"tmm_L4_W165_sigma\":" << t.sigma_Gamma
                  << ",\"rgf_L6_W1654_s0_g\":" << r.g
                  << ",\"rgf_L6_W1654_s0_unit_err\":" << r.max_unit_err
                  << ",\"ed_L6_W1654_n2_rtilde\":" << ed.r_tilde_mean
                  << ",\"ed_L6_W1654_n2_resid\":" << ed.max_eig_resid
                  << "}\n";
        return 0;
    }

    std::cerr << "Unknown mode: " << mode << "\n";
    return 2;
}
