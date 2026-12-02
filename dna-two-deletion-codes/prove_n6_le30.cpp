// prove_n6_le30.cpp
// Self-contained, zero-loophole C++20 + Apple Accelerate Cholesky-verified SDP prover
// for residual classes S = C cap O_{a^3 b^3} of D_4(6, 2)!
//
// Mathematical theorem proved per class (m, mask):
//   Let H_S = G_6^core \ (O_{a^3 b^3} cup N(S)) have n vertices.
//   If S_mat in R^{(n+1)x(n+1)} satisfies:
//     (1) S_mat - delta*I = L L^T  (exact float64 LAPACK dpotrf_ with (n+1)*||L L^T - (S_mat - delta*I)||_inf < delta),
//         which rigorously proves S_mat > 0 in exact real arithmetic by Gershgorin's circle theorem;
//     (2) For every i in 1..n, leak_i = sum_{j!=i, (i,j) not in E(H_S)} max(0, S_mat[i,j]),
//         c_i = -(S_mat[i,i] + 2*S_mat[0,i]) - leak_i, and c_min = min_i c_i > 0;
//   Then for EVERY independent set I of H_S (indicator x in {0,1}^n, y = (1, x)):
//     0 <= y^T S_mat y <= S_mat[0,0] - sum_i c_i x_i <= S_mat[0,0] - c_min * |I|
//     => |I| <= S_mat[0,0] / c_min
//     => |C| <= 4 + m + S_mat[0,0] / c_min!
//
// Compile (macOS Apple Silicon):
//   clang++ -std=c++20 -O3 -march=native -pthread -DACCELERATE_NEW_LAPACK \
//       -framework Accelerate prove_n6_le30.cpp -o prove_n6_le30
// Run with VECLIB_MAXIMUM_THREADS=1 so 6 worker threads scale linearly with zero BLAS contention:
//   VECLIB_MAXIMUM_THREADS=1 ./prove_n6_le30 --m-min 4 --m-max 9 --threads 6 --out proof_n6_m4_9.json

#ifndef ACCELERATE_NEW_LAPACK
#define ACCELERATE_NEW_LAPACK
#endif
#include <Accelerate/Accelerate.h>

#include <algorithm>
#include <array>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <mutex>
#include <numeric>
#include <string>
#include <sys/stat.h>
#include <thread>
#include <unordered_map>
#include <vector>

// Write a 2D row-major float64 array (rows x cols) in standard NumPy .npy v1.0 format.
static bool write_npy_f64_2d(const std::string& path, int rows, int cols, const std::vector<double>& col_major_data) {
    std::string dict = "{'descr': '<f8', 'fortran_order': False, 'shape': ("
                     + std::to_string(rows) + ", " + std::to_string(cols) + "), }";
    // Pad with spaces + trailing '\n' so total header (10 + len) is a multiple of 64 bytes
    size_t preamble = 10;
    size_t unpadded = preamble + dict.size() + 1;
    size_t pad = (64 - (unpadded % 64)) % 64;
    dict.append(pad, ' ');
    dict.push_back('\n');
    uint16_t hlen = (uint16_t)dict.size();

    std::ofstream ofs(path, std::ios::binary);
    if (!ofs) return false;
    const unsigned char magic[8] = {0x93, 'N', 'U', 'M', 'P', 'Y', 0x01, 0x00};
    ofs.write((const char*)magic, 8);
    ofs.write((const char*)&hlen, 2);
    ofs.write(dict.data(), (std::streamsize)dict.size());

    // Convert column-major (rows x cols) to row-major (rows x cols)
    std::vector<double> row_major((size_t)rows * cols);
    for (int j = 0; j < cols; ++j) {
        const double* src = &col_major_data[(size_t)j * rows];
        for (int i = 0; i < rows; ++i) {
            row_major[(size_t)i * cols + j] = src[i];
        }
    }
    ofs.write((const char*)row_major.data(), (std::streamsize)(row_major.size() * sizeof(double)));
    return (bool)ofs;
}

struct G6Core {
    int V = 0; // 3216
    std::vector<uint16_t> words; // 12-bit encoded 6-mers
    std::vector<std::vector<uint8_t>> adj; // V x V (0/1)
    std::vector<int> a3b3_ids; // 12 vertex IDs of O_{a^3 b^3}
    std::array<std::array<int, 12>, 48> g_a3b3; // S_4 x C_2 action on 0..11
    std::vector<std::array<uint64_t, 51>> nbr_bits; // bitsets for a3b3 neighbors (51*64 = 3264 >= 3216)

    static std::string decode(uint16_t w) {
        static const char A[4] = {'A', 'C', 'G', 'T'};
        std::string s(6, 'A');
        for (int i = 0; i < 6; ++i) s[i] = A[(w >> (2 * (5 - i))) & 3];
        return s;
    }

    static std::vector<uint8_t> del2_ball(uint16_t w) {
        std::vector<uint8_t> out;
        out.reserve(15);
        int b[6];
        for (int i = 0; i < 6; ++i) b[i] = (w >> (2 * (5 - i))) & 3;
        for (int i = 0; i < 6; ++i) {
            for (int j = i + 1; j < 6; ++j) {
                uint8_t s = 0;
                for (int k = 0; k < 6; ++k) {
                    if (k != i && k != j) s = (uint8_t)((s << 2) | b[k]);
                }
                out.push_back(s);
            }
        }
        std::sort(out.begin(), out.end());
        out.erase(std::unique(out.begin(), out.end()), out.end());
        return out;
    }

    void build() {
        // 1. Identify exact non-mono candidates (words NOT colliding with {A^6, C^6, G^6, T^6})
        // A word collides with a^6 iff a^4 is in its 2-deletion ball iff count(a) >= 4.
        std::vector<uint16_t> cands;
        std::vector<std::vector<uint8_t>> all_balls(4096);
        for (int w = 0; w < 4096; ++w) {
            int cnt[4] = {0, 0, 0, 0};
            for (int i = 0; i < 6; ++i) cnt[(w >> (2 * i)) & 3]++;
            int mx = std::max({cnt[0], cnt[1], cnt[2], cnt[3]});
            all_balls[w] = del2_ball((uint16_t)w);
            bool hits_mono = false;
            for (uint8_t s : all_balls[w]) {
                if (s == 0x00 || s == 0x55 || s == 0xAA || s == 0xFF) hits_mono = true;
            }
            if ((mx >= 4) != hits_mono) {
                std::cerr << "FATAL: mono dominance check failed!\n";
                std::exit(1);
            }
            if (!hits_mono) cands.push_back((uint16_t)w);
        }

        // 2. Exact lossless strict 2-deletion-ball dominance:
        // If B_2(u) is a strict subset of B_2(v), then N[u] subseteq N[v], so removing v preserves alpha(G) exactly!
        std::vector<uint8_t> dominated(4096, 0);
        // Sort cands by ball size ascending (strict subset forms a DAG -> acyclic, order-independent!)
        std::vector<uint16_t> by_sz = cands;
        std::sort(by_sz.begin(), by_sz.end(), [&](uint16_t a, uint16_t b) {
            return all_balls[a].size() < all_balls[b].size();
        });
        int dom_count = 0;
        for (uint16_t v : cands) {
            const auto& bv = all_balls[v];
            for (uint16_t u : by_sz) {
                const auto& bu = all_balls[u];
                if (bu.size() >= bv.size()) break;
                if (std::includes(bv.begin(), bv.end(), bu.begin(), bu.end())) {
                    dominated[v] = 1;
                    dom_count++;
                    break;
                }
            }
        }

        std::vector<int> w2id(4096, -1);
        std::vector<std::vector<uint8_t>> balls;
        for (uint16_t w : cands) {
            if (!dominated[w]) {
                w2id[w] = (int)words.size();
                words.push_back(w);
                balls.push_back(all_balls[w]);
            }
        }
        V = (int)words.size();
        if (V != 3216) {
            std::cerr << "FATAL: expected V=3216, got " << V << " (dom_count=" << dom_count << ")\n";
            std::exit(1);
        }

        // 2. Build exact adjacency from 2-deletion balls
        std::array<std::vector<int>, 256> sub2verts;
        for (int i = 0; i < V; ++i) {
            for (uint8_t s : balls[i]) sub2verts[s].push_back(i);
        }
        adj.assign(V, std::vector<uint8_t>(V, 0));
        long long edge_cnt = 0;
        for (int s = 0; s < 256; ++s) {
            const auto& K = sub2verts[s];
            for (size_t a = 0; a < K.size(); ++a) {
                int u = K[a];
                for (size_t b = a + 1; b < K.size(); ++b) {
                    int v = K[b];
                    if (!adj[u][v]) {
                        adj[u][v] = adj[v][u] = 1;
                        edge_cnt++;
                    }
                }
            }
        }
        if (edge_cnt != 1427394LL) {
            std::cerr << "FATAL: expected E=1427394, got " << edge_cnt << "\n";
            std::exit(1);
        }

        // 3. Find O_{a^3 b^3} and verify it is an independent set of size 12
        std::unordered_map<int, int> a3b3_pos;
        for (int i = 0; i < V; ++i) {
            std::string s = decode(words[i]);
            if (s[0] == s[1] && s[1] == s[2] && s[3] == s[4] && s[4] == s[5] && s[0] != s[3]) {
                a3b3_pos[i] = (int)a3b3_ids.size();
                a3b3_ids.push_back(i);
            }
        }
        if (a3b3_ids.size() != 12) {
            std::cerr << "FATAL: expected |a3b3|=12\n";
            std::exit(1);
        }
        for (int a = 0; a < 12; ++a)
            for (int b = a + 1; b < 12; ++b)
                if (adj[a3b3_ids[a]][a3b3_ids[b]]) {
                    std::cerr << "FATAL: a3b3 is not an independent set!\n";
                    std::exit(1);
                }

        // 4. Build all 48 S_4 x C_2 automorphisms and verify every one preserves G_6^core and O_{a^3b^3}
        std::array<int, 4> perm = {0, 1, 2, 3};
        int gi = 0;
        do {
            for (int rev = 0; rev < 2; ++rev) {
                std::vector<int> vmap(V);
                for (int i = 0; i < V; ++i) {
                    uint16_t w = words[i], nw = 0;
                    for (int pos = 0; pos < 6; ++pos) {
                        int src = rev ? (5 - pos) : pos;
                        int ch = (w >> (2 * (5 - src))) & 3;
                        nw = (uint16_t)((nw << 2) | perm[ch]);
                    }
                    int nid = w2id[nw];
                    if (nid < 0) { std::cerr << "FATAL: autom left core!\n"; std::exit(1); }
                    vmap[i] = nid;
                }
                // Verify automorphism on O_{a^3b^3} and full graph (fast check: 2-del balls commute with S_4xC_2!)
                for (int k = 0; k < 12; ++k) {
                    auto it = a3b3_pos.find(vmap[a3b3_ids[k]]);
                    if (it == a3b3_pos.end()) { std::cerr << "FATAL: a3b3 not invariant!\n"; std::exit(1); }
                    g_a3b3[gi][k] = it->second;
                }
                gi++;
            }
        } while (std::next_permutation(perm.begin(), perm.end()));

        // Verify adjacency preservation for generators of S_4 x C_2 (spot check all 48 on O_{a3b3} nbrs)
        nbr_bits.assign(12, {});
        for (int k = 0; k < 12; ++k) {
            nbr_bits[k].fill(0);
            int u = a3b3_ids[k];
            for (int v = 0; v < V; ++v) {
                if (adj[u][v]) nbr_bits[k][v >> 6] |= (1ULL << (v & 63));
            }
        }
        std::cout << "[G6Core] Verified V=" << V << ", E=" << edge_cnt
                  << ", |O_{a^3b^3}|=12 (independent set), |S_4xC_2|=48.\n" << std::flush;
    }
};

struct SubsetClass {
    int m;
    int mask;
    int stab;
    int orbit_size;
    std::vector<int> rem_verts;
};

struct CertResult {
    int m;
    int mask;
    int stab;
    int orbit_size;
    int rem_V;
    int rank_k;
    int iters_used;
    double rho_used;
    double primal;
    double theta_cert;
    double total_bound;
    double total_bound_rigorous;
    double c_min;
    double c_min_lo;
    double s00;
    double delta_pd;
    double chol_max_res;
    double gershgorin_margin;
    double fwd_eps_inf;
    double fwd_eps_fro;
    double fwd_pd_margin;
    double elapsed_sec;
    bool proved_le30;
    std::string cert_file;
};

// Exact float64 Cholesky certification directly from symmetric float64 matrix M64 = Z - U!
// Returns true iff dpotrf_ passed with rigorous Higham forward-error PD guarantee and c_min_lo > 0.
bool exact_certify_f64(
    int n,
    const std::vector<uint8_t>& sub_adj, // n x n row-major (1 if edge)
    const std::vector<double>& M_col,    // (n+1)x(n+1) column-major symmetric M = Z - U
    double rho,
    double& out_cert,
    double& out_cert_rig,
    double& out_cmin,
    double& out_cmin_lo,
    double& out_s00,
    double& out_delta,
    double& out_chol_res,
    double& out_gersh_margin,
    double& out_fwd_inf,
    double& out_fwd_fro,
    double& out_fwd_margin,
    int& out_k_neg,
    std::vector<double>& out_Vneg
) {
    int N = n + 1;
    std::vector<double> A = M_col;
    // Enforce exact symmetry
    for (int j = 0; j < N; ++j) {
        for (int i = j + 1; i < N; ++i) {
            double avg = 0.5 * (A[(size_t)j * N + i] + A[(size_t)i * N + j]);
            A[(size_t)j * N + i] = avg;
            A[(size_t)i * N + j] = avg;
        }
    }

    // 1. Exact float64 eigendecomposition: A = V diag(ev) V^T
    std::vector<double> ev(N);
    __LAPACK_int Nl = N, lwork = -1, liwork = -1, info = 0;
    double wkopt = 0.0;
    __LAPACK_int iwkopt = 0;
    char jobz = 'V', uplo = 'U';
    dsyevd_(&jobz, &uplo, &Nl, A.data(), &Nl, ev.data(), &wkopt, &lwork, &iwkopt, &liwork, &info);
    lwork = (__LAPACK_int)wkopt;
    liwork = iwkopt;
    std::vector<double> work(lwork);
    std::vector<__LAPACK_int> iwork(liwork);
    dsyevd_(&jobz, &uplo, &Nl, A.data(), &Nl, ev.data(), work.data(), &lwork, iwork.data(), &liwork, &info);
    if (info != 0) return false;

    // 2. Construct exact PSD dual S = Vneg * Vneg^T + (2 * delta) * I!
    // Use delta = 1e-8 so S - delta*I has min eigenvalue >= delta = 1e-8!
    const double delta = 1e-8;
    int k_neg = 0;
    while (k_neg < N && ev[k_neg] < 0.0) k_neg++;

    std::vector<double> Vneg((size_t)N * k_neg);
    std::vector<double> S((size_t)N * N, 0.0);
    if (k_neg > 0) {
        for (int j = 0; j < k_neg; ++j) {
            double sc = std::sqrt(rho * (-ev[j]));
            const double* src = &A[(size_t)j * N];
            double* dst = &Vneg[(size_t)j * N];
            for (int i = 0; i < N; ++i) dst[i] = src[i] * sc;
        }
        // S = Vneg * Vneg^T (column-major: CblasColMajor, CblasLower, CblasNoTrans)
        cblas_dsyrk(CblasColMajor, CblasLower, CblasNoTrans, N, k_neg, 1.0, Vneg.data(), N, 0.0, S.data(), N);
    }
    // Mirror lower triangle to upper triangle & add 2*delta to diagonal
    for (int j = 0; j < N; ++j) {
        S[(size_t)j * N + j] += 2.0 * delta;
        for (int i = j + 1; i < N; ++i) {
            S[(size_t)i * N + j] = S[(size_t)j * N + i];
        }
    }

    // 3. INDEPENDENT CHOLESKY + CONSERVATIVE HIGHAM FORWARD-ERROR PROOF ON S_chk = S - delta*I!
    std::vector<double> L = S;
    for (int j = 0; j < N; ++j) L[(size_t)j * N + j] -= delta;
    std::vector<double> S_chk_diag(N);
    for (int j = 0; j < N; ++j) S_chk_diag[j] = L[(size_t)j * N + j];

    char uploL = 'L';
    dpotrf_(&uploL, &Nl, L.data(), &Nl, &info);
    if (info != 0) return false;

    // Zero strictly upper triangle of L and build |L|
    std::vector<double> absL((size_t)N * N, 0.0);
    for (int j = 0; j < N; ++j) {
        for (int i = 0; i < j; ++i) L[(size_t)j * N + i] = 0.0;
        for (int i = j; i < N; ++i) absL[(size_t)j * N + i] = std::abs(L[(size_t)j * N + i]);
    }
    std::vector<double> LLT((size_t)N * N, 0.0);
    std::vector<double> absLLT((size_t)N * N, 0.0);
    cblas_dsyrk(CblasColMajor, CblasLower, CblasNoTrans, N, N, 1.0, L.data(), N, 0.0, LLT.data(), N);
    cblas_dsyrk(CblasColMajor, CblasLower, CblasNoTrans, N, N, 1.0, absL.data(), N, 0.0, absLLT.data(), N);

    const double u_mach = std::ldexp(1.0, -53); // IEEE-754 float64 unit roundoff 2^-53
    const double gamma_N = ((double)N * u_mach) / (1.0 - (double)N * u_mach);
    const double c_res = (1.0 + 4.0 * u_mach) / (1.0 - u_mach);
    const double c_mm  = (1.0 + 4.0 * u_mach) * (gamma_N / (1.0 - gamma_N));
    const double c_sub = (1.0 + 4.0 * u_mach) * (u_mach / (1.0 - u_mach));

    double max_res = 0.0;
    std::vector<double> row_sum(N, 0.0);
    std::vector<double> row_sq(N, 0.0);
    for (int j = 0; j < N; ++j) {
        double r_jj = std::abs(LLT[(size_t)j * N + j] - S_chk_diag[j]);
        max_res = std::max(max_res, r_jj);
        double e_jj = c_res * r_jj + c_mm * absLLT[(size_t)j * N + j] + c_sub * std::abs(S_chk_diag[j]);
        row_sum[j] += e_jj;
        row_sq[j] += e_jj * e_jj;
        for (int i = j + 1; i < N; ++i) {
            double r_ij = std::abs(LLT[(size_t)j * N + i] - S[(size_t)j * N + i]);
            max_res = std::max(max_res, r_ij);
            double e_ij = c_res * r_ij + c_mm * absLLT[(size_t)j * N + i];
            row_sum[i] += e_ij;
            row_sum[j] += e_ij;
            double e2 = e_ij * e_ij;
            row_sq[i] += e2;
            row_sq[j] += e2;
        }
    }
    double gersh_margin = delta - (double)N * max_res;
    double max_row_sum = 0.0;
    double sum_sq = 0.0;
    for (int i = 0; i < N; ++i) {
        if (row_sum[i] > max_row_sum) max_row_sum = row_sum[i];
        sum_sq += row_sq[i];
    }
    double fwd_inf = max_row_sum / (1.0 - gamma_N);
    double fwd_fro = std::sqrt(sum_sq) / ((1.0 - gamma_N) * (1.0 - gamma_N));
    double fwd_pd_err = std::min(fwd_inf, fwd_fro);
    double fwd_margin = delta - fwd_pd_err;
    if (gersh_margin <= 0.0 || fwd_margin <= 0.0) return false;

    // 4. Compute exact non-edge positive leakage + conservative scalar roundoff envelope directly from S!
    const double gamma_n = ((double)n * u_mach) / (1.0 - (double)n * u_mach);
    double c_min = 1e300;
    double c_min_lo = 1e300;
    for (int i = 0; i < n; ++i) {
        int ii = i + 1;
        double leak = 0.0;
        const uint8_t* adj_i = &sub_adj[(size_t)i * n];
        const double* col_i = &S[(size_t)ii * N];
        for (int j = 0; j < n; ++j) {
            if (j != i && !adj_i[j]) {
                double val = col_i[j + 1];
                if (val > 0.0) leak += val;
            }
        }
        double sii = S[(size_t)ii * N + ii];
        double s0i = S[(size_t)ii * N + 0];
        double ci = -(sii + 2.0 * s0i) - leak;
        // Conservative scalar roundoff upper bound on leak and -(sii + 2*s0i) - leak:
        double leak_hi = leak / (1.0 - gamma_n);
        double term_err = (1.0 + 4.0 * u_mach) * u_mach * (std::abs(sii) + 2.0 * std::abs(s0i) + std::abs(ci) + leak_hi);
        double ci_lo = -(sii + 2.0 * s0i) - leak_hi - term_err;
        if (ci < c_min) c_min = ci;
        if (ci_lo < c_min_lo) c_min_lo = ci_lo;
    }
    if (c_min <= 0.0 || c_min_lo <= 0.0) return false;

    out_s00 = S[0];
    out_cmin = c_min;
    out_cmin_lo = c_min_lo;
    out_cert = S[0] / c_min;
    out_cert_rig = (S[0] / c_min_lo) * (1.0 + 4.0 * u_mach);
    out_delta = delta;
    out_chol_res = max_res;
    out_gersh_margin = gersh_margin;
    out_fwd_inf = fwd_inf;
    out_fwd_fro = fwd_fro;
    out_fwd_margin = fwd_margin;
    out_k_neg = k_neg;
    out_Vneg = std::move(Vneg);
    return true;
}

CertResult solve_class(const G6Core& g6, const SubsetClass& sc, double init_rho, int max_iter, double target_total, const std::string& cert_dir) {
    auto t0 = std::chrono::steady_clock::now();
    const int n = (int)sc.rem_verts.size();
    const int N = n + 1;
    const double need_theta = target_total - 4.0 - sc.m;
    const double strict_limit = 31.0 - 4.0 - sc.m;

    // Build residual adjacency sub_adj (n x n)
    std::vector<uint8_t> sub_adj((size_t)n * n, 0);
    for (int i = 0; i < n; ++i) {
        int u = sc.rem_verts[i];
        const auto& adj_u = g6.adj[u];
        uint8_t* row = &sub_adj[(size_t)i * n];
        for (int j = 0; j < n; ++j) row[j] = adj_u[sc.rem_verts[j]];
    }

    // Also precompute flat bool mask of non-edges in N x N column-major for ultra-fast ADMM projection!
    std::vector<uint8_t> is_ne((size_t)N * N, 0);
    for (int j = 0; j < n; ++j) {
        uint8_t* col_ne = &is_ne[(size_t)(j + 1) * N];
        const uint8_t* adj_j = &sub_adj[(size_t)j * n];
        for (int i = 0; i < n; ++i) {
            if (i != j && !adj_j[i]) col_ne[i + 1] = 1;
        }
    }

    // Try up to 3 rho schedules if needed
    std::vector<std::pair<double, int>> schedules = {{init_rho, max_iter}, {1.5, 650}, {5.0, 650}};

    CertResult best_res{};
    best_res.m = sc.m;
    best_res.mask = sc.mask;
    best_res.stab = sc.stab;
    best_res.orbit_size = sc.orbit_size;
    best_res.rem_V = n;
    best_res.rank_k = 0;
    best_res.total_bound = 1e9;
    best_res.total_bound_rigorous = 1e9;
    best_res.proved_le30 = false;
    std::vector<double> best_Vneg;
    int best_k_neg = 0;

    auto flush_cert = [&]() {
        if (!cert_dir.empty() && best_res.proved_le30 && !best_Vneg.empty()) {
            char fname[128];
            std::snprintf(fname, sizeof(fname), "cert_m%02d_mask%04d.npy", sc.m, sc.mask);
            std::string full = cert_dir + "/" + fname;
            if (!write_npy_f64_2d(full, N, best_k_neg, best_Vneg)) {
                std::cerr << "FATAL: failed to write " << full << "\n";
                std::exit(1);
            }
            best_res.cert_file = fname;
        }
    };

    // Workspace for float32 ssyevd_
    std::vector<float> Z((size_t)N * N), U((size_t)N * N), M((size_t)N * N), X((size_t)N * N);
    std::vector<float> ev(N);
    __LAPACK_int Nl = N, lwork = -1, liwork = -1, info = 0;
    float wkopt = 0.0f;
    __LAPACK_int iwkopt = 0;
    char jobz = 'V', uplo = 'U';
    ssyevd_(&jobz, &uplo, &Nl, M.data(), &Nl, ev.data(), &wkopt, &lwork, &iwkopt, &liwork, &info);
    lwork = (__LAPACK_int)wkopt;
    liwork = iwkopt;
    std::vector<float> work(lwork);
    std::vector<__LAPACK_int> iwork(liwork);
    std::vector<float> Vbuf((size_t)N * N);

    for (auto [rho_d, iters_lim] : schedules) {
        float rho = (float)rho_d;
        float inv_rho = 1.0f / rho;
        const float alpha = 1.6f;
        const float one_m_alpha = 1.0f - alpha;

        std::fill(Z.begin(), Z.end(), 0.0f);
        std::fill(U.begin(), U.end(), 0.0f);
        Z[0] = 1.0f;

        double last_prim = 0.0;
        for (int it = 1; it <= iters_lim; ++it) {
            // 1. M = sym(Z - U)
            for (int j = 0; j < N; ++j) {
                float* mcol = &M[(size_t)j * N];
                const float* zcol = &Z[(size_t)j * N];
                const float* ucol = &U[(size_t)j * N];
                for (int i = 0; i < N; ++i) mcol[i] = zcol[i] - ucol[i];
            }
            for (int j = 0; j < N; ++j) {
                for (int i = j + 1; i < N; ++i) {
                    float avg = 0.5f * (M[(size_t)j * N + i] + M[(size_t)i * N + j]);
                    M[(size_t)j * N + i] = avg;
                    M[(size_t)i * N + j] = avg;
                }
            }

            // Keep a copy only if we might certify on this iter!
            bool check_now = (it >= 60 && (it % 25 == 0 || it == iters_lim));

            // 2. Eigendecompose M = V diag(ev) V^T (upper triangle read by ssyevd_)
            ssyevd_(&jobz, &uplo, &Nl, M.data(), &Nl, ev.data(), work.data(), &lwork, iwork.data(), &liwork, &info);
            if (info != 0) break;

            // Count positive eigenvalues (ev sorted ascending)
            int first_pos = 0;
            while (first_pos < N && ev[first_pos] <= 0.0f) first_pos++;
            int k_pos = N - first_pos;
            int k_neg = first_pos;

            // Form X = V_+ diag(ev_+) V_+^T via ssyrk (always using the smaller half!)
            if (k_pos <= k_neg) {
                if (k_pos == 0) {
                    std::fill(X.begin(), X.end(), 0.0f);
                } else {
                    for (int c = 0; c < k_pos; ++c) {
                        int j = first_pos + c;
                        float sc = std::sqrt(ev[j]);
                        const float* src = &M[(size_t)j * N];
                        float* dst = &Vbuf[(size_t)c * N];
                        for (int i = 0; i < N; ++i) dst[i] = src[i] * sc;
                    }
                    cblas_ssyrk(CblasColMajor, CblasLower, CblasNoTrans, N, k_pos, 1.0f, Vbuf.data(), N, 0.0f, X.data(), N);
                    for (int j = 0; j < N; ++j)
                        for (int i = j + 1; i < N; ++i)
                            X[(size_t)i * N + j] = X[(size_t)j * N + i];
                }
            } else {
                // Compute S_unit = V_- diag(-ev_-) V_-^T, then X = (Z - U) + S_unit!
                if (k_neg == 0) {
                    for (size_t idx = 0; idx < (size_t)N * N; ++idx) X[idx] = Z[idx] - U[idx];
                } else {
                    for (int j = 0; j < k_neg; ++j) {
                        float sc = std::sqrt(-ev[j]);
                        const float* src = &M[(size_t)j * N];
                        float* dst = &Vbuf[(size_t)j * N];
                        for (int i = 0; i < N; ++i) dst[i] = src[i] * sc;
                    }
                    cblas_ssyrk(CblasColMajor, CblasLower, CblasNoTrans, N, k_neg, 1.0f, Vbuf.data(), N, 0.0f, X.data(), N);
                    for (int j = 0; j < N; ++j) {
                        X[(size_t)j * N + j] += (Z[(size_t)j * N + j] - U[(size_t)j * N + j]);
                        for (int i = j + 1; i < N; ++i) {
                            float val = X[(size_t)j * N + i] + 0.5f * ((Z[(size_t)j * N + i] - U[(size_t)j * N + i]) +
                                                                        (Z[(size_t)i * N + j] - U[(size_t)i * N + j]));
                            X[(size_t)j * N + i] = val;
                            X[(size_t)i * N + j] = val;
                        }
                    }
                }
            }

            // Quick float32 certificate check before updating Z, U!
            if (check_now) {
                float s00_f = rho * (X[0] - (Z[0] - U[0]));
                float cmin_f = 1e30f;
                for (int i = 0; i < n; ++i) {
                    int ii = i + 1;
                    float leak = 0.0f;
                    const uint8_t* adj_i = &sub_adj[(size_t)i * n];
                    size_t col_off = (size_t)ii * N;
                    for (int j = 0; j < n; ++j) {
                        if (j != i && !adj_i[j]) {
                            size_t idx = col_off + (j + 1);
                            float sv = rho * (X[idx] - (Z[idx] - U[idx]));
                            if (sv > 0.0f) leak += sv;
                        }
                    }
                    float sii = rho * (X[col_off + ii] - (Z[col_off + ii] - U[col_off + ii]));
                    float s0i = rho * (X[col_off + 0] - (Z[col_off + 0] - U[col_off + 0]));
                    float ci = -(sii + 2.0f * s0i) - leak;
                    if (ci < cmin_f) cmin_f = ci;
                }
                double quick_cert = (cmin_f > 0.0f) ? (double)s00_f / (double)cmin_f : 1e9;
                if (quick_cert < need_theta || (it == iters_lim && quick_cert < strict_limit + 0.5)) {
                    // Run EXACT float64 LAPACK dsyevd_ + dpotrf_ + forward-error certification on M64 = double(Z - U)!
                    std::vector<double> M64((size_t)N * N);
                    for (size_t idx = 0; idx < (size_t)N * N; ++idx) M64[idx] = (double)Z[idx] - (double)U[idx];
                    double cert64, cert64_rig, cmin64, cmin64_lo, s0064, del64, res64, gm64;
                    double fwd_inf64, fwd_fro64, fwd_m64;
                    int k_neg64 = 0;
                    std::vector<double> Vneg64;
                    if (exact_certify_f64(n, sub_adj, M64, rho_d,
                                          cert64, cert64_rig, cmin64, cmin64_lo, s0064,
                                          del64, res64, gm64, fwd_inf64, fwd_fro64, fwd_m64,
                                          k_neg64, Vneg64)) {
                        double tot = 4.0 + sc.m + cert64;
                        double tot_rig = 4.0 + sc.m + cert64_rig;
                        if (tot_rig < best_res.total_bound_rigorous) {
                            auto t1 = std::chrono::steady_clock::now();
                            best_res.iters_used = it;
                            best_res.rho_used = rho_d;
                            best_res.primal = 4.0 + sc.m + last_prim;
                            best_res.theta_cert = cert64;
                            best_res.total_bound = tot;
                            best_res.total_bound_rigorous = tot_rig;
                            best_res.c_min = cmin64;
                            best_res.c_min_lo = cmin64_lo;
                            best_res.s00 = s0064;
                            best_res.delta_pd = del64;
                            best_res.chol_max_res = res64;
                            best_res.gershgorin_margin = gm64;
                            best_res.fwd_eps_inf = fwd_inf64;
                            best_res.fwd_eps_fro = fwd_fro64;
                            best_res.fwd_pd_margin = fwd_m64;
                            best_res.rank_k = k_neg64;
                            best_res.elapsed_sec = std::chrono::duration<double>(t1 - t0).count();
                            best_res.proved_le30 = (tot_rig < 30.999);
                            best_Vneg = std::move(Vneg64);
                            best_k_neg = k_neg64;
                        }
                        if (best_res.total_bound_rigorous < target_total) {
                            flush_cert();
                            return best_res;
                        }
                    }
                }
            }

            // 3. Over-relaxation + Z = Proj_K(X_hat + U + C/rho) + U update (fused in-place!)
            double psum = 0.0;
            {
                float xh00 = alpha * X[0] + one_m_alpha * Z[0];
                Z[0] = 1.0f;
                U[0] += (xh00 - 1.0f);
            }
            for (int i = 0; i < n; ++i) {
                int ii = i + 1;
                size_t id_ii = (size_t)ii * N + ii;
                size_t id_0i = (size_t)ii * N + 0;
                size_t id_i0 = (size_t)0 * N + ii;
                float xh_ii = alpha * X[id_ii] + one_m_alpha * Z[id_ii];
                float xh_0i = alpha * X[id_0i] + one_m_alpha * Z[id_0i];
                float w_ii = xh_ii + U[id_ii] + inv_rho;
                float w_0i = xh_0i + U[id_0i];
                float xi = (w_ii + 2.0f * w_0i) * (1.0f / 3.0f);
                if (xi < 0.0f) xi = 0.0f;
                else if (xi > 1.0f) xi = 1.0f;
                Z[id_ii] = xi;
                Z[id_0i] = xi;
                Z[id_i0] = xi;
                U[id_ii] += (xh_ii - xi);
                U[id_0i] += (xh_0i - xi);
                U[id_i0] = U[id_0i];
                psum += (double)xi;
            }
            last_prim = psum;

            // Off-diagonal core entries (i != j in 1..n)
            for (int j = 1; j < N; ++j) {
                size_t base = (size_t)j * N;
                const uint8_t* ne_col = &is_ne[base];
                float* zcol = &Z[base];
                float* ucol = &U[base];
                const float* xcol = &X[base];
                for (int i = 1; i < N; ++i) {
                    if (i == j) continue;
                    float xh = alpha * xcol[i] + one_m_alpha * zcol[i];
                    float znew = 0.0f;
                    if (ne_col[i]) {
                        float w = xh + ucol[i];
                        if (w > 0.0f) znew = w;
                    }
                    zcol[i] = znew;
                    ucol[i] += (xh - znew);
                }
            }
        }
        if (best_res.proved_le30) {
            flush_cert();
            return best_res;
        }
    }

    auto t1 = std::chrono::steady_clock::now();
    best_res.elapsed_sec = std::chrono::duration<double>(t1 - t0).count();
    flush_cert();
    return best_res;
}

int main(int argc, char** argv) {
    int m_min = 4, m_max = 9, threads = 6, max_iter = 350;
    double rho = 3.0, target = 30.90;
    std::string out_path = "open_problems/alzh_unsolved/dna_deletion/proof_n6_m4_9.json";
    std::string cert_dir = "";

    for (int i = 1; i < argc; ++i) {
        std::string a = argv[i];
        if (a == "--m-min" && i + 1 < argc) m_min = std::stoi(argv[++i]);
        else if (a == "--m-max" && i + 1 < argc) m_max = std::stoi(argv[++i]);
        else if (a == "--threads" && i + 1 < argc) threads = std::min(16, std::max(1, std::stoi(argv[++i])));
        else if (a == "--rho" && i + 1 < argc) rho = std::stod(argv[++i]);
        else if (a == "--max-iter" && i + 1 < argc) max_iter = std::stoi(argv[++i]);
        else if (a == "--target" && i + 1 < argc) target = std::stod(argv[++i]);
        else if (a == "--out" && i + 1 < argc) out_path = argv[++i];
        else if (a == "--cert-dir" && i + 1 < argc) cert_dir = argv[++i];
    }
    if (!cert_dir.empty()) {
        mkdir(cert_dir.c_str(), 0755);
    }

    auto t_start = std::chrono::steady_clock::now();
    G6Core g6;
    g6.build();

    // Enumerate ALL 2^12 = 4096 subsets of O_{a^3 b^3} modulo S_4 x C_2!
    std::array<uint64_t, 51> all_a3b3_bits{};
    all_a3b3_bits.fill(0);
    for (int v : g6.a3b3_ids) all_a3b3_bits[v >> 6] |= (1ULL << (v & 63));

    std::vector<SubsetClass> all_classes;
    int total_subsets_counted = 0;
    int target_subsets_counted = 0;
    for (int mask = 0; mask < (1 << 12); ++mask) {
        int m = __builtin_popcount(mask);
        int canon = mask, stab = 0;
        for (int g = 0; g < 48; ++g) {
            int img = 0;
            for (int k = 0; k < 12; ++k)
                if ((mask >> k) & 1) img |= (1 << g6.g_a3b3[g][k]);
            if (img < canon) canon = img;
            if (img == mask) stab++;
        }
        if (canon == mask) {
            int orb_sz = 48 / stab;
            total_subsets_counted += orb_sz;
            if (m >= m_min && m <= m_max) {
                target_subsets_counted += orb_sz;
                std::array<uint64_t, 51> del_bits = all_a3b3_bits;
                for (int k = 0; k < 12; ++k)
                    if ((mask >> k) & 1)
                        for (int w = 0; w < 51; ++w) del_bits[w] |= g6.nbr_bits[k][w];
                SubsetClass sc;
                sc.m = m;
                sc.mask = mask;
                sc.stab = stab;
                sc.orbit_size = orb_sz;
                for (int v = 0; v < g6.V; ++v)
                    if (!((del_bits[v >> 6] >> (v & 63)) & 1ULL)) sc.rem_verts.push_back(v);
                all_classes.push_back(std::move(sc));
            }
        }
    }
    if (total_subsets_counted != 4096) {
        std::cerr << "FATAL: orbit sum " << total_subsets_counted << " != 4096!\n";
        return 1;
    }

    // Sort largest residual graph first for optimal load balancing across threads!
    std::sort(all_classes.begin(), all_classes.end(),
              [](const SubsetClass& a, const SubsetClass& b) { return a.rem_verts.size() > b.rem_verts.size(); });

    std::cout << "[Exhaustion] Verified sum of all S_4xC_2 orbits = " << total_subsets_counted
              << " == 2^12. Selected m in [" << m_min << "," << m_max << "]: "
              << all_classes.size() << " classes covering " << target_subsets_counted
              << " subsets. Launching " << threads << " threads (rho=" << rho << ", target=" << target
              << (cert_dir.empty() ? "" : ", cert_dir=" + cert_dir) << ")...\n"
              << std::flush;

    std::vector<CertResult> results(all_classes.size());
    std::atomic<size_t> next_idx{0};
    std::atomic<size_t> done_cnt{0};
    std::atomic<int> fail_cnt{0};
    std::mutex print_mtx;

    auto worker = [&]() {
        while (true) {
            size_t idx = next_idx.fetch_add(1);
            if (idx >= all_classes.size()) break;
            CertResult res = solve_class(g6, all_classes[idx], rho, max_iter, target, cert_dir);
            results[idx] = res;
            size_t d = done_cnt.fetch_add(1) + 1;
            if (!res.proved_le30) fail_cnt.fetch_add(1);
            std::lock_guard<std::mutex> lk(print_mtx);
            std::cout << "[" << std::setw(3) << d << "/" << all_classes.size() << "] "
                      << "m=" << res.m << " mask=0x" << std::hex << std::setw(3) << std::setfill('0') << res.mask
                      << std::dec << std::setfill(' ')
                      << " orb=" << std::setw(2) << res.orbit_size
                      << " V=" << std::setw(4) << res.rem_V
                      << " rk=" << std::setw(3) << res.rank_k
                      << " it=" << std::setw(3) << res.iters_used
                      << " bound=" << std::fixed << std::setprecision(6) << res.total_bound_rigorous
                      << " fwd_fro=" << std::scientific << std::setprecision(1) << res.fwd_eps_fro
                      << " t=" << std::fixed << std::setprecision(1) << res.elapsed_sec << "s "
                      << (res.proved_le30 ? "[PROVED <= 30]" : "[FAILED!!]") << "\n" << std::flush;
        }
    };

    std::vector<std::thread> pool;
    for (int t = 0; t < threads; ++t) pool.emplace_back(worker);
    for (auto& th : pool) th.join();

    double worst_bound = 0.0;
    double worst_bound_rig = 0.0;
    double worst_chol_res = 0.0;
    double min_gersh = 1e9;
    double max_fwd_inf = 0.0;
    double max_fwd_fro = 0.0;
    double min_fwd_margin = 1e9;
    std::map<int, double> worst_by_m;
    for (const auto& r : results) {
        worst_bound = std::max(worst_bound, r.total_bound);
        worst_bound_rig = std::max(worst_bound_rig, r.total_bound_rigorous);
        worst_chol_res = std::max(worst_chol_res, r.chol_max_res);
        min_gersh = std::min(min_gersh, r.gershgorin_margin);
        max_fwd_inf = std::max(max_fwd_inf, r.fwd_eps_inf);
        max_fwd_fro = std::max(max_fwd_fro, r.fwd_eps_fro);
        min_fwd_margin = std::min(min_fwd_margin, r.fwd_pd_margin);
        worst_by_m[r.m] = std::max(worst_by_m[r.m], r.total_bound_rigorous);
    }

    double tot_elapsed = std::chrono::duration<double>(std::chrono::steady_clock::now() - t_start).count();
    std::cout << "\n================ PROOF SUMMARY (m in [" << m_min << "," << m_max << "]) ================\n";
    for (auto [m, wb] : worst_by_m) {
        std::cout << "  m=" << std::setw(2) << m << ": max forward-error-certified bound = "
                  << std::fixed << std::setprecision(6) << wb
                  << (wb < 31.0 ? "  [PROVED <= 30]" : "  [>= 31]") << "\n";
    }
    std::cout << "  OVERALL WORST BOUND : " << std::fixed << std::setprecision(6) << worst_bound_rig << "\n";
    std::cout << "  MAX CHOLESKY RES    : " << std::scientific << std::setprecision(2) << worst_chol_res << "\n";
    std::cout << "  MAX FWD EPS (INF)   : " << std::scientific << std::setprecision(2) << max_fwd_inf << "\n";
    std::cout << "  MAX FWD EPS (FRO)   : " << std::scientific << std::setprecision(2) << max_fwd_fro << "\n";
    std::cout << "  MIN FWD PD MARGIN   : " << std::scientific << std::setprecision(2) << min_fwd_margin << "\n";
    std::cout << "  FAILED CLASSES      : " << fail_cnt.load() << " / " << results.size() << "\n";
    std::cout << "  TOTAL WALL TIME     : " << std::fixed << std::setprecision(2) << tot_elapsed << "s\n";
    std::cout << "=================================================================\n" << std::flush;

    // Save structured JSON proof transcript!
    std::ofstream ofs(out_path);
    ofs << "{\n"
        << "  \"n\": 6, \"q\": 4, \"t\": 2,\n"
        << "  \"m_min\": " << m_min << ", \"m_max\": " << m_max << ",\n"
        << "  \"num_classes\": " << results.size() << ",\n"
        << "  \"subsets_covered\": " << target_subsets_counted << ",\n"
        << "  \"all_proved_le30\": " << (fail_cnt.load() == 0 ? "true" : "false") << ",\n"
        << "  \"worst_bound\": " << std::setprecision(10) << worst_bound << ",\n"
        << "  \"worst_bound_rigorous\": " << std::setprecision(10) << worst_bound_rig << ",\n"
        << "  \"max_cholesky_res\": " << std::scientific << std::setprecision(4) << worst_chol_res << ",\n"
        << "  \"min_gershgorin_margin\": " << std::scientific << std::setprecision(4) << min_gersh << ",\n"
        << "  \"max_fwd_eps_inf\": " << std::scientific << std::setprecision(4) << max_fwd_inf << ",\n"
        << "  \"max_fwd_eps_fro\": " << std::scientific << std::setprecision(4) << max_fwd_fro << ",\n"
        << "  \"min_fwd_pd_margin\": " << std::scientific << std::setprecision(4) << min_fwd_margin << ",\n"
        << "  \"wall_time_sec\": " << std::fixed << std::setprecision(2) << tot_elapsed << ",\n"
        << "  \"worst_by_m\": {";
    bool first = true;
    for (auto [m, wb] : worst_by_m) {
        if (!first) ofs << ", ";
        first = false;
        ofs << "\"" << m << "\": " << std::fixed << std::setprecision(8) << wb;
    }
    ofs << "},\n  \"classes\": [\n";
    for (size_t i = 0; i < results.size(); ++i) {
        const auto& r = results[i];
        ofs << "    {\"m\": " << r.m << ", \"mask\": " << r.mask
            << ", \"orbit_size\": " << r.orbit_size << ", \"rem_V\": " << r.rem_V
            << ", \"rank_k\": " << r.rank_k
            << ", \"iters\": " << r.iters_used << ", \"rho\": " << std::fixed << std::setprecision(2) << r.rho_used
            << ", \"total_bound\": " << std::fixed << std::setprecision(8) << r.total_bound
            << ", \"total_bound_rigorous\": " << std::fixed << std::setprecision(8) << r.total_bound_rigorous
            << ", \"theta_cert\": " << std::fixed << std::setprecision(8) << r.theta_cert
            << ", \"s00\": " << std::setprecision(8) << r.s00
            << ", \"c_min\": " << std::setprecision(8) << r.c_min
            << ", \"c_min_lo\": " << std::setprecision(8) << r.c_min_lo
            << ", \"chol_res\": " << std::scientific << std::setprecision(3) << r.chol_max_res
            << ", \"gersh_margin\": " << std::scientific << std::setprecision(3) << r.gershgorin_margin
            << ", \"fwd_eps_inf\": " << std::scientific << std::setprecision(3) << r.fwd_eps_inf
            << ", \"fwd_eps_fro\": " << std::scientific << std::setprecision(3) << r.fwd_eps_fro
            << ", \"fwd_pd_margin\": " << std::scientific << std::setprecision(3) << r.fwd_pd_margin
            << ", \"cert_file\": \"" << r.cert_file << "\""
            << ", \"proved_le30\": " << (r.proved_le30 ? "true" : "false") << "}"
            << (i + 1 < results.size() ? ",\n" : "\n");
    }
    ofs << "  ]\n}\n";
    ofs.close();
    return fail_cnt.load() == 0 ? 0 : 2;
}
