// High-performance multithreaded C++20 Universal Hitting Set (UHS) optimizer (V4)
// Upgrades over V3:
//   - Independent Multi-Basin exploration (prevents all threads getting trapped in one basin!)
//   - Dynamic Violation Weighting (NuMVC-style vertex weights bumped on stalls to escape deep minima!)
//   - Necklace-Cluster Ruin-and-Recreate Exact BnB (ruins whole nearby necklaces + free extras!)
//   - Adaptive Unlocked Variable-Size Single-Flip SA + Fixed-Cardinality Tournament Tabu/SA
//   - Exact Mykkeltveit decycling init (100% acyclic for all sigma >= 2, k >= 1)
//
// Compile: clang++ -std=c++20 -O3 -march=native -pthread uhs_opt.cpp -o uhs_opt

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
#include <iostream>
#include <mutex>
#include <numeric>
#include <queue>
#include <random>
#include <sstream>
#include <string>
#include <thread>
#include <vector>

using namespace std;

struct Graph {
    int sigma;
    int k;
    int w;
    int n;
    int mod;
    vector<array<int, 4>> out_adj;
    vector<array<int, 4>> in_adj;
    vector<uint8_t> is_loop;
    vector<vector<int>> necklaces;
    vector<int> neck_id;
    vector<vector<int>> neck_adj;
    vector<string> kmers;
    string alph;

    Graph(int s, int kk, int ww) : sigma(s), k(kk), w(ww) {
        n = 1;
        for (int i = 0; i < k; ++i) n *= sigma;
        mod = n / sigma;
        alph = (sigma == 4) ? "ACGT" : "0123456789";

        out_adj.resize(n);
        in_adj.resize(n);
        is_loop.assign(n, 0);
        neck_id.assign(n, -1);
        kmers.resize(n);

        for (int u = 0; u < n; ++u) {
            int base = (u % mod) * sigma;
            for (int c = 0; c < sigma; ++c) {
                int v = base + c;
                out_adj[u][c] = v;
                if (u == v) is_loop[u] = 1;
            }
            int prefix = u / sigma;
            for (int c = 0; c < sigma; ++c) {
                int p = c * mod + prefix;
                in_adj[u][c] = p;
            }
            string str(k, '0');
            int x = u;
            for (int i = k - 1; i >= 0; --i) {
                str[i] = alph[x % sigma];
                x /= sigma;
            }
            kmers[u] = str;
        }

        vector<uint8_t> vis(n, 0);
        for (int u = 0; u < n; ++u) {
            if (!vis[u]) {
                int id = (int)necklaces.size();
                vector<int> cyc;
                int cur = u;
                while (!vis[cur]) {
                    vis[cur] = 1;
                    neck_id[cur] = id;
                    cyc.push_back(cur);
                    int first = cur / mod;
                    cur = (cur % mod) * sigma + first;
                }
                necklaces.push_back(std::move(cyc));
            }
        }
        int M = (int)necklaces.size();
        neck_adj.resize(M);
        for (int u = 0; u < n; ++u) {
            int nu = neck_id[u];
            for (int c = 0; c < sigma; ++c) {
                int nv = neck_id[out_adj[u][c]];
                if (nv != nu) {
                    neck_adj[nu].push_back(nv);
                    neck_adj[nv].push_back(nu);
                }
            }
        }
        for (int i = 0; i < M; ++i) {
            sort(neck_adj[i].begin(), neck_adj[i].end());
            neck_adj[i].erase(unique(neck_adj[i].begin(), neck_adj[i].end()), neck_adj[i].end());
        }
    }
};

struct EvalResult {
    bool valid = false;
    bool acyclic = false;
    int cyc_nodes = 0;
    int cyc_edges = 0;
    int viol_nodes = 0;
    int viol_edges = 0;
    int max_walk = 0;
    int64_t excess_sum = 0;
    int64_t energy = 0;
};

struct Evaluator {
    const Graph& g;
    int n, sigma, w;

    vector<int> dfn, low, scc_id, stk;
    vector<uint8_t> on_stk, in_cyc;
    vector<int> indeg, q, topo, fwd, bwd;
    vector<int> viol_list;
    vector<int> viol_score;
    vector<int> dyn_wt; // Dynamic NuMVC-style breakout weights!
    vector<pair<int, int>> call_stk;

    explicit Evaluator(const Graph& gg)
        : g(gg), n(gg.n), sigma(gg.sigma), w(gg.w),
          dfn(n), low(n), scc_id(n), on_stk(n), in_cyc(n),
          indeg(n), fwd(n), bwd(n), viol_score(n), dyn_wt(n, 1) {
        stk.reserve(n);
        q.reserve(n);
        topo.reserve(n);
        viol_list.reserve(n);
        call_stk.reserve(n);
    }

    void reset_dyn_weights() { fill(dyn_wt.begin(), dyn_wt.end(), 1); }

    void bump_dyn_weights() {
        int max_w = 1;
        for (int u : viol_list) {
            dyn_wt[u] += (in_cyc[u] ? 3 : 1);
            if (dyn_wt[u] > max_w) max_w = dyn_wt[u];
        }
        if (max_w > 60) {
            for (int u = 0; u < n; ++u) dyn_wt[u] = max(1, (dyn_wt[u] + 1) / 2);
        }
    }

    bool is_valid_fast(const vector<uint8_t>& uhs, int* out_max_walk = nullptr) {
        int rem_cnt = 0;
        for (int u = 0; u < n; ++u) {
            if (!uhs[u]) { indeg[u] = 0; fwd[u] = 1; rem_cnt++; }
        }
        for (int u = 0; u < n; ++u) {
            if (uhs[u]) continue;
            const auto& oa = g.out_adj[u];
            for (int c = 0; c < sigma; ++c) {
                int v = oa[c];
                if (!uhs[v]) indeg[v]++;
            }
        }
        q.clear();
        for (int u = 0; u < n; ++u) if (!uhs[u] && indeg[u] == 0) q.push_back(u);
        int head = 0, max_w = 0;
        while (head < (int)q.size()) {
            int u = q[head++];
            int du = fwd[u];
            if (du > max_w) max_w = du;
            if (du >= w) {
                if (out_max_walk) *out_max_walk = du;
                return false;
            }
            const auto& oa = g.out_adj[u];
            for (int c = 0; c < sigma; ++c) {
                int v = oa[c];
                if (!uhs[v]) {
                    if (du + 1 > fwd[v]) fwd[v] = du + 1;
                    if (--indeg[v] == 0) q.push_back(v);
                }
            }
        }
        if (out_max_walk) *out_max_walk = max_w;
        return head == rem_cnt && max_w < w;
    }

    EvalResult evaluate(const vector<uint8_t>& uhs, bool build_viol_list = false, int target_w = -1, bool use_dyn = false) {
        int eff_w = (target_w > 0) ? target_w : w;
        EvalResult res;
        int rem_cnt = 0;
        for (int u = 0; u < n; ++u) {
            if (!uhs[u]) {
                indeg[u] = 0; fwd[u] = 1; bwd[u] = 1; in_cyc[u] = 0; rem_cnt++;
            } else {
                fwd[u] = 0; bwd[u] = 0; in_cyc[u] = 0;
            }
        }
        for (int u = 0; u < n; ++u) {
            if (uhs[u]) continue;
            const auto& oa = g.out_adj[u];
            for (int c = 0; c < sigma; ++c) {
                int v = oa[c];
                if (!uhs[v]) indeg[v]++;
            }
        }
        topo.clear();
        for (int u = 0; u < n; ++u) if (!uhs[u] && indeg[u] == 0) topo.push_back(u);
        int head = 0;
        while (head < (int)topo.size()) {
            int u = topo[head++];
            int du = fwd[u];
            if (du > res.max_walk) res.max_walk = du;
            const auto& oa = g.out_adj[u];
            for (int c = 0; c < sigma; ++c) {
                int v = oa[c];
                if (!uhs[v]) {
                    if (du + 1 > fwd[v]) fwd[v] = du + 1;
                    if (--indeg[v] == 0) topo.push_back(v);
                }
            }
        }

        if (head == rem_cnt) {
            res.acyclic = true;
            for (int i = head - 1; i >= 0; --i) {
                int u = topo[i];
                int best = 1;
                const auto& oa = g.out_adj[u];
                for (int c = 0; c < sigma; ++c) {
                    int v = oa[c];
                    if (!uhs[v] && bwd[v] + 1 > best) best = bwd[v] + 1;
                }
                bwd[u] = best;
            }
            if (build_viol_list) viol_list.clear();
            int64_t dyn_pen = 0;
            for (int i = 0; i < head; ++i) {
                int u = topo[i];
                int thr = fwd[u] + bwd[u] - 1;
                if (thr >= eff_w) {
                    res.viol_nodes++;
                    int ex = thr - (eff_w - 1);
                    res.excess_sum += ex;
                    if (fwd[u] >= eff_w) res.excess_sum += (int64_t)(fwd[u] - eff_w + 1) * (fwd[u] - eff_w + 1) * 2;
                    if (use_dyn) dyn_pen += (int64_t)dyn_wt[u] * (ex + 1) * 5;
                    if (build_viol_list) {
                        viol_list.push_back(u);
                        viol_score[u] = ex * 6 * (use_dyn ? dyn_wt[u] : 1);
                    }
                    const auto& oa = g.out_adj[u];
                    for (int c = 0; c < sigma; ++c) {
                        int v = oa[c];
                        if (!uhs[v] && fwd[u] + bwd[v] >= eff_w) {
                            res.viol_edges++;
                            res.excess_sum += (fwd[u] + bwd[v] - eff_w + 1);
                            if (build_viol_list) viol_score[u] += 2;
                        }
                    }
                }
            }
            res.valid = (res.viol_nodes == 0);
            int max_ex = max(0, res.max_walk - (eff_w - 1));
            res.energy = (int64_t)res.viol_nodes * 14 + (int64_t)res.viol_edges * 9 +
                         res.excess_sum * 5 + (int64_t)max_ex * max_ex * 45 + dyn_pen;
            return res;
        }

        // Fast 2-core peel for cyclic core
        res.acyclic = false;
        q.clear();
        for (int u = 0; u < n; ++u) {
            if (!uhs[u] && indeg[u] > 0) {
                int od = 0;
                const auto& oa = g.out_adj[u];
                for (int c = 0; c < sigma; ++c) {
                    int v = oa[c];
                    if (!uhs[v] && indeg[v] > 0) od++;
                }
                low[u] = od;
                if (od == 0) q.push_back(u);
            } else {
                low[u] = 0;
            }
        }
        int qh = 0;
        while (qh < (int)q.size()) {
            int u = q[qh++];
            const auto& ia = g.in_adj[u];
            for (int c = 0; c < sigma; ++c) {
                int p = ia[c];
                if (!uhs[p] && indeg[p] > 0 && low[p] > 0) {
                    if (--low[p] == 0) q.push_back(p);
                }
            }
        }
        int64_t dyn_pen = 0;
        for (int u = 0; u < n; ++u) {
            if (!uhs[u] && indeg[u] > 0 && low[u] > 0) {
                in_cyc[u] = 1;
                res.cyc_nodes++;
                if (use_dyn) dyn_pen += (int64_t)dyn_wt[u] * 60;
            }
        }
        for (int u = 0; u < n; ++u) {
            if (!in_cyc[u]) continue;
            const auto& oa = g.out_adj[u];
            for (int c = 0; c < sigma; ++c) if (in_cyc[oa[c]]) res.cyc_edges++;
        }

        // DAG DP on remaining non-cyclic vertices
        topo.clear();
        for (int u = 0; u < n; ++u) {
            if (!uhs[u] && !in_cyc[u]) { indeg[u] = 0; fwd[u] = 1; bwd[u] = 1; }
        }
        for (int u = 0; u < n; ++u) {
            if (uhs[u] || in_cyc[u]) continue;
            const auto& oa = g.out_adj[u];
            for (int c = 0; c < sigma; ++c) {
                int v = oa[c];
                if (!uhs[v] && !in_cyc[v]) indeg[v]++;
            }
        }
        for (int u = 0; u < n; ++u) if (!uhs[u] && !in_cyc[u] && indeg[u] == 0) topo.push_back(u);
        head = 0;
        while (head < (int)topo.size()) {
            int u = topo[head++];
            int du = fwd[u];
            if (du > res.max_walk) res.max_walk = du;
            const auto& oa = g.out_adj[u];
            for (int c = 0; c < sigma; ++c) {
                int v = oa[c];
                if (!uhs[v] && !in_cyc[v]) {
                    if (du + 1 > fwd[v]) fwd[v] = du + 1;
                    if (--indeg[v] == 0) topo.push_back(v);
                }
            }
        }
        for (int i = head - 1; i >= 0; --i) {
            int u = topo[i];
            int best = 1;
            const auto& oa = g.out_adj[u];
            for (int c = 0; c < sigma; ++c) {
                int v = oa[c];
                if (!uhs[v] && !in_cyc[v] && bwd[v] + 1 > best) best = bwd[v] + 1;
            }
            bwd[u] = best;
        }
        if (build_viol_list) viol_list.clear();
        for (int u = 0; u < n; ++u) {
            if (in_cyc[u]) {
                if (build_viol_list) {
                    int deg = 0;
                    for (int c = 0; c < sigma; ++c) {
                        if (in_cyc[g.out_adj[u][c]]) deg++;
                        if (in_cyc[g.in_adj[u][c]]) deg++;
                    }
                    viol_list.push_back(u);
                    viol_score[u] = (250 + deg * 60) * (use_dyn ? dyn_wt[u] : 1);
                }
            } else if (!uhs[u]) {
                int thr = fwd[u] + bwd[u] - 1;
                if (thr >= eff_w) {
                    res.viol_nodes++;
                    int ex = thr - (eff_w - 1);
                    res.excess_sum += ex;
                    if (use_dyn) dyn_pen += (int64_t)dyn_wt[u] * (ex + 1) * 5;
                    if (build_viol_list) {
                        viol_list.push_back(u);
                        viol_score[u] = ex * 6 * (use_dyn ? dyn_wt[u] : 1);
                    }
                    const auto& oa = g.out_adj[u];
                    for (int c = 0; c < sigma; ++c) {
                        int v = oa[c];
                        if (!uhs[v] && !in_cyc[v] && fwd[u] + bwd[v] >= eff_w) {
                            res.viol_edges++;
                            res.excess_sum += (fwd[u] + bwd[v] - eff_w + 1);
                        }
                    }
                }
            }
        }
        res.valid = false;
        int max_ex = max(0, res.max_walk - (eff_w - 1));
        res.energy = (int64_t)res.cyc_nodes * 320 + (int64_t)res.cyc_edges * 200 +
                     (int64_t)res.viol_nodes * 14 + (int64_t)res.viol_edges * 9 +
                     res.excess_sum * 5 + (int64_t)max_ex * max_ex * 45 + dyn_pen;
        return res;
    }

    inline int est_remove_cost(int u, const vector<uint8_t>& uhs) const {
        int max_in = 0, max_out = 0, cyc_touch = 0;
        for (int c = 0; c < sigma; ++c) {
            int p = g.in_adj[u][c];
            if (!uhs[p]) {
                if (in_cyc[p]) cyc_touch++;
                if (fwd[p] > max_in) max_in = fwd[p];
            }
            int qv = g.out_adj[u][c];
            if (!uhs[qv]) {
                if (in_cyc[qv]) cyc_touch++;
                if (bwd[qv] > max_out) max_out = bwd[qv];
            }
        }
        return 1 + max_in + max_out + cyc_touch * w;
    }

    vector<uint8_t> build_mykkeltveit(int phase_shift = 0, bool reverse_dir = false) const {
        vector<uint8_t> uhs(n, 0);
        const double PI = 3.14159265358979323846;
        vector<double> sin_t(g.k);
        for (int i = 0; i < g.k; ++i) sin_t[i] = sin(2.0 * PI * i / g.k);
        auto digits = [&](int u, vector<int>& d) {
            d.resize(g.k);
            int x = u;
            for (int i = g.k - 1; i >= 0; --i) { d[i] = x % sigma; x /= sigma; }
        };
        vector<int> d;
        for (const auto& cyc : g.necklaces) {
            int m = (int)cyc.size();
            if (m == 1) { uhs[cyc[0]] = 1; continue; }
            vector<double> im(m);
            for (int i = 0; i < m; ++i) {
                digits(cyc[i], d);
                double s = 0.0;
                for (int j = 0; j < g.k; ++j) {
                    int val = (d[j] + phase_shift) % sigma;
                    if (reverse_dir) val = sigma - 1 - val;
                    s += val * sin_t[j];
                }
                im[i] = s;
            }
            int pick = -1;
            const double eps = 1e-11;
            for (int i = 0; i < m; ++i) {
                int nxt = (i + 1) % m;
                if (im[i] > eps && im[nxt] <= eps) { pick = cyc[nxt]; break; }
            }
            if (pick < 0) pick = cyc[phase_shift % m];
            uhs[pick] = 1;
        }
        return uhs;
    }

    int prune_redundant(vector<uint8_t>& uhs, mt19937_64& rng) {
        vector<int> neck_cnt(g.necklaces.size(), 0);
        for (int u = 0; u < n; ++u) if (uhs[u]) neck_cnt[g.neck_id[u]]++;
        vector<int> members;
        for (int u = 0; u < n; ++u) if (uhs[u] && neck_cnt[g.neck_id[u]] >= 2) members.push_back(u);
        shuffle(members.begin(), members.end(), rng);
        int removed = 0;
        for (int u : members) {
            if (neck_cnt[g.neck_id[u]] < 2) continue;
            uhs[u] = 0;
            if (is_valid_fast(uhs)) { neck_cnt[g.neck_id[u]]--; removed++; }
            else uhs[u] = 1;
        }
        return removed;
    }

    vector<uint8_t> build_initial_uhs(mt19937_64& rng, int variant) {
        vector<uint8_t> uhs;
        if (variant >= 0) {
            uhs = build_mykkeltveit(variant % sigma, (variant / sigma) % 2 == 1);
            if (variant >= 2 * sigma) {
                int flips = 4 + (int)(rng() % max(4, (int)g.necklaces.size() / 4));
                for (int f = 0; f < flips; ++f) {
                    int nid = (int)(rng() % g.necklaces.size());
                    const auto& cyc = g.necklaces[nid];
                    if (cyc.size() >= 2) {
                        for (int x : cyc) uhs[x] = 0;
                        uhs[cyc[rng() % cyc.size()]] = 1;
                    }
                }
            }
        } else {
            uhs.assign(n, 0);
            for (const auto& cyc : g.necklaces) uhs[cyc[rng() % cyc.size()]] = 1;
        }
        while (true) {
            auto er = evaluate(uhs, true);
            if (er.cyc_nodes == 0) break;
            int best_u = -1, best_sc = -1;
            for (int u : viol_list) {
                if (!in_cyc[u]) continue;
                int sc = viol_score[u] + (int)(rng() % 20);
                if (sc > best_sc) { best_sc = sc; best_u = u; }
            }
            if (best_u < 0) break;
            uhs[best_u] = 1;
        }
        vector<double> fdp(n * w), bdp(n * w);
        while (!is_valid_fast(uhs)) {
            evaluate(uhs, false);
            int T = (int)topo.size();
            fill(fdp.begin(), fdp.end(), 0.0);
            fill(bdp.begin(), bdp.end(), 0.0);
            for (int i = 0; i < T; ++i) fdp[topo[i]] = 1.0;
            for (int l = 1; l < w; ++l) {
                int op = (l - 1) * n, oc = l * n;
                for (int i = 0; i < T; ++i) {
                    int u = topo[i];
                    double val = fdp[op + u];
                    if (val == 0.0) continue;
                    const auto& oa = g.out_adj[u];
                    for (int c = 0; c < sigma; ++c) {
                        int v = oa[c];
                        if (!uhs[v]) fdp[oc + v] += val;
                    }
                }
            }
            for (int i = 0; i < T; ++i) bdp[topo[i]] = 1.0;
            for (int l = 1; l < w; ++l) {
                int op = (l - 1) * n, oc = l * n;
                for (int i = T - 1; i >= 0; --i) {
                    int u = topo[i];
                    double sum = 0.0;
                    const auto& oa = g.out_adj[u];
                    for (int c = 0; c < sigma; ++c) {
                        int v = oa[c];
                        if (!uhs[v]) sum += bdp[op + v];
                    }
                    bdp[oc + u] = sum;
                }
            }
            int best_u = -1;
            double best_hit = -1.0;
            for (int i = 0; i < T; ++i) {
                int u = topo[i];
                if (fwd[u] + bwd[u] - 1 < w) continue;
                double hit = 0.0;
                for (int l = 0; l < w; ++l) hit += fdp[l * n + u] * bdp[(w - 1 - l) * n + u];
                double jitter = (variant == 0) ? 1.0 : (1.0 + 0.06 * ((double)(rng() % 1000) / 1000.0));
                if (hit * jitter > best_hit) { best_hit = hit * jitter; best_u = u; }
            }
            if (best_u < 0) break;
            uhs[best_u] = 1;
        }
        prune_redundant(uhs, rng);
        return uhs;
    }

    bool find_violated_witness(const vector<uint8_t>& uhs, vector<int>& witness, bool& is_cycle) {
        witness.clear();
        is_cycle = false;
        for (const auto& cyc : g.necklaces) {
            bool hit = false;
            for (int u : cyc) if (uhs[u]) { hit = true; break; }
            if (!hit) { is_cycle = true; witness = cyc; return false; }
        }
        int rem_cnt = 0;
        for (int u = 0; u < n; ++u) if (!uhs[u]) { indeg[u] = 0; fwd[u] = 1; rem_cnt++; }
        for (int u = 0; u < n; ++u) {
            if (uhs[u]) continue;
            for (int c = 0; c < sigma; ++c) {
                int v = g.out_adj[u][c];
                if (!uhs[v]) indeg[v]++;
            }
        }
        topo.clear();
        vector<int> pred(n, -1);
        for (int u = 0; u < n; ++u) if (!uhs[u] && indeg[u] == 0) topo.push_back(u);
        int head = 0, best_end = -1, max_w = 0;
        while (head < (int)topo.size()) {
            int u = topo[head++];
            int du = fwd[u];
            if (du > max_w) { max_w = du; best_end = u; }
            for (int c = 0; c < sigma; ++c) {
                int v = g.out_adj[u][c];
                if (!uhs[v]) {
                    if (du + 1 > fwd[v]) { fwd[v] = du + 1; pred[v] = u; }
                    if (--indeg[v] == 0) topo.push_back(v);
                }
            }
        }
        if (head < rem_cnt) {
            is_cycle = true;
            vector<int> cyc_nodes;
            for (int u = 0; u < n; ++u) if (!uhs[u] && indeg[u] > 0) cyc_nodes.push_back(u);
            int best_len = 1e9;
            vector<int> best_cyc;
            vector<int> dist(n), par(n);
            int trials = min((int)cyc_nodes.size(), 16);
            for (int i = 0; i < trials; ++i) {
                int s = cyc_nodes[i];
                fill(dist.begin(), dist.end(), -1);
                q.clear();
                dist[s] = 0;
                q.push_back(s);
                int qh = 0, found_u = -1;
                while (qh < (int)q.size()) {
                    int u = q[qh++];
                    if (dist[u] + 1 >= best_len) break;
                    for (int c = 0; c < sigma; ++c) {
                        int v = g.out_adj[u][c];
                        if (uhs[v] || indeg[v] == 0) continue;
                        if (v == s) { found_u = u; break; }
                        if (dist[v] == -1) { dist[v] = dist[u] + 1; par[v] = u; q.push_back(v); }
                    }
                    if (found_u != -1) break;
                }
                if (found_u != -1 && dist[found_u] + 1 < best_len) {
                    best_len = dist[found_u] + 1;
                    best_cyc.clear();
                    int cur = found_u;
                    while (cur != s) { best_cyc.push_back(cur); cur = par[cur]; }
                    best_cyc.push_back(s);
                    if (best_len <= 2) break;
                }
            }
            witness = std::move(best_cyc);
            return false;
        }
        if (max_w >= w) {
            int cur = best_end;
            for (int i = 0; i < w && cur != -1; ++i) { witness.push_back(cur); cur = pred[cur]; }
            return false;
        }
        return true;
    }

    bool bnb_repair(vector<uint8_t>& uhs, int budget, int& nodes_left) {
        if (nodes_left <= 0) return false;
        nodes_left--;
        vector<int> witness;
        bool is_cyc = false;
        if (find_violated_witness(uhs, witness, is_cyc)) return true;
        if (budget <= 0) return false;
        int uncov_neck = 0;
        for (const auto& cyc : g.necklaces) {
            bool hit = false;
            for (int u : cyc) if (uhs[u]) { hit = true; break; }
            if (!hit) uncov_neck++;
        }
        if (uncov_neck > budget) return false;
        if (budget == 1) {
            for (int v : witness) {
                uhs[v] = 1;
                if (is_valid_fast(uhs)) return true;
                uhs[v] = 0;
            }
            return false;
        }
        vector<pair<int, int>> order;
        order.reserve(witness.size());
        int m = (int)witness.size();
        for (int i = 0; i < m; ++i) {
            int v = witness[i];
            int deg = 0;
            for (int c = 0; c < sigma; ++c) {
                if (!uhs[g.out_adj[v][c]]) deg++;
                if (!uhs[g.in_adj[v][c]]) deg++;
            }
            int center_bonus = is_cyc ? 0 : (m - abs(2 * i - (m - 1)));
            order.push_back({-(deg * 10 + center_bonus), v});
        }
        sort(order.begin(), order.end());
        for (auto [_, v] : order) {
            uhs[v] = 1;
            if (bnb_repair(uhs, budget - 1, nodes_left)) return true;
            uhs[v] = 0;
            if (nodes_left <= 0) return false;
        }
        return false;
    }
};

static int count_uhs(const vector<uint8_t>& uhs) {
    int c = 0;
    for (uint8_t b : uhs) c += b;
    return c;
}

static bool load_witness_json(const Graph& g, const string& path, vector<uint8_t>& uhs) {
    ifstream ifs(path);
    if (!ifs) return false;
    stringstream ss;
    ss << ifs.rdbuf();
    string s = ss.str();
    uhs.assign(g.n, 0);
    size_t pos = s.find("\"kmers\"");
    if (pos == string::npos) return false;
    pos = s.find('[', pos);
    if (pos == string::npos) return false;
    size_t end = s.find(']', pos);
    if (end == string::npos) return false;

    int char_map[256];
    memset(char_map, -1, sizeof(char_map));
    if (g.sigma == 4) {
        char_map['A'] = 0; char_map['C'] = 1; char_map['G'] = 2; char_map['T'] = 3;
        char_map['0'] = 0; char_map['1'] = 1; char_map['2'] = 2; char_map['3'] = 3;
    } else {
        for (int i = 0; i < g.sigma; ++i) char_map['0' + i] = i;
    }

    int cnt = 0;
    for (size_t i = pos; i < end; ++i) {
        if (s[i] == '"') {
            size_t j = s.find('"', i + 1);
            if (j == string::npos || j > end) break;
            if ((int)(j - i - 1) == g.k) {
                int idx = 0;
                bool ok = true;
                for (size_t p = i + 1; p < j; ++p) {
                    int d = char_map[(unsigned char)s[p]];
                    if (d < 0) { ok = false; break; }
                    idx = idx * g.sigma + d;
                }
                if (ok) { uhs[idx] = 1; cnt++; }
            }
            i = j;
        }
    }
    return cnt > 0;
}

static void save_witness_json(const Graph& g, const vector<uint8_t>& uhs, const string& path, int override_w = -1) {
    string tmp = path + ".tmp";
    ofstream ofs(tmp);
    ofs << "{\n";
    ofs << "  \"sigma\": " << g.sigma << ",\n";
    ofs << "  \"k\": " << g.k << ",\n";
    ofs << "  \"w\": " << (override_w > 0 ? override_w : g.w) << ",\n";
    ofs << "  \"kmers\": [\n";
    bool first = true;
    for (int u = 0; u < g.n; ++u) {
        if (uhs[u]) {
            if (!first) ofs << ",\n";
            ofs << "    \"" << g.kmers[u] << "\"";
            first = false;
        }
    }
    ofs << "\n  ]\n}\n";
    ofs.close();
    rename(tmp.c_str(), path.c_str());
}

struct SharedState {
    mutex mtx;
    atomic<int> best_size{1000000000};
    vector<uint8_t> best_uhs;
    string out_path;
    chrono::steady_clock::time_point start_time;
    atomic<bool> stop{false};

    bool submit(const Graph& g, Evaluator& ev, vector<uint8_t> cand, mt19937_64& rng, const char* tag) {
        if (!ev.is_valid_fast(cand)) return false;
        ev.prune_redundant(cand, rng);
        int sz = count_uhs(cand);
        if (sz >= best_size.load(memory_order_relaxed)) return false;

        lock_guard<mutex> lk(mtx);
        if (sz < best_size.load()) {
            int mw = 0;
            if (!ev.is_valid_fast(cand, &mw)) return false;
            best_size.store(sz);
            best_uhs = cand;
            if (!out_path.empty()) save_witness_json(g, best_uhs, out_path);
            double elapsed = chrono::duration<double>(chrono::steady_clock::now() - start_time).count();
            printf("[%6.2fs] NEW BEST (%d,%d,%d): |U| = %d (max_walk=%d/%d) [%s]\n",
                   elapsed, g.sigma, g.k, g.w, sz, mw, g.w - 1, tag);
            fflush(stdout);
            return true;
        }
        return false;
    }

    void copy_best(vector<uint8_t>& out, int& sz) {
        lock_guard<mutex> lk(mtx);
        out = best_uhs;
        sz = best_size.load();
    }
};

static bool plateau_walk(const Graph& g, Evaluator& ev, vector<uint8_t>& uhs, int steps, mt19937_64& rng) {
    vector<int> neck_cnt(g.necklaces.size(), 0);
    for (int u = 0; u < g.n; ++u) if (uhs[u]) neck_cnt[g.neck_id[u]]++;

    vector<int> cands;
    cands.reserve(g.n);
    for (int s = 0; s < steps; ++s) {
        if ((rng() & 1) == 0) {
            int nid = (int)(rng() % g.necklaces.size());
            const auto& cyc = g.necklaces[nid];
            if (cyc.size() <= 1) continue;
            int u = -1, v = -1, uc = 0, vc = 0;
            for (int x : cyc) {
                if (uhs[x]) { if ((int)(rng() % (++uc)) == 0) u = x; }
                else { if ((int)(rng() % (++vc)) == 0) v = x; }
            }
            if (u < 0 || v < 0) continue;
            uhs[u] = 0;
            if (neck_cnt[nid] >= 2 && ev.is_valid_fast(uhs)) return true;
            uhs[v] = 1;
            if (!ev.is_valid_fast(uhs)) { uhs[v] = 0; uhs[u] = 1; }
        } else {
            cands.clear();
            for (int u = 0; u < g.n; ++u) if (uhs[u] && neck_cnt[g.neck_id[u]] >= 2) cands.push_back(u);
            if (cands.empty()) continue;
            int u = cands[rng() % cands.size()];
            uhs[u] = 0;
            if (ev.is_valid_fast(uhs)) return true;
            vector<int> witness;
            bool is_cyc = false;
            ev.find_violated_witness(uhs, witness, is_cyc);
            shuffle(witness.begin(), witness.end(), rng);
            bool repaired = false;
            for (int v : witness) {
                if (v == u) continue;
                uhs[v] = 1;
                if (ev.is_valid_fast(uhs)) {
                    neck_cnt[g.neck_id[u]]--;
                    neck_cnt[g.neck_id[v]]++;
                    repaired = true;
                    break;
                }
                uhs[v] = 0;
            }
            if (!repaired) uhs[u] = 1;
        }
    }
    return false;
}

// Worker Mode C: Multi-Basin Unlocked Variable-Size Single-Flip Necklace-Aware SA + Dynamic Weights!
// `cold_basin = true` explores completely independent random basins instead of orbiting global best!
static void worker_unlocked_sa(int tid, bool cold_basin, const Graph& g, SharedState& shared, double time_limit, int target_stop) {
    mt19937_64 rng(0x517cc1b727220a95ULL ^ ((uint64_t)(tid + 31) * 0x9e3779b97f4a7c15ULL) ^
                   (uint64_t)chrono::high_resolution_clock::now().time_since_epoch().count());
    Evaluator ev(g);

    vector<int> neck_cnt(g.necklaces.size(), 0);
    vector<int> multi_necks;
    for (int i = 0; i < (int)g.necklaces.size(); ++i) if (g.necklaces[i].size() >= 2) multi_necks.push_back(i);
    vector<int> free_u;
    free_u.reserve(g.n);

    int restart = 0;
    while (!shared.stop.load(memory_order_relaxed)) {
        double elapsed = chrono::duration<double>(chrono::steady_clock::now() - shared.start_time).count();
        if (elapsed >= time_limit) break;
        if (target_stop > 0 && shared.best_size.load() <= target_stop) break;

        vector<uint8_t> cur;
        int base_sz = 0;
        if (cold_basin && (restart % 2 == 0)) {
            // Completely fresh independent basin!
            cur = ev.build_initial_uhs(rng, (restart % 3 == 0) ? -1 : (2 * g.sigma + restart));
            shared.submit(g, ev, cur, rng, "cold-init");
            base_sz = count_uhs(cur);
        } else {
            shared.copy_best(cur, base_sz);
            if (cur.empty()) continue;
            if (restart > 0) {
                int kicks = 4 + (restart % 8) * 3;
                for (int ks = 0; ks < kicks; ++ks) {
                    int nid = multi_necks[rng() % multi_necks.size()];
                    const auto& cyc = g.necklaces[nid];
                    int u = -1, v = -1;
                    for (int x : cyc) { if (cur[x]) u = x; else v = x; }
                    if (u >= 0 && v >= 0) { cur[u] = 0; cur[v] = 1; }
                }
            }
        }
        if (shared.best_size.load() <= (int)g.necklaces.size()) break;

        fill(neck_cnt.begin(), neck_cnt.end(), 0);
        int cur_sz = 0;
        for (int u = 0; u < g.n; ++u) if (cur[u]) { neck_cnt[g.neck_id[u]]++; cur_sz++; }

        bool use_dyn = (tid % 2 == 1);
        ev.reset_dyn_weights();
        auto cur_er = ev.evaluate(cur, true, -1, use_dyn);
        double size_wt = (tid % 3 == 0) ? 450.0 : ((tid % 3 == 1) ? 750.0 : 280.0);
        double cur_obj = size_wt * cur_sz + (double)cur_er.energy;

        int max_iters = (g.n <= 512) ? 260000 : ((g.n <= 1024) ? 170000 : 90000);
        double T0 = cold_basin ? 520.0 : ((tid % 2 == 0) ? 260.0 : 480.0);
        double T1 = 1.6;
        int valid_streak = 0, invalid_streak = 0;
        int local_best_valid = cur_sz;

        for (int it = 1; it <= max_iters; ++it) {
            if ((it & 511) == 0) {
                double el = chrono::duration<double>(chrono::steady_clock::now() - shared.start_time).count();
                if (el >= time_limit) break;
                if (target_stop > 0 && shared.best_size.load(memory_order_relaxed) <= target_stop) break;
                int ref_sz = cold_basin ? min(local_best_valid, shared.best_size.load(memory_order_relaxed) + 4) : shared.best_size.load(memory_order_relaxed);
                if (cur_sz >= ref_sz && valid_streak > 80) {
                    size_wt = min(3500.0, size_wt * 1.18);
                    cur_obj = size_wt * cur_sz + (double)cur_er.energy;
                    valid_streak = 0;
                } else if (!cur_er.valid && cur_sz <= ref_sz - 2 && invalid_streak > 180) {
                    size_wt = max(80.0, size_wt * 0.88);
                    if (use_dyn) ev.bump_dyn_weights();
                    cur_er = ev.evaluate(cur, true, -1, use_dyn);
                    cur_obj = size_wt * cur_sz + (double)cur_er.energy;
                    invalid_streak = 0;
                }
            }
            if (cur_er.valid) { valid_streak++; invalid_streak = 0; }
            else { invalid_streak++; valid_streak = 0; }

            double frac = (double)it / (double)max_iters;
            double temp = T0 * pow(T1 / T0, frac);

            int cur_best = shared.best_size.load(memory_order_relaxed);
            int cap_sz = cold_basin ? max(local_best_valid + 3, cur_best + 3) : (cur_best + 3);
            int roll = (int)(rng() % 100);

            int u_rem = -1, v_add = -1, d_sz = 0;

            if (roll < 38) {
                int nid = -1;
                if (!ev.viol_list.empty() && (rng() % 100) < 70) {
                    int v = ev.viol_list[rng() % ev.viol_list.size()];
                    nid = g.neck_id[v];
                    if (g.necklaces[nid].size() >= 2 && !cur[v]) v_add = v;
                    else nid = multi_necks[rng() % multi_necks.size()];
                } else {
                    nid = multi_necks[rng() % multi_necks.size()];
                }
                const auto& cyc = g.necklaces[nid];
                int uc = 0, vc = 0;
                for (int x : cyc) {
                    if (cur[x]) { if ((int)(rng() % (++uc)) == 0) u_rem = x; }
                    else if (v_add < 0) { if ((int)(rng() % (++vc)) == 0) v_add = x; }
                }
                if (u_rem < 0 || v_add < 0) continue;
                d_sz = 0;
            } else if (roll < 70) {
                int target_ref = cold_basin ? local_best_valid : cur_best;
                bool want_drop = cur_er.valid || (cur_sz >= target_ref) || ((rng() & 1) == 0 && cur_sz > target_ref - 3);
                if (want_drop) {
                    free_u.clear();
                    for (int u = 0; u < g.n; ++u) if (cur[u] && neck_cnt[g.neck_id[u]] >= 2) free_u.push_back(u);
                    if (free_u.empty()) continue;
                    int best_ec = 1e9;
                    int samp = min((int)free_u.size(), 6);
                    for (int s = 0; s < samp; ++s) {
                        int cand = free_u[rng() % free_u.size()];
                        int ec = ev.est_remove_cost(cand, cur);
                        if (ec < best_ec) { best_ec = ec; u_rem = cand; }
                    }
                    d_sz = -1;
                } else {
                    if (ev.viol_list.empty()) continue;
                    int best_sc = -1;
                    int trials = min((int)ev.viol_list.size(), 3);
                    for (int t = 0; t < trials; ++t) {
                        int cand = ev.viol_list[rng() % ev.viol_list.size()];
                        if (ev.viol_score[cand] > best_sc) { best_sc = ev.viol_score[cand]; v_add = cand; }
                    }
                    if (v_add < 0 || cur[v_add]) continue;
                    d_sz = +1;
                }
            } else {
                if (ev.viol_list.empty()) continue;
                v_add = ev.viol_list[rng() % ev.viol_list.size()];
                if (cur[v_add]) continue;
                free_u.clear();
                for (int u = 0; u < g.n; ++u) if (cur[u] && neck_cnt[g.neck_id[u]] >= 2) free_u.push_back(u);
                if (free_u.empty()) continue;
                int best_ec = 1e9;
                int samp = min((int)free_u.size(), 6);
                for (int s = 0; s < samp; ++s) {
                    int cand = free_u[rng() % free_u.size()];
                    int ec = ev.est_remove_cost(cand, cur);
                    if (ec < best_ec) { best_ec = ec; u_rem = cand; }
                }
                d_sz = 0;
            }

            if (u_rem >= 0) cur[u_rem] = 0;
            if (v_add >= 0) cur[v_add] = 1;
            int new_sz = cur_sz + d_sz;
            if (new_sz > cap_sz || new_sz < (int)g.necklaces.size()) {
                if (v_add >= 0) cur[v_add] = 0;
                if (u_rem >= 0) cur[u_rem] = 1;
                continue;
            }

            auto new_er = ev.evaluate(cur, false, -1, use_dyn);
            if (new_er.valid) {
                if (new_sz < local_best_valid) local_best_valid = new_sz;
                if (new_sz < cur_best) {
                    shared.submit(g, ev, cur, rng, cold_basin ? "cold-sa" : "unlocked-sa");
                }
            }

            double new_obj = size_wt * new_sz + (double)new_er.energy;
            double delta = new_obj - cur_obj;
            bool accept = (delta <= 0.0) || (((double)(rng() & 0xFFFFFF) / (double)0x1000000) < exp(-delta / max(0.05, temp)));
            if (accept) {
                if (u_rem >= 0) neck_cnt[g.neck_id[u_rem]]--;
                if (v_add >= 0) neck_cnt[g.neck_id[v_add]]++;
                cur_sz = new_sz;
                cur_er = ev.evaluate(cur, true, -1, use_dyn);
                cur_obj = size_wt * cur_sz + (double)cur_er.energy;
            } else {
                if (v_add >= 0) cur[v_add] = 0;
                if (u_rem >= 0) cur[u_rem] = 1;
            }
        }
        restart++;
    }
}

// Worker Mode A: Necklace-Aware Fixed-Cardinality Tournament Tabu/SA with Dynamic Breakout Weights!
static void worker_necklace_sa(int tid, const Graph& g, SharedState& shared, double time_limit, int target_stop) {
    mt19937_64 rng(0x9e3779b97f4a7c15ULL ^ ((uint64_t)(tid + 1) * 0xbf58476d1ce4e5b9ULL) ^
                   (uint64_t)chrono::high_resolution_clock::now().time_since_epoch().count());
    Evaluator ev(g);

    vector<int> tabu_add(g.n, 0), tabu_rem(g.n, 0);
    vector<int> neck_cnt(g.necklaces.size(), 0);
    vector<int> free_u;
    free_u.reserve(g.n);

    int restart = 0;
    while (!shared.stop.load(memory_order_relaxed)) {
        double elapsed = chrono::duration<double>(chrono::steady_clock::now() - shared.start_time).count();
        if (elapsed >= time_limit) break;
        if (target_stop > 0 && shared.best_size.load() <= target_stop) break;

        vector<uint8_t> cur;
        int base_sz = 0;
        shared.copy_best(cur, base_sz);
        if (cur.empty() || base_sz <= (int)g.necklaces.size()) break;

        int psteps = (restart == 0) ? 0 : (15 + (restart % 7) * 30);
        if (psteps > 0 && plateau_walk(g, ev, cur, psteps, rng)) {
            shared.submit(g, ev, cur, rng, "plateau");
            continue;
        }

        fill(neck_cnt.begin(), neck_cnt.end(), 0);
        for (int u = 0; u < g.n; ++u) if (cur[u]) neck_cnt[g.neck_id[u]]++;

        ev.reset_dyn_weights();
        ev.evaluate(cur, false, -1, false);
        free_u.clear();
        for (int u = 0; u < g.n; ++u) if (cur[u] && neck_cnt[g.neck_id[u]] >= 2) free_u.push_back(u);
        if (free_u.empty()) break;

        int drop_u = free_u[rng() % free_u.size()];
        int best_est = 1e9;
        int sample_k = min((int)free_u.size(), 16);
        for (int i = 0; i < sample_k; ++i) {
            int cand = free_u[rng() % free_u.size()];
            int ec = ev.est_remove_cost(cand, cur);
            if (ec < best_est) { best_est = ec; drop_u = cand; }
        }
        cur[drop_u] = 0;
        neck_cnt[g.neck_id[drop_u]]--;

        bool use_dyn = true;
        auto cur_er = ev.evaluate(cur, true, -1, use_dyn);
        if (cur_er.valid) { shared.submit(g, ev, cur, rng, "drop1"); continue; }

        int target_sz = base_sz - 1;
        int max_iters = (g.n <= 512) ? 85000 : ((g.n <= 1024) ? 45000 : 18000);
        double T0 = (tid % 2 == 0) ? 160.0 : 400.0;
        double T1 = 1.0;
        int tenure = max(4, min(28, target_sz / 10));
        fill(tabu_add.begin(), tabu_add.end(), 0);
        fill(tabu_rem.begin(), tabu_rem.end(), 0);

        int64_t best_local_e = cur_er.energy;
        int stall = 0;
        int cand_rem_k = (g.n <= 512) ? 6 : ((g.n <= 1024) ? 6 : 5);

        for (int it = 1; it <= max_iters; ++it) {
            if ((it & 255) == 0) {
                if (shared.best_size.load(memory_order_relaxed) <= target_sz) break;
                double el = chrono::duration<double>(chrono::steady_clock::now() - shared.start_time).count();
                if (el >= time_limit) break;
            }
            double frac = (double)it / (double)max_iters;
            double temp = T0 * pow(T1 / T0, frac);

            if (ev.viol_list.empty()) {
                if (ev.is_valid_fast(cur)) { shared.submit(g, ev, cur, rng, "neck-sa"); break; }
                cur_er = ev.evaluate(cur, true, -1, use_dyn);
                if (ev.viol_list.empty()) break;
            }

            int roll = (int)(rng() % 100);
            int v_add = -1, best_u = -1;
            EvalResult best_er;
            int64_t best_eff = (1LL << 60);

            int vl_sz = (int)ev.viol_list.size();
            int best_vsc = -1;
            int v_trials = min(vl_sz, 4);
            for (int t = 0; t < v_trials; ++t) {
                int vc = ev.viol_list[rng() % vl_sz];
                int sc = ev.viol_score[vc];
                if (tabu_add[vc] > it) sc /= 4;
                if (sc > best_vsc) { best_vsc = sc; v_add = vc; }
            }
            if (v_add < 0) v_add = ev.viol_list[rng() % vl_sz];

            if (roll < 35) {
                int nid = (roll < 25) ? g.neck_id[v_add] : (int)(rng() % g.necklaces.size());
                const auto& cyc = g.necklaces[nid];
                if (cyc.size() >= 2) {
                    if (roll >= 25) {
                        int cnt_v = 0; v_add = -1;
                        for (int x : cyc) if (!cur[x]) { if ((int)(rng() % (++cnt_v)) == 0) v_add = x; }
                    }
                    if (v_add >= 0 && !cur[v_add]) {
                        cur[v_add] = 1;
                        for (int u : cyc) {
                            if (u == v_add || !cur[u]) continue;
                            cur[u] = 0;
                            auto er = ev.evaluate(cur, false, -1, use_dyn);
                            if (er.valid) { shared.submit(g, ev, cur, rng, "neck-shift"); goto done_restart; }
                            int64_t eff = er.energy + ((tabu_rem[u] > it) ? 80 : 0);
                            if (eff < best_eff) { best_eff = eff; best_er = er; best_u = u; }
                            cur[u] = 1;
                        }
                        cur[v_add] = 0;
                    }
                }
            }

            if (best_u < 0) {
                free_u.clear();
                int v_nid = g.neck_id[v_add];
                for (int u = 0; u < g.n; ++u) {
                    if (cur[u] && (neck_cnt[g.neck_id[u]] >= 2 || g.neck_id[u] == v_nid)) free_u.push_back(u);
                }
                if (free_u.empty()) continue;

                int pool_sz = min((int)free_u.size(), cand_rem_k * 3);
                vector<pair<int, int>> cands;
                cands.reserve(pool_sz + g.k);
                for (int u : g.necklaces[v_nid]) {
                    if (cur[u]) {
                        int ec = ev.est_remove_cost(u, cur) - 3;
                        if (tabu_rem[u] > it) ec += g.w * 2;
                        cands.push_back({ec, u});
                    }
                }
                for (int i = 0; i < pool_sz; ++i) {
                    int u = free_u[rng() % free_u.size()];
                    int ec = ev.est_remove_cost(u, cur);
                    if (tabu_rem[u] > it) ec += g.w * 2;
                    cands.push_back({ec, u});
                }
                sort(cands.begin(), cands.end());
                int eval_k = min((int)cands.size(), cand_rem_k);
                cur[v_add] = 1;
                int last_u = -1;
                for (int i = 0; i < eval_k; ++i) {
                    int u = cands[i].second;
                    if (u == last_u) continue;
                    last_u = u;
                    cur[u] = 0;
                    auto er = ev.evaluate(cur, false, -1, use_dyn);
                    if (er.valid) { shared.submit(g, ev, cur, rng, "neck-tourney"); goto done_restart; }
                    int64_t eff = er.energy + ((tabu_rem[u] > it) ? 80 : 0);
                    if (eff < best_eff) { best_eff = eff; best_er = er; best_u = u; }
                    cur[u] = 1;
                }
                cur[v_add] = 0;
            }

            if (best_u < 0) continue;
            int64_t delta = best_er.energy - cur_er.energy;
            bool accept = (delta <= 0) || (((double)(rng() & 0xFFFFFF) / (double)0x1000000) < exp(-(double)delta / max(0.05, temp)));
            if (accept) {
                cur[v_add] = 1;
                cur[best_u] = 0;
                neck_cnt[g.neck_id[v_add]]++;
                neck_cnt[g.neck_id[best_u]]--;
                tabu_rem[v_add] = it + tenure;
                tabu_add[best_u] = it + tenure;
                cur_er = ev.evaluate(cur, true, -1, use_dyn);
                if (cur_er.energy < best_local_e) { best_local_e = cur_er.energy; stall = 0; }
                else stall++;
            } else {
                stall++;
            }

            // Breakout weight bump + kick when stuck!
            if (stall > 500) {
                ev.bump_dyn_weights();
                int kicks = 2 + (int)(rng() % 3);
                for (int ks = 0; ks < kicks; ++ks) {
                    if ((rng() & 1) == 0) {
                        int nid = (int)(rng() % g.necklaces.size());
                        const auto& cyc = g.necklaces[nid];
                        if (cyc.size() >= 2) {
                            int u = -1, v = -1;
                            for (int x : cyc) { if (cur[x]) u = x; else v = x; }
                            if (u >= 0 && v >= 0) { cur[u] = 0; cur[v] = 1; }
                        }
                    } else if (!ev.viol_list.empty()) {
                        int va = ev.viol_list[rng() % ev.viol_list.size()];
                        free_u.clear();
                        for (int u = 0; u < g.n; ++u) if (cur[u] && neck_cnt[g.neck_id[u]] >= 2) free_u.push_back(u);
                        if (!free_u.empty()) {
                            int ur = free_u[rng() % free_u.size()];
                            cur[va] = 1; cur[ur] = 0;
                            neck_cnt[g.neck_id[va]]++;
                            neck_cnt[g.neck_id[ur]]--;
                        }
                    }
                    cur_er = ev.evaluate(cur, true, -1, use_dyn);
                    if (cur_er.valid) { shared.submit(g, ev, cur, rng, "neck-kick"); goto done_restart; }
                }
                best_local_e = cur_er.energy;
                stall = 0;
            }
        }
    done_restart:
        restart++;
    }
}

// Worker Mode B: Plateau Diversification + Exact Small-Ruin & Necklace-Cluster BnB Repair (r -> r-1)
static void worker_ruin_bnb(int tid, const Graph& g, SharedState& shared, double time_limit, int target_stop) {
    mt19937_64 rng(0xd1b54a32d192ed03ULL ^ ((uint64_t)(tid + 11) * 0x94d049bb133111ebULL) ^
                   (uint64_t)chrono::high_resolution_clock::now().time_since_epoch().count());
    Evaluator ev(g);

    vector<int> in_u;
    in_u.reserve(g.n);
    vector<uint8_t> vis(g.n);
    vector<int> bfs;
    bfs.reserve(g.n);

    int round = 0;
    while (!shared.stop.load(memory_order_relaxed)) {
        double elapsed = chrono::duration<double>(chrono::steady_clock::now() - shared.start_time).count();
        if (elapsed >= time_limit) break;
        if (target_stop > 0 && shared.best_size.load() <= target_stop) break;

        vector<uint8_t> cur;
        int base_sz = 0;
        shared.copy_best(cur, base_sz);
        if (cur.empty() || base_sz <= (int)g.necklaces.size()) break;

        int psteps = (round % 3 == 0) ? 0 : (10 + (round % 5) * 20);
        if (psteps > 0 && plateau_walk(g, ev, cur, psteps, rng)) {
            shared.submit(g, ev, cur, rng, "bnb-plateau");
            continue;
        }

        int attempts = 35;
        for (int a = 0; a < attempts; ++a) {
            if (shared.best_size.load(memory_order_relaxed) < base_sz) break;
            double el = chrono::duration<double>(chrono::steady_clock::now() - shared.start_time).count();
            if (el >= time_limit) break;

            in_u.clear();
            for (int u = 0; u < g.n; ++u) if (cur[u] && !g.is_loop[u]) in_u.push_back(u);
            if ((int)in_u.size() < 3) break;

            vector<int> ruined;
            if ((a & 1) == 0) {
                // Mode 1: Localized vertex BFS ruin of r in 2..6 UHS vertices
                int r = 2 + (int)(rng() % 5);
                int seed = in_u[rng() % in_u.size()];
                fill(vis.begin(), vis.end(), 0);
                bfs.clear();
                bfs.push_back(seed);
                vis[seed] = 1;
                ruined.push_back(seed);
                int bh = 0;
                while (bh < (int)bfs.size() && (int)ruined.size() < r) {
                    int u = bfs[bh++];
                    int nbrs[8]; int nc = 0;
                    for (int c = 0; c < g.sigma; ++c) { nbrs[nc++] = g.out_adj[u][c]; nbrs[nc++] = g.in_adj[u][c]; }
                    for (int i = nc - 1; i > 0; --i) swap(nbrs[i], nbrs[rng() % (i + 1)]);
                    for (int i = 0; i < nc && (int)ruined.size() < r; ++i) {
                        int v = nbrs[i];
                        if (!vis[v]) {
                            vis[v] = 1;
                            bfs.push_back(v);
                            if (cur[v] && !g.is_loop[v]) ruined.push_back(v);
                        }
                    }
                }
            } else {
                // Mode 2: Whole-necklace cluster ruin (2..4 adjacent necklaces, prioritizing >=2 hit necklaces!)
                int seed_u = in_u[rng() % in_u.size()];
                int snid = g.neck_id[seed_u];
                vector<int> nlist = {snid};
                int want_n = 2 + (int)(rng() % 3);
                for (int idx = 0; idx < (int)nlist.size() && (int)nlist.size() < want_n; ++idx) {
                    int nid = nlist[idx];
                    if (g.neck_adj[nid].empty()) continue;
                    int nb = g.neck_adj[nid][rng() % g.neck_adj[nid].size()];
                    if (g.necklaces[nb].size() >= 2 && find(nlist.begin(), nlist.end(), nb) == nlist.end()) {
                        nlist.push_back(nb);
                    }
                }
                for (int nid : nlist) {
                    for (int u : g.necklaces[nid]) {
                        if (cur[u] && !g.is_loop[u]) ruined.push_back(u);
                    }
                }
                if ((int)ruined.size() > 7) ruined.resize(7);
            }
            if ((int)ruined.size() < 2) continue;

            vector<uint8_t> trial = cur;
            for (int u : ruined) trial[u] = 0;
            int r = (int)ruined.size();
            int nodes_left = (r <= 3) ? 1000 : ((r == 4) ? 2000 : ((r == 5) ? 3500 : 5000));
            if (ev.bnb_repair(trial, r - 1, nodes_left)) {
                shared.submit(g, ev, std::move(trial), rng, "ruin-bnb");
                break;
            }
        }
        round++;
    }
}

static void run_minwalk_mode(const Graph& g, int threads, double time_limit, const string& out_path) {
    mutex mtx;
    atomic<int> best_mw{1000000000};
    vector<uint8_t> best_uhs;
    auto t0 = chrono::steady_clock::now();

    {
        Evaluator ev(g);
        auto myk = ev.build_mykkeltveit(0);
        auto er = ev.evaluate(myk, false, g.n);
        if (er.acyclic) {
            best_mw.store(er.max_walk);
            best_uhs = myk;
            if (!out_path.empty()) save_witness_json(g, best_uhs, out_path, er.max_walk + 1);
            printf("[  0.00s] MYKKELTVEIT (%d,%d): |U|=%zu acyclic=1 max_walk=%d (EXACT OPT FOR ALL w>=%d!)\n",
                   g.sigma, g.k, g.necklaces.size(), er.max_walk, er.max_walk + 1);
            fflush(stdout);
        }
    }

    auto worker = [&](int tid) {
        mt19937_64 rng(0x123456789abcdef0ULL ^ ((uint64_t)(tid + 7) * 0x9e3779b97f4a7c15ULL));
        Evaluator ev(g);
        vector<int> multi_necks;
        for (int i = 0; i < (int)g.necklaces.size(); ++i) if (g.necklaces[i].size() >= 2) multi_necks.push_back(i);

        int restart = 0;
        while (true) {
            double el = chrono::duration<double>(chrono::steady_clock::now() - t0).count();
            if (el >= time_limit) break;

            vector<uint8_t> cur;
            int cur_best = best_mw.load();
            if (restart % 3 != 0 && cur_best < 1000000000) {
                lock_guard<mutex> lk(mtx);
                cur = best_uhs;
            } else {
                cur = ev.build_mykkeltveit(restart % g.sigma, (restart / g.sigma) % 2 == 1);
            }
            if (restart > 0) {
                int kicks = 2 + (restart % 10);
                for (int ks = 0; ks < kicks; ++ks) {
                    int nid = multi_necks[rng() % multi_necks.size()];
                    const auto& cyc = g.necklaces[nid];
                    for (int u : cyc) cur[u] = 0;
                    cur[cyc[rng() % cyc.size()]] = 1;
                }
            }

            int target_w = max(2, best_mw.load());
            bool use_dyn = (tid % 2 == 1);
            ev.reset_dyn_weights();
            auto cur_er = ev.evaluate(cur, true, target_w, use_dyn);
            int max_iters = (g.n <= 512) ? 100000 : ((g.n <= 1024) ? 55000 : 25000);
            double T0 = (tid % 2 == 0) ? 160.0 : 420.0;
            double T1 = 0.6;
            int stall = 0;

            for (int it = 1; it <= max_iters; ++it) {
                if ((it & 255) == 0) {
                    double e2 = chrono::duration<double>(chrono::steady_clock::now() - t0).count();
                    if (e2 >= time_limit) break;
                    int bm = best_mw.load();
                    if (bm < target_w) {
                        target_w = bm;
                        ev.reset_dyn_weights();
                        cur_er = ev.evaluate(cur, true, target_w, use_dyn);
                    }
                }
                double frac = (double)it / max_iters;
                double temp = T0 * pow(T1 / T0, frac);

                int nid = -1;
                if (!ev.viol_list.empty() && (rng() % 100) < 75) {
                    int v = ev.viol_list[rng() % ev.viol_list.size()];
                    nid = g.neck_id[v];
                    if (g.necklaces[nid].size() <= 1) nid = multi_necks[rng() % multi_necks.size()];
                } else {
                    nid = multi_necks[rng() % multi_necks.size()];
                }
                const auto& cyc = g.necklaces[nid];
                int old_u = -1;
                for (int x : cyc) if (cur[x]) { old_u = x; break; }
                int best_v = -1;
                EvalResult best_er;
                best_er.energy = (1LL << 60);
                cur[old_u] = 0;
                for (int v : cyc) {
                    if (v == old_u) continue;
                    cur[v] = 1;
                    auto er = ev.evaluate(cur, false, target_w, use_dyn);
                    if (er.acyclic && er.max_walk < best_mw.load(memory_order_relaxed)) {
                        lock_guard<mutex> lk(mtx);
                        if (er.max_walk < best_mw.load()) {
                            best_mw.store(er.max_walk);
                            best_uhs = cur;
                            if (!out_path.empty()) save_witness_json(g, best_uhs, out_path, er.max_walk + 1);
                            double e3 = chrono::duration<double>(chrono::steady_clock::now() - t0).count();
                            printf("[%6.2fs] NEW MIN-WALK (%d,%d): |U|=%zu max_walk=%d (EXACT OPT FOR ALL w>=%d!)\n",
                                   e3, g.sigma, g.k, g.necklaces.size(), er.max_walk, er.max_walk + 1);
                            fflush(stdout);
                        }
                        target_w = best_mw.load();
                    }
                    if (er.energy < best_er.energy) { best_er = er; best_v = v; }
                    cur[v] = 0;
                }
                if (best_v >= 0) {
                    int64_t delta = best_er.energy - cur_er.energy;
                    bool acc = (delta <= 0) || (((double)(rng() & 0xFFFFFF) / (double)0x1000000) < exp(-(double)delta / max(0.05, temp)));
                    if (acc) {
                        cur[best_v] = 1;
                        cur_er = ev.evaluate(cur, true, target_w, use_dyn);
                        if (delta < 0) stall = 0; else stall++;
                    } else {
                        cur[old_u] = 1;
                        stall++;
                    }
                } else {
                    cur[old_u] = 1;
                    stall++;
                }
                if (use_dyn && stall > 400) {
                    ev.bump_dyn_weights();
                    cur_er = ev.evaluate(cur, true, target_w, use_dyn);
                    stall = 0;
                }
            }
            restart++;
        }
    };

    vector<thread> pool;
    for (int t = 0; t < threads; ++t) pool.emplace_back(worker, t);
    for (auto& th : pool) th.join();
    printf("FINAL MIN-WALK (%d,%d): |U|=%zu min_max_walk=%d (certifies EXACT OPT for all w >= %d)\n",
           g.sigma, g.k, g.necklaces.size(), best_mw.load(), best_mw.load() + 1);
}

int main(int argc, char** argv) {
    int sigma = 2, k = 8, w = 10;
    double time_limit = 20.0;
    int threads = 6;
    int target_stop = 0;
    string mode = "opt";
    string init_path = "";
    string out_path = "";

    for (int i = 1; i < argc; ++i) {
        string arg = argv[i];
        if (arg == "--sigma" && i + 1 < argc) sigma = stoi(argv[++i]);
        else if (arg == "--k" && i + 1 < argc) k = stoi(argv[++i]);
        else if (arg == "--w" && i + 1 < argc) w = stoi(argv[++i]);
        else if (arg == "--time" && i + 1 < argc) time_limit = stod(argv[++i]);
        else if (arg == "--threads" && i + 1 < argc) threads = min(8, max(1, stoi(argv[++i])));
        else if (arg == "--target" && i + 1 < argc) target_stop = stoi(argv[++i]);
        else if (arg == "--mode" && i + 1 < argc) mode = argv[++i];
        else if (arg == "--init" && i + 1 < argc) init_path = argv[++i];
        else if (arg == "--out" && i + 1 < argc) out_path = argv[++i];
    }

    Graph g(sigma, k, w);
    if (mode == "minwalk") {
        printf("=== UHS Min-Walk Exact-Mykkeltveit Search V4: B(%d,%d) |V|=%d Myk=%zu threads=%d time=%.1fs ===\n",
               sigma, k, g.n, g.necklaces.size(), threads, time_limit);
        run_minwalk_mode(g, threads, time_limit, out_path);
        return 0;
    }

    SharedState shared;
    shared.out_path = out_path;
    shared.start_time = chrono::steady_clock::now();

    printf("=== UHS C++20 Optimizer V4 (Multi-Basin + Dynamic Weights + BnB): B(%d,%d) |V|=%d w=%d Myk=%zu threads=%d time=%.1fs ===\n",
           sigma, k, g.n, w, g.necklaces.size(), threads, time_limit);
    fflush(stdout);

    if (!init_path.empty()) {
        vector<uint8_t> init_uhs;
        if (load_witness_json(g, init_path, init_uhs)) {
            Evaluator ev(g);
            mt19937_64 rng(42);
            if (ev.is_valid_fast(init_uhs)) {
                shared.submit(g, ev, std::move(init_uhs), rng, "loaded");
            }
        }
    }

    {
        Evaluator ev(g);
        mt19937_64 rng(1234567);
        int n_starts = (g.n <= 1024) ? 6 : 3;
        for (int s = 0; s < n_starts; ++s) {
            auto u = ev.build_initial_uhs(rng, s);
            shared.submit(g, ev, std::move(u), rng, (s < 2 * sigma) ? "myk-docks" : "pert-docks");
        }
    }

    vector<thread> pool;
    // Portfolio across `threads` (<= 8):
    //   2 threads: Cold-Basin Multi-Start Unlocked SA (fresh basins!)
    //   1-2 threads: Best-Basin Unlocked SA with Dynamic Weights
    //   1-2 threads: Fixed-Cardinality Tournament Tabu/SA with Dynamic Weights
    //   1-2 threads: Plateau + Exact Ruin/Necklace-Cluster BnB
    int n_bnb = max(1, threads / 4);
    int n_cold = max(1, threads / 3);
    int n_unlk = max(1, (threads - n_bnb - n_cold) / 2);
    int n_fix = max(0, threads - n_bnb - n_cold - n_unlk);
    for (int t = 0; t < n_cold; ++t) pool.emplace_back(worker_unlocked_sa, t, true, cref(g), ref(shared), time_limit, target_stop);
    for (int t = 0; t < n_unlk; ++t) pool.emplace_back(worker_unlocked_sa, 10 + t, false, cref(g), ref(shared), time_limit, target_stop);
    for (int t = 0; t < n_fix; ++t) pool.emplace_back(worker_necklace_sa, t, cref(g), ref(shared), time_limit, target_stop);
    for (int t = 0; t < n_bnb; ++t) pool.emplace_back(worker_ruin_bnb, t, cref(g), ref(shared), time_limit, target_stop);
    for (auto& th : pool) th.join();

    Evaluator ev(g);
    int mw = 0;
    bool ok = ev.is_valid_fast(shared.best_uhs, &mw);
    printf("FINAL (%d,%d,%d): valid=%d |U|=%d/%d (%.5f) max_walk=%d/%d\n",
           sigma, k, w, (int)ok, shared.best_size.load(), g.n,
           (double)shared.best_size.load() / g.n, mw, w - 1);
    return ok ? 0 : 1;
}
