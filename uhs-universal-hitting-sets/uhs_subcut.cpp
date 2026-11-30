// Fast C++20 Exact Induced-Subgraph UHS Solver (tau_w(H)) + Minimal Cut Shrinker
// Reads graph spec (sigma, k, w) and queries (subset H + fractional weights x_v) via stdin,
// computes EXACT minimum UHS size tau_w(H) on induced subgraph B(sigma, k)[H],
// and optionally shrinks H to an irreducible vertex-critical subset H' with tau_w(H') = tau_w(H)!
//
// Compile: clang++ -std=c++20 -O3 -march=native uhs_subcut.cpp -o uhs_subcut

#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <iostream>
#include <numeric>
#include <sstream>
#include <string>
#include <vector>

using namespace std;

struct SubgraphSolver {
    int m; // number of vertices in subgraph H (m <= 64)
    int w;
    vector<vector<int>> out_adj;
    vector<vector<int>> in_adj;
    vector<uint8_t> is_loop;

    SubgraphSolver(int mm, int ww, const vector<vector<int>>& oa)
        : m(mm), w(ww), out_adj(oa), in_adj(mm), is_loop(mm, 0) {
        for (int u = 0; u < m; ++u) {
            for (int v : out_adj[u]) {
                in_adj[v].push_back(u);
                if (u == v) is_loop[u] = 1;
            }
        }
    }

    // Check feasibility on active subset (rem_mask has 1 for remaining vertices)
    // Also finds either a shortest cycle or a length-w path if invalid.
    bool find_witness(uint64_t rem_mask, vector<int>& witness, bool& is_cyc) const {
        witness.clear();
        is_cyc = false;
        if (rem_mask == 0) return true;

        int indeg[64];
        int fwd[64];
        int pred[64];
        int q[64];
        int qh = 0, qt = 0;
        int rem_cnt = 0;

        for (int u = 0; u < m; ++u) {
            if (!(rem_mask & (1ULL << u))) continue;
            if (is_loop[u]) {
                is_cyc = true;
                witness.push_back(u);
                return false;
            }
            rem_cnt++;
            int d = 0;
            for (int p : in_adj[u]) {
                if (rem_mask & (1ULL << p)) d++;
            }
            indeg[u] = d;
            fwd[u] = 1;
            pred[u] = -1;
            if (d == 0) q[qt++] = u;
        }

        int best_end = -1, max_w = 0;
        while (qh < qt) {
            int u = q[qh++];
            int du = fwd[u];
            if (du > max_w) { max_w = du; best_end = u; }
            for (int v : out_adj[u]) {
                if (!(rem_mask & (1ULL << v))) continue;
                if (du + 1 > fwd[v]) {
                    fwd[v] = du + 1;
                    pred[v] = u;
                }
                if (--indeg[v] == 0) q[qt++] = v;
            }
        }

        if (qt < rem_cnt) {
            // Find shortest cycle among vertices with indeg > 0 via BFS
            is_cyc = true;
            uint64_t cyc_mask = 0;
            for (int u = 0; u < m; ++u) {
                if ((rem_mask & (1ULL << u)) && indeg[u] > 0) cyc_mask |= (1ULL << u);
            }
            int best_len = 1000;
            int dist[64], par[64], bq[64];
            for (int s = 0; s < m; ++s) {
                if (!(cyc_mask & (1ULL << s))) continue;
                for (int i = 0; i < m; ++i) dist[i] = -1;
                int bh = 0, bt = 0;
                dist[s] = 0;
                bq[bt++] = s;
                int found_u = -1;
                while (bh < bt) {
                    int u = bq[bh++];
                    if (dist[u] + 1 >= best_len) break;
                    for (int v : out_adj[u]) {
                        if (!(cyc_mask & (1ULL << v))) continue;
                        if (v == s) { found_u = u; break; }
                        if (dist[v] == -1) {
                            dist[v] = dist[u] + 1;
                            par[v] = u;
                            bq[bt++] = v;
                        }
                    }
                    if (found_u != -1) break;
                }
                if (found_u != -1 && dist[found_u] + 1 < best_len) {
                    best_len = dist[found_u] + 1;
                    witness.clear();
                    int cur = found_u;
                    while (cur != s) { witness.push_back(cur); cur = par[cur]; }
                    witness.push_back(s);
                    if (best_len <= 2) break;
                }
            }
            return false;
        }

        if (max_w >= w) {
            int cur = best_end;
            for (int i = 0; i < w && cur != -1; ++i) {
                witness.push_back(cur);
                cur = pred[cur];
            }
            return false;
        }
        return true;
    }

    // Fast greedy disjoint witness packing lower bound on remaining vertices
    int packing_lb(uint64_t rem_mask) const {
        int lb = 0;
        uint64_t cur = rem_mask;
        vector<int> wit;
        bool is_c = false;
        while (!find_witness(cur, wit, is_c)) {
            lb++;
            for (int v : wit) cur &= ~(1ULL << v);
        }
        return lb;
    }

    // Exact decision: does there exist a UHS of size <= budget for rem_mask?
    // Returns 1 (YES), 0 (NO), -1 (NODE LIMIT EXCEEDED)
    int can_solve(uint64_t rem_mask, int budget, int& nodes_left) const {
        if (nodes_left <= 0) return -1;
        nodes_left--;

        // Strip self-loops directly
        for (int u = 0; u < m; ++u) {
            if ((rem_mask & (1ULL << u)) && is_loop[u]) {
                rem_mask &= ~(1ULL << u);
                budget--;
                if (budget < 0) return 0;
            }
        }

        vector<int> wit;
        bool is_c = false;
        if (find_witness(rem_mask, wit, is_c)) return 1;
        if (budget <= 0) return 0;

        // Packing lower bound (exact admissible!)
        int plb = 1;
        {
            uint64_t tmp = rem_mask;
            for (int v : wit) tmp &= ~(1ULL << v);
            plb += packing_lb(tmp);
        }
        if (plb > budget) return 0;

        if (budget == 1) {
            vector<int> dummy;
            bool dc = false;
            for (int v : wit) {
                if (find_witness(rem_mask & ~(1ULL << v), dummy, dc)) return 1;
            }
            return 0;
        }

        // Order branching vertices by degree in rem_mask descending
        vector<pair<int, int>> ord;
        ord.reserve(wit.size());
        for (int v : wit) {
            int deg = 0;
            for (int nxt : out_adj[v]) if (rem_mask & (1ULL << nxt)) deg++;
            for (int prv : in_adj[v]) if (rem_mask & (1ULL << prv)) deg++;
            ord.push_back({-deg, v});
        }
        sort(ord.begin(), ord.end());

        // Exact hitting-set branching: for branch i, pick ord[i] AND forbid ord[0..i-1]?
        // WAIT: forbidding ord[0..i-1] (keeping them in rem_mask) is valid, we don't even need a forbidden mask
        // unless we enforce not deleting them later; simple branching without forbidden mask is already 100% sound
        // and we CAN add a forbidden mask to avoid duplicate search states!
        return branch_with_forbid(rem_mask, 0ULL, budget, nodes_left, ord);
    }

    int branch_with_forbid(uint64_t rem_mask, uint64_t forbid_mask, int budget, int& nodes_left,
                           const vector<pair<int, int>>& pre_ord) const {
        uint64_t fmask = forbid_mask;
        for (auto [_, v] : pre_ord) {
            if (fmask & (1ULL << v)) continue;
            int r = can_solve_forbid(rem_mask & ~(1ULL << v), fmask, budget - 1, nodes_left);
            if (r == 1) return 1;
            if (r == -1) return -1;
            fmask |= (1ULL << v); // in all remaining branches, v is NOT deleted!
        }
        return 0;
    }

    int can_solve_forbid(uint64_t rem_mask, uint64_t forbid_mask, int budget, int& nodes_left) const {
        if (nodes_left <= 0) return -1;
        nodes_left--;

        for (int u = 0; u < m; ++u) {
            if ((rem_mask & (1ULL << u)) && is_loop[u]) {
                if (forbid_mask & (1ULL << u)) return 0;
                rem_mask &= ~(1ULL << u);
                budget--;
                if (budget < 0) return 0;
            }
        }

        vector<int> wit;
        bool is_c = false;
        if (find_witness(rem_mask, wit, is_c)) return 1;
        if (budget <= 0) return 0;

        // Check if any vertex in wit is NOT forbidden
        vector<pair<int, int>> ord;
        ord.reserve(wit.size());
        for (int v : wit) {
            if (forbid_mask & (1ULL << v)) continue;
            int deg = 0;
            for (int nxt : out_adj[v]) if (rem_mask & (1ULL << nxt)) deg++;
            for (int prv : in_adj[v]) if (rem_mask & (1ULL << prv)) deg++;
            ord.push_back({-deg, v});
        }
        if (ord.empty()) return 0; // All vertices of a violated cycle/walk are forbidden!

        // Packing lower bound (admissible regardless of forbid_mask)
        if (budget >= 2) {
            uint64_t tmp = rem_mask;
            for (int v : wit) tmp &= ~(1ULL << v);
            if (1 + packing_lb(tmp) > budget) return 0;
        }

        if (budget == 1) {
            vector<int> dummy;
            bool dc = false;
            for (auto [_, v] : ord) {
                if (find_witness(rem_mask & ~(1ULL << v), dummy, dc)) return 1;
            }
            return 0;
        }

        sort(ord.begin(), ord.end());
        return branch_with_forbid(rem_mask, forbid_mask, budget, nodes_left, ord);
    }

    // Compute exact tau_w(rem_mask) by iterative deepening from packing_lb!
    // Returns -1 if node limit exceeded.
    int exact_tau(uint64_t rem_mask, int max_nodes) const {
        int lb = packing_lb(rem_mask);
        for (int b = lb; b <= m; ++b) {
            int nl = max_nodes;
            int r = can_solve_forbid(rem_mask, 0ULL, b, nl);
            if (r == 1) return b;
            if (r == -1) return -1;
        }
        return m;
    }
};

int main() {
    ios::sync_with_stdio(false);
    cin.tie(nullptr);

    int sigma, k, w;
    if (!(cin >> sigma >> k >> w)) return 0;
    int n = 1;
    for (int i = 0; i < k; ++i) n *= sigma;
    int mod = n / sigma;

    // Protocol per query:
    //   m max_nodes shrink_flag
    //   v_0 v_1 ... v_{m-1}
    // Output per query:
    //   tau shrunk_m v'_0 ... v'_{shrunk_m-1}
    //   (tau = -1 if timeout)
    int m, max_nodes, shrink_flag;
    while (cin >> m >> max_nodes >> shrink_flag) {
        if (m <= 0 || m > 60) {
            cout << "-1 0\n" << flush;
            vector<int> skip(max(0, m));
            for (int i = 0; i < m; ++i) cin >> skip[i];
            continue;
        }
        vector<int> verts(m);
        vector<int> pos(n, -1);
        for (int i = 0; i < m; ++i) {
            cin >> verts[i];
            pos[verts[i]] = i;
        }
        vector<vector<int>> oa(m);
        for (int i = 0; i < m; ++i) {
            int u = verts[i];
            int base = (u % mod) * sigma;
            for (int c = 0; c < sigma; ++c) {
                int v = base + c;
                if (pos[v] >= 0) oa[i].push_back(pos[v]);
            }
        }
        SubgraphSolver ss(m, w, oa);
        uint64_t mask = (m == 64) ? ~0ULL : ((1ULL << m) - 1ULL);
        int tau = ss.exact_tau(mask, max_nodes);
        if (tau <= 0) {
            cout << tau << " 0\n" << flush;
            continue;
        }
        if (shrink_flag && tau >= 1) {
            // Try dropping vertices in the GIVEN order (caller orders largest x_v first!)
            for (int i = 0; i < m; ++i) {
                uint64_t next_mask = mask & ~(1ULL << i);
                int nl = max_nodes / 2;
                int r = ss.can_solve_forbid(next_mask, 0ULL, tau - 1, nl);
                if (r == 0) {
                    // Still UNSAT at tau - 1 => tau_w(H \ {i}) == tau! Drop i!
                    mask = next_mask;
                }
            }
        }
        vector<int> kept;
        for (int i = 0; i < m; ++i) {
            if (mask & (1ULL << i)) kept.push_back(verts[i]);
        }
        cout << tau << " " << kept.size();
        for (int v : kept) cout << " " << v;
        cout << "\n" << flush;
    }
    return 0;
}
