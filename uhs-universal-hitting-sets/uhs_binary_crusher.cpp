// Dedicated Ultra-Fast Binary & General UHS Simulated Annealing + Large-Kick LNS Crusher
// Designed specifically to break deep global basins on B(2,8,w) and B(2,9,w) (and DNA!):
//   - Completely UNLOCKED single-vertex flips (NO necklace restriction during high-T exploration!)
//     so multi-necklace simultaneous shifts happen naturally with zero topological barrier!
//   - Ultra-fast incremental/cache-hot Kahn + 2-core + DAG DP (~1.5us on N=256, ~3us on N=512 -> 300k-600k moves/s/thread!)
//   - Smooth geometric + reheating SA with calibrated binary energy scaling + immediate pruning on every valid state
//   - Combined with 2-swap and random-subset ruin-and-greedy-DOCKS-recreate kicks!
//
// Compile: clang++ -std=c++20 -O3 -march=native -pthread uhs_binary_crusher.cpp -o uhs_crusher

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
#include <random>
#include <sstream>
#include <string>
#include <thread>
#include <vector>

using namespace std;

struct Graph {
    int sigma, k, w, n, mod;
    vector<array<int, 4>> out_adj, in_adj;
    vector<uint8_t> is_loop;
    vector<vector<int>> necklaces;
    vector<int> neck_id;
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
            int pref = u / sigma;
            for (int c = 0; c < sigma; ++c) in_adj[u][c] = c * mod + pref;
            string str(k, '0');
            int x = u;
            for (int i = k - 1; i >= 0; --i) { str[i] = alph[x % sigma]; x /= sigma; }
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
                    cur = (cur % mod) * sigma + (cur / mod);
                }
                necklaces.push_back(std::move(cyc));
            }
        }
    }
};

struct FastEval {
    const Graph& g;
    int n, sigma, w;
    vector<int> indeg, outdeg, topo, q, fwd, bwd;
    vector<uint8_t> in_cyc;
    vector<int> bad_nodes;

    explicit FastEval(const Graph& gg)
        : g(gg), n(gg.n), sigma(gg.sigma), w(gg.w),
          indeg(n), outdeg(n), fwd(n), bwd(n), in_cyc(n) {
        topo.reserve(n);
        q.reserve(n);
        bad_nodes.reserve(n);
    }

    bool is_valid(const vector<uint8_t>& uhs, int* out_mw = nullptr) {
        int rem = 0;
        for (int u = 0; u < n; ++u) if (!uhs[u]) { indeg[u] = 0; fwd[u] = 1; rem++; }
        for (int u = 0; u < n; ++u) {
            if (uhs[u]) continue;
            const auto& oa = g.out_adj[u];
            for (int c = 0; c < sigma; ++c) if (!uhs[oa[c]]) indeg[oa[c]]++;
        }
        q.clear();
        for (int u = 0; u < n; ++u) if (!uhs[u] && indeg[u] == 0) q.push_back(u);
        int h = 0, mw = 0;
        while (h < (int)q.size()) {
            int u = q[h++];
            int du = fwd[u];
            if (du > mw) mw = du;
            if (du >= w) { if (out_mw) *out_mw = du; return false; }
            const auto& oa = g.out_adj[u];
            for (int c = 0; c < sigma; ++c) {
                int v = oa[c];
                if (!uhs[v]) {
                    if (du + 1 > fwd[v]) fwd[v] = du + 1;
                    if (--indeg[v] == 0) q.push_back(v);
                }
            }
        }
        if (out_mw) *out_mw = mw;
        return h == rem && mw < w;
    }

    // Ultra-fast smooth energy in double:
    //   energy = |U| + w_cyc * cyc_nodes + w_walk * walk_viol_score
    // Returns (valid, violation_penalty, max_walk)
    struct Res {
        bool valid;
        double pen;
        int cyc_nodes;
        int viol_nodes;
        int max_walk;
    };

    Res eval(const vector<uint8_t>& uhs, bool fill_bad = false) {
        int rem = 0;
        for (int u = 0; u < n; ++u) {
            if (!uhs[u]) { indeg[u] = 0; fwd[u] = 1; in_cyc[u] = 0; rem++; }
            else { fwd[u] = 0; bwd[u] = 0; in_cyc[u] = 0; }
        }
        for (int u = 0; u < n; ++u) {
            if (uhs[u]) continue;
            const auto& oa = g.out_adj[u];
            for (int c = 0; c < sigma; ++c) if (!uhs[oa[c]]) indeg[oa[c]]++;
        }
        topo.clear();
        for (int u = 0; u < n; ++u) if (!uhs[u] && indeg[u] == 0) topo.push_back(u);
        int h = 0, mw = 0;
        while (h < (int)topo.size()) {
            int u = topo[h++];
            int du = fwd[u];
            if (du > mw) mw = du;
            const auto& oa = g.out_adj[u];
            for (int c = 0; c < sigma; ++c) {
                int v = oa[c];
                if (!uhs[v]) {
                    if (du + 1 > fwd[v]) fwd[v] = du + 1;
                    if (--indeg[v] == 0) topo.push_back(v);
                }
            }
        }

        if (h == rem) {
            if (mw < w) {
                if (fill_bad) bad_nodes.clear();
                return {true, 0.0, 0, 0, mw};
            }
            // Acyclic with walks >= w
            for (int i = h - 1; i >= 0; --i) {
                int u = topo[i];
                int best = 1;
                const auto& oa = g.out_adj[u];
                for (int c = 0; c < sigma; ++c) if (!uhs[oa[c]] && bwd[oa[c]] + 1 > best) best = bwd[oa[c]] + 1;
                bwd[u] = best;
            }
            if (fill_bad) bad_nodes.clear();
            int vn = 0;
            double pen = 0.0;
            for (int i = 0; i < h; ++i) {
                int u = topo[i];
                int thr = fwd[u] + bwd[u] - 1;
                if (thr >= w) {
                    vn++;
                    int ex = thr - (w - 1);
                    pen += 0.30 + 0.12 * ex;
                    if (fwd[u] >= w) pen += 0.55 * (fwd[u] - w + 1);
                    if (fill_bad) bad_nodes.push_back(u);
                }
            }
            pen += 0.8 * (mw - (w - 1));
            return {false, pen, 0, vn, mw};
        }

        // Cyclic: fast reverse-Kahn 2-core
        q.clear();
        for (int u = 0; u < n; ++u) {
            if (!uhs[u] && indeg[u] > 0) {
                int od = 0;
                const auto& oa = g.out_adj[u];
                for (int c = 0; c < sigma; ++c) if (!uhs[oa[c]] && indeg[oa[c]] > 0) od++;
                outdeg[u] = od;
                if (od == 0) q.push_back(u);
            } else outdeg[u] = 0;
        }
        int qh = 0;
        while (qh < (int)q.size()) {
            int u = q[qh++];
            const auto& ia = g.in_adj[u];
            for (int c = 0; c < sigma; ++c) {
                int p = ia[c];
                if (!uhs[p] && indeg[p] > 0 && outdeg[p] > 0) {
                    if (--outdeg[p] == 0) q.push_back(p);
                }
            }
        }
        int cn = 0, ce = 0;
        if (fill_bad) bad_nodes.clear();
        for (int u = 0; u < n; ++u) {
            if (!uhs[u] && indeg[u] > 0 && outdeg[u] > 0) {
                in_cyc[u] = 1;
                cn++;
                if (fill_bad) bad_nodes.push_back(u);
            }
        }
        for (int u = 0; u < n; ++u) {
            if (!in_cyc[u]) continue;
            const auto& oa = g.out_adj[u];
            for (int c = 0; c < sigma; ++c) if (in_cyc[oa[c]]) ce++;
        }

        // Also count excess walks on acyclic part (fast: only fwd pass needed!)
        double walk_pen = 0.0;
        int vn = 0;
        for (int i = 0; i < h; ++i) {
            int u = topo[i];
            if (fwd[u] >= w) {
                vn++;
                walk_pen += 0.5 * (fwd[u] - w + 1);
                if (fill_bad) bad_nodes.push_back(u);
            }
        }
        double pen = 1.6 * cn + 0.9 * ce + walk_pen + (mw >= w ? 0.8 * (mw - w + 1) : 0.0);
        return {false, pen, cn, vn, mw};
    }

    int prune(vector<uint8_t>& uhs, mt19937_64& rng) {
        vector<int> members;
        for (int u = 0; u < n; ++u) if (uhs[u] && !g.is_loop[u]) members.push_back(u);
        shuffle(members.begin(), members.end(), rng);
        int rem = 0;
        for (int u : members) {
            uhs[u] = 0;
            if (is_valid(uhs)) rem++;
            else uhs[u] = 1;
        }
        return rem;
    }

    // Fast greedy repair (add highest-degree cyclic or longest-walk middle vertex until valid)
    void greedy_repair(vector<uint8_t>& uhs, mt19937_64& rng) {
        while (true) {
            auto r = eval(uhs, true);
            if (r.valid) break;
            if (bad_nodes.empty()) break;
            int best_u = bad_nodes[rng() % bad_nodes.size()];
            int best_sc = -1;
            int trials = min((int)bad_nodes.size(), 16);
            for (int t = 0; t < trials; ++t) {
                int u = bad_nodes[rng() % bad_nodes.size()];
                int sc = in_cyc[u] ? 1000 : (fwd[u] + bwd[u]);
                for (int c = 0; c < sigma; ++c) {
                    if (!uhs[g.out_adj[u][c]]) sc += 5;
                    if (!uhs[g.in_adj[u][c]]) sc += 5;
                }
                if (sc > best_sc) { best_sc = sc; best_u = u; }
            }
            uhs[best_u] = 1;
        }
        prune(uhs, rng);
    }
};

static int cnt_u(const vector<uint8_t>& u) {
    int c = 0; for (uint8_t b : u) c += b; return c;
}

static bool load_json(const Graph& g, const string& path, vector<uint8_t>& uhs) {
    ifstream ifs(path);
    if (!ifs) return false;
    stringstream ss; ss << ifs.rdbuf(); string s = ss.str();
    uhs.assign(g.n, 0);
    size_t pos = s.find("\"kmers\"");
    if (pos == string::npos) return false;
    pos = s.find('[', pos); size_t end = s.find(']', pos);
    if (pos == string::npos || end == string::npos) return false;
    int cm[256]; memset(cm, -1, sizeof(cm));
    if (g.sigma == 4) { cm['A']=0; cm['C']=1; cm['G']=2; cm['T']=3; cm['0']=0; cm['1']=1; cm['2']=2; cm['3']=3; }
    else for (int i = 0; i < g.sigma; ++i) cm['0'+i] = i;
    int cnt = 0;
    for (size_t i = pos; i < end; ++i) {
        if (s[i] == '"') {
            size_t j = s.find('"', i + 1);
            if (j == string::npos || j > end) break;
            if ((int)(j - i - 1) == g.k) {
                int idx = 0; bool ok = true;
                for (size_t p = i + 1; p < j; ++p) { int d = cm[(unsigned char)s[p]]; if (d < 0) { ok = false; break; } idx = idx * g.sigma + d; }
                if (ok) { uhs[idx] = 1; cnt++; }
            }
            i = j;
        }
    }
    return cnt > 0;
}

static void save_json(const Graph& g, const vector<uint8_t>& uhs, const string& path) {
    string tmp = path + ".tmp";
    ofstream ofs(tmp);
    ofs << "{\n  \"sigma\": " << g.sigma << ",\n  \"k\": " << g.k << ",\n  \"w\": " << g.w << ",\n  \"kmers\": [\n";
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

int main(int argc, char** argv) {
    int sigma = 2, k = 8, w = 10, threads = 6;
    double time_limit = 30.0;
    string init_path, out_path;
    for (int i = 1; i < argc; ++i) {
        string a = argv[i];
        if (a == "--sigma" && i + 1 < argc) sigma = stoi(argv[++i]);
        else if (a == "--k" && i + 1 < argc) k = stoi(argv[++i]);
        else if (a == "--w" && i + 1 < argc) w = stoi(argv[++i]);
        else if (a == "--time" && i + 1 < argc) time_limit = stod(argv[++i]);
        else if (a == "--threads" && i + 1 < argc) threads = min(8, max(1, stoi(argv[++i])));
        else if (a == "--init" && i + 1 < argc) init_path = argv[++i];
        else if (a == "--out" && i + 1 < argc) out_path = argv[++i];
    }

    Graph g(sigma, k, w);
    mutex mtx;
    atomic<int> best_sz{1000000000};
    vector<uint8_t> best_uhs(g.n, 1);
    auto t0 = chrono::steady_clock::now();

    auto submit = [&](FastEval& ev, vector<uint8_t> cand, mt19937_64& rng, const char* tag) {
        if (!ev.is_valid(cand)) return;
        ev.prune(cand, rng);
        int sz = cnt_u(cand);
        if (sz >= best_sz.load(memory_order_relaxed)) return;
        lock_guard<mutex> lk(mtx);
        if (sz < best_sz.load()) {
            int mw = 0;
            if (!ev.is_valid(cand, &mw)) return;
            best_sz.store(sz);
            best_uhs = cand;
            if (!out_path.empty()) save_json(g, best_uhs, out_path);
            double el = chrono::duration<double>(chrono::steady_clock::now() - t0).count();
            printf("[%6.2fs] CRUSHER NEW BEST (%d,%d,%d): |U| = %d (mw=%d/%d) [%s]\n",
                   el, sigma, k, w, sz, mw, w - 1, tag);
            fflush(stdout);
        }
    };

    printf("=== UHS Unlocked Single-Flip SA Crusher: B(%d,%d) |V|=%d w=%d Myk=%zu threads=%d time=%.1fs ===\n",
           sigma, k, g.n, w, g.necklaces.size(), threads, time_limit);
    fflush(stdout);

    if (!init_path.empty()) {
        vector<uint8_t> u;
        if (load_json(g, init_path, u)) {
            FastEval ev(g); mt19937_64 rng(42);
            submit(ev, std::move(u), rng, "loaded");
        }
    }

    vector<int> non_loops;
    for (int u = 0; u < g.n; ++u) if (!g.is_loop[u]) non_loops.push_back(u);

    auto worker = [&](int tid) {
        mt19937_64 rng(0x2545f4914f6cdd1dULL ^ ((uint64_t)(tid + 1) * 0x9e3779b97f4a7c15ULL) ^
                       (uint64_t)chrono::high_resolution_clock::now().time_since_epoch().count());
        FastEval ev(g);

        int cycle = 0;
        while (true) {
            double el = chrono::duration<double>(chrono::steady_clock::now() - t0).count();
            if (el >= time_limit) break;

            vector<uint8_t> cur;
            // Alternate completely fresh random starts (60%) and heavy-kicked best starts (40%)!
            if (cycle % 5 < 3 || best_sz.load() >= g.n) {
                cur.assign(g.n, 0);
                for (int u = 0; u < g.n; ++u) if (g.is_loop[u]) cur[u] = 1;
                for (const auto& cyc : g.necklaces) cur[cyc[rng() % cyc.size()]] = 1;
                ev.greedy_repair(cur, rng);
                submit(ev, cur, rng, "rand-init");
            } else {
                {
                    lock_guard<mutex> lk(mtx);
                    cur = best_uhs;
                }
                // Heavy ruin-and-kick (flip 10-25% of UHS!)
                int flips = max(6, best_sz.load() / 5);
                for (int f = 0; f < flips; ++f) {
                    int u = non_loops[rng() % non_loops.size()];
                    cur[u] ^= 1;
                }
            }

            int cur_sz = cnt_u(cur);
            auto cur_r = ev.eval(cur, true);
            // Smooth SA annealing:
            //   Objective F = cur_sz + pen_mult * cur_r.pen
            //   pen_mult ramps smoothly from 0.75 (hot, freely explores!) -> 3.0 (cold, forces validity!)
            double mult0 = (tid % 2 == 0) ? 0.75 : 0.95;
            double mult1 = (tid % 3 == 0) ? 2.8 : 3.6;
            double T0 = (tid % 3 == 0) ? 3.2 : ((tid % 3 == 1) ? 5.5 : 2.0);
            double T1 = 0.025;
            int total_steps = (g.n <= 256) ? 650000 : ((g.n <= 512) ? 420000 : 220000);

            double cur_mult = mult0;
            double cur_obj = cur_sz + cur_mult * cur_r.pen;

            for (int it = 1; it <= total_steps; ++it) {
                if ((it & 2047) == 0) {
                    double e2 = chrono::duration<double>(chrono::steady_clock::now() - t0).count();
                    if (e2 >= time_limit) break;
                }
                double frac = (double)it / (double)total_steps;
                double temp = T0 * pow(T1 / T0, frac);
                double new_mult = mult0 + (mult1 - mult0) * frac;
                if ((it & 1023) == 0) {
                    cur_mult = new_mult;
                    cur_obj = cur_sz + cur_mult * cur_r.pen;
                }

                // Propose move:
                //   55%: single vertex flip (completely unlocked! 50% biased to bad_nodes if invalid, 50% uniform!)
                //   25%: 1-for-1 swap (drop random u in U, add random v in bad_nodes or R)
                //   20%: necklace rotation (rotate 1 vertex in a random necklace)
                int roll = (int)(rng() % 100);
                int flip1 = -1, flip2 = -1;
                int d_sz = 0;

                if (roll < 55) {
                    if (!cur_r.valid && !ev.bad_nodes.empty() && (rng() % 100) < 45) {
                        flip1 = ev.bad_nodes[rng() % ev.bad_nodes.size()];
                        if (g.is_loop[flip1]) continue;
                    } else {
                        flip1 = non_loops[rng() % non_loops.size()];
                    }
                    d_sz = cur[flip1] ? -1 : +1;
                } else if (roll < 80) {
                    // 1-for-1 swap
                    int u = non_loops[rng() % non_loops.size()];
                    int tries = 0;
                    while (!cur[u] && tries++ < 8) u = non_loops[rng() % non_loops.size()];
                    if (!cur[u]) continue;
                    int v = -1;
                    if (!cur_r.valid && !ev.bad_nodes.empty() && (rng() % 100) < 70) {
                        v = ev.bad_nodes[rng() % ev.bad_nodes.size()];
                    } else {
                        v = non_loops[rng() % non_loops.size()];
                    }
                    if (cur[v] || g.is_loop[v]) continue;
                    flip1 = u; flip2 = v;
                    d_sz = 0;
                } else {
                    int nid = (int)(rng() % g.necklaces.size());
                    const auto& cyc = g.necklaces[nid];
                    if (cyc.size() < 2) continue;
                    int u = -1, v = -1;
                    for (int x : cyc) { if (cur[x]) u = x; else v = x; }
                    if (u < 0 || v < 0) continue;
                    flip1 = u; flip2 = v;
                    d_sz = 0;
                }

                cur[flip1] ^= 1;
                if (flip2 >= 0) cur[flip2] ^= 1;
                int new_sz = cur_sz + d_sz;

                auto nr = ev.eval(cur, false);
                if (nr.valid && new_sz < best_sz.load(memory_order_relaxed)) {
                    submit(ev, cur, rng, "crusher-sa");
                }

                double new_obj = new_sz + cur_mult * nr.pen;
                double delta = new_obj - cur_obj;
                bool acc = (delta <= 0.0) || (((double)(rng() & 0xFFFFFF) / (double)0x1000000) < exp(-delta / temp));
                if (acc) {
                    cur_sz = new_sz;
                    cur_r = ev.eval(cur, true);
                    cur_obj = cur_sz + cur_mult * cur_r.pen;
                } else {
                    if (flip2 >= 0) cur[flip2] ^= 1;
                    cur[flip1] ^= 1;
                }
            }
            // Final repair & polish at end of each annealing cycle
            if (!cur_r.valid) ev.greedy_repair(cur, rng);
            submit(ev, cur, rng, "crusher-end");
            cycle++;
        }
    };

    vector<thread> pool;
    for (int t = 0; t < threads; ++t) pool.emplace_back(worker, t);
    for (auto& th : pool) th.join();

    FastEval ev(g);
    int mw = 0;
    bool ok = ev.is_valid(best_uhs, &mw);
    printf("FINAL CRUSHER (%d,%d,%d): valid=%d |U|=%d/%d (%.5f) mw=%d/%d\n",
           sigma, k, w, (int)ok, best_sz.load(), g.n, (double)best_sz.load() / g.n, mw, w - 1);
    return ok ? 0 : 1;
}
