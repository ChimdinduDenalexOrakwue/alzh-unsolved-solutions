// dna_bitset: Exact Bitset Conflict-Graph Parallel Solver for D_4(n, 2)
// Works on ANY subgroup G <= S_4 x C_2 (including ID = unrestricted) for V <= 32,000.
// Builds exact conflict-graph bitset adjacency matrix adj[v] (1 bit per colliding pair, ZERO subseq multiplicity artifacts!).
// Hybrid 6-thread architecture:
//   - Threads 0,1,2: Exact Graph-Edge Simulated Annealing (O(V/64) popcount per move!) + exact bitset (1,2)/(2,3) polish
//   - Threads 3,4,5: Exact Bitset ARW-ILS / Breakout Local Search with exhaustive O(1)-bitset (1,2)-swaps,
//                    fast (2,3)-swaps, area-minimizing (1,1)-plateau walks, and frequency-diversified forced kicks!
// Strictly capped to <= 6 threads.

#include <algorithm>
#include <array>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <mutex>
#include <numeric>
#include <random>
#include <sstream>
#include <string>
#include <thread>
#include <vector>

static const char ALPH[4] = {'A', 'C', 'G', 'T'};

static std::string word_to_str(uint32_t w, int n) {
    std::string s(n, 'A');
    for (int i = 0; i < n; ++i) s[i] = ALPH[(w >> (2 * (n - 1 - i))) & 3];
    return s;
}

static uint32_t str_to_word(const std::string& s) {
    uint32_t w = 0;
    for (char c : s) {
        uint32_t d = 0;
        if (c == 'A' || c == 'a' || c == '0') d = 0;
        else if (c == 'C' || c == 'c' || c == '1') d = 1;
        else if (c == 'G' || c == 'g' || c == '2') d = 2;
        else if (c == 'T' || c == 't' || c == '3') d = 3;
        w = (w << 2) | d;
    }
    return w;
}

struct Xoshiro256 {
    uint64_t s[4];
    explicit Xoshiro256(uint64_t seed) {
        auto sm = [](uint64_t& x) {
            uint64_t z = (x += 0x9e3779b97f4a7c15ULL);
            z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
            z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
            return z ^ (z >> 31);
        };
        for (int i = 0; i < 4; ++i) s[i] = sm(seed);
    }
    inline uint64_t next() {
        const uint64_t r = s[0] + s[3];
        const uint64_t t = s[1] << 17;
        s[2] ^= s[0]; s[3] ^= s[1]; s[1] ^= s[2]; s[0] ^= s[3];
        s[2] ^= t;
        s[3] = (s[3] << 45) | (s[3] >> 19);
        return r;
    }
    inline uint32_t u32(uint32_t b) { return (uint32_t)((__uint128_t)next() * b >> 64); }
    inline double dbl() { return (next() >> 11) * (1.0 / 9007199254740992.0); }
};

struct GroupElem {
    uint8_t p[4];
    uint8_t rev;
};

static std::vector<GroupElem> make_subgroup(const std::string& name) {
    std::vector<std::array<uint8_t, 4>> all_s4;
    std::array<uint8_t, 4> perm = {0, 1, 2, 3};
    do { all_s4.push_back(perm); } while (std::next_permutation(perm.begin(), perm.end()));
    auto parity = [](const std::array<uint8_t, 4>& p) {
        int inv = 0;
        for (int i = 0; i < 4; ++i)
            for (int j = i + 1; j < 4; ++j)
                if (p[i] > p[j]) inv++;
        return inv & 1;
    };
    std::vector<std::array<uint8_t, 4>> a4;
    for (auto& p : all_s4) if (parity(p) == 0) a4.push_back(p);
    std::vector<std::array<uint8_t, 4>> c4 = {{0,1,2,3}, {1,2,3,0}, {2,3,0,1}, {3,0,1,2}};
    std::vector<std::array<uint8_t, 4>> v4 = {{0,1,2,3}, {1,0,3,2}, {2,3,0,1}, {3,2,1,0}};
    std::vector<std::array<uint8_t, 4>> d4 = {{0,1,2,3}, {1,2,3,0}, {2,3,0,1}, {3,0,1,2},
                                               {0,3,2,1}, {3,2,1,0}, {2,1,0,3}, {1,0,3,2}};
    std::vector<std::array<uint8_t, 4>> c3 = {{0,1,2,3}, {1,2,0,3}, {2,0,1,3}};
    std::vector<std::array<uint8_t, 4>> s3;
    for (auto& p : all_s4) if (p[3] == 3) s3.push_back(p);

    std::vector<GroupElem> G;
    auto add_set = [&](const std::vector<std::array<uint8_t, 4>>& ps, bool with_rev) {
        for (auto& p : ps) {
            G.push_back({{p[0],p[1],p[2],p[3]}, 0});
            if (with_rev) G.push_back({{p[0],p[1],p[2],p[3]}, 1});
        }
    };
    if (name == "ID") G.push_back({{0,1,2,3}, 0});
    else if (name == "C2rev") { G.push_back({{0,1,2,3}, 0}); G.push_back({{0,1,2,3}, 1}); }
    else if (name == "C2swap") { G.push_back({{0,1,2,3}, 0}); G.push_back({{1,0,3,2}, 0}); }
    else if (name == "C2swaprev") { G.push_back({{0,1,2,3}, 0}); G.push_back({{1,0,3,2}, 1}); }
    else if (name == "C2pair") { G.push_back({{0,1,2,3}, 0}); G.push_back({{1,0,2,3}, 0}); }
    else if (name == "C2pairrev") { G.push_back({{0,1,2,3}, 0}); G.push_back({{1,0,2,3}, 1}); }
    else if (name == "C3") add_set(c3, false);
    else if (name == "C3xC2") add_set(c3, true);
    else if (name == "S3") add_set(s3, false);
    else if (name == "S3xC2") add_set(s3, true);
    else if (name == "C4") add_set(c4, false);
    else if (name == "V4") add_set(v4, false);
    else if (name == "TWIST4") G = {{{0,1,2,3},0}, {{1,2,3,0},1}, {{2,3,0,1},0}, {{3,0,1,2},1}};
    else if (name == "V4_diag") G = {{{0,1,2,3},0}, {{1,0,3,2},0}, {{2,3,0,1},1}, {{3,2,1,0},1}};
    else if (name == "C4xC2") add_set(c4, true);
    else if (name == "V4xC2") add_set(v4, true);
    else if (name == "D4") add_set(d4, false);
    else if (name == "D4xC2") add_set(d4, true);
    else if (name == "D4_diag") {
        for (int i = 0; i < 4; ++i) G.push_back({{d4[i][0],d4[i][1],d4[i][2],d4[i][3]}, 0});
        for (int i = 4; i < 8; ++i) G.push_back({{d4[i][0],d4[i][1],d4[i][2],d4[i][3]}, 1});
    } else if (name == "A4") add_set(a4, false);
    else if (name == "A4xC2") add_set(a4, true);
    else if (name == "S4") add_set(all_s4, false);
    else if (name == "S4xC2") add_set(all_s4, true);
    else if (name == "S4_diag") {
        for (auto& p : all_s4) G.push_back({{p[0],p[1],p[2],p[3]}, (uint8_t)parity(p)});
    } else {
        std::cerr << "Unknown group: " << name << std::endl;
        std::exit(1);
    }
    return G;
}

static inline uint32_t apply_g(uint32_t w, int len, const GroupElem& g) {
    uint32_t out = 0;
    if (!g.rev) {
        for (int i = 0; i < len; ++i) out = (out << 2) | g.p[(w >> (2 * (len - 1 - i))) & 3];
    } else {
        for (int i = len - 1; i >= 0; --i) out = (out << 2) | g.p[(w >> (2 * (len - 1 - i))) & 3];
    }
    return out;
}

static inline int get_ball(uint32_t w, int n, const std::vector<std::pair<int, int>>& pairs, uint32_t* buf) {
    int d[16];
    for (int k = 0; k < n; ++k) d[k] = (w >> (2 * (n - 1 - k))) & 3;
    int m = 0;
    for (const auto& pr : pairs) {
        int i = pr.first, j = pr.second;
        uint32_t val = 0;
        for (int k = 0; k < n; ++k) if (k != i && k != j) val = (val << 2) | (uint32_t)d[k];
        buf[m++] = val;
    }
    std::sort(buf, buf + m);
    return (int)(std::unique(buf, buf + m) - buf);
}

struct GraphInstance {
    int n = 0;
    std::string group_name;
    int V = 0;
    int W = 0; // number of uint64_t words per bitset row = (V + 63) / 64
    std::vector<uint32_t> rep_word;
    std::vector<uint16_t> wt;       // orbit weight
    std::vector<uint32_t> area;     // actual # subsequences covered by orbit
    std::vector<uint32_t> deg;      // graph degree
    std::vector<uint64_t> adj_bits; // flat [V * W]: adj_bits[v * W + k], bit v is 0 (irreflexive)
    std::vector<uint64_t> all_mask; // [W] with bits 0..V-1 set
    std::vector<uint32_t> by_eff;   // sorted by (deg / wt) ascending
    std::vector<uint32_t> mono_words;
    std::vector<GroupElem> G;
    std::vector<int32_t> word_to_vid;

    inline const uint64_t* row(int v) const { return adj_bits.data() + (size_t)v * W; }

    void build(int n_, const std::string& gname, int max_ball_filter = 0,
               const std::vector<int32_t>& dual_vol = {}, int max_dv = 0) {
        n = n_;
        group_name = gname;
        G = make_subgroup(gname);
        const uint32_t N = 1u << (2 * n);
        const uint32_t S_total = 1u << (2 * (n - 2));
        const bool has_dv = (dual_vol.size() == N);

        mono_words.clear();
        for (uint32_t a = 0; a < 4; ++a) {
            uint32_t mw = 0;
            for (int i = 0; i < n; ++i) mw = (mw << 2) | a;
            mono_words.push_back(mw);
        }
        std::vector<std::pair<int, int>> pairs;
        for (int i = 0; i < n; ++i)
            for (int j = i + 1; j < n; ++j)
                pairs.push_back({i, j});

        std::vector<int32_t> sub_orb_id(S_total, -1);
        for (uint32_t a = 0; a < 4; ++a) {
            uint32_t ms = 0;
            for (int i = 0; i < n - 2; ++i) ms = (ms << 2) | a;
            sub_orb_id[ms] = -2;
        }
        int M = 0;
        for (uint32_t s = 0; s < S_total; ++s) {
            if (sub_orb_id[s] != -1) continue;
            int32_t oid = M++;
            for (const auto& g : G) {
                uint32_t s2 = apply_g(s, n - 2, g);
                if (sub_orb_id[s2] == -1) sub_orb_id[s2] = oid;
            }
        }

        std::vector<uint8_t> visited(N, 0);
        uint32_t b0[64], b2[64];
        std::vector<uint32_t> raw_reps, raw_areas, raw_off, raw_data;
        std::vector<uint16_t> raw_wts;
        raw_off.push_back(0);
        std::vector<uint32_t> orb_members, hit_so;
        orb_members.reserve(64);
        hit_so.reserve(64);

        for (uint32_t w = 0; w < N; ++w) {
            if (visited[w]) continue;
            int cnt[4] = {0, 0, 0, 0};
            uint32_t tmp = w;
            for (int i = 0; i < n; ++i) { cnt[tmp & 3]++; tmp >>= 2; }
            if (cnt[0] >= n - 2 || cnt[1] >= n - 2 || cnt[2] >= n - 2 || cnt[3] >= n - 2) {
                visited[w] = 1;
                continue;
            }
            if (G.size() == 1) {
                visited[w] = 1;
                if (has_dv && max_dv > 0 && dual_vol[w] > max_dv) continue;
                int m0 = get_ball(w, n, pairs, b0);
                if (max_ball_filter > 0 && m0 > max_ball_filter) continue;
                raw_reps.push_back(w);
                raw_wts.push_back(1);
                raw_areas.push_back(has_dv ? (uint32_t)dual_vol[w] : (uint32_t)m0);
                for (int k = 0; k < m0; ++k) raw_data.push_back((uint32_t)sub_orb_id[b0[k]]);
                raw_off.push_back((uint32_t)raw_data.size());
                continue;
            }
            orb_members.clear();
            for (const auto& g : G) {
                uint32_t w2 = apply_g(w, n, g);
                if (!visited[w2]) { visited[w2] = 1; orb_members.push_back(w2); }
            }
            if (has_dv && max_dv > 0 && dual_vol[w] > max_dv) continue;
            int m0 = get_ball(w, n, pairs, b0);
            if (max_ball_filter > 0 && m0 > max_ball_filter) continue;
            bool self_coll = false;
            for (size_t idx = 1; idx < orb_members.size(); ++idx) {
                int m2 = get_ball(orb_members[idx], n, pairs, b2);
                int p1 = 0, p2 = 0;
                while (p1 < m0 && p2 < m2) {
                    if (b0[p1] == b2[p2]) { self_coll = true; break; }
                    if (b0[p1] < b2[p2]) p1++; else p2++;
                }
                if (self_coll) break;
            }
            if (self_coll) continue;
            hit_so.clear();
            for (int k = 0; k < m0; ++k) hit_so.push_back((uint32_t)sub_orb_id[b0[k]]);
            std::sort(hit_so.begin(), hit_so.end());
            hit_so.erase(std::unique(hit_so.begin(), hit_so.end()), hit_so.end());
            raw_reps.push_back(w);
            raw_wts.push_back((uint16_t)orb_members.size());
            raw_areas.push_back((uint32_t)orb_members.size() * (has_dv ? (uint32_t)dual_vol[w] : (uint32_t)m0));
            for (uint32_t so : hit_so) raw_data.push_back(so);
            raw_off.push_back((uint32_t)raw_data.size());
        }

        // Lossless subset dominance
        const uint32_t R = (uint32_t)raw_reps.size();
        std::vector<uint8_t> dom(R, 0);
        {
            std::vector<uint32_t> scnt(M, 0);
            for (uint32_t s : raw_data) scnt[s]++;
            std::vector<uint32_t> soff(M + 1, 0);
            for (int s = 0; s < M; ++s) soff[s + 1] = soff[s] + scnt[s];
            std::vector<uint32_t> sdata(raw_data.size());
            std::vector<uint32_t> cur = soff;
            for (uint32_t i = 0; i < R; ++i)
                for (uint32_t p = raw_off[i]; p < raw_off[i + 1]; ++p)
                    sdata[cur[raw_data[p]]++] = i;

            std::vector<uint32_t> order(R);
            std::iota(order.begin(), order.end(), 0);
            std::sort(order.begin(), order.end(), [&](uint32_t a, uint32_t b) {
                uint32_t la = raw_off[a + 1] - raw_off[a], lb = raw_off[b + 1] - raw_off[b];
                if (la != lb) return la < lb;
                return raw_wts[a] > raw_wts[b];
            });
            std::vector<uint32_t> hit_ep(R, 0);
            std::vector<uint16_t> hit_c(R, 0);
            uint32_t ep = 0;
            std::vector<uint32_t> touched;
            for (uint32_t u : order) {
                if (dom[u]) continue;
                uint32_t bs = raw_off[u], be = raw_off[u + 1], bsz = be - bs;
                uint32_t best_s = raw_data[bs], best_len = soff[best_s + 1] - soff[best_s];
                for (uint32_t p = bs + 1; p < be; ++p) {
                    uint32_t s = raw_data[p], len = soff[s + 1] - soff[s];
                    if (len < best_len) { best_len = len; best_s = s; }
                }
                if (best_len <= 1) continue;
                ++ep;
                touched.clear();
                for (uint32_t q = soff[best_s]; q < soff[best_s + 1]; ++q) {
                    uint32_t v = sdata[q];
                    if (v != u && !dom[v] && raw_wts[u] >= raw_wts[v] && (raw_off[v + 1] - raw_off[v]) >= bsz) {
                        if ((raw_off[v + 1] - raw_off[v]) == bsz && raw_wts[u] == raw_wts[v] && u > v) continue;
                        hit_ep[v] = ep; hit_c[v] = 1; touched.push_back(v);
                    }
                }
                if (touched.empty()) continue;
                for (uint32_t p = bs; p < be; ++p) {
                    uint32_t s = raw_data[p];
                    if (s == best_s) continue;
                    uint32_t alive = 0, sl = soff[s], sr = soff[s + 1];
                    if (touched.size() * 8 < (sr - sl)) {
                        for (uint32_t v : touched) {
                            if (hit_ep[v] == ep) {
                                if (std::binary_search(sdata.begin() + sl, sdata.begin() + sr, v)) {
                                    hit_c[v]++; alive++;
                                } else hit_ep[v] = 0;
                            }
                        }
                    } else {
                        for (uint32_t q = sl; q < sr; ++q) {
                            uint32_t v = sdata[q];
                            if (hit_ep[v] == ep) { hit_c[v]++; alive++; }
                        }
                    }
                    if (alive == 0) break;
                }
                for (uint32_t v : touched)
                    if (hit_ep[v] == ep && hit_c[v] == bsz) dom[v] = 1;
            }
        }

        // Pack surviving vertices
        rep_word.clear();
        wt.clear();
        area.clear();
        std::vector<uint32_t> item_off, item_data;
        word_to_vid.assign(N, -1);
        for (uint32_t i = 0; i < R; ++i) {
            if (dom[i]) continue;
            uint32_t id = (uint32_t)rep_word.size();
            rep_word.push_back(raw_reps[i]);
            wt.push_back(raw_wts[i]);
            area.push_back(raw_areas[i]);
            item_off.push_back((uint32_t)item_data.size());
            for (uint32_t p = raw_off[i]; p < raw_off[i + 1]; ++p) item_data.push_back(raw_data[p]);
            for (const auto& g : G) word_to_vid[apply_g(raw_reps[i], n, g)] = (int32_t)id;
        }
        V = (int)rep_word.size();
        item_off.push_back((uint32_t)item_data.size());
        W = (V + 63) / 64;

        all_mask.assign(W, ~0ULL);
        if (V % 64 != 0) all_mask[W - 1] = (1ULL << (V % 64)) - 1ULL;

        // Build exact bitset conflict graph adj_bits[V * W]!
        // First build sub_mask[M * W]
        std::vector<uint64_t> sub_mask((size_t)M * W, 0ULL);
        for (int v = 0; v < V; ++v) {
            uint64_t bit = 1ULL << (v & 63);
            int wk = v >> 6;
            for (uint32_t p = item_off[v]; p < item_off[v + 1]; ++p) {
                sub_mask[(size_t)item_data[p] * W + wk] |= bit;
            }
        }

        adj_bits.assign((size_t)V * W, 0ULL);
        deg.assign(V, 0);
        for (int v = 0; v < V; ++v) {
            uint64_t* dst = adj_bits.data() + (size_t)v * W;
            for (uint32_t p = item_off[v]; p < item_off[v + 1]; ++p) {
                const uint64_t* src = sub_mask.data() + (size_t)item_data[p] * W;
                for (int k = 0; k < W; ++k) dst[k] |= src[k];
            }
            dst[v >> 6] &= ~(1ULL << (v & 63)); // irreflexive!
            uint32_t d = 0;
            for (int k = 0; k < W; ++k) d += (uint32_t)__builtin_popcountll(dst[k]);
            deg[v] = d;
        }

        by_eff.resize(V);
        std::iota(by_eff.begin(), by_eff.end(), 0);
        std::sort(by_eff.begin(), by_eff.end(), [&](uint32_t a, uint32_t b) {
            // Sort by (area / wt, deg / wt) ascending
            uint64_t la = (uint64_t)area[a] * wt[b], lb = (uint64_t)area[b] * wt[a];
            if (la != lb) return la < lb;
            return (uint64_t)deg[a] * wt[b] < (uint64_t)deg[b] * wt[a];
        });
    }

    std::vector<std::string> expand_solution(const std::vector<uint32_t>& sol) const {
        std::vector<uint32_t> words = mono_words;
        for (uint32_t id : sol) {
            uint32_t rep = rep_word[id];
            std::vector<uint32_t> orb;
            for (const auto& g : G) orb.push_back(apply_g(rep, n, g));
            std::sort(orb.begin(), orb.end());
            orb.erase(std::unique(orb.begin(), orb.end()), orb.end());
            for (uint32_t w : orb) words.push_back(w);
        }
        std::sort(words.begin(), words.end());
        words.erase(std::unique(words.begin(), words.end()), words.end());
        std::vector<std::string> res;
        res.reserve(words.size());
        for (uint32_t w : words) res.push_back(word_to_str(w, n));
        return res;
    }
};

static std::vector<uint32_t> load_seed_words(const std::string& path, int n) {
    std::vector<uint32_t> res;
    std::ifstream in(path);
    if (!in) return res;
    std::stringstream ss;
    ss << in.rdbuf();
    std::string text = ss.str();
    for (size_t i = 0; i < text.size(); ++i) {
        if (text[i] == '"') {
            size_t j = i + 1;
            while (j < text.size() && text[j] != '"') ++j;
            if ((int)(j - i - 1) == n) {
                std::string tok = text.substr(i + 1, n);
                bool ok = true;
                for (char c : tok) {
                    if (c != 'A' && c != 'C' && c != 'G' && c != 'T' &&
                        c != '0' && c != '1' && c != '2' && c != '3') { ok = false; break; }
                }
                if (ok) res.push_back(str_to_word(tok));
            }
            i = j;
        }
    }
    return res;
}

static void write_json(const std::string& path, const GraphInstance& inst, const std::vector<uint32_t>& sol) {
    auto strs = inst.expand_solution(sol);
    std::ofstream out(path);
    out << "{\n  \"n\": " << inst.n << ",\n  \"t\": 2,\n  \"group\": \"" << inst.group_name
        << "\",\n  \"codewords\": [\n";
    for (size_t i = 0; i < strs.size(); ++i)
        out << "    \"" << strs[i] << "\"" << (i + 1 < strs.size() ? "," : "") << "\n";
    out << "  ]\n}\n";
}

// Fast bitset Independent Set state (supports BOTH feasible-only ARW/BLS AND soft-conflict SA!)
struct BitsetState {
    const GraphInstance& g;
    int W;
    std::vector<uint64_t> C_bits;    // [W] bitset of current set C
    std::vector<uint32_t> sol;       // list of vertices in C
    std::vector<int32_t> sol_pos;    // [V]
    int64_t total_wt = 0;
    int64_t total_area = 0;
    int64_t total_edges = 0;         // exact # conflicting pairs inside C!

    // Scratch buffers for exact bitset operations
    std::vector<uint64_t> tmp1, tmp2, tmp3;

    explicit BitsetState(const GraphInstance& g_) : g(g_), W(g_.W) {
        C_bits.assign(W, 0ULL);
        sol_pos.assign(g.V, -1);
        tmp1.resize(W);
        tmp2.resize(W);
        tmp3.resize(W);
    }

    inline bool in_C(uint32_t v) const { return (C_bits[v >> 6] >> (v & 63)) & 1ULL; }

    inline int edge_deg_in_C(uint32_t v) const {
        const uint64_t* r = g.row(v);
        const uint64_t* c = C_bits.data();
        int d = 0;
        for (int k = 0; k < W; ++k) d += __builtin_popcountll(r[k] & c[k]);
        return d;
    }

    inline void clear() {
        std::fill(C_bits.begin(), C_bits.end(), 0ULL);
        for (uint32_t u : sol) sol_pos[u] = -1;
        sol.clear();
        total_wt = 0;
        total_area = 0;
        total_edges = 0;
    }

    inline void add(uint32_t v) {
        total_edges += edge_deg_in_C(v);
        C_bits[v >> 6] |= (1ULL << (v & 63));
        sol_pos[v] = (int32_t)sol.size();
        sol.push_back(v);
        total_wt += g.wt[v];
        total_area += g.area[v];
    }

    inline void rem(uint32_t u) {
        C_bits[u >> 6] &= ~(1ULL << (u & 63));
        total_edges -= edge_deg_in_C(u);
        int32_t p = sol_pos[u];
        uint32_t last = sol.back();
        sol[p] = last;
        sol_pos[last] = p;
        sol.pop_back();
        sol_pos[u] = -1;
        total_wt -= g.wt[u];
        total_area -= g.area[u];
    }

    // Compute bitset `out` of all FREE vertices (not in C and not adjacent to anything in C)
    void compute_free(std::vector<uint64_t>& out) const {
        for (int k = 0; k < W; ++k) out[k] = C_bits[k];
        for (uint32_t u : sol) {
            const uint64_t* r = g.row(u);
            for (int k = 0; k < W; ++k) out[k] |= r[k];
        }
        for (int k = 0; k < W; ++k) out[k] = g.all_mask[k] & ~out[k];
    }

    // Extract vertices from a bitset into a vector
    static inline void extract_bits(const std::vector<uint64_t>& b, std::vector<uint32_t>& out) {
        out.clear();
        for (size_t k = 0; k < b.size(); ++k) {
            uint64_t x = b[k];
            uint32_t base = (uint32_t)(k << 6);
            while (x) {
                out.push_back(base + (uint32_t)__builtin_ctzll(x));
                x &= x - 1;
            }
        }
    }

    // Repair any conflict edges greedily, then greedily fill maximal IS (biased toward low area/weight!)
    void repair_and_fill(Xoshiro256& rng, int rcl = 3) {
        while (total_edges > 0 && !sol.empty()) {
            uint32_t worst_u = sol[0];
            double worst_r = -1.0;
            for (uint32_t u : sol) {
                int d = edge_deg_in_C(u);
                if (d > 0) {
                    double r = (double)d / (double)g.wt[u] + 1e-4 * rng.dbl();
                    if (r > worst_r) { worst_r = r; worst_u = u; }
                }
            }
            rem(worst_u);
        }
        compute_free(tmp1);
        std::vector<uint32_t> frees;
        while (true) {
            extract_bits(tmp1, frees);
            if (frees.empty()) break;
            // Pick among top `rcl` lowest (area/wt) free vertices!
            uint32_t top[8];
            double top_sc[8];
            int nt = 0, lim = std::min(rcl, 8);
            for (uint32_t v : frees) {
                double sc = (double)g.area[v] / (double)g.wt[v] + 0.01 * rng.dbl();
                if (nt < lim) { top[nt] = v; top_sc[nt] = sc; nt++; }
                else {
                    int w = 0;
                    for (int i = 1; i < nt; ++i) if (top_sc[i] > top_sc[w]) w = i;
                    if (sc < top_sc[w]) { top[w] = v; top_sc[w] = sc; }
                }
            }
            uint32_t pick = top[rng.u32(nt)];
            add(pick);
            // Update tmp1 &= ~(adj[pick] | {pick})
            const uint64_t* r = g.row(pick);
            for (int k = 0; k < W; ++k) tmp1[k] &= ~r[k];
            tmp1[pick >> 6] &= ~(1ULL << (pick & 63));
        }
    }

    // EXACT Bitset (1,2)-swap + area-reducing (1,1)-swap sweep!
    // Checks ALL non-adjacent pairs (v1, v2) in free_without_u in MICROSECONDS using bitset AND!
    bool exact_12_sweep(Xoshiro256& rng, bool allow_plateau = false, int max_passes = 25) {
        bool any_wt_imp = false;
        std::vector<uint32_t> order, frees;
        for (int pass = 0; pass < max_passes; ++pass) {
            bool changed = false;
            order = sol;
            for (size_t i = order.size(); i > 1; --i) std::swap(order[i - 1], order[rng.u32((uint32_t)i)]);
            for (uint32_t u : order) {
                if (!in_C(u)) continue;
                int old_wt = g.wt[u];
                uint32_t old_area = g.area[u];
                rem(u);
                compute_free(tmp1); // all vertices free without u (includes u itself)
                extract_bits(tmp1, frees);
                if (frees.size() <= 1) { add(u); continue; }

                int best_wt = old_wt;
                uint32_t best_area = old_area;
                uint32_t b1 = UINT32_MAX, b2 = UINT32_MAX;
                uint32_t plateau_v = UINT32_MAX;
                uint32_t plateau_ties = 0;

                // Exact search over ALL singles and ALL non-adjacent pairs in frees using bitset!
                for (uint32_t v1 : frees) {
                    int w1 = g.wt[v1];
                    uint32_t a1 = g.area[v1];
                    if (w1 > best_wt || (w1 == best_wt && a1 < best_area)) {
                        best_wt = w1; best_area = a1; b1 = v1; b2 = UINT32_MAX;
                    } else if (allow_plateau && w1 == old_wt && a1 == old_area && v1 != u) {
                        plateau_ties++;
                        if (rng.u32(plateau_ties) == 0) plateau_v = v1;
                    }
                    // Find non-adjacent partners v2 > v1 in tmp1: mask = tmp1 & ~adj[v1]
                    const uint64_t* r1 = g.row(v1);
                    int start_k = v1 >> 6;
                    for (int k = start_k; k < W; ++k) {
                        uint64_t x = tmp1[k] & ~r1[k];
                        if (k == start_k) x &= (~0ULL << (v1 & 63)) << 1; // strictly > v1 (careful shift 64)
                        if (k == start_k && (v1 & 63) == 63) x = 0ULL;
                        uint32_t base = (uint32_t)(k << 6);
                        while (x) {
                            uint32_t v2 = base + (uint32_t)__builtin_ctzll(x);
                            x &= x - 1;
                            int w12 = w1 + g.wt[v2];
                            uint32_t a12 = a1 + g.area[v2];
                            if (w12 > best_wt || (w12 == best_wt && a12 < best_area)) {
                                best_wt = w12; best_area = a12; b1 = v1; b2 = v2;
                            }
                        }
                    }
                }

                if (b1 != UINT32_MAX) {
                    add(b1);
                    if (b2 != UINT32_MAX) add(b2);
                    repair_and_fill(rng, 2);
                    if (best_wt > old_wt) any_wt_imp = true;
                    changed = true;
                } else if (allow_plateau && plateau_v != UINT32_MAX && rng.u32(3) == 0) {
                    add(plateau_v);
                } else {
                    add(u);
                }
            }
            if (!changed) break;
        }
        return any_wt_imp;
    }

    // EXACT Bitset (2,3)-swap probe on a pair (u1, u2) in C!
    // Removes u1, u2; computes free bitset F; checks if there is a triple (v1, v2, v3) or better set of total wt > wt(u1)+wt(u2)!
    bool try_23_swap(uint32_t u1, uint32_t u2, Xoshiro256& rng, bool accept_area_imp = true) {
        int old_wt = g.wt[u1] + g.wt[u2];
        uint32_t old_area = g.area[u1] + g.area[u2];
        rem(u1);
        rem(u2);
        compute_free(tmp1);
        std::vector<uint32_t> frees;
        extract_bits(tmp1, frees);
        if (frees.size() <= 2) { add(u1); add(u2); return false; }

        // Sort frees by (wt desc, area asc) and cap to 160 if huge
        if (frees.size() > 160) {
            std::partial_sort(frees.begin(), frees.begin() + 160, frees.end(), [&](uint32_t a, uint32_t b) {
                if (g.wt[a] != g.wt[b]) return g.wt[a] > g.wt[b];
                return g.area[a] < g.area[b];
            });
            frees.resize(160);
        }

        int best_wt = old_wt;
        uint32_t best_area = old_area;
        uint32_t b1 = UINT32_MAX, b2 = UINT32_MAX, b3 = UINT32_MAX;

        // Fast bitset triple search: for each v1 in frees:
        //   F2 = tmp1 & ~adj[v1] (restricted to > v1)
        //   for each v2 in F2:
        //     F3 = F2 & ~adj[v2] (restricted to > v2)
        //     if F3 non-empty, pick best v3 in F3!
        int checks = 0;
        for (uint32_t v1 : frees) {
            int w1 = g.wt[v1];
            uint32_t a1 = g.area[v1];
            const uint64_t* r1 = g.row(v1);
            int k1 = v1 >> 6;
            bool any_f2 = false;
            for (int k = k1; k < W; ++k) {
                uint64_t m = tmp1[k] & ~r1[k];
                if (k == k1) m &= ((v1 & 63) == 63) ? 0ULL : ((~0ULL << (v1 & 63)) << 1);
                tmp2[k] = m;
                if (m) any_f2 = true;
            }
            if (!any_f2) continue;

            for (int k = k1; k < W; ++k) {
                uint64_t x2 = tmp2[k];
                uint32_t base2 = (uint32_t)(k << 6);
                while (x2) {
                    uint32_t v2 = base2 + (uint32_t)__builtin_ctzll(x2);
                    x2 &= x2 - 1;
                    int w12 = w1 + g.wt[v2];
                    uint32_t a12 = a1 + g.area[v2];
                    if (w12 > best_wt || (accept_area_imp && w12 == best_wt && a12 < best_area)) {
                        best_wt = w12; best_area = a12; b1 = v1; b2 = v2; b3 = UINT32_MAX;
                    }
                    const uint64_t* r2 = g.row(v2);
                    int k2 = v2 >> 6;
                    for (int j = k2; j < W; ++j) {
                        uint64_t x3 = tmp2[j] & ~r2[j];
                        if (j == k2) x3 &= ((v2 & 63) == 63) ? 0ULL : ((~0ULL << (v2 & 63)) << 1);
                        uint32_t base3 = (uint32_t)(j << 6);
                        while (x3) {
                            uint32_t v3 = base3 + (uint32_t)__builtin_ctzll(x3);
                            x3 &= x3 - 1;
                            int w123 = w12 + g.wt[v3];
                            uint32_t a123 = a12 + g.area[v3];
                            if (w123 > best_wt || (accept_area_imp && w123 == best_wt && a123 < best_area)) {
                                best_wt = w123; best_area = a123; b1 = v1; b2 = v2; b3 = v3;
                                if (best_wt > old_wt) goto found_23; // instant weight improvement!
                            }
                        }
                    }
                    if (++checks > 25000) goto found_23;
                }
            }
        }
    found_23:
        if (b1 != UINT32_MAX) {
            add(b1);
            if (b2 != UINT32_MAX) add(b2);
            if (b3 != UINT32_MAX) add(b3);
            repair_and_fill(rng, 2);
            return best_wt > old_wt;
        }
        add(u1);
        add(u2);
        return false;
    }

    // Forced-insertion ARW kick: insert `num_kicks` low-degree/low-freq vertices, evicting ONLY their exact neighbors!
    void forced_kick(Xoshiro256& rng, int num_kicks, std::vector<uint32_t>& freq) {
        uint32_t pool = std::max<uint32_t>(1, (uint32_t)(g.V * 2) / 3);
        std::vector<uint32_t> evict;
        for (int k = 0; k < num_kicks; ++k) {
            uint32_t best_v = UINT32_MAX;
            double best_sc = 1e18;
            for (int tries = 0; tries < 24; ++tries) {
                uint32_t v = (rng.u32(4) < 3) ? g.by_eff[rng.u32(pool)] : rng.u32((uint32_t)g.V);
                if (in_C(v)) continue;
                int d = edge_deg_in_C(v);
                double sc = (double)d * 3.0 + (double)freq[v] * 0.5 + ((double)g.area[v] / (double)g.wt[v]) * (g.area[v] > 1000 ? 0.0002 : 0.2);
                if (sc < best_sc) { best_sc = sc; best_v = v; }
            }
            if (best_v == UINT32_MAX) continue;
            // Evict exact neighbors adj[best_v] & C_bits!
            evict.clear();
            const uint64_t* r = g.row(best_v);
            for (int wk = 0; wk < W; ++wk) {
                uint64_t m = r[wk] & C_bits[wk];
                uint32_t base = (uint32_t)(wk << 6);
                while (m) {
                    evict.push_back(base + (uint32_t)__builtin_ctzll(m));
                    m &= m - 1;
                }
            }
            for (uint32_t u : evict) rem(u);
            add(best_v);
            freq[best_v]++;
        }
        repair_and_fill(rng, 3);
    }
};

int main(int argc, char** argv) {
    int n = 7;
    std::string group = "ID";
    int threads = 6;
    double seconds = 30.0;
    uint64_t base_seed = 42;
    std::string init_path = "";
    std::string out_path = "";
    std::string dv_path = "";
    int max_ball = 0;
    int max_dv = 0;
    int target_stop = 0;

    for (int i = 1; i < argc; ++i) {
        std::string a = argv[i];
        if (a == "--n" && i + 1 < argc) n = std::stoi(argv[++i]);
        else if (a == "--group" && i + 1 < argc) group = argv[++i];
        else if (a == "--threads" && i + 1 < argc) threads = std::stoi(argv[++i]);
        else if (a == "--seconds" && i + 1 < argc) seconds = std::stod(argv[++i]);
        else if (a == "--seed" && i + 1 < argc) base_seed = std::stoull(argv[++i]);
        else if (a == "--init" && i + 1 < argc) init_path = argv[++i];
        else if (a == "--out" && i + 1 < argc) out_path = argv[++i];
        else if (a == "--dual-vol" && i + 1 < argc) dv_path = argv[++i];
        else if (a == "--max-ball" && i + 1 < argc) max_ball = std::stoi(argv[++i]);
        else if (a == "--max-dv" && i + 1 < argc) max_dv = std::stoi(argv[++i]);
        else if (a == "--target" && i + 1 < argc) target_stop = std::stoi(argv[++i]);
    }
    if (threads > 6) threads = 6;
    if (threads < 1) threads = 1;

    std::vector<int32_t> dual_vol;
    if (!dv_path.empty()) {
        std::ifstream f(dv_path, std::ios::binary);
        if (f) {
            size_t N = 1ULL << (2 * n);
            dual_vol.resize(N);
            f.read(reinterpret_cast<char*>(dual_vol.data()), N * sizeof(int32_t));
        }
    }

    auto t0 = std::chrono::steady_clock::now();
    GraphInstance inst;
    inst.build(n, group, max_ball, dual_vol, max_dv);
    double build_s = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    int max_wt = 1;
    uint64_t total_deg = 0;
    for (int v = 0; v < inst.V; ++v) {
        if (inst.wt[v] > max_wt) max_wt = inst.wt[v];
        total_deg += inst.deg[v];
    }
    double mem_mb = (double)inst.adj_bits.size() * 8.0 / (1024.0 * 1024.0);
    std::cout << "[build] n=" << n << " group=" << group << " V=" << inst.V << " W=" << inst.W
              << " avg_deg=" << std::fixed << std::setprecision(1) << (inst.V ? (double)total_deg / inst.V : 0.0)
              << " max_wt=" << max_wt << " adj=" << std::setprecision(2) << mem_mb << "MB time="
              << build_s << "s threads=" << threads << std::endl;

    if (inst.V == 0) return 0;

    std::vector<uint32_t> init_items;
    if (!init_path.empty()) {
        auto words = load_seed_words(init_path, n);
        std::vector<uint8_t> seen(inst.V, 0);
        for (uint32_t w : words) {
            int32_t id = inst.word_to_vid[w];
            if (id >= 0 && !seen[id]) { seen[id] = 1; init_items.push_back((uint32_t)id); }
        }
        std::cout << "[init] mapped " << init_items.size() << " vertices from " << init_path << std::endl;
    }

    std::mutex best_mtx;
    std::vector<uint32_t> global_best;
    int64_t global_best_wt = 0;
    int64_t global_best_area = (1LL << 60);
    std::atomic<int64_t> global_best_wt_atomic{0};
    std::atomic<bool> stop_flag{false};

    auto start_time = std::chrono::steady_clock::now();

    auto report_sol = [&](const std::vector<uint32_t>& sol, int64_t wt, int64_t area, int tid) {
        if (wt < global_best_wt_atomic.load(std::memory_order_relaxed)) return;
        std::lock_guard<std::mutex> lk(best_mtx);
        if (wt > global_best_wt || (wt == global_best_wt && area < global_best_area)) {
            bool strictly = (wt > global_best_wt);
            global_best = sol;
            global_best_wt = wt;
            global_best_area = area;
            global_best_wt_atomic.store(wt, std::memory_order_relaxed);
            if (strictly) {
                double el = std::chrono::duration<double>(std::chrono::steady_clock::now() - start_time).count();
                std::cout << "[NEW BEST] t=" << std::fixed << std::setprecision(2) << el
                          << "s tid=" << tid << " |C|=" << (wt + 4) << " (verts=" << sol.size()
                          << ", area=" << area << "/" << ((1u << (2 * (n - 2))) - 4) << ")" << std::endl;
                if (!out_path.empty()) write_json(out_path, inst, global_best);
            }
            if (target_stop > 0 && wt + 4 >= target_stop) stop_flag.store(true, std::memory_order_relaxed);
        }
    };

    if (!init_items.empty()) {
        BitsetState st(inst);
        for (uint32_t id : init_items)
            if (!st.in_C(id) && st.edge_deg_in_C(id) == 0) st.add(id);
        Xoshiro256 rng0(base_seed);
        st.repair_and_fill(rng0, 2);
        st.exact_12_sweep(rng0, false, 15);
        report_sol(st.sol, st.total_wt, st.total_area, -1);
    }

    std::vector<std::thread> workers;
    for (int tid = 0; tid < threads; ++tid) {
        workers.emplace_back([&, tid]() {
            Xoshiro256 rng(base_seed + 1000003ULL * (tid + 1));
            BitsetState st(inst);

            if (tid < 3) {
                // =========================================================================
                // ENGINE A (Threads 0,1,2): EXACT PAIRWISE-EDGE SIMULATED ANNEALING + (1,2)/(2,3) POLISH!
                // Because 1 colliding pair = EXACTLY 1 edge (not 5 subseqs!), barriers are 5x lower!
                // =========================================================================
                const int cycles = std::max(2, (int)(seconds / 6.0));
                const double cyc_sec = seconds / (double)cycles;
                const uint32_t V = (uint32_t)inst.V;
                const uint32_t pool_top = std::max<uint32_t>(1, V / 3);
                const uint32_t pool_mid = std::max<uint32_t>(1, (V * 2) / 3);
                double pen_base_arr[3] = {1.02, 1.10, 1.18};
                double a_pen = (!dual_vol.empty())
                                   ? ((tid == 0) ? 1e-6 : ((tid == 1) ? 4e-6 : 1e-5))
                                   : ((tid == 0) ? (0.001 / n) : ((tid == 1) ? (0.004 / n) : (0.008 / n)));

                auto pick_v = [&]() -> uint32_t {
                    uint32_t r = rng.u32(10);
                    if (r < 4) return inst.by_eff[rng.u32(pool_top)];
                    if (r < 7) return inst.by_eff[rng.u32(pool_mid)];
                    return rng.u32(V);
                };

                for (int cyc = 0; cyc < cycles && !stop_flag.load(std::memory_order_relaxed); ++cyc) {
                    auto cyc_start = std::chrono::steady_clock::now();
                    double cyc_end = (cyc == cycles - 1) ? seconds : (cyc + 1) * cyc_sec;

                    st.clear();
                    if (!global_best.empty() && (cyc > 0 || tid == 0)) {
                        std::vector<uint32_t> snap;
                        { std::lock_guard<std::mutex> lk(best_mtx); snap = global_best; }
                        for (uint32_t id : snap) st.add(id);
                        if (cyc > 0) {
                            size_t drop = std::max<size_t>(2, (st.sol.size() * (15 + rng.u32(25))) / 100);
                            for (size_t d = 0; d < drop && !st.sol.empty(); ++d)
                                st.rem(st.sol[rng.u32((uint32_t)st.sol.size())]);
                        }
                    } else {
                        st.repair_and_fill(rng, 3);
                        report_sol(st.sol, st.total_wt, st.total_area, tid);
                    }

                    // Properly calibrated temperature for EXACT edge energy!
                    // At T_hi = 0.45 * max_wt, 1-edge collision (dE ~ 0.10 * max_wt) is freely crossed without entropic blowup!
                    double T_hi = (double)max_wt * (0.35 + 0.15 * tid);
                    double T_lo = (double)max_wt * 0.012;
                    double log_r = std::log(T_lo / T_hi);

                    const uint64_t chunk = 2048;
                    while (!stop_flag.load(std::memory_order_relaxed)) {
                        double now_el = std::chrono::duration<double>(std::chrono::steady_clock::now() - start_time).count();
                        if (now_el >= cyc_end || now_el >= seconds) break;
                        double frac = std::min(1.0, std::chrono::duration<double>(std::chrono::steady_clock::now() - cyc_start).count() / std::max(0.05, cyc_sec));
                        double T = T_hi * std::exp(log_r * frac);
                        double invT = 1.0 / T;
                        double e_pen = (double)max_wt * (pen_base_arr[tid] + 0.35 * frac * frac);

                        for (uint64_t s = 0; s < chunk; ++s) {
                            uint32_t mv = rng.u32(16);
                            if (mv < 6) {
                                uint32_t v = pick_v();
                                if (st.in_C(v)) continue;
                                int de = st.edge_deg_in_C(v);
                                if (de > 4 && frac > 0.3) continue; // fast reject hopeless high-degree proposals!
                                double dE = -(double)inst.wt[v] + e_pen * (double)de + a_pen * (double)inst.area[v];
                                if (dE <= 0.0 || rng.dbl() < std::exp(-dE * invT)) {
                                    st.add(v);
                                    if (st.total_edges == 0 && st.total_wt >= global_best_wt_atomic.load(std::memory_order_relaxed))
                                        report_sol(st.sol, st.total_wt, st.total_area, tid);
                                }
                            } else if (mv < 10) {
                                if (st.sol.empty()) continue;
                                uint32_t u = st.sol[rng.u32((uint32_t)st.sol.size())];
                                int de = -st.edge_deg_in_C(u);
                                double dE = (double)inst.wt[u] + e_pen * (double)de - a_pen * (double)inst.area[u];
                                if (dE <= 0.0 || rng.dbl() < std::exp(-dE * invT)) {
                                    st.rem(u);
                                    if (st.total_edges == 0 && st.total_wt >= global_best_wt_atomic.load(std::memory_order_relaxed))
                                        report_sol(st.sol, st.total_wt, st.total_area, tid);
                                }
                            } else {
                                // Smart swap: pick u in sol, remove u, pick v that is ADJACENT to u (so v lives in u's exact conflict pocket!)
                                if (st.sol.empty()) continue;
                                uint32_t u = st.sol[rng.u32((uint32_t)st.sol.size())];
                                uint32_t v = pick_v();
                                if (v == u || st.in_C(v)) continue;
                                int de_rem = -st.edge_deg_in_C(u);
                                int adj_uv = (int)((inst.row(u)[v >> 6] >> (v & 63)) & 1ULL);
                                int de_add = st.edge_deg_in_C(v) - adj_uv;
                                int de_net = de_rem + de_add;
                                double dE = -(double)((int)inst.wt[v] - (int)inst.wt[u])
                                            + e_pen * (double)de_net
                                            + a_pen * (double)((int64_t)inst.area[v] - (int64_t)inst.area[u]);
                                if (dE <= 0.0 || rng.dbl() < std::exp(-dE * invT)) {
                                    st.rem(u);
                                    st.add(v);
                                    if (st.total_edges == 0 && st.total_wt >= global_best_wt_atomic.load(std::memory_order_relaxed))
                                        report_sol(st.sol, st.total_wt, st.total_area, tid);
                                }
                            }
                        }
                    }

                    // End-of-cycle exact repair + (1,2)-sweep + (2,3) probes!
                    st.repair_and_fill(rng, 2);
                    st.exact_12_sweep(rng, false, 20);
                    report_sol(st.sol, st.total_wt, st.total_area, tid);
                    for (int p = 0; p < 120 && st.sol.size() >= 2; ++p) {
                        uint32_t u1 = st.sol[rng.u32((uint32_t)st.sol.size())];
                        uint32_t u2 = st.sol[rng.u32((uint32_t)st.sol.size())];
                        if (u1 != u2 && st.try_23_swap(u1, u2, rng, true)) {
                            st.exact_12_sweep(rng, false, 10);
                            report_sol(st.sol, st.total_wt, st.total_area, tid);
                        }
                    }
                }
            } else {
                // =========================================================================
                // ENGINE B (Threads 3,4,5): EXACT BITSET ARW-ILS + (1,2)/(2,3)-SWAPS + BREAKOUT KICKS!
                // Always feasible! Uses exact bitset free-set enumeration & frequency-weighted forced kicks!
                // =========================================================================
                std::vector<uint32_t> freq(inst.V, 0);
                if (!global_best.empty() && tid == 3) {
                    std::lock_guard<std::mutex> lk(best_mtx);
                    for (uint32_t id : global_best) st.add(id);
                } else {
                    st.repair_and_fill(rng, 2 + (tid % 4));
                }
                st.exact_12_sweep(rng, false, 20);
                report_sol(st.sol, st.total_wt, st.total_area, tid);

                std::vector<uint32_t> local_best = st.sol;
                int64_t local_best_wt = st.total_wt;
                int64_t local_best_area = st.total_area;
                int stall = 0;
                uint64_t iter = 0;

                while (!stop_flag.load(std::memory_order_relaxed)) {
                    ++iter;
                    double now_el = std::chrono::duration<double>(std::chrono::steady_clock::now() - start_time).count();
                    if (now_el >= seconds) break;

                    // 1. Run exact (1,2)-swap + plateau walk
                    bool imp = st.exact_12_sweep(rng, true, 6);

                    // 2. Probe exact (2,3)-swaps on random pairs of current codewords!
                    int probes = (inst.V <= 5000) ? 40 : 18;
                    for (int p = 0; p < probes && st.sol.size() >= 2; ++p) {
                        uint32_t u1 = st.sol[rng.u32((uint32_t)st.sol.size())];
                        uint32_t u2 = st.sol[rng.u32((uint32_t)st.sol.size())];
                        if (u1 == u2) continue;
                        if (st.try_23_swap(u1, u2, rng, true)) {
                            imp = true;
                            st.exact_12_sweep(rng, false, 15);
                        }
                    }

                    if (st.total_wt > local_best_wt ||
                        (st.total_wt == local_best_wt && st.total_area < local_best_area)) {
                        local_best = st.sol;
                        local_best_wt = st.total_wt;
                        local_best_area = st.total_area;
                        report_sol(st.sol, st.total_wt, st.total_area, tid);
                        stall = 0;
                    } else if (!imp) {
                        stall++;
                    }

                    // 3. Breakout / ARW forced-insertion perturbation!
                    int kick_sz = 1 + (int)rng.u32((stall < 8) ? 3 : ((stall < 20) ? 5 : 8));
                    // Occasionally sync to global best or local best before kicking!
                    if (stall >= 6) {
                        uint32_t act = rng.u32(10);
                        if (act < 5 && !global_best.empty()) {
                            st.clear();
                            std::vector<uint32_t> snap;
                            { std::lock_guard<std::mutex> lk(best_mtx); snap = global_best; }
                            for (uint32_t id : snap) st.add(id);
                        } else if (act < 8 && !local_best.empty()) {
                            st.clear();
                            for (uint32_t id : local_best) st.add(id);
                        } else {
                            st.clear();
                            st.repair_and_fill(rng, 2 + (int)rng.u32(5));
                            stall = 0;
                            continue;
                        }
                    }
                    st.forced_kick(rng, kick_sz, freq);
                    st.exact_12_sweep(rng, false, 15);
                    if (st.total_wt >= global_best_wt_atomic.load(std::memory_order_relaxed)) {
                        report_sol(st.sol, st.total_wt, st.total_area, tid);
                    }
                    if (stall > 30) {
                        std::fill(freq.begin(), freq.end(), 0);
                        stall = 0;
                    }
                }
            }
        });
    }

    for (auto& th : workers) th.join();

    double total_s = std::chrono::duration<double>(std::chrono::steady_clock::now() - start_time).count();
    std::cout << "[DONE] n=" << n << " group=" << group << " best |C|=" << (global_best_wt + 4)
              << " (verts=" << global_best.size() << ", area=" << global_best_area
              << ") elapsed=" << std::fixed << std::setprecision(2) << total_s << "s" << std::endl;
    if (!out_path.empty() && !global_best.empty()) write_json(out_path, inst, global_best);
    return 0;
}
