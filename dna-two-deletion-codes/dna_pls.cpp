// dna_pls: Pullan-Hoos Phased Local Search (PLS / DLS-MC) + Exact Bitset (1,2) & Correlated (2,3) Swaps!
// Specifically engineered for Sloane-style 2-deletion code MIS graphs D_4(n, 2).
// Key weapons:
//   1. Exact bitset conflict graph adj_bits[v] (zero subseq multiplicity artifacts!)
//   2. Dynamic vertex penalties pen[v] incremented on every local optimum -> escapes rigid crystals!
//   3. Exact Caro-Wei min-residual-degree expansion: argmin popcount(adj_bits[v] & free_bits) / wt[v]
//   4. Three Pullan-Hoos phases alternating per thread:
//      - Random-selection phase (maximizes diversity)
//      - Penalty-guided phase (escapes visited basins)
//      - Residual-degree-guided phase (packs maximum density)
//   5. Exact bitset (1,2)-swap sweep + correlated 2-tight (2,3)-swap probes!
//   6. ALL subgroups of S_4 x C_2 (including D4_diag2, V4_pair, V4_pairxC2, S3_diag, etc.) + ID!
// Strictly capped to <= 6 worker threads.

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
    std::vector<std::array<uint8_t, 4>> v4p = {{0,1,2,3}, {1,0,2,3}, {0,1,3,2}, {1,0,3,2}};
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
    else if (name == "S3_diag") {
        for (auto& p : s3) G.push_back({{p[0],p[1],p[2],p[3]}, (uint8_t)parity(p)});
    }
    else if (name == "C4") add_set(c4, false);
    else if (name == "V4") add_set(v4, false);
    else if (name == "V4_pair") add_set(v4p, false);
    else if (name == "V4_pairxC2") add_set(v4p, true);
    else if (name == "V4_pair_d1") {
        G = {{{0,1,2,3},0}, {{1,0,2,3},1}, {{0,1,3,2},1}, {{1,0,3,2},0}};
    }
    else if (name == "V4_pair_d2") {
        G = {{{0,1,2,3},0}, {{1,0,2,3},0}, {{0,1,3,2},1}, {{1,0,3,2},1}};
    }
    else if (name == "TWIST4") G = {{{0,1,2,3},0}, {{1,2,3,0},1}, {{2,3,0,1},0}, {{3,0,1,2},1}};
    else if (name == "V4_diag") G = {{{0,1,2,3},0}, {{1,0,3,2},0}, {{2,3,0,1},1}, {{3,2,1,0},1}};
    else if (name == "C4xC2") add_set(c4, true);
    else if (name == "V4xC2") add_set(v4, true);
    else if (name == "D4") add_set(d4, false);
    else if (name == "D4xC2") add_set(d4, true);
    else if (name == "D4_diag") {
        for (int i = 0; i < 4; ++i) G.push_back({{d4[i][0],d4[i][1],d4[i][2],d4[i][3]}, 0});
        for (int i = 4; i < 8; ++i) G.push_back({{d4[i][0],d4[i][1],d4[i][2],d4[i][3]}, 1});
    }
    else if (name == "D4_diag2") {
        // V4 normal with rev=0, remaining 4 elements of D4 with rev=1
        // D4 elements: id(0), (0123)(1), (02)(13)(0), (0321)(1), (03)(12)(0), (13)(1), (01)(23)(0), (02)(1)
        G = {{{0,1,2,3},0}, {{2,3,0,1},0}, {{3,2,1,0},0}, {{1,0,3,2},0},
             {{1,2,3,0},1}, {{3,0,1,2},1}, {{0,3,2,1},1}, {{2,1,0,3},1}};
    }
    else if (name == "D4_diag3") {
        // V4_pair (on square diagonals: id, (02), (13), (02)(13)) with rev=0, rest rev=1
        G = {{{0,1,2,3},0}, {{2,1,0,3},0}, {{0,3,2,1},0}, {{2,3,0,1},0},
             {{1,2,3,0},1}, {{3,0,1,2},1}, {{3,2,1,0},1}, {{1,0,3,2},1}};
    }
    else if (name == "A4") add_set(a4, false);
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

struct Graph {
    int n = 0;
    std::string group_name;
    int V = 0;
    int W = 0;
    int max_wt = 1;
    std::vector<uint32_t> rep_word;
    std::vector<uint16_t> wt;
    std::vector<uint32_t> area;
    std::vector<uint32_t> deg;
    std::vector<uint64_t> adj_bits;
    std::vector<uint64_t> all_mask;
    std::vector<uint32_t> mono_words;
    std::vector<GroupElem> G;
    std::vector<int32_t> word_to_vid;

    inline const uint64_t* row(int v) const { return adj_bits.data() + (size_t)v * W; }
    inline bool is_adj(uint32_t u, uint32_t v) const {
        return (adj_bits[(size_t)u * W + (v >> 6)] >> (v & 63)) & 1ULL;
    }

    void build(int n_, const std::string& gname) {
        n = n_;
        group_name = gname;
        G = make_subgroup(gname);
        const uint32_t N = 1u << (2 * n);
        const uint32_t S_total = 1u << (2 * (n - 2));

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
                int m0 = get_ball(w, n, pairs, b0);
                raw_reps.push_back(w);
                raw_wts.push_back(1);
                raw_areas.push_back((uint32_t)m0);
                for (int k = 0; k < m0; ++k) raw_data.push_back((uint32_t)sub_orb_id[b0[k]]);
                raw_off.push_back((uint32_t)raw_data.size());
                continue;
            }
            orb_members.clear();
            for (const auto& g : G) {
                uint32_t w2 = apply_g(w, n, g);
                if (!visited[w2]) { visited[w2] = 1; orb_members.push_back(w2); }
            }
            int m0 = get_ball(w, n, pairs, b0);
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
            raw_areas.push_back((uint32_t)orb_members.size() * (uint32_t)m0);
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

        rep_word.clear(); wt.clear(); area.clear();
        std::vector<uint32_t> item_off, item_data;
        word_to_vid.assign(N, -1);
        max_wt = 1;
        for (uint32_t i = 0; i < R; ++i) {
            if (dom[i]) continue;
            uint32_t id = (uint32_t)rep_word.size();
            rep_word.push_back(raw_reps[i]);
            wt.push_back(raw_wts[i]);
            if (raw_wts[i] > max_wt) max_wt = raw_wts[i];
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

        std::vector<uint64_t> sub_mask((size_t)M * W, 0ULL);
        for (int v = 0; v < V; ++v) {
            uint64_t bit = 1ULL << (v & 63);
            int wk = v >> 6;
            for (uint32_t p = item_off[v]; p < item_off[v + 1]; ++p)
                sub_mask[(size_t)item_data[p] * W + wk] |= bit;
        }

        adj_bits.assign((size_t)V * W, 0ULL);
        deg.assign(V, 0);
        for (int v = 0; v < V; ++v) {
            uint64_t* dst = adj_bits.data() + (size_t)v * W;
            for (uint32_t p = item_off[v]; p < item_off[v + 1]; ++p) {
                const uint64_t* src = sub_mask.data() + (size_t)item_data[p] * W;
                for (int k = 0; k < W; ++k) dst[k] |= src[k];
            }
            dst[v >> 6] &= ~(1ULL << (v & 63));
            uint32_t d = 0;
            for (int k = 0; k < W; ++k) d += (uint32_t)__builtin_popcountll(dst[k]);
            deg[v] = d;
        }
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

static void write_json(const std::string& path, const Graph& inst, const std::vector<uint32_t>& sol) {
    auto strs = inst.expand_solution(sol);
    std::ofstream out(path);
    out << "{\n  \"n\": " << inst.n << ",\n  \"t\": 2,\n  \"group\": \"" << inst.group_name
        << "\",\n  \"codewords\": [\n";
    for (size_t i = 0; i < strs.size(); ++i)
        out << "    \"" << strs[i] << "\"" << (i + 1 < strs.size() ? "," : "") << "\n";
    out << "  ]\n}\n";
}

struct PLSState {
    const Graph& g;
    int W;
    std::vector<uint64_t> C_bits;
    std::vector<uint32_t> sol;
    std::vector<int32_t> sol_pos;
    std::vector<uint32_t> pen; // Pullan-Hoos dynamic vertex penalties!
    int64_t total_wt = 0;
    int64_t total_area = 0;

    std::vector<uint64_t> free_bits, tmp1, tmp2;
    std::vector<uint32_t> frees;

    explicit PLSState(const Graph& g_) : g(g_), W(g_.W) {
        C_bits.assign(W, 0ULL);
        sol_pos.assign(g.V, -1);
        pen.assign(g.V, 0);
        free_bits.resize(W);
        tmp1.resize(W);
        tmp2.resize(W);
    }

    inline bool in_C(uint32_t v) const { return (C_bits[v >> 6] >> (v & 63)) & 1ULL; }

    inline void clear() {
        std::fill(C_bits.begin(), C_bits.end(), 0ULL);
        for (uint32_t u : sol) sol_pos[u] = -1;
        sol.clear();
        total_wt = 0;
        total_area = 0;
    }

    inline void add(uint32_t v) {
        C_bits[v >> 6] |= (1ULL << (v & 63));
        sol_pos[v] = (int32_t)sol.size();
        sol.push_back(v);
        total_wt += g.wt[v];
        total_area += g.area[v];
    }

    inline void rem(uint32_t u) {
        C_bits[u >> 6] &= ~(1ULL << (u & 63));
        int32_t p = sol_pos[u];
        uint32_t last = sol.back();
        sol[p] = last;
        sol_pos[last] = p;
        sol.pop_back();
        sol_pos[u] = -1;
        total_wt -= g.wt[u];
        total_area -= g.area[u];
    }

    void compute_free(std::vector<uint64_t>& out) const {
        for (int k = 0; k < W; ++k) out[k] = C_bits[k];
        for (uint32_t u : sol) {
            const uint64_t* r = g.row(u);
            for (int k = 0; k < W; ++k) out[k] |= r[k];
        }
        for (int k = 0; k < W; ++k) out[k] = g.all_mask[k] & ~out[k];
    }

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

    inline int res_deg(uint32_t v, const std::vector<uint64_t>& mask) const {
        const uint64_t* r = g.row(v);
        const uint64_t* m = mask.data();
        int d = 0;
        for (int k = 0; k < W; ++k) d += __builtin_popcountll(r[k] & m[k]);
        return d;
    }

    // Pullan-Hoos Phased Expand!
    // phase == 0: PENALTY-GUIDED + MIN-RESIDUAL-DEGREE (Caro-Wei!)
    // phase == 1: PURE MIN-RESIDUAL-DEGREE (samples / exact Caro-Wei!)
    // phase == 2: RANDOM-PENALTY (uniform among minimum-penalty vertices -> max diversity!)
    void expand(Xoshiro256& rng, int phase) {
        compute_free(free_bits);
        while (true) {
            extract_bits(free_bits, frees);
            if (frees.empty()) break;

            uint32_t pick = frees[0];
            size_t nf = frees.size();

            if (phase == 2) {
                // Pick randomly among max-weight, min-penalty vertices!
                uint32_t best_pen = UINT32_MAX;
                int best_wt = 0;
                uint32_t ties = 0;
                size_t lim = std::min<size_t>(nf, 256);
                size_t st_i = (nf > lim) ? rng.u32((uint32_t)nf) : 0;
                for (size_t i = 0; i < lim; ++i) {
                    uint32_t v = frees[(st_i + i) % nf];
                    int w = g.wt[v];
                    uint32_t p = pen[v];
                    if (w > best_wt || (w == best_wt && p < best_pen)) {
                        best_wt = w; best_pen = p; pick = v; ties = 1;
                    } else if (w == best_wt && p == best_pen) {
                        if (rng.u32(++ties) == 0) pick = v;
                    }
                }
            } else {
                // Caro-Wei min residual degree! (If nf is huge, sample 48..96 candidates so it's instant!)
                size_t lim = (nf <= 80) ? nf : ((phase == 1) ? 96 : 64);
                size_t st_i = (nf > lim) ? rng.u32((uint32_t)nf) : 0;
                double best_sc = 1e30;
                uint32_t ties = 0;
                for (size_t i = 0; i < lim; ++i) {
                    uint32_t v = frees[(st_i + i) % nf];
                    int rd = res_deg(v, free_bits);
                    // Caro-Wei score: minimize (rd + 1) / wt[v] + penalty!
                    double sc = (double)(rd + 1) / (double)g.wt[v];
                    if (phase == 0) sc += (double)pen[v] * 1.5;
                    else sc += (double)pen[v] * 0.2;
                    sc += rng.dbl() * 0.15;
                    if (sc < best_sc) { best_sc = sc; pick = v; ties = 1; }
                }
            }

            add(pick);
            const uint64_t* r = g.row(pick);
            for (int k = 0; k < W; ++k) free_bits[k] &= ~r[k];
            free_bits[pick >> 6] &= ~(1ULL << (pick & 63));
        }
    }

    // Exact bitset (1,2)-swap + penalty-guided (1,1)-plateau move!
    bool local_search_12(Xoshiro256& rng, int phase, int max_plateau_steps) {
        bool any_wt_imp = false;
        std::vector<uint32_t> order;
        int plateau_done = 0;

        for (int pass = 0; pass < 15; ++pass) {
            bool changed = false;
            order = sol;
            for (size_t i = order.size(); i > 1; --i) std::swap(order[i - 1], order[rng.u32((uint32_t)i)]);

            for (uint32_t u : order) {
                if (!in_C(u)) continue;
                int old_wt = g.wt[u];
                rem(u);
                compute_free(tmp1);
                extract_bits(tmp1, frees);
                if (frees.size() <= 1) { add(u); continue; }

                int best_wt = old_wt;
                uint32_t b1 = UINT32_MAX, b2 = UINT32_MAX;
                uint32_t best_plat_v = UINT32_MAX;
                double best_plat_sc = 1e30;

                for (uint32_t v1 : frees) {
                    int w1 = g.wt[v1];
                    if (w1 > best_wt) {
                        best_wt = w1; b1 = v1; b2 = UINT32_MAX;
                    } else if (w1 == old_wt && v1 != u) {
                        double psc = (double)pen[v1] * 2.0 + (phase == 1 ? (double)g.deg[v1] * 0.001 : 0.0) + rng.dbl();
                        if (psc < best_plat_sc) { best_plat_sc = psc; best_plat_v = v1; }
                    }
                    // Check non-adjacent partners v2 > v1 in tmp1!
                    const uint64_t* r1 = g.row(v1);
                    int start_k = v1 >> 6;
                    for (int k = start_k; k < W; ++k) {
                        uint64_t x = tmp1[k] & ~r1[k];
                        if (k == start_k) x &= ((v1 & 63) == 63) ? 0ULL : ((~0ULL << (v1 & 63)) << 1);
                        uint32_t base = (uint32_t)(k << 6);
                        while (x) {
                            uint32_t v2 = base + (uint32_t)__builtin_ctzll(x);
                            x &= x - 1;
                            int w12 = w1 + g.wt[v2];
                            if (w12 > best_wt) {
                                best_wt = w12; b1 = v1; b2 = v2;
                            }
                        }
                    }
                }

                if (b1 != UINT32_MAX) {
                    add(b1);
                    if (b2 != UINT32_MAX) add(b2);
                    expand(rng, phase);
                    any_wt_imp = true;
                    changed = true;
                } else if (best_plat_v != UINT32_MAX && plateau_done < max_plateau_steps && pen[best_plat_v] <= pen[u]) {
                    add(best_plat_v);
                    plateau_done++;
                    changed = true;
                } else {
                    add(u);
                }
            }
            if (!changed) break;
        }
        return any_wt_imp;
    }

    // Correlated (2,3)-swap: remove u1 and a close neighbor u2 (or random u2), check exact 3-IS in free!
    bool try_23_swap(uint32_t u1, uint32_t u2, Xoshiro256& rng, int phase) {
        int old_wt = g.wt[u1] + g.wt[u2];
        rem(u1); rem(u2);
        compute_free(tmp1);
        extract_bits(tmp1, frees);
        if (frees.size() <= 2) { add(u1); add(u2); return false; }

        if (frees.size() > 140) {
            std::partial_sort(frees.begin(), frees.begin() + 140, frees.end(), [&](uint32_t a, uint32_t b) {
                if (g.wt[a] != g.wt[b]) return g.wt[a] > g.wt[b];
                return pen[a] < pen[b];
            });
            frees.resize(140);
        }

        int best_wt = old_wt;
        uint32_t b1 = UINT32_MAX, b2 = UINT32_MAX, b3 = UINT32_MAX;
        int checks = 0;

        for (uint32_t v1 : frees) {
            int w1 = g.wt[v1];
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
                    if (w12 > best_wt) { best_wt = w12; b1 = v1; b2 = v2; b3 = UINT32_MAX; goto done23; }
                    const uint64_t* r2 = g.row(v2);
                    int k2 = v2 >> 6;
                    for (int j = k2; j < W; ++j) {
                        uint64_t x3 = tmp2[j] & ~r2[j];
                        if (j == k2) x3 &= ((v2 & 63) == 63) ? 0ULL : ((~0ULL << (v2 & 63)) << 1);
                        if (x3) {
                            uint32_t v3 = (uint32_t)(j << 6) + (uint32_t)__builtin_ctzll(x3);
                            int w123 = w12 + g.wt[v3];
                            if (w123 > best_wt) { best_wt = w123; b1 = v1; b2 = v2; b3 = v3; goto done23; }
                        }
                    }
                    if (++checks > 20000) goto done23;
                }
            }
        }
    done23:
        if (b1 != UINT32_MAX) {
            add(b1);
            if (b2 != UINT32_MAX) add(b2);
            if (b3 != UINT32_MAX) add(b3);
            expand(rng, phase);
            return true;
        }
        add(u1); add(u2);
        return false;
    }

    // Pullan-Hoos Perturb: force-insert a low-penalty vertex v (evicting N(v) cap C), OR restart from {v}!
    void perturb(Xoshiro256& rng, int phase, bool hard_restart) {
        // Pick lowest-penalty non-C vertex among 64 random samples!
        uint32_t best_v = UINT32_MAX;
        uint32_t best_p = UINT32_MAX;
        int best_w = 0;
        for (int t = 0; t < 64; ++t) {
            uint32_t v = rng.u32((uint32_t)g.V);
            if (in_C(v)) continue;
            if (g.wt[v] > best_w || (g.wt[v] == best_w && pen[v] < best_p)) {
                best_w = g.wt[v]; best_p = pen[v]; best_v = v;
            }
        }
        if (best_v == UINT32_MAX) best_v = rng.u32((uint32_t)g.V);

        if (hard_restart) {
            clear();
            add(best_v);
            expand(rng, phase);
        } else {
            // Evict exact neighbors of best_v in C
            const uint64_t* r = g.row(best_v);
            std::vector<uint32_t> evict;
            for (int k = 0; k < W; ++k) {
                uint64_t m = r[k] & C_bits[k];
                uint32_t base = (uint32_t)(k << 6);
                while (m) {
                    evict.push_back(base + (uint32_t)__builtin_ctzll(m));
                    m &= m - 1;
                }
            }
            for (uint32_t u : evict) rem(u);
            add(best_v);
            expand(rng, phase);
        }
    }
};

int main(int argc, char** argv) {
    int n = 7;
    std::string group = "ID";
    int threads = 6;
    double seconds = 30.0;
    uint64_t base_seed = 42;
    std::string out_path = "";
    int target_stop = 0;

    for (int i = 1; i < argc; ++i) {
        std::string a = argv[i];
        if (a == "--n" && i + 1 < argc) n = std::stoi(argv[++i]);
        else if (a == "--group" && i + 1 < argc) group = argv[++i];
        else if (a == "--threads" && i + 1 < argc) threads = std::stoi(argv[++i]);
        else if (a == "--seconds" && i + 1 < argc) seconds = std::stod(argv[++i]);
        else if (a == "--seed" && i + 1 < argc) base_seed = std::stoull(argv[++i]);
        else if (a == "--out" && i + 1 < argc) out_path = argv[++i];
        else if (a == "--target" && i + 1 < argc) target_stop = std::stoi(argv[++i]);
    }
    if (threads > 6) threads = 6;
    if (threads < 1) threads = 1;

    auto t0 = std::chrono::steady_clock::now();
    Graph g;
    g.build(n, group);
    double build_s = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    std::cout << "[build] n=" << n << " group=" << group << " V=" << g.V << " W=" << g.W
              << " max_wt=" << g.max_wt << " time=" << std::fixed << std::setprecision(2)
              << build_s << "s threads=" << threads << std::endl;
    if (g.V == 0) return 0;

    std::mutex best_mtx;
    std::vector<uint32_t> global_best;
    int64_t global_best_wt = 0;
    int64_t global_best_area = (1LL << 60);
    std::atomic<int64_t> global_best_wt_atomic{0};
    std::atomic<bool> stop_flag{false};
    auto start_time = std::chrono::steady_clock::now();

    auto report = [&](const std::vector<uint32_t>& sol, int64_t wt, int64_t area, int tid) {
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
                if (!out_path.empty()) write_json(out_path, g, global_best);
            }
            if (target_stop > 0 && wt + 4 >= target_stop) stop_flag.store(true, std::memory_order_relaxed);
        }
    };

    std::vector<std::thread> workers;
    for (int tid = 0; tid < threads; ++tid) {
        workers.emplace_back([&, tid]() {
            Xoshiro256 rng(base_seed + 1000003ULL * (tid + 1));
            PLSState st(g);
            int phase = tid % 3;
            int pen_delay = 5 + (tid * 3); // Pullan-Hoos penalty decay period
            int since_decay = 0;
            uint64_t iter = 0;

            st.expand(rng, phase);
            st.local_search_12(rng, phase, 20);
            report(st.sol, st.total_wt, st.total_area, tid);

            while (!stop_flag.load(std::memory_order_relaxed)) {
                ++iter;
                double el = std::chrono::duration<double>(std::chrono::steady_clock::now() - start_time).count();
                if (el >= seconds) break;

                // Cycle through Pullan-Hoos phases every 40 iterations!
                if ((iter % 40) == 0) phase = (phase + 1) % 3;

                // 1. Local search (1,2) + plateau
                st.local_search_12(rng, phase, 15);
                report(st.sol, st.total_wt, st.total_area, tid);

                // 2. Quick (2,3)-swap probes when near best!
                if (st.total_wt + g.max_wt * 2 >= global_best_wt_atomic.load(std::memory_order_relaxed) && st.sol.size() >= 2) {
                    int probes = (g.V <= 5000) ? 35 : 15;
                    for (int p = 0; p < probes; ++p) {
                        uint32_t u1 = st.sol[rng.u32((uint32_t)st.sol.size())];
                        uint32_t u2 = st.sol[rng.u32((uint32_t)st.sol.size())];
                        if (u1 != u2 && st.try_23_swap(u1, u2, rng, phase)) {
                            st.local_search_12(rng, phase, 10);
                            report(st.sol, st.total_wt, st.total_area, tid);
                        }
                    }
                }

                // 3. Pullan-Hoos Dynamic Penalty Update on current local optimum!
                for (uint32_t u : st.sol) st.pen[u]++;
                since_decay++;
                if (since_decay >= pen_delay) {
                    since_decay = 0;
                    for (uint32_t& p : st.pen) if (p > 0) p--;
                }

                // 4. Perturb: 75% soft forced-insert of low-penalty vertex, 25% hard fresh restart from min-penalty vertex!
                bool hard = (rng.u32(4) == 0);
                st.perturb(rng, phase, hard);
                if (!hard && rng.u32(3) == 0) st.perturb(rng, phase, false); // occasional double-kick!
            }
        });
    }

    for (auto& th : workers) th.join();
    double total_s = std::chrono::duration<double>(std::chrono::steady_clock::now() - start_time).count();
    std::cout << "[DONE] n=" << n << " group=" << group << " best |C|=" << (global_best_wt + 4)
              << " (verts=" << global_best.size() << ", area=" << global_best_area
              << ") elapsed=" << std::fixed << std::setprecision(2) << total_s << "s" << std::endl;
    if (!out_path.empty() && !global_best.empty()) write_json(out_path, g, global_best);
    return 0;
}
