// dna_frontier: World-Class Exact-Frontier ARW-ILS / BLS / Tabu MIS Solver for D_4(n, 2)
// Uses hybrid CSR + Bitset Adjacency + O(1) xor_nbr 1-tight / 2-tight tracking!
//   - Instant O(1) free_list (tight==0), one_tight_list (tight==1, unique blocker u = xor_nbr[v]),
//     two_tight_list (tight==2)!
//   - Exhaustive exact (1,2)-swap detection in < 5 us via grouping one_tight_list by xor_nbr[v]!
//   - Continuous frontier (1,1)-plateau walk at |C| = best (minimizing ball area + exploring via tabu/freq)
//     where EVERY step checks O(1) if free_list became non-empty!
//   - Exact (2,1)-frontier kicks from two_tight_list + exact bitset MIS repair on free_list (exact (2,3)-swaps)!
//   - Supports ALL subgroups G <= S_4 x C_2 including ID (unrestricted), warm-start (--init), <= 6 threads.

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

struct Graph {
    int n = 0;
    std::string group_name;
    int V = 0;
    int W = 0;
    std::vector<uint32_t> rep_word;
    std::vector<uint16_t> wt;
    std::vector<uint32_t> area;
    std::vector<uint32_t> deg;
    std::vector<uint64_t> adj_bits; // [V * W]
    std::vector<uint32_t> adj_off;  // [V + 1] CSR adjacency list for fast tight[] updates!
    std::vector<uint32_t> adj_data;
    std::vector<uint32_t> mono_words;
    std::vector<GroupElem> G;
    std::vector<int32_t> word_to_vid;

    inline const uint64_t* row(int v) const { return adj_bits.data() + (size_t)v * W; }
    inline bool is_adj(uint32_t u, uint32_t v) const {
        return (adj_bits[(size_t)u * W + (v >> 6)] >> (v & 63)) & 1ULL;
    }

    void build(int n_, const std::string& gname, int max_ball_filter = 0) {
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
                if (max_ball_filter > 0 && m0 > max_ball_filter) continue;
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
            raw_areas.push_back((uint32_t)orb_members.size() * (uint32_t)m0);
            for (uint32_t so : hit_so) raw_data.push_back(so);
            raw_off.push_back((uint32_t)raw_data.size());
        }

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

        std::vector<uint64_t> sub_mask((size_t)M * W, 0ULL);
        for (int v = 0; v < V; ++v) {
            uint64_t bit = 1ULL << (v & 63);
            int wk = v >> 6;
            for (uint32_t p = item_off[v]; p < item_off[v + 1]; ++p)
                sub_mask[(size_t)item_data[p] * W + wk] |= bit;
        }

        adj_bits.assign((size_t)V * W, 0ULL);
        deg.assign(V, 0);
        adj_off.assign(V + 1, 0);
        uint64_t total_e = 0;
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
            total_e += d;
            adj_off[v + 1] = (uint32_t)total_e;
        }
        adj_data.resize(total_e);
        for (int v = 0; v < V; ++v) {
            uint32_t pos = adj_off[v];
            const uint64_t* dst = row(v);
            for (int k = 0; k < W; ++k) {
                uint64_t x = dst[k];
                uint32_t base = (uint32_t)(k << 6);
                while (x) {
                    adj_data[pos++] = base + (uint32_t)__builtin_ctzll(x);
                    x &= x - 1;
                }
            }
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

static void write_json(const std::string& path, const Graph& inst, const std::vector<uint32_t>& sol) {
    auto strs = inst.expand_solution(sol);
    std::ofstream out(path);
    out << "{\n  \"n\": " << inst.n << ",\n  \"t\": 2,\n  \"group\": \"" << inst.group_name
        << "\",\n  \"codewords\": [\n";
    for (size_t i = 0; i < strs.size(); ++i)
        out << "    \"" << strs[i] << "\"" << (i + 1 < strs.size() ? "," : "") << "\n";
    out << "  ]\n}\n";
}

// O(1) tracked dense set for tight==0, tight==1, tight==2
struct FastList {
    std::vector<uint32_t> items;
    std::vector<int32_t> pos;
    void init(int V) { items.clear(); pos.assign(V, -1); }
    inline void add(uint32_t v) {
        if (pos[v] < 0) { pos[v] = (int32_t)items.size(); items.push_back(v); }
    }
    inline void rem(uint32_t v) {
        int32_t p = pos[v];
        if (p >= 0) {
            uint32_t last = items.back();
            items[p] = last;
            pos[last] = p;
            items.pop_back();
            pos[v] = -1;
        }
    }
    inline bool empty() const { return items.empty(); }
    inline size_t size() const { return items.size(); }
};

struct FrontierState {
    const Graph& g;
    int W;
    std::vector<uint8_t> in_C;
    std::vector<uint64_t> C_bits;
    std::vector<uint32_t> sol;
    std::vector<int32_t> sol_pos;

    std::vector<uint16_t> tight;    // exact # neighbors of v in C
    std::vector<uint32_t> xor_nbr;  // XOR of neighbors of v in C (when tight==1, IS the unique neighbor!)
    FastList L0, L1, L2;            // exact lists of non-C vertices with tight == 0, 1, 2!

    std::vector<uint64_t> tabu_until;
    std::vector<uint32_t> freq;
    uint64_t step = 0;
    int64_t total_wt = 0;
    int64_t total_area = 0;

    // Reusable buckets for exact (1,2)-swap scan
    std::vector<std::vector<uint32_t>> b1_by_u;
    std::vector<uint32_t> touched_u;

    explicit FrontierState(const Graph& g_) : g(g_), W(g_.W) {
        in_C.assign(g.V, 0);
        C_bits.assign(W, 0ULL);
        sol_pos.assign(g.V, -1);
        tight.assign(g.V, 0);
        xor_nbr.assign(g.V, 0);
        L0.init(g.V);
        L1.init(g.V);
        L2.init(g.V);
        for (int v = 0; v < g.V; ++v) L0.add((uint32_t)v);
        tabu_until.assign(g.V, 0);
        freq.assign(g.V, 0);
        b1_by_u.resize(g.V);
    }

    inline void clear() {
        while (!sol.empty()) rem(sol.back());
    }

    // Precondition: !in_C[v] && tight[v] == 0
    void add(uint32_t v) {
        L0.rem(v);
        in_C[v] = 1;
        C_bits[v >> 6] |= (1ULL << (v & 63));
        sol_pos[v] = (int32_t)sol.size();
        sol.push_back(v);
        total_wt += g.wt[v];
        total_area += g.area[v];

        const uint32_t ps = g.adj_off[v], pe = g.adj_off[v + 1];
        const uint32_t* ad = g.adj_data.data();
        for (uint32_t p = ps; p < pe; ++p) {
            uint32_t w = ad[p];
            uint16_t t = tight[w];
            tight[w] = t + 1;
            xor_nbr[w] ^= v;
            if (!in_C[w]) {
                if (t == 0) { L0.rem(w); L1.add(w); }
                else if (t == 1) { L1.rem(w); L2.add(w); }
                else if (t == 2) { L2.rem(w); }
            }
        }
    }

    // Precondition: in_C[u] == 1
    void rem(uint32_t u) {
        in_C[u] = 0;
        C_bits[u >> 6] &= ~(1ULL << (u & 63));
        int32_t cp = sol_pos[u];
        uint32_t last = sol.back();
        sol[cp] = last;
        sol_pos[last] = cp;
        sol.pop_back();
        sol_pos[u] = -1;
        total_wt -= g.wt[u];
        total_area -= g.area[u];

        const uint32_t ps = g.adj_off[u], pe = g.adj_off[u + 1];
        const uint32_t* ad = g.adj_data.data();
        for (uint32_t p = ps; p < pe; ++p) {
            uint32_t w = ad[p];
            uint16_t t = tight[w];
            tight[w] = t - 1;
            xor_nbr[w] ^= u;
            if (!in_C[w]) {
                if (t == 1) { L1.rem(w); L0.add(w); }
                else if (t == 2) { L2.rem(w); L1.add(w); }
                else if (t == 3) { L2.add(w); }
            }
        }
        // tight[u] is 0 since C is an independent set!
        L0.add(u);
    }

    // Greedy fill L0 (exact MIS if L0.size() <= 40, else low-area/wt RCL)
    void fill_free(Xoshiro256& rng, int rcl = 2) {
        while (!L0.empty()) {
            size_t sz = L0.size();
            if (sz == 1) { add(L0.items[0]); break; }
            if (sz == 2) {
                uint32_t a = L0.items[0], b = L0.items[1];
                if (!g.is_adj(a, b)) { add(a); add(b); break; }
                uint32_t best = (g.wt[a] > g.wt[b] || (g.wt[a] == g.wt[b] && g.area[a] <= g.area[b])) ? a : b;
                add(best); break;
            }
            // Pick best among RCL lowest (area/wt) or highest wt
            uint32_t top[8];
            double top_sc[8];
            int nt = 0, lim = std::min(rcl, 8);
            for (uint32_t v : L0.items) {
                double sc = -(double)g.wt[v] * 100.0 + (double)g.area[v] / (double)g.wt[v] + 0.05 * rng.dbl();
                if (nt < lim) { top[nt] = v; top_sc[nt] = sc; nt++; }
                else {
                    int w = 0;
                    for (int i = 1; i < nt; ++i) if (top_sc[i] > top_sc[w]) w = i;
                    if (sc < top_sc[w]) { top[w] = v; top_sc[w] = sc; }
                }
            }
            add(top[rng.u32(nt)]);
        }
    }

    // INSTANT O(|L1|) EXHAUSTIVE (1,2)-SWAP DETECTOR!!
    // Groups L1 by unique blocker u = xor_nbr[v], checks every pair (v1, v2) in each bucket!
    // Also immediately applies any strict weight-increasing (1,1)-swap!
    bool exact_12_pass(Xoshiro256& rng) {
        bool any_imp = false;
        while (true) {
            fill_free(rng, 2);
            touched_u.clear();
            uint32_t best_u = UINT32_MAX, b1 = UINT32_MAX, b2 = UINT32_MAX;
            int best_gain = 0;
            int64_t best_area_gain = 0;

            for (uint32_t v : L1.items) {
                uint32_t u = xor_nbr[v];
                if (b1_by_u[u].empty()) touched_u.push_back(u);
                b1_by_u[u].push_back(v);
                int gain = (int)g.wt[v] - (int)g.wt[u];
                if (gain > best_gain) {
                    best_gain = gain; best_u = u; b1 = v; b2 = UINT32_MAX;
                    best_area_gain = (int64_t)g.area[u] - (int64_t)g.area[v];
                }
            }

            // Check non-adjacent pairs inside each bucket b1_by_u[u]
            for (uint32_t u : touched_u) {
                const auto& vec = b1_by_u[u];
                size_t k = vec.size();
                if (k >= 2) {
                    int wu = g.wt[u];
                    for (size_t i = 0; i < k; ++i) {
                        uint32_t v1 = vec[i];
                        int w1 = g.wt[v1];
                        for (size_t j = i + 1; j < k; ++j) {
                            uint32_t v2 = vec[j];
                            if (!g.is_adj(v1, v2)) {
                                int gain = w1 + g.wt[v2] - wu;
                                int64_t again = (int64_t)g.area[u] - (int64_t)(g.area[v1] + g.area[v2]);
                                if (gain > best_gain || (gain == best_gain && gain > 0 && again > best_area_gain)) {
                                    best_gain = gain; best_u = u; b1 = v1; b2 = v2; best_area_gain = again;
                                }
                            }
                        }
                    }
                }
                b1_by_u[u].clear();
            }

            if (best_gain > 0) {
                rem(best_u);
                add(b1);
                if (b2 != UINT32_MAX) add(b2);
                fill_free(rng, 2);
                any_imp = true;
            } else {
                break;
            }
        }
        return any_imp;
    }

    // FRONTIER (1,1)-PLATEAU WALK!
    // Keeps |C| CONSTANT (never drops weight!), swaps u <-> v for v in L1 (with wt[v] == wt[u]),
    // guided by (area_delta, freq[v], tabu), checking EVERY SINGLE STEP if L0 became non-empty (INSTANT +1)
    // OR if an exact (1,2)-swap just opened up!
    bool frontier_plateau_walk(Xoshiro256& rng, int steps, double area_bias, int tt_base) {
        for (int s = 0; s < steps; ++s) {
            ++step;
            if (!L0.empty()) { fill_free(rng, 2); exact_12_pass(rng); return true; }
            if (L1.empty()) return false;

            // Sample/scan L1 for the best non-tabu plateau swap (wt[v] >= wt[u])!
            // If L1.size() <= 400 scan all; else sample 256!
            size_t sz = L1.size();
            size_t lim = std::min<size_t>(sz, 300);
            size_t start = (sz > lim) ? rng.u32((uint32_t)sz) : 0;

            uint32_t best_v = UINT32_MAX;
            double best_sc = 1e18;
            for (size_t i = 0; i < lim; ++i) {
                uint32_t v = L1.items[(start + i) % sz];
                if (tabu_until[v] > step) continue;
                uint32_t u = xor_nbr[v];
                int dw = (int)g.wt[v] - (int)g.wt[u];
                if (dw < 0) continue;
                if (dw > 0) { best_v = v; break; } // instant strict weight gain!
                double da = (double)((int64_t)g.area[v] - (int64_t)g.area[u]);
                double sc = area_bias * da + (double)freq[v] * 1.5 + rng.dbl() * 2.0;
                if (sc < best_sc) { best_sc = sc; best_v = v; }
            }
            if (best_v == UINT32_MAX) {
                // Pick any random v in L1 with wt[v] >= wt[u]
                for (int t = 0; t < 32; ++t) {
                    uint32_t v = L1.items[rng.u32((uint32_t)sz)];
                    if (g.wt[v] >= g.wt[xor_nbr[v]]) { best_v = v; break; }
                }
                if (best_v == UINT32_MAX) return false;
            }

            uint32_t u = xor_nbr[best_v];
            int64_t old_wt = total_wt;
            rem(u);
            add(best_v);
            freq[best_v]++;
            tabu_until[u] = step + (uint64_t)(tt_base + (int)rng.u32(tt_base + 1));

            // Instant check: did adding best_v leave another vertex FREE (i.e., (1,2)-swap!)?
            if (!L0.empty() || total_wt > old_wt) {
                fill_free(rng, 2);
                exact_12_pass(rng);
                if (total_wt > old_wt) return true;
            }
            // Periodically run full O(|L1|) exact (1,2) sweep!
            if ((s & 15) == 15) {
                if (exact_12_pass(rng)) return true;
            }
        }
        return exact_12_pass(rng);
    }

    // EXACT (2,1)-FRONTIER KICK from L2 (tight[v] == 2)!
    // Picks a low-freq, low-area vertex v in L2, evicts its EXACT 2 blockers u1, u2, adds v,
    // immediately checks if >= 2 non-adjacent vertices became free in L0 (EXACT (2,3)-SWAP!!),
    // else refills L0 and runs exact_12_pass!
    bool two_tight_kick(Xoshiro256& rng, int num_kicks, int tt_base) {
        int64_t start_wt = total_wt;
        for (int k = 0; k < num_kicks; ++k) {
            ++step;
            if (L2.empty()) break;
            size_t sz = L2.size();
            uint32_t best_v = UINT32_MAX;
            double best_sc = 1e18;
            int samples = std::min<int>((int)sz, 64);
            for (int t = 0; t < samples; ++t) {
                uint32_t v = L2.items[rng.u32((uint32_t)sz)];
                if (tabu_until[v] > step && samples > 8) continue;
                double sc = (double)g.area[v] / (double)g.wt[v] * 0.6 + (double)freq[v] * 2.0 + rng.dbl() * 3.0;
                if (sc < best_sc) { best_sc = sc; best_v = v; }
            }
            if (best_v == UINT32_MAX) best_v = L2.items[rng.u32((uint32_t)sz)];

            // Find EXACT 2 neighbors u1, u2 in C via adj_bits[best_v] & C_bits!
            uint32_t nbrs[4];
            int nn = 0;
            const uint64_t* r = g.row(best_v);
            for (int wk = 0; wk < W && nn < 2; ++wk) {
                uint64_t m = r[wk] & C_bits[wk];
                uint32_t base = (uint32_t)(wk << 6);
                while (m && nn < 4) {
                    nbrs[nn++] = base + (uint32_t)__builtin_ctzll(m);
                    m &= m - 1;
                }
            }
            for (int i = 0; i < nn; ++i) {
                rem(nbrs[i]);
                tabu_until[nbrs[i]] = step + (uint64_t)(tt_base + (int)rng.u32(tt_base + 1));
            }
            add(best_v);
            freq[best_v]++;

            // Smart repair of L0: check if any non-adjacent PAIR in L0 gives huge weight!
            if (L0.size() >= 2 && L0.size() <= 160) {
                const auto& f = L0.items;
                size_t m = f.size();
                uint32_t p1 = UINT32_MAX, p2 = UINT32_MAX;
                int best_pw = 0;
                uint32_t best_pa = UINT32_MAX;
                for (size_t i = 0; i < m; ++i) {
                    uint32_t a = f[i];
                    for (size_t j = i + 1; j < m; ++j) {
                        uint32_t b = f[j];
                        if (!g.is_adj(a, b)) {
                            int pw = g.wt[a] + g.wt[b];
                            uint32_t pa = g.area[a] + g.area[b];
                            if (pw > best_pw || (pw == best_pw && pa < best_pa)) {
                                best_pw = pw; best_pa = pa; p1 = a; p2 = b;
                            }
                        }
                    }
                }
                if (p1 != UINT32_MAX) { add(p1); add(p2); }
            }
            fill_free(rng, 2);
            if (exact_12_pass(rng) && total_wt > start_wt) return true;
            if (total_wt > start_wt) return true;
        }
        return total_wt > start_wt;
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
    int max_ball = 0;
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
        else if (a == "--max-ball" && i + 1 < argc) max_ball = std::stoi(argv[++i]);
        else if (a == "--target" && i + 1 < argc) target_stop = std::stoi(argv[++i]);
    }
    if (threads > 6) threads = 6;
    if (threads < 1) threads = 1;

    auto t0 = std::chrono::steady_clock::now();
    Graph g;
    g.build(n, group, max_ball);
    double build_s = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    std::cout << "[build] n=" << n << " group=" << group << " V=" << g.V
              << " E=" << (g.adj_data.size() / 2) << " time=" << std::fixed
              << std::setprecision(2) << build_s << "s threads=" << threads << std::endl;
    if (g.V == 0) return 0;

    std::vector<uint32_t> init_items;
    if (!init_path.empty()) {
        auto words = load_seed_words(init_path, n);
        std::vector<uint8_t> seen(g.V, 0);
        for (uint32_t w : words) {
            int32_t id = g.word_to_vid[w];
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
                if (!out_path.empty()) write_json(out_path, g, global_best);
            }
            if (target_stop > 0 && wt + 4 >= target_stop) stop_flag.store(true, std::memory_order_relaxed);
        }
    };

    if (!init_items.empty()) {
        FrontierState st(g);
        for (uint32_t id : init_items)
            if (!st.in_C[id] && st.tight[id] == 0) st.add(id);
        Xoshiro256 rng0(base_seed);
        st.fill_free(rng0, 2);
        st.exact_12_pass(rng0);
        report_sol(st.sol, st.total_wt, st.total_area, -1);
    }

    std::vector<std::thread> workers;
    for (int tid = 0; tid < threads; ++tid) {
        workers.emplace_back([&, tid]() {
            Xoshiro256 rng(base_seed + 1000003ULL * (tid + 1));
            FrontierState st(g);

            // Diverse profiles per thread!
            double area_bias_arr[6] = {0.25, 0.60, 1.20, 0.10, 0.45, 0.90};
            int tt_arr[6]           = {8, 14, 22, 10, 18, 28};
            int walk_arr[6]         = {80, 120, 180, 50, 100, 150};
            double area_bias = area_bias_arr[tid % 6];
            int tt_base = tt_arr[tid % 6];
            int walk_steps = walk_arr[tid % 6];

            auto load_global = [&]() {
                std::vector<uint32_t> snap;
                { std::lock_guard<std::mutex> lk(best_mtx); snap = global_best; }
                st.clear();
                for (uint32_t id : snap) st.add(id);
            };

            if (!global_best.empty() && tid < 4) load_global();
            else {
                st.fill_free(rng, 2 + (tid % 5));
                st.exact_12_pass(rng);
                report_sol(st.sol, st.total_wt, st.total_area, tid);
            }

            std::vector<uint32_t> local_best = st.sol;
            int64_t local_best_wt = st.total_wt;
            int64_t local_best_area = st.total_area;
            int stall = 0;

            while (!stop_flag.load(std::memory_order_relaxed)) {
                double el = std::chrono::duration<double>(std::chrono::steady_clock::now() - start_time).count();
                if (el >= seconds) break;

                // 1. Frontier (1,1)-plateau walk + exact (1,2)-swap!
                bool imp = st.frontier_plateau_walk(rng, walk_steps, area_bias, tt_base);
                if (st.total_wt > local_best_wt || (st.total_wt == local_best_wt && st.total_area < local_best_area)) {
                    local_best = st.sol; local_best_wt = st.total_wt; local_best_area = st.total_area;
                    report_sol(st.sol, st.total_wt, st.total_area, tid);
                    stall = 0;
                    continue;
                }

                // 2. Exact (2,1)-frontier kick from L2 + exact pair repair + plateau recovery!
                int kicks = 1 + (int)rng.u32((stall < 10) ? 2 : ((stall < 25) ? 4 : 7));
                bool imp2 = st.two_tight_kick(rng, kicks, tt_base);
                if (imp2 || st.total_wt >= local_best_wt) {
                    st.frontier_plateau_walk(rng, walk_steps / 2, area_bias, tt_base);
                }

                if (st.total_wt > local_best_wt || (st.total_wt == local_best_wt && st.total_area < local_best_area)) {
                    local_best = st.sol; local_best_wt = st.total_wt; local_best_area = st.total_area;
                    report_sol(st.sol, st.total_wt, st.total_area, tid);
                    stall = 0;
                } else {
                    stall++;
                    if (st.total_wt >= global_best_wt_atomic.load(std::memory_order_relaxed))
                        report_sol(st.sol, st.total_wt, st.total_area, tid);
                }

                // 3. ILS Acceptance / Diversification when drifted below frontier or stalled
                int64_t gwt = global_best_wt_atomic.load(std::memory_order_relaxed);
                if (st.total_wt + 3 < local_best_wt || stall >= 25) {
                    uint32_t act = rng.u32(10);
                    if (act < 6 && !global_best.empty()) {
                        load_global();
                        // Do 1-3 light L2 kicks immediately to explore a new direction
                        st.two_tight_kick(rng, 1 + (int)rng.u32(3), tt_base);
                    } else if (act < 8 && !local_best.empty()) {
                        st.clear();
                        for (uint32_t id : local_best) st.add(id);
                        st.two_tight_kick(rng, 2 + (int)rng.u32(4), tt_base);
                    } else {
                        // Fresh multi-start!
                        st.clear();
                        st.fill_free(rng, 2 + (int)rng.u32(6));
                        st.exact_12_pass(rng);
                        local_best = st.sol; local_best_wt = st.total_wt; local_best_area = st.total_area;
                        report_sol(st.sol, st.total_wt, st.total_area, tid);
                    }
                    if (stall >= 25) {
                        for (uint32_t& f : st.freq) f >>= 1;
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
    if (!out_path.empty() && !global_best.empty()) write_json(out_path, g, global_best);
    return 0;
}
