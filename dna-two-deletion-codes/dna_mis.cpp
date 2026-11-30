// Ultra-fast C++20 Parallel 2-Deletion DNA Codebook Optimizer
// Bipartite (word <-> (n-2)-mer) inverted index + exact subset-dominance reduction
// + Exact small-pocket bitset MIS (up to 256 free candidates)
// + Ball-area-aware (1,2)-swap, correlated (k, k+1) LNS, forced-insertion ARW-ILS
// Strictly capped to <= 6 worker threads.

#include <algorithm>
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
#include <unordered_map>
#include <unordered_set>
#include <vector>

static const char ALPH[4] = {'A', 'C', 'G', 'T'};

static std::string word_to_str(uint32_t w, int n) {
    std::string s(n, 'A');
    for (int i = 0; i < n; ++i) {
        s[i] = ALPH[(w >> (2 * (n - 1 - i))) & 3];
    }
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
        auto splitmix = [](uint64_t& x) {
            uint64_t z = (x += 0x9e3779b97f4a7c15ULL);
            z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
            z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
            return z ^ (z >> 31);
        };
        for (int i = 0; i < 4; ++i) s[i] = splitmix(seed);
    }
    inline uint64_t next() {
        const uint64_t result = s[0] + s[3];
        const uint64_t t = s[1] << 17;
        s[2] ^= s[0];
        s[3] ^= s[1];
        s[1] ^= s[2];
        s[0] ^= s[3];
        s[2] ^= t;
        s[3] = (s[3] << 45) | (s[3] >> 19);
        return result;
    }
    inline uint32_t next_u32(uint32_t bound) {
        return (uint32_t)(next() % bound);
    }
    inline double next_double() {
        return (next() >> 11) * (1.0 / 9007199254740992.0);
    }
};

struct Instance {
    int n = 0;
    int V = 0;        // number of reduced core words (excluding 4 mono words)
    int M = 0;        // number of active (n-2)-mers
    std::vector<uint32_t> word_code;     // [V]
    std::vector<uint16_t> ball_size;     // [V]
    std::vector<uint32_t> word_sub_off;  // [V+1]
    std::vector<uint32_t> word_sub_data;
    std::vector<uint32_t> sub_word_off;  // [M+1]
    std::vector<uint32_t> sub_word_data;
    std::vector<int32_t> code_to_vid;    // [4^n], -1 if excluded
    std::vector<uint32_t> mono_words;    // 4 monochromatic words
    // Words sorted by ball_size ascending for biased sampling
    std::vector<uint32_t> low_ball_words;
    std::vector<double> word_weight;     // optional heuristic cost per word (default ball_size)

    void build(int n_, bool do_subset_dom = true) {
        n = n_;
        uint32_t N = 1u << (2 * n);
        uint32_t S_total = 1u << (2 * (n - 2));

        mono_words.clear();
        std::vector<uint8_t> is_mono_sub(S_total, 0);
        for (uint32_t a = 0; a < 4; ++a) {
            uint32_t mw = 0, ms = 0;
            for (int i = 0; i < n; ++i) mw = (mw << 2) | a;
            for (int i = 0; i < n - 2; ++i) ms = (ms << 2) | a;
            mono_words.push_back(mw);
            is_mono_sub[ms] = 1;
        }

        // Precompute deletion pairs
        std::vector<std::pair<int, int>> pairs;
        for (int i = 0; i < n; ++i)
            for (int j = i + 1; j < n; ++j)
                pairs.push_back({i, j});
        const int num_pairs = (int)pairs.size();

        // First pass: keep only words that do NOT contain any monochromatic (n-2)-mer
        // Note: a word w contains a^(n-2) iff count(a in w) >= n - 2!
        std::vector<uint32_t> cand_words;
        cand_words.reserve(N);
        for (uint32_t w = 0; w < N; ++w) {
            int cnt[4] = {0, 0, 0, 0};
            uint32_t tmp = w;
            for (int i = 0; i < n; ++i) {
                cnt[tmp & 3]++;
                tmp >>= 2;
            }
            if (cnt[0] >= n - 2 || cnt[1] >= n - 2 || cnt[2] >= n - 2 || cnt[3] >= n - 2)
                continue;
            cand_words.push_back(w);
        }

        const uint32_t C0 = (uint32_t)cand_words.size();
        // Generate balls for cand_words
        std::vector<uint32_t> tmp_off(C0 + 1, 0);
        std::vector<uint32_t> tmp_data;
        tmp_data.reserve((size_t)C0 * std::min(num_pairs, 32));

        uint32_t buf[64];
        for (uint32_t idx = 0; idx < C0; ++idx) {
            uint32_t w = cand_words[idx];
            int d[16];
            for (int k = 0; k < n; ++k) d[k] = (w >> (2 * (n - 1 - k))) & 3;
            int m = 0;
            for (int p = 0; p < num_pairs; ++p) {
                int i = pairs[p].first, j = pairs[p].second;
                uint32_t val = 0;
                for (int k = 0; k < n; ++k) {
                    if (k != i && k != j) val = (val << 2) | (uint32_t)d[k];
                }
                buf[m++] = val;
            }
            std::sort(buf, buf + m);
            m = (int)(std::unique(buf, buf + m) - buf);
            tmp_off[idx] = (uint32_t)tmp_data.size();
            for (int k = 0; k < m; ++k) tmp_data.push_back(buf[k]);
        }
        tmp_off[C0] = (uint32_t)tmp_data.size();

        std::vector<uint8_t> dominated(C0, 0);
        if (do_subset_dom) {
            // Build temporary inverted index for subset dominance
            std::vector<uint32_t> scnt(S_total, 0);
            for (uint32_t s : tmp_data) scnt[s]++;
            std::vector<uint32_t> soff(S_total + 1, 0);
            for (uint32_t s = 0; s < S_total; ++s) soff[s + 1] = soff[s] + scnt[s];
            std::vector<uint32_t> sdata(tmp_data.size());
            std::vector<uint32_t> cur = soff;
            for (uint32_t idx = 0; idx < C0; ++idx) {
                for (uint32_t p = tmp_off[idx]; p < tmp_off[idx + 1]; ++p) {
                    sdata[cur[tmp_data[p]]++] = idx;
                }
            }
            // Sort indices by ball size ascending
            std::vector<uint32_t> order(C0);
            std::iota(order.begin(), order.end(), 0);
            std::sort(order.begin(), order.end(), [&](uint32_t a, uint32_t b) {
                return (tmp_off[a + 1] - tmp_off[a]) < (tmp_off[b + 1] - tmp_off[b]);
            });
            // Only words with relatively small ball sizes can dominate others (actually check all up to max-1)
            // Fast intersection using epoch counter
            std::vector<uint32_t> hit_epoch(C0, 0);
            std::vector<uint16_t> hit_cnt(C0, 0);
            uint32_t epoch = 0;
            std::vector<uint32_t> touched;
            touched.reserve(1024);

            for (uint32_t u : order) {
                if (dominated[u]) continue;
                uint32_t b_start = tmp_off[u], b_end = tmp_off[u + 1];
                uint32_t bsz = b_end - b_start;
                if (bsz >= (uint32_t)num_pairs) continue;
                // Find subsequence in B(u) with fewest words
                uint32_t best_s = tmp_data[b_start];
                uint32_t best_len = soff[best_s + 1] - soff[best_s];
                for (uint32_t p = b_start + 1; p < b_end; ++p) {
                    uint32_t s = tmp_data[p];
                    uint32_t len = soff[s + 1] - soff[s];
                    if (len < best_len) {
                        best_len = len;
                        best_s = s;
                    }
                }
                if (best_len <= 1) continue;
                ++epoch;
                touched.clear();
                for (uint32_t q = soff[best_s]; q < soff[best_s + 1]; ++q) {
                    uint32_t v = sdata[q];
                    if (v != u && !dominated[v] && (tmp_off[v + 1] - tmp_off[v]) > bsz) {
                        hit_epoch[v] = epoch;
                        hit_cnt[v] = 1;
                        touched.push_back(v);
                    }
                }
                if (touched.empty()) continue;
                uint16_t needed = (uint16_t)bsz;
                for (uint32_t p = b_start; p < b_end; ++p) {
                    uint32_t s = tmp_data[p];
                    if (s == best_s) continue;
                    uint32_t alive = 0;
                    // If touched is tiny, binary search sdata[soff[s]..soff[s+1]]!
                    uint32_t sl = soff[s], sr = soff[s + 1];
                    if (touched.size() * 8 < (sr - sl)) {
                        for (uint32_t v : touched) {
                            if (hit_epoch[v] == epoch) {
                                if (std::binary_search(sdata.begin() + sl, sdata.begin() + sr, v)) {
                                    hit_cnt[v]++;
                                    alive++;
                                } else {
                                    hit_epoch[v] = 0;
                                }
                            }
                        }
                    } else {
                        for (uint32_t q = sl; q < sr; ++q) {
                            uint32_t v = sdata[q];
                            if (hit_epoch[v] == epoch) {
                                hit_cnt[v]++;
                                alive++;
                            }
                        }
                    }
                    if (alive == 0) break;
                }
                for (uint32_t v : touched) {
                    if (hit_epoch[v] == epoch && hit_cnt[v] == needed) {
                        dominated[v] = 1;
                    }
                }
            }
        }

        // Remap active subsequences and build final CSR
        std::vector<int32_t> sub_remap(S_total, -1);
        M = 0;
        word_code.clear();
        ball_size.clear();
        word_sub_off.clear();
        word_sub_data.clear();
        code_to_vid.assign(N, -1);

        for (uint32_t idx = 0; idx < C0; ++idx) {
            if (dominated[idx]) continue;
            uint32_t vid = (uint32_t)word_code.size();
            word_code.push_back(cand_words[idx]);
            code_to_vid[cand_words[idx]] = (int32_t)vid;
            uint32_t b_start = tmp_off[idx], b_end = tmp_off[idx + 1];
            ball_size.push_back((uint16_t)(b_end - b_start));
            word_sub_off.push_back((uint32_t)word_sub_data.size());
            for (uint32_t p = b_start; p < b_end; ++p) {
                uint32_t s = tmp_data[p];
                if (sub_remap[s] < 0) sub_remap[s] = M++;
                word_sub_data.push_back((uint32_t)sub_remap[s]);
            }
        }
        V = (int)word_code.size();
        word_sub_off.push_back((uint32_t)word_sub_data.size());

        std::vector<uint32_t> scnt(M, 0);
        for (uint32_t s : word_sub_data) scnt[s]++;
        sub_word_off.assign(M + 1, 0);
        for (int s = 0; s < M; ++s) sub_word_off[s + 1] = sub_word_off[s] + scnt[s];
        sub_word_data.resize(word_sub_data.size());
        std::vector<uint32_t> cur = sub_word_off;
        for (int v = 0; v < V; ++v) {
            for (uint32_t p = word_sub_off[v]; p < word_sub_off[v + 1]; ++p) {
                sub_word_data[cur[word_sub_data[p]]++] = (uint32_t)v;
            }
        }

        word_weight.resize(V);
        for (int v = 0; v < V; ++v) word_weight[v] = (double)ball_size[v];

        // Build low_ball_words (sorted by ball_size)
        low_ball_words.resize(V);
        std::iota(low_ball_words.begin(), low_ball_words.end(), 0);
        std::sort(low_ball_words.begin(), low_ball_words.end(), [&](uint32_t a, uint32_t b) {
            return ball_size[a] < ball_size[b];
        });
    }
};

// Exact / bounded Branch-and-Bound Maximum Independent Set on a small candidate set (K <= 256)
// Tie-breaks maximum cardinality by MINIMUM total weight (ball_size)!
struct SmallMISSolver {
    static constexpr int MAXK = 256;
    static constexpr int WORDS = 4; // 4 * 64 = 256

    struct Bits {
        uint64_t w[WORDS];
        inline void clear() { w[0] = w[1] = w[2] = w[3] = 0; }
        inline void set(int i) { w[i >> 6] |= (1ULL << (i & 63)); }
        inline void reset(int i) { w[i >> 6] &= ~(1ULL << (i & 63)); }
        inline bool test(int i) const { return (w[i >> 6] >> (i & 63)) & 1ULL; }
        inline bool empty() const { return (w[0] | w[1] | w[2] | w[3]) == 0; }
        inline int count() const {
            return __builtin_popcountll(w[0]) + __builtin_popcountll(w[1]) +
                   __builtin_popcountll(w[2]) + __builtin_popcountll(w[3]);
        }
        inline int first() const {
            if (w[0]) return __builtin_ctzll(w[0]);
            if (w[1]) return 64 + __builtin_ctzll(w[1]);
            if (w[2]) return 128 + __builtin_ctzll(w[2]);
            if (w[3]) return 192 + __builtin_ctzll(w[3]);
            return -1;
        }
        inline Bits operator&(const Bits& o) const {
            Bits r;
            r.w[0] = w[0] & o.w[0];
            r.w[1] = w[1] & o.w[1];
            r.w[2] = w[2] & o.w[2];
            r.w[3] = w[3] & o.w[3];
            return r;
        }
        inline Bits operator~() const {
            Bits r;
            r.w[0] = ~w[0];
            r.w[1] = ~w[1];
            r.w[2] = ~w[2];
            r.w[3] = ~w[3];
            return r;
        }
    };

    int K = 0;
    Bits non_adj[MAXK]; // complement adjacency (1 where u and v do NOT collide, excluding self)
    int wt[MAXK];       // integer weight to minimize on tie (ball_size * 16 + tiny jitter)
    int best_sz = 0;
    int best_wt = 1e9;
    std::vector<int> best_set;
    std::vector<int> cur_set;
    int node_budget = 0;
    int nodes = 0;

    // Greedy sequential coloring of P in the CONFLICT graph = clique cover of complement = valid upper bound on IS size!
    // Vertices in the same color class form a CLIQUE in the conflict graph (mutually colliding) -> at most 1 per class!
    void dfs(Bits P, int cur_sz, int cur_wt) {
        if (nodes >= node_budget) return;
        if (P.empty()) {
            if (cur_sz > best_sz || (cur_sz == best_sz && cur_wt < best_wt)) {
                best_sz = cur_sz;
                best_wt = cur_wt;
                best_set = cur_set;
            }
            return;
        }
        int pcnt = P.count();
        if (cur_sz + pcnt < best_sz) return;

        // Build greedy clique cover of conflict graph on P (i.e., independent sets of non_adj!)
        // Wait: in complement graph non_adj, two vertices are adjacent iff they do NOT collide.
        // A clique in conflict graph = independent set in non_adj!
        // Standard Tomita MaxClique on complement (non_adj): color classes are independent sets of non_adj = cliques in conflict graph!
        int order[MAXK];
        int color[MAXK];
        int n_ord = 0;
        int col = 0;
        Bits rem = P;
        while (!rem.empty()) {
            ++col;
            Bits q = rem;
            while (!q.empty()) {
                int v = q.first();
                q.reset(v);
                rem.reset(v);
                order[n_ord] = v;
                color[n_ord] = col;
                ++n_ord;
                // Remove all vertices in q that do NOT collide with v (i.e., non_adj[v])
                // so remaining vertices in q ALL collide with v (forming a conflict clique!)
                q.w[0] &= ~non_adj[v].w[0];
                q.w[1] &= ~non_adj[v].w[1];
                q.w[2] &= ~non_adj[v].w[2];
                q.w[3] &= ~non_adj[v].w[3];
            }
        }

        // Branch from highest color down
        for (int idx = n_ord - 1; idx >= 0; --idx) {
            if (cur_sz + color[idx] < best_sz) return;
            // Even if cur_sz + color[idx] == best_sz, we might improve best_wt!
            int v = order[idx];
            P.reset(v);
            Bits nextP = P & non_adj[v];
            cur_set.push_back(v);
            ++nodes;
            dfs(nextP, cur_sz + 1, cur_wt + wt[v]);
            cur_set.pop_back();
            if (nodes >= node_budget) return;
        }
    }

    // Solve MIS on candidate list `cands` (size <= MAXK) using instance's subsequence lists
    void solve(const Instance& inst, const std::vector<uint32_t>& cands,
               std::vector<uint32_t>& stamp, uint32_t& cur_stamp,
               int target_min_sz, int budget, Xoshiro256& rng, bool add_jitter) {
        K = (int)cands.size();
        best_sz = target_min_sz;
        best_wt = 1e9;
        best_set.clear();
        cur_set.clear();
        node_budget = budget;
        nodes = 0;

        if (K == 0) return;

        // Sort candidates by ball_size ascending (+ small jitter if requested)
        // Build conflict bitset via subsequence inverted buckets (Wait: K <= 256, even faster:
        // map each candidate's subsequences via stamp -> tiny adjacency!)
        // Actually, with stamp_head / linked list per subsequence, building non_adj takes O(sum |B_2(c)|)!
        // Let's use direct O(K * avg_|B_2|) using a small hash or flat head/next array?
        // Wait: M <= 65536! We can pass a reusable sub_bits or simply iterate over cands and mark!
        // Wait: even simpler, for K <= 256, store for each subseq seen a bitmask? No, M can be 65536.
        // Instead, use `stamp[s]` to store the index into a tiny local `sub_mask[num_used_subs]`!
        static thread_local std::vector<Bits> local_sub_mask;
        static thread_local std::vector<uint32_t> sub_to_local;
        if ((int)sub_to_local.size() < inst.M) sub_to_local.resize(inst.M, 0);
        int num_local = 0;
        ++cur_stamp;
        if (cur_stamp == 0) {
            std::fill(stamp.begin(), stamp.end(), 0);
            cur_stamp = 1;
        }

        // Initialize all non_adj to all-ones in [0..K-1]
        Bits all_mask;
        all_mask.clear();
        for (int i = 0; i < K; ++i) all_mask.set(i);

        for (int i = 0; i < K; ++i) {
            uint32_t v = cands[i];
            wt[i] = (int)inst.ball_size[v] * 16 + (add_jitter ? (int)rng.next_u32(15) : 0);
            for (uint32_t p = inst.word_sub_off[v]; p < inst.word_sub_off[v + 1]; ++p) {
                uint32_t s = inst.word_sub_data[p];
                if (stamp[s] != cur_stamp) {
                    stamp[s] = cur_stamp;
                    sub_to_local[s] = (uint32_t)num_local;
                    if (num_local >= (int)local_sub_mask.size()) local_sub_mask.resize(num_local + 256);
                    local_sub_mask[num_local].clear();
                    num_local++;
                }
                local_sub_mask[sub_to_local[s]].set(i);
            }
        }

        for (int i = 0; i < K; ++i) {
            Bits conflict;
            conflict.clear();
            uint32_t v = cands[i];
            for (uint32_t p = inst.word_sub_off[v]; p < inst.word_sub_off[v + 1]; ++p) {
                const Bits& m = local_sub_mask[sub_to_local[inst.word_sub_data[p]]];
                conflict.w[0] |= m.w[0];
                conflict.w[1] |= m.w[1];
                conflict.w[2] |= m.w[2];
                conflict.w[3] |= m.w[3];
            }
            non_adj[i].w[0] = all_mask.w[0] & ~conflict.w[0];
            non_adj[i].w[1] = all_mask.w[1] & ~conflict.w[1];
            non_adj[i].w[2] = all_mask.w[2] & ~conflict.w[2];
            non_adj[i].w[3] = all_mask.w[3] & ~conflict.w[3];
        }

        dfs(all_mask, 0, 0);
    }
};

struct SolverState {
    const Instance& inst;
    std::vector<uint8_t> in_code;
    std::vector<uint32_t> code_list;
    std::vector<int32_t> code_pos;

    std::vector<uint16_t> sub_conflicts;
    std::vector<uint32_t> free_list;
    std::vector<int32_t> free_pos;

    std::vector<int32_t> sub_owner; // which vid in code covers s, or -1
    int64_t total_area = 0;

    std::vector<uint32_t> stamp;
    uint32_t cur_stamp = 0;
    SmallMISSolver small_mis;

    explicit SolverState(const Instance& inst_) : inst(inst_) {
        in_code.assign(inst.V, 0);
        code_pos.assign(inst.V, -1);
        sub_conflicts.assign(inst.V, 0);
        free_list.resize(inst.V);
        free_pos.resize(inst.V);
        for (int v = 0; v < inst.V; ++v) {
            free_list[v] = (uint32_t)v;
            free_pos[v] = v;
        }
        sub_owner.assign(inst.M, -1);
        stamp.assign(inst.M, 0);
        total_area = 0;
    }

    inline void free_add(uint32_t v) {
        if (free_pos[v] < 0) {
            free_pos[v] = (int32_t)free_list.size();
            free_list.push_back(v);
        }
    }
    inline void free_rem(uint32_t v) {
        int32_t p = free_pos[v];
        if (p >= 0) {
            uint32_t last = free_list.back();
            free_list[p] = last;
            free_pos[last] = p;
            free_list.pop_back();
            free_pos[v] = -1;
        }
    }

    void reset() {
        while (!code_list.empty()) rem_word(code_list.back());
    }

    void add_word(uint32_t v) {
        // Precondition: !in_code[v] && sub_conflicts[v] == 0
        in_code[v] = 1;
        code_pos[v] = (int32_t)code_list.size();
        code_list.push_back(v);
        free_rem(v);
        total_area += inst.ball_size[v];

        const uint32_t ps = inst.word_sub_off[v], pe = inst.word_sub_off[v + 1];
        for (uint32_t p = ps; p < pe; ++p) {
            uint32_t s = inst.word_sub_data[p];
            sub_owner[s] = (int32_t)v;
            const uint32_t ws = inst.sub_word_off[s], we = inst.sub_word_off[s + 1];
            for (uint32_t q = ws; q < we; ++q) {
                uint32_t w = inst.sub_word_data[q];
                if (sub_conflicts[w] == 0 && !in_code[w]) {
                    free_rem(w);
                }
                sub_conflicts[w]++;
            }
        }
    }

    void rem_word(uint32_t v) {
        // Precondition: in_code[v] == 1
        in_code[v] = 0;
        int32_t cp = code_pos[v];
        uint32_t last = code_list.back();
        code_list[cp] = last;
        code_pos[last] = cp;
        code_list.pop_back();
        code_pos[v] = -1;
        total_area -= inst.ball_size[v];

        const uint32_t ps = inst.word_sub_off[v], pe = inst.word_sub_off[v + 1];
        for (uint32_t p = ps; p < pe; ++p) {
            uint32_t s = inst.word_sub_data[p];
            sub_owner[s] = -1;
            const uint32_t ws = inst.sub_word_off[s], we = inst.sub_word_off[s + 1];
            for (uint32_t q = ws; q < we; ++q) {
                uint32_t w = inst.sub_word_data[q];
                sub_conflicts[w]--;
                if (sub_conflicts[w] == 0 && !in_code[w]) {
                    free_add(w);
                }
            }
        }
        // Note: sub_conflicts[v] was incremented once per s in B(v) when added, and just decremented back to 0!
        // And v was added to free_list when its last subseq decremented sub_conflicts[v] to 0!
    }

    // Collect distinct blockers in C of word w
    void get_blockers(uint32_t w, std::vector<uint32_t>& out) {
        out.clear();
        const uint32_t ps = inst.word_sub_off[w], pe = inst.word_sub_off[w + 1];
        for (uint32_t p = ps; p < pe; ++p) {
            int32_t own = sub_owner[inst.word_sub_data[p]];
            if (own >= 0) {
                uint32_t u = (uint32_t)own;
                bool dup = false;
                for (uint32_t x : out) {
                    if (x == u) { dup = true; break; }
                }
                if (!dup) out.push_back(u);
            }
        }
    }

    // Fast randomized ball-size-biased greedy fill of all currently free words
    void greedy_fill(Xoshiro256& rng, int rcl_k = 3) {
        while (!free_list.empty()) {
            size_t fl = free_list.size();
            if (fl <= 64) {
                // Exact small MIS when free list is small!
                std::vector<uint32_t> cands = free_list;
                small_mis.solve(inst, cands, stamp, cur_stamp, 0, 2000, rng, true);
                for (int idx : small_mis.best_set) add_word(cands[idx]);
                break;
            }
            // Pick best among min(fl, 16) random samples (or scan if fl <= 400)
            uint32_t best_v = free_list[0];
            if (fl <= 320) {
                // Find smallest ball_size + small random tie-break
                uint32_t top[8];
                int top_bs[8];
                int nt = 0;
                int lim = std::min(rcl_k, 8);
                for (uint32_t v : free_list) {
                    int bs = inst.ball_size[v];
                    if (nt < lim) {
                        top[nt] = v;
                        top_bs[nt] = bs;
                        nt++;
                    } else {
                        int worst = 0;
                        for (int i = 1; i < nt; ++i)
                            if (top_bs[i] > top_bs[worst]) worst = i;
                        if (bs < top_bs[worst]) {
                            top[worst] = v;
                            top_bs[worst] = bs;
                        }
                    }
                }
                best_v = top[rng.next_u32(nt)];
            } else {
                // Tournament selection over 24 random free words
                best_v = free_list[rng.next_u32((uint32_t)fl)];
                int best_bs = inst.ball_size[best_v];
                int samples = 24;
                for (int i = 1; i < samples; ++i) {
                    uint32_t v = free_list[rng.next_u32((uint32_t)fl)];
                    int bs = inst.ball_size[v];
                    if (bs < best_bs || (bs == best_bs && rng.next_u32(2) == 0)) {
                        best_bs = bs;
                        best_v = v;
                    }
                }
            }
            add_word(best_v);
        }
    }

    // Full (1,2)-swap + ball-area-reducing (1,1)-swap sweep!
    // Returns true if size increased.
    bool sweep_12(Xoshiro256& rng, bool allow_equal_area_plateau = false, int max_passes = 20) {
        bool improved_size = false;
        std::vector<uint32_t> order;
        std::vector<uint32_t> cands;
        for (int pass = 0; pass < max_passes; ++pass) {
            bool any_change = false;
            order = code_list;
            // Shuffle order
            for (size_t i = order.size(); i > 1; --i) {
                std::swap(order[i - 1], order[rng.next_u32((uint32_t)i)]);
            }
            for (uint32_t u : order) {
                if (!in_code[u]) continue;
                int old_bs = inst.ball_size[u];
                rem_word(u);
                size_t fl = free_list.size();
                if (fl <= 1) {
                    add_word(u);
                    continue;
                }
                if (fl <= 256) {
                    cands = free_list;
                    small_mis.solve(inst, cands, stamp, cur_stamp, 1, 1500, rng, allow_equal_area_plateau);
                    int bsz = small_mis.best_sz;
                    if (bsz >= 2) {
                        for (int idx : small_mis.best_set) add_word(cands[idx]);
                        greedy_fill(rng, 2);
                        improved_size = true;
                        any_change = true;
                    } else if (bsz == 1) {
                        uint32_t best_v = cands[small_mis.best_set[0]];
                        int new_bs = inst.ball_size[best_v];
                        if (new_bs < old_bs || (allow_equal_area_plateau && new_bs == old_bs && best_v != u && rng.next_u32(3) == 0)) {
                            add_word(best_v);
                            if (new_bs < old_bs) any_change = true;
                        } else {
                            add_word(u);
                        }
                    } else {
                        add_word(u);
                    }
                } else {
                    // Large free list (>256): sort/select top 256 smallest ball_size candidates + u
                    cands = free_list;
                    std::nth_element(cands.begin(), cands.begin() + 255, cands.end(), [&](uint32_t a, uint32_t b) {
                        return inst.ball_size[a] < inst.ball_size[b];
                    });
                    cands.resize(256);
                    small_mis.solve(inst, cands, stamp, cur_stamp, 1, 1500, rng, allow_equal_area_plateau);
                    if (small_mis.best_sz >= 2) {
                        for (int idx : small_mis.best_set) add_word(cands[idx]);
                        greedy_fill(rng, 2);
                        improved_size = true;
                        any_change = true;
                    } else {
                        uint32_t best_v = (small_mis.best_sz == 1) ? cands[small_mis.best_set[0]] : u;
                        if (inst.ball_size[best_v] < old_bs) {
                            add_word(best_v);
                            any_change = true;
                        } else {
                            add_word(u);
                        }
                    }
                }
            }
            if (!any_change) break;
        }
        return improved_size;
    }

    // Correlated k-destroy & exact-MIS repair!
    // Selects k interacting codewords in C (connected via common blocked low-ball words),
    // removes them, solves MIS on newly free words, accepts if size > k OR (size == k && area improves or SA accepts).
    bool correlated_lns_step(Xoshiro256& rng, int k, double area_temp, int mis_budget) {
        if ((int)code_list.size() < k) return false;
        std::vector<uint32_t> removed;
        removed.reserve(k);

        // Method: pick a seed non-codeword w with small ball_size and 2..k blockers, OR a fat codeword u0
        std::vector<uint32_t> blk;
        int mode = (int)rng.next_u32(3);
        if (mode == 0) {
            // Find a low-ball-size word w not in C with small blocker count (2..min(k,4))
            uint32_t pool_sz = std::min((uint32_t)inst.V, (uint32_t)std::max(512, inst.V / 2));
            for (int tries = 0; tries < 24; ++tries) {
                uint32_t w = inst.low_ball_words[rng.next_u32(pool_sz)];
                if (in_code[w]) continue;
                get_blockers(w, blk);
                if ((int)blk.size() >= 2 && (int)blk.size() <= k) {
                    for (uint32_t u : blk) removed.push_back(u);
                    break;
                }
            }
        }
        if (removed.empty()) {
            // Pick a seed codeword (biased toward larger ball_size half the time)
            uint32_t u0 = code_list[rng.next_u32((uint32_t)code_list.size())];
            if (mode == 1) {
                for (int t = 0; t < 4; ++t) {
                    uint32_t cand = code_list[rng.next_u32((uint32_t)code_list.size())];
                    if (inst.ball_size[cand] > inst.ball_size[u0]) u0 = cand;
                }
            }
            removed.push_back(u0);
        }

        // Expand `removed` to size k along 2-hop conflict neighbors!
        while ((int)removed.size() < k) {
            uint32_t anchor = removed[rng.next_u32((uint32_t)removed.size())];
            // Pick a random subsequence of anchor, then a random word w containing it, then a blocker of w!
            uint32_t ps = inst.word_sub_off[anchor], pe = inst.word_sub_off[anchor + 1];
            uint32_t next_u = UINT32_MAX;
            for (int tries = 0; tries < 16; ++tries) {
                uint32_t s = inst.word_sub_data[ps + rng.next_u32(pe - ps)];
                uint32_t ws = inst.sub_word_off[s], we = inst.sub_word_off[s + 1];
                uint32_t w = inst.sub_word_data[ws + rng.next_u32(we - ws)];
                if (in_code[w]) continue;
                get_blockers(w, blk);
                // Shuffle or pick a blocker not yet in removed
                for (uint32_t b : blk) {
                    bool already = false;
                    for (uint32_t r : removed) if (r == b) { already = true; break; }
                    if (!already) {
                        next_u = b;
                        break;
                    }
                }
                if (next_u != UINT32_MAX) break;
            }
            if (next_u == UINT32_MAX) {
                // Fallback: random codeword not in removed
                for (int tries = 0; tries < 20; ++tries) {
                    uint32_t u = code_list[rng.next_u32((uint32_t)code_list.size())];
                    bool already = false;
                    for (uint32_t r : removed) if (r == u) { already = true; break; }
                    if (!already) { next_u = u; break; }
                }
            }
            if (next_u == UINT32_MAX) break;
            removed.push_back(next_u);
        }

        int actual_k = (int)removed.size();
        int64_t old_area = 0;
        for (uint32_t u : removed) {
            old_area += inst.ball_size[u];
            rem_word(u);
        }

        size_t fl = free_list.size();
        bool improved_size = false;
        if (fl <= 256) {
            std::vector<uint32_t> cands = free_list;
            // Sort by ball_size ascending so exact BnB finds low-area solutions first
            std::sort(cands.begin(), cands.end(), [&](uint32_t a, uint32_t b) {
                return inst.ball_size[a] < inst.ball_size[b];
            });
            small_mis.solve(inst, cands, stamp, cur_stamp, actual_k, mis_budget, rng, area_temp > 0.0);
            int bsz = small_mis.best_sz;
            if (bsz > actual_k) {
                for (int idx : small_mis.best_set) add_word(cands[idx]);
                greedy_fill(rng, 2);
                improved_size = true;
            } else if (bsz == actual_k && !small_mis.best_set.empty()) {
                int64_t new_area = 0;
                for (int idx : small_mis.best_set) new_area += inst.ball_size[cands[idx]];
                bool accept = (new_area < old_area) ||
                              (new_area == old_area && area_temp > 0.0) ||
                              (area_temp > 1e-6 && rng.next_double() < std::exp(-(double)(new_area - old_area) / area_temp));
                if (accept) {
                    for (int idx : small_mis.best_set) add_word(cands[idx]);
                    greedy_fill(rng, 2);
                } else {
                    for (uint32_t u : removed) add_word(u);
                }
            } else {
                for (uint32_t u : removed) add_word(u);
            }
        } else {
            // Take top 256 smallest ball_size candidates from free_list
            std::vector<uint32_t> cands = free_list;
            std::nth_element(cands.begin(), cands.begin() + 255, cands.end(), [&](uint32_t a, uint32_t b) {
                return inst.ball_size[a] < inst.ball_size[b];
            });
            cands.resize(256);
            std::sort(cands.begin(), cands.end(), [&](uint32_t a, uint32_t b) {
                return inst.ball_size[a] < inst.ball_size[b];
            });
            small_mis.solve(inst, cands, stamp, cur_stamp, actual_k, mis_budget, rng, area_temp > 0.0);
            if (small_mis.best_sz > actual_k) {
                for (int idx : small_mis.best_set) add_word(cands[idx]);
                greedy_fill(rng, 2);
                improved_size = true;
            } else if (small_mis.best_sz == actual_k && !small_mis.best_set.empty()) {
                int64_t new_area = 0;
                for (int idx : small_mis.best_set) new_area += inst.ball_size[cands[idx]];
                bool accept = (new_area < old_area) ||
                              (area_temp > 1e-6 && rng.next_double() < std::exp(-(double)(new_area - old_area) / area_temp));
                if (accept) {
                    for (int idx : small_mis.best_set) add_word(cands[idx]);
                    greedy_fill(rng, 2);
                } else {
                    for (uint32_t u : removed) add_word(u);
                }
            } else {
                for (uint32_t u : removed) add_word(u);
            }
        }
        return improved_size;
    }

    // Forced-insertion perturbation (ARW-ILS kick): force-insert `num_kicks` non-codewords
    void force_kick(Xoshiro256& rng, int num_kicks) {
        std::vector<uint32_t> blk;
        uint32_t pool_sz = std::min((uint32_t)inst.V, (uint32_t)std::max(256, (inst.V * 2) / 3));
        for (int k = 0; k < num_kicks; ++k) {
            uint32_t best_w = UINT32_MAX;
            int best_score = 1e9;
            for (int tries = 0; tries < 16; ++tries) {
                uint32_t w = inst.low_ball_words[rng.next_u32(pool_sz)];
                if (in_code[w]) continue;
                get_blockers(w, blk);
                int sc = (int)blk.size() * 10 + (int)inst.ball_size[w];
                if (sc < best_score) {
                    best_score = sc;
                    best_w = w;
                }
            }
            if (best_w == UINT32_MAX) continue;
            get_blockers(best_w, blk);
            for (uint32_t u : blk) rem_word(u);
            add_word(best_w);
        }
        greedy_fill(rng, 3);
    }

    bool load_words(const std::vector<uint32_t>& words) {
        reset();
        for (uint32_t code : words) {
            int32_t vid = inst.code_to_vid[code];
            if (vid < 0) continue; // mono or dominated
            if (!in_code[vid] && sub_conflicts[vid] == 0) {
                add_word((uint32_t)vid);
            }
        }
        return true;
    }
};

static std::vector<uint32_t> load_seed_json(const std::string& path, int n) {
    std::vector<uint32_t> res;
    std::ifstream in(path);
    if (!in) return res;
    std::stringstream ss;
    ss << in.rdbuf();
    std::string text = ss.str();
    // Simple extraction of length-n ACGT strings inside quotes
    for (size_t i = 0; i < text.size(); ++i) {
        if (text[i] == '"') {
            size_t j = i + 1;
            while (j < text.size() && text[j] != '"') ++j;
            if ((int)(j - i - 1) == n) {
                std::string tok = text.substr(i + 1, n);
                bool ok = true;
                for (char c : tok) {
                    if (c != 'A' && c != 'C' && c != 'G' && c != 'T' &&
                        c != '0' && c != '1' && c != '2' && c != '3') {
                        ok = false; break;
                    }
                }
                if (ok) res.push_back(str_to_word(tok));
            }
            i = j;
        }
    }
    return res;
}

static void write_code_json(const std::string& path, const Instance& inst, const std::vector<uint32_t>& core_vids) {
    std::vector<std::string> all;
    all.reserve(core_vids.size() + 4);
    for (uint32_t mw : inst.mono_words) all.push_back(word_to_str(mw, inst.n));
    for (uint32_t v : core_vids) all.push_back(word_to_str(inst.word_code[v], inst.n));
    std::sort(all.begin(), all.end());

    std::ofstream out(path);
    out << "{\n";
    out << "  \"n\": " << inst.n << ",\n";
    out << "  \"t\": 2,\n";
    out << "  \"codewords\": [\n";
    for (size_t i = 0; i < all.size(); ++i) {
        out << "    \"" << all[i] << "\"" << (i + 1 < all.size() ? "," : "") << "\n";
    }
    out << "  ]\n";
    out << "}\n";
}

int main(int argc, char** argv) {
    int n = 7;
    int threads = 6;
    double seconds = 30.0;
    uint64_t base_seed = 42;
    std::string seed_path = "";
    std::string out_path = "";
    bool do_dom = true;
    int target_stop = 0; // stop early if >= target_stop (total size incl 4 mono)

    for (int i = 1; i < argc; ++i) {
        std::string a = argv[i];
        if (a == "--n" && i + 1 < argc) n = std::stoi(argv[++i]);
        else if (a == "--threads" && i + 1 < argc) threads = std::stoi(argv[++i]);
        else if (a == "--seconds" && i + 1 < argc) seconds = std::stod(argv[++i]);
        else if (a == "--seed" && i + 1 < argc) base_seed = std::stoull(argv[++i]);
        else if (a == "--init" && i + 1 < argc) seed_path = argv[++i];
        else if (a == "--out" && i + 1 < argc) out_path = argv[++i];
        else if (a == "--no-dom") do_dom = false;
        else if (a == "--target" && i + 1 < argc) target_stop = std::stoi(argv[++i]);
    }
    if (threads > 6) threads = 6; // Enforce <= 6 thread hygiene
    if (threads < 1) threads = 1;

    auto t0 = std::chrono::steady_clock::now();
    Instance inst;
    inst.build(n, do_dom);
    auto t1 = std::chrono::steady_clock::now();
    double build_s = std::chrono::duration<double>(t1 - t0).count();
    std::cout << "[build] n=" << n << " core_V=" << inst.V << " (+4 mono) active_subseqs=" << inst.M
              << " edges=" << inst.word_sub_data.size() << " time=" << std::fixed << std::setprecision(2)
              << build_s << "s threads=" << threads << std::endl;

    std::vector<uint32_t> init_words;
    if (!seed_path.empty()) {
        init_words = load_seed_json(seed_path, n);
        std::cout << "[init] loaded " << init_words.size() << " words from " << seed_path << std::endl;
    }

    std::mutex best_mtx;
    std::vector<uint32_t> global_best;
    int64_t global_best_area = 1e18;
    std::atomic<int> global_best_sz{0};
    std::atomic<bool> stop_flag{false};

    auto start_search = std::chrono::steady_clock::now();

    auto report_candidate = [&](const std::vector<uint32_t>& sol, int64_t area, int tid) {
        int sz = (int)sol.size();
        if (sz < global_best_sz.load(std::memory_order_relaxed)) return;
        std::lock_guard<std::mutex> lk(best_mtx);
        if (sz > (int)global_best.size() || (sz == (int)global_best.size() && area < global_best_area)) {
            bool strictly_bigger = (sz > (int)global_best.size());
            global_best = sol;
            global_best_area = area;
            global_best_sz.store(sz, std::memory_order_relaxed);
            double elapsed = std::chrono::duration<double>(std::chrono::steady_clock::now() - start_search).count();
            if (strictly_bigger) {
                std::cout << "[NEW BEST] t=" << std::fixed << std::setprecision(2) << elapsed
                          << "s tid=" << tid << " |C|=" << (sz + 4) << " (core=" << sz
                          << ", area=" << area << "/" << inst.M << ")" << std::endl;
                if (!out_path.empty()) write_code_json(out_path, inst, global_best);
            }
            if (target_stop > 0 && sz + 4 >= target_stop) {
                stop_flag.store(true, std::memory_order_relaxed);
            }
        }
    };

    std::vector<std::thread> workers;
    for (int tid = 0; tid < threads; ++tid) {
        workers.emplace_back([&, tid]() {
            Xoshiro256 rng(base_seed + 1000003ULL * (tid + 1));
            SolverState st(inst);

            // Diverse strategy profile per thread:
            // tid 0, 1: seed-initialized (if available) + aggressive correlated LNS (k=2..6) + low temp
            // tid 2, 3: scratch + medium temp plateau LNS (k=2..7) + periodic sync to global best
            // tid 4, 5: ARW-ILS forced-kick + (1,2)-sweep + high-diversity LNS (k=2..5)
            bool use_init = (!init_words.empty() && (tid < (threads + 1) / 2 || tid == 0));
            if (use_init) {
                st.load_words(init_words);
                st.greedy_fill(rng, 2);
            } else {
                st.greedy_fill(rng, 2 + (tid % 4));
            }
            st.sweep_12(rng, false, 15);
            report_candidate(st.code_list, st.total_area, tid);

            std::vector<uint32_t> local_best = st.code_list;
            int64_t local_best_area = st.total_area;
            int stall = 0;
            uint64_t iter = 0;

            int max_k = (n <= 7) ? 7 : (n == 8 ? 6 : 5);
            int mis_budget = (n <= 7) ? 2500 : (n == 8 ? 1800 : 1200);

            while (!stop_flag.load(std::memory_order_relaxed)) {
                ++iter;
                if ((iter & 31) == 0) {
                    double elapsed = std::chrono::duration<double>(std::chrono::steady_clock::now() - start_search).count();
                    if (elapsed >= seconds) break;
                }

                // Choose k for correlated LNS
                int k = 2 + (int)rng.next_u32(max_k - 1);
                if (tid % 3 == 0 && rng.next_u32(2) == 0) k = 2 + (int)rng.next_u32(3); // heavier on k=2,3,4
                double temp = (tid % 3 == 0) ? 0.5 : ((tid % 3 == 1) ? 2.0 : 4.0);
                if (stall > 150) temp *= 2.5;

                bool imp = st.correlated_lns_step(rng, k, temp, mis_budget);
                if (imp) {
                    st.sweep_12(rng, false, 10);
                    stall = 0;
                } else {
                    stall++;
                }

                // Periodically run plateau 1-2 sweep
                if ((iter % 80) == 0) {
                    if (st.sweep_12(rng, true, 3)) stall = 0;
                }

                // Update local & global best
                int cur_sz = (int)st.code_list.size();
                if (cur_sz > (int)local_best.size() ||
                    (cur_sz == (int)local_best.size() && st.total_area < local_best_area)) {
                    local_best = st.code_list;
                    local_best_area = st.total_area;
                    report_candidate(st.code_list, st.total_area, tid);
                    stall = 0;
                }

                // Perturbation / restart when stalled
                int stall_lim = (n <= 7) ? 400 : (n == 8 ? 280 : 180);
                if (stall >= stall_lim) {
                    stall = 0;
                    int action = (int)rng.next_u32(10);
                    if (action < 4) {
                        // Sync to global best + small ARW forced-kick
                        std::vector<uint32_t> snap;
                        {
                            std::lock_guard<std::mutex> lk(best_mtx);
                            snap = global_best;
                        }
                        if (!snap.empty()) {
                            st.reset();
                            for (uint32_t v : snap) st.add_word(v);
                        }
                        int kicks = 1 + (int)rng.next_u32((n <= 7) ? 4 : 6);
                        st.force_kick(rng, kicks);
                        st.sweep_12(rng, false, 10);
                    } else if (action < 8) {
                        // Kick from current or local_best
                        if (rng.next_u32(2) == 0 && !local_best.empty()) {
                            st.reset();
                            for (uint32_t v : local_best) st.add_word(v);
                        }
                        int kicks = 2 + (int)rng.next_u32((n <= 7) ? 6 : 10);
                        st.force_kick(rng, kicks);
                        st.sweep_12(rng, false, 10);
                    } else {
                        // Fresh multi-start (or reload init seed with random kicks)
                        if (!init_words.empty() && rng.next_u32(2) == 0) {
                            st.load_words(init_words);
                            st.force_kick(rng, 2 + (int)rng.next_u32(5));
                        } else {
                            st.reset();
                            st.greedy_fill(rng, 2 + (int)rng.next_u32(5));
                        }
                        st.sweep_12(rng, false, 15);
                    }
                    if ((int)st.code_list.size() >= global_best_sz.load(std::memory_order_relaxed)) {
                        report_candidate(st.code_list, st.total_area, tid);
                    }
                }
            }
        });
    }

    for (auto& th : workers) th.join();

    double total_s = std::chrono::duration<double>(std::chrono::steady_clock::now() - start_search).count();
    std::cout << "[DONE] n=" << n << " best |C|=" << (global_best.size() + 4)
              << " (core=" << global_best.size() << ", area=" << global_best_area
              << "/" << inst.M << ") elapsed=" << std::fixed << std::setprecision(2)
              << total_s << "s" << std::endl;
    if (!out_path.empty() && !global_best.empty()) {
        write_code_json(out_path, inst, global_best);
    }
    return 0;
}
