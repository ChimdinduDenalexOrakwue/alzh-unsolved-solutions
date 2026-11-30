#!/usr/bin/env python3
"""
Unrestricted (ID) Exact HiGHS MILP-LNS on n=8 (starting from 162, area=2318),
n=7 (starting from lowest-area 64-word witness TWIST4 area=628 + D4_diag2 + C3),
and n=6 (sanity check for 29 from 28).
Drops k correlated/high-ball words, finds ALL unrestricted core words disjoint from
the kept codebook, and solves exact set-packing MILP with HiGHS to leap across multi-word barriers!
"""
import pathlib
import json, time, warnings
import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import csc_matrix

warnings.filterwarnings("ignore", category=RuntimeWarning)
ALPHA = "ACGT"
AMAP = {"A": 0, "C": 1, "G": 2, "T": 3}

def encode(s):
    v = 0
    for c in s: v = (v << 2) | AMAP[c]
    return v

def decode(w, n):
    return "".join(ALPHA[(w >> (2 * (n - 1 - k))) & 3] for k in range(n))

def build_core(n):
    t0 = time.time()
    N = 4 ** n
    M = 4 ** (n - 2)
    pairs = [(i, j) for i in range(n) for j in range(i + 1, n)]
    mono_subs = {sum(a << (2 * k) for k in range(n - 2)) for a in range(4)}
    words = []
    balls = []
    w2id = {}
    for w in range(N):
        c0 = c1 = c2 = c3 = 0
        tmp = w
        for _ in range(n):
            ch = tmp & 3; tmp >>= 2
            if ch == 0: c0 += 1
            elif ch == 1: c1 += 1
            elif ch == 2: c2 += 1
            else: c3 += 1
        if max(c0, c1, c2, c3) >= n - 2:
            continue
        d = [(w >> (2 * (n - 1 - k))) & 3 for k in range(n)]
        s = set()
        for i, j in pairs:
            v = 0
            for k in range(n):
                if k != i and k != j: v = (v << 2) | d[k]
            s.add(v)
        b = np.array(sorted(s), dtype=np.int32)
        w2id[w] = len(words)
        words.append(w)
        balls.append(b)
    V = len(words)
    rows = np.concatenate(balls)
    cols = np.repeat(np.arange(V, dtype=np.int32), [len(b) for b in balls])
    A = csc_matrix((np.ones(len(rows), dtype=np.float64), (rows, cols)), shape=(M, V))
    lens = np.array([len(b) for b in balls], dtype=np.float64)
    print(f"[UMLNS build] n={n} V={V} M={M} in {time.time()-t0:.2f}s", flush=True)
    return words, balls, lens, w2id, A, M

def run_umlns(n, init_path, out_path, rounds=50, target_cands=(350, 850), mip_tl=4.5, max_cands=900, seed=42, target_stop=99999):
    rng = np.random.default_rng(seed)
    words, balls, lens, w2id, A, M = build_core(n)
    with open(init_path) as f:
        data = json.load(f)
    mono = {sum(a << (2 * k) for k in range(n)) for a in range(4)}
    cur = sorted([w2id[encode(s)] for s in data["codewords"] if encode(s) not in mono])
    best = list(cur)
    best_sz = 4 + len(best)
    t0 = time.time()
    print(f"  [init] {init_path}: |C|={best_sz} (core={len(cur)}, area={sum(len(balls[i]) for i in cur)})", flush=True)

    for rd in range(1, rounds + 1):
        K = len(cur)
        mode = rd % 3
        if mode == 0:
            # Preferentially drop largest-ball words + jitter!
            sc = np.array([lens[i] + rng.uniform(-2.5, 2.5) for i in cur])
            ord_i = np.argsort(-sc)
        elif mode == 1:
            ord_i = rng.permutation(K)
        else:
            # Spatially localized drop around a random seed word (Hamming / common-letter cluster!)
            seed_w = words[cur[int(rng.integers(0, K))]]
            dists = []
            for idx_c in cur:
                x = words[idx_c] ^ seed_w
                hd = sum(1 for k in range(n) if ((x >> (2 * k)) & 3) != 0)
                dists.append(hd + rng.uniform(0.0, 1.8))
            ord_i = np.argsort(dists)

        # Dynamically grow k_drop until cands hits target_cands[0]..target_cands[1]!
        goal = int(rng.integers(target_cands[0], target_cands[1] + 1))
        lo, hi = max(6, K // 5), int(K * 0.72)
        best_kd = lo
        cands = np.array([], dtype=np.int32)
        for _ in range(7):
            mid = (lo + hi) // 2
            keep_try = [cur[i] for i in ord_i[mid:]]
            used = np.zeros(M, dtype=np.float64)
            for i in keep_try:
                used[balls[i]] = 1.0
            c_try = np.where((A.T @ used) < 0.5)[0]
            best_kd = mid
            cands = c_try
            if len(c_try) < goal:
                lo = mid + 1
            else:
                hi = mid - 1
            if lo > hi:
                break

        k_drop = best_kd
        drop = [cur[i] for i in ord_i[:k_drop]]
        keep = [cur[i] for i in ord_i[k_drop:]]
        if len(cands) <= k_drop:
            continue

        drop_set = set(drop)
        if len(cands) > max_cands:
            in_d = np.array([1.0 if int(c) in drop_set else 0.0 for c in cands])
            key = lens[cands] - 100.0 * in_d + rng.uniform(0.0, 2.5, size=len(cands))
            cands = cands[np.argsort(key)[:max_cands]]

        A_sub = A[:, cands]
        rnnz = np.diff(A_sub.tocsr().indptr)
        act = np.where(rnnz > 1)[0]
        A_sub = A_sub[act, :]

        # Maximize count; break ties toward NEW words (not in drop_set) and SMALLER ball size!
        in_d_mask = np.array([1.0 if int(c) in drop_set else 0.0 for c in cands])
        c_obj = -np.ones(len(cands), dtype=np.float64) + 5e-4 * in_d_mask + 1e-4 * lens[cands] - 2e-5 * rng.uniform(0.0, 1.0, size=len(cands))

        res = milp(
            c=c_obj,
            integrality=np.ones(len(cands)),
            bounds=Bounds(0, 1),
            constraints=LinearConstraint(A_sub, -np.inf, np.ones(len(act))),
            options={"time_limit": mip_tl, "mip_rel_gap": 0.0}
        )
        if res.x is None:
            continue
        sel = [int(cands[i]) for i in range(len(cands)) if res.x[i] > 0.5]
        new_cur = sorted(keep + sel)
        new_sz = 4 + len(new_cur)
        new_area = sum(len(balls[i]) for i in new_cur)

        if new_sz > best_sz:
            best_sz = new_sz
            best = list(new_cur)
            cur = list(new_cur)
            print(f"  *** [UMLNS NEW BEST!!] rd={rd:2d} t={time.time()-t0:5.1f}s n={n} |C|={best_sz} "
                  f"(area={new_area}, cands={len(cands)}, drop={k_drop}/{K}, st={res.status}) ***", flush=True)
            out_w = ["A"*n, "C"*n, "G"*n, "T"*n] + [decode(words[i], n) for i in best]
            with open(out_path, "w") as f:
                json.dump({"n": n, "q": 4, "t": 2, "size": best_sz, "codewords": sorted(out_w)}, f)
            if best_sz >= target_stop:
                break
        elif new_sz == best_sz:
            diff = len(set(new_cur) - set(cur))
            cur = list(new_cur)
            if rd % 6 == 0 or diff >= 8:
                print(f"  [rd {rd:2d} t={time.time()-t0:5.1f}s] lateral |C|={new_sz} area={new_area} (diff={diff}, drop={k_drop}/{K}, cands={len(cands)}, st={res.status})", flush=True)
    print(f"  [UMLNS DONE] n={n} best |C|={best_sz} in {time.time()-t0:.1f}s\n", flush=True)
    return best_sz

if __name__ == "__main__":
    D = str(pathlib.Path(__file__).resolve().parent)
    # 1. n=8 from 162 (area=2318)! Adaptive 40-65% destruction!
    run_umlns(8, f"{D}/fr_n8_ID_162plus.json", f"{D}/umlns_n8_best.json",
              rounds=35, target_cands=(280, 650), mip_tl=4.5, max_cands=750, seed=882)
    # 2. n=7 from lowest-area 64 (TWIST4 area=628!) and D4_diag2 (L1=8)
    run_umlns(7, f"{D}/tmp_n7_TWIST4_721.json", f"{D}/umlns_n7_best1.json",
              rounds=30, target_cands=(260, 600), mip_tl=4.0, max_cands=700, seed=773, target_stop=65)
    run_umlns(7, f"{D}/pls_n7_D4_diag2.json", f"{D}/umlns_n7_best2.json",
              rounds=25, target_cands=(260, 600), mip_tl=4.0, max_cands=700, seed=774, target_stop=65)
    # 3. n=6 sanity check (from 28 -> 29?)
    run_umlns(6, f"{D}/test_n6.json", f"{D}/umlns_n6_best.json",
              rounds=20, target_cands=(220, 500), mip_tl=3.0, max_cands=600, seed=662, target_stop=29)
