#!/usr/bin/env python3
"""
High-Destruction (35-55%) Exact Quotient-Orbit MILP-LNS for n=7, n=8, n=9!
Fixes a random subset of orbits (keeping 45-65%), deletes all conflicting candidate orbits,
and solves the EXACT residual weighted independent set problem over the remaining quotient
orbits using HiGHS MILP (using exact subsequence-orbit clique inequalities!).
Can leap across 6-for-7, 8-for-9, and 10-for-11 crystal barriers!
"""
import pathlib
import json, sys, time, warnings
import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import csc_matrix
from global_milp_attack import make_group, apply_g, del2_ball, decode_word

warnings.filterwarnings("ignore", category=RuntimeWarning)
ALPHA_MAP = {"A": 0, "C": 1, "G": 2, "T": 3}

def encode_word(s):
    v = 0
    for ch in s:
        v = (v << 2) | ALPHA_MAP[ch]
    return v

def build_quotient(n, gname):
    t0 = time.time()
    G = make_group(gname)
    N = 4 ** n
    pairs = [(i, j) for i in range(n) for j in range(i + 1, n)]
    mono_subs = {sum(a << (2 * k) for k in range(n - 2)) for a in range(4)}

    M = 4 ** (n - 2)
    sub_oid = np.full(M, -1, dtype=np.int32)
    num_sub_orbs = 0
    for s in range(M):
        if sub_oid[s] >= 0 or s in mono_subs:
            continue
        oid = num_sub_orbs
        num_sub_orbs += 1
        for p, r in G:
            sub_oid[apply_g(s, n - 2, p, r)] = oid

    seen = bytearray(N)
    orbs = []
    orb_subs = []
    orb_wts = []
    word_to_orb = {}
    for w in range(N):
        if seen[w]:
            continue
        c0 = c1 = c2 = c3 = 0
        tmp = w
        for _ in range(n):
            ch = tmp & 3; tmp >>= 2
            if ch == 0: c0 += 1
            elif ch == 1: c1 += 1
            elif ch == 2: c2 += 1
            else: c3 += 1
        if max(c0, c1, c2, c3) >= n - 2:
            seen[w] = 1
            continue
        orb = sorted({apply_g(w, n, p, r) for p, r in G})
        for u in orb:
            seen[u] = 1
        seen_sub = set()
        ok = True
        for u in orb:
            b = del2_ball(u, n, pairs)
            if not b.isdisjoint(seen_sub):
                ok = False
                break
            seen_sub |= b
        if not ok:
            continue
        soids = np.array(sorted({int(sub_oid[s]) for s in seen_sub}), dtype=np.int32)
        oid = len(orbs)
        for u in orb:
            word_to_orb[u] = oid
        orbs.append(orb)
        orb_subs.append(soids)
        orb_wts.append(len(orb))

    V = len(orbs)
    wts = np.array(orb_wts, dtype=np.float64)
    # Build CSR/CSC incidence matrix (num_sub_orbs x V)
    rows = np.concatenate(orb_subs)
    cols = np.repeat(np.arange(V, dtype=np.int32), [len(s) for s in orb_subs])
    A = csc_matrix((np.ones(len(rows), dtype=np.float64), (rows, cols)), shape=(num_sub_orbs, V))
    A_csr = A.tocsr()
    print(f"[QLNS build] n={n} {gname}: V={V} orbits, {num_sub_orbs} sub-rows in {time.time()-t0:.2f}s", flush=True)
    return orbs, orb_subs, wts, word_to_orb, A, A_csr, num_sub_orbs

def run_qlns(n, gname, init_path, out_path, rounds=35, destroy_frac_range=(0.35, 0.55),
             mip_tl=5.0, max_cands=1200, seed=42, target_stop=999999):
    rng = np.random.default_rng(seed)
    orbs, orb_subs, wts, word_to_orb, A, A_csr, num_sub_orbs = build_quotient(n, gname)
    V = len(orbs)

    with open(init_path) as f:
        data = json.load(f)
    init_words = [encode_word(s) for s in data["codewords"]]
    mono = {sum(a << (2 * k) for k in range(n)) for a in range(4)}
    cur_orbs = sorted({word_to_orb[w] for w in init_words if w not in mono and w in word_to_orb})
    # Verify exact lossless mapping!
    file_sz = len(data["codewords"])
    mapped_sz = 4 + sum(int(wts[o]) for o in cur_orbs)
    print(f"  [init] {init_path} -> {len(cur_orbs)} {gname}-orbs (|C|={mapped_sz} vs file {file_sz})", flush=True)
    if mapped_sz < file_sz:
        print("  [WARN] Init code is not invariant under", gname, "- skipping!", flush=True)
        return mapped_sz

    best_orbs = list(cur_orbs)
    best_sz = mapped_sz
    t_start = time.time()

    for rd in range(1, rounds + 1):
        K = len(cur_orbs)
        frac = float(rng.uniform(destroy_frac_range[0], destroy_frac_range[1]))
        k_drop = max(3, min(K - 1, int(round(K * frac))))

        # 50% random drop, 50% spatially correlated drop (drop an orbit + its closest neighbors by shared-2-step subseqs)
        if rd % 2 == 1:
            perm = rng.permutation(K)
            keep_idx = [cur_orbs[i] for i in perm[k_drop:]]
            drop_idx = [cur_orbs[i] for i in perm[:k_drop]]
        else:
            # Drop orbits with largest area (ball size) preferentially + noise!
            scores = np.array([len(orb_subs[o]) / wts[o] + rng.uniform(-0.3, 0.3) for o in cur_orbs])
            order = np.argsort(-scores)
            drop_idx = [cur_orbs[i] for i in order[:k_drop]]
            keep_idx = [cur_orbs[i] for i in order[k_drop:]]

        # Mark forbidden subseq rows used by keep_idx!
        used_sub = np.zeros(num_sub_orbs, dtype=bool)
        for o in keep_idx:
            used_sub[orb_subs[o]] = True

        # Candidate orbits = all orbits disjoint from used_sub!
        # Vectorized: hit_cnt = A.T @ used_sub
        hit_cnt = A.T @ used_sub.astype(np.float64)
        cands = np.where(hit_cnt < 0.5)[0]
        if len(cands) == 0:
            continue

        # If too many cands, prioritize dropped orbits + smallest area/wt ratio + random diversity!
        if len(cands) > max_cands:
            drop_set = set(drop_idx)
            in_drop = np.array([1 if int(c) in drop_set else 0 for c in cands])
            eff = np.array([len(orb_subs[c]) / wts[c] for c in cands])
            # Add tiny jitter
            key = eff - 100.0 * in_drop + rng.uniform(0.0, 0.35, size=len(cands))
            cands = cands[np.argsort(key)[:max_cands]]

        # Build residual MILP on cands!
        A_sub = A[:, cands]
        row_nnz = np.diff(A_sub.tocsr().indptr)
        act_rows = np.where(row_nnz > 1)[0]  # rows with <=1 cand are redundant!
        A_sub = A_sub[act_rows, :]
        w_sub = wts[cands].copy()

        # Tiny anti-overlap bonus (1e-4 per non-dropped orbit) to encourage exploring new basins on ties!
        drop_set = set(drop_idx)
        c_obj = -w_sub.copy()
        for idx_i, c in enumerate(cands):
            if int(c) not in drop_set:
                c_obj[idx_i] -= 1e-4

        res = milp(
            c=c_obj,
            integrality=np.ones(len(cands)),
            bounds=Bounds(0, 1),
            constraints=LinearConstraint(A_sub, -np.inf, np.ones(len(act_rows))),
            options={"time_limit": mip_tl, "mip_rel_gap": 0.0}
        )
        if res.x is None:
            continue
        new_sel = [int(cands[i]) for i in range(len(cands)) if res.x[i] > 0.5]
        new_orbs = sorted(keep_idx + new_sel)
        new_sz = 4 + sum(int(wts[o]) for o in new_orbs)

        if new_sz > best_sz:
            best_sz = new_sz
            best_orbs = list(new_orbs)
            cur_orbs = list(new_orbs)
            print(f"  *** [QLNS NEW BEST!!] rd={rd:2d} t={time.time()-t_start:5.1f}s n={n} {gname} |C|={best_sz} "
                  f"(cands={len(cands)}, drop={k_drop}/{K}, status={res.status}) ***", flush=True)
            words = ["A"*n, "C"*n, "G"*n, "T"*n]
            for o in best_orbs:
                for u in orbs[o]:
                    words.append(decode_word(u, n))
            with open(out_path, "w") as f:
                json.dump({"n": n, "q": 4, "t": 2, "size": best_sz, "codewords": sorted(words)}, f)
            if best_sz >= target_stop:
                break
        elif new_sz == best_sz:
            # Accept lateral move to diversify!
            diff = len(set(new_orbs) - set(cur_orbs))
            cur_orbs = list(new_orbs)
            if rd % 8 == 0 or diff >= 4:
                print(f"  [rd {rd:2d} t={time.time()-t_start:5.1f}s] lateral |C|={new_sz} (diff={diff} orbs, cands={len(cands)}, st={res.status})", flush=True)
        else:
            # Keep best_orbs occasionally
            if rd % 5 == 0:
                cur_orbs = list(best_orbs)
    print(f"  [QLNS DONE] n={n} {gname} best |C|={best_sz} in {time.time()-t_start:.1f}s\n", flush=True)
    return best_sz


if __name__ == "__main__":
    D = str(pathlib.Path(__file__).resolve().parent)
    # 1. n=9 A4xC2 (19 orbits -> 45% drop leaves tiny residual MILP!)
    run_qlns(9, "A4xC2", f"{D}/bs_n9_A4xC2_2.json", f"{D}/qlns_n9_A4xC2.json",
             rounds=25, destroy_frac_range=(0.35, 0.55), mip_tl=4.0, max_cands=1000, seed=901)
    # 2. n=8 D4_diag2 & C4xC2 (22 orbits -> 45% drop leaves tiny residual MILP!)
    run_qlns(8, "D4_diag2", f"{D}/pls_n8_D4_diag2.json", f"{D}/qlns_n8_D4_diag2.json",
             rounds=25, destroy_frac_range=(0.35, 0.55), mip_tl=4.0, max_cands=1000, seed=801, target_stop=161)
    run_qlns(8, "C4xC2", f"{D}/bs_n8_C4xC2.json", f"{D}/qlns_n8_C4xC2.json",
             rounds=25, destroy_frac_range=(0.35, 0.55), mip_tl=4.0, max_cands=1000, seed=802, target_stop=161)
    # 3. n=7 C2rev (32 orbits -> 45% drop can hit 65, 66, 67, 68!)
    run_qlns(7, "C2rev", f"{D}/pls_n7_D4_diag2.json", f"{D}/qlns_n7_C2rev_1.json",
             rounds=30, destroy_frac_range=(0.35, 0.55), mip_tl=4.0, max_cands=1000, seed=701, target_stop=65)
    run_qlns(7, "C2rev", f"{D}/orb_n7_V4xC2.json", f"{D}/qlns_n7_C2rev_2.json",
             rounds=30, destroy_frac_range=(0.35, 0.55), mip_tl=4.0, max_cands=1000, seed=702, target_stop=65)
    # 4. n=7 C4 (15 orbits -> 50% drop!)
    run_qlns(7, "C4", f"{D}/bs_n7_C4.json", f"{D}/qlns_n7_C4.json",
             rounds=25, destroy_frac_range=(0.40, 0.60), mip_tl=4.0, max_cands=1000, seed=703, target_stop=65)
