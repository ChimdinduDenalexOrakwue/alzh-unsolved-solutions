#!/usr/bin/env python3
"""
Global HiGHS Orbit-MILP & LP-Reduced-Cost Pruned MILP Attack on D_4(7,2), D_4(8,2), and D_4(9,2)!
Uses the EXACT minimal subsequence-clique formulation:
  max sum_o wt[o] * x_o
  s.t. sum_{o hits subseq_orbit s} m(o, s) * x_o <= 1   for all G-orbits of (n-2)-mers s!
  (Wait: even simpler & exact! Since an orbit o is conflict-free internally iff each word in o
   has disjoint balls from all other words in o, any valid orbit o can hit each subseq s AT MOST ONCE!
   So for every representative (n-2)-mer s_rep of each G-orbit of (n-2)-mers:
     sum_{o : o contains a word hitting s_rep} x_o <= 1
   is 100% EXACT and has ONLY ~(4^(n-2) / |G|) rows!!)
Solves the exact LP relaxation first, then runs HiGHS MILP (4 threads) on the full OR LP-pruned
low-reduced-cost variable set!
"""
import pathlib
import itertools, json, sys, time, warnings
from collections import defaultdict
import numpy as np
from scipy.optimize import linprog, milp, LinearConstraint, Bounds
from scipy.sparse import csc_matrix

warnings.filterwarnings("ignore", category=RuntimeWarning)
ALPHA = "ACGT"

def decode_word(w, n):
    return "".join(ALPHA[(w >> (2 * (n - 1 - k))) & 3] for k in range(n))

def make_group(name):
    s4 = list(itertools.permutations(range(4)))
    if name == "ID":
        return [((0,1,2,3), 0)]
    if name == "C2rev":
        return [((0,1,2,3), 0), ((0,1,2,3), 1)]
    if name == "C2swap":
        return [((0,1,2,3), 0), ((1,0,3,2), 0)]
    if name == "C2swaprev": # DNA reverse-complement A<->T, C<->G + rev
        return [((0,1,2,3), 0), ((3,2,1,0), 1)]
    if name == "C3":
        return [((0,1,2,3), 0), ((1,2,0,3), 0), ((2,0,1,3), 0)]
    if name == "C4":
        return [((0,1,2,3), 0), ((1,2,3,0), 0), ((2,3,0,1), 0), ((3,0,1,2), 0)]
    if name == "V4":
        return [((0,1,2,3), 0), ((1,0,3,2), 0), ((2,3,0,1), 0), ((3,2,1,0), 0)]
    if name == "TWIST4":
        return [((0,1,2,3), 0), ((1,2,3,0), 1), ((2,3,0,1), 0), ((3,0,1,2), 1)]
    if name == "C4xC2":
        return [(p, r) for p in [(0,1,2,3),(1,2,3,0),(2,3,0,1),(3,0,1,2)] for r in (0, 1)]
    if name == "V4xC2":
        return [(p, r) for p in [(0,1,2,3),(1,0,3,2),(2,3,0,1),(3,2,1,0)] for r in (0, 1)]
    if name == "D4_diag":
        # C4 + (swap + rev)
        c4 = [(0,1,2,3),(1,2,3,0),(2,3,0,1),(3,0,1,2)]
        refl = [(3,2,1,0),(0,3,2,1),(1,0,3,2),(2,1,0,3)]
        return [(p, 0) for p in c4] + [(p, 1) for p in refl]
    if name == "D4_diag2":
        # V4 + (01)(23)-like reflections with rev
        v4 = [(0,1,2,3),(1,0,3,2),(2,3,0,1),(3,2,1,0)]
        r4 = [(1,0,2,3),(0,1,3,2),(3,2,0,1),(2,3,1,0)]
        return [(p, 0) for p in v4] + [(p, 1) for p in r4]
    if name == "A4":
        def par(p): return sum(1 for i in range(4) for j in range(i+1,4) if p[i] > p[j]) & 1
        return [(p, 0) for p in s4 if par(p) == 0]
    if name == "A4xC2":
        def par(p): return sum(1 for i in range(4) for j in range(i+1,4) if p[i] > p[j]) & 1
        return [(p, r) for p in s4 if par(p) == 0 for r in (0, 1)]
    if name == "S4_diag":
        def par(p): return sum(1 for i in range(4) for j in range(i+1,4) if p[i] > p[j]) & 1
        return [(p, par(p)) for p in s4]
    raise ValueError(name)

def apply_g(w, n, p, r):
    out = 0
    if r == 0:
        for k in range(n - 1, -1, -1):
            out = (out << 2) | p[(w >> (2 * k)) & 3]
    else:
        for k in range(n):
            out = (out << 2) | p[(w >> (2 * k)) & 3]
    return out

def del2_ball(w, n, pairs):
    d = [(w >> (2 * (n - 1 - k))) & 3 for k in range(n)]
    s = set()
    for i, j in pairs:
        v = 0
        for k in range(n):
            if k != i and k != j:
                v = (v << 2) | d[k]
        s.add(v)
    return s

def attack_group(n, gname, time_limit=45.0, max_vars=2600, out_prefix="milp"):
    t0 = time.time()
    G = make_group(gname)
    N = 4 ** n
    pairs = [(i, j) for i in range(n) for j in range(i + 1, n)]
    mono_subs = {sum(a << (2 * k) for k in range(n - 2)) for a in range(4)}

    # Build canonical subsequence orbit IDs for (n-2)-mers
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

    # Enumerate valid conflict-free word orbits
    seen = bytearray(N)
    orbs = []       # list of tuple of words
    orb_subs = []   # list of unique sub_oid indices hit by orbit
    orb_wts = []
    for w in range(N):
        if seen[w]:
            continue
        # Quick mono filter: count(a) >= n-2 collides with a^n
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
        # Check internal conflict-freeness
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
        # Map seen_sub to unique subseq orbits!
        soids = sorted({int(sub_oid[s]) for s in seen_sub})
        orbs.append(orb)
        orb_subs.append(soids)
        orb_wts.append(len(orb))

    V = len(orbs)
    wts = np.array(orb_wts, dtype=np.float64)
    # Build sparse constraint matrix A (num_sub_orbs x V)
    rows, cols = [], []
    for j, soids in enumerate(orb_subs):
        for s in soids:
            rows.append(s); cols.append(j)
    A = csc_matrix((np.ones(len(rows), dtype=np.float64), (rows, cols)), shape=(num_sub_orbs, V))

    # 1. Exact LP relaxation!
    res_lp = linprog(-wts, A_ub=A, b_ub=np.ones(num_sub_orbs), bounds=(0, 1), method="highs")
    lp_val = 4.0 - res_lp.fun
    # Compute exact reduced costs! (For min -w^T x s.t. A x <= 1, dual y = -marginals >= 0, rc_j = (A^T y)_j - w_j >= 0!)
    y_dual = -res_lp.ineqlin.marginals
    rc = (A.T @ y_dual) - wts  # reduced cost per orbit (normalized per word: rc / wt)
    rc_per_w = rc / wts
    t_lp = time.time() - t0
    print(f"\n[MILP n={n} {gname:10s}] V={V:5d} rows={num_sub_orbs:4d} LP={lp_val:7.3f} (t_lp={t_lp:.2f}s)", flush=True)

    # Select variables for MILP: all if V <= max_vars, else top max_vars by rc_per_w!
    if V <= max_vars:
        keep = np.arange(V, dtype=np.int32)
    else:
        keep = np.argsort(rc_per_w)[:max_vars]
        print(f"  Pruned {V} -> {len(keep)} vars (max rc/wt={rc_per_w[keep[-1]]:.4f})", flush=True)

    A_sub = A[:, keep]
    w_sub = wts[keep]
    # Remove empty rows
    row_nnz = np.diff(A_sub.tocsr().indptr)
    active_rows = np.where(row_nnz > 0)[0]
    A_sub = A_sub[active_rows, :]

    res_mip = milp(
        c=-w_sub,
        integrality=np.ones(len(keep)),
        bounds=Bounds(0, 1),
        constraints=LinearConstraint(A_sub, -np.inf, np.ones(len(active_rows))),
        options={"time_limit": time_limit, "mip_rel_gap": 0.0}
    )
    if res_mip.x is not None:
        sel = [int(keep[i]) for i in range(len(keep)) if res_mip.x[i] > 0.5]
        words = ["A"*n, "C"*n, "G"*n, "T"*n]
        for idx in sel:
            for u in orbs[idx]:
                words.append(decode_word(u, n))
        sz = len(words)
        ub = 4.0 - res_mip.mip_dual_bound if hasattr(res_mip, "mip_dual_bound") else lp_val
        status = "OPTIMAL" if res_mip.status == 0 else f"TIMELIM(ub={ub:.2f})"
        print(f"  >>> RESULT n={n} {gname:10s}: |C| = {sz:4d}  [{status}]  (t={time.time()-t0:.1f}s)", flush=True)
        out_path = str(pathlib.Path(__file__).resolve().parent / f"{out_prefix}_n{n}_{gname}.json")
        with open(out_path, "w") as f:
            json.dump({"n": n, "q": 4, "t": 2, "size": sz, "codewords": sorted(words)}, f)
        return sz
    else:
        print(f"  >>> No incumbent found for n={n} {gname} (t={time.time()-t0:.1f}s)", flush=True)
        return 0


if __name__ == "__main__":
    print("=== GLOBAL HiGHS ORBIT-MILP BLITZ ON n=7, n=8, n=9 ===", flush=True)
    # 1. n=7: attack 65+!
    for g, tl, mv in [
        ("C4xC2", 30.0, 2000),
        ("V4xC2", 30.0, 2000),
        ("D4_diag2", 30.0, 2000),
        ("C4", 45.0, 1800),
        ("V4", 45.0, 1800),
        ("C3", 45.0, 1800),
        ("C2rev", 45.0, 1800),
        ("C2swaprev", 45.0, 1800),
        ("ID", 50.0, 2000),
    ]:
        attack_group(7, g, time_limit=tl, max_vars=mv)

    # 2. n=8: attack 161+!
    for g, tl, mv in [
        ("A4xC2", 30.0, 2000),
        ("S4_diag", 30.0, 2000),
        ("A4", 60.0, 2200),
        ("V4xC2", 50.0, 2600),
        ("D4_diag", 50.0, 2600),
        ("D4_diag2", 50.0, 2600),
        ("C4xC2", 55.0, 2200),
    ]:
        attack_group(8, g, time_limit=tl, max_vars=mv)

    # 3. n=9: attack 448+!
    for g, tl, mv in [
        ("S4_diag", 45.0, 2200),
        ("A4xC2", 60.0, 2400),
    ]:
        attack_group(9, g, time_limit=tl, max_vars=mv)
