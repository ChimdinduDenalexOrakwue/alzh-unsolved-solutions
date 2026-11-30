#!/usr/bin/env python3
"""Check neighborhood dominance on G_6 and compute exact LP upper bounds for n=5,6,7,8."""
import time
import numpy as np
from scipy.optimize import linprog
from scipy.sparse import csc_matrix
from collections import defaultdict

def get_reduced_words(n):
    N = 4 ** n
    # Generate 2-deletion balls as lists of ints
    # Fast vectorized or direct loop
    balls = []
    # Precompute bit shifts for deleting (i, j)
    pairs = [(i, j) for i in range(n) for j in range(i + 1, n)]
    # Instead of looping over bits, use table or direct arithmetic
    for w in range(N):
        d = [(w >> (2 * (n - 1 - k))) & 3 for k in range(n)]
        s = set()
        for i, j in pairs:
            v = 0
            for k in range(n):
                if k != i and k != j:
                    v = (v << 2) | d[k]
            s.add(v)
        balls.append(tuple(sorted(s)))

    # Strict subset dominance
    sub_to_words = defaultdict(list)
    for w, b in enumerate(balls):
        for s in b:
            sub_to_words[s].append(w)

    # First check monochromatic words: any word containing a^(n-2) is dominated by a^n
    mono_subs = set()
    mono_words = set()
    for a in range(4):
        mw = 0
        for _ in range(n):
            mw = (mw << 2) | a
        mono_words.add(mw)
        ms = 0
        for _ in range(n - 2):
            ms = (ms << 2) | a
        mono_subs.add(ms)

    dominated = [False] * N
    for ms in mono_subs:
        for w in sub_to_words[ms]:
            if w not in mono_words:
                dominated[w] = True

    # Remaining subset dominance
    sub_sets = {s: set(w for w in ws if not dominated[w]) for s, ws in sub_to_words.items()}
    order = sorted([w for w in range(N) if not dominated[w] and w not in mono_words], key=lambda w: len(balls[w]))
    for u in order:
        if dominated[u]:
            continue
        bu = balls[u]
        # intersect smallest list first
        bu_sorted = sorted(bu, key=lambda s: len(sub_sets[s]))
        cand = set(sub_sets[bu_sorted[0]])
        for s in bu_sorted[1:]:
            cand &= sub_sets[s]
            if len(cand) <= 1:
                break
        for v in cand:
            if v != u and len(balls[v]) > len(bu):
                dominated[v] = True

    core = [w for w in range(N) if not dominated[w] and w not in mono_words]
    return core, balls

def solve_lp(n, core, balls):
    t0 = time.time()
    # Map used subseqs to 0..M-1
    sub_map = {}
    rows, cols = [], []
    for idx, w in enumerate(core):
        for s in balls[w]:
            if s not in sub_map:
                sub_map[s] = len(sub_map)
            rows.append(sub_map[s])
            cols.append(idx)
    M = len(sub_map)
    V = len(core)
    A = csc_matrix((np.ones(len(rows), dtype=np.float64), (rows, cols)), shape=(M, V))
    c = -np.ones(V, dtype=np.float64)
    b = np.ones(M, dtype=np.float64)
    res = linprog(c, A_ub=A, b_ub=b, bounds=(0, 1), method="highs")
    val = -res.fun + 4.0
    print(f"n={n}: core V={V}, active subseqs={M}/{4**(n-2)-4}, LP bound = 4 + {-res.fun:.6f} = {val:.6f} ({time.time()-t0:.2f}s)")
    # Check support of LP solution
    x = res.x
    nz = np.sum(x > 1e-6)
    avg_ball = np.sum([x[i] * len(balls[core[i]]) for i in range(V)]) / np.sum(x)
    print(f"   LP nonzero vars: {nz}, weighted avg |B_2| in core: {avg_ball:.3f}")
    return res, sub_map

if __name__ == "__main__":
    for n in (5, 6, 7):
        t0 = time.time()
        core, balls = get_reduced_words(n)
        print(f"n={n}: reduced in {time.time()-t0:.2f}s -> core={len(core)} (+4 mono)")
        solve_lp(n, core, balls)
        if n == 6:
            # Check closed-neighborhood dominance on core G_6
            V = len(core)
            sub_to_idx = defaultdict(list)
            for i, w in enumerate(core):
                for s in balls[w]:
                    sub_to_idx[s].append(i)
            # Build bitset adjacency using Python ints
            adj = [0] * V
            for i, w in enumerate(core):
                mask = 1 << i
                for s in balls[w]:
                    for j in sub_to_idx[s]:
                        mask |= (1 << j)
                adj[i] = mask
            degs = [bin(m).count("1") - 1 for m in adj]
            print(f"   G_6 core degree: min={min(degs)}, median={sorted(degs)[V//2]}, max={max(degs)}, edges={sum(degs)//2}")
            # Check if any N[u] subseteq N[v]
            order = sorted(range(V), key=lambda i: degs[i])
            nb_dom = 0
            for idx_u, u in enumerate(order):
                mu = adj[u]
                for v in order[idx_u + 1:]:
                    if (mu & adj[v]) == mu:
                        nb_dom += 1
                        break
            print(f"   G_6 core further closed-neighborhood dominated pairs: {nb_dom}")
