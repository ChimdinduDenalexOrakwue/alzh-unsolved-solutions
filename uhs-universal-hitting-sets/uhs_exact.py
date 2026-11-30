#!/usr/bin/env python3
"""
Exact MILP & Cutting-Plane Solver for Universal k-mer Hitting Sets (UHS) on B(sigma, k).

Implements and cross-validates three mathematically exact MILP formulations:
  1. `cumdepth` : Cumulative-Depth Extended Formulation + root cycle cuts
                  (exact LP projection = ALL sigma^(k+w-1) length-w walk inequalities + all cycle cuts!)
  2. `ptail`    : Tight single-sided DAG potential (p_v - p_u + w*x_u >= 1, 0 <= p_v <= w-2 + x_v)
                  + root cycle & w-walk cutting planes
  3. `setcover` : Pure-binary iterative Branch-and-Cut / cutting planes (cycles + w-walks)
"""
from __future__ import annotations

import heapq
import json
import math
import time
from collections import deque
from typing import Dict, List, Optional, Sequence, Set, Tuple

import numpy as np
from scipy import sparse
from scipy.optimize import Bounds, LinearConstraint, linprog, milp


def alphabet_for(sigma: int) -> List[str]:
    if sigma == 4:
        return ["A", "C", "G", "T"]
    return [str(i) for i in range(sigma)]


def idx_to_kmer(idx: int, sigma: int, k: int, alph: Sequence[str]) -> str:
    chars = [""] * k
    x = idx
    for i in range(k - 1, -1, -1):
        chars[i] = alph[x % sigma]
        x //= sigma
    return "".join(chars)


def kmer_to_idx(s: str, sigma: int, alph: Sequence[str]) -> int:
    mp = {ch: i for i, ch in enumerate(alph)}
    v = 0
    for ch in s:
        v = v * sigma + mp[ch]
    return v


class DeBruijnGraph:
    def __init__(self, sigma: int, k: int):
        self.sigma = sigma
        self.k = k
        self.n = sigma ** k
        self.mod = sigma ** (k - 1)
        self.alph = alphabet_for(sigma)
        self.out_adj: List[List[int]] = [[] for _ in range(self.n)]
        self.in_adj: List[List[int]] = [[] for _ in range(self.n)]
        self.edges: List[Tuple[int, int]] = []
        self.self_loops: Set[int] = set()
        for u in range(self.n):
            base = (u % self.mod) * sigma
            for c in range(sigma):
                v = base + c
                self.out_adj[u].append(v)
                self.in_adj[v].append(u)
                self.edges.append((u, v))
                if u == v:
                    self.self_loops.add(u)

        # Pure shift (PCR) necklaces: disjoint partition of V into elementary cycles
        self.necklaces: List[List[int]] = []
        vis = [False] * self.n
        for u in range(self.n):
            if not vis[u]:
                cyc = []
                cur = u
                while not vis[cur]:
                    vis[cur] = True
                    cyc.append(cur)
                    first_digit = cur // self.mod
                    cur = (cur % self.mod) * sigma + first_digit
                self.necklaces.append(cyc)

        # Symmetry maps: complement (for sigma=2) and string reversal
        self.rev_map = [0] * self.n
        for u in range(self.n):
            x = u
            r = 0
            for _ in range(k):
                r = r * sigma + (x % sigma)
                x //= sigma
            self.rev_map[u] = r
        self.comp_map = [self.n - 1 - u for u in range(self.n)]  # digit d -> sigma-1-d

    def check_uhs(self, uhs_mask: Sequence[int], w: int) -> Tuple[bool, int, List[List[int]], List[List[int]]]:
        """
        Check if uhs_mask (1 = in UHS, 0 = remaining) is a valid (sigma, k, w)-UHS.
        Returns (valid, max_walk_len, violated_cycles, violated_w_paths).
        """
        n = self.n
        rem = [u for u in range(n) if not uhs_mask[u]]
        in_rem = [not bool(uhs_mask[u]) for u in range(n)]
        indeg = [0] * n
        for u in rem:
            for v in self.out_adj[u]:
                if in_rem[v]:
                    indeg[v] += 1

        q = deque(u for u in rem if indeg[u] == 0)
        dp = [0] * n
        pred = [-1] * n
        for u in rem:
            dp[u] = 1
        visited = 0
        topo = []
        while q:
            u = q.popleft()
            visited += 1
            topo.append(u)
            du1 = dp[u] + 1
            for v in self.out_adj[u]:
                if in_rem[v]:
                    if du1 > dp[v]:
                        dp[v] = du1
                        pred[v] = u
                    indeg[v] -= 1
                    if indeg[v] == 0:
                        q.append(v)

        cycles: List[List[int]] = []
        paths: List[List[int]] = []
        if visited < len(rem):
            # Extract elementary cycles from vertices left with indeg > 0
            cyclic_nodes = [u for u in rem if indeg[u] > 0]
            cyclic_set = set(cyclic_nodes)
            # Find short cycles using BFS from a subset of cyclic nodes
            seen_cyc: Set[Tuple[int, ...]] = set()
            for start in cyclic_nodes:
                if len(cycles) >= 64:
                    break
                # Shortest cycle containing start inside cyclic_set
                dist = {start: 0}
                parent = {}
                bfs = deque([start])
                found = None
                while bfs and found is None:
                    u = bfs.popleft()
                    for v in self.out_adj[u]:
                        if v == start:
                            found = u
                            break
                        if v in cyclic_set and v not in dist:
                            dist[v] = dist[u] + 1
                            parent[v] = u
                            bfs.append(v)
                if found is not None:
                    cyc = [found]
                    cur = found
                    while cur != start:
                        cur = parent[cur]
                        cyc.append(cur)
                    cyc.reverse()
                    canon = tuple(sorted(cyc))
                    if canon not in seen_cyc:
                        seen_cyc.add(canon)
                        cycles.append(cyc)
            return False, -1, cycles, paths

        max_walk = max((dp[u] for u in rem), default=0)
        if max_walk >= w:
            # Extract distinct length-w paths ending at vertices with dp[u] >= w
            # Sort by dp descending to cut worst violations first
            viol_ends = [u for u in rem if dp[u] >= w]
            viol_ends.sort(key=lambda u: -dp[u])
            seen_p: Set[Tuple[int, ...]] = set()
            for end in viol_ends:
                if len(paths) >= 128:
                    break
                # Backtrack full maximal path, then take all contiguous w-subpaths or center/end
                chain = []
                cur = end
                while cur != -1:
                    chain.append(cur)
                    cur = pred[cur]
                chain.reverse()
                # Take the first w vertices, last w vertices, and stride w//2 if longer
                starts = sorted(set([0, len(chain) - w] + list(range(0, len(chain) - w + 1, max(1, w // 2)))))
                for s in starts:
                    sub = chain[s : s + w]
                    key = tuple(sub)
                    if key not in seen_p:
                        seen_p.add(key)
                        paths.append(sub)
            return False, max_walk, cycles, paths

        return True, max_walk, cycles, paths

    def to_witness_json(self, uhs_mask: Sequence[int], w: int) -> dict:
        kmers = [idx_to_kmer(u, self.sigma, self.k, self.alph) for u in range(self.n) if uhs_mask[u]]
        return {
            "sigma": self.sigma,
            "k": self.k,
            "w": w,
            "kmers": kmers,
        }


def brute_force_uhs(g: DeBruijnGraph, w: int) -> Tuple[int, List[int]]:
    """Exact exhaustive brute force for tiny graphs (n <= 20)."""
    assert g.n <= 20, "Brute force only for n <= 20"
    # Forced vertices: self loops
    forced = sorted(g.self_loops)
    free = [u for u in range(g.n) if u not in g.self_loops]
    # Also must hit every necklace; check by increasing size
    best_size = g.n + 1
    best_mask = [1] * g.n
    from itertools import combinations

    min_extra = len(g.necklaces) - len(forced)
    for extra in range(max(0, min_extra), len(free) + 1):
        for comb in combinations(free, extra):
            mask = [0] * g.n
            for u in forced:
                mask[u] = 1
            for u in comb:
                mask[u] = 1
            ok, _, _, _ = g.check_uhs(mask, w)
            if ok:
                return len(forced) + extra, mask
    return best_size, best_mask


def enumerate_short_cycles(g: DeBruijnGraph, max_len: int) -> List[Tuple[int, ...]]:
    """Enumerate all elementary directed cycles of length <= max_len (canonicalized by min vertex)."""
    cycles: Set[Tuple[int, ...]] = set()
    for start in range(g.n):
        # DFS of length <= max_len keeping all vertices >= start
        stack: List[Tuple[int, List[int]]] = [(start, [start])]
        while stack:
            u, path = stack.pop()
            plen = len(path)
            for v in g.out_adj[u]:
                if v == start:
                    cycles.add(tuple(path))
                elif v > start and plen < max_len and v not in path:
                    stack.append((v, path + [v]))
    return sorted(cycles, key=lambda c: (len(c), c))


def separate_violated_cycles(g: DeBruijnGraph, x: np.ndarray, tol: float = 1e-5, max_cuts: int = 200) -> Tuple[float, List[Tuple[int, ...]]]:
    """
    Exact shortest-cycle separation on fractional vector x in [0, 1]^n.
    Finds elementary directed cycles C with sum_{v in C} x[v] < 1 - tol.
    Returns (min_cycle_weight, list_of_violated_cycles).
    """
    n = g.n
    xw = np.maximum(0.0, x)
    min_wt = float("inf")
    found: List[Tuple[float, Tuple[int, ...]]] = []
    seen_sets: Set[frozenset] = set()

    for s in range(n):
        if xw[s] >= 1.0 - tol:
            continue
        # Dijkstra from s with node weight on entering v; we want shortest path back to s
        # dist[v] = min weight of path s -> ... -> v including s and v
        dist = [1e9] * n
        parent = [-1] * n
        pq: List[Tuple[float, int]] = []
        base = float(xw[s])
        for v in g.out_adj[s]:
            if v == s:
                if base < min_wt:
                    min_wt = base
                if base < 1.0 - tol:
                    key = frozenset([s])
                    if key not in seen_sets:
                        seen_sets.add(key)
                        found.append((base, (s,)))
                continue
            d = base + float(xw[v])
            if d < 1.0 - tol and d < dist[v]:
                dist[v] = d
                parent[v] = s
                heapq.heappush(pq, (d, v))

        best_back = 1e9
        best_prev = -1
        while pq:
            d, u = heapq.heappop(pq)
            if d >= 1.0 - tol or d >= best_back:
                break
            if d > dist[u] + 1e-12:
                continue
            for v in g.out_adj[u]:
                if v == s:
                    if d < best_back:
                        best_back = d
                        best_prev = u
                    continue
                nd = d + float(xw[v])
                if nd < 1.0 - tol and nd < best_back and nd < dist[v]:
                    dist[v] = nd
                    parent[v] = u
                    heapq.heappush(pq, (nd, v))

        if best_prev != -1:
            if best_back < min_wt:
                min_wt = best_back
            if best_back < 1.0 - tol:
                cyc = []
                cur = best_prev
                while cur != s:
                    cyc.append(cur)
                    cur = parent[cur]
                cyc.append(s)
                cyc.reverse()
                key = frozenset(cyc)
                if key not in seen_sets:
                    seen_sets.add(key)
                    found.append((best_back, tuple(cyc)))

    found.sort(key=lambda t: (t[0], len(t[1])))
    return min_wt, [c for _, c in found[:max_cuts]]


def separate_violated_walks(g: DeBruijnGraph, x: np.ndarray, w: int, tol: float = 1e-5, max_cuts: int = 300) -> Tuple[float, List[Tuple[int, ...]], List[Tuple[int, ...]]]:
    """
    Exact O(w * |E|) DP to find minimum-weight walks of w vertices under weights x >= 0.
    If a violated walk repeats a vertex, extracts the strictly stronger embedded elementary cycle!
    Returns (min_walk_weight, violated_simple_w_paths, extracted_cycles).
    """
    n = g.n
    xw = np.maximum(0.0, x)
    dp = np.zeros((w, n), dtype=np.float64)
    pred = np.full((w, n), -1, dtype=np.int32)
    dp[0, :] = xw
    for step in range(1, w):
        prev = dp[step - 1]
        cur = dp[step]
        cur_p = pred[step]
        # Vectorized via edges or fast loop; n <= 4096 so fast numpy over in_adj works great
        for v in range(n):
            best_val = 1e18
            best_u = -1
            for u in g.in_adj[v]:
                val = prev[u]
                if val < best_val:
                    best_val = val
                    best_u = u
            cur[v] = best_val + xw[v]
            cur_p[v] = best_u

    min_wt = float(dp[w - 1].min())
    viol_ends = np.where(dp[w - 1] < 1.0 - tol)[0]
    order = viol_ends[np.argsort(dp[w - 1, viol_ends])]

    paths: List[Tuple[int, ...]] = []
    cycles: List[Tuple[int, ...]] = []
    seen_p: Set[frozenset] = set()
    seen_c: Set[frozenset] = set()

    for end in order:
        if len(paths) >= max_cuts and len(cycles) >= max_cuts:
            break
        walk = [int(end)]
        cur = int(end)
        for step in range(w - 1, 0, -1):
            cur = int(pred[step, cur])
            walk.append(cur)
        walk.reverse()
        # Check if simple
        pos: Dict[int, int] = {}
        is_simple = True
        for idx, u in enumerate(walk):
            if u in pos:
                is_simple = False
                cyc = walk[pos[u] : idx]
                ckey = frozenset(cyc)
                if ckey not in seen_c:
                    seen_c.add(ckey)
                    cycles.append(tuple(cyc))
                break
            pos[u] = idx
        if is_simple and len(paths) < max_cuts:
            pkey = frozenset(walk)
            if pkey not in seen_p:
                seen_p.add(pkey)
                paths.append(tuple(walk))

    return min_wt, paths, cycles


def get_symmetry_breaking_constraints(g: DeBruijnGraph) -> List[Tuple[List[int], List[float], float, float]]:
    """
    Returns provably sound symmetry-breaking linear constraints (cols, vals, lb, ub).
    Only uses binary (sigma=2) full order-4 symmetry group {id, comp, rev, rev_comp} for now:
    - Alternating 2-cycle: u0 = 0101... (even/odd k), u1 = 1010... = comp(u0).
      Every UHS must hit {u0, u1}. By bit-complement symmetry, WLOG x[u0] = 1.
    - Residual Z2 symmetry fixing {u0, u1}:
      * If k is even: rev(u0) = u1, so rev_comp(u0) = u0! Residual symmetry is rev_comp.
        Pick any vertex a with rev_comp(a) != a (e.g., 000...01 -> rev_comp is 011...11) and add x[a] >= x[rev_comp(a)].
      * If k is odd: rev(u0) = u0! Residual symmetry is rev.
        Pick any non-palindromic vertex a (e.g., 000...01 -> rev is 100...00) and add x[a] >= x[rev(a)].
    """
    if g.sigma != 2 or g.k < 2:
        return []
    # Build alternating u0 = 0101...
    u0 = 0
    for i in range(g.k):
        u0 = (u0 << 1) | (i & 1)
    # Fix x[u0] >= 1
    out = [([u0], [1.0], 1.0, 1.0)]
    # Break residual Z2
    a = 1  # 000...01
    if g.k % 2 == 0:
        b = g.comp_map[g.rev_map[a]]
    else:
        b = g.rev_map[a]
    if a != b:
        out.append(([a, b], [1.0, -1.0], 0.0, np.inf))
    return out


def compute_root_lp_cuts(
    g: DeBruijnGraph,
    w: int,
    max_iters: int = 80,
    short_cycle_len: int = 4,
    verbose: bool = False,
) -> Tuple[float, List[Tuple[int, ...]], List[Tuple[int, ...]], np.ndarray]:
    """
    Solve the exact Cycle + Length-w-Walk LP relaxation via cutting planes on pure x in [0, 1]^n!
    Returns (lp_val, cycle_cuts, walk_cuts, x_lp).
    """
    n = g.n
    cuts_set: Set[frozenset] = set()
    cycle_cuts: List[Tuple[int, ...]] = []
    walk_cuts: List[Tuple[int, ...]] = []

    def add_cycle(c: Tuple[int, ...]) -> bool:
        key = frozenset(c)
        if key not in cuts_set:
            cuts_set.add(key)
            cycle_cuts.append(tuple(sorted(key)))
            return True
        return False

    def add_walk(p: Tuple[int, ...]) -> bool:
        key = frozenset(p)
        if key not in cuts_set:
            cuts_set.add(key)
            walk_cuts.append(tuple(sorted(key)))
            return True
        return False

    # Seed with all necklaces + all short elementary cycles
    for cyc in g.necklaces:
        add_cycle(tuple(cyc))
    for cyc in enumerate_short_cycles(g, min(short_cycle_len, w - 1)):
        add_cycle(cyc)

    c_obj = np.ones(n, dtype=np.float64)
    lb = np.zeros(n, dtype=np.float64)
    ub = np.ones(n, dtype=np.float64)
    for u in g.self_loops:
        lb[u] = 1.0

    t0 = time.time()
    lp_val = 0.0
    x = np.zeros(n)

    for it in range(max_iters):
        all_cuts = cycle_cuts + walk_cuts
        rows = []
        cols = []
        data = []
        for r, cut in enumerate(all_cuts):
            for u in cut:
                rows.append(r)
                cols.append(u)
                data.append(1.0)
        A = sparse.csc_matrix((data, (rows, cols)), shape=(len(all_cuts), n))
        b_l = np.ones(len(all_cuts), dtype=np.float64)
        b_u = np.full(len(all_cuts), np.inf, dtype=np.float64)
        res = milp(
            c=c_obj,
            integrality=np.zeros(n, dtype=int),
            bounds=Bounds(lb, ub),
            constraints=LinearConstraint(A, b_l, b_u),
        )
        assert res.success, f"LP failed: {res.message}"
        lp_val = float(res.fun)
        x = np.clip(res.x, 0.0, 1.0)

        min_cw, new_cycs = separate_violated_cycles(g, x, tol=1e-5, max_cuts=250)
        added_c = sum(1 for c in new_cycs if add_cycle(c))

        min_ww, new_walks, extr_cycs = separate_violated_walks(g, x, w, tol=1e-5, max_cuts=350)
        added_c += sum(1 for c in extr_cycs if add_cycle(c))
        added_w = sum(1 for p in new_walks if add_walk(p))

        if verbose and (it < 5 or it % 5 == 0 or (added_c == 0 and added_w == 0)):
            print(
                f"  [LP it={it:02d}] val={lp_val:.6f} min_cyc={min_cw:.4f} min_walk={min_ww:.4f} "
                f"+cyc={added_c} +walk={added_w} (tot={len(cycle_cuts)}c+{len(walk_cuts)}w) {time.time()-t0:.2f}s"
            )
        if added_c == 0 and added_w == 0:
            break

    return lp_val, cycle_cuts, walk_cuts, x


def solve_milp_cumdepth(
    g: DeBruijnGraph,
    w: int,
    cycle_cuts: Sequence[Tuple[int, ...]] = (),
    walk_cuts: Sequence[Tuple[int, ...]] = (),
    sym_break: bool = True,
    time_limit: float = 60.0,
    disp: bool = False,
) -> dict:
    """
    Formulation A: Exact Cumulative-Depth Extended Formulation + Cycle/Walk cuts.
    Variables:
      x_0 .. x_{n-1} in {0, 1}
      d_{v, ell} in [0, 1] for ell = 2 .. w-1, v = 0 .. n-1  (so n*(w-2) continuous vars)
    Exact constraints (substituting d_{v,1} = 1 - x_v and d_{v,w} = 0):
      If w == 2:
        x_u + x_v >= 1  for all (u, v) in E
      If w >= 3:
        ell = 2:       d_{v,2} + x_u + x_v >= 1           for all (u, v) in E
        ell = 3..w-1:  d_{v,ell} - d_{u,ell-1} + x_v >= 0 for all (u, v) in E
        ell = w:       x_v - d_{u,w-1} >= 0               for all (u, v) in E
    """
    n = g.n
    num_layers = max(0, w - 2)
    nvars = n + n * num_layers

    def didx(v: int, ell: int) -> int:
        # ell in 2..w-1
        return n + (ell - 2) * n + v

    c_obj = np.zeros(nvars, dtype=np.float64)
    c_obj[:n] = 1.0
    integrality = np.zeros(nvars, dtype=int)
    integrality[:n] = 1
    lb = np.zeros(nvars, dtype=np.float64)
    ub = np.ones(nvars, dtype=np.float64)
    for u in g.self_loops:
        lb[u] = 1.0

    rows: List[int] = []
    cols: List[int] = []
    data: List[float] = []
    b_l: List[float] = []
    b_u: List[float] = []
    r = 0

    def add_row(c_list: Sequence[int], v_list: Sequence[float], lo: float, hi: float) -> None:
        nonlocal r
        for ci, vi in zip(c_list, v_list):
            rows.append(r)
            cols.append(ci)
            data.append(vi)
        b_l.append(lo)
        b_u.append(hi)
        r += 1

    # Core exact cumdepth constraints
    if w == 2:
        for u, v in g.edges:
            if u != v:
                add_row([u, v], [1.0, 1.0], 1.0, np.inf)
    else:
        for u, v in g.edges:
            if u == v:
                continue  # already lb[u] = 1
            # ell = 2: d_{v,2} + x_u + x_v >= 1
            add_row([didx(v, 2), u, v], [1.0, 1.0, 1.0], 1.0, np.inf)
            # ell = 3 .. w-1: d_{v,ell} - d_{u,ell-1} + x_v >= 0
            for ell in range(3, w):
                add_row([didx(v, ell), didx(u, ell - 1), v], [1.0, -1.0, 1.0], 0.0, np.inf)
            # ell = w: x_v - d_{u,w-1} >= 0
            add_row([v, didx(u, w - 1)], [1.0, -1.0], 0.0, np.inf)

    # Add cycle & walk cuts (and ensure necklaces always included)
    seen = set()
    for cyc in list(g.necklaces) + list(cycle_cuts) + list(walk_cuts):
        key = frozenset(cyc)
        if len(key) <= 1 or key in seen:
            continue
        seen.add(key)
        ks = sorted(key)
        add_row(ks, [1.0] * len(ks), 1.0, np.inf)

    if sym_break:
        for cs, vs, lo, hi in get_symmetry_breaking_constraints(g):
            add_row(cs, vs, lo, hi)

    A = sparse.csc_matrix((data, (rows, cols)), shape=(r, nvars))
    t0 = time.time()
    res = milp(
        c=c_obj,
        integrality=integrality,
        bounds=Bounds(lb, ub),
        constraints=LinearConstraint(A, np.array(b_l), np.array(b_u)),
        options={"time_limit": time_limit, "mip_rel_gap": 0.0, "disp": disp},
    )
    dt = time.time() - t0
    mask = [int(round(res.x[i])) for i in range(n)] if res.x is not None else None
    valid, max_walk = (False, -1)
    if mask is not None:
        valid, max_walk, _, _ = g.check_uhs(mask, w)
    return {
        "formulation": "cumdepth",
        "status": int(res.status),
        "success": bool(res.success),
        "message": res.message,
        "obj": int(round(res.fun)) if res.fun is not None else None,
        "dual_bound": float(res.mip_dual_bound) if res.mip_dual_bound is not None else None,
        "nodes": int(res.mip_node_count) if res.mip_node_count is not None else None,
        "time": dt,
        "valid": valid,
        "max_walk": max_walk,
        "mask": mask,
    }


def solve_milp_ptail(
    g: DeBruijnGraph,
    w: int,
    cycle_cuts: Sequence[Tuple[int, ...]] = (),
    walk_cuts: Sequence[Tuple[int, ...]] = (),
    sym_break: bool = True,
    time_limit: float = 60.0,
    disp: bool = False,
) -> dict:
    """
    Formulation C: Tight Single-Sided DAG Potential (Theorem 1) + Cycle/Walk cuts.
    Variables:
      x_0 .. x_{n-1} in {0, 1}
      p_0 .. p_{n-1} in [0, w-1]
    Constraints:
      p_v - x_v <= w - 2                      for all v in V
      p_v - p_u + w * x_u >= 1                for all (u, v) in E (u != v)
      x_u = 1                                 for all self-loops u
      + cycle & walk cuts
    """
    n = g.n
    nvars = 2 * n
    c_obj = np.zeros(nvars, dtype=np.float64)
    c_obj[:n] = 1.0
    integrality = np.zeros(nvars, dtype=int)
    integrality[:n] = 1
    lb = np.zeros(nvars, dtype=np.float64)
    ub = np.ones(nvars, dtype=np.float64)
    ub[n:] = float(w - 1)
    for u in g.self_loops:
        lb[u] = 1.0

    rows: List[int] = []
    cols: List[int] = []
    data: List[float] = []
    b_l: List[float] = []
    b_u: List[float] = []
    r = 0

    def add_row(c_list: Sequence[int], v_list: Sequence[float], lo: float, hi: float) -> None:
        nonlocal r
        for ci, vi in zip(c_list, v_list):
            rows.append(r)
            cols.append(ci)
            data.append(vi)
        b_l.append(lo)
        b_u.append(hi)
        r += 1

    # p_v - x_v <= w - 2
    for v in range(n):
        add_row([n + v, v], [1.0, -1.0], -np.inf, float(w - 2))

    # p_v - p_u + w * x_u >= 1
    wf = float(w)
    for u, v in g.edges:
        if u == v:
            continue
        add_row([n + v, n + u, u], [1.0, -1.0, wf], 1.0, np.inf)

    seen = set()
    for cyc in list(g.necklaces) + list(cycle_cuts) + list(walk_cuts):
        key = frozenset(cyc)
        if len(key) <= 1 or key in seen:
            continue
        seen.add(key)
        ks = sorted(key)
        add_row(ks, [1.0] * len(ks), 1.0, np.inf)

    if sym_break:
        for cs, vs, lo, hi in get_symmetry_breaking_constraints(g):
            add_row(cs, vs, lo, hi)

    A = sparse.csc_matrix((data, (rows, cols)), shape=(r, nvars))
    t0 = time.time()
    res = milp(
        c=c_obj,
        integrality=integrality,
        bounds=Bounds(lb, ub),
        constraints=LinearConstraint(A, np.array(b_l), np.array(b_u)),
        options={"time_limit": time_limit, "mip_rel_gap": 0.0, "disp": disp},
    )
    dt = time.time() - t0
    mask = [int(round(res.x[i])) for i in range(n)] if res.x is not None else None
    valid, max_walk = (False, -1)
    if mask is not None:
        valid, max_walk, _, _ = g.check_uhs(mask, w)
    return {
        "formulation": "ptail",
        "status": int(res.status),
        "success": bool(res.success),
        "message": res.message,
        "obj": int(round(res.fun)) if res.fun is not None else None,
        "dual_bound": float(res.mip_dual_bound) if res.mip_dual_bound is not None else None,
        "nodes": int(res.mip_node_count) if res.mip_node_count is not None else None,
        "time": dt,
        "valid": valid,
        "max_walk": max_walk,
        "mask": mask,
    }


def solve_milp_setcover_iter(
    g: DeBruijnGraph,
    w: int,
    cycle_cuts: Sequence[Tuple[int, ...]] = (),
    walk_cuts: Sequence[Tuple[int, ...]] = (),
    sym_break: bool = True,
    total_time_limit: float = 60.0,
    max_rounds: int = 100,
    verbose: bool = False,
) -> dict:
    """
    Formulation D: Pure-binary iterative Set-Cover MILP cutting planes.
    Starts from root-separated cycle + walk cuts; iteratively solves exact binary MILP,
    checks feasibility in O(|E|), and adds violated cycles/walks until feasible => global optimum!
    """
    n = g.n
    cuts: List[Tuple[int, ...]] = []
    seen: Set[frozenset] = set()

    def add_cut(c: Sequence[int]) -> bool:
        key = frozenset(c)
        if len(key) <= 1 or key in seen:
            return False
        seen.add(key)
        cuts.append(tuple(sorted(key)))
        return True

    for c in list(g.necklaces) + list(cycle_cuts) + list(walk_cuts):
        add_cut(c)

    sym_rows = get_symmetry_breaking_constraints(g) if sym_break else []
    c_obj = np.ones(n, dtype=np.float64)
    integrality = np.ones(n, dtype=int)
    lb = np.zeros(n, dtype=np.float64)
    ub = np.ones(n, dtype=np.float64)
    for u in g.self_loops:
        lb[u] = 1.0

    t0 = time.time()
    total_nodes = 0
    best_lb = 0.0
    last_res = None
    last_mask = None

    for rnd in range(max_rounds):
        rem_t = total_time_limit - (time.time() - t0)
        if rem_t <= 0.2:
            break
        rows = []
        cols = []
        data = []
        b_l = []
        b_u = []
        r = 0
        for cut in cuts:
            for u in cut:
                rows.append(r)
                cols.append(u)
                data.append(1.0)
            b_l.append(1.0)
            b_u.append(np.inf)
            r += 1
        for cs, vs, lo, hi in sym_rows:
            for ci, vi in zip(cs, vs):
                rows.append(r)
                cols.append(ci)
                data.append(vi)
            b_l.append(lo)
            b_u.append(hi)
            r += 1
        A = sparse.csc_matrix((data, (rows, cols)), shape=(r, n))
        res = milp(
            c=c_obj,
            integrality=integrality,
            bounds=Bounds(lb, ub),
            constraints=LinearConstraint(A, np.array(b_l), np.array(b_u)),
            options={"time_limit": rem_t, "mip_rel_gap": 0.0},
        )
        last_res = res
        if res.mip_node_count is not None:
            total_nodes += int(res.mip_node_count)
        if res.mip_dual_bound is not None:
            best_lb = max(best_lb, float(res.mip_dual_bound))
        if not res.success or res.x is None:
            if verbose:
                print(f"  [SC rnd={rnd}] stopped status={res.status} lb={best_lb:.4f} t={time.time()-t0:.2f}s")
            break
        mask = [int(round(res.x[i])) for i in range(n)]
        last_mask = mask
        ok, max_walk, v_cycs, v_paths = g.check_uhs(mask, w)
        if ok:
            dt = time.time() - t0
            if verbose:
                print(f"  [SC rnd={rnd}] EXACT OPTIMAL obj={int(round(res.fun))} cuts={len(cuts)} nodes={total_nodes} t={dt:.2f}s")
            return {
                "formulation": "setcover",
                "status": 0,
                "success": True,
                "message": f"Optimal after {rnd + 1} rounds",
                "obj": int(round(res.fun)),
                "dual_bound": float(res.mip_dual_bound),
                "nodes": total_nodes,
                "rounds": rnd + 1,
                "cuts": len(cuts),
                "time": dt,
                "valid": True,
                "max_walk": max_walk,
                "mask": mask,
            }
        added = 0
        for c in v_cycs:
            if add_cut(c):
                added += 1
        for p in v_paths:
            if add_cut(p):
                added += 1
        if verbose:
            print(
                f"  [SC rnd={rnd}] relax_opt={int(round(res.fun))} max_walk={max_walk} "
                f"+{len(v_cycs)}c +{len(v_paths)}p (added {added}, tot={len(cuts)}) t={time.time()-t0:.2f}s"
            )
        if added == 0:
            raise RuntimeError("Invalid UHS yet zero new cuts added!")

    dt = time.time() - t0
    return {
        "formulation": "setcover",
        "status": int(last_res.status) if last_res is not None else 1,
        "success": False,
        "message": last_res.message if last_res is not None else "time limit",
        "obj": None,
        "dual_bound": best_lb,
        "nodes": total_nodes,
        "cuts": len(cuts),
        "time": dt,
        "valid": False,
        "max_walk": -1,
        "mask": last_mask,
    }


def run_validation_suite() -> None:
    print("=== 1. EXHAUSTIVE BRUTE-FORCE CROSS-VALIDATION ===")
    tiny_cases = [
        (2, 3, 2), (2, 3, 3), (2, 3, 4), (2, 3, 5),
        (2, 4, 2), (2, 4, 3), (2, 4, 4), (2, 4, 5), (2, 4, 6), (2, 4, 8),
        (4, 2, 2), (4, 2, 3), (4, 2, 4), (4, 2, 5),
    ]
    for sigma, k, w in tiny_cases:
        g = DeBruijnGraph(sigma, k)
        bf_opt, _ = brute_force_uhs(g, w)
        lp_val, c_cuts, w_cuts, _ = compute_root_lp_cuts(g, w)
        for sym in [False, True]:
            r_cd = solve_milp_cumdepth(g, w, c_cuts, w_cuts, sym_break=sym)
            r_pt = solve_milp_ptail(g, w, c_cuts, w_cuts, sym_break=sym)
            r_sc = solve_milp_setcover_iter(g, w, c_cuts, w_cuts, sym_break=sym)
            assert r_cd["success"] and r_cd["valid"] and r_cd["obj"] == bf_opt, f"FAIL cumdepth {(sigma,k,w,sym)}: {r_cd} vs {bf_opt}"
            assert r_pt["success"] and r_pt["valid"] and r_pt["obj"] == bf_opt, f"FAIL ptail {(sigma,k,w,sym)}: {r_pt} vs {bf_opt}"
            assert r_sc["success"] and r_sc["valid"] and r_sc["obj"] == bf_opt, f"FAIL setcover {(sigma,k,w,sym)}: {r_sc} vs {bf_opt}"
        assert lp_val <= bf_opt + 1e-6, f"LP bound {lp_val} > bf_opt {bf_opt}!"
        print(f"  PASS ({sigma},{k},{w}): exact_opt={bf_opt} (Myk={len(g.necklaces)}, root_LP={lp_val:.3f}) — all 3 formulations x sym in {{F,T}} match brute force!")

    print("\n=== 2. MEDIUM BENCHMARKS: FORMULATION SPEED & ROOT LP TIGHTNESS ===")
    med_cases = [
        (2, 5, 6), (2, 6, 8), (2, 7, 10),
        (2, 8, 10), (2, 8, 15), (2, 8, 20),
        (4, 3, 5), (4, 4, 6), (4, 4, 8),
    ]
    for sigma, k, w in med_cases:
        g = DeBruijnGraph(sigma, k)
        t0 = time.time()
        lp_val, c_cuts, w_cuts, _ = compute_root_lp_cuts(g, w, max_iters=40, short_cycle_len=4)
        t_lp = time.time() - t0
        print(f"\n--- ({sigma},{k},{w}) |V|={g.n} Myk={len(g.necklaces)} root_LP={lp_val:.4f} (ceil={math.ceil(lp_val-1e-7)}) LP_time={t_lp:.2f}s cuts={len(c_cuts)}c+{len(w_cuts)}w ---")
        tl = 15.0
        for name, fn in [
            ("cumdepth", lambda: solve_milp_cumdepth(g, w, c_cuts, [], sym_break=True, time_limit=tl)),
            ("cumdepth+w", lambda: solve_milp_cumdepth(g, w, c_cuts, w_cuts, sym_break=True, time_limit=tl)),
            ("ptail", lambda: solve_milp_ptail(g, w, c_cuts, w_cuts, sym_break=True, time_limit=tl)),
            ("setcover", lambda: solve_milp_setcover_iter(g, w, c_cuts, w_cuts, sym_break=True, total_time_limit=tl)),
        ]:
            r = fn()
            print(
                f"  {name:11s}: ok={str(r['success']):5s} obj={str(r['obj']):>4s} "
                f"lb={r['dual_bound'] if r['dual_bound'] is not None else -1:7.3f} "
                f"nodes={str(r['nodes']):>6s} t={r['time']:5.2f}s valid={r['valid']}"
            )


if __name__ == "__main__":
    run_validation_suite()
