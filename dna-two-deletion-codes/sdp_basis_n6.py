#!/usr/bin/env python3
"""
Construct and rigorously verify the exact real orthogonal irreducible representation
block-diagonalization of S_4 x C_2 (order 48, 10 blocks) on the 3,217-dim space
{0} U V(G_6^core) (1 constant vertex + 3,216 core words in 77 orbits).
"""
import itertools, time
from collections import defaultdict
import numpy as np

def build_g6_core():
    n = 6
    N = 4 ** n
    pairs = [(i, j) for i in range(n) for j in range(i + 1, n)]
    # Generate all 2-del balls
    balls = []
    for w in range(N):
        d = [(w >> (2 * (n - 1 - k))) & 3 for k in range(n)]
        s = set()
        for i, j in pairs:
            v = 0
            for k in range(n):
                if k != i and k != j: v = (v << 2) | d[k]
            s.add(v)
        balls.append(frozenset(s))

    # Exclude mono words and words with a^4 subseq
    mono_subs = {sum(a << (2 * k) for k in range(4)) for a in range(4)}
    cands = [w for w in range(N) if balls[w].isdisjoint(mono_subs)]
    sub_to_w = defaultdict(set)
    for w in cands:
        for s in balls[w]: sub_to_w[s].add(w)

    # Strict subset dominance
    dom = set()
    for u in sorted(cands, key=lambda w: len(balls[w])):
        if u in dom: continue
        bu = sorted(balls[u], key=lambda s: len(sub_to_w[s]))
        inter = set(sub_to_w[bu[0]])
        for s in bu[1:]:
            inter &= sub_to_w[s]
            if len(inter) <= 1: break
        for v in inter:
            if v != u and len(balls[v]) > len(balls[u]):
                dom.add(v)

    core = [w for w in cands if w not in dom]
    assert len(core) == 3216, f"Expected 3216, got {len(core)}"
    core_balls = [balls[w] for w in core]
    return core, core_balls

def build_s4xc2_irreps():
    """Return list of 48 group elements (perm, rev) and 10 real orthogonal irreps: list of (name, dim, mats[48])."""
    s4 = list(itertools.permutations(range(4)))
    G = [(p, r) for p in s4 for r in (0, 1)]
    assert len(G) == 48

    def parity(p):
        return sum(1 for i in range(4) for j in range(i + 1, 4) if p[i] > p[j]) & 1

    # Regular tetrahedron vertices for dim-3 standard irrep
    tet = np.array([
        [1, 1, 1],
        [1, -1, -1],
        [-1, 1, -1],
        [-1, -1, 1],
    ], dtype=np.float64) / np.sqrt(3.0)

    # 3 pairings of {0,1,2,3} for dim-2 irrep of S_4 / V_4 = S_3:
    # 0: {0,1}|{2,3}, 1: {0,2}|{1,3}, 2: {0,3}|{1,2}
    pairings = [
        frozenset([frozenset([0, 1]), frozenset([2, 3])]),
        frozenset([frozenset([0, 2]), frozenset([1, 3])]),
        frozenset([frozenset([0, 3]), frozenset([1, 2])]),
    ]
    u2 = np.array([
        [1.0, 0.0],
        [-0.5, np.sqrt(3.0) / 2.0],
        [-0.5, -np.sqrt(3.0) / 2.0],
    ], dtype=np.float64)

    def mat_s4_3(p):
        M = np.zeros((3, 3), dtype=np.float64)
        for i in range(4):
            M += np.outer(tet[p[i]], tet[i])
        return 0.75 * M

    def mat_s4_2(p):
        M = np.zeros((2, 2), dtype=np.float64)
        for a, pr in enumerate(pairings):
            img = frozenset([frozenset([p[x] for x in blk]) for blk in pr])
            b = pairings.index(img)
            M += np.outer(u2[b], u2[a])
        return (2.0 / 3.0) * M

    base_irreps = [
        ("1",  1, lambda p: np.array([[1.0]])),
        ("1'", 1, lambda p: np.array([[1.0 if parity(p) == 0 else -1.0]])),
        ("2",  2, mat_s4_2),
        ("3",  3, mat_s4_3),
        ("3'", 3, lambda p: (1.0 if parity(p) == 0 else -1.0) * mat_s4_3(p)),
    ]

    irreps = []
    for name, d, fn in base_irreps:
        for eps, sgn in [(1.0, "+"), (-1.0, "-")]:
            mats = [((eps if r else 1.0) * fn(p)) for (p, r) in G]
            irreps.append((f"{name}{sgn}", d, mats))

    # Rigorous verification of homomorphism, orthogonality, and Schur relations
    g_to_idx = {g: i for i, g in enumerate(G)}
    def compose(g1, g2):
        # (p1, r1) o (p2, r2): apply g2 then g1
        p1, r1 = g1; p2, r2 = g2
        return (tuple(p1[p2[i]] for i in range(4)), r1 ^ r2)

    max_hom_err = 0.0
    max_orth_err = 0.0
    for name, d, mats in irreps:
        for i, g1 in enumerate(G):
            max_orth_err = max(max_orth_err, np.max(np.abs(mats[i].T @ mats[i] - np.eye(d))))
            for j, g2 in enumerate(G):
                k = g_to_idx[compose(g1, g2)]
                max_hom_err = max(max_hom_err, np.max(np.abs(mats[i] @ mats[j] - mats[k])))

    # Schur orthogonality
    max_schur_err = 0.0
    for a, (na, da, ma) in enumerate(irreps):
        for b, (nb, db, mb) in enumerate(irreps):
            for i in range(da):
                for j in range(da):
                    for k in range(db):
                        for l in range(db):
                            val = sum(ma[t][i, j] * mb[t][k, l] for t in range(48)) / 48.0
                            exp = (1.0 / da) if (a == b and i == k and j == l) else 0.0
                            max_schur_err = max(max_schur_err, abs(val - exp))
    print(f"[irreps] 10 irreps verified: hom_err={max_hom_err:.2e}, orth_err={max_orth_err:.2e}, schur_err={max_schur_err:.2e}")
    assert max_hom_err < 1e-14 and max_orth_err < 1e-14 and max_schur_err < 1e-14
    return G, irreps

def apply_g_word(w, n, perm, rev):
    out = 0
    if not rev:
        for i in range(n): out = (out << 2) | perm[(w >> (2 * (n - 1 - i))) & 3]
    else:
        for i in range(n - 1, -1, -1): out = (out << 2) | perm[(w >> (2 * (n - 1 - i))) & 3]
    return out

def build_block_basis():
    t0 = time.time()
    core, core_balls = build_g6_core()
    G, irreps = build_s4xc2_irreps()
    V = len(core)
    N = 1 + V  # index 0 = constant 1; indices 1..3216 = core words
    word_to_idx = {w: i + 1 for i, w in enumerate(core)}

    # Compute orbits of G on {0, 1, ..., 3216}
    orbits = [[0]]
    seen = {0}
    for i, w in enumerate(core):
        idx = i + 1
        if idx in seen: continue
        orb = sorted({word_to_idx[apply_g_word(w, 6, p, r)] for p, r in G})
        for x in orb: seen.add(x)
        orbits.append(orb)
    print(f"[orbits] total={len(orbits)} (1 border + {len(orbits)-1} core orbits), sum={sum(len(o) for o in orbits)}")
    assert len(orbits) == 78

    # Build exact full orthogonal block basis U_k^{(a)} (for a = 0..d_k-1) of shape (N, m_k)!
    # How: on each orbit O_r, form P_{k,00} = (d_k/48) sum_g R_k(g)_{0,0} Pi_r(g).
    # Its eigenvectors with eigenvalue 1 form an orthonormal basis Q_{k,r}^{(0)} of shape (|O_r|, m_{k,r}).
    # Then for a = 1..d_k-1, the exact partner columns are:
    #   Q_{k,r}^{(a)} = (d_k/48) sum_g R_k(g)_{a, 0} Pi_r(g) Q_{k,r}^{(0)}!
    # Check: by Schur orthogonality, {Q_{k,r}^{(a)}} are mutually orthonormal across ALL k, a, r,
    # and span the EXACT space R^{3217}, and transform identically under G!
    blocks = []  # for each k: dict with name, d, m, U_cols (list of d arrays of shape (N, m))
    total_dim = 0
    for k, (name, d, mats) in enumerate(irreps):
        # Collect per-orbit blocks
        orb_Q0 = []
        orb_Qa = [[] for _ in range(d)]
        m_k = 0
        for orb in orbits:
            sz = len(orb)
            local_pos = {u: j for j, u in enumerate(orb)}
            # Build permutation matrices Pi_r(g) on this orbit (just index arrays!)
            perms_r = []
            for p, r in G:
                if orb == [0]:
                    perms_r.append([0])
                else:
                    # Pi(g) e_j = e_{g(j)}
                    perms_r.append([local_pos[word_to_idx[apply_g_word(core[u - 1], 6, p, r)]] for u in orb])
            # Projection P_{k, 00}
            P00 = np.zeros((sz, sz), dtype=np.float64)
            for gi in range(48):
                c = (d / 48.0) * mats[gi][0, 0]
                if abs(c) < 1e-15: continue
                pr = perms_r[gi]
                for j in range(sz):
                    P00[pr[j], j] += c
            # P00 is symmetric idempotent -> eigenvalues are 0 or 1!
            evals, evecs = np.linalg.eigh(P00)
            keep = evals > 0.5
            mr = int(np.sum(keep))
            if mr == 0: continue
            Q0 = evecs[:, keep]  # (sz, mr)
            # Partner bases for a = 0..d-1
            for a in range(d):
                if a == 0:
                    Qa = Q0
                else:
                    Qa = np.zeros((sz, mr), dtype=np.float64)
                    for gi in range(48):
                        c = (d / 48.0) * mats[gi][a, 0]
                        if abs(c) < 1e-15: continue
                        pr = perms_r[gi]
                        # (Pi(g) Q0)[pr[j], :] += Q0[j, :]
                        for j in range(sz):
                            Qa[pr[j], :] += c * Q0[j, :]
                orb_Qa[a].append((orb, Qa))
            m_k += mr

        # Assemble full (N, m_k) matrices U_a (sparse-structured by orbit, dense array is tiny: 3217 x <=207 ~ 5 MB!)
        U_list = []
        for a in range(d):
            Ua = np.zeros((N, m_k), dtype=np.float64)
            col = 0
            for orb, Qa in orb_Qa[a]:
                mr = Qa.shape[1]
                Ua[orb, col:col+mr] = Qa
                col += mr
            U_list.append(Ua)
        blocks.append({"name": name, "d": d, "m": m_k, "U": U_list})
        total_dim += d * m_k
        print(f"  block {k:2d} ({name:3s}): d={d}, m={m_k:3d}, d*m={d*m_k:3d}")

    assert total_dim == N, f"Total dim {total_dim} != {N}"
    # Verify global orthogonality U^T U = I_N and exact diagonalization of adjacency matrix A!
    U_full = np.hstack([Ua for blk in blocks for Ua in blk["U"]])
    orth_err = np.max(np.abs(U_full.T @ U_full - np.eye(N)))
    print(f"[verify] U_full shape={U_full.shape}, ||U^T U - I||_inf = {orth_err:.2e} ({time.time()-t0:.2f}s)")
    assert orth_err < 1e-13

    # Build adjacency matrix A of G_6^core (padded with 0 border) and check off-block Leakage == 0!
    sub_to_v = defaultdict(list)
    for i, b in enumerate(core_balls):
        for s in b: sub_to_v[s].append(i + 1)
    A = np.zeros((N, N), dtype=np.float64)
    for vs in sub_to_v.values():
        idx = np.array(vs, dtype=np.int32)
        A[np.ix_(idx, idx)] = 1.0
    np.fill_diagonal(A, 0.0)
    # Check ||A||_F^2 == sum_k d_k ||U_k^(0)^T A U_k^(0)||_F^2!
    frob_A = np.sum(A * A)
    frob_blks = 0.0
    for blk in blocks:
        B = blk["U"][0].T @ (A @ blk["U"][0])
        frob_blks += blk["d"] * np.sum(B * B)
    print(f"[verify] Frobenius check on G_6 adjacency: full={frob_A:.1f}, blocks={frob_blks:.1f}, diff={abs(frob_A-frob_blks):.2e}")
    assert abs(frob_A - frob_blks) < 1e-6
    print("SUCCESS: Exact 10-block S_4 x C_2 irrep decomposition verified to machine precision!")

if __name__ == "__main__":
    build_block_basis()
