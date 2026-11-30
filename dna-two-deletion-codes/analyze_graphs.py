#!/usr/bin/env python3
"""Analyze 2-deletion conflict graphs G_n for n=5, 6, 7: lossless reduction, symmetries, and orbits."""
import itertools
import time
from collections import defaultdict

ALPH = "ACGT"

def subseqs_2del(word_int, n):
    """Return sorted tuple of distinct (n-2)-mer integer codes obtained by deleting 2 chars."""
    # Extract digits base 4
    d = [(word_int >> (2 * (n - 1 - i))) & 3 for i in range(n)]
    subs = set()
    for i in range(n):
        for j in range(i + 1, n):
            val = 0
            for k in range(n):
                if k != i and k != j:
                    val = (val << 2) | d[k]
            subs.add(val)
    return frozenset(subs)

def word_str(w, n):
    return "".join(ALPH[(w >> (2 * (n - 1 - i))) & 3] for i in range(n))

def analyze(n):
    t0 = time.time()
    N = 4 ** n
    balls = [subseqs_2del(w, n) for w in range(N)]
    ball_sizes = defaultdict(int)
    for b in balls:
        ball_sizes[len(b)] += 1
    print(f"=== n={n} (N={N}, 4^(n-2)={4**(n-2)} subseqs) ===")
    print(f"Ball size distribution: {dict(sorted(ball_sizes.items()))}")

    # Group by exact ball (twin reduction)
    by_ball = defaultdict(list)
    for w, b in enumerate(balls):
        by_ball[b].append(w)
    print(f"Distinct 2-deletion balls: {len(by_ball)} (twins collapsed: {N - len(by_ball)})")

    # Subset dominance reduction: if B(u) subseteq B(v) for u != v, then v is dominated by u!
    # Because any valid code containing v can replace v with u without creating any new collision.
    # Let's check both strict subset and equal balls (for equal balls, keep one canonical rep;
    # wait: for symmetry preservation, we must be careful if a twin pair exists! Does any twin pair exist?)
    twin_groups = [ws for ws in by_ball.values() if len(ws) > 1]
    print(f"Twin groups (identical balls): {len(twin_groups)}")
    if twin_groups:
        print(f"  Example twin group: {[word_str(w, n) for w in twin_groups[0]]}")

    # Inverted index from subseq to words
    sub_to_words = defaultdict(list)
    for w, b in enumerate(balls):
        for s in b:
            sub_to_words[s].append(w)

    # Find strict subset-dominated vertices: v is dominated if exists u with B(u) < B(v)
    # To check fast: for each u, intersect sub_to_words[s] over s in B(u).
    # Actually even faster: iterate u in order of |B(u)|; if u is already dominated, skip (transitivity).
    dominated = [False] * N
    # Sort by ball size ascending
    order = sorted(range(N), key=lambda w: len(balls[w]))
    # Convert sub_to_words to sets
    sub_sets = {s: set(ws) for s, ws in sub_to_words.items()}
    for u in order:
        if dominated[u]:
            continue
        bu = balls[u]
        # intersect sets for s in bu
        it = iter(bu)
        cand = set(sub_sets[next(it)])
        for s in it:
            cand &= sub_sets[s]
            if len(cand) <= 1:
                break
        for v in cand:
            if v != u and len(balls[v]) > len(bu):
                dominated[v] = True
            elif v > u and len(balls[v]) == len(bu):
                # identical ball -> twin! (keep note separately)
                pass

    kept = [w for w in range(N) if not dominated[w]]
    print(f"After strict subset-dominance (symmetry-preserving!): {len(kept)} vertices kept ({N - len(kept)} strictly dominated)")

    # Check S_4 x C_2 orbits on kept
    perms = list(itertools.permutations(range(4)))
    def apply_g(w, perm, rev):
        d = [(w >> (2 * (n - 1 - i))) & 3 for i in range(n)]
        if rev:
            d = d[::-1]
        val = 0
        for x in d:
            val = (val << 2) | perm[x]
        return val

    kept_set = set(kept)
    seen = set()
    orbits = []
    for w in kept:
        if w in seen:
            continue
        orb = set()
        for p in perms:
            for rev in (0, 1):
                orb.add(apply_g(w, p, rev))
        assert orb.issubset(kept_set), "Dominance was not G-invariant!"
        seen |= orb
        orbits.append((min(orb), len(orb), len(balls[min(orb)])))
    print(f"S_4 x C_2 orbits on reduced graph: {len(orbits)} (time {time.time()-t0:.2f}s)")
    if n <= 6:
        # Print smallest orbits
        orbits_sorted = sorted(orbits, key=lambda x: (x[2], x[1], x[0]))
        print("Smallest ball-size orbits (rep, orb_size, ball_size):")
        for rep, osz, bsz in orbits_sorted[:15]:
            print(f"  {word_str(rep, n)}: orb={osz}, |B|={bsz}")

if __name__ == "__main__":
    analyze(5)
    analyze(6)
    analyze(7)
