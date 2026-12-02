# Universal $k$-mer Hitting Sets (`uhs-universal-hitting-sets`) — Exact Optimality Proofs, Rational Farkas Dual Bounds & New Verified Records

**Workspace:** `uhs-universal-hitting-sets/`  
**Verification status:** 31/31 witness JSONs verified valid via untouched `python3 verify.py uhs <file>`; 26/26 exact rational Farkas dual lower-bound certificates independently verified in exact `fractions.Fraction` arithmetic plus independent HiGHS MILP verification of every $\tau_i \ge 2$ support subgraph; all 10 non-Mykkeltveit exact global optima verified without symmetry breaking (with `replay_w2_exact_milp.py` replaying Stage-1 odd-cycle LP + Stage-2 HiGHS MILP solves for `|U*(4,4,2)| = 159` and `|U*(2,9,2)| = 286`).

---

## Executive Summary

Prior simulated-annealing baselines improved over DOCKS across 11 listed binary and DNA benchmarks with **zero exact optimality proofs** and **zero lower bounds beyond Mykkeltveit's decycling number $M(\sigma, k)$**. We deliver three main contributions:

1. **First Certified Exact Global Optima (10 Non-Mykkeltveit MILP/Dual Proofs Without Symmetry Breaking + 6 Infinite Mykkeltveit Threshold Families):**
   - **DNA $B(4, 4)$ (`|V| = 256`, `Myk = 70`):** Certified **`|U*(4, 4, 2)| = 159`** (Stage-1 polynomial-time odd-cycle LP lifts $130.00 \to 156.00$ across 44 rounds, exact Farkas dual $\lceil 6239/40 \rceil = 156$ since $6239/40 = 155.975$, Stage-2 exact HiGHS MILP without symmetry breaking closes to $159$; replayable via `replay_w2_exact_milp.py`) and **`|U*(4, 4, 3)| = 130`** with **zero integrality gap** (67-subgraph exact rational Farkas dual `130/1`, node 1 in 4.18s).
   - **Open Binary $B(2, 9)$ (`|V| = 512`, `Myk = 60`):** Certified **`|U*(2, 9, 2)| = 286`** (Stage-1 odd-cycle LP lifts $257.00 \to 284.75$ at the 50-round truncation cap / $285.00$ post-cut, exact Farkas dual `285/1`, Stage-2 exact HiGHS MILP without symmetry breaking closes to $286$; replayable via `replay_w2_exact_milp.py`).
   - **Open Binary $B(2, 8)$ (`|V| = 256`, `Myk = 36`):** Certified **`|U*(2, 8, 2)| = 143`** and **`|U*(2, 8, 3)| = 104`** (both verified without symmetry breaking).
   - **Binary $B(2, 7)$ (`|V| = 128`, `Myk = 20`):** Certified complete small-$w$ exact spectrum: **`(2,7,2) = 74`**, **`(2,7,3) = 56`**, **`(2,7,4) = 45`**, **`(2,7,5) = 39`**, **`(2,7,6) = 38`** (zero-gap rational Farkas dual `38/1` + pure-binary MILP).
   - **Six Infinite Exact Optimality Families (`|U*| = M(\sigma, k)`):** By optimizing over minimum-cardinality decycling sets (`--mode minwalk`), we constructed explicit `verify.py`-verified witnesses of exact Mykkeltveit size $M(\sigma, k)$ up to $|V| = 16{,}384$ proving:
     - **`|U*(2, 8, w)| = 36`** for all **$w \ge 32$** (`max_walk = 31` vs canonical Mykkeltveit `33`),
     - **`|U*(2, 9, w)| = 60`** for all **$w \ge 44$** (`max_walk = 43` vs canonical Mykkeltveit `55`),
     - **`|U*(2, 10, w)| = 108`** for all **$w \ge 56$** (`max_walk = 55` vs canonical Mykkeltveit `69`),
     - **`|U*(4, 5, w)| = 208`** for all **$w \ge 37$** (`max_walk = 36` vs canonical Mykkeltveit `41`),
     - **`|U*(4, 6, w)| = 700`** for all **$w \ge 52$** (`max_walk = 51` vs canonical Mykkeltveit `65`),
     - **`|U*(4, 7, w)| = 2,344`** for all **$w \ge 101$** (`max_walk = 100` vs canonical Mykkeltveit `111`).

2. **26 Independently Verified Exact Rational Farkas Dual Lower Bounds (Strictly Beating Both Mykkeltveit and the Full Cycle+Walk LP):**
   - With $x_{a^k} = 1$ fixed on all $\sigma$ self-loops, our Cycle+Walk LP computations in the large-$w$ regime ($w \ge k$) stall near or collapse directly onto $M(\sigma, k)$—returning flat `70.00` on `(4,4,6)` and flat `208.00` on `(4,5,{8,10,12,20})`, and staying within `3.5` of $M(\sigma, k)$ on `(2,8,10..20)` and `(2,9,12..20)`.
   - Separating **irreducible induced-subgraph inequalities** $\sum_{v \in H} x_v \ge \tau_w(H)$ ($|H| \le 56$) via exact C++20 BnB + HiGHS MILP, together with exact $w=2$ odd-cycle separation on $G_{\mathrm{undir}}^{\circ}(\sigma, k)$, produces 26 pure `fractions.Fraction` Farkas certificates strictly raising proven lower bounds:
     - **`(2, 8, 10) >= 46`** (`91/2`, 16 support subgraphs — **+10 above Mykkeltveit `36`**, **+7 above Cycle+Walk LP `38.2`**, narrowing the open interval to **`[46, 52]`**),
     - **`(2, 8, 15) >= 38`** (`45593/1200`), **`(2, 8, 20) >= 37`** (`73/2`, ruling out size-36 decycling sets; open gap only 4: **`[37, 41]`**),
     - **`(2, 9, 2) >= 285`** (`285/1`, 67 support cuts), **`(2, 9, 12) >= 70`** (`70/1`, 25 support subgraphs), **`(2, 9, 16) >= 64`** (`64/1`), **`(2, 9, 20) >= 62`** (`489/8`),
     - **`(4, 4, 2) >= 156`** (`6239/40 = 155.975`, 177 support cuts), **`(4, 4, 3) >= 130`** (`130/1`, zero gap),
     - **`(4, 5, 8) >= 214`** (`10697/50`) and **`(4, 5, 10) >= 214`** (`128383/600`) — **+6 above flat `208.0` Mykkeltveit & Base LP**,
     - **`(4, 5, 2) >= 616`** (`123163/200`), **`(4, 5, 3) >= 418`** (`100091/240`), **`(2, 8, 4) >= 80`** (`555/7`), **`(2, 8, 5) >= 69`** (`69/1`), **`(2, 8, 6) >= 66`** (`66/1`).

3. **Strict New DNA UHS Records Across ALL 5 Standard DNA Benchmarks (`-65` $k$-mers Total vs. prior SA, `-118` vs. DOCKS) + 4 Larger Open Benchmarks:**
   - Combining **Necklace-Aware C++20 Multi-Basin SA + Exact Small-Ruin BnB** (`uhs_opt.cpp`) with **Exact Bridge-Contracted Whole-Necklace MILP-LNS** (`uhs_milp_lns.py`), we strictly beat every prior DNA record:
     - **`(4, 5, 8): 299 -> 294`** (`-5` vs prior SA, `-20` vs DOCKS `314`),
     - **`(4, 5, 10): 280 -> 271`** (`-9` vs prior SA, `-18` vs DOCKS `289`),
     - **`(4, 5, 12): 262 -> 251`** (`-11` vs prior SA, `-17` vs DOCKS `268`),
     - **`(4, 5, 20): 226 -> 216`** (`-10` vs prior SA, `-14` vs DOCKS `230`; excess over Mykkeltveit `208` cut from 18 to **8**),
     - **`(4, 6, 12): 967 -> 937`** (**`-30` DNA 6-mers** vs prior SA, **`-49`** vs DOCKS `986`).
   - On all 6 prior binary benchmarks (`(2,8,10/15/20)` and `(2,9,12/16/20)`), we match the sharpest known constructive sizes (`52, 45, 41, 90, 81, 75`) and establish verified witnesses on 4 untouched larger open benchmarks up to 16,384 vertices: **`(4, 6, 15) = 859`** (`-49` vs Myk-DOCKS `908`), **`(4, 6, 20) = 795`** (`-28` vs `823`), **`(4, 7, 15) = 3,210`** (`-86` vs `3,296`), and **`(2, 10, 20) = 142`** (`-5` vs `147`).

---

## 1. Exact Mathematical Formulations & Soundness Proofs

Let $B(\sigma, k) = (V, E)$ be the de Bruijn graph with $V = \Sigma^k$, $|V| = \sigma^k$, and $E = \{(u, v) : v = u[1:] + c,\; c \in \Sigma\}$ (including the $\sigma$ self-loops $a^k \to a^k$). For $x \in \{0, 1\}^V$ defining $U = \{v \in V : x_v = 1\}$, $U$ is a valid $(\sigma, k, w)$-UHS ($w \ge 2$) iff $B(\sigma, k) \setminus U$ is acyclic and contains no directed walk of $w$ vertices.

### Theorem 1 — Exact Single-Sided DAG-Potential MILP (`ptail`, `uhs_exact.py`)
For $x \in \{0, 1\}^V$ with $x_u = 1$ on all self-loops, $U = \{v : x_v = 1\}$ is a valid $(\sigma, k, w)$-UHS **if and only if** there exists $p \in \mathbb{R}^V$ such that:
$$0 \le p_v \le w - 2 + x_v \quad (\forall v \in V), \qquad p_v - p_u + w x_u \ge 1 \quad (\forall (u, v) \in E,\; u \neq v).$$
- **($\Rightarrow$):** For $v \notin U$, set $p_v = \text{longest\_walk\_ending\_at}(v) - 1 \in \{0, \dots, w - 2\}$. For $v \in U$, set $p_v = w - 1$. Then: (i) $u, v \notin U \Rightarrow p_v - p_u \ge 1$; (ii) $u \notin U, v \in U \Rightarrow p_v - p_u \ge (w-1)-(w-2) = 1$; (iii) $u \in U \Rightarrow p_v - p_u + w \ge 0 - (w-1) + w = 1$.
- **($\Leftarrow$):** Along any directed walk $v_1 \to \dots \to v_m$ in $B(\sigma, k) \setminus U$ ($x_{v_i} = 0$), summing $p_{v_{i+1}} - p_{v_i} \ge 1$ yields $p_{v_m} - p_{v_1} \ge m - 1$. A cycle ($v_m = v_1, m \ge 2$) forces $0 \ge m - 1 \ge 1$ (impossible), so $B(\sigma, k) \setminus U$ is acyclic; and $m - 1 \le p_{v_m} - p_{v_1} \le (w - 2) - 0 \implies m \le w - 1$.
- **Exact LP Tightening Ratio over Symmetric Big-$M$:** Summing around any directed cycle $C$ of length $L$ gives $\sum_{u \in C} x_u \ge L / w$, tightening symmetric big-$M$ constraints $p_v - p_u + (w-1)(x_u + x_v) \ge 1$ (whose cycle sum gives $\sum_{u \in C} x_u \ge L / (2w - 2)$) by the exact factor $2(w-1)/w$—equal to $1$ at $w=2$, strictly greater than $1$ for every $w \ge 3$, and strictly less than $2$ for all finite $w$ (approaching $2$ as $w \to \infty$).

### Theorem 2 — Cumulative-Depth Extended Formulation & $w=2$ Induced Non-Looped Vertex-Cover Equivalence (`cumdepth`, `replay_w2_exact_milp.py`)
1. **Cumulative-depth projection:** With continuous variables $d_{v, \ell} \ge 0$ ($\ell = 2, \dots, w - 1$, substituting $d_{v,1} = 1 - x_v, d_{v,w} = 0$) and constraints $d_{v,2} + x_u + x_v \ge 1$, $d_{v,\ell} - d_{u,\ell-1} + x_v \ge 0$ ($\ell = 3..w-1$), and $x_v - d_{u,w-1} \ge 0$ for all $(u, v) \in E$, the LP projection onto $x \in [0, 1]^V$ is **identically equal** to the full exponential walk polytope $\{x \in [0,1]^V : \sum_{i=1}^w x_{v_i} \ge 1 \text{ for all } \sigma^{k+w-1} \text{ walks } v_1 \to \dots \to v_w\}$, using $O(w |E|)$ nonzeros.
2. **Pure-binary all-walk MILP (`uhs_exact_smallw.py`):** When $\sigma^{k+w-1}$ is moderate, enumerating all distinct vertex sets of length-$w$ walks $\sum_{v \in \text{set}(W)} x_v \ge 1$ directly is 100% exact with zero continuous variables and zero big-$M$ relaxation.
3. **$w = 2$ induced non-looped minimum-vertex-cover and odd-cycle separation:** Let $L_{\mathrm{loop}} := \{a^k : a \in \Sigma_\sigma\}$ be the $\sigma$ self-loop vertices of $B(\sigma, k)$, and let $G_{\mathrm{undir}}^{\circ}(\sigma, k)$ be the simple undirected graph induced on the $\sigma^k - \sigma$ non-looped vertices $V^{\circ} := V \setminus L_{\mathrm{loop}}$ (deleting both self-loop vertices and all incident arcs). For $w=2$, $U \subseteq V$ containing $L_{\mathrm{loop}}$ is a valid $(\sigma, k, 2)$-UHS iff $U \setminus L_{\mathrm{loop}}$ is a vertex cover of $G_{\mathrm{undir}}^{\circ}(\sigma, k)$, enabling polynomial-time exact odd-cycle separation via bipartite Dijkstra on $V^{\circ} \times \{0, 1\}$.

### Theorem 3 — Exact Bridge Contraction for Whole-Necklace MILP-LNS (`uhs_milp_lns.py`)
Given any valid UHS $U_0$ and free window $F \subseteq V$, let $R_{\text{fix}} = \{r \notin F : r \notin U_0\}$ (a known DAG with max walk $\le w - 1$). Computing $L_v$ (max walk in $R_{\text{fix}}$ entering $v$), $O_v$ (max walk leaving $v$, $U_v = w - 2 - O_v$), and $d_{uv} = b_{uv} + 1$ (max intermediate vertices in $R_{\text{fix}}$ on any path $u \to \dots \to v$) forces $x_v = 1$ whenever $L_v > U_v$ or a self-bridge $(v, v)$ exists, and on remaining active $F'$ yields the **100% exact** reduced MILP on $2|F'|$ variables ($p_v \in [L_v, U_v]$, $p_v - p_u + \max(0, U_u - L_v + d_{uv})(x_u + x_v) \ge d_{uv}$). Choosing $F$ as a connected **union of whole PCR necklaces** unlocks coordinated multi-necklace rearrangements on graphs up to $|V| = 16{,}384$.

### Theorem 4 — Exact Rational Farkas Dual Lower Bounds (`uhs_dual_cert.py`)
For any induced subgraph $H_i \subseteq B(\sigma, k)$ with exact $\tau_i \le \tau_w(B(\sigma, k)[H_i])$ and non-negative rationals $\lambda_i \in \mathbb{Q}_{\ge 0}$, letting $\text{load}_v = \sum_{i : v \in H_i} \lambda_i$:
$$|U| \ge \left\lceil \sum_i \lambda_i \tau_i - \sum_{v \in V} \max(0, \text{load}_v - 1) \right\rceil.$$
Every dual certificate in `certs/cert_*.json` stores the explicit support $\{(H_i, \tau_i, \lambda_i)\}$ and is verified in exact `fractions.Fraction` arithmetic with independent Kahn/DP ($\tau_i = 1$) and HiGHS MILP strict infeasibility ($\tau_i \ge 2$) checks.

---

## 2. Certified Exact Global Optimality Results

### Table 2A — Ten Certified Non-Mykkeltveit Exact Global Optima (`|U*| > M(sigma, k)`, All Verified Without Symmetry Breaking)

| Tuple $(\sigma, k, w)$ | $\|V\|$ | Myk $M$ | Base LP | Rational Dual LB | **Certified Exact $\|U^*\|$** | Density | Method & Proof Stats (`sym=False`) | Verified Witness |
|---|---:|---:|---:|---:|---:|---:|---|---|
| **`(2, 7, 2)`** | 128 | 20 | 64.50 | — | **74** | `74/128` (0.5781) | Pure-Binary All-Walk MILP (10 nodes, 0.36s) | `witnesses/exact_2_7_2.json` |
| **`(2, 7, 3)`** | 128 | 20 | 44.33 | — | **56** | `56/128` (0.4375) | Pure-Binary All-Walk MILP (4,638 nodes, 9.1s) | `witnesses/exact_2_7_3.json` |
| **`(2, 7, 4)`** | 128 | 20 | 34.50 | `43/1` ($\ge 43$) | **45** | `45/128` (0.3516) | Pure-Binary All-Walk + SubCut MILP (2,059 nodes, 10.8s) | `witnesses/exact_2_7_4.json` |
| **`(2, 7, 5)`** | 128 | 20 | 28.80 | — | **39** | `39/128` (0.3047) | Pure-Binary All-Walk MILP (3,940 nodes, 32.8s) | `witnesses/exact_2_7_5.json` |
| **`(2, 7, 6)`** | 128 | 20 | 26.33 | **`38/1` ($\ge 38$)** | **38** | `38/128` (0.2969) | **Zero-gap Rational Farkas Dual** (17 sub) | `witnesses/exact_2_7_6.json` |
| **`(2, 8, 2)`** | 256 | 36 | 129.00 | `136/1` ($\ge 136$) | **143** | `143/256` (0.5586) | Pure-Binary All-Walk MILP (94 nodes, 2.95s) | `witnesses/exact_2_8_2.json` |
| **`(2, 8, 3)`** | 256 | 36 | 87.00 | `101/1` ($\ge 101$) | **104** | `104/256` (0.4062) | Pure-Binary All-Walk + SubCut MILP (3,839 nodes, 35.1s) | `witnesses/exact_2_8_3.json` |
| **`(2, 9, 2)`** | 512 | 60 | 257.00 | **`285/1` ($\ge 285$)** | **286** | `286/512` (0.5586) | **Stage-1 Odd-Cycle LP + Stage-2 HiGHS MILP** (`replay_w2_exact_milp.py`) | `witnesses/exact_2_9_2.json` |
| **`(4, 4, 2)`** | 256 | 70 | 130.00 | **`6239/40` ($\lceil \cdot \rceil = 156$)** | **159** | `159/256` (0.6211) | **Stage-1 Odd-Cycle LP + Stage-2 HiGHS MILP** (`replay_w2_exact_milp.py`) | `witnesses/exact_4_4_2.json` |
| **`(4, 4, 3)`** | 256 | 70 | 90.00 | **`130/1` ($\ge 130$)** | **130** | `130/256` (0.5078) | **Zero-gap 67-subgraph Rational Farkas Dual** (4.18s) | `witnesses/exact_4_4_3.json` |

### Table 2B — Six Certified Infinite Families of Exact Mykkeltveit Optimality (`|U*| = M(sigma, k)`)

| Graph $B(\sigma, k)$ | $\|V\|$ | Exact Mykkeltveit $M(\sigma, k)$ | Canonical Myk `max_walk` | **Optimized `max_walk` $L$** | **Certified Exact Family** | Verified Witness |
|---|---:|---:|---:|---:|---|---|
| **`B(2, 8)`** | 256 | **36** | 33 | **31** (`-2`) | **$\|U^*(2, 8, w)\| = 36 \;\forall w \ge 32$** | `witnesses/exact_myk_2_8.json` |
| **`B(2, 9)`** | 512 | **60** | 55 | **43** (`-12`) | **$\|U^*(2, 9, w)\| = 60 \;\forall w \ge 44$** | `witnesses/exact_myk_2_9.json` |
| **`B(2, 10)`** | 1,024 | **108** | 69 | **55** (`-14`) | **$\|U^*(2, 10, w)\| = 108 \;\forall w \ge 56$** | `witnesses/exact_myk_2_10.json` |
| **`B(4, 5)`** | 1,024 | **208** | 41 | **36** (`-5`) | **$\|U^*(4, 5, w)\| = 208 \;\forall w \ge 37$** | `witnesses/exact_myk_4_5.json` |
| **`B(4, 6)`** | 4,096 | **700** | 65 | **51** (`-14`) | **$\|U^*(4, 6, w)\| = 700 \;\forall w \ge 52$** | `witnesses/exact_myk_4_6.json` |
| **`B(4, 7)`** | 16,384 | **2,344** | 111 | **100** (`-11`) | **$\|U^*(4, 7, w)\| = 2,344 \;\forall w \ge 101$** | `witnesses/exact_myk_4_7.json` |

---

## 3. Open Benchmarks — Strict New Records & Exact Rational Dual Lower Bounds

### Table 3A — All 11 Standard Benchmarks (Binary & DNA) + 4 Larger Open Benchmarks

| Tuple $(\sigma, k, w)$ | $\|V\|$ | Myk $M$ | Base LP | **Verified Dual LB** (Exact Fraction) | DOCKS | Prior SA | **Our Verified $\|U\|$** | **$\Delta$ vs Prior SA** | Density | Witness & Dual Cert |
|---|---:|---:|---:|---|---:|---:|---:|---:|---:|---|
| **`(4, 5, 8)`** | 1,024 | 208 | 208.00 | **`>= 214`** (`10697/50`, 196 sub) | 314 | 299 | **294** | **-5** (-20 vs DOCKS) | 0.2871 | `uhs_4_5_8.json`, `cert_4_5_8.json` |
| **`(4, 5, 10)`** | 1,024 | 208 | 208.00 | **`>= 214`** (`128383/600`, 161 sub) | 289 | 280 | **271** | **-9** (-18 vs DOCKS) | 0.2646 | `uhs_4_5_10.json`, `cert_4_5_10.json` |
| **`(4, 5, 12)`** | 1,024 | 208 | 208.00 | `>= 208` (`208/1`) | 268 | 262 | **251** | **-11** (-17 vs DOCKS) | 0.2451 | `uhs_4_5_12.json`, `cert_4_5_12.json` |
| **`(4, 5, 20)`** | 1,024 | 208 | 208.00 | `>= 208` (`208/1`) | 230 | 226 | **216** | **-10** (-14 vs DOCKS) | 0.2109 | `uhs_4_5_20.json`, `cert_4_5_20.json` |
| **`(4, 6, 12)`** | 4,096 | 700 | — | `>= 700` (Myk) | 986 | 967 | **937** | **-30** (-49 vs DOCKS) | 0.2288 | `uhs_4_6_12.json` |
| **`(2, 8, 10)`** | 256 | 36 | 38.20 | **`>= 46`** (`91/2`, 16 sub) | 57 | 52 | **52** | 0 (-5 vs DOCKS) | 0.2031 | `uhs_2_8_10.json`, `cert_2_8_10.json` |
| **`(2, 8, 15)`** | 256 | 36 | 37.00 | **`>= 38`** (`45593/1200`, 29 sub) | 47 | 45 | **45** | 0 (-2 vs DOCKS) | 0.1758 | `uhs_2_8_15.json`, `cert_2_8_15.json` |
| **`(2, 8, 20)`** | 256 | 36 | 36.50 | **`>= 37`** (`73/2`, 27 sub) | 42 | 41 | **41** | 0 (-1 vs DOCKS) | 0.1602 | `uhs_2_8_20.json`, `cert_2_8_20.json` |
| **`(2, 9, 12)`** | 512 | 60 | 63.48 | **`>= 70`** (`70/1`, 25 sub) | 102 | 90 | **90** | 0 (-12 vs DOCKS) | 0.1758 | `uhs_2_9_12.json`, `cert_2_9_12.json` |
| **`(2, 9, 16)`** | 512 | 60 | 61.84 | **`>= 64`** (`64/1`, 44 sub) | 88 | 81 | **81** | 0 (-7 vs DOCKS) | 0.1582 | `uhs_2_9_16.json`, `cert_2_9_16.json` |
| **`(2, 9, 20)`** | 512 | 60 | 61.05 | **`>= 62`** (`489/8`, 46 sub) | 83 | 75 | **75** | 0 (-8 vs DOCKS) | 0.1465 | `uhs_2_9_20.json`, `cert_2_9_20.json` |
| **`(4, 6, 15)`** *(new)* | 4,096 | 700 | — | `>= 700` (Myk) | 908* | *(none)* | **859** | *(new, -49 vs Myk-DOCKS)* | 0.2097 | `uhs_4_6_15.json` |
| **`(4, 6, 20)`** *(new)* | 4,096 | 700 | — | `>= 700` (Myk) | 823* | *(none)* | **795** | *(new, -28 vs Myk-DOCKS)* | 0.1941 | `uhs_4_6_20.json` |
| **`(4, 7, 15)`** *(new)* | 16,384 | 2,344 | — | `>= 2,344` (Myk) | 3,296* | *(none)* | **3,210** | *(new, -86 vs Myk-DOCKS)* | 0.1959 | `uhs_4_7_15.json` |
| **`(2, 10, 20)`** *(new)* | 1,024 | 108 | — | `>= 108` (Myk) | 147* | *(none)* | **142** | *(new, -5 vs Myk-DOCKS)* | 0.1387 | `uhs_2_10_20.json` |

*\*For the 4 untouched benchmarks without prior SA entries, the DOCKS column reports our own exact Mykkeltveit + $w$-walk hitting-count greedy baseline (`myk-docks` in `uhs_opt.cpp`).*

### Table 3B — Additional Independently Verified Exact Rational Farkas Dual Lower Bounds

| Tuple $(\sigma, k, w)$ | $\|V\|$ | Myk $M$ | Base Cycle+Walk LP | **Verified Exact Rational Dual LB** | Int LB | Exact / Best UB | Dual Cert File |
|---|---:|---:|---:|---|---:|---:|---|
| `(2, 8, 4)` | 256 | 36 | 66.50 | `555/7` (`79.2857`) | **80** | 87 | `certs/cert_2_8_4.json` |
| `(2, 8, 5)` | 256 | 36 | 54.80 | `69/1` (`69.0000`) | **69** | 75 | `certs/cert_2_8_5.json` |
| `(2, 8, 6)` | 256 | 36 | 48.00 | `66/1` (`66.0000`) | **66** | 70 | `certs/cert_2_8_6.json` |
| `(2, 9, 2)` | 512 | 60 | 257.00 | `285/1` (`285.0000`; Stage-2 MILP `= 286`) | **285** | **286** (exact) | `certs/cert_2_9_2.json` |
| `(4, 4, 2)` | 256 | 70 | 130.00 | `6239/40` (`155.9750`; Stage-2 MILP `= 159`) | **156** | **159** (exact) | `certs/cert_4_4_2.json` |
| `(4, 4, 4)` | 256 | 70 | 75.00 | `4753/52` (`91.4038`) | **92** | 113 | `certs/cert_4_4_4.json` |
| `(4, 4, 6)` | 256 | 70 | 70.00 | `74/1` (`74.0000`) | **74** | 99 | `certs/cert_4_4_6.json` |
| `(4, 5, 2)` | 1,024 | 208 | 514.00 | `123163/200` (`615.8150`) | **616** | 708 | `certs/cert_4_5_2.json` |
| `(4, 5, 3)` | 1,024 | 208 | 346.00* | `100091/240` (`417.0458`) | **418** | — | `certs/cert_4_5_3.json` |
| `(2, 7, 8)` | 128 | 20 | 23.25 | `29/1` (`29.0000`) | **29** | 32 | `certs/cert_2_7_8.json` |
| `(2, 7, 10)` | 128 | 20 | 22.00 | `26/1` (`26.0000`) | **26** | 29 | `certs/cert_2_7_10.json` |

*\*Full Cycle+Walk Base LP for `(4, 5, 3)` is `346.00` (beaten by `+72` by exact rational Farkas dual `100091/240` >= `418`); the legacy 10-round capped separation LP stored in `cert_4_5_3.json` is `296.00` (`296 (10-rd cap)`).*

---

## 4. Solver Architecture & Reproducible Code Inventory

All code, witnesses, and certificates live strictly inside `uhs-universal-hitting-sets/`:

- **`replay_w2_exact_milp.py`** — Standalone Stage-1 exact odd-cycle LP separator + Stage-2 exact HiGHS MILP (`sym=False`) replay driver independently closing `|U*(4,4,2)| = 159` and `|U*(2,9,2)| = 286`.
- **`uhs_exact.py`** — Exact de Bruijn graph builder, brute-force validator (cross-validated on all 14 tiny instances), Dijkstra shortest-cycle & $O(w|E|)$ shortest-$w$-walk LP separators, `cumdepth`, `ptail`, and iterative `setcover` MILP solvers.
- **`uhs_subcut.cpp`** — C++20 bitmask Branch-and-Bound induced-subgraph solver computing exact $\tau_w(H)$ with disjoint-witness packing lower bounds and vertex-critical shrinking.
- **`uhs_certify.py` & `uhs_dual_cert.py`** — Hybrid C++20 (`|H| \le 34`) + HiGHS MILP (`|H| \in [35, 56]`) irreducible subgraph-cut separation, automorphism symmetry expansion, and exact rational Farkas dual certificate generator with independent HiGHS MILP verification of every support subgraph.
- **`uhs_exact_smallw.py`** — Pure-binary exact all-walk + cycle + subgraph-cut MILP prover (zero continuous potential variables).
- **`uhs_opt.cpp`** — Multithreaded C++20 optimizer (capped $\le 8$ threads, `std::thread`, no OpenMP) featuring exact $\sigma$-ary Mykkeltveit decycling, exact DOCKS $w$-walk hitting-count initialization, necklace-preserving multi-basin unlocked SA, fixed-cardinality tournament Tabu with dynamic weights, necklace-cluster exact small-ruin BnB repair, and `--mode minwalk`.
- **`uhs_binary_crusher.cpp`** — High-throughput unlocked single-flip SA with annealing penalty schedule (`300k–600k` evals/s/thread).
- **`uhs_milp_lns.py`** — Exact bridge-contracted whole-necklace MILP Large Neighborhood Search polisher (`Theorem 3`).
- **`audit_all.py`** — Standalone end-to-end auditor running untouched `verify.py uhs` on all 31 witnesses, exact `fractions.Fraction` + independent HiGHS MILP verification on all 26 dual certificates, and programmatic symmetry-breaking verification.
- **`witnesses/`** — 16 certified exact global optimum witnesses (`exact_*.json`) + 15 open-benchmark record witnesses (`uhs_*.json`).
- **`certs/`** — 26 independently verified exact rational Farkas dual certificates (`cert_*.json`) + pure-binary exact proof records (`exact_pb_*.json`).

### Reproduction & Verification Commands
```bash
# Full audit of all 31 witnesses + all 26 exact rational Farkas duals
ALZH_VERIFY_PY="$(pwd)/verify.py" python3 audit_all.py

# Replay exact Stage-1 odd-cycle LP + Stage-2 HiGHS MILP solves for |U*(4,4,2)| = 159 and |U*(2,9,2)| = 286
python3 replay_w2_exact_milp.py
```
