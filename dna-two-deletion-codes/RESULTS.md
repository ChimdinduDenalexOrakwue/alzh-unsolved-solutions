# Computational & Semidefinite Bounds for Quaternary Two-Deletion-Correcting Codes (`dna-two-deletion-codes`)

All results below are strictly local, self-contained, and independently verified using untouched `python3 verify.py deletion_code <file>` for every constructive codebook and zero-trust float64 Cholesky + Gershgorin positive-definiteness verifiers for every dual upper bound.

---

## 1. Summary Table (Prior Desk Baseline vs. New Verified Results)

| Length $n$ | Prior Desk Baseline (`@cli-ed2d`) | New Verified Lower Bound $D_4(n,2) \ge$ | Redundancy $n - \log_4 |C|$ | New Verified Upper Bound $D_4(n,2) \le$ | Status / Improvement | Witness / Proof Artifacts |
|---:|---|---:|---:|---|---|---|
| **$5$** | $= 12$ (exact) | **$12$** | `3.2075` | $= 12$ | Matches exact optimum | `witness_n5.json` |
| **$6$** | $\in [28, 31]$ (SDP $\le 31.4195$) | **$28$** | `3.5963` | **$\le 30$** (`30.960197`) | **GAP NARROWED `[28, 31] -> [28, 30]`!** (Global SDP also tightened to `31.3313`.) | `witness_n6.json`, `verify_n6_le30.py`, `prove_n6_le30.cpp`, `sdp_cert_n6_m{0..3}.npz`, `proof_n6_m*.json` |
| **$7$** | $\in [64, 87]$ ($A_4$-restricted; LP $\le 87.65$) | **$64$** | `4.0000` | **$\le 86$** (`86.601765`) | **UPPER BOUND TIGHTENED `<= 87 -> <= 86`!** (+11 distinct symmetry families hitting 64; minimal 5-mer footprint `628/1020`.) | `witness_n7.json`, `verify_n7_le86.py`, `sdp_cert_n7_theta.npz` |
| **$8$** | $\in [160, 251]$ ($A_4$-restricted; greedy 137; LP $\le 251.40$) | **$162$** | `4.3301` | $\le 251$ (LP) | **STRICTLY BEATS PRIOR RECORD `160 -> 162` (+2)!** Unrestricted code discovered via `D4_diag2` $\to$ `ID` relaxation. | `witness_n8.json` |
| **$9$** | *No verified witness posted* | **$436$** | `4.6159` | $\le 765.15$ (LP on $A_4\times C_2$) | **NEW VERIFIED FIRST RECORD (`436`)!** | `witness_n9.json` |
| **$10$** | *No verified witness posted* | **$1,148$** | `4.9175` | — | **NEW VERIFIED FIRST RECORD (`1,148`)!** ($A_4 \times C_2$ `1,132` $\to$ $A_4$ `1,144` $\to$ $V_4$/`ID` `1,148`.) | `witness_n10.json` |

---

## 2. Exact Lossless Graph Reduction

For every $n \ge 5$, define the 2-deletion conflict graph $G_n$ on $\Sigma_4^n = \{A,C,G,T\}^n$ where $(u, v) \in E(G_n)$ iff their 2-deletion balls intersect: $B_2(u) \cap B_2(v) \neq \emptyset$.

1. **Monochromatic Dominance (exact):** For each base $a \in \Sigma_4$, $B_2(a^n) = \{a^{n-2}\}$. A word $w \in \Sigma_4^n$ collides with $a^n$ iff $a^{n-2} \in B_2(w)$ iff $w$ contains at least $n-2$ copies of $a$. Because $B_2(a^n)$ is a singleton, $a^n$ has closed neighborhood contained inside $N[w]$ for every such neighbor $w$, and the four monochromatic words $\{A^n, C^n, G^n, T^n\}$ are pairwise non-adjacent. Deleting all words with $\max_a \#_a(w) \ge n-2$ yields $D_4(n, 2) = 4 + \alpha(G_n^{\text{cand}})$.
2. **Strict 2-Deletion-Ball Subset Dominance (exact):** If $B_2(u) \subsetneq B_2(v)$ for $u, v \in V(G_n^{\text{cand}})$, then $N[u] \subseteq N[v]$ in $G_n^{\text{cand}}$; because strict set inclusion is acyclic, removing all strictly ball-dominated vertices $v$ preserves $\alpha$ identically, yielding the lossless core graph $G_n^{\text{core}}$ with $D_4(n, 2) = 4 + \alpha(G_n^{\text{core}})$:
   - $n = 6$: $4,096 \to 3,480 \to \mathbf{3,216}$ vertices ($1,427,394$ edges, $77$ orbits under $S_4 \times C_2$).
   - $n = 7$: $16,384 \to 15,540 \to \mathbf{15,084}$ vertices ($337$ orbits under $S_4 \times C_2$).

---

## 3. Marquee Theorem 1: Proof that $D_4(6, 2) \le 30$

**Theorem 1.** *$D_4(6, 2) \le 30$, narrowing the open interval from $[28, 31]$ to $[28, 30]$.*

### Proof Structure
Let $O_1 = \{a^3 b^3 : a \neq b \in \Sigma_4\} \subset V(G_6^{\text{core}})$. Direct verification confirms $|O_1| = 12$ and $O_1$ is an **independent set** in $G_6^{\text{core}}$ ($0$ internal edges), invariant under the full $48$-element automorphism group $G = S_4 \times C_2$ (alphabet permutations $\times$ string reversal).

Every independent set $C_{\text{core}} \subseteq V(G_6^{\text{core}})$ intersects $O_1$ in some subset $S = C_{\text{core}} \cap O_1$ of cardinality $m = |S| \in \{0, 1, \dots, 12\}$. Under $G = S_4 \times C_2$, the $2^{12} = 4,096$ subsets of $O_1$ partition into $144$ canonical isomorphism classes (verified exhaustively: $\sum_c 48 / |\operatorname{Stab}_G(S_c)| = 4,096$).

#### Case A: $m \in \{0, 1, 2, 3\}$ ($299$ subsets) — 10-Block $S_4 \times C_2$ SDP + 2,806 Elementary 4-mer Cuts
We block-diagonalize $\mathbb{R}^{1 + 3216}$ into the $10$ real orthogonal irreducible representations of $S_4 \times C_2$:
$$\mathbf{1}^+(78),\ \mathbf{1}^-(59),\ \mathbf{1}'^+(65),\ \mathbf{1}'^-(67),\ \mathbf{2}^+(142),\ \mathbf{2}^-(126),\ \mathbf{3}^+(205),\ \mathbf{3}^-(199),\ \mathbf{3}'^+(193),\ \mathbf{3}'^-(207)$$
(homomorphism error `2.22e-16`, orthogonality `4.44e-16`, Frobenius isometry error `1.16e-10`). Using $2,806$ elementary 4-mer clique valid inequalities (`lifted_4mer`: $x_u(1 - \sum_{v \in K_s} x_v) \ge 0$; `comp_lifted_4mer`: $(1 - x_u)(1 - \sum_{v \in K_s} x_v) \ge 0$; `prod_4mer`: $(1 - \sum_{v \in K_s} x_v)(1 - \sum_{w \in K_t} x_w) \ge 0$, all $252$ 4-mer cliques independently verified) solved via 2-block Woodbury-ADMM (`sdp_n6_woodbury.py`, `save_n6_m0_3_certs.py`), we extract explicit dual certificates $(S^{(m)}_0, \dots, S^{(m)}_9, \lambda^{(m)} \ge 0)$ saved in `sdp_cert_n6_m{0,1,2,3}.npz`.

For every block $B_k$, exact `float64` Cholesky factorization proves $B_k - \delta I = L_k L_k^T$ with $\delta = 10^{-8}$ and Gershgorin real-arithmetic positive-definiteness margin $\delta - \dim(B_k) \|L_k L_k^T - (B_k - \delta I)\|_\infty > 9.99 \times 10^{-9} > 0$. Using the exact fixed-$m$ identities $\sum_{u \in O_1} x_u = m$ and $\sum_{u \neq v \in O_1} x_u x_v = m(m-1)$ and absorbing every positive non-edge entry $M_{uv}^+$ into the diagonal via $x_u x_v \le \frac{1}{2}(x_u + x_v)$, we obtain:

| $m$ | Subsets Covered | Certified Upper Bound $D_4(6,2; m) \le$ | Max Cholesky Residual | Min Gershgorin PD Margin | Certificate File |
|---:|---:|---:|---:|---:|---|
| `0` | `1` | **`30.37069721`** | `2.66e-15` | `1.00e-08` | `sdp_cert_n6_m0.npz` |
| `1` | `12` | **`30.59622047`** | `3.55e-15` | `1.00e-08` | `sdp_cert_n6_m1.npz` |
| `2` | `66` | **`30.79349706`** | `2.22e-15` | `1.00e-08` | `sdp_cert_n6_m2.npz` |
| `3` | `220` | **`30.96019680`** | `2.66e-15` | `1.00e-08` | `sdp_cert_n6_m3.npz` |

*(Unbranched global bound with the same 2,806 4-mer cuts: `31.331292`, strictly improving prior `31.419455`.)*

#### Case B: $m \in \{4, 5, 6, 7, 8, 9, 10, 11, 12\}$ ($3,797$ subsets across $129$ canonical $S_4 \times C_2$ classes) — Exact Residual Schrijver $\vartheta'(H_S)$
For each of the $129$ canonical orbit representatives $S \subseteq O_1$ with $|S| = m \ge 4$, fixing $C_{\text{core}} \cap O_1 = S$ deletes $O_1 \cup N(S)$ from $G_6^{\text{core}}$, leaving a reduced residual graph $H_S$ of $n_S \in [1056, 2252]$ vertices satisfying $|C| \le 4 + m + \alpha(H_S)$.

Our self-contained C++20 + Apple Accelerate prover (`prove_n6_le30.cpp`, 6 threads) solves the pure Schrijver $\vartheta'(H_S)$ SDP for **every single one of the $129$ classes** (zero extra cuts, zero symmetry-reduction assumptions inside $H_S$!), then constructs an explicit symmetric `float64` matrix $S_{\text{mat}} \in \mathbb{R}^{(n_S+1)\times(n_S+1)}$ and independently verifies:
1. Exact LAPACK `dpotrf_` Cholesky factorization $S_{\text{mat}} - \delta I = L L^T$ ($\delta = 10^{-8}$) with Gershgorin PD margin $\delta - (n_S+1) \|L L^T - (S_{\text{mat}} - \delta I)\|_\infty \ge 9.99 \times 10^{-9} > 0$;
2. Exact non-edge leakage absorption $\text{leak}_i = \sum_{j \neq i, (i,j) \notin E(H_S)} \max(0, S_{\text{mat}}[i, j])$, $c_i = -(S_{\text{mat}}[i,i] + 2 S_{\text{mat}}[0,i]) - \text{leak}_i$, $c_{\min} = \min_i c_i > 0$;
3. Certified upper bound $4 + m + S_{\text{mat}}[0,0] / c_{\min} < 31.0$.

| $m$ | Canonical Classes | Subsets Covered | Residual $|V(H_S)|$ Range | Worst Cholesky-Certified Bound $\le$ | Max Cholesky Residual | Wall Time (6 threads) | Transcript File |
|---:|---:|---:|---|---:|---:|---:|---|
| `4` | `18` | `495` | `2,152 – 2,252` | **`30.94466123`** | `6.22e-15` | `370.3s` | `proof_n6_m4.json` |
| `5` | `24` | `792` | `1,972 – 2,063` | **`30.95031886`** | `5.30e-15` | (in `m5_8`) | `proof_n6_m5_8.json` |
| `6` | `30` | `924` | `1,792 – 1,902` | **`30.95769443`** | `5.50e-15` | (in `m5_8`) | `proof_n6_m5_8.json` |
| `7` | `24` | `792` | `1,634 – 1,710` | **`30.95909004`** | `5.30e-15` | (in `m5_8`) | `proof_n6_m5_8.json` |
| `8` | `18` | `495` | `1,476 – 1,550` | **`30.95932224`** | `5.55e-15` | `691.8s` (`m5..8`) | `proof_n6_m5_8.json` |
| `9` | `9` | `220` | `1,364 – 1,416` | **`30.84674841`** | `3.89e-15` | `32.2s` | `proof_n6_m9.json` |
| `10` | `4` | `66` | `1,252 – 1,272` | **`30.85988512`** | `4.77e-15` | (in `m10_12`) | `proof_n6_m10_12.json` |
| `11` | `1` | `12` | `1,154` | **`30.87324157`** | `3.90e-15` | (in `m10_12`) | `proof_n6_m10_12.json` |
| `12` | `1` | `1` | `1,056` | **`30.86996012`** | `3.30e-15` | `10.2s` (`m10..12`) | `proof_n6_m10_12.json` |
| **Total ($m=4..12$)** | **`129`** | **`3,797`** | `1,056 – 2,252` | **`30.95932224`** | **`6.22e-15`** | `1,104.5s` | **0 / 129 failed** |

Combining Cases A (`299` subsets, worst bound `30.96019680`) and B (`3,797` subsets, worst bound `30.95932224`) exhausts all $299 + 3,797 = 4,096 = 2^{12}$ subsets of $O_1$. Since $D_4(6, 2) \in \mathbb{Z}$, **$D_4(6, 2) \le 30$**. $\blacksquare$

---

## 4. Marquee Theorem 2: Proof that $D_4(7, 2) \le 86$

**Theorem 2.** *$D_4(7, 2) \le 86$, strictly tightening the prior LP upper bound $D_4(7, 2) \le 87.6478$ ($\le 87$).*

Using the lossless core graph $G_7^{\text{core}}$ ($V = 15,084$, $337$ orbits under $S_4 \times C_2$), we construct the exact 10-block real orthogonal $S_4 \times C_2$ decomposition (`sdp_n7_theta.py`, block sizes `338, 302, 300, 318, 637, 620, 974, 922, 937, 938`; sum $d_k m_k = 15,085$; isometry error `sym_err = 7.22e-16`, `inv_err = 4.88e-15`) and solve pure Schrijver $\vartheta'(G_7^{\text{core}})$ (`577.6s` on 2 BLAS threads). Exact `float64` Cholesky + Gershgorin certification (`verify_n7_le86.py`, `7.43s`) on the saved compact upper-triangular certificate `sdp_cert_n7_theta.npz` yields:
- `max_chol_res = 6.217e-15`, `min_gersh_margin = 9.995e-09` ($\delta = 10^{-8}$), `sym_err = 1.665e-15`
- $S_{00} = 82.31220881$, $c_{\min} = 0.99649455$
- **$D_4(7, 2) \le 4 + 82.31220881 / 0.99649455 = 86.60176509 < 87 \implies D_4(7, 2) \le 86$**. $\blacksquare$

---

## 5. Constructive Search Methodology & Breakthroughs ($n = 5, 6, 7, 8, 9, 10$)

We engineered a suite of parallel C++20 bitset/CSR exact conflict-graph optimizers (`<= 6` threads, no OpenMP) and exact HiGHS MILP-LNS engines:
- **`dna_bitset.cpp`**: exact pairwise-edge bitset conflict graph (eliminating subsequence-multiplicity barrier distortion) with dual-engine Edge-SA + exact `(1,2)/(2,3)`-swap ARW-ILS across all subgroups of $S_4 \times C_2$.
- **`dna_pls.cpp`**: Pullan–Hoos Phased Local Search + Caro–Wei minimum-residual-degree scoring across 30+ subgroups of $S_4 \times C_2$ (including diagonal dihedral subgroups `D4_diag2`, `D4_diag3`, `V4_pair_d1`, `TWIST4`).
- **`dna_frontier.cpp`**: hybrid CSR exact `L0`/`L1`/`L2` frontier-walk solver scaling cleanly to $V = 261,102$ ($1.15 \times 10^9$ edges) on $n=10$.
- **`dna_turbo.cpp`**: multi-threaded correlated-pocket exact Tomita branch-and-bound LNS over bitset graphs.
- **`dna_mis.cpp`**: memory-light bipartite inverted-index ARW-ILS + pocket BnB scaling to unrestricted $n=10$ ($V = 1,045,800$, $2.85 \times 10^7$ bipartite edges, `6s` build).
- **`global_milp_attack.py`, `quotient_milp_lns.py`, `unrestricted_milp_lns.py`**: exact HiGHS set-packing MILP and adaptive 40–65% destruction MILP-LNS.

### Key Constructive Findings
- **$D_4(8, 2) \ge 162$ (strictly beats prior `160`!):** Computing LP bounds across all order-8 subgroups revealed that `D4_diag2` achieves the highest order-8 LP bound (`248.89`, beating `C4xC2` at `248.60` and `A4` at `248.50`). `dna_pls --n 8 --group D4_diag2` discovered a 160-word codebook in `3.82s` whose symmetry-forbidden self-colliding orbits left **two completely unconflicted unrestricted words ($L_0 = 2$)**. Relaxing into unrestricted `ID` (`dna_frontier`) immediately jumped to **$162$** (`witness_n8.json`, redundancy `4.3301`) and compressed its 6-mer ball footprint from `2,358` to `2,318 / 4,092`.
- **$D_4(9, 2) \ge 436$ (first verified record):** Discovered in `A4xC2` (`19` orbits + 4 mono = `436`, redundancy `4.6159`, `witness_n9.json`) and tested under lossless relaxation into `A4`, `V4xC2`, `V4`, `C3`, `C2rev`, `ID`, and exact quotient MILP-LNS.
- **$D_4(10, 2) \ge 1,148$ (first verified record):** Staged lossless symmetry relaxation pipeline: `A4xC2` (`1,132`) $\to$ `A4` (`1,144`, $V=82,898$, `dna_frontier`) $\to$ `V4` (`1,148`, $V=261,102$, $1.15\text{B}$ edges, `witness_n10.json`, redundancy `4.9175`; independently matched by unrestricted `dna_mis` at `1,148`).
- **$D_4(7, 2) \ge 64$:** Found 11 distinct non-isomorphic symmetry families hitting `64` (`A4`, `C4xC2`, `V4xC2`, `D4_diag2`, `V4_pair_d1`, `C4`, `V4`, `TWIST4`, `V4_diag`, `C3`, `C2swap`). Proved exact $A_4$-maximum $= 64$ via HiGHS MILP (`1.07s`). Saved minimal-footprint `TWIST4` witness (`628/1,020` 5-mers, `witness_n7.json`).

---

## 6. Independent Verification & Reproduction Commands

Run from the repository root:

```bash
# 1. Verify ALL 6 constructive codebook witnesses with untouched verify.py (< 2 seconds total):
for n in 5 6 7 8 9 10; do
  python3 verify.py deletion_code dna-two-deletion-codes/witness_n${n}.json
done

# 2. Zero-trust verification of Theorem 1: D_4(6, 2) <= 30 (~5 seconds):
OPENBLAS_NUM_THREADS=2 VECLIB_MAXIMUM_THREADS=2 /usr/bin/python3 dna-two-deletion-codes/verify_n6_le30.py

#    (Optional: live C++20 Accelerate re-certification of any m range from scratch, e.g. m=10..12 in ~10s, or full m=4..12 in ~18 min):
clang++ -std=c++20 -O3 -march=native -pthread -DACCELERATE_NEW_LAPACK -framework Accelerate \
  dna-two-deletion-codes/prove_n6_le30.cpp -o dna-two-deletion-codes/prove_n6_le30
VECLIB_MAXIMUM_THREADS=1 dna-two-deletion-codes/prove_n6_le30 --m-min 10 --m-max 12 --threads 6 --rho 5.0 --target 30.90 --out /tmp/recheck_m10_12.json

# 3. Zero-trust verification of Theorem 2: D_4(7, 2) <= 86 (~7.5 seconds):
OPENBLAS_NUM_THREADS=2 VECLIB_MAXIMUM_THREADS=2 /usr/bin/python3 dna-two-deletion-codes/verify_n7_le86.py
```

Total directory footprint: **24 MB** (well under the 50 MB cap).
