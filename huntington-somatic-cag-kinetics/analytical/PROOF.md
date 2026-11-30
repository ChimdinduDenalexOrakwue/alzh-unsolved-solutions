# Joint Identifiability, Aliasing, and Statistical Conditioning of Accelerating Somatic CAG Expansion and Threshold Neuronal Loss from Cross-Sectional Snapshots

**Target Problem:** `huntington-somatic-cag-kinetics` (Reaction Networks & Neural Dynamics)  
**Companion Reproducible Verification Suite:** [`verify_proof.py`](./verify_proof.py)

---

## Executive Summary & Master Classification

We resolve the global non-parametric identifiability, finite-snapshot aliasing, mixed survival-count gauge structure, and quantitative statistical conditioning of pure birth-with-killing continuous-time Markov chains (CTMCs) modeling somatic DNA repeat expansion and length-dependent neuronal death in Huntington's disease (Handsaker et al., *Cell* 2025).

Let $K(t) \in \mathbb{Z}_+ \cup \{\Delta\}$ evolve from inherited repeat length $K(0) = k_0 \in \mathbb{Z}_+$ with somatic expansion rates $\lambda_k > 0$ ($k \to k+1$), neuronal death hazards $\mu_k \ge 0$ ($k \to \Delta$), and total exit rates $\gamma_k := \lambda_k + \mu_k > 0$. At a cross-sectional donor snapshot $(k_0, T) \in \mathbb{Z}_+ \times (0, \infty)$, the surviving cell fraction is $S_{k_0}(T) := \mathbb{P}_{k_0}(K(T) \in \mathbb{Z}_+)$, the conditioned survivor distribution is $p_{k_0, T}(k) := \mathbb{P}_{k_0}(K(T) = k \mid K(T) \in \mathbb{Z}_+)$, and their product is the unconditioned survivor mass $q_{k_0, k}(T) = S_{k_0}(T)\, p_{k_0, T}(k)$. Let $\Theta_{\mathrm{ne}}(k_{\min})$ denote the exact space of non-explosive rate sequences $(\lambda_k, \mu_k)_{k \ge k_{\min}}$, characterized in Lemma 1 by $\sum_{k \ge k_{\min}} \frac{1 + \mu_k}{\lambda_k + \mu_k} = \infty$.

### Main Results

1. **Exact Single-Snapshot ($m = 1$) Pointwise Dichotomy (Theorem 1):**
   From one full snapshot $(p_{k_0, T}, S_{k_0}(T))$, a non-explosive model $(\lambda, \mu) \in \Theta_{\mathrm{ne}}(k_0)$ is uniquely identifiable in $\Theta_{\mathrm{ne}}(k_0)$ **if and only if** $S_{k_0}(T) = 1$ (equivalently, $\mu_k \equiv 0$). Whenever $S_{k_0}(T) < 1$, we construct both an **explicit closed-form 1-parameter affine-death aliasing family** and (via a self-contained Karlin–Proschan MLR convolution lemma) a **universal 1-parameter continuous family of distinct non-explosive aliases** $(\lambda', \mu') \in \Theta_{\mathrm{ne}}(k_0)$ matching $(p_{k_0, T}, S_{k_0}(T))$ identically for all $k \ge k_0$.

2. **Single-Allele Two-Age Global Uniqueness & Exact Conditioned-Only Gauge (Theorem 2):**
   For **any** single inherited allele $k_0$ and **any** two distinct donor ages $0 < T_1 < T_2$:
   - From conditioned survivor histograms $(p_{k_0, T_1}, p_{k_0, T_2})$ **alone** (zero survival counts!), **all expansion rates $(\lambda_k)_{k \ge k_0}$ and all relative death hazards $(\mu_k - \mu_{k_0})_{k \ge k_0}$ are globally uniquely identifiable**. The known 1-parameter constant shift $\mu_k \mapsto \mu_k + c$ ($c \ge -\inf_{k \ge k_0} \mu_k$) is the **complete** equivalence class—no non-trivial finite-age aliasing exists at $m = 2$.
   - Adding **any single** absolute survival fraction $S_{k_1}(T_3)$ (for any $k_1 \ge k_0, T_3 > 0$, e.g., $S_{k_0}(T_1)$ alone without $S_{k_0}(T_2)$!) uniquely pins $c = 0$ and renders the forward map **globally injective** across all of $\Theta(k_0)$, including confluent exit rates ($\gamma_i = \gamma_j$) and boundary zero death ($\mu_k = 0$). When $S_{k_0}(T_1)$ is observed, the unobserved $S_{k_0}(T_2)$ is explicitly recovered by $S_{k_0}(T_2) = (S_{k_0}(T_1)\, p_{k_0, T_1}(k_0))^{T_2/T_1} / p_{k_0, T_2}(k_0)$, yielding a globally convergent 1D-bisection-per-state inversion algorithm (Algorithm 1).

3. **Sharp Necessary & Sufficient Multi-Allele Cohort Classification & The Huntington's Cohort Paradox (Theorem 3):**
   Let $\mathcal{D} \subset \mathbb{Z}_+ \times (0, \infty)$ be any finite snapshot design with observed alleles $k_{\min} = a_1 < \dots < a_r$.
   - **Exact Complete Classification of All 2-Snapshot Designs ($|\mathcal{D}| = 2$, Corollary 3.1):**
     For $\mathcal{D} = \{(k_0, T_1), (k_1, T_2)\}$ with $k_0 \le k_1$ (distinct pairs), full observation $(p, S)$ on $\mathcal{D}$ is globally injective on $\Theta_{\mathrm{ne}}(k_0)$ **if and only if**
     $$(k_1 = k_0 \text{ with } T_1 \neq T_2) \quad \text{or} \quad (k_1 = k_0 + 1 \text{ with } T_1 \le T_2).$$
   - **General Sufficient Condition (Theorem 3(a)):** $\Phi_{\mathcal{D}}$ is globally injective whenever $\mathcal{D}$ contains a *forward-identifying seed* $a_{\mathrm{seed}}$—either two ages at the same allele ($|\mathcal{T}(a_{\mathrm{seed}})| \ge 2$) or adjacent alleles with non-decreasing ages ($a_{\mathrm{seed}} + 1 \in K(\mathcal{D})$ and $\min \mathcal{T}(a_{\mathrm{seed}}) \le \max \mathcal{T}(a_{\mathrm{seed}} + 1)$)—and every allele gap strictly below $a_{\mathrm{seed}}$ satisfies $a_{i+1} - a_i \le 2$ (recovered backward via an Extended Complete Chebyshev system lemma).
   - **The Huntington's Cohort Paradox — Strictly Decreasing-Age Anti-Identifiability (Theorem 3(b1)):** In clinical post-mortem Huntington's cohorts, longer inherited CAG alleles cause earlier death ($T_1 > T_2 > \dots > T_r > 0$). We prove with an explicit, non-asymptotic coupling construction ($\Lambda = \ln(6r+2)/T_r$ plus an exact $\gamma_{a_r+1} \leftrightarrow \gamma_{a_r+2}$ convolution-commutativity swap) that **for every $r \ge 1$, every allele sequence $a_1 < \dots < a_r$, and every strictly decreasing age sequence $T_1 > \dots > T_r > 0$, global injectivity ALWAYS fails** on $\Theta_{\mathrm{ne}}(a_1)$—an explicit finite-support non-explosive aliasing pair matches both $p_{a_j, T_j}$ and $S_{a_j}(T_j)$ identically across all $r$ cohorts (and all $k_0 \ge a_r + 3$, $t > 0$).
   - **Leading Gap-$\ge 3$ Permutation Aliasing (Theorem 3(b3)):** If $\mathcal{D}$ has a single snapshot at $a_1$ (or a strictly decreasing-age prefix $a_1 < \dots < a_i$) followed by an unobserved allele gap $a_{i+1} - a_i \ge 3$, global injectivity fails regardless of arbitrarily many (even continuous-time!) snapshots at all $k_0 \ge a_{i+1}$.
   - **Mixed Survival-Count Failure Across Distinct Alleles (Theorem 3(b4)):** Unlike same-allele two-age designs, **one survival fraction does NOT suffice across distinct alleles**. At a single age $T$, observing $p_{m, T}$ for **all** $m \ge k_0$ (infinitely many alleles!) plus $S_{k_0}(T)$ admits an exact closed-form linear-death aliasing family $(\lambda', \gamma_0 + c(k - k_0))$; even for adjacent alleles with $T_1 < T_2$, omitting $S_{k_0+1}(T_2)$ from $(p_{k_0, T_1}, p_{k_0+1, T_2}, S_{k_0}(T_1))$ still permits a 1-parameter non-explosive aliasing family.

4. **Quantitative Conditioning, Fisher Information, & Huntington's Disease Sample Complexity (Theorems 4 & 5):**
   - The two-age forward map is block lower-triangular with exact $2 \times 2$ diagonal log-Jacobian blocks $J_k$ whose determinant is $-\Delta m_k := -(m_k(T_2) - m_k(T_1)) < 0$, where $m_k(T) = \mathbb{E}[T - \tau_k \mid K(T) = k] = (e_{\gamma_k} * q_k)(T) / q_k(T)$ is the conditional backward residence time in state $k$ at age $T$.
   - While $\Delta m_k = (T_2 - T_1)/(k - k_0 + 1)$ in the constant-rate regime, in the accelerating-expansion / threshold-toxicity regime ($\gamma_k \gg (k - k_0)/T_1$) we prove the exact collapse $\Delta m_k = (g'_{k-1}(T_1) - g'_{k-1}(T_2))/\gamma_k^2 + O(\gamma_k^{-3})$, inflating the dimensionless single-state relative condition number as $\kappa_{\mathrm{rel}, k} = (\gamma_k \Delta m_k)^{-1} \sim \gamma_k / (g'_{k-1}(T_1) - g'_{k-1}(T_2))$.
   - By a 3-line Loewner Data Processing Inequality ($I_{\mathrm{snap}} \preceq I_{\mathrm{path}}$), cross-sectional Fisher information is strictly bounded above by the diagonal continuous-time path Fisher information $I_{\mathrm{path}}(\lambda_k) = \lambda_k^{-1}\sum_j M_j \int_0^{T_j} q_k(t)\,dt$, $I_{\mathrm{path}}(\mu_k) = \mu_k^{-1}\sum_j M_j \int_0^{T_j} q_k(t)\,dt$, and $I_{\mathrm{path}}(\gamma_k) = \gamma_k^{-1}\sum_j M_j \int_0^{T_j} q_k(t)\,dt$. On a calibrated Handsaker-2025 Huntington's striatal MSN model ($k_0 = 42$, $T_1 = 45$ yr, $T_2 = 60$ yr), mathematical global identifiability holds exactly, yet direct single-CAG-resolution local deconvolution of $\gamma_k$ at $k = 150\text{–}170$ suffers a $\sim 9\times 10^6\text{–}1.7\times 10^7\times$ sample-size inflation over longitudinal observation ($M_{\mathrm{path}}(\gamma_{150}, 10\%) = 1.80\times 10^2$ and $M_{\mathrm{path}}(\mu_{150}, 10\%) = 2.82\times 10^3$ per age vs. $M_{\mathrm{local}}(\gamma_{150}, 10\%) = 1.61\times 10^9$ per age), demonstrating quantitatively why multi-repeat smoothing or parametric regularization is statistically indispensable above the toxicity threshold.

### Master Classification Table

| Design $\mathcal{D}$ & Observation Mode | Globally Injective on $\Theta_{\mathrm{ne}}(k_{\min})$? | Exact Characterization / Obstruction | Proof |
|---|---|---|---|
| $m = 1$: $\{(k_0, T)\}$, full $(p, S)$ | **No** (pointwise iff $S_{k_0}(T) = 1$) | Rigid iff $\mu \equiv 0$; if $S_{k_0}(T) < 1$, 1-param continuous non-explosive alias family (closed-form affine-death + general Karlin–Proschan MLR) | Thm. 1 |
| $m = 2$: $\{(k_0, T_1), (k_0, T_2)\}$ ($T_1 < T_2$), $p$-only | **No** ($\lambda_k$ & $\mu_k - \mu_{k_0}$ **Yes!**) | Exact 1-param constant shift $\mu_k \mapsto \mu_k + c$ is the **only** ambiguity | Thm. 2(a) |
| $m = 2$: $\{(k_0, T_1), (k_0, T_2)\}$ ($T_1 < T_2$) + **one** $S_{k_1}(T_3)$ ($k_1 \ge k_0$) | **YES (Globally)** | Missing $S_{k_0}(T_2)$ recovered algebraically; exact 1D bisection inversion; works for confluent $\gamma_i = \gamma_j$ & $\mu_k = 0$ | Thm. 2(b)–(c) |
| $m = 2$: $\{(k_0, T_1), (k_0+1, T_2)\}$ with $T_1 \le T_2$, full $(p, S)$ | **YES (Globally)** | Strict MLR allele-ordering monotonicity (even at same age $T_1 = T_2$!) | Thm. 3(a) |
| $m = 2$: $\{(k_0, T_1), (k_0+1, T_2)\}$ with $T_1 > T_2$, full $(p, S)$ | **NO** | Non-monotone U-shaped ratio; exact $\gamma_{k_0+2} \leftrightarrow \gamma_{k_0+3}$ swap | Thm. 3(b1) |
| $m = 2$: $\{(k_0, T_1), (k_1, T_2)\}$ with $k_1 \ge k_0 + 2$, full $(p, S)$ | **NO** (for **all** $T_1, T_2 > 0$) | Watson's-Lemma joint inductive aliasing ($\mu_k, \mu'_k \ge \frac{1}{2}\gamma_k$, non-explosive) | Thm. 3(b2) |
| $m = 2$: $\{(k_0, T_1), (k_0+1, T_2)\}$ ($T_1 \le T_2$), $p$ + only $S_{k_0}(T_1)$ | **NO** | Missing $S_{k_0+1}(T_2)$ yields 1-param aliasing ($\kappa$-scaled Watson's-Lemma / linear-death at $T_1 = T_2$) | Thm. 3(b4) |
| Any $r \ge 1$: $\{(a_j, T_j)\}_{j=1}^r$ with $a_1 < \dots < a_r$, $T_1 > \dots > T_r$, full $(p, S)$ | **NO** (**HD Cohort Paradox**) | Explicit non-asymptotic $\Lambda = \ln(6r+2)/T_r$ + exact $\gamma_{a_r+1} \leftrightarrow \gamma_{a_r+2}$ swap | Thm. 3(b1) |
| All alleles $m \ge k_0$ at **one** age $T$, $(p_{m, T})_{m \ge k_0}$ + $S_{k_0}(T)$ | **NO** | Exact closed-form linear-death gauge $\gamma'_k = \gamma_0 + c(k - k_0)$ matches all $p_{m, T}$ & $S_{k_0}(T)$ | Thm. 3(b4) |
| Seed $a_{\mathrm{seed}}$ (Type 1 or Type 2) + gaps $\le 2$ below $a_{\mathrm{seed}}$, full $(p, S)$ | **YES (Globally)** | Forward recovery from $a_{\mathrm{seed}}$ + backward Gap-1/Gap-2 recovery via $ECT$-system | Thm. 3(a) |
| Decreasing-age prefix $a_1 < \dots < a_i$ + gap $a_{i+1} - a_i \ge 3$ + arbitrary $k_0 \ge a_{i+1}$ | **NO** | Exact $\gamma_{a_i+1} \leftrightarrow \gamma_{a_i+2}$ swap preserves all $k_0 \ge a_{i+1}$ for all $t > 0$ | Thm. 3(b3) |

---

## 1. Mathematical Formulation & Non-Explosion Criterion

Fix a minimum inherited allele $k_{\min} \in \mathbb{Z}_+$. Consider the parameter space
$$\Theta(k_{\min}) := \big\{ (\lambda, \mu) = (\lambda_k, \mu_k)_{k \ge k_{\min}} : \lambda_k > 0,\; \mu_k \ge 0 \;\; \forall k \ge k_{\min} \big\},$$
with total exit rates $\gamma_k := \lambda_k + \mu_k > 0$. The continuous-time birth-with-killing Markov process $K(t)$ on $\{k_{\min}, k_{\min}+1, \dots\} \cup \{\Delta\}$ has generator entries $Q_{k, k+1} = \lambda_k$, $Q_{k, \Delta} = \mu_k$, $Q_{k, k} = -\gamma_k$, and $Q_{\Delta, \cdot} = 0$.

For the minimal process (killed upon explosion time $\zeta := \sup_{n \ge 1} \tau_n$, where $\tau_n$ is the $n$-th jump time), define for every $k_0 \ge k_{\min}$, $k \ge k_0$, and $t \ge 0$:
$$q_{k_0, k}(t) := \mathbb{P}_{k_0}(K(t) = k,\; t < \zeta), \qquad S_{k_0}(t) := \sum_{k=k_0}^{\infty} q_{k_0, k}(t), \qquad p_{k_0, t}(k) := \frac{q_{k_0, k}(t)}{S_{k_0}(t)}.$$
Notice that observing the pair $(p_{k_0, T}, S_{k_0}(T))$ is mathematically equivalent (via a bijection) to observing the unconditioned mass sequence $(q_{k_0, k}(T))_{k \ge k_0}$.

Define the exponential kernel $e_\gamma(t) := e^{-\gamma t} \mathbf{1}_{[0, \infty)}(t)$ for any $\gamma \in \mathbb{R}$, and denote one-sided convolution by $(f * g)(t) := \int_0^t f(s)\, g(t - s)\, ds$ for $t \ge 0$.

### Lemma 1 (Exact Non-Explosion Criterion & Lower-Bidiagonal Convolution Representation)

Let $(\lambda, \mu) \in \Theta(k_{\min})$ and $k_0 \ge k_{\min}$.

1. **Non-Explosion Criterion:** $\mathbb{P}_{k_0}(\zeta = \infty) = 1$ if and only if
   $$\sum_{k=k_0}^{\infty} \frac{1 + \mu_k}{\lambda_k + \mu_k} = \infty \quad \Longleftrightarrow \quad \left(\sum_{k=k_0}^{\infty} \frac{1}{\gamma_k} = \infty \quad \text{or} \quad \sum_{k=k_0}^{\infty} \frac{\mu_k}{\gamma_k} = \infty\right).$$
   We denote the non-explosive parameter space by $\Theta_{\mathrm{ne}}(k_{\min}) := \{(\lambda, \mu) \in \Theta(k_{\min}) : \sum_{k \ge k_{\min}} \frac{1+\mu_k}{\lambda_k+\mu_k} = \infty\}$.
2. **Exact Forward/Backward ODEs & Convolution Formula:** For **every** $(\lambda, \mu) \in \Theta(k_{\min})$ (explosive or not), $q_{k_0, k} \in C^\infty([0, \infty))$ satisfies the exact lower-bidiagonal Kolmogorov forward system
   $$\frac{d}{dt} q_{k_0, k_0}(t) = -\gamma_{k_0} q_{k_0, k_0}(t), \qquad \frac{d}{dt} q_{k_0, k}(t) = \lambda_{k-1} q_{k_0, k-1}(t) - \gamma_k q_{k_0, k}(t) \quad (k > k_0),$$
   with $q_{k_0, k}(0) = \delta_{k, k_0}$, the Kolmogorov backward system
   $$\frac{d}{dt} q_{k_0, k}(t) = -\gamma_{k_0} q_{k_0, k}(t) + \lambda_{k_0} q_{k_0+1, k}(t) \quad (k > k_0),$$
   and the exact multi-fold convolution identity (valid for arbitrary, including confluent $\gamma_i = \gamma_j$, rates)
   $$q_{k_0, k}(t) = \left(\prod_{j=k_0}^{k-1} \lambda_j\right) \big(e_{\gamma_{k_0}} * e_{\gamma_{k_0+1}} * \dots * e_{\gamma_k}\big)(t) \qquad (\forall k \ge k_0,\; t \ge 0).$$
   Moreover, for any $k_0 < b \le k$, Chapman–Kolmogorov factorization gives
   $$q_{k_0, k}(t) = \int_0^t f_{k_0 \to b}(s)\, q_{b, k}(t - s)\, ds, \qquad f_{k_0 \to b}(s) := \lambda_{b-1} q_{k_0, b-1}(s).$$
3. **Survival Identity:** For $(\lambda, \mu) \in \Theta_{\mathrm{ne}}(k_{\min})$, $S_{k_0}(T) = 1 - \mathbb{P}_{k_0}(K(T) = \Delta) = 1 - \sum_{k=k_0}^{\infty} \mu_k \int_0^T q_{k_0, k}(s)\, ds \in (0, 1]$ for all $T > 0$, and in particular
   $$S_{k_0}(T) = 1 \quad \Longleftrightarrow \quad \mu_k = 0 \;\;\forall k \ge k_0.$$

**Proof.**
*(1)* In the embedded jump chain starting at $k_0$, holding times $E_k \sim \mathrm{Exp}(\gamma_k)$ are independent and independent of the jump destinations (which move $k \to k+1$ with probability $\lambda_k/\gamma_k = 1 - \mu_k/\gamma_k$ and to $\Delta$ with probability $\mu_k/\gamma_k$). The event of never dying before escaping to $\infty$ has probability $p_\infty = \prod_{k=k_0}^\infty (1 - \mu_k/\gamma_k)$, which is $0$ iff $\sum_{k=k_0}^\infty \mu_k/\gamma_k = \infty$. On the survival-to-$\infty$ event, $\zeta = \sum_{k=k_0}^\infty E_k$. By Kolmogorov's three-series theorem for independent exponentials (or direct Laplace transform $\mathbb{E}[e^{-\zeta}] = \prod_{k \ge k_0} (1 + \gamma_k^{-1})^{-1}$), $\mathbb{P}(\sum_{k \ge k_0} E_k < \infty) > 0$ iff $\sum_{k \ge k_0} 1/\gamma_k < \infty$ (in which case $\zeta < \infty$ a.s. on that event). Thus $\mathbb{P}_{k_0}(\zeta < \infty) = 0$ iff either $\sum \mu_k/\gamma_k = \infty$ or $\sum 1/\gamma_k = \infty$; since both terms are nonnegative, this is equivalent to $\sum_{k \ge k_0} \frac{1+\mu_k}{\gamma_k} = \infty$.

*(2)* Because the generator is strictly lower-bidiagonal, every path from $k_0$ to $k$ makes exactly $k - k_0$ jumps $k_0 \to k_0+1 \to \dots \to k$ with no return visits and cannot explode prior to reaching $k$. Conditioning on the last jump time $s \in (0, t)$ into state $k$ yields Duhamel's recursion $q_{k_0, k}(t) = \lambda_{k-1} \int_0^t e^{-\gamma_k(t-s)} q_{k_0, k-1}(s)\, ds = \lambda_{k-1} (q_{k_0, k-1} * e_{\gamma_k})(t)$, with base case $q_{k_0, k_0}(t) = e^{-\gamma_{k_0} t}$; induction on $k$ gives the multi-fold convolution formula and forward ODE. Conditioning on the first jump out of $k_0$ yields $q_{k_0, k}(t) = \lambda_{k_0} (e_{\gamma_{k_0}} * q_{k_0+1, k})(t)$, whose derivative is the backward ODE. Conditioning on the first hitting time of state $b$ (whose defective density is $\lambda_{b-1} q_{k_0, b-1}(s)$) yields the Chapman–Kolmogorov factorization.

*(3)* By non-explosiveness, $\mathbb{P}_{k_0}(K(T) \in \mathbb{Z}_+) + \mathbb{P}_{k_0}(K(T) = \Delta) = 1$. Summing the integrated forward ODE $\sum_{k=k_0}^N (q_{k_0, k}(T) - \delta_{k, k_0}) = -\lambda_N \int_0^T q_{k_0, N}(s)\, ds - \sum_{k=k_0}^N \mu_k \int_0^T q_{k_0, k}(s)\, ds$ and noting that $\lambda_N \int_0^T q_{k_0, N}(s)\, ds = \mathbb{P}_{k_0}(\tau_{N - k_0 + 1} \le T,\, \text{not killed before } N+1) \to \mathbb{P}_{k_0}(\zeta \le T) = 0$ as $N \to \infty$ gives $1 - S_{k_0}(T) = \sum_{k=k_0}^\infty \mu_k \int_0^T q_{k_0, k}(s)\, ds$. Because $q_{k_0, k}(s) > 0$ for all $s > 0$ and all $k \ge k_0$, $\int_0^T q_{k_0, k}(s)\, ds > 0$ for every $k \ge k_0$, so $S_{k_0}(T) = 1 \iff \mu_k = 0$ for all $k \ge k_0$. $\square$

*(Remark on Huntington's biology: In Handsaker et al. 2025, superlinear acceleration $\lambda_k \sim c(k-36)^\alpha$ with $\alpha > 1$ would satisfy $\sum 1/\lambda_k < \infty$ if unbounded without death; however, either finite-length saturation or threshold death $\mu_k = \Omega(\lambda_k)$ ensures $\sum \frac{1+\mu_k}{\lambda_k+\mu_k} = \infty$.)*

---

## 2. Self-Contained Analytical Machinery

All identifiability and aliasing theorems below rely only on five elementary, self-contained lemmas (requiring no external black-box results such as Prékopa–Leindler).

### Lemma 2 (Elementary Log-Concavity of All Transition Probabilities)

For any $(\lambda, \mu) \in \Theta(k_{\min})$ and any $k \ge k_0 \ge k_{\min}$, the function $q_{k_0, k}(t)$ is log-concave on $(0, \infty)$:
$$\frac{d^2}{dt^2} \ln q_{k_0, k}(t) = 0 \quad (k = k_0), \qquad \frac{d^2}{dt^2} \ln q_{k_0, k}(t) < 0 \quad (\forall k \ge k_0 + 1,\; \forall t > 0).$$
More generally, if $f \in C^2((0, \infty)) \cap C([0, \infty))$ satisfies $f > 0$ on $(0, \infty)$, $f(0) \ge 0$, $(\ln f)'' \le 0$ on $(0, \infty)$, and either $f(0) > 0$ or $(\ln f)'' < 0$ on $(0, \infty)$, then $h := f * e_\gamma$ satisfies $(\ln h)''(t) < 0$ for all $t > 0$ and all $\gamma \in \mathbb{R}$.

**Proof.**
Write $h(t) = e^{-\gamma t} \int_0^t w(s)\, ds$ where $w(s) := e^{\gamma s} f(s)$. Then $(\ln w)''(s) = (\ln f)''(s) \le 0$ on $(0, \infty)$, so $w'(s)/w(s)$ is non-increasing on $(0, \infty)$ (strictly decreasing if $(\ln f)'' < 0$). Hence for every $0 < s < t$,
$$w'(t)\, w(s) \le w(t)\, w'(s)$$
with strict inequality whenever $(\ln f)'' < 0$. Integrating both sides with respect to $s$ over $(0, t)$ yields
$$w'(t) \int_0^t w(s)\, ds \le w(t)\big(w(t) - w(0^+)\big) \le w(t)^2,$$
where the first inequality is strict if $(\ln f)'' < 0$ and the second is strict if $w(0^+) = f(0) > 0$. Since
$$\frac{d^2}{dt^2} \ln h(t) = \frac{d^2}{dt^2} \ln\!\left(\int_0^t w(s)\, ds\right) = \frac{w'(t)\int_0^t w(s)\, ds - w(t)^2}{\left(\int_0^t w(s)\, ds\right)^2} < 0,$$
induction on $k = k_0, k_0+1, \dots$ from $q_{k_0, k_0}(t) = e^{-\gamma_{k_0} t}$ (which has $q_{k_0, k_0}(0) = 1 > 0$) establishes $(\ln q_{k_0, k})''(t) < 0$ for all $k \ge k_0 + 1$ and $t > 0$. $\square$

### Lemma 3 (Two Strict Monotone Likelihood Ratio Laws)

For any $k_0 \in \mathbb{Z}_+$, $k \ge k_0 + 1$, $T > 0$, and $\gamma \in \mathbb{R}$, let $Z_{k_0, k}(T; \gamma) := \int_0^T e^{-\gamma u} q_{k_0, k-1}(T - u)\, du = (q_{k_0, k-1} * e_\gamma)(T) > 0$, and let $U_{k_0 \to k, T}(\gamma) \in (0, T)$ be the random variable with probability density $f_{k_0, T, \gamma}(u) := e^{-\gamma u} q_{k_0, k-1}(T - u) / Z_{k_0, k}(T; \gamma)$ and mean
$$m_{k_0 \to k}(T; \gamma) := \mathbb{E}\big[U_{k_0 \to k, T}(\gamma)\big] = -\frac{\partial}{\partial \gamma} \ln Z_{k_0, k}(T; \gamma) \in (0, T).$$

1. **Law A (Age-Ordering Monotonicity):** For **every** $k \ge k_0 + 1$, **every** $0 < T_1 < T_2$, and **every** $\gamma \in \mathbb{R}$,
   $$\frac{\partial}{\partial \gamma} \ln \frac{Z_{k_0, k}(T_2; \gamma)}{Z_{k_0, k}(T_1; \gamma)} = m_{k_0 \to k}(T_1; \gamma) - m_{k_0 \to k}(T_2; \gamma) < 0 \qquad \text{(strictly)}.$$
   Hence $\gamma \mapsto Z_{k_0, k}(T_2; \gamma) / Z_{k_0, k}(T_1; \gamma)$ is **strictly decreasing on all of $\mathbb{R}$**.

2. **Law B (Allele-Ordering Monotonicity):** For **every** $k_0 < k_1 \le k - 1$, **every** $0 < T_1 \le T_2$, and **every** $\gamma \in \mathbb{R}$,
   $$\frac{\partial}{\partial \gamma} \ln \frac{Z_{k_0, k}(T_1; \gamma)}{Z_{k_1, k}(T_2; \gamma)} = m_{k_1 \to k}(T_2; \gamma) - m_{k_0 \to k}(T_1; \gamma) > 0 \qquad \text{(strictly)}.$$
   Hence $\gamma \mapsto Z_{k_0, k}(T_1; \gamma) / Z_{k_1, k}(T_2; \gamma)$ is **strictly increasing on all of $\mathbb{R}$**.

**Proof.**
*(Law A)* Let $f_j(u) := f_{k_0, T_j, \gamma}(u)$ and $F_j(x) := \int_0^x f_j(u)\, du$ for $j \in \{1, 2\}$. On $(0, T_1)$, the log likelihood ratio satisfies
$$\frac{d}{du} \ln \frac{f_2(u)}{f_1(u)} = \frac{d}{du}\big[\ln q_{k_0, k-1}(T_2 - u) - \ln q_{k_0, k-1}(T_1 - u)\big] = g'(T_1 - u) - g'(T_2 - u) \ge 0,$$
where $g := \ln q_{k_0, k-1}$ is concave by Lemma 2 and $T_1 - u < T_2 - u$. Thus $f_2/f_1$ is non-decreasing on $(0, T_1)$, meaning $f_2(u) f_1(v) \le f_2(v) f_1(u)$ whenever $0 < u < v < T_1$. Integrating over $u \in (0, x)$ and $v \in (x, T_1)$ for any $x \in (0, T_1)$ gives
$$F_2(x)\big(1 - F_1(x)\big) \le \big(F_2(T_1) - F_2(x)\big) F_1(x) \implies F_2(x) \le F_2(T_1)\, F_1(x) < F_1(x),$$
where $F_2(T_1) < 1$ strictly because $f_2 > 0$ on $(T_1, T_2)$. Moreover, $F_2(x) < 1 = F_1(x)$ for all $x \in [T_1, T_2)$. Integrating $F_1(x) - F_2(x)$ over $[0, T_2]$ yields the strict quantitative lower bound
$$m_{k_0 \to k}(T_2; \gamma) - m_{k_0 \to k}(T_1; \gamma) = \int_0^{T_2} \big(F_1(x) - F_2(x)\big)\, dx \ge \big(1 - F_2(T_1)\big) \int_0^{T_1} F_1(x)\, dx + \int_{T_1}^{T_2} \big(1 - F_2(x)\big)\, dx > 0.$$

*(Law B)* First, for any $j \in \{k_0, \dots, k_1 - 1\}$, Chapman–Kolmogorov gives $q_{j, k-1}(t) = \lambda_j \int_0^t e^{-\gamma_j s} q_{j+1, k-1}(t - s)\, ds$, so
$$\frac{q_{j, k-1}(t)}{q_{j+1, k-1}(t)} = \lambda_j \int_0^t e^{-\gamma_j s} \frac{q_{j+1, k-1}(t - s)}{q_{j+1, k-1}(t)}\, ds.$$
Because $\ln q_{j+1, k-1}$ is concave (Lemma 2), $t \mapsto \ln q_{j+1, k-1}(t - s) - \ln q_{j+1, k-1}(t)$ is non-decreasing for each fixed $s > 0$, while the upper limit $t$ increases with strictly positive integrand. Hence $t \mapsto q_{j, k-1}(t)/q_{j+1, k-1}(t)$ is strictly increasing on $(0, \infty)$. Multiplying over $j = k_0, \dots, k_1 - 1$, $t \mapsto q_{k_0, k-1}(t) / q_{k_1, k-1}(t)$ is strictly increasing on $(0, \infty)$.

Now compare $f^{(0)}(u) := f_{k_0, T_1, \gamma}(u)$ (supported on $[0, T_1]$) with $f^{(1)}(u) := f_{k_1, T_2, \gamma}(u)$ (supported on $[0, T_2]$). On $(0, T_1)$,
$$\frac{f^{(1)}(u)}{f^{(0)}(u)} \propto \frac{q_{k_1, k-1}(T_2 - u)}{q_{k_0, k-1}(T_1 - u)} = \underbrace{\frac{q_{k_1, k-1}(T_1 - u)}{q_{k_0, k-1}(T_1 - u)}}_{\text{strictly increasing in } u} \cdot \underbrace{\frac{q_{k_1, k-1}(T_2 - u)}{q_{k_1, k-1}(T_1 - u)}}_{\text{non-decreasing in } u \text{ since } T_1 \le T_2},$$
which is strictly increasing on $(0, T_1)$. By the exact same CDF argument as in Law A (with strict inequality $f^{(1)}(u) f^{(0)}(v) < f^{(1)}(v) f^{(0)}(u)$ for $0 < u < v < T_1$, giving $F^{(1)}(x) < F^{(0)}(x)$ on $(0, T_1)$ even when $T_1 = T_2$), we conclude $m_{k_1 \to k}(T_2; \gamma) - m_{k_0 \to k}(T_1; \gamma) = \int_0^{T_2} (F^{(0)}(x) - F^{(1)}(x))\, dx > 0$. $\square$

### Lemma 4 (Self-Contained Karlin–Proschan MLR Convolution Preservation)

Let $f, g, h \in C((0, \infty)) \cap L^1_{\mathrm{loc}}([0, \infty))$ be strictly positive on $(0, \infty)$ such that $f/g$ is strictly increasing on $(0, \infty)$ and $h$ is log-concave on $(0, \infty)$. Then $(f * h)/(g * h)$ is strictly increasing on $(0, \infty)$.

**Proof.**
Extend $h(x) := 0$ for $x \le 0$. For any $0 < t_1 < t_2$, symmetrizing the double integral over $\{u > v\}$ and $\{u < v\}$ gives
$$(f * h)(t_2)(g * h)(t_1) - (f * h)(t_1)(g * h)(t_2) = \iint_{0 < v < u < \infty} \big(f(u)g(v) - f(v)g(u)\big)\big(h(t_2 - u)h(t_1 - v) - h(t_1 - u)h(t_2 - v)\big)\, du\, dv.$$
For all $0 < v < u$, $f(u)g(v) - f(v)g(u) > 0$ because $f/g$ is strictly increasing. For the second factor: if $u \ge t_2$ or $v \ge t_1$, both terms vanish; if $0 < v < u < t_1$, log-concavity of $h$ on $(0, \infty)$ with $a := t_1 - u < b := t_1 - v$ and $\Delta := t_2 - t_1 > 0$ gives $\ln h(a+\Delta) - \ln h(a) \ge \ln h(b+\Delta) - \ln h(b)$, hence $h(t_2 - u)h(t_1 - v) - h(t_1 - u)h(t_2 - v) \ge 0$; finally, on the non-empty open rectangle $(v, u) \in (0, t_1) \times (t_1, t_2)$, we have $h(t_1 - u) = 0$ while $h(t_2 - u) h(t_1 - v) > 0$. Therefore the integral is strictly positive. $\square$

### Lemma 5 (Extended Complete Chebyshev System & Exact Gap-$d$ Multiset Recovery)

Fix $(\lambda, \mu) \in \Theta(k_{\min})$ and $a^* \ge k_{\min}$.

1. **ECT-System Property:** For every $r \ge 1$, the functions $\{q_{a^*, a^*}, q_{a^*, a^*+1}, \dots, q_{a^*, a^*+r-1}\}$ form an Extended Complete Chebyshev ($ECT$-) system on $(0, \infty)$: no nontrivial linear combination $\sum_{i=0}^{r-1} c_i q_{a^*, a^*+i}(t)$ has $r$ or more zeros (counting multiplicity) in $(0, \infty)$.
2. **Gap-$d$ Backward Recovery:** Suppose $(\lambda_k, \mu_k)_{k \ge a^*}$ is uniquely known, and we observe $q_{a, k}(T)$ at a single snapshot $(a, T)$ with $a < a^*$ and gap $d := a^* - a \ge 1$. Then:
   - Just the $2d$ values $\{q_{a, a^*+i}(T)\}_{i=0}^{2d-1}$ uniquely determine the entire first-passage density $f_{a \to a^*}(s) = (\prod_{j=a}^{a^*-1} \lambda_j)(e_{\gamma_a} * \dots * e_{\gamma_{a^*-1}})(s)$ for all $s \ge 0$, and hence uniquely determine the **unordered multiset** $\{\gamma_a, \gamma_{a+1}, \dots, \gamma_{a^*-1}\}$ (with multiplicities) and the product $\prod_{j=a}^{a^*-1} \lambda_j$.
   - In particular, whenever **$d \in \{1, 2\}$**, $(\lambda_k, \mu_k)_{a \le k < a^*}$ is **globally uniquely determined** from $q_{a, k}(T)$ ($k \ge a$) and $(\lambda_k, \mu_k)_{k \ge a^*}$.

**Proof.**
*(1)* We induct on $r \ge 1$ uniformly over all starting states $a^* \ge k_{\min}$. For $r = 1$, $c_0 q_{a^*, a^*}(t) = c_0 e^{-\gamma_{a^*} t}$ has no zeros in $(0, \infty)$ when $c_0 \neq 0$. Suppose the claim holds for $r - 1$ at all starting states, and let $H(t) := \sum_{i=0}^{r-1} c_i q_{a^*, a^*+i}(t)$ be nontrivial with at least $r$ zeros in $(0, \infty)$ (counting multiplicity). Then $e^{\gamma_{a^*} t} H(t)$ also has at least $r$ zeros in $(0, \infty)$. By Rolle's theorem, its derivative has at least $r - 1$ zeros in $(0, \infty)$. Using the Kolmogorov backward equation (Lemma 1(2)),
$$\frac{d}{dt}\big(e^{\gamma_{a^*} t} H(t)\big) = \lambda_{a^*} e^{\gamma_{a^*} t} \sum_{i=1}^{r-1} c_i q_{a^*+1, a^*+i}(t).$$
By the induction hypothesis at starting state $a^* + 1$, this forces $c_1 = \dots = c_{r-1} = 0$, leaving $H(t) = c_0 e^{-\gamma_{a^*} t}$ with $c_0 \neq 0$, which has zero zeros—contradiction.

*(2)* Suppose two rate sequences $(\lambda, \mu)$ and $(\lambda', \mu')$ agree on $k \ge a^*$ and produce the same $q_{a, a^*+i}(T)$ for $i = 0, \dots, 2d - 1$. Set $g(s) := f'_{a \to a^*}(s) - f_{a \to a^*}(s)$. By Chapman–Kolmogorov,
$$\int_0^T g(s)\, q_{a^*, a^*+i}(T - s)\, ds = 0 \qquad (i = 0, 1, \dots, 2d - 1).$$
Each of $f_{a \to a^*}$ and $f'_{a \to a^*}$ is a convolution of $d$ real exponentials, so $g(s)$ lies in the solution space of a real constant-coefficient linear ODE $\prod_{\ell=1}^{m} (\frac{d}{ds} + \alpha_\ell) g = 0$ of order $m \le 2d$ with real roots $-\alpha_\ell$. By repeated multiplication by $e^{\alpha_\ell s}$ and Rolle's theorem, if $g \not\equiv 0$ then $g$ has at most $m - 1 \le 2d - 1$ zeros on $(0, \infty)$, and hence at most $p \le 2d - 1$ sign changes $0 < s_1 < \dots < s_p < T$ on $(0, T)$.

Because $\{q_{a^*, a^*+i}(T - s)\}_{i=0}^{2d-1}$ is a Chebyshev system of size $2d$ on $(0, T)$ (by part (1) with the orientation-reversing map $s \mapsto T - s$), the $p \times (p+1)$ evaluation matrix $[q_{a^*, a^*+i}(T - s_j)]_{1 \le j \le p,\; 0 \le i \le p}$ has full rank $p$, so there exists a nontrivial linear combination $\psi(s) = \sum_{i=0}^{p} c_i q_{a^*, a^*+i}(T - s)$ vanishing at $s_1, \dots, s_p$. Since $\psi$ has at most $p$ zeros in $(0, T)$ (counting multiplicity), each $s_j$ is a simple zero (sign change) and $\psi$ has no other zeros in $(0, T)$. Choosing the overall sign of $\psi$ so that $g(s) \psi(s) \ge 0$ on $(0, T)$ (and $> 0$ off $\{s_1, \dots, s_p\}$) yields $\int_0^T g(s) \psi(s)\, ds > 0$, contradicting orthogonality! Thus $g \equiv 0$ on $[0, T]$ and by real-analyticity $f'_{a \to a^*} \equiv f_{a \to a^*}$ on $[0, \infty)$.

Taking Laplace transforms gives $\frac{\prod_{j=a}^{a^*-1} \lambda'_j}{\prod_{j=a}^{a^*-1} (z + \gamma'_j)} \equiv \frac{\prod_{j=a}^{a^*-1} \lambda_j}{\prod_{j=a}^{a^*-1} (z + \gamma_j)}$, which uniquely identifies the numerator product $\prod_{j=a}^{a^*-1} \lambda_j$ and the denominator pole multiset $\{\gamma_a, \dots, \gamma_{a^*-1}\}$. Finally, $\gamma_a = -\frac{1}{T}\ln q_{a, a}(T)$ is uniquely determined:
- If $d = 1$: $\gamma_a$ and $\lambda_a$ (hence $\mu_a = \gamma_a - \lambda_a$) are uniquely determined.
- If $d = 2$: $\{\gamma_a, \gamma_{a+1}\} \setminus \{\gamma_a\}$ uniquely yields $\gamma_{a+1}$; then $q_{a, a+1}(T) = \lambda_a (e_{\gamma_a} * e_{\gamma_{a+1}})(T)$ yields $\lambda_a$, and $(\lambda_a \lambda_{a+1})/\lambda_a$ yields $\lambda_{a+1}$. $\square$

### Lemma 6 (Exact Closed-Form Affine-Exit-Rate Identity)

For **any** birth-rate sequence $(\lambda_k)_{k \ge k_0}$ ($\lambda_k > 0$) and **any** affine exit-rate sequence $\gamma_k = \gamma_0 + c(k - k_0)$ ($c \in \mathbb{R}$, $\gamma_k \ge \lambda_k$), the exact transition probability for all $m \ge k_0$, $k \ge m$, and $t \ge 0$ is
$$q_{m, k}(t) = e^{-(\gamma_0 + c(m - k_0)) t} \left(\prod_{j=m}^{k-1} \lambda_j\right) \frac{1}{(k - m)!} \left(\frac{1 - e^{-c t}}{c}\right)^{k - m},$$
with the continuous convention $\frac{1 - e^{-ct}}{c}\big|_{c=0} := t$.

**Proof.**
Let $y(t) := \frac{1 - e^{-ct}}{c}$, so $y(0) = 0$ and $y'(t) = e^{-ct} = 1 - c\, y(t)$. Let $u_k(t)$ denote the right-hand side. Clearly $u_k(0) = \delta_{k, m}$, and for $k = m$, $u'_m(t) = -(\gamma_0 + c(m - k_0)) u_m(t) = -\gamma_m u_m(t)$. For $k > m$, direct differentiation yields
$$u'_k(t) = -(\gamma_0 + c(m - k_0)) u_k(t) + \lambda_{k-1} u_{k-1}(t)\, \big(1 - c\, y(t)\big).$$
Since $\lambda_{k-1} u_{k-1}(t)\, y(t) = (k - m) u_k(t)$, we obtain $u'_k(t) = \lambda_{k-1} u_{k-1}(t) - (\gamma_0 + c(k - k_0)) u_k(t) = \lambda_{k-1} u_{k-1}(t) - \gamma_k u_k(t)$. By uniqueness of the triangular linear ODE, $q_{m, k} \equiv u_k$. $\square$

---

## 3. Complete Single-Snapshot ($m = 1$) Dichotomy

### Theorem 1 (Pointwise Necessary & Sufficient Identifiability at $m = 1$)

Fix a single snapshot design $\mathcal{D} = \{(k_0, T)\}$ observing full data $(p_{k_0, T}, S_{k_0}(T))$ (equivalently $(q_{k_0, k}(T))_{k \ge k_0}$). On the non-explosive parameter space $\Theta_{\mathrm{ne}}(k_0)$:

- **(a) Zero-Death Rigidity ($S_{k_0}(T) = 1$):** If $(\lambda, \mu) \in \Theta_{\mathrm{ne}}(k_0)$ has $S_{k_0}(T) = 1$, then $(\lambda, \mu)$ is **globally uniquely identifiable** in $\Theta_{\mathrm{ne}}(k_0)$: necessarily $\mu_k = 0$ for all $k \ge k_0$, and $(\lambda_k)_{k \ge k_0}$ is uniquely recovered by induction.
- **(b) Universal Non-Zero-Death Aliasing ($S_{k_0}(T) < 1$):** Conversely, for **every** $(\lambda, \mu) \in \Theta_{\mathrm{ne}}(k_0)$ with $S_{k_0}(T) < 1$, there exists a **continuous 1-parameter family** of distinct non-explosive models $(\lambda^{(s)}, \mu^{(s)}) \in \Theta_{\mathrm{ne}}(k_0)$ ($s \in (0, 1]$) such that $q^{(s)}_{k_0, k}(T) = q_{k_0, k}(T)$ for all $k \ge k_0$, and hence $p^{(s)}_{k_0, T} = p_{k_0, T}$ and $S^{(s)}_{k_0}(T) = S_{k_0}(T)$ identically.
- **(c) Explicit Closed-Form Affine-Death Aliasing Family:** Whenever $\lambda_k \equiv \lambda$ and $\gamma_k \equiv \gamma_0$ with $\mu_k \equiv \gamma_0 - \lambda > 0$, then for **every** $c \in (0, c_{\max}]$ (where $c_{\max} > 0$ is the unique root of $\lambda \frac{c T}{1 - e^{-cT}} = \gamma_0$), the distinct non-explosive linear-death model
  $$\lambda'_k \equiv \lambda \frac{c T}{1 - e^{-c T}} > \lambda, \qquad \gamma'_k = \gamma_0 + c(k - k_0), \qquad \mu'_k = \gamma_0 - \lambda'_k + c(k - k_0) \ge 0$$
  produces identical unconditioned masses $q'_{k_0, k}(T) = q_{k_0, k}(T) = e^{-\gamma_0 T} (\lambda T)^{k-k_0}/(k - k_0)!$ for all $k \ge k_0$.

**Proof.**
*(a)* Suppose $(\lambda', \mu') \in \Theta_{\mathrm{ne}}(k_0)$ matches $(p_{k_0, T}, S_{k_0}(T) = 1)$. By Lemma 1(3), $S_{k_0}(T) = S'_{k_0}(T) = 1$ forces $\mu_k = \mu'_k = 0$ for all $k \ge k_0$, so $\gamma_k = \lambda_k$ and $\gamma'_k = \lambda'_k$. At $k = k_0$, $q_{k_0, k_0}(T) = e^{-\lambda_{k_0} T}$ uniquely pins $\lambda'_{k_0} = \lambda_{k_0}$. Inductively, if $\lambda'_j = \lambda_j$ for all $k_0 \le j \le k - 1$, then $q'_{k_0, k-1} \equiv q_{k_0, k-1}$ and
$$q_{k_0, k}(T) = \lambda_{k-1} \int_0^T e^{-\lambda_k (T - s)} q_{k_0, k-1}(s)\, ds$$
is strictly decreasing in $\lambda_k > 0$, forcing $\lambda'_k = \lambda_k$.

*(b)* Let $(\lambda, \mu) \in \Theta_{\mathrm{ne}}(k_0)$ satisfy $S_{k_0}(T) < 1$. By Lemma 1(3), there exists $k^* \ge k_0$ with $\mu_{k^*} > 0$, i.e., $\lambda_{k^*} < \gamma_{k^*}$. Fix any $s \in (0, 1]$ and set
$$(\lambda'_k, \gamma'_k) := (\lambda_k, \gamma_k) \;\; (k_0 \le k < k^*), \qquad \gamma'_{k^*} := \gamma_{k^*}, \qquad \lambda'_{k^*} := \lambda_{k^*} + s\, \mu_{k^*} \in (\lambda_{k^*}, \gamma_{k^*}], \qquad \lambda'_k := \lambda_k \;\; (k > k^*).$$
We construct $\gamma'_k > \gamma_k$ inductively for $k = k^* + 1, k^* + 2, \dots$ maintaining the invariants:
$$\text{(I1)}\;\; q'_{k_0, k}(T) = q_{k_0, k}(T), \qquad \text{(I2)}\;\; t \mapsto \frac{q_{k_0, k}(t)}{q'_{k_0, k}(t)} \text{ is strictly increasing on } (0, \infty).$$
- *Base ($k = k^* + 1$):* Since $q'_{k_0, k^*} \equiv q_{k_0, k^*}$ and $\lambda'_{k^*} > \lambda_{k^*}$, we have $\lambda'_{k^*} (q'_{k_0, k^*} * e_{\gamma_{k^*+1}})(T) > \lambda_{k^*} (q_{k_0, k^*} * e_{\gamma_{k^*+1}})(T) = q_{k_0, k^*+1}(T)$. As $\gamma \mapsto \lambda'_{k^*} (q'_{k_0, k^*} * e_\gamma)(T)$ is continuous and strictly decreases to $0$ as $\gamma \to \infty$, there exists a unique $\gamma'_{k^*+1} > \gamma_{k^*+1}$ satisfying (I1). Because $e_{\gamma_{k^*+1}}(t) / e_{\gamma'_{k^*+1}}(t) = e^{(\gamma'_{k^*+1} - \gamma_{k^*+1}) t}$ is strictly increasing and $q_{k_0, k^*}$ is log-concave (Lemma 2), Lemma 4 yields (I2) at $k = k^* + 1$.
- *Step ($k \ge k^* + 2$):* By (I1)–(I2) at $k - 1$, $q'_{k_0, k-1}(t) / q_{k_0, k-1}(t)$ is strictly decreasing on $(0, \infty)$ and equals $1$ at $t = T$, so $q'_{k_0, k-1}(t) > q_{k_0, k-1}(t)$ for all $t \in (0, T)$. Since $\lambda'_{k-1} = \lambda_{k-1}$,
  $$\lambda'_{k-1} (q'_{k_0, k-1} * e_{\gamma_k})(T) > \lambda_{k-1} (q_{k_0, k-1} * e_{\gamma_k})(T) = q_{k_0, k}(T),$$
  so there exists a unique $\gamma'_k > \gamma_k$ satisfying (I1). To prove (I2), factor
  $$\frac{q_{k_0, k}(t)}{q'_{k_0, k}(t)} = \frac{(q_{k_0, k-1} * e_{\gamma_k})(t)}{(q'_{k_0, k-1} * e_{\gamma_k})(t)} \cdot \frac{(q'_{k_0, k-1} * e_{\gamma_k})(t)}{(q'_{k_0, k-1} * e_{\gamma'_k})(t)}.$$
  Both factors are positive and strictly increasing on $(0, \infty)$ by Lemma 4 (first factor: $q_{k_0, k-1}/q'_{k_0, k-1}$ strictly increasing and $e_{\gamma_k}$ log-concave; second factor: $e_{\gamma_k}/e_{\gamma'_k}$ strictly increasing since $\gamma'_k > \gamma_k$ and $q'_{k_0, k-1}$ log-concave by Lemma 2). Thus their product is strictly increasing, proving (I2).

Finally, $\mu'_{k^*} = (1-s)\mu_{k^*} \ge 0$, and for $k > k^*$, $\mu'_k = \gamma'_k - \lambda_k > \gamma_k - \lambda_k = \mu_k \ge 0$. For non-explosiveness: for every $k > k^*$, we have $\mu'_k / \gamma'_k = 1 - \lambda_k/\gamma'_k > 1 - \lambda_k/\gamma_k = \mu_k/\gamma_k$, and if $\gamma'_k \ge 2\lambda_k$ then $\mu'_k/\gamma'_k \ge \frac{1}{2}$ while if $\gamma'_k < 2\lambda_k$ then $1/\gamma'_k > 1/(2\lambda_k) \ge 1/(2\gamma_k)$; thus $\frac{1+\mu'_k}{\gamma'_k} \ge \min(\frac{1}{2}, \frac{1}{2\gamma_k})$ and $\frac{\mu'_k}{\gamma'_k} > \frac{\mu_k}{\gamma_k}$, so $(\lambda, \mu) \in \Theta_{\mathrm{ne}}(k_0) \implies (\lambda', \mu') \in \Theta_{\mathrm{ne}}(k_0)$. Summing $q'_{k_0, k}(T) = q_{k_0, k}(T)$ over $k \ge k_0$ gives $S'_{k_0}(T) = S_{k_0}(T)$ and $p'_{k_0, T} = p_{k_0, T}$.

*(c)* Immediate from Lemma 6: $\lambda' \frac{1 - e^{-cT}}{c} = \lambda T$ matches $q'_{k_0, k}(T) = q_{k_0, k}(T)$ for all $k \ge k_0$, and $\mu'_k / \gamma'_k \to 1$ as $k \to \infty$ guarantees non-explosiveness. $\square$

*(Remark on explosiveness: Without restricting to $\Theta_{\mathrm{ne}}(k_0)$, an explosive pure-birth process with $\mu \equiv 0$ and $\sum 1/\lambda_k < \infty$ has $S_{k_0}(T) < 1$ because probability mass escapes to $\infty$ before time $T$; thus non-explosiveness is strictly required for Part (a).)*

---

## 4. Single-Allele Two-Age Global Uniqueness & Exact Gauge Structure

### Theorem 2 (Global Uniqueness from Two Ages at a Single Allele)

Fix any inherited allele $k_0 \in \mathbb{Z}_+$ and any two distinct ages $0 < T_1 < T_2$.

- **(a) Conditioned-Only Exact Gauge Characterization:** On the full parameter space $\Theta(k_0)$, two rate sequences $(\lambda, \mu), (\lambda', \mu') \in \Theta(k_0)$ produce identical conditioned survivor distributions $(p'_{k_0, T_1}, p'_{k_0, T_2}) = (p_{k_0, T_1}, p_{k_0, T_2})$ **if and only if** there exists a constant $c \ge -\inf_{k \ge k_0} \mu_k$ such that
  $$\lambda'_k = \lambda_k \quad \text{and} \quad \mu'_k = \mu_k + c \qquad (\forall k \ge k_0).$$
  Consequently, **the entire somatic expansion curve $(\lambda_k)_{k \ge k_0}$ and all relative death hazards $(\mu_k - \mu_{k_0})_{k \ge k_0}$ are globally uniquely identifiable from $(p_{k_0, T_1}, p_{k_0, T_2})$ alone—even with zero survival counts**.
- **(b) Single-Survival-Count Global Injectivity:** Adding **any single** absolute surviving fraction $S_{k_1}(T_3)$ (for any $k_1 \ge k_0$ and any $T_3 > 0$; in particular, just $S_{k_0}(T_1)$ or just $S_{k_0}(T_2)$) renders the map
  $$(\lambda_k, \mu_k)_{k \ge k_0} \longmapsto \big(p_{k_0, T_1},\; p_{k_0, T_2},\; S_{k_1}(T_3)\big)$$
  **globally injective on all of $\Theta(k_0)$** (with no assumptions on distinctness of $\gamma_k$, positivity of $\mu_k$, or minimum age separation $T_2 - T_1$).
- **(c) Closed-Form Recovery of $S_{k_0}(T_2)$ & Constructive Inversion:** Given $(p_{k_0, T_1}, p_{k_0, T_2}, S_{k_0}(T_1))$, the unobserved survival fraction at $T_2$ is recovered algebraically by
  $$S_{k_0}(T_2) = \frac{\big(S_{k_0}(T_1)\, p_{k_0, T_1}(k_0)\big)^{T_2 / T_1}}{p_{k_0, T_2}(k_0)},$$
  and Algorithm 1 below uniquely reconstructs every $(\lambda_k, \mu_k)$ via one strictly monotone 1D root-find per repeat length.

**Proof.**
*(a)* The "if" direction is immediate: shifting $\mu_k \mapsto \mu_k + c$ shifts $\gamma_k \mapsto \gamma_k + c$ while leaving $\lambda_k$ unchanged, multiplying $q_{k_0, k}(t)$ by $e^{-c t}$ for all $k \ge k_0$ and $t \ge 0$, which cancels identically in $p_{k_0, t}(k) = q_{k_0, k}(t)/\sum_{m \ge k_0} q_{k_0, m}(t)$.

For the converse ("only if"), suppose $(p'_{k_0, T_1}, p'_{k_0, T_2}) = (p_{k_0, T_1}, p_{k_0, T_2})$. Define the real scalar
$$c := \gamma'_{k_0} - \gamma_{k_0} \in \mathbb{R}.$$
Since $q_{k_0, k_0}(T_j) = e^{-\gamma_{k_0} T_j} = S_{k_0}(T_j)\, p_{k_0, T_j}(k_0)$ and $p'_{k_0, T_j}(k_0) = p_{k_0, T_j}(k_0) > 0$, we obtain for both $j \in \{1, 2\}$:
$$\frac{S'_{k_0}(T_j)}{S_{k_0}(T_j)} = \frac{q'_{k_0, k_0}(T_j)}{q_{k_0, k_0}(T_j)} = e^{-(\gamma'_{k_0} - \gamma_{k_0}) T_j} = e^{-c T_j}.$$
Therefore, for every $k \ge k_0$ and both $j \in \{1, 2\}$,
$$q'_{k_0, k}(T_j) = S'_{k_0}(T_j)\, p'_{k_0, T_j}(k) = e^{-c T_j}\, q_{k_0, k}(T_j).$$
Define the shifted sequence $\tilde{\lambda}_k := \lambda_k$, $\tilde{\gamma}_k := \gamma_k + c \in \mathbb{R}$ (note $\tilde{\gamma}_k$ may be arbitrary real; we do **not** require $\tilde{\gamma}_k > 0$), and $\tilde{q}_k(t) := e^{-c t} q_{k_0, k}(t)$. Then $\tilde{q}_k(t) = \tilde{\lambda}_{k-1}(\tilde{q}_{k-1} * e_{\tilde{\gamma}_k})(t)$, and $\tilde{q}_k(T_j) = q'_{k_0, k}(T_j)$ for all $k \ge k_0$, $j \in \{1, 2\}$.

We prove by induction on $k \ge k_0$ that $\gamma'_k = \tilde{\gamma}_k$ and (for $k > k_0$) $\lambda'_{k-1} = \tilde{\lambda}_{k-1}$.
- *Base ($k = k_0$):* $\gamma'_{k_0} = \gamma_{k_0} + c = \tilde{\gamma}_{k_0}$ by definition of $c$, so $q'_{k_0, k_0} \equiv \tilde{q}_{k_0}$.
- *Inductive step ($k \ge k_0 + 1$):* Assume $q'_{k_0, k-1} \equiv \tilde{q}_{k-1}$. Since $\tilde{q}_{k-1}(t) = e^{-ct} q_{k_0, k-1}(t)$, we have
  $$\frac{q'_{k_0, k}(T_2)}{q'_{k_0, k}(T_1)} = \frac{\int_0^{T_2} e^{-\gamma'_k u} \tilde{q}_{k-1}(T_2 - u)\, du}{\int_0^{T_1} e^{-\gamma'_k u} \tilde{q}_{k-1}(T_1 - u)\, du} = e^{-c(T_2 - T_1)} \frac{Z_{k_0, k}(T_2;\, \gamma'_k - c)}{Z_{k_0, k}(T_1;\, \gamma'_k - c)}.$$
  Meanwhile, $\frac{q'_{k_0, k}(T_2)}{q'_{k_0, k}(T_1)} = \frac{\tilde{q}_k(T_2)}{\tilde{q}_k(T_1)} = e^{-c(T_2 - T_1)} \frac{Z_{k_0, k}(T_2;\, \gamma_k)}{Z_{k_0, k}(T_1;\, \gamma_k)}$. Cancelling $e^{-c(T_2 - T_1)} > 0$ gives
  $$\frac{Z_{k_0, k}(T_2;\, \gamma'_k - c)}{Z_{k_0, k}(T_1;\, \gamma'_k - c)} = \frac{Z_{k_0, k}(T_2;\, \gamma_k)}{Z_{k_0, k}(T_1;\, \gamma_k)}.$$
  By **Lemma 3 (Law A)**, $\gamma \mapsto Z_{k_0, k}(T_2; \gamma)/Z_{k_0, k}(T_1; \gamma)$ is **strictly decreasing on all of $\mathbb{R}$**, which forces $\gamma'_k - c = \gamma_k$, i.e., $\gamma'_k = \gamma_k + c = \tilde{\gamma}_k$. Substituting $\gamma'_k = \tilde{\gamma}_k$ into $q'_{k_0, k}(T_1) = \tilde{q}_k(T_1)$ gives $\lambda'_{k-1} (\tilde{q}_{k-1} * e_{\tilde{\gamma}_k})(T_1) = \lambda_{k-1} (\tilde{q}_{k-1} * e_{\tilde{\gamma}_k})(T_1)$, so $\lambda'_{k-1} = \lambda_{k-1}$ and $q'_{k_0, k} \equiv \tilde{q}_k$.

Finally, $\mu'_k = \gamma'_k - \lambda'_k = (\gamma_k + c) - \lambda_k = \mu_k + c \ge 0$ for all $k \ge k_0$, hence $c \ge -\inf_{k \ge k_0} \mu_k$.

*(b)* Under $\lambda'_k = \lambda_k$ and $\mu'_k = \mu_k + c$, every transition probability starting from any $k_1 \ge k_0$ scales as $q'_{k_1, k}(T_3) = e^{-c T_3} q_{k_1, k}(T_3)$, so $S'_{k_1}(T_3) = e^{-c T_3} S_{k_1}(T_3)$. Since $T_3 > 0$ and $S_{k_1}(T_3) > 0$, $S'_{k_1}(T_3) = S_{k_1}(T_3)$ forces $c = 0$, hence $(\lambda', \mu') = (\lambda, \mu)$.

*(c)* Since $e^{-\gamma_{k_0} T_1} = S_{k_0}(T_1)\, p_{k_0, T_1}(k_0)$ and $e^{-\gamma_{k_0} T_2} = S_{k_0}(T_2)\, p_{k_0, T_2}(k_0)$, raising the first identity to the power $T_2/T_1$ yields $S_{k_0}(T_2) = (S_{k_0}(T_1)\, p_{k_0, T_1}(k_0))^{T_2/T_1} / p_{k_0, T_2}(k_0)$. $\square$

### Algorithm 1 (Globally Convergent Two-Age Exact Inversion)
1. **Base state $k_0$:** Compute $\gamma_{k_0} = -\frac{1}{T_1}\ln(S_{k_0}(T_1) p_{k_0, T_1}(k_0))$; if $S_{k_0}(T_2)$ is unobserved, set $S_{k_0}(T_2) = e^{-\gamma_{k_0} T_2} / p_{k_0, T_2}(k_0)$. Set $q_k(T_j) = S_{k_0}(T_j) p_{k_0, T_j}(k)$ for $j \in \{1, 2\}$.
2. **Inductive step ($k = k_0 + 1, k_0 + 2, \dots$):** With $\gamma_{k_0}, \dots, \gamma_{k-1}$ and $\lambda_{k_0}, \dots, \lambda_{k-2}$ already known, define $H_k(\gamma) := (e_{\gamma_{k_0}} * \dots * e_{\gamma_{k-1}} * e_\gamma)(T_2) / (e_{\gamma_{k_0}} * \dots * e_{\gamma_{k-1}} * e_\gamma)(T_1)$. By Lemma 3 (Law A), $H_k$ is strictly decreasing on $(0, \infty)$; solve $H_k(\gamma_k) = q_k(T_2)/q_k(T_1)$ uniquely by 1D bisection. Then recover
   $$\lambda_{k-1} = \frac{q_k(T_1)}{\left(\prod_{j=k_0}^{k-2} \lambda_j\right)(e_{\gamma_{k_0}} * \dots * e_{\gamma_k})(T_1)}, \qquad \mu_{k-1} = \gamma_{k-1} - \lambda_{k-1}.$$

---

## 5. Multi-Allele Cohort Design Classification & Anti-Identifiability Theorems

Let $\mathcal{D} \subset \mathbb{Z}_+ \times (0, \infty)$ be any finite non-empty design. Write its distinct observed inherited alleles as $K(\mathcal{D}) = \{a_1 < a_2 < \dots < a_r\}$ with $k_{\min} = a_1$, and for each $a \in K(\mathcal{D})$ define its age set $\mathcal{T}(a) := \{T > 0 : (a, T) \in \mathcal{D}\}$. Define the full-observation forward map $\Phi_{\mathcal{D}} : \Theta_{\mathrm{ne}}(k_{\min}) \to \prod_{(a, T) \in \mathcal{D}} (p_{a, T}, S_a(T))$.

We call an allele $a_{\mathrm{seed}} \in K(\mathcal{D})$ a **forward-identifying seed** if either:
- **(Type 1 — Two-Age Seed):** $|\mathcal{T}(a_{\mathrm{seed}})| \ge 2$, or
- **(Type 2 — Non-Decreasing Adjacent-Allele Seed):** $a_{\mathrm{seed}} + 1 \in K(\mathcal{D})$ and $\min \mathcal{T}(a_{\mathrm{seed}}) \le \max \mathcal{T}(a_{\mathrm{seed}} + 1)$.

### Theorem 3 (Multi-Allele Identifiability & Four Sharp Anti-Identifiability Mechanisms)

#### (a) Sufficient Condition for Global Injectivity
Suppose $\mathcal{D}$ contains a forward-identifying seed $a_{\mathrm{seed}} \in K(\mathcal{D})$ and every allele gap strictly below $a_{\mathrm{seed}}$ satisfies $a_{i+1} - a_i \le 2$ (for all $i$ with $a_{i+1} \le a_{\mathrm{seed}}$). Then $\Phi_{\mathcal{D}}$ is **globally injective** on $\Theta(k_{\min})$.

#### (b1) Strictly Decreasing-Age Anti-Identifiability — The Huntington's Cohort Paradox
Suppose every allele in $K(\mathcal{D})$ has a single snapshot, $\mathcal{D} = \{(a_1, T_1), \dots, (a_r, T_r)\}$ with $a_1 < a_2 < \dots < a_r$ ($r \ge 1$), and the donor ages are **strictly decreasing**:
$$T_1 > T_2 > \dots > T_r > 0.$$
Then $\Phi_{\mathcal{D}}$ is **NOT globally injective** on $\Theta_{\mathrm{ne}}(a_1)$: there exists an explicit, strictly positive, non-explosive aliasing pair $(\lambda, \mu) \neq (\lambda', \mu') \in \Theta_{\mathrm{ne}}(a_1)$ differing only on $\{a_r, a_r + 1, a_r + 2\}$ (via an exact $\gamma_{a_r+1} \leftrightarrow \gamma_{a_r+2}$ swap with explicit scale $\Lambda = \frac{\ln(6r+2)}{T_r}$) that matches **both** $p_{a_j, T_j}$ and $S_{a_j}(T_j)$ identically for all $j = 1, \dots, r$, and furthermore matches $q_{m, k}(t)$ identically for **all** $m \ge a_r + 3$, all $k \ge m$, and all $t \ge 0$.

#### (b2) Two-Snapshot Allele-Gap Anti-Identifiability
For **any** two-snapshot design $\mathcal{D} = \{(k_0, T_1), (k_1, T_2)\}$ with $k_1 \ge k_0 + 2$ and **any** $T_1, T_2 > 0$ (even $T_1 \le T_2$), $\Phi_{\mathcal{D}}$ is **NOT globally injective** on $\Theta_{\mathrm{ne}}(k_0)$: there exist distinct strictly positive non-explosive models $(\lambda, \mu) \neq (\lambda', \mu') \in \Theta_{\mathrm{ne}}(k_0)$ (with $\mu_k, \mu'_k \ge \frac{1}{2}\gamma_k$ for all $k \ge k_1$) matching both $(p_{k_0, T_1}, S_{k_0}(T_1))$ and $(p_{k_1, T_2}, S_{k_1}(T_2))$ identically.

#### (b3) Leading Gap-$\ge 3$ Permutation Aliasing
Suppose $\mathcal{D}$ contains a prefix of observed alleles $a_1 < \dots < a_i$ ($i \ge 1$) with single strictly decreasing ages $T_1 > \dots > T_i$ (vacuously satisfied when $i = 1$) followed by an unobserved allele gap $a_{i+1} - a_i \ge 3$ (i.e., $a_i + 1, a_i + 2 \notin K(\mathcal{D})$). Then $\Phi_{\mathcal{D}}$ is **NOT globally injective** on $\Theta_{\mathrm{ne}}(a_1)$, **even if $\mathcal{D}$ is augmented with arbitrarily many (even continuous-time!) snapshots at all $k_0 \ge a_{i+1}$**.

#### (b4) Mixed Survival-Count Non-Identifiability Across Distinct Alleles
1. *(Single-Age All-Allele Linear-Death Gauge):* At any fixed age $T > 0$, even observing the conditioned distributions $p_{m, T}$ for **all** $m \ge k_0$ (infinitely many alleles!) together with **one** absolute survival fraction $S_{k_0}(T)$ fails global injectivity: the affine-death family of Theorem 1(c) satisfies $q'_{m, k}(T) = e^{-c(m - k_0) T} q_{m, k}(T)$ for all $m \ge k_0, k \ge m$, hence preserves $p_{m, T}$ for **every** $m \ge k_0$ and preserves $S_{k_0}(T)$ identically while altering both $\lambda$ and $\mu_k$.
2. *(Adjacent Alleles with $T_1 < T_2$, Missing $S_{k_0+1}(T_2)$):* For any $0 < T_1 < T_2$, observing $(p_{k_0, T_1}, p_{k_0+1, T_2}, S_{k_0}(T_1))$ without $S_{k_0+1}(T_2)$ fails global injectivity on $\Theta_{\mathrm{ne}}(k_0)$: for any $\kappa \in (0, 1)$, there exists a distinct non-explosive pair $(\lambda, \mu) \neq (\lambda', \mu')$ satisfying $q'_{k_0, k}(T_1) = q_{k_0, k}(T_1)$ and $q'_{k_0+1, k}(T_2) = \kappa\, q_{k_0+1, k}(T_2)$ for all $k$, hence identical $(p_{k_0, T_1}, p_{k_0+1, T_2}, S_{k_0}(T_1))$.

### Corollary 3.1 (Exact Necessary & Sufficient Classification for All $|\mathcal{D}| = 2$ Designs)
For any two-snapshot design $\mathcal{D} = \{(k_0, T_1), (k_1, T_2)\}$ with $k_0 \le k_1$ (distinct pairs), the full-snapshot map $\Phi_{\mathcal{D}}$ is globally injective on $\Theta_{\mathrm{ne}}(k_0)$ **if and only if**
$$(k_1 = k_0 \text{ with } T_1 \neq T_2) \quad \text{or} \quad (k_1 = k_0 + 1 \text{ with } T_1 \le T_2).$$

*(Proof of Corollary 3.1: $k_1 = k_0$ with $T_1 \neq T_2 \implies$ injective by Theorem 2 (for both $T_1 < T_2$ and $T_1 > T_2$); $k_1 = k_0 + 1, T_1 \le T_2 \implies$ injective by Theorem 3(a) Type 2 seed; $k_1 = k_0 + 1, T_1 > T_2 \implies$ non-injective by Theorem 3(b1); $k_1 \ge k_0 + 2 \implies$ non-injective by Theorem 3(b2). $\square$)*

---

### Complete Proof of Theorem 3

#### Proof of Part (a)
1. **Forward recovery of the tail $(\lambda_k, \mu_k)_{k \ge a_{\mathrm{seed}}}$:**
   - If $a_{\mathrm{seed}}$ is a Type 1 seed, Theorem 2(b) immediately identifies $(\lambda_k, \mu_k)_{k \ge a_{\mathrm{seed}}}$.
   - If $a_{\mathrm{seed}}$ is a Type 2 seed, let $T_1 \le T_2$ with $(a_{\mathrm{seed}}, T_1), (a_{\mathrm{seed}}+1, T_2) \in \mathcal{D}$. From $q_{a_{\mathrm{seed}}, a_{\mathrm{seed}}}(T_1) = e^{-\gamma_{a_{\mathrm{seed}}} T_1}$ and $q_{a_{\mathrm{seed}}+1, a_{\mathrm{seed}}+1}(T_2) = e^{-\gamma_{a_{\mathrm{seed}}+1} T_2}$, both $\gamma_{a_{\mathrm{seed}}}$ and $\gamma_{a_{\mathrm{seed}}+1}$ are uniquely determined; then $q_{a_{\mathrm{seed}}, a_{\mathrm{seed}}+1}(T_1) = \lambda_{a_{\mathrm{seed}}}(e_{\gamma_{a_{\mathrm{seed}}}} * e_{\gamma_{a_{\mathrm{seed}}+1}})(T_1)$ uniquely determines $\lambda_{a_{\mathrm{seed}}}$ (and $\mu_{a_{\mathrm{seed}}}$). Inductively for $k \ge a_{\mathrm{seed}} + 2$, assuming $(\gamma_j)_{a_{\mathrm{seed}} \le j \le k-1}$ and $(\lambda_j)_{a_{\mathrm{seed}} \le j \le k-2}$ are uniquely known, the ratio
     $$\frac{q_{a_{\mathrm{seed}}, k}(T_1)}{q_{a_{\mathrm{seed}}+1, k}(T_2)} = \frac{Z_{a_{\mathrm{seed}}, k}(T_1; \gamma_k)}{Z_{a_{\mathrm{seed}}+1, k}(T_2; \gamma_k)}$$
     is **strictly increasing** in $\gamma_k \in \mathbb{R}$ by **Lemma 3 (Law B)** (since $a_{\mathrm{seed}} < a_{\mathrm{seed}} + 1 \le k - 1$ and $T_1 \le T_2$). Thus $\gamma_k$ is uniquely determined, and then $q_{a_{\mathrm{seed}}+1, k}(T_2) = \lambda_{k-1} Z_{a_{\mathrm{seed}}+1, k}(T_2; \gamma_k)$ uniquely determines $\lambda_{k-1}$ (and $\mu_{k-1}$).
2. **Backward recovery below $a_{\mathrm{seed}}$:**
   Order the observed alleles below $a_{\mathrm{seed}}$ as $a_1 < a_2 < \dots < a_s < a_{s+1} := a_{\mathrm{seed}}$. By hypothesis, $d_i := a_{i+1} - a_i \in \{1, 2\}$ for every $i = s, s-1, \dots, 1$. Applying **Lemma 5(2)** sequentially for $i = s, s-1, \dots, 1$ uniquely recovers $(\lambda_k, \mu_k)_{a_i \le k < a_{i+1}}$ at every step, yielding $(\lambda_k, \mu_k)_{k \ge a_1}$ globally uniquely. $\square$

*(Remark on Gap-$\ge 3$ tie-breaking below a seed: If an allele gap $d \ge 3$ occurs below $a_{\mathrm{seed}}$ **after** a preceding non-decreasing anchor—e.g., $\mathcal{D} = \{(0, T_1), (2, T_2), (5, T_3), (5, T_4)\}$ with $T_1 \le T_2$ and $T_3 < T_4$—then $(5, T_3), (5, T_4)$ fixes $k \ge 5$, Lemma 5(2) fixes $f_{2 \to 5}$ (hence the unordered pair $\{\gamma_3, \gamma_4\}$) and $f_{0 \to 5} = f_{0 \to 2} * f_{2 \to 5}$ (hence $f_{0 \to 2}$, fixing $\lambda_0, \gamma_1, \lambda_1$), and then $(0, T_1)$ vs $(2, T_2)$ at $k = 3$ breaks the $\gamma_3 \leftrightarrow \gamma_4$ tie by Lemma 3 (Law B) since $T_1 \le T_2$. This is why Theorem 3(b3) precisely requires the prefix preceding a gap $\ge 3$ to have strictly decreasing ages!)*

#### Proof of Part (b1) — Non-Asymptotic Coupling Construction
Fix $r \ge 1$, $a_1 < \dots < a_r$, and $T_1 > \dots > T_r > 0$. Set
$$\Lambda := \frac{\ln(6r + 2)}{T_r} > 0, \qquad \gamma_{\mathrm{lo}} := 2\Lambda, \qquad \gamma_{\mathrm{hi}} := 4\Lambda, \qquad \theta_j := \frac{1}{2} + \frac{j}{2r} \quad (j = 1, \dots, r).$$
Note that $\frac{1}{2} < \theta_1 < \theta_2 < \dots < \theta_{r-1} = 1 - \frac{1}{2r} < \theta_r = 1$, with uniform spacing $\theta_{j+1} - \theta_j = \frac{1}{2r} > 0$.

For any choice of rates $\gamma_{a_1}, \dots, \gamma_{a_r} > 0$, define $J_j(t; \gamma) := (e_{\gamma_{a_j}} * e_{\gamma_{a_j+1}} * \dots * e_{\gamma_{a_r}} * e_\gamma)(t)$ for $j \in \{1, \dots, r\}$. We construct $\gamma_{a_1}, \dots, \gamma_{a_r}$ by backward induction on $j = r, r-1, \dots, 1$ so that every $\gamma_i$ ($a_j \le i \le a_r$) satisfies $\gamma_i \ge \theta_j \Lambda$ and the ratio
$$\frac{J_j(T_j;\, 4\Lambda)}{J_j(T_j;\, 2\Lambda)} = \rho$$
takes the **exact same value** $\rho \in (0, 1)$ for all $j = 1, \dots, r$.

- **Base step ($j = r$):** Set $\gamma_{a_r} := \Lambda = \theta_r \Lambda$. Directly computing $(e_\Lambda * e_\gamma)(T_r) = \frac{e^{-\Lambda T_r} - e^{-\gamma T_r}}{\gamma - \Lambda}$ gives
  $$\rho := \frac{J_r(T_r;\, 4\Lambda)}{J_r(T_r;\, 2\Lambda)} = \frac{1}{3} \cdot \frac{1 - e^{-3\Lambda T_r}}{1 - e^{-\Lambda T_r}} = \frac{1}{3}\big(1 + e^{-\Lambda T_r} + e^{-2\Lambda T_r}\big) < \frac{1}{3} + \frac{2}{3} e^{-\Lambda T_r} = \frac{1}{3} + \frac{2}{3(6r+2)} < 1.$$
  If $r = 1$, no backward induction steps are needed ($\rho \in (0, 1)$ suffices directly for the swap below at $M = a_1 + 1$). For $r \ge 2$, comparing with $\frac{2 - \theta_{r-1}}{4 - \theta_{r-1}} = \frac{2r + 1}{6r + 1} = \frac{1}{3} + \frac{2}{3(6r + 1)}$ and noting that $\theta \mapsto \frac{2 - \theta}{4 - \theta}$ is strictly decreasing on $(0, 1)$ yields the strict non-asymptotic margin
  $$\rho < \frac{2 - \theta_{r-1}}{4 - \theta_{r-1}} \le \frac{2 - \theta_j}{4 - \theta_j} \qquad (\forall j \in \{1, \dots, r - 1\}).$$

- **Backward induction step ($r \ge 2$, $j \in \{r - 1, \dots, 1\}$):** Assume $\gamma_i \ge \theta_{j+1} \Lambda$ have been chosen for all $i \in \{a_{j+1}, \dots, a_r\}$ so that $J_{j+1}(T_{j+1}; 4\Lambda)/J_{j+1}(T_{j+1}; 2\Lambda) = \rho$. Let $d_j := a_{j+1} - a_j \ge 1$, set $\gamma_{a_j} = \dots = \gamma_{a_{j+1}-1} = \beta \in [\theta_j \Lambda, \infty)$, and define
  $$R_j(\beta) := \frac{(e_\beta^{* d_j} * J_{j+1}(\cdot;\, 4\Lambda))(T_j)}{(e_\beta^{* d_j} * J_{j+1}(\cdot;\, 2\Lambda))(T_j)} = \frac{\int_0^{T_j} s^{d_j - 1} e^{-\beta s} J_{j+1}(T_j - s;\, 4\Lambda)\, ds}{\int_0^{T_j} s^{d_j - 1} e^{-\beta s} J_{j+1}(T_j - s;\, 2\Lambda)\, ds}.$$
  1. *Lower endpoint $\beta = \theta_j \Lambda$:* For every $i \in \{a_{j+1}, \dots, a_r\}$, we have $\gamma_i - \theta_j \Lambda \ge (\theta_{j+1} - \theta_j)\Lambda = \frac{\Lambda}{2r} > 0$, and for $\gamma \in \{2\Lambda, 4\Lambda\}$ we have $\gamma - \theta_j \Lambda > \Lambda > 0$. Let $X_i \sim \mathrm{Exp}(\gamma_i - \theta_j \Lambda)$ ($i = a_{j+1}, \dots, a_r$) and $Y_\gamma \sim \mathrm{Exp}(\gamma - \theta_j \Lambda)$ be mutually independent, and set $S_\gamma := Y_\gamma + \sum_{i=a_{j+1}}^{a_r} X_i$. Then $e^{\theta_j \Lambda t} J_{j+1}(t; \gamma) = \big((\gamma - \theta_j \Lambda)\prod_{i=a_{j+1}}^{a_r} (\gamma_i - \theta_j \Lambda)\big)^{-1} f_{S_\gamma}(t)$, where $f_{S_\gamma}$ is the probability density of $S_\gamma$. Substituting $t = T_j - s$ cancels $e^{-\theta_j \Lambda T_j}$ and $\prod (\gamma_i - \theta_j \Lambda)$ identically:
     $$R_j(\theta_j \Lambda) = \frac{2 - \theta_j}{4 - \theta_j} \cdot \frac{\mathbb{E}\!\left[(T_j - S_{4\Lambda})_+^{d_j - 1}\right]}{\mathbb{E}\!\left[(T_j - S_{2\Lambda})_+^{d_j - 1}\right]}.$$
     Coupling $Y_{4\Lambda} = \frac{2 - \theta_j}{4 - \theta_j} Y_{2\Lambda} < Y_{2\Lambda}$ yields $S_{4\Lambda} < S_{2\Lambda}$ pointwise. Since $s \mapsto (T_j - s)_+^{d_j - 1}$ is non-increasing for every $d_j \ge 1$ (including $\mathbf{1}_{s \le T_j}$ at $d_j = 1$), $\mathbb{E}[(T_j - S_{4\Lambda})_+^{d_j - 1}] \ge \mathbb{E}[(T_j - S_{2\Lambda})_+^{d_j - 1}] > 0$, proving **unconditionally**
     $$R_j(\theta_j \Lambda) \ge \frac{2 - \theta_j}{4 - \theta_j} > \rho.$$
  2. *Upper limit $\beta \to +\infty$:* Because $J_{j+1}(T_j - s; \gamma)$ is continuous and strictly positive at $s = 0$, Watson's Lemma gives $\int_0^{T_j} s^{d_j - 1} e^{-\beta s} J_{j+1}(T_j - s; \gamma)\, ds \sim \frac{(d_j - 1)!}{\beta^{d_j}} J_{j+1}(T_j; \gamma)$, so
     $$\lim_{\beta \to +\infty} R_j(\beta) = \frac{J_{j+1}(T_j;\, 4\Lambda)}{J_{j+1}(T_j;\, 2\Lambda)} < \frac{J_{j+1}(T_{j+1};\, 4\Lambda)}{J_{j+1}(T_{j+1};\, 2\Lambda)} = \rho,$$
     where the strict inequality follows directly from **Lemma 3 (Law A)** because $T_{j+1} < T_j$ and $2\Lambda < 4\Lambda$.
  3. By continuity of $R_j$ on $[\theta_j \Lambda, \infty)$ and the Intermediate Value Theorem, there exists $\beta_j \in (\theta_j \Lambda, \infty)$ such that $R_j(\beta_j) = \rho$, preserving $\gamma_i \ge \theta_j \Lambda$ for all $a_j \le i \le a_r$.

- **Exact Convolution-Commutativity Swap at $M := a_r + 1$:**
  Define $(\lambda, \mu)$ and $(\lambda', \mu')$ as follows:
  - For $a_1 \le k \le a_r$: $\gamma'_k = \gamma_k$ (constructed above); $\lambda'_k = \lambda_k := \frac{1}{2}\gamma_k$ for $k < a_r$; and at $k = a_r$, $\lambda_{a_r} := \frac{\rho}{2}\gamma_{a_r} < \frac{1}{2}\gamma_{a_r}$ while $\lambda'_{a_r} := \frac{1}{2}\gamma_{a_r} = \frac{1}{\rho}\lambda_{a_r}$.
  - At $k \in \{M, M + 1\}$: **swap** $\gamma_M := 2\Lambda, \gamma_{M+1} := 4\Lambda$ versus $\gamma'_M := 4\Lambda, \gamma'_{M+1} := 2\Lambda$, with $\lambda_M := \Lambda, \lambda'_M := \rho \Lambda < \Lambda < 4\Lambda$ (so $\lambda'_{a_r} \lambda'_M = \lambda_{a_r} \lambda_M$!) and $\lambda_{M+1} = \lambda'_{M+1} := \Lambda < \min(2\Lambda, 4\Lambda)$.
  - For all $k \ge M + 2$: choose any identical non-explosive tail, e.g., $\lambda_k = \lambda'_k = 1$, $\gamma_k = \gamma'_k = 2$ ($\mu_k = \mu'_k = 1$).

  Check validity and matching:
  1. Every $\lambda_k, \lambda'_k > 0$ and $\mu_k, \mu'_k \ge \frac{1}{2}\gamma_k > 0$, so both $(\lambda, \mu)$ and $(\lambda', \mu')$ belong to $\Theta_{\mathrm{ne}}(a_1)$ (and differ at $k = a_r, M, M+1$).
  2. For every $j \in \{1, \dots, r\}$ and $a_j \le k \le a_r$, all participating rates are identical, so $q'_{a_j, k}(t) \equiv q_{a_j, k}(t)$.
  3. At $k = M = a_r + 1$: $q'_{a_j, M}(T_j) = (\prod_{i=a_j}^{a_r-1} \lambda_i) \lambda'_{a_r} J_j(T_j; 4\Lambda) = (\prod_{i=a_j}^{a_r-1} \lambda_i) (\frac{1}{\rho} \lambda_{a_r}) (\rho J_j(T_j; 2\Lambda)) = q_{a_j, M}(T_j)$.
  4. At $k = M + 1 = a_r + 2$: because $\lambda'_{a_r} \lambda'_M = \lambda_{a_r} \lambda_M$ and convolution is commutative ($e_{4\Lambda} * e_{2\Lambda} \equiv e_{2\Lambda} * e_{4\Lambda}$), $q'_{a_j, M+1}(t) \equiv q_{a_j, M+1}(t)$ for **all** $t \ge 0$!
  5. For all $k \ge M + 2$: identical tail rates yield $q'_{a_j, k}(t) \equiv q_{a_j, k}(t)$ for **all** $t \ge 0$, and likewise $q'_{m, k}(t) \equiv q_{m, k}(t)$ for all $m \ge M + 2 = a_r + 3$, all $k \ge m$, and all $t \ge 0$. Summing over $k$ yields $S'_{a_j}(T_j) = S_{a_j}(T_j)$ and $p'_{a_j, T_j} = p_{a_j, T_j}$ for all $j = 1, \dots, r$. $\square$

#### Proof of Part (b3)
Apply Part (b1) to the decreasing-age prefix $\{(a_1, T_1), \dots, (a_i, T_i)\}$. Because the constructed aliasing pair differs only on $\{a_i, a_i + 1, a_i + 2\}$ and satisfies $q'_{m, k}(t) \equiv q_{m, k}(t)$ for all $m \ge a_i + 3$ and all $t \ge 0$, and because $a_{i+1} \ge a_i + 3$, every snapshot in $\mathcal{D}$ with $k_0 \ge a_{i+1}$ is matched identically for all $t > 0$. (In the simplest case $i = 1$, i.e., a single snapshot $(a_1, T_1)$ followed by $a_2 \ge a_1 + 3$, one need not even invoke the $\Lambda$-construction: any distinct $\gamma_{a_1+1} \neq \gamma_{a_1+2}$ swapped directly with $\lambda'_{a_1} = \lambda_{a_1} (e_{\gamma_{a_1}} * e_{\gamma_{a_1+1}})(T_1) / (e_{\gamma_{a_1}} * e_{\gamma_{a_1+2}})(T_1)$ and $\lambda'_{a_1+1} = \lambda_{a_1+1} \lambda_{a_1}/\lambda'_{a_1}$ works immediately!) $\square$

#### Proof of Parts (b2) and (b4)(2) — Unified Watson's-Lemma Joint Inductive Aliasing
We prove both simultaneously by allowing a scaling factor $\kappa \in (0, 1]$ on the second snapshot:
- For **Part (b2)**: $k_1 \ge k_0 + 2$, $\kappa = 1$, arbitrary $T_1, T_2 > 0$.
- For **Part (b4)(2)**: $k_1 = k_0 + 1$, $\kappa \in (0, 1)$ arbitrary, $0 < T_1 < T_2$.

We construct two distinct models $(\lambda, \mu), (\lambda', \mu') \in \Theta_{\mathrm{ne}}(k_0)$ satisfying
$$q'_{k_0, k}(T_1) = q_{k_0, k}(T_1) \;\; (\forall k \ge k_0), \qquad q'_{k_1, k}(T_2) = \kappa\, q_{k_1, k}(T_2) \;\; (\forall k \ge k_1).$$

- **Base of divergence ($k_0 \le k \le k_1$):**
  - *In Case (b2) ($k_1 \ge k_0 + 2$, $\kappa = 1$):* Fix $\gamma_{k_0} = \gamma'_{k_0} = 1$, pick $\lambda_{k_0} = \frac{1}{4} < \lambda'_{k_0} = \frac{1}{2}$ and $\gamma_{k_0+1} = 1$, and pick the unique $\gamma'_{k_0+1} > 1$ matching $q'_{k_0, k_0+1}(T_1) = q_{k_0, k_0+1}(T_1)$. For each $k \in \{k_0 + 2, \dots, k_1\}$, fix $\gamma_k = \gamma'_k = 1$ (so $q'_{k_1, k_1}(T_2) = q_{k_1, k_1}(T_2)$ at $k = k_1$) and pick $\lambda_{k-1}, \lambda'_{k-1} \in (0, \frac{1}{2}]$ in the unique ratio matching $q'_{k_0, k}(T_1) = q_{k_0, k}(T_1)$.
  - *In Case (b4)(2) ($k_1 = k_0 + 1$, $\kappa \in (0, 1)$):* Fix $\gamma_{k_0} = \gamma'_{k_0} = 1$, $\gamma_{k_1} = 1$, and set $\gamma'_{k_1} := 1 - \frac{1}{T_2}\ln \kappa > 1$ (so $q'_{k_1, k_1}(T_2) = e^{-\gamma'_{k_1} T_2} = \kappa e^{-\gamma_{k_1} T_2} = \kappa q_{k_1, k_1}(T_2)$). Pick $\lambda_{k_0}, \lambda'_{k_0} \in (0, \frac{1}{2}]$ in the ratio matching $q'_{k_0, k_1}(T_1) = q_{k_0, k_1}(T_1)$.

  In **both** cases, at $k = k_1$ we have $q'_{k_0, k_1}(T_1) = q_{k_0, k_1}(T_1)$, $q'_{k_1, k_1}(T_2) = \kappa q_{k_1, k_1}(T_2)$, $(\lambda, \gamma) \neq (\lambda', \gamma')$ already on $\{k_0, \dots, k_1\}$, and the base invariant
  $$\Delta_{k_1} := 0 - \frac{q_{k_0, k_1-1}(T_1)}{q_{k_0, k_1}(T_1)} < 0.$$

- **Inductive step ($k = k_1 + 1, k_1 + 2, \dots$):**
  Assume valid prefixes $(\lambda_j, \gamma_j)$, $(\lambda'_j, \gamma'_j)$ ($j \le k - 1$, with $\lambda_{k-1}, \lambda'_{k-1}$ not yet chosen) match $q'_{k_0, j}(T_1) = q_{k_0, j}(T_1)$ ($j \le k - 1$) and $q'_{k_1, j}(T_2) = \kappa q_{k_1, j}(T_2)$ ($k_1 \le j \le k - 1$), and satisfy
  $$\Delta_{k-1} := \frac{q_{k_1, k-2}(T_2)}{q_{k_1, k-1}(T_2)} - \frac{q_{k_0, k-2}(T_1)}{q_{k_0, k-1}(T_1)} < 0$$
  (with the convention $q_{k_1, k_1-1} \equiv 0$). Notice that $\kappa$ cancels identically in $q'_{k_1, k-2}(T_2) / q'_{k_1, k-1}(T_2)$, so $\Delta'_{k-1} = \Delta_{k-1} < 0$.

  Define $I_{0, k}(\gamma) := (q_{k_0, k-1} * e_\gamma)(T_1)$, $I_{1, k}(\gamma) := (q_{k_1, k-1} * e_\gamma)(T_2)$, $H_k(\gamma) := I_{0, k}(\gamma)/I_{1, k}(\gamma)$, and analogously $I'_{0, k}, I'_{1, k}, H'_k$. Integrating by parts twice as $\gamma \to +\infty$ gives
  $$I_{0, k}(\gamma) = \frac{q_{k_0, k-1}(T_1)}{\gamma}\!\left(1 - \frac{\alpha_{0, k-1}}{\gamma} + O(\gamma^{-2})\right), \qquad I_{1, k}(\gamma) = \frac{q_{k_1, k-1}(T_2)}{\gamma}\!\left(1 - \frac{\alpha_{1, k-1}}{\gamma} + O(\gamma^{-2})\right),$$
  where $\alpha_{0, k-1} := \frac{d}{dt}\ln q_{k_0, k-1}(T_1) = \lambda_{k-2}\frac{q_{k_0, k-2}(T_1)}{q_{k_0, k-1}(T_1)} - \gamma_{k-1}$ and $\alpha_{1, k-1} := \frac{d}{dt}\ln q_{k_1, k-1}(T_2) = \lambda_{k-2}\frac{q_{k_1, k-2}(T_2)}{q_{k_1, k-1}(T_2)} - \gamma_{k-1}$ by the forward ODE (Lemma 1(2)). The $-\gamma_{k-1}$ terms cancel identically: $\alpha_{1, k-1} - \alpha_{0, k-1} = \lambda_{k-2} \Delta_{k-1} < 0$, and identically $\alpha'_{1, k-1} - \alpha'_{0, k-1} = \lambda'_{k-2} \Delta_{k-1} < 0$. Setting $L_k := q_{k_0, k-1}(T_1) / q_{k_1, k-1}(T_2)$, we obtain as $\gamma, \gamma' \to +\infty$:
  $$H_k(\gamma) = L_k\!\left(1 + \frac{\lambda_{k-2} \Delta_{k-1}}{\gamma} + O(\gamma^{-2})\right) \longrightarrow L_k^-, \qquad \kappa\, H'_k(\gamma') = L_k\!\left(1 + \frac{\lambda'_{k-2} \Delta_{k-1}}{\gamma'} + O((\gamma')^{-2})\right) \longrightarrow L_k^-.$$
  Furthermore, for any $\lambda_{k-1} > 0$,
  $$\Delta_k = \frac{1}{\lambda_{k-1}}\!\left(\frac{q_{k_1, k-1}(T_2)}{I_{1, k}(\gamma_k)} - \frac{q_{k_0, k-1}(T_1)}{I_{0, k}(\gamma_k)}\right) = \frac{1}{\lambda_{k-1}}\!\Big(\lambda_{k-2}\Delta_{k-1} + O(\gamma_k^{-1})\Big) < 0$$
  for all $\gamma_k \ge M_k$ (with $M_k > 0$ independent of $\lambda_{k-1}$). Because both $H_k([M_k, \infty))$ and $\kappa H'_k([M_k, \infty))$ approach $L_k$ continuously from below, they share a non-empty open interval $(L_k - \delta_k, L_k)$; picking any $y_k \in (L_k - \delta_k, L_k)$ yields $\gamma_k, \gamma'_k \ge M_k$ such that $H_k(\gamma_k) = \kappa H'_k(\gamma'_k)$ and $\Delta_k < 0$.

  Finally, set $r_k := \kappa\, I_{1, k}(\gamma_k) / I'_{1, k}(\gamma'_k) > 0$, choose any $\lambda_{k-1} \in (0, \min(\frac{1}{2}\gamma_{k-1}, \frac{1}{2}\gamma'_{k-1}/r_k)]$, and set $\lambda'_{k-1} := r_k \lambda_{k-1}$. Then:
  1. $q'_{k_1, k}(T_2) = \lambda'_{k-1} I'_{1, k}(\gamma'_k) = \kappa\, \lambda_{k-1} I_{1, k}(\gamma_k) = \kappa\, q_{k_1, k}(T_2)$;
  2. $q'_{k_0, k}(T_1) = \lambda'_{k-1} H'_k(\gamma'_k) I'_{1, k}(\gamma'_k) = \lambda_{k-1} H_k(\gamma_k) I_{1, k}(\gamma_k) = q_{k_0, k}(T_1)$;
  3. $\mu_{k-1} \ge \frac{1}{2}\gamma_{k-1} > 0$ and $\mu'_{k-1} \ge \frac{1}{2}\gamma'_{k-1} > 0$.

  By induction, the resulting infinite sequences $(\lambda, \mu)$ and $(\lambda', \mu')$ satisfy $\sum \mu_k/\gamma_k \ge \sum \frac{1}{2} = \infty$ and $\sum \mu'_k/\gamma'_k \ge \sum \frac{1}{2} = \infty$, hence lie in $\Theta_{\mathrm{ne}}(k_0)$ and satisfy all matching identities (with $S'_{k_1}(T_2) = \kappa S_{k_1}(T_2)$ and $p'_{k_1, T_2} = p_{k_1, T_2}$).

#### Proof of Part (b4)(1)
Directly from Lemma 6: for $(\lambda_k \equiv \lambda, \gamma_k \equiv \gamma_0)$ and $(\lambda'_k \equiv \lambda \frac{cT}{1-e^{-cT}}, \gamma'_k = \gamma_0 + c(k - k_0))$ with $0 < c \le c_{\max}$, every $m \ge k_0$ and $k \ge m$ satisfies
$$q'_{m, k}(T) = e^{-(\gamma_0 + c(m - k_0)) T} \frac{(\lambda T)^{k - m}}{(k - m)!} = e^{-c(m - k_0) T}\, q_{m, k}(T).$$
Dividing by $\sum_{k \ge m} q'_{m, k}(T) = e^{-c(m - k_0) T} S_m(T)$ cancels $e^{-c(m - k_0) T}$ identically for every $m \ge k_0$, giving $p'_{m, T} = p_{m, T}$ for all $m \ge k_0$, while at $m = k_0$ the prefactor is $e^0 = 1$, giving $S'_{k_0}(T) = S_{k_0}(T)$. $\square$

---

## 6. Quantitative Conditioning, Fisher Information, & Huntington's Sample Complexity

Theorem 2 guarantees mathematical global injectivity from two donor ages $0 < T_1 < T_2$ at a single allele $k_0$. We now quantify **how well-conditioned** this inverse problem is under finite-cell sampling noise, revealing a stark divergence between mathematical identifiability and single-CAG statistical resolution in the accelerating expansion / toxicity-threshold regime of Huntington's disease.

### Theorem 4 (Exact Block-Triangular Log-Jacobian & Two-Regime Residence-Time Conditioning)

Consider the single-allele two-age forward map $(\lambda_{k-1}, \gamma_k)_{k \ge k_0+1} \mapsto (\ln q_k(T_1), \ln q_k(T_2))_{k \ge k_0+1}$ (with $\gamma_{k_0}$ fixed by $q_{k_0}(T_1)$). For each $k \ge k_0 + 1$, let $m_k(T) := m_{k_0 \to k}(T; \gamma_k) = \mathbb{E}[T - \tau_k \mid K(T) = k]$ denote the conditional backward residence time in repeat state $k$ at age $T$, and let $\Delta m_k := m_k(T_2) - m_k(T_1) > 0$.

1. **Exact Augmented Identity & Block-Triangular Sensitivity:** For all $k \ge k_0 + 1$ and $T > 0$,
   $$m_k(T) = \frac{(e_{\gamma_k} * q_{k_0, k})(T)}{q_{k_0, k}(T)},$$
   and the $2 \times 2$ diagonal block of the log-Jacobian with respect to $(\ln \lambda_{k-1}, \gamma_k)$ is
   $$J_k = \begin{pmatrix} 1 & -m_k(T_1) \\ 1 & -m_k(T_2) \end{pmatrix}, \qquad \det(J_k) = -\Delta m_k < 0, \qquad J_k^{-1} = \frac{1}{\Delta m_k} \begin{pmatrix} m_k(T_2) & -m_k(T_1) \\ 1 & -1 \end{pmatrix}.$$
   Hence, holding prior states exact, relative observation perturbations $(\delta \ln q_k(T_1), \delta \ln q_k(T_2))$ induce local parameter errors
   $$\frac{\delta \gamma_k}{\gamma_k} = \frac{\delta \ln q_k(T_1) - \delta \ln q_k(T_2)}{\gamma_k\, \Delta m_k}, \qquad \delta \ln \lambda_{k-1} = \frac{m_k(T_2)\,\delta \ln q_k(T_1) - m_k(T_1)\,\delta \ln q_k(T_2)}{\Delta m_k},$$
   with dimensionless relative condition number $\kappa_{\mathrm{rel}, k} := (\gamma_k\, \Delta m_k)^{-1}$.
2. **Exact Covariance Derivative Identity:** For all $k \ge k_0 + 2$ and $T > 0$, setting $g_{k-1}(t) := \ln q_{k_0, k-1}(t)$,
   $$\frac{\partial m_k(T)}{\partial T} = \operatorname{Cov}\!\Big(U_{k, T},\; g'_{k-1}(T - U_{k, T})\Big) > 0, \qquad \Delta m_k = \int_{T_1}^{T_2} \operatorname{Cov}\!\Big(U_{k, T},\; g'_{k-1}(T - U_{k, T})\Big)\, dT.$$
3. **Sharp Scaling Across Kinetic Regimes:**
   - *(Constant-rate benchmark $\gamma_j \equiv \gamma$):* $U_{k, T} / T \sim \mathrm{Beta}(1, k - k_0)$, yielding the exact closed form
     $$m_k(T) = \frac{T}{k - k_0 + 1}, \qquad \Delta m_k = \frac{T_2 - T_1}{k - k_0 + 1}, \qquad \kappa_{\mathrm{rel}, k} = \frac{k - k_0 + 1}{\gamma (T_2 - T_1)}.$$
   - *(High-exit-rate / threshold-toxicity regime $\gamma_k \to \infty$ with prior states fixed):*
     - For $k \ge k_0 + 2$:
       $$m_k(T) = \frac{1}{\gamma_k} - \frac{g'_{k-1}(T)}{\gamma_k^2} + O(\gamma_k^{-3}) \implies \Delta m_k = \frac{g'_{k-1}(T_1) - g'_{k-1}(T_2)}{\gamma_k^2} + O(\gamma_k^{-3}),$$
       so $\kappa_{\mathrm{rel}, k} = (\gamma_k\, \Delta m_k)^{-1} \sim \frac{\gamma_k}{g'_{k-1}(T_1) - g'_{k-1}(T_2)}$ grows **linearly in $\gamma_k$** (and the absolute sensitivity $1/\Delta m_k$ grows **quadratically in $\gamma_k^2$**).
     - For $k = k_0 + 1$ ($g'_{k_0}(T) \equiv -\gamma_{k_0}$): $\Delta m_{k_0+1} \sim T_1 e^{-(\gamma_{k_0+1} - \gamma_{k_0}) T_1}$ decays **exponentially** in $(\gamma_{k_0+1} - \gamma_{k_0}) T_1$.

**Proof.**
*(1)* Differentiating $q_{k_0, k}(T) = \lambda_{k-1} \int_0^T e^{-\gamma_k u} q_{k_0, k-1}(T - u)\, du$ gives $\frac{\partial \ln q_{k_0, k}(T)}{\partial \ln \lambda_{k-1}} = 1$ and $-\frac{\partial q_{k_0, k}(T)}{\partial \gamma_k} = \lambda_{k-1} \int_0^T u e^{-\gamma_k u} q_{k_0, k-1}(T - u)\, du = \lambda_{k-1} (e_{\gamma_k} * e_{\gamma_k} * q_{k_0, k-1})(T) = (e_{\gamma_k} * q_{k_0, k})(T)$ since $(e_\gamma * e_\gamma)(u) = u e^{-\gamma u}$. Dividing by $q_{k_0, k}(T)$ gives $m_k(T) = (e_{\gamma_k} * q_{k_0, k})(T)/q_{k_0, k}(T)$ and the exact $2 \times 2$ block $J_k$ and its inverse.

*(2)* For $k \ge k_0 + 2$, $q_{k_0, k-1}(0) = 0$, so differentiating $\int_0^T h(u) e^{-\gamma_k u} q_{k_0, k-1}(T - u)\, du$ with respect to $T$ has zero boundary term at $u = T$ and multiplies the integrand by $q'_{k_0, k-1}(T - u)/q_{k_0, k-1}(T - u) = g'_{k-1}(T - u)$. Applying the quotient rule to $m_k(T) = \frac{\int_0^T u e^{-\gamma_k u} q_{k_0, k-1}(T - u)\, du}{\int_0^T e^{-\gamma_k u} q_{k_0, k-1}(T - u)\, du}$ yields $\frac{\partial m_k}{\partial T} = \mathbb{E}[U_{k, T}\, g'_{k-1}(T - U_{k, T})] - \mathbb{E}[U_{k, T}]\,\mathbb{E}[g'_{k-1}(T - U_{k, T})] = \operatorname{Cov}(U_{k, T}, g'_{k-1}(T - U_{k, T}))$. Because $g_{k-1}$ is strictly concave on $(0, \infty)$ (Lemma 2), $u \mapsto g'_{k-1}(T - u)$ is strictly increasing on $(0, T)$, so Chebyshev's association inequality gives strict positivity.

*(3)* When $\gamma_j \equiv \gamma$, $e^{-\gamma u} q_{k_0, k-1}(T - u) \propto (T - u)^{k - k_0 - 1} e^{-\gamma T}$, so $\mathbb{E}[U_{k, T}] = \frac{\int_0^T u(T - u)^{n-1}\,du}{\int_0^T (T-u)^{n-1}\,du} = \frac{T}{n+1}$ ($n = k - k_0$). For large $\gamma_k$, integrating $u^r e^{-\gamma_k u} q_{k_0, k-1}(T - u)$ by parts gives $\int_0^T e^{-\gamma_k u} q_{k-1}(T-u)\,du = q_{k-1}(T)\big(\gamma_k^{-1} - g'_{k-1}(T)\gamma_k^{-2} + (q''_{k-1}(T)/q_{k-1}(T))\gamma_k^{-3} + O(\gamma_k^{-4})\big) = q_{k-1}(T)\gamma_k^{-1}(1 - g'_{k-1}(T)\gamma_k^{-1} + O(\gamma_k^{-2}))$ and $\int_0^T u e^{-\gamma_k u} q_{k-1}(T-u)\,du = q_{k-1}(T)\gamma_k^{-2}(1 - 2 g'_{k-1}(T)\gamma_k^{-1} + O(\gamma_k^{-2}))$; dividing yields $m_k(T) = \gamma_k^{-1} - g'_{k-1}(T)\gamma_k^{-2} + O(\gamma_k^{-3})$, and subtracting $T_1$ from $T_2$ gives $\Delta m_k = (g'_{k-1}(T_1) - g'_{k-1}(T_2))\gamma_k^{-2} + O(\gamma_k^{-3})$ (with $g'_{k-1}(T_1) - g'_{k-1}(T_2) > 0$ strictly by Lemma 2). At $k = k_0 + 1$, $U_{k_0+1, T}$ is $\mathrm{Exp}(\Delta_\gamma)$ truncated to $[0, T]$ with $\Delta_\gamma = \gamma_{k_0+1} - \gamma_{k_0}$, so $m_{k_0+1}(T) = \Delta_\gamma^{-1} - \frac{T e^{-\Delta_\gamma T}}{1 - e^{-\Delta_\gamma T}}$, giving $\Delta m_{k_0+1} \sim T_1 e^{-\Delta_\gamma T_1}$ as $\Delta_\gamma \to \infty$. $\square$

### Theorem 5 (Exact Path-Space Fisher Information, Loewner DPI, & Sample-Complexity Bounds)

Suppose $(\lambda, \mu) \in \Theta_{\mathrm{ne}}(k_0)$ is non-explosive and a cross-sectional study samples $M_j$ independent neurons starting at $k_0$ at donor ages $T_j$ ($j = 1, \dots, m$), observing each neuron's state $Y_{j, \ell} = K_{j, \ell}(T_j) \in \mathbb{Z}_+ \cup \{\Delta\}$ (multinomial with probabilities $q_{k_0, k}(T_j)$ and $1 - S_{k_0}(T_j)$). Let $\theta_S$ be any finite interior subset of rate parameters $(\lambda_k, \mu_k)$ with $\mu_k > 0$ for every $\mu_k \in \theta_S$, and let $I_{\mathrm{snap}}(\theta_S)$ be the exact cross-sectional Fisher information matrix.

1. **Exact Continuous-Path Fisher Information & Loewner Data Processing Inequality:**
   If the full continuous-time trajectories $X_{j, \ell} = (K_{j, \ell}(t))_{0 \le t \le T_j}$ were observed, the path-space Fisher information matrix $I_{\mathrm{path}}(\theta_S)$ is **exact diagonal** with entries
   $$I_{\mathrm{path}}(\lambda_k) = \frac{1}{\lambda_k} \sum_{j=1}^m M_j \int_0^{T_j} q_{k_0, k}(t)\, dt, \qquad I_{\mathrm{path}}(\mu_k) = \frac{1}{\mu_k} \sum_{j=1}^m M_j \int_0^{T_j} q_{k_0, k}(t)\, dt,$$
   and in the orthogonal reparameterization $(\gamma_k, \pi_k) := (\lambda_k + \mu_k, \lambda_k/\gamma_k)$, the total exit-rate path Fisher information is $I_{\mathrm{path}}(\gamma_k) = \frac{1}{\gamma_k} \sum_{j=1}^m M_j \int_0^{T_j} q_{k_0, k}(t)\, dt$ (satisfying $I_{\mathrm{path}}(\gamma_k)^{-1} = I_{\mathrm{path}}(\lambda_k)^{-1} + I_{\mathrm{path}}(\mu_k)^{-1}$).
   In the Loewner positive-semidefinite order,
   $$I_{\mathrm{snap}}(\theta_S) \preceq I_{\mathrm{path}}(\theta_S).$$
2. **Universal Cramér–Rao Sample-Complexity Lower Bound:** For **any** unbiased estimator $(\hat{\lambda}_k, \hat{\mu}_k)$ (and $\hat{\gamma}_k := \hat{\lambda}_k + \hat{\mu}_k$) from cross-sectional data,
   $$\frac{\operatorname{Var}(\hat{\lambda}_k)}{\lambda_k^2} \ge \frac{1}{\lambda_k \sum_{j=1}^m M_j \int_0^{T_j} q_{k_0, k}(t)\, dt}, \qquad \frac{\operatorname{Var}(\hat{\mu}_k)}{\mu_k^2} \ge \frac{1}{\mu_k \sum_{j=1}^m M_j \int_0^{T_j} q_{k_0, k}(t)\, dt}, \qquad \frac{\operatorname{Var}(\hat{\gamma}_k)}{\gamma_k^2} \ge \frac{1}{\gamma_k \sum_{j=1}^m M_j \int_0^{T_j} q_{k_0, k}(t)\, dt}.$$
   In particular, achieving relative standard error $\varepsilon$ on $\mu_k$ (resp. $\gamma_k$) requires at least $\varepsilon^{-2}$ expected neuron deaths (resp. total exits) occurring specifically at repeat length $k$.
3. **Two-Age Direct Deconvolution Variance Inflation:** For direct two-age local inversion ($M_1 = M_2 = M$ at $T_1 < T_2$) via Algorithm 1, delta-method propagation through $J_k^{-1}$ (even with an oracle for prior states $j < k$) yields relative variance for $\gamma_k$
   $$\frac{\operatorname{Var}(\hat{\gamma}_k)}{\gamma_k^2} \approx \frac{1}{M\, (\gamma_k\, \Delta m_k)^2} \left(\frac{1}{q_{k_0, k}(T_1)} + \frac{1}{q_{k_0, k}(T_2)}\right),$$
   requiring $M_{\mathrm{local}}(\gamma_k, \varepsilon) \approx \varepsilon^{-2} \kappa_{\mathrm{rel}, k}^2 \big(q_k(T_1)^{-1} + q_k(T_2)^{-1}\big)$ neurons per age—amplified relative to $M_{\mathrm{path}}(\gamma_k, \varepsilon)$ by $\kappa_{\mathrm{rel}, k}^2 \gamma_k (\mathrm{occ}_1(k)+\mathrm{occ}_2(k)) (q_k(T_1)^{-1} + q_k(T_2)^{-1})$.

**Proof.**
*(1)* For a single CTMC path $X = (K(t))_{0 \le t \le T}$, the Radon–Nikodym log-likelihood is $\ell_{\mathrm{path}}(\lambda, \mu; X) = \sum_{k \ge k_0} [N_k^{\mathrm{b}}(T)\ln\lambda_k + N_k^{\mathrm{d}}(T)\ln\mu_k - (\lambda_k + \mu_k) O_k(T)]$, where $O_k(T) = \int_0^T \mathbf{1}_{\{K(t)=k\}}\, dt$ has expectation $\int_0^T q_{k_0, k}(t)\, dt$ and $N_k^{\mathrm{b}}(T), N_k^{\mathrm{d}}(T)$ count birth/death transitions out of $k$ with expectations $\lambda_k \mathbb{E}[O_k(T)], \mu_k \mathbb{E}[O_k(T)]$. Differentiating twice gives $-\mathbb{E}[\partial^2_{\lambda_k} \ell_{\mathrm{path}}] = \lambda_k^{-1}\int_0^T q_{k_0, k}(t)\, dt$, $-\mathbb{E}[\partial^2_{\mu_k} \ell_{\mathrm{path}}] = \mu_k^{-1}\int_0^T q_{k_0, k}(t)\, dt$, and zero off-diagonals. Summing over independent neurons gives $I_{\mathrm{path}}(\theta_S)$. Since $Y = K(T)$ is a measurable function of $X$, differentiating $p_\theta(Y) = \int p_\theta(x)\,d\nu_Y(x)$ gives $s_{\mathrm{snap}}(\theta; Y) = \mathbb{E}_\theta[s_{\mathrm{path}}(\theta; X) \mid Y]$, so by the law of total covariance,
$$I_{\mathrm{path}}(\theta_S) - I_{\mathrm{snap}}(\theta_S) = \mathbb{E}_\theta\Big[\operatorname{Cov}_\theta\big(s_{\mathrm{path}}(\theta_S; X) \;\big|\; Y\big)\Big] \succeq 0.$$
*(2)* Inverting $I_{\mathrm{snap}}(\theta_S) \preceq I_{\mathrm{path}}(\theta_S)$ in the Loewner order yields $\operatorname{Cov}(\hat{\theta}_S) \succeq I_{\mathrm{snap}}(\theta_S)^{-1} \succeq I_{\mathrm{path}}(\theta_S)^{-1}$, whose diagonal entries give the stated bounds. *(3)* Immediate from $\operatorname{Var}(\ln \hat{q}_k(T_j)) \approx (M q_k(T_j))^{-1}$ and Theorem 4(1). $\square$

---

### Biological Implications for Huntington's Disease (Handsaker et al., *Cell* 2025)

To illustrate Theorems 2–5 on realistic striatal medium spiny neuron (MSN) kinetics, we calibrate a birth-with-killing model starting at inherited allele $k_0 = 42$ CAG ($K_{\mathrm{hd}} = 260$, $k \le 301$, converged tail $q_{301}(60) = 2.04\times 10^{-8}$) with superlinear somatic expansion $\lambda_k = c ((k - 36)/6)^{1.5}\;\text{yr}^{-1}$ (normalized to mean $42 \to 150$ CAG transit time of $55\;\text{yr}$: $\lambda_{42} = 0.177\;\text{yr}^{-1}$, $\lambda_{80} = 3.53\;\text{yr}^{-1}$, $\lambda_{150} = 14.70\;\text{yr}^{-1}$) and threshold neuronal death $\mu_k = 0.002 + 2.0/(1 + e^{-(k-150)/4})\;\text{yr}^{-1}$, observed at $T_1 = 45\;\text{yr}$ ($S_{42}(45) = 76.90\%$, $1.52\%$ of survivors at CAG $\ge 150$) and $T_2 = 60\;\text{yr}$ ($S_{42}(60) = 26.19\%$, $4.56\%$ of survivors at CAG $\ge 150$). Exact augmented-propagator values from [`verify_proof.py`](./verify_proof.py):

| CAG $k$ | $\lambda_k$ ($\text{yr}^{-1}$) | $\mu_k$ ($\text{yr}^{-1}$) | $q_k(45)$ | $q_k(60)$ | $m_k(45)$ (yr) | $\Delta m_k$ (yr) | $\kappa_{\mathrm{rel}, k} = (\gamma_k \Delta m_k)^{-1}$ | $M_{\mathrm{path}}(\mu_k, 10\%)$ per age | $M_{\mathrm{path}}(\gamma_k, 10\%)$ per age | $M_{\mathrm{local}}(\gamma_k, 10\%)$ per age |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 43 | 0.224 | 0.002 | $1.04\times 10^{-3}$ | $7.58\times 10^{-5}$ | 15.22 | $2.43$ | 1.82 | $5.71\times 10^3$ | $5.06\times 10^1$ | $4.70\times 10^6$ |
| 50 | 0.633 | 0.002 | $1.05\times 10^{-2}$ | $1.14\times 10^{-3}$ | 1.973 | $1.17\times 10^{-1}$ | 13.51 | $1.71\times 10^4$ | $5.40\times 10^1$ | $1.78\times 10^7$ |
| 60 | 1.420 | 0.002 | $1.50\times 10^{-2}$ | $2.53\times 10^{-3}$ | 0.749 | $3.04\times 10^{-2}$ | 23.16 | $4.30\times 10^4$ | $6.05\times 10^1$ | $2.48\times 10^7$ |
| 80 | 3.525 | 0.002 | $1.01\times 10^{-2}$ | $3.12\times 10^{-3}$ | 0.286 | $7.36\times 10^{-3}$ | 38.53 | $1.35\times 10^5$ | $7.63\times 10^1$ | $6.22\times 10^7$ |
| 100 | 6.183 | 0.002 | $5.87\times 10^{-3}$ | $2.77\times 10^{-3}$ | 0.161 | $3.03\times 10^{-3}$ | 53.29 | $2.84\times 10^5$ | $9.20\times 10^1$ | $1.51\times 10^8$ |
| 120 | 9.297 | 0.003 | $3.56\times 10^{-3}$ | $2.33\times 10^{-3}$ | 0.107 | $1.57\times 10^{-3}$ | 68.29 | $3.19\times 10^5$ | $1.06\times 10^2$ | $3.32\times 10^8$ |
| 140 | 12.808 | 0.154 | $2.16\times 10^{-3}$ | $1.83\times 10^{-3}$ | 0.077 | $9.11\times 10^{-4}$ | 84.71 | $1.05\times 10^4$ | $1.25\times 10^2$ | $7.23\times 10^8$ |
| **150** | **14.699** | **1.002** | $1.23\times 10^{-3}$ | $1.16\times 10^{-3}$ | **0.063** | **$6.50\times 10^{-4}$** | **98.01** | **$2.82\times 10^3$** | **$1.80\times 10^2$** | **$1.61\times 10^9$** |
| 155 | 15.677 | 1.557 | $7.32\times 10^{-4}$ | $7.26\times 10^{-4}$ | 0.058 | $5.50\times 10^{-4}$ | 105.44 | $3.02\times 10^3$ | $2.73\times 10^2$ | $3.05\times 10^9$ |
| 160 | 16.675 | 1.850 | $4.02\times 10^{-4}$ | $4.17\times 10^{-4}$ | 0.054 | $4.85\times 10^{-4}$ | 111.25 | $4.59\times 10^3$ | $4.58\times 10^2$ | $6.05\times 10^9$ |
| 170 | 18.732 | 1.989 | $1.20\times 10^{-4}$ | $1.36\times 10^{-4}$ | 0.048 | $4.01\times 10^{-4}$ | 120.23 | $1.41\times 10^4$ | $1.35\times 10^3$ | $2.27\times 10^{10}$ |

**Three Concrete Experimental Design Prescriptions for HD/C9orf72/SCA Studies:**
1. **Age-Stratify Within Fixed Inherited Alleles (Avoid the HD Cohort Paradox):** Sampling distinct inherited alleles $k_0 = 40, 41, 42, 43, 44$ only at their respective clinical ages of death $60, 55, 50, 45, 40\;\text{yr}$ is **formally non-identifiable** (Theorem 3(b1)). Including **at least two donor ages for the same inherited allele** (e.g., pre-manifest accidental-death and manifest end-stage donors carrying $k_0 = 42$) immediately restores global non-parametric identifiability (Theorem 2).
2. **Survival Counts Are Required Per Allele Seed, Not Just Once Across Distinct Alleles:** For a two-age same-allele design, **one** absolute MSN survival count $S_{k_0}(T_1)$ suffices to break the constant death-rate gauge and identify the entire $(\lambda_k, \mu_k)$ curve (Theorem 2(b)–(c)); moreover, conditioned snRNA-seq repeat histograms $(p_{k_0, T_1}, p_{k_0, T_2})$ **alone** already uniquely identify the entire expansion-velocity curve $(\lambda_k)_{k \ge k_0}$ (Theorem 2(a))! By contrast, cross-allele designs without repeated ages require absolute survival counts at **every** allele in the identifying seed (Theorem 3(b4)).
3. **Smooth/Binned Regularization Is Statistically Mandatory Above ~80–150 Repeats:** At $k = 150$, a neuron resides in repeat state $150$ for only $m_{150} \approx 23\;\text{days}$, and a $15\;\text{yr}$ age gap changes this residence time by only $\Delta m_{150} \approx 5.7\;\text{hours}$, making single-repeat non-parametric deconvolution require $\sim 10^9$ neurons per donor whereas smooth/binned models over $\sim 10\text{–}20$ CAG windows aggregate residence time to $\sim 1\;\text{yr}$ and operate near the $M_{\mathrm{path}} \sim 10^4$-cell regime achievable by modern snRNA-seq.

---

## 7. Computational Verification Summary

All symbolic identities, arbitrary-precision inversions (60–100 digits via `mpmath`), aliasing counterexamples, edge cases (confluent poles $\gamma_i = \gamma_j$ and zero-death boundary $\mu_k = 0$), and conditioning/DPI bounds are verified reproducibly in [`verify_proof.py`](./verify_proof.py) (`/usr/bin/python3` with `sympy 1.14.0`, `mpmath`, `numpy 2.0.2`, `scipy 1.13.1`). Every suite passes with zero errors:

| Suite | Verified Theorems / Claims | Precision / Engine | Key Verified Metric |
|---|---|---|---|
| **Check 1** | Lemmas 2, 6, Thm. 4 exact identities (affine ODE & $c\to 0$, log-concavity, residence time $m_k = (e_{\gamma_k}*q_k)/q_k$, constant-rate $\Delta m_k = \Delta T/(n+1)$) | Exact symbolic (`sympy 1.14.0`) | Identically `0` residual on all 5 symbolic checks |
| **Check 2** | Thm. 2(a)–(c) two-age inversion, missing $S_2$ algebraic recovery, conditioned-only shift gauge ($c=0.37$), generic + confluent ($\gamma_k \equiv 1$, $\mu_0=\mu_2=0$) | 100-digit `mpmath` | Missing $S_2$ err $\le 10^{-101}$; max $\|\delta\gamma\|, \|\delta\lambda\| \le 1.03\times 10^{-80}$; gauge err $\le 1.70\times 10^{-80}$ |
| **Check 3** | Thm. 1(a) $S(T)=1$ rigidity; Thm. 1(b)–(c) & Thm. 3(b4)(1) affine-death gauge (all $m=0..7$); general Karlin–Proschan MLR aliasing ($k^*=1$, $\mu_k=0$ elsewhere) | 60-digit `mpmath` | $S(T)=1$ err $= 2.98\times 10^{-51}$; linear-death $p_{m,50}$ err $= 7.19\times 10^{-61}$; MLR alias err $= 3.06\times 10^{-51}$ with strictly decreasing $R_k(t) > 1$ |
| **Check 4** | Thm. 3(a) Seed Type 2 same-age $\{(0,3),(1,3)\}$ recovery & Gap-2 backward recovery from known tail $k \ge 2$ + single $(0, 2.2)$ | 60-digit `mpmath` | Same-age recovery err $\le 8.16\times 10^{-54}$; Gap-2 backward recovery err $= 3.78\times 10^{-53}$ |
| **Check 5** | Thm. 3(b1) decreasing-age swap ($m=2$ at $1.01/1.0$, $m=4$ consecutive & gapped, 5-allele HD cohort $40..44$ CAG at $60..40$ yr); Thm. 3(b3) Gap-3 swap; Thm. 3(b2) Watson's-Lemma allele-gap $\{(0,1),(2,2)\}$; Thm. 3(b4)(2) missing-$S_1(T_2)$ aliasing ($\kappa=0.8$) | 60-digit `mpmath` | Decreasing-age HD 5-allele match err $= 2.89\times 10^{-54}$ (tail err $= 0.0$); Gap-3 err $= 2.20\times 10^{-61}$; allele-gap & missing-$S$ match err $\le 5.42\times 10^{-52}$ with $\mu_k/\gamma_k \ge 0.60$ |
| **Check 6** | Thm. 4 $\gamma_k^{-2}$ asymptotic law; Thm. 5 Loewner DPI $I_{\mathrm{path}} - I_{\mathrm{snap}} \succeq 0$ & Cramér–Rao inflation; converged ($K_{\mathrm{hd}}=260$, $k\le 301$) calibrated Handsaker-2025 HD table | 40-digit `mpmath` + `scipy` | $\Delta m \gamma_k^2/(g'(T_1)-g'(T_2)) = 1.0090$ at $\gamma_k=200$; $\lambda_{\min}(I_{\mathrm{path}}-I_{\mathrm{snap}}) = 6.96\times 10^{-3} \ge 0$; HD $\kappa_{\mathrm{rel},150} = 98.01$, $q_{301}(60)=2.04\times 10^{-8}$ |

