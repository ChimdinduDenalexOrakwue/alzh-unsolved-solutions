import HuntingtonCAG

/-!
# Birth–Death–Killing CTMC with Somatic Contractions (`k → k - 1`)

Machine-checked Lean 4 formalization of the tridiagonal birth–death–killing (BDK)
continuous-time Markov chain on repeat lengths `Fin (N + 1)` extending `HuntingtonCAG.Model`
with backward contraction transitions:

- Forward expansion `k → k + 1` at rate `b_k ≥ 0` (generalizing `λ_k`),
- Backward contraction `k → k - 1` at rate `c_k ≥ 0` (with reflecting lower boundary `c_0 = 0`),
- Cell killing / neuronal death `k → Δ` at hazard `d_k ≥ 0` (generalizing `μ_k`),
- Total exit rate `γ_k = b_k + c_k + d_k`.

## Main Theorems
1. `bdk_generator_tridiagonal`, `bdk_generator_row_sum`, `bdk_master_eq_continuity`:
   Exact tridiagonal generator `Q`, sub-Markovian killing row sum `-d_k`, and discrete
   continuity equation `q'_k = J_{k-1} - J_k - d_k q_k` in terms of net edge fluxes
   `J_k = b_k q_k - c_{k+1} q_{k+1}`.
2. `bdk_survival_mass_balance`: Exact telescoping cancellation of expansion/contraction
   fluxes giving `S'(t) = -∑ d_k q_k(t)` and integral probability conservation.
3. `bdk_pure_birth_support_preserved` & `bdk_contraction_breaks_pure_birth_support`:
   Sharp support contrast with pure birth–killing (`c ≡ 0`): pure birth–killing enforces
   `q_j(t) = 0` for all `j < k₀` and all `t`, whereas `c_{k₀} > 0` forces strictly positive
   leftward leakage `q_{k₀-1}(t) > 0` for all sufficiently small `t > 0`.
4. `bdk_return_loop_log_curvature`: Exact second log-derivative at `t = 0`:
   `(ln q_{k₀})''(0) = b_{k₀} c_{k₀+1} + c_{k₀} b_{k₀-1}`, identically zero when `c ≡ 0`
   and strictly positive whenever any adjacent expansion–contraction loop is active.
5. `bdk_uniform_killing_shift_gauge`: Uniform killing offset `d_k ↦ d_k + α` leaves
   conditioned survivor distributions `p_k(t)` identically invariant for all `t`, and is
   uniquely broken by any single absolute survival count `S(T)`.
6. `bdk_diagonal_similarity_gauge` & `bdk_similarity_gauge_nontrivial_exists`:
   Exact diagonal similarity `Q' = D⁻¹ Q D` preserving all exit rates `γ_k`, all edge-loop
   products `b_k c_{k+1}`, and all diagonal return curves `q_{k₀,k₀}(t)` for all `t`, with
   an explicit killing-admissible continuous alias family whenever `d_k > 0`.
7. `bdk_single_age_flux_aliasing`: Exact `N`-dimensional continuous edge-circulation alias
   manifold matching any positive single-age profile `u` AND its entire instantaneous
   master-equation velocity `Qᵀ u`, net edge fluxes `J_k(u)`, and killing rates `d_k`.
8. `bdk_homogeneous_moment_aliasing_and_fano` & `bdk_homogeneous_moment_odes`:
   Exact mean-and-survival aliasing `(b + δ, c + δ, d)` (including pure birth–killing alias
   `(b - c, 0, d)`), exact recovery of `(b, c, d)` from drift + diffusivity + survival,
   exact Fano-factor contraction criterion `c > 0 ↔ D/v > 1`, and derivation of the exact
   conditioned mean (`μ₁' = b - c`) and variance (`V' = b + c`) ODEs on interior-supported
   solutions.
9. `bdk_two_age_edge_flux_identifiable_iff` & `bdk_generator_matrix_determines_rates`
   (formerly `bdk_short_time_generator_identifiability`, deprecated alias retained):
   Necessary and sufficient 2-age likelihood-ratio condition breaking edge-circulation
   aliasing (`u₁(k+1)/u₁(k) ≠ u₂(k+1)/u₂(k)`), plus algebraic recovery of `(b, c, d)` from
   equality of generator matrix actions `m₁.rhs (Pi.single i 1) = m₂.rhs (Pi.single i 1)`
   (note: assumes `Q₁ = Q₂` directly without a time variable `t` or `q'(0⁺)` derivative).
10. `bdk_two_state_explicit_solution`: Constructive exact closed-form solution of a
    general 2-state (`N = 1`) BDK chain with contractions, proving the master-equation
    theory is constructively inhabited.
-/

open MeasureTheory Filter Topology Set
open scoped BigOperators Matrix

namespace HuntingtonCAG.Contractions

/-- Finite-state tridiagonal birth–death–killing (BDK) CTMC on `Fin (N + 1)` with
forward expansion `b`, backward contraction `c`, and cell killing `d`. -/
structure BDKModel (N : ℕ) where
  b : Fin (N + 1) → ℝ
  c : Fin (N + 1) → ℝ
  d : Fin (N + 1) → ℝ
  b_nonneg : ∀ k, 0 ≤ b k
  c_nonneg : ∀ k, 0 ≤ c k
  d_nonneg : ∀ k, 0 ≤ d k
  c_zero : c 0 = 0
  b_last : b (Fin.last N) = 0

/-- Total exit rate `γ_k = b_k + c_k + d_k` out of state `k`. -/
def BDKModel.gamma {N : ℕ} (m : BDKModel N) (k : Fin (N + 1)) : ℝ :=
  m.b k + m.c k + m.d k

lemma BDKModel.gamma_nonneg {N : ℕ} (m : BDKModel N) (k : Fin (N + 1)) :
    0 ≤ m.gamma k := by
  unfold BDKModel.gamma
  linarith [m.b_nonneg k, m.c_nonneg k, m.d_nonneg k]

/-- Pure birth–killing sub-family (`c_k = 0` for all `k`), corresponding to `HuntingtonCAG.Model`. -/
def BDKModel.IsPureBirthKilling {N : ℕ} (m : BDKModel N) : Prop :=
  ∀ k, m.c k = 0

/-- Embed any `HuntingtonCAG.Model` truncated at state `N` (starting at `k0`) into `BDKModel N`
as a pure birth–killing model with `c ≡ 0`. -/
def BDKModel.ofPureBirth (m : HuntingtonCAG.Model) (k0 N : ℕ) : BDKModel N where
  b k := if k = Fin.last N then 0 else m.lam (k0 + k.val)
  c _ := 0
  d k := m.mu (k0 + k.val)
  b_nonneg k := by split_ifs; exact le_rfl; exact (m.lam_pos _).le
  c_nonneg _ := le_rfl
  d_nonneg k := m.mu_nonneg _
  c_zero := rfl
  b_last := by simp

lemma BDKModel.ofPureBirth_isPure {m : HuntingtonCAG.Model} {k0 N : ℕ} :
    (BDKModel.ofPureBirth m k0 N).IsPureBirthKilling :=
  fun _ => rfl

/-- Tridiagonal infinitesimal generator `Q` of a `BDKModel N`:
`Q_{i, i+1} = b_i`, `Q_{i, i-1} = c_i`, `Q_{i, i} = -γ_i`, and `0` elsewhere. -/
def BDKModel.generator {N : ℕ} (m : BDKModel N) :
    Matrix (Fin (N + 1)) (Fin (N + 1)) ℝ :=
  fun i j =>
    if j.val = i.val + 1 then m.b i
    else if i.val = j.val + 1 then m.c i
    else if i = j then -m.gamma i
    else 0

/-- Exact tridiagonal sparsity: every entry with `|i - j| ≥ 2` vanishes identically. -/
theorem bdk_generator_tridiagonal {N : ℕ} (m : BDKModel N) (i j : Fin (N + 1))
    (h : 1 < Int.natAbs ((i.val : ℤ) - (j.val : ℤ))) :
    m.generator i j = 0 := by
  unfold BDKModel.generator
  have h1 : j.val ≠ i.val + 1 := by omega
  have h2 : i.val ≠ j.val + 1 := by omega
  have h3 : i ≠ j := by intro heq; subst heq; simp at h
  simp [h1, h2, h3]

/-- Exact sub-Markovian row-sum law: `∑_j Q_{i, j} = -d_i` for every state `i`. -/
theorem bdk_generator_row_sum {N : ℕ} (m : BDKModel N) (i : Fin (N + 1)) :
    ∑ j : Fin (N + 1), m.generator i j = -m.d i := by
  have hsplit : ∀ j : Fin (N + 1), m.generator i j =
      (if j.val = i.val + 1 then m.b i else 0) +
      (if i.val = j.val + 1 then m.c i else 0) +
      (if i = j then -m.gamma i else 0) := by
    intro j
    unfold BDKModel.generator
    by_cases h1 : j.val = i.val + 1
    · have h2 : i.val ≠ j.val + 1 := by omega
      have h3 : i ≠ j := by intro heq; subst heq; omega
      rw [if_pos h1, if_pos h1, if_neg h2, if_neg h3]; ring
    · by_cases h2 : i.val = j.val + 1
      · have h3 : i ≠ j := by intro heq; subst heq; omega
        rw [if_neg h1, if_neg h1, if_pos h2, if_pos h2, if_neg h3]; ring
      · by_cases h3 : i = j
        · rw [if_neg h1, if_neg h1, if_neg h2, if_neg h2, if_pos h3]; ring
        · rw [if_neg h1, if_neg h1, if_neg h2, if_neg h2, if_neg h3]; ring
  simp_rw [hsplit, Finset.sum_add_distrib]
  have hsum_b : (∑ j : Fin (N + 1), if j.val = i.val + 1 then m.b i else 0) = m.b i := by
    by_cases hlt : i.val + 1 < N + 1
    · let j0 : Fin (N + 1) := ⟨i.val + 1, hlt⟩
      rw [Finset.sum_eq_single j0]
      · simp [j0]
      · intro j _ hne
        have : j.val ≠ i.val + 1 := fun hv => hne (Fin.ext hv)
        simp [this]
      · intro hmem; exact absurd (Finset.mem_univ j0) hmem
    · have hlast : i = Fin.last N := Fin.ext (by simp [Fin.last]; omega)
      rw [hlast, m.b_last]
      simp
  have hsum_c : (∑ j : Fin (N + 1), if i.val = j.val + 1 then m.c i else 0) = m.c i := by
    by_cases hpos : 0 < i.val
    · let j0 : Fin (N + 1) := ⟨i.val - 1, by omega⟩
      rw [Finset.sum_eq_single j0]
      · have : i.val = j0.val + 1 := by dsimp [j0]; omega
        simp [this]
      · intro j _ hne
        have : i.val ≠ j.val + 1 := fun hv => hne (Fin.ext (by dsimp [j0]; omega))
        simp [this]
      · intro hmem; exact absurd (Finset.mem_univ j0) hmem
    · have h0 : i = 0 := Fin.ext (by change i.val = 0; omega)
      rw [h0, m.c_zero]
      simp
  have hsum_diag : (∑ j : Fin (N + 1), if i = j then -m.gamma i else 0) = -m.gamma i := by
    rw [Finset.sum_eq_single i]
    · simp
    · intro j _ hne; simp [Ne.symm hne]
    · intro hmem; exact absurd (Finset.mem_univ i) hmem
  rw [hsum_b, hsum_c, hsum_diag]
  unfold BDKModel.gamma
  ring

/-- Net probability current (flux) across edge `(k, k + 1)`: `J_k(u) = b_k u_k - c_{k+1} u_{k+1}`. -/
def BDKModel.edgeFlux {N : ℕ} (m : BDKModel N) (u : Fin (N + 1) → ℝ) (k : Fin N) : ℝ :=
  m.b k.castSucc * u k.castSucc - m.c k.succ * u k.succ

/-- Right-hand side `(Qᵀ u)_k` of the forward Kolmogorov master equation. -/
def BDKModel.rhs {N : ℕ} (m : BDKModel N) (u : Fin (N + 1) → ℝ) (k : Fin (N + 1)) : ℝ :=
  (m.generator.transpose *ᵥ u) k

/-- Explicit componentwise expansion of `(Qᵀ u)_k` as `b_{k-1} u_{k-1} + c_{k+1} u_{k+1} - γ_k u_k`. -/
lemma BDKModel.rhs_explicit {N : ℕ} (m : BDKModel N) (u : Fin (N + 1) → ℝ) (k : Fin (N + 1)) :
    m.rhs u k =
      (if h : 0 < k.val then m.b ⟨k.val - 1, by omega⟩ * u ⟨k.val - 1, by omega⟩ else 0) +
      (if h : k.val + 1 < N + 1 then m.c ⟨k.val + 1, h⟩ * u ⟨k.val + 1, h⟩ else 0) -
      m.gamma k * u k := by
  unfold BDKModel.rhs
  simp only [Matrix.mulVec, dotProduct, Matrix.transpose_apply]
  have hsplit : ∀ j : Fin (N + 1), m.generator j k * u j =
      (if k.val = j.val + 1 then m.b j * u j else 0) +
      (if j.val = k.val + 1 then m.c j * u j else 0) +
      (if j = k then -m.gamma k * u k else 0) := by
    intro j
    unfold BDKModel.generator
    by_cases h1 : k.val = j.val + 1
    · have h2 : j.val ≠ k.val + 1 := by omega
      have h3 : j ≠ k := by intro heq; subst heq; omega
      rw [if_pos h1, if_pos h1, if_neg h2, if_neg h3]; ring
    · by_cases h2 : j.val = k.val + 1
      · have h3 : j ≠ k := by intro heq; subst heq; omega
        rw [if_neg h1, if_neg h1, if_pos h2, if_pos h2, if_neg h3]; ring
      · by_cases h3 : j = k
        · subst h3; rw [if_neg h1, if_neg h1, if_neg h2, if_neg h2, if_pos rfl, if_pos rfl]; ring
        · rw [if_neg h1, if_neg h1, if_neg h2, if_neg h2, if_neg h3, if_neg h3]; ring
  simp_rw [hsplit, Finset.sum_add_distrib]
  have hsum_b : (∑ j : Fin (N + 1), if k.val = j.val + 1 then m.b j * u j else 0) =
      if h : 0 < k.val then m.b ⟨k.val - 1, by omega⟩ * u ⟨k.val - 1, by omega⟩ else 0 := by
    by_cases hpos : 0 < k.val
    · rw [dif_pos hpos]
      let j0 : Fin (N + 1) := ⟨k.val - 1, by omega⟩
      rw [Finset.sum_eq_single j0]
      · have hk_eq : k.val = j0.val + 1 := by dsimp [j0]; omega
        rw [if_pos hk_eq]
      · intro j _ hne
        have : k.val ≠ j.val + 1 := fun hv => hne (Fin.ext (by dsimp [j0]; omega))
        rw [if_neg this]
      · intro hmem; exact absurd (Finset.mem_univ j0) hmem
    · rw [dif_neg hpos]
      have hzero : ∀ j : Fin (N + 1), k.val ≠ j.val + 1 := fun j hv => by omega
      simp [hzero]
  have hsum_c : (∑ j : Fin (N + 1), if j.val = k.val + 1 then m.c j * u j else 0) =
      if h : k.val + 1 < N + 1 then m.c ⟨k.val + 1, h⟩ * u ⟨k.val + 1, h⟩ else 0 := by
    by_cases hlt : k.val + 1 < N + 1
    · rw [dif_pos hlt]
      let j0 : Fin (N + 1) := ⟨k.val + 1, hlt⟩
      rw [Finset.sum_eq_single j0]
      · simp [j0]
      · intro j _ hne
        have : j.val ≠ k.val + 1 := fun hv => hne (Fin.ext hv)
        simp [this]
      · intro hmem; exact absurd (Finset.mem_univ j0) hmem
    · rw [dif_neg hlt]
      have hzero : ∀ j : Fin (N + 1), j.val ≠ k.val + 1 := fun j hv => by omega
      simp [hzero]
  have hsum_d : (∑ j : Fin (N + 1), if j = k then -m.gamma k * u k else 0) = -m.gamma k * u k := by
    rw [Finset.sum_eq_single k]
    · simp
    · intro j _ hne; simp [hne]
    · intro hmem; exact absurd (Finset.mem_univ k) hmem
  rw [hsum_b, hsum_c, hsum_d]
  ring

/-- Discrete continuity equation with killing sink:
`(Qᵀ u)_k = J_{k-1}(u) - J_k(u) - d_k u_k` at every state `k`. -/
theorem bdk_master_eq_continuity {N : ℕ} (m : BDKModel N) (u : Fin (N + 1) → ℝ) (k : Fin (N + 1)) :
    m.rhs u k =
      (if h : 0 < k.val then m.edgeFlux u ⟨k.val - 1, by omega⟩ else 0) -
      (if h : k.val < N then m.edgeFlux u ⟨k.val, h⟩ else 0) -
      m.d k * u k := by
  rw [m.rhs_explicit u k]
  have h_in : (if h : 0 < k.val then m.edgeFlux u ⟨k.val - 1, by omega⟩ else 0) =
      (if h : 0 < k.val then m.b ⟨k.val - 1, by omega⟩ * u ⟨k.val - 1, by omega⟩ else 0) -
      m.c k * u k := by
    by_cases hpos : 0 < k.val
    · rw [dif_pos hpos, dif_pos hpos]
      unfold BDKModel.edgeFlux
      have hsucc : (⟨k.val - 1, by omega⟩ : Fin N).succ = k := Fin.ext (by simp; omega)
      have hcast : (⟨k.val - 1, by omega⟩ : Fin N).castSucc = ⟨k.val - 1, by omega⟩ := rfl
      rw [hsucc, hcast]
    · rw [dif_neg hpos, dif_neg hpos]
      have hk0 : k = 0 := Fin.ext (by change k.val = 0; omega)
      rw [hk0, m.c_zero]; ring
  have h_out : (if h : k.val < N then m.edgeFlux u ⟨k.val, h⟩ else 0) =
      m.b k * u k -
      (if h : k.val + 1 < N + 1 then m.c ⟨k.val + 1, h⟩ * u ⟨k.val + 1, h⟩ else 0) := by
    by_cases hlt : k.val < N
    · have hlt' : k.val + 1 < N + 1 := by omega
      rw [dif_pos hlt, dif_pos hlt']
      unfold BDKModel.edgeFlux
      have hcast : (⟨k.val, hlt⟩ : Fin N).castSucc = k := Fin.ext rfl
      have hsucc : (⟨k.val, hlt⟩ : Fin N).succ = ⟨k.val + 1, hlt'⟩ := Fin.ext rfl
      rw [hcast, hsucc]
    · have hlt' : ¬ (k.val + 1 < N + 1) := by omega
      rw [dif_neg hlt, dif_neg hlt']
      have hlast : k = Fin.last N := Fin.ext (by simp [Fin.last]; omega)
      rw [hlast, m.b_last]; ring
  rw [h_in, h_out]
  unfold BDKModel.gamma
  ring

/-- A curve `q : ℝ → Fin (N + 1) → ℝ` satisfies the BDK forward Kolmogorov master equation. -/
def BDKModel.IsMasterSolution {N : ℕ} (m : BDKModel N) (q : ℝ → Fin (N + 1) → ℝ) : Prop :=
  ∀ t k, HasDerivAt (fun s => q s k) (m.rhs (q t) k) t

/-- Total surviving cell fraction `S(t) = ∑_k q_k(t)` for a BDK trajectory. -/
def bdkSurvival {N : ℕ} (q : ℝ → Fin (N + 1) → ℝ) (t : ℝ) : ℝ :=
  ∑ k : Fin (N + 1), q t k

/-- Conditioned survivor repeat distribution `p_k(t) = q_k(t) / S(t)`. -/
noncomputable def bdkCondDist {N : ℕ} (q : ℝ → Fin (N + 1) → ℝ) (t : ℝ) (k : Fin (N + 1)) : ℝ :=
  q t k / bdkSurvival q t

lemma BDKModel.sum_rhs {N : ℕ} (m : BDKModel N) (u : Fin (N + 1) → ℝ) :
    ∑ k : Fin (N + 1), m.rhs u k = - ∑ k : Fin (N + 1), m.d k * u k := by
  unfold BDKModel.rhs
  simp only [Matrix.mulVec, dotProduct, Matrix.transpose_apply]
  rw [Finset.sum_comm]
  have hinner : ∀ j : Fin (N + 1),
      ∑ k : Fin (N + 1), m.generator j k * u j = -m.d j * u j := by
    intro j
    rw [← Finset.sum_mul, bdk_generator_row_sum m j]
  simp_rw [hinner, neg_mul, Finset.sum_neg_distrib]

/-- Exact mass-balance theorem for BDK with contractions:
internal expansion and contraction fluxes telescope identically to zero, so
`S'(t) = -∑_k d_k q_k(t)` and `S(T) - S(0) = -∑_k d_k ∫_0^T q_k(s) ds`. -/
theorem bdk_survival_mass_balance {N : ℕ} (m : BDKModel N) {q : ℝ → Fin (N + 1) → ℝ}
    (hq : m.IsMasterSolution q) :
    (∀ t, HasDerivAt (bdkSurvival q) (- ∑ k : Fin (N + 1), m.d k * q t k) t) ∧
    (∀ T, bdkSurvival q T - bdkSurvival q 0 =
      - ∑ k : Fin (N + 1), m.d k * ∫ s in (0 : ℝ)..T, q s k) := by
  have hderiv : ∀ t, HasDerivAt (bdkSurvival q) (- ∑ k : Fin (N + 1), m.d k * q t k) t := by
    intro t
    have hsum : HasDerivAt (fun s => ∑ k : Fin (N + 1), q s k)
        (∑ k : Fin (N + 1), m.rhs (q t) k) t :=
      HasDerivAt.fun_sum fun k _ => hq t k
    rw [m.sum_rhs (q t)] at hsum
    exact hsum
  refine ⟨hderiv, fun T => ?_⟩
  have hcont_k : ∀ k : Fin (N + 1), Continuous (fun s => q s k) := fun k =>
    continuous_iff_continuousAt.mpr fun t => (hq t k).continuousAt
  have hcont_deriv : Continuous (fun s => - ∑ k : Fin (N + 1), m.d k * q s k) :=
    (continuous_finsetSum _ fun k _ => continuous_const.mul (hcont_k k)).neg
  have hftc := intervalIntegral.integral_eq_sub_of_hasDerivAt
    (fun x _ => hderiv x) (hcont_deriv.intervalIntegrable 0 T)
  rw [← hftc, intervalIntegral.integral_neg, intervalIntegral.integral_finsetSum]
  · congr 1
    refine Finset.sum_congr rfl fun k _ => ?_
    exact intervalIntegral.integral_const_mul (m.d k) (fun s => q s k)
  · intro k _
    exact (continuous_const.mul (hcont_k k)).intervalIntegrable 0 T

/-! ### Exact Contrast with Pure Birth–Killing (`c ≡ 0`) -/

/-- Under pure birth–killing (`c ≡ 0`), probability mass never leaks below the initial support:
if `q(0, j) = 0` for all `j < k₀`, then `q(t, j) = 0` for all `j < k₀` and all `t : ℝ`. -/
theorem bdk_pure_birth_support_preserved {N : ℕ} (m : BDKModel N)
    (hpure : m.IsPureBirthKilling) {q : ℝ → Fin (N + 1) → ℝ}
    (hq : m.IsMasterSolution q) (k0 : Fin (N + 1))
    (hinit : ∀ j : Fin (N + 1), j.val < k0.val → q 0 j = 0) :
    ∀ t (j : Fin (N + 1)), j.val < k0.val → q t j = 0 := by
  have hind : ∀ n : ℕ, (hn : n < k0.val) → ∀ t, q t ⟨n, by omega⟩ = 0 := by
    intro n
    induction n with
    | zero =>
      intro hn t
      let j0 : Fin (N + 1) := ⟨0, Nat.succ_pos N⟩
      have hode : ∀ s, HasDerivAt (fun x => q x j0)
          (0 - m.gamma j0 * q s j0) s := fun s => by
        have hd := hq s j0
        rw [m.rhs_explicit] at hd
        have hc0 : (if h : j0.val + 1 < N + 1 then
            m.c ⟨j0.val + 1, h⟩ * q s ⟨j0.val + 1, h⟩ else 0) = 0 := by
          split_ifs; · rw [hpure]; ring
          · rfl
        have hb0 : (if h : 0 < j0.val then
            m.b ⟨j0.val - 1, by omega⟩ * q s ⟨j0.val - 1, by omega⟩ else 0) = 0 := by
          simp [j0]
        rw [hb0, hc0, add_zero] at hd
        exact hd
      exact HuntingtonCAG.ode_unique (h₁ := fun s => q s j0) (h₂ := fun _ => 0)
        (u := fun _ => 0) (γ := m.gamma j0) hode
        (fun s => by simpa using hasDerivAt_const s (0 : ℝ))
        (hinit j0 hn) t
    | succ n ih =>
      intro hn t
      let jn : Fin (N + 1) := ⟨n + 1, by omega⟩
      have hprev : ∀ s, q s ⟨n, by omega⟩ = 0 := ih (by omega)
      have hode : ∀ s, HasDerivAt (fun x => q x jn)
          (0 - m.gamma jn * q s jn) s := fun s => by
        have hd := hq s jn
        rw [m.rhs_explicit] at hd
        have hc0 : (if h : jn.val + 1 < N + 1 then
            m.c ⟨jn.val + 1, h⟩ * q s ⟨jn.val + 1, h⟩ else 0) = 0 := by
          split_ifs; · rw [hpure]; ring
          · rfl
        have hb0 : (if h : 0 < jn.val then
            m.b ⟨jn.val - 1, by omega⟩ * q s ⟨jn.val - 1, by omega⟩ else 0) = 0 := by
          rw [dif_pos (Nat.succ_pos n)]
          have hsub : (⟨jn.val - 1, by omega⟩ : Fin (N + 1)) = ⟨n, by omega⟩ :=
            Fin.ext (by simp [jn])
          rw [hsub, hprev s, mul_zero]
        rw [hb0, hc0, add_zero] at hd
        exact hd
      exact HuntingtonCAG.ode_unique (h₁ := fun s => q s jn) (h₂ := fun _ => 0)
        (u := fun _ => 0) (γ := m.gamma jn) hode
        (fun s => by simpa using hasDerivAt_const s (0 : ℝ))
        (hinit jn hn) t
  intro t j hj
  exact hind j.val hj t

/-- Contraction support-breaking theorem: starting from `q(0) = δ_{k₀}`, if `k₀ > 0` and
`c_{k₀} > 0`, then `q'_{k₀ - 1}(0) = c_{k₀} > 0`, so `q_{k₀ - 1}(t) > 0` for all sufficiently
small `t > 0`. Hence NO pure birth–killing model (`c ≡ 0`) can match `q` at any such time `t`. -/
theorem bdk_contraction_breaks_pure_birth_support {N : ℕ} (m : BDKModel N)
    {q : ℝ → Fin (N + 1) → ℝ} (hq : m.IsMasterSolution q)
    (k0 : Fin (N + 1)) (hk0 : 0 < k0.val) (hc_pos : 0 < m.c k0)
    (hinit : q 0 = Pi.single k0 (1 : ℝ)) :
    let km1 : Fin (N + 1) := ⟨k0.val - 1, by omega⟩
    HasDerivAt (fun s => q s km1) (m.c k0) 0 ∧
    (∃ ε > 0, ∀ t ∈ Set.Ioo (0 : ℝ) ε, 0 < q t km1) ∧
    (∀ (m_pb : BDKModel N) (q_pb : ℝ → Fin (N + 1) → ℝ),
      m_pb.IsPureBirthKilling → m_pb.IsMasterSolution q_pb →
      q_pb 0 = Pi.single k0 (1 : ℝ) →
      ∃ ε > 0, ∀ t ∈ Set.Ioo (0 : ℝ) ε, q t km1 ≠ q_pb t km1) := by
  intro km1
  have hq0_val : ∀ j : Fin (N + 1), q 0 j = if j = k0 then 1 else 0 := by
    intro j
    rw [hinit, Pi.single_apply]
  have hkm1_ne : km1 ≠ k0 := by intro h; have := congrArg Fin.val h; dsimp [km1] at this; omega
  have hkm1_lt : km1.val < k0.val := by dsimp [km1]; omega
  have hderiv0 : HasDerivAt (fun s => q s km1) (m.c k0) 0 := by
    have hd := hq 0 km1
    rw [m.rhs_explicit] at hd
    have hq_km1 : q 0 km1 = 0 := by rw [hq0_val, if_neg hkm1_ne]
    have h_prev : (if h : 0 < km1.val then
        m.b ⟨km1.val - 1, by omega⟩ * q 0 ⟨km1.val - 1, by omega⟩ else 0) = 0 := by
      split_ifs with hpos
      · have hne : (⟨km1.val - 1, by omega⟩ : Fin (N + 1)) ≠ k0 := by
          intro h; have := congrArg Fin.val h; dsimp [km1] at this; omega
        rw [hq0_val, if_neg hne, mul_zero]
      · rfl
    have h_next_lt : km1.val + 1 < N + 1 := by dsimp [km1]; omega
    have h_next_eq : (⟨km1.val + 1, h_next_lt⟩ : Fin (N + 1)) = k0 :=
      Fin.ext (by dsimp [km1]; omega)
    have h_next : (if h : km1.val + 1 < N + 1 then
        m.c ⟨km1.val + 1, h⟩ * q 0 ⟨km1.val + 1, h⟩ else 0) = m.c k0 := by
      rw [dif_pos h_next_lt, h_next_eq, hq0_val, if_pos rfl, mul_one]
    rw [h_prev, h_next, hq_km1, mul_zero, zero_add, sub_zero] at hd
    exact hd
  have hpos_near : ∃ ε > 0, ∀ t ∈ Set.Ioo (0 : ℝ) ε, 0 < q t km1 := by
    have hslope : Tendsto (fun t : ℝ => (q t km1 - q 0 km1) / (t - 0)) (𝓝[≠] 0) (𝓝 (m.c k0)) :=
      (hasDerivAt_iff_tendsto_slope.mp hderiv0).congr fun t => by simp [slope_def_field]
    have hev : ∀ᶠ t in 𝓝[≠] (0 : ℝ), 0 < (q t km1 - q 0 km1) / (t - 0) :=
      (tendsto_order.mp hslope).1 0 hc_pos
    rw [eventually_nhdsWithin_iff, Metric.eventually_nhds_iff] at hev
    rcases hev with ⟨ε, hε, hball⟩
    refine ⟨ε, hε, fun t ht => ?_⟩
    have hmem : dist t 0 < ε := by
      rw [Real.dist_eq, sub_zero, abs_of_pos ht.1]; exact ht.2
    have hgt := hball hmem ht.1.ne'
    have hq0 : q 0 km1 = 0 := by rw [hq0_val, if_neg hkm1_ne]
    rw [hq0, sub_zero, sub_zero] at hgt
    exact (div_pos_iff_of_pos_right ht.1).mp hgt
  refine ⟨hderiv0, hpos_near, fun m_pb q_pb hpure hq_pb hinit_pb => ?_⟩
  rcases hpos_near with ⟨ε, hε, hpos⟩
  refine ⟨ε, hε, fun t ht => ?_⟩
  have hzero_pb : q_pb t km1 = 0 :=
    bdk_pure_birth_support_preserved m_pb hpure hq_pb k0
      (fun j hj => by rw [hinit_pb, Pi.single_apply, if_neg (fun h => by subst h; omega)])
      t km1 hkm1_lt
  rw [hzero_pb]
  exact (hpos t ht).ne'

/-- Adjacent expansion–contraction return-loop rate at state `k₀`:
`b_{k₀} c_{k₀+1} + c_{k₀} b_{k₀-1}`. -/
def BDKModel.returnLoop {N : ℕ} (m : BDKModel N) (k0 : Fin (N + 1)) : ℝ :=
  (if h : k0.val + 1 < N + 1 then m.b k0 * m.c ⟨k0.val + 1, h⟩ else 0) +
  (if h : 0 < k0.val then m.c k0 * m.b ⟨k0.val - 1, by omega⟩ else 0)

/-- Exact second derivative and initial log-curvature theorem for BDK chains:
starting from `q(0) = δ_{k₀}`, the diagonal occupancy `q_{k₀}(t)` satisfies
`q'_{k₀}(0) = -γ_{k₀}`, `q''_{k₀}(0) = γ_{k₀}² + returnLoop(m, k₀)`, and
`(ln q_{k₀})''(0) = returnLoop(m, k₀) ≥ 0`.
In pure birth–killing (`c ≡ 0`), `returnLoop = 0` identically (matching Lemma 2's
`(ln q_{k₀,k₀})'' = 0`), whereas any active return loop yields strict log-convexity at `t = 0`. -/
theorem bdk_return_loop_log_curvature {N : ℕ} (m : BDKModel N) {q : ℝ → Fin (N + 1) → ℝ}
    (hq : m.IsMasterSolution q) (k0 : Fin (N + 1)) (hinit : q 0 = Pi.single k0 (1 : ℝ)) :
    HasDerivAt (fun t => q t k0) (-m.gamma k0) 0 ∧
    HasDerivAt (fun t => m.rhs (q t) k0) ((m.gamma k0) ^ 2 + m.returnLoop k0) 0 ∧
    (((m.gamma k0) ^ 2 + m.returnLoop k0) * q 0 k0 - (-m.gamma k0) ^ 2) / (q 0 k0) ^ 2 =
      m.returnLoop k0 ∧
    (m.IsPureBirthKilling → m.returnLoop k0 = 0) := by
  have hq0_val : ∀ j : Fin (N + 1), q 0 j = if j = k0 then 1 else 0 := fun j => by
    rw [hinit, Pi.single_apply]
  have hq0_self : q 0 k0 = 1 := by rw [hq0_val, if_pos rfl]
  have hderiv1 : HasDerivAt (fun t => q t k0) (-m.gamma k0) 0 := by
    have hd := hq 0 k0
    rw [m.rhs_explicit] at hd
    have hprev : (if h : 0 < k0.val then
        m.b ⟨k0.val - 1, by omega⟩ * q 0 ⟨k0.val - 1, by omega⟩ else 0) = 0 := by
      split_ifs with hpos
      · have hne : (⟨k0.val - 1, by omega⟩ : Fin (N + 1)) ≠ k0 := by
          intro h; have := congrArg Fin.val h; dsimp at this; omega
        rw [hq0_val, if_neg hne, mul_zero]
      · rfl
    have hnext : (if h : k0.val + 1 < N + 1 then
        m.c ⟨k0.val + 1, h⟩ * q 0 ⟨k0.val + 1, h⟩ else 0) = 0 := by
      split_ifs with hlt
      · have hne : (⟨k0.val + 1, hlt⟩ : Fin (N + 1)) ≠ k0 := by
          intro h; have := congrArg Fin.val h; dsimp at this; omega
        rw [hq0_val, if_neg hne, mul_zero]
      · rfl
    rw [hprev, hnext, hq0_self] at hd
    exact hd.congr_deriv (by ring)
  -- Compute derivative of q t (k0 - 1) and q t (k0 + 1) at t = 0
  have hderiv_rhs : HasDerivAt (fun t => m.rhs (q t) k0)
      ((m.gamma k0) ^ 2 + m.returnLoop k0) 0 := by
    have hfn : (fun t => m.rhs (q t) k0) = fun t =>
        (if h : 0 < k0.val then m.b ⟨k0.val - 1, by omega⟩ * q t ⟨k0.val - 1, by omega⟩ else 0) +
        (if h : k0.val + 1 < N + 1 then m.c ⟨k0.val + 1, h⟩ * q t ⟨k0.val + 1, h⟩ else 0) -
        m.gamma k0 * q t k0 := by
      ext t; exact m.rhs_explicit (q t) k0
    rw [hfn]
    have hd_left : HasDerivAt
        (fun t => if h : 0 < k0.val then m.b ⟨k0.val - 1, by omega⟩ * q t ⟨k0.val - 1, by omega⟩ else 0)
        (if h : 0 < k0.val then m.c k0 * m.b ⟨k0.val - 1, by omega⟩ else 0) 0 := by
      by_cases hpos : 0 < k0.val
      · simp only [dif_pos hpos]
        let km1 : Fin (N + 1) := ⟨k0.val - 1, by omega⟩
        have hdk : HasDerivAt (fun t => q t km1) (m.c k0) 0 := by
          have hd := hq 0 km1
          rw [m.rhs_explicit] at hd
          have hkm1_ne : km1 ≠ k0 := by intro h; have := congrArg Fin.val h; dsimp [km1] at this; omega
          have hp : (if h : 0 < km1.val then
              m.b ⟨km1.val - 1, by omega⟩ * q 0 ⟨km1.val - 1, by omega⟩ else 0) = 0 := by
            split_ifs with h1
            · have hne : (⟨km1.val - 1, by omega⟩ : Fin (N + 1)) ≠ k0 := by
                intro h; have := congrArg Fin.val h; dsimp [km1] at this; omega
              rw [hq0_val, if_neg hne, mul_zero]
            · rfl
          have hn_lt : km1.val + 1 < N + 1 := by dsimp [km1]; omega
          have hn_eq : (⟨km1.val + 1, hn_lt⟩ : Fin (N + 1)) = k0 := Fin.ext (by dsimp [km1]; omega)
          have hn : (if h : km1.val + 1 < N + 1 then
              m.c ⟨km1.val + 1, h⟩ * q 0 ⟨km1.val + 1, h⟩ else 0) = m.c k0 := by
            rw [dif_pos hn_lt, hn_eq, hq0_self, mul_one]
          rw [hp, hn, hq0_val, if_neg hkm1_ne, mul_zero, zero_add, sub_zero] at hd
          exact hd
        exact (hdk.const_mul (m.b km1)).congr_deriv (by ring)
      · simp only [dif_neg hpos]
        exact hasDerivAt_const 0 (0 : ℝ)
    have hd_right : HasDerivAt
        (fun t => if h : k0.val + 1 < N + 1 then m.c ⟨k0.val + 1, h⟩ * q t ⟨k0.val + 1, h⟩ else 0)
        (if h : k0.val + 1 < N + 1 then m.b k0 * m.c ⟨k0.val + 1, h⟩ else 0) 0 := by
      by_cases hlt : k0.val + 1 < N + 1
      · simp only [dif_pos hlt]
        let kp1 : Fin (N + 1) := ⟨k0.val + 1, hlt⟩
        have hdk : HasDerivAt (fun t => q t kp1) (m.b k0) 0 := by
          have hd := hq 0 kp1
          rw [m.rhs_explicit] at hd
          have hkp1_ne : kp1 ≠ k0 := by intro h; have := congrArg Fin.val h; dsimp [kp1] at this; omega
          have hp_pos : 0 < kp1.val := by dsimp [kp1]; omega
          have hp_eq : (⟨kp1.val - 1, by omega⟩ : Fin (N + 1)) = k0 := Fin.ext (by simp [kp1])
          have hp : (if h : 0 < kp1.val then
              m.b ⟨kp1.val - 1, by omega⟩ * q 0 ⟨kp1.val - 1, by omega⟩ else 0) = m.b k0 := by
            rw [dif_pos hp_pos, hp_eq, hq0_self, mul_one]
          have hn : (if h : kp1.val + 1 < N + 1 then
              m.c ⟨kp1.val + 1, h⟩ * q 0 ⟨kp1.val + 1, h⟩ else 0) = 0 := by
            split_ifs with h1
            · have hne : (⟨kp1.val + 1, h1⟩ : Fin (N + 1)) ≠ k0 := by
                intro h; have := congrArg Fin.val h; dsimp [kp1] at this; omega
              rw [hq0_val, if_neg hne, mul_zero]
            · rfl
          rw [hp, hn, hq0_val, if_neg hkp1_ne, mul_zero, add_zero, sub_zero] at hd
          exact hd
        exact (hdk.const_mul (m.c kp1)).congr_deriv (by ring)
      · simp only [dif_neg hlt]
        exact hasDerivAt_const 0 (0 : ℝ)
    have hd_diag : HasDerivAt (fun t => m.gamma k0 * q t k0) (m.gamma k0 * (-m.gamma k0)) 0 :=
      hderiv1.const_mul (m.gamma k0)
    exact ((hd_left.add hd_right).sub hd_diag).congr_deriv (by unfold BDKModel.returnLoop; ring)
  refine ⟨hderiv1, hderiv_rhs, ?_, fun hpure => ?_⟩
  · rw [hq0_self]; ring
  · unfold BDKModel.returnLoop
    have h1 : (if h : k0.val + 1 < N + 1 then m.b k0 * m.c ⟨k0.val + 1, h⟩ else 0) = 0 := by
      split_ifs; · rw [hpure]; ring
      · rfl
    have h2 : (if h : 0 < k0.val then m.c k0 * m.b ⟨k0.val - 1, by omega⟩ else 0) = 0 := by
      split_ifs; · rw [hpure]; ring
      · rfl
    rw [h1, h2, add_zero]

/-! ### Exact Gauge Equivalence & Aliasing Invariants for `(b, c, d)` -/

/-- Uniform killing shift `d_k ↦ d_k + α` leaving `b` and `c` unchanged. -/
def BDKModel.shiftKilling {N : ℕ} (m : BDKModel N) (α : ℝ)
    (hα : ∀ k, 0 ≤ m.d k + α) : BDKModel N where
  b := m.b
  c := m.c
  d k := m.d k + α
  b_nonneg := m.b_nonneg
  c_nonneg := m.c_nonneg
  d_nonneg := hα
  c_zero := m.c_zero
  b_last := m.b_last

/-- Uniform killing-shift gauge theorem for BDK with contractions:
shifting `d_k ↦ d_k + α` shifts `Q ↦ Q - α I`, scales every master solution by `exp(-α t)`,
preserves the conditioned survivor distribution `p_k(t)` identically for ALL `t`, and is
uniquely broken (`α = 0`) by any single absolute survival observation `S(T) > 0` at `T > 0`. -/
theorem bdk_uniform_killing_shift_gauge {N : ℕ} (m : BDKModel N) (α : ℝ)
    (hα : ∀ k, 0 ≤ m.d k + α) {q : ℝ → Fin (N + 1) → ℝ} (hq : m.IsMasterSolution q) :
    let m' := m.shiftKilling α hα
    let q' : ℝ → Fin (N + 1) → ℝ := fun t k => Real.exp (-α * t) * q t k
    m'.generator = m.generator - α • (1 : Matrix (Fin (N + 1)) (Fin (N + 1)) ℝ) ∧
    m'.IsMasterSolution q' ∧
    (∀ t, bdkSurvival q' t = Real.exp (-α * t) * bdkSurvival q t) ∧
    (∀ t k, bdkCondDist q' t k = bdkCondDist q t k) ∧
    (∀ T > 0, 0 < bdkSurvival q T → bdkSurvival q' T = bdkSurvival q T → α = 0) := by
  intro m' q'
  have hgen : m'.generator = m.generator - α • (1 : Matrix (Fin (N + 1)) (Fin (N + 1)) ℝ) := by
    ext i j
    simp only [Matrix.sub_apply, Matrix.smul_apply, Matrix.one_apply, smul_eq_mul,
      BDKModel.generator, m', BDKModel.shiftKilling, BDKModel.gamma]
    by_cases h1 : j.val = i.val + 1
    · have h3 : i ≠ j := by intro h; subst h; omega
      rw [if_pos h1, if_pos h1, if_neg h3]; ring
    · by_cases h2 : i.val = j.val + 1
      · have h3 : i ≠ j := by intro h; subst h; omega
        rw [if_neg h1, if_neg h1, if_pos h2, if_pos h2, if_neg h3]; ring
      · by_cases h3 : i = j
        · rw [if_neg h1, if_neg h1, if_neg h2, if_neg h2, if_pos h3, if_pos h3, if_pos h3]; ring
        · rw [if_neg h1, if_neg h1, if_neg h2, if_neg h2, if_neg h3, if_neg h3, if_neg h3]; ring
  have hsol : m'.IsMasterSolution q' := by
    intro t k
    have hexp : HasDerivAt (fun s => Real.exp (-α * s)) (-α * Real.exp (-α * t)) t := by
      have h1 : HasDerivAt (fun s : ℝ => -α * s) (-α) t := by
        simpa using (hasDerivAt_id t).const_mul (-α)
      exact h1.exp.congr_deriv (by ring)
    have hprod := hexp.mul (hq t k)
    refine hprod.congr_deriv ?_
    rw [m'.rhs_explicit, m.rhs_explicit]
    simp only [q', m', BDKModel.shiftKilling, BDKModel.gamma]
    have h1 : (if h : 0 < k.val then m.b ⟨k.val - 1, by omega⟩ *
        (Real.exp (-α * t) * q t ⟨k.val - 1, by omega⟩) else 0) =
        Real.exp (-α * t) * (if h : 0 < k.val then m.b ⟨k.val - 1, by omega⟩ *
        q t ⟨k.val - 1, by omega⟩ else 0) := by split_ifs <;> ring
    have h2 : (if h : k.val + 1 < N + 1 then m.c ⟨k.val + 1, h⟩ *
        (Real.exp (-α * t) * q t ⟨k.val + 1, h⟩) else 0) =
        Real.exp (-α * t) * (if h : k.val + 1 < N + 1 then m.c ⟨k.val + 1, h⟩ *
        q t ⟨k.val + 1, h⟩ else 0) := by split_ifs <;> ring
    rw [h1, h2]; ring
  have hS : ∀ t, bdkSurvival q' t = Real.exp (-α * t) * bdkSurvival q t := fun t => by
    unfold bdkSurvival
    simp only [q', ← Finset.mul_sum]
  have hp : ∀ t k, bdkCondDist q' t k = bdkCondDist q t k := fun t k => by
    unfold bdkCondDist
    rw [hS t]
    exact mul_div_mul_left _ _ (Real.exp_pos _).ne'
  refine ⟨hgen, hsol, hS, hp, fun T hT hST heq => ?_⟩
  rw [hS T] at heq
  have hexp1 : Real.exp (-α * T) = 1 := mul_right_cancel₀ hST.ne' (by linarith)
  have harg : -α * T = 0 := Real.exp_injective (by simpa using hexp1)
  nlinarith

/-- Diagonal similarity transformation of a tridiagonal BDK model by positive weights `w`:
`b'_k = (w_{k+1} / w_k) b_k`, `c'_k = (w_{k-1} / w_k) c_k`, keeping `γ'_k = γ_k` invariant
provided the resulting killing rates `d'_k = γ_k - b'_k - c'_k` remain nonnegative. -/
noncomputable def BDKModel.similarityGauge {N : ℕ} (m : BDKModel N) (w : Fin (N + 1) → ℝ)
    (hw : ∀ k, 0 < w k)
    (hd_nn : ∀ k : Fin (N + 1),
      0 ≤ m.gamma k -
        (if h : k.val + 1 < N + 1 then (w ⟨k.val + 1, h⟩ / w k) * m.b k else 0) -
        (if h : 0 < k.val then (w ⟨k.val - 1, by omega⟩ / w k) * m.c k else 0)) : BDKModel N where
  b k := if h : k.val + 1 < N + 1 then (w ⟨k.val + 1, h⟩ / w k) * m.b k else 0
  c k := if h : 0 < k.val then (w ⟨k.val - 1, by omega⟩ / w k) * m.c k else 0
  d k := m.gamma k -
    (if h : k.val + 1 < N + 1 then (w ⟨k.val + 1, h⟩ / w k) * m.b k else 0) -
    (if h : 0 < k.val then (w ⟨k.val - 1, by omega⟩ / w k) * m.c k else 0)
  b_nonneg k := by
    split_ifs with h
    · exact mul_nonneg (div_nonneg (hw _).le (hw k).le) (m.b_nonneg k)
    · exact le_rfl
  c_nonneg k := by
    split_ifs with h
    · exact mul_nonneg (div_nonneg (hw _).le (hw k).le) (m.c_nonneg k)
    · exact le_rfl
  d_nonneg := hd_nn
  c_zero := by simp
  b_last := by
    have hnot : ¬ ((Fin.last N).val + 1 < N + 1) := by simp [Fin.last]
    exact dif_neg hnot

/-- Exact diagonal similarity / spectral-invariant tridiagonal gauge theorem:
under `m' = m.similarityGauge w`,
1. `Q' = D⁻¹ Q D` where `D = diag(w)` (preserving the entire spectrum of `Q`),
2. every total exit rate `γ'_k = γ_k` AND every edge-loop product `b'_k c'_{k+1} = b_k c_{k+1}`
   are exact invariants,
3. any master solution `q` starting at `δ_{k₀}` maps to a master solution
   `q'(t, k) = (w k / w k₀) q(t, k)` starting at `δ_{k₀}` with IDENTICAL diagonal return
   probability `q'(t, k₀) = q(t, k₀)` for all `t : ℝ`! -/
theorem bdk_diagonal_similarity_gauge {N : ℕ} (m : BDKModel N) (w : Fin (N + 1) → ℝ)
    (hw : ∀ k, 0 < w k)
    (hd_nn : ∀ k : Fin (N + 1),
      0 ≤ m.gamma k -
        (if h : k.val + 1 < N + 1 then (w ⟨k.val + 1, h⟩ / w k) * m.b k else 0) -
        (if h : 0 < k.val then (w ⟨k.val - 1, by omega⟩ / w k) * m.c k else 0)) :
    let m' := m.similarityGauge w hw hd_nn
    (∀ i j, m'.generator i j = (w j / w i) * m.generator i j) ∧
    (∀ k, m'.gamma k = m.gamma k) ∧
    (∀ k : Fin N, m'.b k.castSucc * m'.c k.succ = m.b k.castSucc * m.c k.succ) ∧
    (∀ (k0 : Fin (N + 1)) (q : ℝ → Fin (N + 1) → ℝ),
      m.IsMasterSolution q →
      let q' : ℝ → Fin (N + 1) → ℝ := fun t k => (w k / w k0) * q t k
      m'.IsMasterSolution q' ∧
      (q 0 = Pi.single k0 (1 : ℝ) → q' 0 = Pi.single k0 (1 : ℝ)) ∧
      (∀ t, q' t k0 = q t k0)) := by
  intro m'
  have hgam : ∀ k, m'.gamma k = m.gamma k := fun k => by
    dsimp only [BDKModel.gamma, m', BDKModel.similarityGauge]
    linarith
  have hgen : ∀ i j, m'.generator i j = (w j / w i) * m.generator i j := by
    intro i j
    unfold BDKModel.generator
    by_cases h1 : j.val = i.val + 1
    · rw [if_pos h1, if_pos h1]
      have hlt : i.val + 1 < N + 1 := by omega
      have hj : (⟨i.val + 1, hlt⟩ : Fin (N + 1)) = j := Fin.ext h1.symm
      dsimp only [m', BDKModel.similarityGauge]
      rw [dif_pos hlt, hj]
    · rw [if_neg h1, if_neg h1]
      by_cases h2 : i.val = j.val + 1
      · rw [if_pos h2, if_pos h2]
        have hpos : 0 < i.val := by omega
        have hj : (⟨i.val - 1, by omega⟩ : Fin (N + 1)) = j := Fin.ext (by dsimp; omega)
        dsimp only [m', BDKModel.similarityGauge]
        rw [dif_pos hpos, hj]
      · rw [if_neg h2, if_neg h2]
        by_cases h3 : i = j
        · subst h3
          rw [if_pos rfl, if_pos rfl, hgam i, div_self (hw i).ne', one_mul]
        · rw [if_neg h3, if_neg h3, mul_zero]
  have hedge : ∀ k : Fin N, m'.b k.castSucc * m'.c k.succ = m.b k.castSucc * m.c k.succ := by
    intro k
    dsimp only [m', BDKModel.similarityGauge]
    have hlt : k.castSucc.val + 1 < N + 1 := Nat.succ_lt_succ k.isLt
    have hpos : 0 < k.succ.val := by simp [Fin.succ]
    rw [dif_pos hlt, dif_pos hpos]
    have h1 : (⟨k.castSucc.val + 1, hlt⟩ : Fin (N + 1)) = k.succ := Fin.ext (by simp)
    have h2 : (⟨k.succ.val - 1, by omega⟩ : Fin (N + 1)) = k.castSucc := Fin.ext (by simp)
    rw [h1, h2]
    have hw1 : w k.castSucc ≠ 0 := (hw _).ne'
    have hw2 : w k.succ ≠ 0 := (hw _).ne'
    field_simp [hw1, hw2]
  refine ⟨hgen, hgam, hedge, fun k0 q hq => ?_⟩
  intro q'
  refine ⟨fun t k => ?_, fun hinit => ?_, fun t => ?_⟩
  · have hd := (hq t k).const_mul (w k / w k0)
    refine hd.congr_deriv ?_
    unfold BDKModel.rhs
    simp only [Matrix.mulVec, dotProduct, Matrix.transpose_apply, q']
    rw [Finset.mul_sum]
    refine Finset.sum_congr rfl fun j _ => ?_
    rw [hgen j k]
    have hwj : w j ≠ 0 := (hw j).ne'
    have hwk0 : w k0 ≠ 0 := (hw k0).ne'
    field_simp [hwj, hwk0]
  · ext k
    simp only [q', hinit, Pi.single_apply]
    split_ifs with hk
    · subst hk; rw [div_self (hw k).ne', mul_one]
    · rw [mul_zero]
  · simp only [q', div_self (hw k0).ne', one_mul]

/-- Constructive existence of nontrivial similarity-gauge aliases whenever `d_k > 0` strictly
and at least one transition rate `b_k > 0` or `c_k > 0` is active (for `N ≥ 1`). -/
theorem bdk_similarity_gauge_nontrivial_exists {N : ℕ} (m : BDKModel N)
    (hd_pos : ∀ k, 0 < m.d k) (hact : ∃ k : Fin (N + 1), 0 < m.b k ∨ 0 < m.c k) :
    ∃ (w : Fin (N + 1) → ℝ) (hw : ∀ k, 0 < w k)
      (hd_nn : ∀ k : Fin (N + 1),
        0 ≤ m.gamma k -
          (if h : k.val + 1 < N + 1 then (w ⟨k.val + 1, h⟩ / w k) * m.b k else 0) -
          (if h : 0 < k.val then (w ⟨k.val - 1, by omega⟩ / w k) * m.c k else 0)),
      let m' := m.similarityGauge w hw hd_nn
      (m'.b ≠ m.b ∨ m'.c ≠ m.c) ∧
      (∀ k, m'.gamma k = m.gamma k) ∧
      (∀ k : Fin N, m'.b k.castSucc * m'.c k.succ = m.b k.castSucc * m.c k.succ) := by
  -- Choose geometric tilt w(k) = (1 + ε)^k with small ε > 0 so (1+ε) b_k + c_k/(1+ε) ≤ γ_k
  let M_b : ℝ := ∑ k : Fin (N + 1), m.b k
  let d_min : ℝ := (Finset.univ.image m.d).min' (Finset.image_nonempty.mpr Finset.univ_nonempty)
  have hd_min_pos : 0 < d_min := by
    have hmem : d_min ∈ Finset.univ.image m.d := Finset.min'_mem _ _
    rcases Finset.mem_image.mp hmem with ⟨k, _, hk⟩
    rw [← hk]; exact hd_pos k
  have hd_min_le : ∀ k, d_min ≤ m.d k := fun k =>
    Finset.min'_le _ _ (Finset.mem_image_of_mem m.d (Finset.mem_univ k))
  let ε : ℝ := d_min / (M_b + 1)
  have hMb_nn : 0 ≤ M_b := Finset.sum_nonneg fun k _ => m.b_nonneg k
  have hε_pos : 0 < ε := div_pos hd_min_pos (by linarith)
  let r : ℝ := 1 + ε
  have hr_gt1 : 1 < r := by linarith
  have hr_pos : 0 < r := by linarith
  let w : Fin (N + 1) → ℝ := fun k => r ^ k.val
  have hw : ∀ k, 0 < w k := fun k => pow_pos hr_pos k.val
  have hd_nn : ∀ k : Fin (N + 1),
      0 ≤ m.gamma k -
        (if h : k.val + 1 < N + 1 then (w ⟨k.val + 1, h⟩ / w k) * m.b k else 0) -
        (if h : 0 < k.val then (w ⟨k.val - 1, by omega⟩ / w k) * m.c k else 0) := by
    intro k
    have hb_le : (if h : k.val + 1 < N + 1 then (w ⟨k.val + 1, h⟩ / w k) * m.b k else 0) ≤
        r * m.b k := by
      split_ifs with hlt
      · have hrat : w ⟨k.val + 1, hlt⟩ / w k = r := by
          dsimp [w]; rw [pow_succ, mul_div_cancel_left₀ _ (pow_pos hr_pos k.val).ne']
        rw [hrat]
      · exact mul_nonneg hr_pos.le (m.b_nonneg k)
    have hc_le : (if h : 0 < k.val then (w ⟨k.val - 1, by omega⟩ / w k) * m.c k else 0) ≤
        m.c k := by
      split_ifs with hpos
      · have hrat : w ⟨k.val - 1, by omega⟩ / w k ≤ 1 := by
          dsimp [w]
          rw [div_le_one (pow_pos hr_pos k.val)]
          have hk_eq : k.val = (k.val - 1) + 1 := by omega
          conv_rhs => rw [hk_eq, pow_succ]
          nlinarith [pow_pos hr_pos (k.val - 1)]
        nlinarith [m.c_nonneg k]
      · exact m.c_nonneg k
    have hbk_le_Mb : m.b k ≤ M_b :=
      Finset.single_le_sum (fun j _ => m.b_nonneg j) (Finset.mem_univ k)
    have hεb : ε * m.b k ≤ d_min := by
      have h1 : ε * m.b k ≤ ε * (M_b + 1) := by nlinarith
      have h2 : ε * (M_b + 1) = d_min := div_mul_cancel₀ d_min (by linarith)
      linarith
    have hdk : d_min ≤ m.d k := hd_min_le k
    unfold BDKModel.gamma
    nlinarith
  refine ⟨w, hw, hd_nn, ?_, (bdk_diagonal_similarity_gauge m w hw hd_nn).2.1,
    (bdk_diagonal_similarity_gauge m w hw hd_nn).2.2.1⟩
  rcases hact with ⟨k, hbk | hck⟩
  · left
    intro heq
    have hne_last : k ≠ Fin.last N := by intro h; subst h; linarith [m.b_last]
    have hlt : k.val + 1 < N + 1 := by
      have hle : k.val ≤ N := Nat.lt_succ_iff.mp k.isLt
      have hne : k.val ≠ N := fun h => hne_last (Fin.ext (by simpa [Fin.last] using h))
      omega
    have hk_eq := congrFun heq k
    dsimp [BDKModel.similarityGauge] at hk_eq
    rw [dif_pos hlt] at hk_eq
    have hrat : w ⟨k.val + 1, hlt⟩ / w k = r := by
      dsimp [w]; rw [pow_succ, mul_div_cancel_left₀ _ (pow_pos hr_pos k.val).ne']
    rw [hrat] at hk_eq
    nlinarith
  · right
    intro heq
    have hne_zero : k ≠ 0 := by intro h; subst h; linarith [m.c_zero]
    have hpos : 0 < k.val := by
      by_contra h0; exact hne_zero (Fin.ext (by change k.val = 0; omega))
    have hk_eq := congrFun heq k
    dsimp [BDKModel.similarityGauge] at hk_eq
    rw [dif_pos hpos] at hk_eq
    have hrat : w ⟨k.val - 1, by omega⟩ / w k = r⁻¹ := by
      change r ^ (k.val - 1) / r ^ k.val = r⁻¹
      have hk_eq' : k.val = (k.val - 1) + 1 := by omega
      have hpow : r ^ k.val = r ^ (k.val - 1) * r := by
        conv_lhs => rw [hk_eq']
        rw [pow_succ]
      rw [hpow]
      have hp : r ^ (k.val - 1) ≠ 0 := (pow_pos hr_pos _).ne'
      field_simp [hp, hr_pos.ne']
    rw [hrat] at hk_eq
    have hinv_lt : r⁻¹ < 1 := (inv_lt_one₀ hr_pos).mpr hr_gt1
    nlinarith

/-- Edge-circulation perturbation of a BDK model at a positive profile `u`:
adds `ε_k / u_k` to `b_k` and `ε_k / u_{k+1}` to `c_{k+1}` while keeping `d` unchanged. -/
noncomputable def BDKModel.edgeCirculationAlias {N : ℕ} (m : BDKModel N)
    (u : Fin (N + 1) → ℝ) (hu : ∀ k, 0 < u k)
    (ε : Fin N → ℝ) (hε : ∀ k, 0 ≤ ε k) : BDKModel N where
  b k := m.b k + if h : k.val < N then ε ⟨k.val, h⟩ / u k else 0
  c k := m.c k + if h : 0 < k.val then ε ⟨k.val - 1, by omega⟩ / u k else 0
  d := m.d
  b_nonneg k := by
    have hterm : 0 ≤ if h : k.val < N then ε ⟨k.val, h⟩ / u k else 0 := by
      split_ifs with h; exact div_nonneg (hε _) (hu k).le; exact le_rfl
    linarith [m.b_nonneg k]
  c_nonneg k := by
    have hterm : 0 ≤ if h : 0 < k.val then ε ⟨k.val - 1, by omega⟩ / u k else 0 := by
      split_ifs with h; exact div_nonneg (hε _) (hu k).le; exact le_rfl
    linarith [m.c_nonneg k]
  d_nonneg := m.d_nonneg
  c_zero := by simp only [Fin.val_zero, lt_self_iff_false, ↓reduceDIte, add_zero, m.c_zero]
  b_last := by
    have hnot : ¬ ((Fin.last N).val < N) := by simp [Fin.last]
    rw [dif_neg hnot, add_zero, m.b_last]

/-- Single-age edge-circulation aliasing theorem:
for ANY positive profile `u` and ANY nonnegative edge-circulation vector `ε : Fin N → ℝ`,
`m' = m.edgeCirculationAlias u ε` preserves ALL net edge fluxes `J_k(u)`, the ENTIRE
instantaneous master-equation velocity `Qᵀ u`, and all killing hazards `d`, while strictly
increasing `b_k` and `c_{k+1}` on every edge with `ε_k > 0`.
This yields an exact `N`-dimensional continuous aliasing manifold for single-age
profile + velocity observations. -/
theorem bdk_single_age_flux_aliasing {N : ℕ} (m : BDKModel N)
    (u : Fin (N + 1) → ℝ) (hu : ∀ k, 0 < u k)
    (ε : Fin N → ℝ) (hε : ∀ k, 0 ≤ ε k) :
    let m' := m.edgeCirculationAlias u hu ε hε
    (∀ k : Fin N, m'.edgeFlux u k = m.edgeFlux u k) ∧
    (∀ k : Fin (N + 1), m'.rhs u k = m.rhs u k) ∧
    (m'.d = m.d) ∧
    (∀ k : Fin N, 0 < ε k → m.b k.castSucc < m'.b k.castSucc ∧ m.c k.succ < m'.c k.succ) := by
  intro m'
  have hflux : ∀ k : Fin N, m'.edgeFlux u k = m.edgeFlux u k := by
    intro k
    unfold BDKModel.edgeFlux
    dsimp only [m', BDKModel.edgeCirculationAlias]
    have hlt : k.castSucc.val < N := k.isLt
    have hpos : 0 < k.succ.val := by simp [Fin.succ]
    rw [dif_pos hlt, dif_pos hpos]
    have h1 : (⟨k.castSucc.val, hlt⟩ : Fin N) = k := Fin.ext rfl
    have h2 : (⟨k.succ.val - 1, by omega⟩ : Fin N) = k := Fin.ext (by simp)
    rw [h1, h2]
    have hu1 : u k.castSucc ≠ 0 := (hu _).ne'
    have hu2 : u k.succ ≠ 0 := (hu _).ne'
    field_simp [hu1, hu2]
    ring
  have hrhs : ∀ k : Fin (N + 1), m'.rhs u k = m.rhs u k := by
    intro k
    rw [bdk_master_eq_continuity m' u k, bdk_master_eq_continuity m u k]
    have hd_eq : m'.d k = m.d k := rfl
    rw [hd_eq]
    congr 1; congr 1
    · split_ifs with h; exact hflux _; rfl
    · split_ifs with h; exact hflux _; rfl
  refine ⟨hflux, hrhs, rfl, fun k hεk => ?_⟩
  dsimp only [m', BDKModel.edgeCirculationAlias]
  have hlt : k.castSucc.val < N := k.isLt
  have hpos : 0 < k.succ.val := by simp [Fin.succ]
  rw [dif_pos hlt, dif_pos hpos]
  have h1 : (⟨k.castSucc.val, hlt⟩ : Fin N) = k := Fin.ext rfl
  have h2 : (⟨k.succ.val - 1, by omega⟩ : Fin N) = k := Fin.ext (by simp)
  rw [h1, h2]
  exact ⟨lt_add_of_pos_right _ (div_pos hεk (hu _)), lt_add_of_pos_right _ (div_pos hεk (hu _))⟩

/-! ### Moment-Restricted Drift–Diffusivity Aliasing & Exact Fano Criterion -/

/-- Homogeneous BDK drift (`v = b - c`), diffusivity (`D = b + c`), and killing (`d`)
aliasing and recovery theorem:
1. For any `δ ≥ 0`, `(b + δ, c + δ, d)` has identical drift `v` and killing `d`, and whenever
   `c ≤ b`, the pure birth–killing triple `(b - c, 0, d)` is an exact drift-and-killing alias.
2. Observing `(v, D, d)` uniquely recovers `b = (D + v) / 2` and `c = (D - v) / 2`.
3. Whenever `b > c`, the Fano factor equals `D / v = 1 + 2c / (b - c)`, so
   `c > 0 ↔ D / v > 1` and `c = 0 ↔ D / v = 1`. -/
theorem bdk_homogeneous_moment_aliasing_and_fano {b c : ℝ}
    (hb : 0 ≤ b) (hc : 0 ≤ c) :
    (∀ δ ≥ 0, (b + δ) - (c + δ) = b - c ∧ 0 ≤ b + δ ∧ 0 ≤ c + δ) ∧
    (c ≤ b → (b - c) - 0 = b - c ∧ 0 ≤ b - c) ∧
    (∀ b' c' : ℝ, b' - c' = b - c → b' + c' = b + c → b' = b ∧ c' = c) ∧
    (b = ((b + c) + (b - c)) / 2 ∧ c = ((b + c) - (b - c)) / 2) ∧
    (c < b →
      (b + c) / (b - c) = 1 + 2 * c / (b - c) ∧
      (0 < c ↔ 1 < (b + c) / (b - c)) ∧
      (c = 0 ↔ (b + c) / (b - c) = 1)) := by
  refine ⟨fun δ hδ => ⟨by ring, by linarith, by linarith⟩,
    fun hcb => ⟨by ring, by linarith⟩,
    fun b' c' h1 h2 => ⟨by linarith, by linarith⟩,
    ⟨by ring, by ring⟩, fun hcb => ?_⟩
  have hpos : 0 < b - c := sub_pos.mpr hcb
  have hfano : (b + c) / (b - c) = 1 + 2 * c / (b - c) := by
    field_simp [hpos.ne']; ring
  refine ⟨hfano, ?_, ?_⟩
  · rw [hfano]
    constructor
    · intro hc_pos; linarith [div_pos (by linarith : 0 < 2 * c) hpos]
    · intro hgt
      have hdiv : 0 < 2 * c / (b - c) := by linarith
      have := (div_pos_iff_of_pos_right hpos).mp hdiv
      linarith
  · rw [hfano]
    constructor
    · intro hc0; rw [hc0]; simp
    · intro heq
      have hdiv : 2 * c / (b - c) = 0 := by linarith
      have hmul : 2 * c = 0 := (div_eq_zero_iff.mp hdiv).resolve_right hpos.ne'
      linarith

/-- Conditioned first moment (mean repeat position) `μ₁(t) = ∑_k k p_k(t)`. -/
noncomputable def bdkMean {N : ℕ} (q : ℝ → Fin (N + 1) → ℝ) (t : ℝ) : ℝ :=
  ∑ k : Fin (N + 1), (k.val : ℝ) * bdkCondDist q t k

/-- Conditioned second raw moment `μ₂(t) = ∑_k k² p_k(t)`. -/
noncomputable def bdkSecondMoment {N : ℕ} (q : ℝ → Fin (N + 1) → ℝ) (t : ℝ) : ℝ :=
  ∑ k : Fin (N + 1), ((k.val : ℝ) ^ 2) * bdkCondDist q t k

/-- Conditioned variance `V(t) = μ₂(t) - μ₁(t)²`. -/
noncomputable def bdkVariance {N : ℕ} (q : ℝ → Fin (N + 1) → ℝ) (t : ℝ) : ℝ :=
  bdkSecondMoment q t - (bdkMean q t) ^ 2

/-- Exact conditioned mean and variance ODEs for spatially homogeneous BDK dynamics:
if a master solution `q` of a `BDKModel N` with homogeneous interior rates `(b₀, c₀, d₀)` has
strictly positive survival `S(t) > 0` and vanishing boundary occupancy (`q t 0 = 0`, `q t N = 0`)
at time `t`, then `μ₁'(t) = b₀ - c₀` (net drift) and `V'(t) = b₀ + c₀` (total diffusivity)! -/
theorem bdk_homogeneous_moment_odes {N : ℕ} (m : BDKModel N)
    {b0 c0 d0 : ℝ}
    (hb : ∀ k : Fin (N + 1), k ≠ Fin.last N → m.b k = b0)
    (hc : ∀ k : Fin (N + 1), k ≠ 0 → m.c k = c0)
    (hd : ∀ k : Fin (N + 1), m.d k = d0)
    {q : ℝ → Fin (N + 1) → ℝ} (hq : m.IsMasterSolution q) {t : ℝ}
    (hS : 0 < bdkSurvival q t)
    (hbdy0 : q t 0 = 0) (hbdyN : q t (Fin.last N) = 0) :
    HasDerivAt (bdkMean q) (b0 - c0) t ∧
    HasDerivAt (bdkVariance q) (b0 + c0) t := by
  have hS_deriv : HasDerivAt (bdkSurvival q) (-d0 * bdkSurvival q t) t := by
    have h1 := (bdk_survival_mass_balance m hq).1 t
    refine h1.congr_deriv ?_
    unfold bdkSurvival
    simp_rw [hd, ← Finset.mul_sum]; ring
  have hp_deriv : ∀ k : Fin (N + 1),
      HasDerivAt (fun s => bdkCondDist q s k)
        ((m.rhs (q t) k + d0 * q t k) / bdkSurvival q t) t := by
    intro k
    have hdiv := (hq t k).div hS_deriv hS.ne'
    refine hdiv.congr_deriv ?_
    field_simp [hS.ne']
    ring
  have hp_sum : ∑ k : Fin (N + 1), bdkCondDist q t k = 1 := by
    unfold bdkCondDist
    rw [← Finset.sum_div]
    exact div_self hS.ne'
  -- Key weighted summation identity: ∑_k φ(k) * (rhs(u)_k + d0 u_k) = ∑_{i:Fin N} (φ(i+1) - φ(i)) * J_i(u)
  have hsum_by_parts : ∀ (φ : Fin (N + 1) → ℝ),
      ∑ k : Fin (N + 1), φ k * (m.rhs (q t) k + d0 * q t k) =
      ∑ i : Fin N, (φ i.succ - φ i.castSucc) * m.edgeFlux (q t) i := by
    intro φ
    have hterm : ∀ k : Fin (N + 1), φ k * (m.rhs (q t) k + d0 * q t k) =
        (if h : 0 < k.val then φ k * m.edgeFlux (q t) ⟨k.val - 1, by omega⟩ else 0) -
        (if h : k.val < N then φ k * m.edgeFlux (q t) ⟨k.val, h⟩ else 0) := by
      intro k
      rw [bdk_master_eq_continuity m (q t) k, hd k]
      split_ifs <;> ring
    simp_rw [hterm, Finset.sum_sub_distrib]
    have h1 : (∑ k : Fin (N + 1),
        if h : 0 < k.val then φ k * m.edgeFlux (q t) ⟨k.val - 1, by omega⟩ else 0) =
        ∑ i : Fin N, φ i.succ * m.edgeFlux (q t) i := by
      rw [Fin.sum_univ_succ]
      simp only [Fin.val_zero, lt_self_iff_false, ↓reduceDIte, zero_add]
      refine Finset.sum_congr rfl fun i _ => ?_
      have hpos : 0 < i.succ.val := by simp [Fin.succ]
      rw [dif_pos hpos]
      have hi : (⟨i.succ.val - 1, by omega⟩ : Fin N) = i := Fin.ext (by simp)
      rw [hi]
    have h2 : (∑ k : Fin (N + 1),
        if h : k.val < N then φ k * m.edgeFlux (q t) ⟨k.val, h⟩ else 0) =
        ∑ i : Fin N, φ i.castSucc * m.edgeFlux (q t) i := by
      rw [Fin.sum_univ_castSucc]
      have hlast : ¬ ((Fin.last N).val < N) := by simp [Fin.last]
      rw [dif_neg hlast, add_zero]
      refine Finset.sum_congr rfl fun i _ => ?_
      have hlt : i.castSucc.val < N := i.isLt
      rw [dif_pos hlt]
      have hi : (⟨i.castSucc.val, hlt⟩ : Fin N) = i := Fin.ext rfl
      rw [hi]
    rw [h1, h2, ← Finset.sum_sub_distrib]
    refine Finset.sum_congr rfl fun i _ => by ring
  -- Edge flux simplification using homogeneity
  have hflux_hom : ∀ i : Fin N, m.edgeFlux (q t) i = b0 * q t i.castSucc - c0 * q t i.succ := by
    intro i
    unfold BDKModel.edgeFlux
    have h1 : i.castSucc ≠ Fin.last N := Fin.castSucc_lt_last i |>.ne
    have h2 : i.succ ≠ 0 := Fin.succ_ne_zero i
    rw [hb _ h1, hc _ h2]
  have hsum_cast : ∑ i : Fin N, q t i.castSucc = bdkSurvival q t := by
    unfold bdkSurvival
    rw [Fin.sum_univ_castSucc, hbdyN, add_zero]
  have hsum_succ : ∑ i : Fin N, q t i.succ = bdkSurvival q t := by
    unfold bdkSurvival
    rw [Fin.sum_univ_succ, hbdy0, zero_add]
  have hsum_k_cast : ∑ i : Fin N, (i.castSucc.val : ℝ) * q t i.castSucc =
      bdkMean q t * bdkSurvival q t := by
    unfold bdkMean bdkCondDist
    rw [Finset.sum_mul]
    have hrewrite : ∀ k : Fin (N + 1),
        (k.val : ℝ) * (q t k / bdkSurvival q t) * bdkSurvival q t = (k.val : ℝ) * q t k := by
      intro k; field_simp [hS.ne']
    simp_rw [hrewrite]
    rw [Fin.sum_univ_castSucc, hbdyN, mul_zero, add_zero]
  have hsum_k_succ : ∑ i : Fin N, (i.succ.val : ℝ) * q t i.succ =
      bdkMean q t * bdkSurvival q t := by
    unfold bdkMean bdkCondDist
    rw [Finset.sum_mul]
    have hrewrite : ∀ k : Fin (N + 1),
        (k.val : ℝ) * (q t k / bdkSurvival q t) * bdkSurvival q t = (k.val : ℝ) * q t k := by
      intro k; field_simp [hS.ne']
    simp_rw [hrewrite]
    rw [Fin.sum_univ_succ, hbdy0, mul_zero, zero_add]
  -- Mean derivative: μ₁'(t) = b0 - c0
  have hmean_deriv : HasDerivAt (bdkMean q) (b0 - c0) t := by
    have hraw : HasDerivAt (fun s => ∑ k : Fin (N + 1), (k.val : ℝ) * bdkCondDist q s k)
        (∑ k : Fin (N + 1), (k.val : ℝ) * ((m.rhs (q t) k + d0 * q t k) / bdkSurvival q t)) t :=
      HasDerivAt.fun_sum fun k _ => (hp_deriv k).const_mul (k.val : ℝ)
    refine hraw.congr_deriv ?_
    have hpull : (∑ k : Fin (N + 1), (k.val : ℝ) * ((m.rhs (q t) k + d0 * q t k) / bdkSurvival q t)) =
        (∑ k : Fin (N + 1), (k.val : ℝ) * (m.rhs (q t) k + d0 * q t k)) / bdkSurvival q t := by
      rw [Finset.sum_div]; refine Finset.sum_congr rfl fun k _ => by ring
    rw [hpull, hsum_by_parts (fun k => (k.val : ℝ))]
    have hdiff : ∀ i : Fin N, ((i.succ.val : ℝ) - (i.castSucc.val : ℝ)) * m.edgeFlux (q t) i =
        b0 * q t i.castSucc - c0 * q t i.succ := by
      intro i
      rw [hflux_hom i]
      have hv : (i.succ.val : ℝ) - (i.castSucc.val : ℝ) = 1 := by simp [Fin.succ, Fin.castSucc]
      rw [hv, one_mul]
    simp_rw [hdiff, Finset.sum_sub_distrib, ← Finset.mul_sum, hsum_cast, hsum_succ]
    field_simp [hS.ne']
  -- Second raw moment derivative: μ₂'(t) = 2(b0 - c0) μ₁(t) + (b0 + c0)
  have hsec_deriv : HasDerivAt (bdkSecondMoment q) (2 * (b0 - c0) * bdkMean q t + (b0 + c0)) t := by
    have hraw : HasDerivAt (fun s => ∑ k : Fin (N + 1), ((k.val : ℝ) ^ 2) * bdkCondDist q s k)
        (∑ k : Fin (N + 1), ((k.val : ℝ) ^ 2) * ((m.rhs (q t) k + d0 * q t k) / bdkSurvival q t)) t :=
      HasDerivAt.fun_sum fun k _ => (hp_deriv k).const_mul ((k.val : ℝ) ^ 2)
    refine hraw.congr_deriv ?_
    have hpull : (∑ k : Fin (N + 1), ((k.val : ℝ) ^ 2) * ((m.rhs (q t) k + d0 * q t k) / bdkSurvival q t)) =
        (∑ k : Fin (N + 1), ((k.val : ℝ) ^ 2) * (m.rhs (q t) k + d0 * q t k)) / bdkSurvival q t := by
      rw [Finset.sum_div]; refine Finset.sum_congr rfl fun k _ => by ring
    rw [hpull, hsum_by_parts (fun k => (k.val : ℝ) ^ 2)]
    have hdiff : ∀ i : Fin N,
        (((i.succ.val : ℝ) ^ 2) - ((i.castSucc.val : ℝ) ^ 2)) * m.edgeFlux (q t) i =
        (2 * b0 * ((i.castSucc.val : ℝ) * q t i.castSucc) + b0 * q t i.castSucc) -
        (2 * c0 * ((i.succ.val : ℝ) * q t i.succ) - c0 * q t i.succ) := by
      intro i
      rw [hflux_hom i]
      have hs : (i.succ.val : ℝ) = (i.castSucc.val : ℝ) + 1 := by simp [Fin.succ, Fin.castSucc]
      rw [hs]; ring
    simp_rw [hdiff, Finset.sum_sub_distrib, Finset.sum_add_distrib, ← Finset.mul_sum,
      hsum_k_cast, hsum_cast, hsum_k_succ, hsum_succ]
    field_simp [hS.ne']
    ring
  refine ⟨hmean_deriv, ?_⟩
  have hsq : HasDerivAt (fun s => (bdkMean q s) ^ 2) (2 * bdkMean q t * (b0 - c0)) t := by
    have hmul : HasDerivAt (fun s => bdkMean q s * bdkMean q s)
        (2 * bdkMean q t * (b0 - c0)) t := (hmean_deriv.mul hmean_deriv).congr_deriv (by ring)
    have hfn : (fun s => bdkMean q s * bdkMean q s) = fun s => (bdkMean q s) ^ 2 := by
      ext s; ring
    rwa [hfn] at hmul
  exact (hsec_deriv.sub hsq).congr_deriv (by ring)

/-! ### Necessary & Sufficient Conditions Breaking Aliasing via Multi-Age / Flux Observations -/

/-- Exact necessary and sufficient 2-age edge-flux identifiability boundary:
given two positive profiles `u₁, u₂ : Fin (N + 1) → ℝ` at ages `T₁, T₂`, the edge rates
`(b_k, c_{k+1})` are uniquely determined by the observed edge fluxes `(J_k(u₁), J_k(u₂))`
IF AND ONLY IF the adjacent-state likelihood ratio changes between the two ages:
`u₁(k+1) / u₁(k) ≠ u₂(k+1) / u₂(k)` (equivalently, in conditioned survivor histograms,
`p₁(k+1) / p₁(k) ≠ p₂(k+1) / p₂(k)`). -/
theorem bdk_two_age_edge_flux_identifiable_iff {N : ℕ}
    (u₁ u₂ : Fin (N + 1) → ℝ) (hu₁ : ∀ k, 0 < u₁ k) (hu₂ : ∀ k, 0 < u₂ k) (k : Fin N) :
    (∀ b₁ c₁ b₂ c₂ : ℝ,
      b₁ * u₁ k.castSucc - c₁ * u₁ k.succ = b₂ * u₁ k.castSucc - c₂ * u₁ k.succ →
      b₁ * u₂ k.castSucc - c₁ * u₂ k.succ = b₂ * u₂ k.castSucc - c₂ * u₂ k.succ →
      b₁ = b₂ ∧ c₁ = c₂) ↔
    u₁ k.succ / u₁ k.castSucc ≠ u₂ k.succ / u₂ k.castSucc := by
  have h1a : 0 < u₁ k.castSucc := hu₁ _
  have h1b : 0 < u₁ k.succ := hu₁ _
  have h2a : 0 < u₂ k.castSucc := hu₂ _
  have h2b : 0 < u₂ k.succ := hu₂ _
  constructor
  · intro hinj heq
    have hcross : u₁ k.succ * u₂ k.castSucc = u₂ k.succ * u₁ k.castSucc :=
      (div_eq_div_iff h1a.ne' h2a.ne').mp heq
    have hsol := hinj (1 / u₁ k.castSucc) (1 / u₁ k.succ) 0 0
      (by field_simp [h1a.ne', h1b.ne']; ring)
      (by field_simp [h1a.ne', h1b.ne']; linarith [hcross])
    have hne : (1 : ℝ) / u₁ k.castSucc ≠ 0 := (div_pos one_pos h1a).ne'
    exact hne hsol.1
  · intro hne b₁ c₁ b₂ c₂ heq1 heq2
    have hdet : u₁ k.succ * u₂ k.castSucc - u₂ k.succ * u₁ k.castSucc ≠ 0 := by
      intro h0
      exact hne ((div_eq_div_iff h1a.ne' h2a.ne').mpr (by linarith))
    have hdb : (b₁ - b₂) * (u₁ k.succ * u₂ k.castSucc - u₂ k.succ * u₁ k.castSucc) = 0 := by
      nlinarith
    have hdc : (c₁ - c₂) * (u₁ k.succ * u₂ k.castSucc - u₂ k.succ * u₁ k.castSucc) = 0 := by
      nlinarith
    have hb0 : b₁ - b₂ = 0 := (mul_eq_zero.mp hdb).resolve_right hdet
    have hc0 : c₁ - c₂ = 0 := (mul_eq_zero.mp hdc).resolve_right hdet
    exact ⟨by linarith, by linarith⟩

/-- **Algebraic recovery of `(b, c, d)` from generator matrix equality** (renamed from the
overstated `bdk_short_time_generator_identifiability`):
If two BDK models `m₁, m₂` have identical generator actions on every basis vector
`m₁.rhs (Pi.single i 1) = m₂.rhs (Pi.single i 1)` (i.e., identical generator matrices `Q₁ = Q₂`),
then their expansion (`b`), contraction (`c`), and killing (`d`) rate vectors coincide.

**Explicit scope caveat:** The hypothesis `hgen` directly assumes equality of the generator
matrices `Q₁ = Q₂` (`rhs` applied to every basis vector `Pi.single i 1`). This lemma is purely
an algebraic entry-extraction fact and does NOT formalize a time variable `t`, a semigroup
`exp(tQ)`, or short-time derivative recovery `q'(0⁺)`. -/
theorem bdk_generator_matrix_determines_rates {N : ℕ} (m₁ m₂ : BDKModel N)
    (hgen : ∀ i : Fin (N + 1), m₁.rhs (Pi.single i 1) = m₂.rhs (Pi.single i 1)) :
    m₁.b = m₂.b ∧ m₁.c = m₂.c ∧ m₁.d = m₂.d := by
  have hmat : ∀ i j : Fin (N + 1), m₁.generator i j = m₂.generator i j := by
    intro i j
    have hij := congrFun (hgen i) j
    unfold BDKModel.rhs at hij
    simp only [Matrix.mulVec, dotProduct, Matrix.transpose_apply, Pi.single_apply] at hij
    simpa using hij
  have hb : m₁.b = m₂.b := by
    ext i
    by_cases hlt : i.val + 1 < N + 1
    · let j : Fin (N + 1) := ⟨i.val + 1, hlt⟩
      have h := hmat i j
      unfold BDKModel.generator at h
      simpa [j] using h
    · have hlast : i = Fin.last N := Fin.ext (by simp [Fin.last]; omega)
      rw [hlast, m₁.b_last, m₂.b_last]
  have hc : m₁.c = m₂.c := by
    ext i
    by_cases hpos : 0 < i.val
    · let j : Fin (N + 1) := ⟨i.val - 1, by omega⟩
      have h := hmat i j
      unfold BDKModel.generator at h
      have h1 : ¬ (j.val = i.val + 1) := by dsimp [j]; omega
      have h2 : i.val = j.val + 1 := by dsimp [j]; omega
      rw [if_neg h1, if_pos h2, if_neg h1, if_pos h2] at h
      exact h
    · have h0 : i = 0 := Fin.ext (by change i.val = 0; omega)
      rw [h0, m₁.c_zero, m₂.c_zero]
  have hd : m₁.d = m₂.d := by
    ext i
    have h1 := bdk_generator_row_sum m₁ i
    have h2 := bdk_generator_row_sum m₂ i
    have hsum : ∑ j : Fin (N + 1), m₁.generator i j = ∑ j : Fin (N + 1), m₂.generator i j :=
      Finset.sum_congr rfl fun j _ => hmat i j
    linarith
  exact ⟨hb, hc, hd⟩

/-- Deprecated alias for `bdk_generator_matrix_determines_rates`. Retained solely for
backwards name compatibility; see the scope caveat on `bdk_generator_matrix_determines_rates`
(assumes generator equality `Q₁ = Q₂` directly with no time variable `t` or `q'(0⁺)`). -/
@[deprecated bdk_generator_matrix_determines_rates (since := "2026-12-30")]
theorem bdk_short_time_generator_identifiability {N : ℕ} (m₁ m₂ : BDKModel N)
    (hgen : ∀ i : Fin (N + 1), m₁.rhs (Pi.single i 1) = m₂.rhs (Pi.single i 1)) :
    m₁.b = m₂.b ∧ m₁.c = m₂.c ∧ m₁.d = m₂.d :=
  bdk_generator_matrix_determines_rates m₁ m₂ hgen

/-! ### Constructive 2-State (`N = 1`) Exact Closed-Form Master Solution -/

/-- Exact 2-state (`N = 1`) BDK model with expansion `b₀ ≥ 0`, contraction `c₁ ≥ 0`, and
uniform killing `d₀ ≥ 0`. -/
def twoStateBDK (b0 c1 d0 : ℝ) (hb : 0 ≤ b0) (hc : 0 ≤ c1) (hd : 0 ≤ d0) : BDKModel 1 where
  b k := if k = 0 then b0 else 0
  c k := if k = 0 then 0 else c1
  d _ := d0
  b_nonneg k := by split_ifs; exact hb; exact le_rfl
  c_nonneg k := by split_ifs; exact le_rfl; exact hc
  d_nonneg _ := hd
  c_zero := by simp
  b_last := by
    have hne : (Fin.last 1 : Fin 2) ≠ 0 := by decide
    simp only [hne, ↓reduceIte]

/-- Exact closed-form solution of the 2-state BDK master equation starting at state `0`
(for `b₀ + c₁ > 0`):
`q₀(t) = e^{-d₀ t} (c₁ + b₀ e^{-(b₀+c₁)t}) / (b₀ + c₁)`,
`q₁(t) = e^{-d₀ t} b₀ (1 - e^{-(b₀+c₁)t}) / (b₀ + c₁)`. -/
theorem bdk_two_state_explicit_solution {b0 c1 d0 : ℝ}
    (hb : 0 ≤ b0) (hc : 0 ≤ c1) (hd : 0 ≤ d0) (hbc : 0 < b0 + c1) :
    let m := twoStateBDK b0 c1 d0 hb hc hd
    let q : ℝ → Fin 2 → ℝ := fun t k =>
      if k = 0 then Real.exp (-d0 * t) * (c1 + b0 * Real.exp (-(b0 + c1) * t)) / (b0 + c1)
      else Real.exp (-d0 * t) * (b0 * (1 - Real.exp (-(b0 + c1) * t))) / (b0 + c1)
    m.IsMasterSolution q ∧
    q 0 = Pi.single 0 (1 : ℝ) ∧
    (∀ t, bdkSurvival q t = Real.exp (-d0 * t)) := by
  intro m q
  have hbc_ne : b0 + c1 ≠ 0 := hbc.ne'
  have hexp_d : ∀ t, HasDerivAt (fun s => Real.exp (-d0 * s)) (-d0 * Real.exp (-d0 * t)) t :=
    fun t => by
      have hlin : HasDerivAt (fun s : ℝ => -d0 * s) (-d0) t := by
        simpa using (hasDerivAt_id t).const_mul (-d0)
      exact hlin.exp.congr_deriv (by ring)
  have hexp_bc : ∀ t, HasDerivAt (fun s => Real.exp (-(b0 + c1) * s))
      (-(b0 + c1) * Real.exp (-(b0 + c1) * t)) t :=
    fun t => by
      have hlin : HasDerivAt (fun s : ℝ => -(b0 + c1) * s) (-(b0 + c1)) t := by
        simpa using (hasDerivAt_id t).const_mul (-(b0 + c1))
      exact hlin.exp.congr_deriv (by ring)
  have hsol : m.IsMasterSolution q := by
    intro t k
    have h10 : (1 : Fin 2) ≠ 0 := by decide
    fin_cases k
    · -- State 0
      change HasDerivAt (fun s => q s 0) (m.rhs (q t) 0) t
      have hfn : (fun s => q s 0) = fun s =>
          Real.exp (-d0 * s) * (c1 + b0 * Real.exp (-(b0 + c1) * s)) / (b0 + c1) := rfl
      rw [hfn]
      have hinner : HasDerivAt (fun s => c1 + b0 * Real.exp (-(b0 + c1) * s))
          (b0 * (-(b0 + c1) * Real.exp (-(b0 + c1) * t))) t :=
        ((hexp_bc t).const_mul b0).const_add c1
      have hprod := ((hexp_d t).mul hinner).div_const (b0 + c1)
      refine hprod.congr_deriv ?_
      have hrhs0 : m.rhs (q t) 0 = -(b0 + d0) * q t 0 + c1 * q t 1 := by
        unfold BDKModel.rhs
        simp only [Matrix.mulVec, dotProduct, Matrix.transpose_apply]
        rw [Fin.sum_univ_two]
        simp [BDKModel.generator, m, twoStateBDK, BDKModel.gamma]
        try ring
      rw [hrhs0]
      simp only [q, ↓reduceIte, h10]
      field_simp [hbc_ne]
      ring
    · -- State 1
      change HasDerivAt (fun s => q s 1) (m.rhs (q t) 1) t
      have hfn : (fun s => q s 1) = fun s =>
          Real.exp (-d0 * s) * (b0 * (1 - Real.exp (-(b0 + c1) * s))) / (b0 + c1) := by
        ext s; simp only [q, h10, ↓reduceIte]
      rw [hfn]
      have hinner : HasDerivAt (fun s => b0 * (1 - Real.exp (-(b0 + c1) * s)))
          (b0 * (0 - (-(b0 + c1) * Real.exp (-(b0 + c1) * t)))) t :=
        ((hasDerivAt_const t (1 : ℝ)).sub (hexp_bc t)).const_mul b0
      have hprod := ((hexp_d t).mul hinner).div_const (b0 + c1)
      refine hprod.congr_deriv ?_
      have hrhs1 : m.rhs (q t) 1 = b0 * q t 0 - (c1 + d0) * q t 1 := by
        unfold BDKModel.rhs
        simp only [Matrix.mulVec, dotProduct, Matrix.transpose_apply]
        rw [Fin.sum_univ_two]
        simp [BDKModel.generator, m, twoStateBDK, BDKModel.gamma]
        try ring
      rw [hrhs1]
      simp only [q, ↓reduceIte, h10]
      field_simp [hbc_ne]
      ring
  refine ⟨hsol, ?_, fun t => ?_⟩
  · ext k
    fin_cases k
    · change q 0 0 = (Pi.single (0 : Fin 2) (1 : ℝ) : Fin 2 → ℝ) 0
      simp only [q, ↓reduceIte, mul_zero, Real.exp_zero, mul_one, Pi.single_eq_same]
      field_simp [hbc_ne]; ring
    · change q 0 1 = (Pi.single (0 : Fin 2) (1 : ℝ) : Fin 2 → ℝ) 1
      have h1_ne : (1 : Fin 2) ≠ 0 := by decide
      simp [q, h1_ne]
  · unfold bdkSurvival
    rw [Fin.sum_univ_two]
    have h1_ne : (1 : Fin 2) ≠ 0 := by decide
    simp only [q, ↓reduceIte, h1_ne]
    field_simp [hbc_ne]
    ring

end HuntingtonCAG.Contractions
