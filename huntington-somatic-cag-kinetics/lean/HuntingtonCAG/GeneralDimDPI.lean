import HuntingtonCAG
import Mathlib.LinearAlgebra.Matrix.PosDef
import Mathlib.LinearAlgebra.Matrix.Determinant.Basic
import Mathlib.LinearAlgebra.Matrix.NonsingularInverse
import Mathlib.Algebra.Polynomial.Roots
import Mathlib.Analysis.Convex.Jensen
import Mathlib.Data.Fin.Tuple.Sort

/-!
# General-Dimension `d` Extended Complete Chebyshev System (Lemma 5) &
# Path-Space Fisher Information / Loewner Data Processing Inequality (Theorem 5)

Machine-checked Lean 4 formalization extending `HuntingtonCAG.lean` to arbitrary dimension
`d : ℕ` (`Fin d`, with no hardcoded small dimension):

## Part I — Lemma 5 (General-`d` ECT System & Gap-`d` Backward Recovery)
1. `lemma5_1_ect_zero_bound`: For EVERY `m : Model`, `aStar : ℕ`, and `r : ℕ`, no nontrivial
   linear combination `∑_{i : Fin r} c_i q_{a*, a*+i}(t)` has `r` distinct zeros in `(0, ∞)`.
2. `lemma5_1_ect_collocation_det_ne_zero` & `lemma5_1_ect_collocation_det_same_sign`:
   For ANY `r : ℕ` and ANY injective positive sample times `t : Fin r → ℝ`, the `r × r`
   collocation matrix `(q_{a*, a*+i}(t_j))` is strictly nonsingular, and its determinant has
   strict constant sign on the entire open positive simplex `0 < t₀ < … < t_{r-1}`.
3. `lemma5_1_ect_sign_matching`: For ANY `p : ℕ` and ANY strictly increasing nodes
   `0 < s₀ < … < s_{p-1} < T`, constructive existence of a linear combination
   `ψ(u) = ∑_{i : Fin (p+1)} c_i q_{a*, a*+i}(T - u)` vanishing at `{s_j}` and strictly
   alternating sign across every node `s_j`.
4. `chapman_kolmogorov_gap_d`: Exact Chapman–Kolmogorov factorization for arbitrary `d ≥ 1`:
   `q_{a, a+d+i}(t) = (f_{a → a+d} ⋆ q_{a+d, a+d+i})(t)`.
5. `annihilatedBy_rolle_zero_bound`: General-order Rolle zero bound for any function
   annihilated by a product of `m` first-order real-root differential operators
   `∏_{ℓ=1}^m (d/dt + α_ℓ)`.
6. `laplace_q_tendsto`: Exact Laplace transform of `q_{a, a+n}` for arbitrary `n : ℕ`
   (including arbitrary confluent exit rates `γ_i = γ_j`) via 1D FTC and non-negativity
   bounds `0 ≤ q ≤ 1`.
7. `lemma5_2_general_gap_d_recovery`: Full **general-`d`** Gap-`d` backward recovery
   (`∀ d ≥ 1`, arbitrary `a : ℕ`): if two models agree on `k ≥ a + d` and match the `2d`
   single-snapshot values `{q_{a, a+d+i}(T)}_{i : Fin (2*d)}`, then:
   - the entire first-passage density `f_{a → a+d}` matches identically on ALL of `ℝ`,
   - the expansion-rate product `∏_{j=a}^{a+d-1} λ_j` is uniquely determined, and
   - the exact unordered exit-rate multiset `(Finset.Ico a (a + d)).val.map m.gamma : Multiset ℝ`
     is uniquely determined (even under arbitrary confluent multiplicities!).

## Part II — Theorem 5 (General-`d` Fisher Information, Loewner DPI, Cramér–Rao & Chebyshev)
8. `theorem5_fisher_dpi_loewner`: General-`d` (`Fin d`) exact Law of Total Covariance
   decomposition `vᵀ (I_path - I_snap) v = ∑_y ∑_{Y(ω)=y} π(ω) ⟨v, s(ω) - s_snap(y)⟩² ≥ 0`,
   yielding `Matrix.PosSemidef (I_path - I_snap)` (`I_snap ≼ I_path` in the Loewner order)
   and exact equality iff the `v`-directional score is a function of the snapshot `Y`.
9. `theorem5_multi_cohort_loewner_dpi`: Additive multi-cohort Loewner DPI across arbitrary
   number `m` of donor cohorts with independent sample sizes `M_j`.
10. `loewner_inv_antitone`: General-`d` Loewner matrix-inversion monotonicity
    (`0 ≺ A ≼ B → B⁻¹ ≼ A⁻¹`) for arbitrary `d : ℕ`.
11. `theorem5_cramer_rao_loewner_and_dpi`: General-`d` multivariate Cramér–Rao bound
    `Cov(θ̂) ≽ I_snap⁻¹ ≽ I_path⁻¹` in the Loewner order for arbitrary `d : ℕ`.
12. `ctmc_path_fisher_diag_formula_posDef` (formerly `theorem5_ctmc_path_fisher_diagonal`,
    deprecated alias retained): Positivity, `Matrix.PosDef`, and algebraic inverse-diagonal
    identity for the postulated `2d × 2d` diagonal formula `ctmcPathFisherDiagFormula`
    (`Matrix.diagonal (1/λ_i * occ_i, 1/μ_i * occ_i)`). Note: this lemma does NOT derive the
    CTMC path-space log-likelihood Fisher matrix from stochastic trajectory measures or bridge
    the finite-space `[Fintype Ω]` DPI (`theorem5_fisher_dpi_loewner`) to CTMC paths.
13. `chebyshev_association_discrete` & `chebyshev_association_continuous`: General discrete
    weighted and continuous probability-density Chebyshev association inequalities.
14. `f_divergence_dpi`: General convex `f`-divergence Data Processing Inequality
    `D_f(P_Y ‖ Q_Y) ≤ D_f(P ‖ Q)` for any convex `f` on `[0, ∞)` and any coarse-graining `Y`.
-/

open MeasureTheory Filter Topology Set Polynomial
open scoped BigOperators Matrix

namespace HuntingtonCAG.GeneralDimDPI

/-! ===========================================================================
    PART I: GENERAL-`d` EXTENDED COMPLETE CHEBYSHEV SYSTEM & GAP-`d` RECOVERY
    (MANUSCRIPT LEMMA 5)
=========================================================================== -/

/-! ### Section 1: Lemma 5(1) — General-`r` Extended Complete Chebyshev System -/

/-- Lemma 5(1) (`ECT`-system zero bound for arbitrary `r : ℕ` and `aStar : ℕ`):
no nontrivial linear combination `∑_{i : Fin r} c_i q_{a*, a*+i}(t)` vanishes at `r`
strictly increasing positive times `0 < t₀ < … < t_{r-1}`. -/
theorem lemma5_1_ect_zero_bound (m : HuntingtonCAG.Model) :
    ∀ (r aStar : ℕ) (c : Fin r → ℝ), (∃ i, c i ≠ 0) →
    ∀ (t : Fin r → ℝ), (∀ j, 0 < t j) → StrictMono t →
    ¬ (∀ j : Fin r, ∑ i : Fin r, c i * HuntingtonCAG.q m aStar (aStar + i.val) (t j) = 0) := by
  intro r
  induction r with
  | zero =>
    intro _ c ⟨i, _⟩; exact Fin.elim0 i
  | succ r ih =>
    intro aStar c hc t ht_pos ht_mono hzero
    cases r with
    | zero =>
      rcases hc with ⟨i, hi⟩
      have hi0 : i = 0 := Fin.ext (by omega)
      subst hi0
      have hz := hzero 0
      rw [Fin.sum_univ_one] at hz
      simp only [Fin.val_zero, add_zero] at hz
      have hqpos : 0 < HuntingtonCAG.q m aStar aStar (t 0) :=
        HuntingtonCAG.q_pos m le_rfl (ht_pos 0)
      exact hi ((mul_eq_zero.mp hz).resolve_right hqpos.ne')
    | succ r' =>
      -- Define G(x) = exp(γ_{aStar} x) * ∑_{i : Fin (r' + 2)} c i * q m aStar (aStar + i) x
      let H : ℝ → ℝ := fun x =>
        ∑ i : Fin (r' + 2), c i * HuntingtonCAG.q m aStar (aStar + i.val) x
      let G : ℝ → ℝ := fun x => Real.exp (m.gamma aStar * x) * H x
      let H_red : ℝ → ℝ := fun x =>
        ∑ i : Fin (r' + 1), c i.succ * HuntingtonCAG.q m (aStar + 1) ((aStar + 1) + i.val) x
      have hG_deriv : ∀ x, HasDerivAt G
          (m.lam aStar * Real.exp (m.gamma aStar * x) * H_red x) x := by
        intro x
        have hexp : HasDerivAt (fun u => Real.exp (m.gamma aStar * u))
            (m.gamma aStar * Real.exp (m.gamma aStar * x)) x := by
          have hlin : HasDerivAt (fun u : ℝ => m.gamma aStar * u) (m.gamma aStar) x := by
            simpa using (hasDerivAt_id x).const_mul (m.gamma aStar)
          exact hlin.exp.congr_deriv (by ring)
        -- Differentiate each term exp(γ_{aStar} u) * q m aStar (aStar + i) u
        have hterm : ∀ i : Fin (r' + 2),
            HasDerivAt (fun u => Real.exp (m.gamma aStar * u) *
              (c i * HuntingtonCAG.q m aStar (aStar + i.val) u))
              (if h : 0 < i.val then
                m.lam aStar * Real.exp (m.gamma aStar * x) *
                  (c i * HuntingtonCAG.q m (aStar + 1) (aStar + i.val) x)
               else 0) x := by
          intro i
          by_cases hpos : 0 < i.val
          · rw [dif_pos hpos]
            have hik : aStar + i.val = (aStar + (i.val - 1)) + 1 := by omega
            have hdb := HuntingtonCAG.hasDerivAt_q_backward m
              (k0 := aStar) (k := aStar + (i.val - 1)) (by omega) x
            rw [← hik] at hdb
            have hprod := hexp.mul (hdb.const_mul (c i))
            refine hprod.congr_deriv ?_
            ring
          · rw [dif_neg hpos]
            have hi0 : i.val = 0 := by omega
            rw [hi0, add_zero]
            have hd0 := HuntingtonCAG.hasDerivAt_q_self m aStar x
            have hprod := hexp.mul (hd0.const_mul (c i))
            refine hprod.congr_deriv ?_
            ring
        have hG_eq : G = fun u => ∑ i : Fin (r' + 2),
            Real.exp (m.gamma aStar * u) * (c i * HuntingtonCAG.q m aStar (aStar + i.val) u) := by
          ext u; dsimp [G, H]; rw [Finset.mul_sum]
        rw [hG_eq]
        have hsum_d := HasDerivAt.fun_sum fun i (_ : i ∈ Finset.univ) => hterm i
        refine hsum_d.congr_deriv ?_
        rw [Fin.sum_univ_succ]
        simp only [Fin.val_zero, lt_self_iff_false, ↓reduceDIte, zero_add]
        dsimp [H_red]
        rw [Finset.mul_sum]
        refine Finset.sum_congr rfl fun i _ => ?_
        have hidx : aStar + (i.val + 1) = (aStar + 1) + i.val := by omega
        rw [hidx]
      -- Apply Rolle's theorem on each adjacent pair (t j.castSucc, t j.succ)
      have hG_zero : ∀ j : Fin (r' + 2), G (t j) = 0 := fun j => by
        dsimp [G, H]; rw [hzero j, mul_zero]
      have hrolle : ∀ j : Fin (r' + 1),
          ∃ s ∈ Set.Ioo (t j.castSucc) (t j.succ), H_red s = 0 := by
        intro j
        have hlt : t j.castSucc < t j.succ := ht_mono Fin.castSucc_lt_succ
        have hcont : ContinuousOn G (Set.Icc (t j.castSucc) (t j.succ)) := fun u _ =>
          (hG_deriv u).continuousAt.continuousWithinAt
        obtain ⟨s, hs_mem, hs_deriv⟩ := exists_hasDerivAt_eq_zero hlt hcont
          (by rw [hG_zero j.castSucc, hG_zero j.succ]) (fun u _ => hG_deriv u)
        have hpref : m.lam aStar * Real.exp (m.gamma aStar * s) ≠ 0 :=
          (mul_pos (m.lam_pos aStar) (Real.exp_pos _)).ne'
        exact ⟨s, hs_mem, (mul_eq_zero.mp hs_deriv).resolve_left hpref⟩
      choose s hs_mem hs_zero using hrolle
      have hs_pos : ∀ j : Fin (r' + 1), 0 < s j := fun j =>
        lt_trans (ht_pos j.castSucc) (hs_mem j).1
      have hs_mono : StrictMono s := by
        intro j₁ j₂ hlt
        have hle : j₁.succ ≤ j₂.castSucc := by
          change j₁.val + 1 ≤ j₂.val; exact Nat.succ_le_of_lt hlt
        have ht_le : t j₁.succ ≤ t j₂.castSucc := ht_mono.monotone hle
        exact lt_trans (lt_of_lt_of_le (hs_mem j₁).2 ht_le) (hs_mem j₂).1
      -- By induction hypothesis at (r' + 1, aStar + 1), all c i.succ must vanish!
      have hc_succ_zero : ∀ i : Fin (r' + 1), c i.succ = 0 := by
        by_contra hne
        push Not at hne
        exact ih (aStar + 1) (fun i => c i.succ) hne s hs_pos hs_mono hs_zero
      -- Therefore H(t 0) = c 0 * q_{aStar, aStar}(t 0) = 0 forces c 0 = 0
      have hc0_zero : c 0 = 0 := by
        have hz0 := hzero 0
        rw [Fin.sum_univ_succ] at hz0
        have hrest : ∑ i : Fin (r' + 1),
            c i.succ * HuntingtonCAG.q m aStar (aStar + i.succ.val) (t 0) = 0 :=
          Finset.sum_eq_zero fun i _ => by rw [hc_succ_zero i, zero_mul]
        rw [hrest, add_zero] at hz0
        simp only [Fin.val_zero, add_zero] at hz0
        exact (mul_eq_zero.mp hz0).resolve_right (HuntingtonCAG.q_pos m le_rfl (ht_pos 0)).ne'
      rcases hc with ⟨i, hi⟩
      cases i using Fin.cases with
      | zero => exact hi hc0_zero
      | succ j => exact hi (hc_succ_zero j)

/-- Collocation matrix `M_{j, i} = q_{a*, a*+i}(t_j)` for arbitrary `r : ℕ`. -/
noncomputable def ectMatrix (m : HuntingtonCAG.Model) (aStar r : ℕ)
    (t : Fin r → ℝ) : Matrix (Fin r) (Fin r) ℝ :=
  Matrix.of fun j i => HuntingtonCAG.q m aStar (aStar + i.val) (t j)

/-- Lemma 5(1b) (Haar / Chebyshev Collocation Nonsingularity for arbitrary `r : ℕ`):
for ANY `r : ℕ`, ANY `aStar : ℕ`, and ANY injective positive evaluation points `t : Fin r → ℝ`,
the `r × r` ECT collocation matrix has nonzero determinant! -/
theorem lemma5_1_ect_collocation_det_ne_zero (m : HuntingtonCAG.Model) (aStar r : ℕ)
    (t : Fin r → ℝ) (ht_pos : ∀ j, 0 < t j) (ht_inj : Function.Injective t) :
    (ectMatrix m aStar r t).det ≠ 0 := by
  -- Sort t into strictly increasing order via an explicit equivalence σ : Fin r ≃ Fin r
  let σ : Fin r ≃ Fin r := Tuple.sort t
  have hmono : StrictMono (t ∘ σ) :=
    (Tuple.monotone_sort t).strictMono_of_injective (ht_inj.comp σ.injective)
  intro hdet0
  -- Find a nontrivial null vector c with (ectMatrix m aStar r (t ∘ σ)) *ᵥ c = 0
  have hdet_sort : (ectMatrix m aStar r (t ∘ σ)).det = 0 := by
    have hsub : ectMatrix m aStar r (t ∘ σ) = (ectMatrix m aStar r t).submatrix σ id := rfl
    rw [hsub, Matrix.det_permute, hdet0, mul_zero]
  obtain ⟨c, hc_ne, hc_ker⟩ := Matrix.exists_mulVec_eq_zero_iff.mpr hdet_sort
  have hc_ex : ∃ i, c i ≠ 0 := by
    by_contra hall; push Not at hall; exact hc_ne (funext hall)
  apply lemma5_1_ect_zero_bound m r aStar c hc_ex (t ∘ σ) (fun j => ht_pos (σ j)) hmono
  intro j
  have hj := congrFun hc_ker j
  simp only [Matrix.mulVec, dotProduct, ectMatrix, Matrix.of_apply, Pi.zero_apply] at hj
  simpa [mul_comm] using hj

/-- Constant strict sign of the ECT collocation determinant on the entire positive open simplex
`{t : Fin r → ℝ | (∀ j, 0 < t j) ∧ StrictMono t}` (by convexity + Intermediate Value Theorem). -/
theorem lemma5_1_ect_collocation_det_same_sign (m : HuntingtonCAG.Model) (aStar r : ℕ)
    (t₁ t₂ : Fin r → ℝ)
    (h1_pos : ∀ j, 0 < t₁ j) (h1_mono : StrictMono t₁)
    (h2_pos : ∀ j, 0 < t₂ j) (h2_mono : StrictMono t₂) :
    0 < (ectMatrix m aStar r t₁).det * (ectMatrix m aStar r t₂).det := by
  let path : ℝ → Fin r → ℝ := fun θ j => (1 - θ) * t₁ j + θ * t₂ j
  let D : ℝ → ℝ := fun θ => (ectMatrix m aStar r (path θ)).det
  have hD_cont : Continuous D := by
    dsimp [D, ectMatrix]
    refine Continuous.matrix_det (continuous_pi fun j => continuous_pi fun i => ?_)
    have hpath_cont : Continuous (fun θ : ℝ => path θ j) :=
      ((continuous_const.sub continuous_id).mul continuous_const).add
        (continuous_id.mul continuous_const)
    exact (HuntingtonCAG.q_continuous m aStar (aStar + i.val)).comp hpath_cont
  have hD_ne : ∀ θ ∈ Set.Icc (0 : ℝ) 1, D θ ≠ 0 := by
    intro θ hθ
    have hpos : ∀ j, 0 < path θ j := fun j => by
      dsimp [path]
      have h1 : 0 ≤ (1 - θ) * t₁ j := mul_nonneg (sub_nonneg.mpr hθ.2) (h1_pos j).le
      have h2 : 0 ≤ θ * t₂ j := mul_nonneg hθ.1 (h2_pos j).le
      rcases eq_or_lt_of_le hθ.1 with rfl | hθpos
      · simp; exact h1_pos j
      · linarith [mul_pos hθpos (h2_pos j)]
    have hmono : StrictMono (path θ) := fun j₁ j₂ hlt => by
      dsimp [path]
      have hd1 : t₁ j₁ < t₁ j₂ := h1_mono hlt
      have hd2 : t₂ j₁ < t₂ j₂ := h2_mono hlt
      rcases eq_or_lt_of_le hθ.1 with rfl | hθpos
      · simpa using hd1
      · nlinarith [sub_nonneg.mpr hθ.2]
    exact lemma5_1_ect_collocation_det_ne_zero m aStar r (path θ) hpos hmono.injective
  have hD0 : D 0 = (ectMatrix m aStar r t₁).det := by
    dsimp [D, path]; congr 1; ext j i; simp [ectMatrix]
  have hD1 : D 1 = (ectMatrix m aStar r t₂).det := by
    dsimp [D, path]; congr 1; ext j i; simp [ectMatrix]
  have hne0 : D 0 ≠ 0 := hD_ne 0 ⟨le_rfl, zero_le_one⟩
  have hne1 : D 1 ≠ 0 := hD_ne 1 ⟨zero_le_one, le_rfl⟩
  by_contra hle
  push Not at hle
  have hlt0 : D 0 * D 1 < 0 := by
    rw [hD0, hD1]
    exact lt_of_le_of_ne hle (mul_ne_zero (hD0 ▸ hne0) (hD1 ▸ hne1))
  -- By IVT on [0, 1], D must vanish somewhere in [0, 1], contradiction!
  rcases lt_or_gt_of_ne hne0 with h0neg | h0pos
  · have h1pos : 0 < D 1 := by nlinarith
    have hmem : (0 : ℝ) ∈ Set.Icc (D 0) (D 1) := ⟨h0neg.le, h1pos.le⟩
    obtain ⟨θ, hθ, hDθ⟩ := intermediate_value_Icc zero_le_one hD_cont.continuousOn hmem
    exact hD_ne θ hθ hDθ
  · have h1neg : D 1 < 0 := by nlinarith
    have hmem : (0 : ℝ) ∈ Set.Icc (D 1) (D 0) := ⟨h1neg.le, h0pos.le⟩
    obtain ⟨θ, hθ, hDθ⟩ := intermediate_value_Icc' zero_le_one hD_cont.continuousOn hmem
    exact hD_ne θ hθ hDθ

/-- Explicit sorting permutation inserting `Fin.last p` at sorted index `p - k` among the
reversed nodes `T - s_{p-1} < … < T - s_0`. -/
def insertRevPerm (p : ℕ) (k : ℕ) (hk : k ≤ p) : Equiv.Perm (Fin (p + 1)) :=
  -- Maps sorted position `pos : Fin (p + 1)` to row index in `Fin.snoc (T - s) (T - u)`:
  --   pos < p - k  =>  ⟨p - 1 - pos, _⟩
  --   pos = p - k  =>  Fin.last p
  --   pos > p - k  =>  ⟨p - pos, _⟩
  { toFun := fun pos =>
      if h1 : pos.val < p - k then ⟨p - 1 - pos.val, by omega⟩
      else if h2 : pos.val = p - k then Fin.last p
      else ⟨p - pos.val, by omega⟩
    invFun := fun row =>
      if hlast : row = Fin.last p then ⟨p - k, by omega⟩
      else if hge : k ≤ row.val then ⟨p - 1 - row.val, by omega⟩
      else ⟨p - row.val, by omega⟩
    left_inv := fun pos => by
      dsimp only
      by_cases h1 : pos.val < p - k
      · rw [dif_pos h1]
        have hnl : (⟨p - 1 - pos.val, by omega⟩ : Fin (p + 1)) ≠ Fin.last p := by
          intro h; have := congrArg Fin.val h; simp [Fin.last] at this; omega
        have hge : k ≤ p - 1 - pos.val := by omega
        rw [dif_neg hnl, dif_pos hge]
        exact Fin.ext (by dsimp; omega)
      · rw [dif_neg h1]
        by_cases h2 : pos.val = p - k
        · rw [dif_pos h2, dif_pos rfl]
          exact Fin.ext (by dsimp; omega)
        · rw [dif_neg h2]
          have hnl : (⟨p - pos.val, by omega⟩ : Fin (p + 1)) ≠ Fin.last p := by
            intro h; have := congrArg Fin.val h; simp [Fin.last] at this; omega
          have hnge : ¬ (k ≤ p - pos.val) := by omega
          rw [dif_neg hnl, dif_neg hnge]
          exact Fin.ext (by dsimp; omega)
    right_inv := fun row => by
      dsimp only
      by_cases hlast : row = Fin.last p
      · subst hlast
        rw [dif_pos rfl]
        have h1 : ¬ (p - k < p - k) := lt_irrefl _
        rw [dif_neg h1, dif_pos rfl]
      · rw [dif_neg hlast]
        have hrow_lt : row.val < p := by
          have := row.isLt
          have hne : row.val ≠ p := fun hv => hlast (Fin.ext (by simpa [Fin.last] using hv))
          omega
        by_cases hge : k ≤ row.val
        · rw [dif_pos hge]
          have h1 : p - 1 - row.val < p - k := by omega
          rw [dif_pos h1]
          exact Fin.ext (by dsimp; omega)
        · rw [dif_neg hge]
          have h1 : ¬ (p - row.val < p - k) := by omega
          have h2 : ¬ (p - row.val = p - k) := by omega
          rw [dif_neg h1, dif_neg h2]
          exact Fin.ext (by dsimp; omega) }

/-- Adjacent rank step flips `insertRevPerm` by a single transposition, hence negates its sign! -/
lemma insertRevPerm_step_sign (p k : ℕ) (hk : k + 1 ≤ p) :
    Equiv.Perm.sign (insertRevPerm p (k + 1) hk) =
      -(Equiv.Perm.sign (insertRevPerm p k (by omega))) := by
  let a : Fin (p + 1) := ⟨p - 1 - k, by omega⟩
  let b : Fin (p + 1) := ⟨p - k, by omega⟩
  have hab : a ≠ b := by intro h; have := congrArg Fin.val h; dsimp [a, b] at this; omega
  have hcomp : insertRevPerm p (k + 1) hk =
      (Equiv.swap a b).trans (insertRevPerm p k (by omega)) := by
    ext pos
    simp only [Equiv.trans_apply, insertRevPerm, Equiv.coe_fn_mk]
    by_cases hpa : pos = a
    · subst hpa
      rw [Equiv.swap_apply_left]
      have h1 : ¬ (a.val < p - (k + 1)) := by dsimp [a]; omega
      have h2 : a.val = p - (k + 1) := by dsimp [a]; omega
      have h3 : ¬ (b.val < p - k) := by dsimp [b]; omega
      have h4 : b.val = p - k := rfl
      rw [dif_neg h1, dif_pos h2, dif_neg h3, dif_pos h4]
    · by_cases hpb : pos = b
      · subst hpb
        rw [Equiv.swap_apply_right]
        have h1 : ¬ (b.val < p - (k + 1)) := by dsimp [b]; omega
        have h2 : ¬ (b.val = p - (k + 1)) := by dsimp [b]; omega
        have h3 : a.val < p - k := by dsimp [a]; omega
        rw [dif_neg h1, dif_neg h2, dif_pos h3]
        dsimp [a, b]; omega
      · rw [Equiv.swap_apply_of_ne_of_ne hpa hpb]
        have hva : pos.val ≠ p - 1 - k := fun hv => hpa (Fin.ext (by dsimp [a]; exact hv))
        have hvb : pos.val ≠ p - k := fun hv => hpb (Fin.ext (by dsimp [b]; exact hv))
        by_cases hlt : pos.val < p - (k + 1)
        · have hlt' : pos.val < p - k := by omega
          rw [dif_pos hlt, dif_pos hlt']
        · have h1 : ¬ (pos.val = p - (k + 1)) := by omega
          have h2 : ¬ (pos.val < p - k) := by omega
          rw [dif_neg hlt, dif_neg h1, dif_neg h2, dif_neg hvb]
  rw [hcomp, Equiv.Perm.sign_trans, Equiv.Perm.sign_swap hab]
  simp [mul_comm]

/-- Sign of `insertRevPerm p k` relative to `k = 0`:
`((Equiv.Perm.sign (insertRevPerm p k) : ℤ) : ℝ) = (-1)^k * ((Equiv.Perm.sign (insertRevPerm p 0) : ℤ) : ℝ)`. -/
lemma insertRevPerm_sign_formula (p : ℕ) : ∀ k (hk : k ≤ p),
    ((Equiv.Perm.sign (insertRevPerm p k hk) : ℤ) : ℝ) =
      (-1 : ℝ) ^ k * ((Equiv.Perm.sign (insertRevPerm p 0 (Nat.zero_le p)) : ℤ) : ℝ) := by
  intro k
  induction k with
  | zero => intro _; simp
  | succ k ih =>
    intro hk
    rw [insertRevPerm_step_sign p k hk, Units.val_neg, Int.cast_neg, ih (by omega), pow_succ]
    ring

/-- Lemma 5(1c) (Constructive Sign-Matching Chebyshev Test Function for arbitrary `p : ℕ`):
for ANY `m : Model`, `aStar : ℕ`, `p : ℕ`, `T > 0`, and strictly increasing sign-change nodes
`s : Fin p → ℝ` in `(0, T)`, there exist coefficients `c : Fin (p + 1) → ℝ` and a global
orientation `ε₀ ∈ {-1, 1}` such that `ψ(u) = ∑_{i : Fin (p+1)} c_i q_{a*, a*+i}(T - u)`
satisfies:
`0 < ε₀ * (-1) ^ (rank_s u) * ψ(u)` for EVERY `u ∈ (0, T) \ range s`, where
`rank_s u = (Finset.univ.filter (fun j : Fin p => s j < u)).card`! -/
theorem lemma5_1_ect_sign_matching (m : HuntingtonCAG.Model) (aStar p : ℕ) {T : ℝ} (_hT : 0 < T)
    (s : Fin p → ℝ) (_hs_pos : ∀ j, 0 < s j) (hs_lt : ∀ j, s j < T) (hs_mono : StrictMono s) :
    ∃ (c : Fin (p + 1) → ℝ) (ε0 : ℝ), (ε0 = 1 ∨ ε0 = -1) ∧
      ∀ u ∈ Set.Ioo (0 : ℝ) T, (∀ j : Fin p, u ≠ s j) →
        let k := (Finset.univ.filter fun j : Fin p => s j < u).card
        0 < ε0 * (-1 : ℝ) ^ k *
          (∑ i : Fin (p + 1), c i * HuntingtonCAG.q m aStar (aStar + i.val) (T - u)) := by
  -- Define ψ(u) as det of ectMatrix at Fin.snoc (T - s) (T - u)
  let rowVec : ℝ → Fin (p + 1) → ℝ := fun u => Fin.snoc (fun j : Fin p => T - s j) (T - u)
  let ψ : ℝ → ℝ := fun u => (ectMatrix m aStar (p + 1) (rowVec u)).det
  -- Extract coefficients c i by cofactor expansion along the last row Fin.last p!
  let baseMat : Fin (p + 1) → Matrix (Fin p) (Fin p) ℝ := fun i =>
    (ectMatrix m aStar (p + 1) (rowVec 0)).submatrix (Fin.last p).succAbove i.succAbove
  let c : Fin (p + 1) → ℝ := fun i =>
    (-1 : ℝ) ^ ((Fin.last p).val + i.val) * (baseMat i).det
  have hψ_eq : ∀ u, ψ u = ∑ i : Fin (p + 1),
      c i * HuntingtonCAG.q m aStar (aStar + i.val) (T - u) := by
    intro u
    dsimp [ψ]
    rw [Matrix.det_succ_row (ectMatrix m aStar (p + 1) (rowVec u)) (Fin.last p)]
    refine Finset.sum_congr rfl fun i _ => ?_
    have hrow_last : ectMatrix m aStar (p + 1) (rowVec u) (Fin.last p) i =
        HuntingtonCAG.q m aStar (aStar + i.val) (T - u) := by
      simp [ectMatrix, rowVec]
    have hsub_eq : (ectMatrix m aStar (p + 1) (rowVec u)).submatrix
        (Fin.last p).succAbove i.succAbove = baseMat i := by
      ext r col
      simp only [Matrix.submatrix_apply, baseMat, ectMatrix, Matrix.of_apply, rowVec]
      have hr : (Fin.last p).succAbove r = r.castSucc := congrFun Fin.succAbove_last r
      rw [hr, Fin.snoc_castSucc, Fin.snoc_castSucc]
    rw [hrow_last, hsub_eq]
    dsimp [c]
    ring
  -- Pick a reference strictly increasing positive tuple t_ref : Fin (p + 1) → ℝ
  let tRef : Fin (p + 1) → ℝ := fun j => ((j.val + 1 : ℕ) : ℝ)
  have htRef_pos : ∀ j, 0 < tRef j := fun j => by dsimp [tRef]; positivity
  have htRef_mono : StrictMono tRef := fun j₁ j₂ hlt => by
    dsimp [tRef]; exact Nat.cast_lt.mpr (Nat.succ_lt_succ hlt)
  have hDref_ne : (ectMatrix m aStar (p + 1) tRef).det ≠ 0 :=
    lemma5_1_ect_collocation_det_ne_zero m aStar (p + 1) tRef htRef_pos htRef_mono.injective
  let sgnD : ℝ := if 0 < (ectMatrix m aStar (p + 1) tRef).det then 1 else -1
  let sgn0 : ℝ := ((Equiv.Perm.sign (insertRevPerm p 0 (Nat.zero_le p)) : ℤ) : ℝ)
  let ε0 : ℝ := sgnD * sgn0
  have hε0_pm : ε0 = 1 ∨ ε0 = -1 := by
    have h1 : sgnD = 1 ∨ sgnD = -1 := by dsimp [sgnD]; split_ifs <;> simp
    have h2 : sgn0 = 1 ∨ sgn0 = -1 := by
      dsimp [sgn0]
      rcases Int.units_eq_one_or (Equiv.Perm.sign (insertRevPerm p 0 (Nat.zero_le p))) with h | h <;>
        simp [h]
    rcases h1 with h1 | h1 <;> rcases h2 with h2 | h2 <;> simp [ε0, h1, h2]
  refine ⟨c, ε0, hε0_pm, fun u hu hne => ?_⟩
  rw [← hψ_eq u]
  let k := (Finset.univ.filter fun j : Fin p => s j < u).card
  have hk_le : k ≤ p := by
    calc k ≤ (Finset.univ : Finset (Fin p)).card := Finset.card_filter_le _ _
      _ = p := Fintype.card_fin p
  -- Characterize which j satisfy s j < u vs u < s j: exactly j.val < k vs k ≤ j.val!
  have hlt_iff : ∀ j : Fin p, s j < u ↔ j.val < k := by
    -- The filter set is a downward-closed subset of Fin p, so it equals {j | j.val < k}!
    have hfilt_eq : Finset.univ.filter (fun j : Fin p => s j < u) =
        Finset.univ.filter (fun j : Fin p => j.val < k) := by
      -- Both finsets have cardinality k, and if j ∈ LHS and i < j then i ∈ LHS
      have hcard_rhs : (Finset.univ.filter (fun j : Fin p => j.val < k)).card = k := by
        have hbij : (Finset.univ.filter (fun j : Fin p => j.val < k)).card =
            (Finset.range k).card := by
          refine Finset.card_bij (fun j _ => j.val)
            (fun j hj => Finset.mem_range.mpr (Finset.mem_filter.mp hj).2)
            (fun j₁ _ j₂ _ h => Fin.ext h)
            (fun n hn => ⟨⟨n, lt_of_lt_of_le (Finset.mem_range.mp hn) hk_le⟩,
              Finset.mem_filter.mpr ⟨Finset.mem_univ _, Finset.mem_range.mp hn⟩, rfl⟩)
        rw [hbij, Finset.card_range]
      by_contra hneq
      -- Must exist j1 in LHS \ RHS and j2 in RHS \ LHS, so j2.val < k ≤ j1.val -> s j2 < s j1 < u, contradiction!
      have hnot_sub : ¬ (Finset.univ.filter (fun j : Fin p => s j < u) ⊆
          Finset.univ.filter (fun j : Fin p => j.val < k)) := by
        intro hsub
        exact hneq (Finset.eq_of_subset_of_card_le hsub (by rw [hcard_rhs]))
      obtain ⟨j₁, hj₁_in, hj₁_not⟩ := Finset.not_subset.mp hnot_sub
      have hnot_sub2 : ¬ (Finset.univ.filter (fun j : Fin p => j.val < k) ⊆
          Finset.univ.filter (fun j : Fin p => s j < u)) := by
        intro hsub
        exact hneq (Finset.eq_of_subset_of_card_le hsub (by rw [hcard_rhs])).symm
      obtain ⟨j₂, hj₂_in, hj₂_not⟩ := Finset.not_subset.mp hnot_sub2
      have h1 : s j₁ < u := (Finset.mem_filter.mp hj₁_in).2
      have h1' : k ≤ j₁.val := not_lt.mp (fun h => hj₁_not (Finset.mem_filter.mpr ⟨Finset.mem_univ _, h⟩))
      have h2' : j₂.val < k := (Finset.mem_filter.mp hj₂_in).2
      have h2 : ¬ (s j₂ < u) := fun h => hj₂_not (Finset.mem_filter.mpr ⟨Finset.mem_univ _, h⟩)
      have hlt_j : j₂ < j₁ := Fin.lt_def.mpr (lt_of_lt_of_le h2' h1')
      exact h2 (lt_trans (hs_mono hlt_j) h1)
    intro j
    have := Finset.ext_iff.mp hfilt_eq j
    simpa only [Finset.mem_filter, Finset.mem_univ, true_and] using this
  have hgt_of_ge : ∀ j : Fin p, k ≤ j.val → u < s j := fun j hge =>
    lt_of_le_of_ne (not_lt.mp fun h => not_lt.mpr hge ((hlt_iff j).mp h)) (hne j)
  -- Show rowVec u ∘ insertRevPerm p k hk_le is strictly positive and StrictMono!
  let σ := insertRevPerm p k hk_le
  let sorted : Fin (p + 1) → ℝ := fun pos => rowVec u (σ pos)
  have hsorted_val : ∀ pos : Fin (p + 1), sorted pos =
      if h1 : pos.val < p - k then T - s ⟨p - 1 - pos.val, by omega⟩
      else if h2 : pos.val = p - k then T - u
      else T - s ⟨p - pos.val, by omega⟩ := by
    intro pos
    dsimp [sorted, σ, insertRevPerm, rowVec]
    by_cases h1 : pos.val < p - k
    · rw [dif_pos h1, dif_pos h1]
      have hcast : (⟨p - 1 - pos.val, by omega⟩ : Fin (p + 1)) =
          (⟨p - 1 - pos.val, by omega⟩ : Fin p).castSucc := rfl
      rw [hcast, Fin.snoc_castSucc]
    · rw [dif_neg h1, dif_neg h1]
      by_cases h2 : pos.val = p - k
      · rw [if_pos h2, dif_pos h2, Fin.snoc_last]
      · rw [if_neg h2, dif_neg h2]
        have hcast : (⟨p - pos.val, by omega⟩ : Fin (p + 1)) =
            (⟨p - pos.val, by omega⟩ : Fin p).castSucc := rfl
        rw [hcast, Fin.snoc_castSucc]
  have hsorted_pos : ∀ pos, 0 < sorted pos := by
    intro pos; rw [hsorted_val pos]
    split_ifs
    · exact sub_pos.mpr (hs_lt _)
    · exact sub_pos.mpr hu.2
    · exact sub_pos.mpr (hs_lt _)
  have hsorted_mono : StrictMono sorted := by
    intro pos₁ pos₂ hlt
    rw [hsorted_val pos₁, hsorted_val pos₂]
    by_cases h1a : pos₁.val < p - k
    · rw [dif_pos h1a]
      by_cases h2a : pos₂.val < p - k
      · rw [dif_pos h2a]
        have hidx : (⟨p - 1 - pos₂.val, by omega⟩ : Fin p) < ⟨p - 1 - pos₁.val, by omega⟩ := by
          change p - 1 - pos₂.val < p - 1 - pos₁.val; omega
        linarith [hs_mono hidx]
      · rw [dif_neg h2a]
        by_cases h2b : pos₂.val = p - k
        · rw [dif_pos h2b]
          linarith [hgt_of_ge ⟨p - 1 - pos₁.val, by omega⟩ (by dsimp; omega)]
        · rw [dif_neg h2b]
          have hidx : (⟨p - pos₂.val, by omega⟩ : Fin p) < ⟨p - 1 - pos₁.val, by omega⟩ := by
            change p - pos₂.val < p - 1 - pos₁.val; omega
          linarith [hs_mono hidx]
    · rw [dif_neg h1a]
      by_cases h1b : pos₁.val = p - k
      · rw [dif_pos h1b]
        have h2a : ¬ (pos₂.val < p - k) := by omega
        have h2b : ¬ (pos₂.val = p - k) := by omega
        rw [dif_neg h2a, dif_neg h2b]
        have hlt_s : s ⟨p - pos₂.val, by omega⟩ < u :=
          (hlt_iff ⟨p - pos₂.val, by omega⟩).mpr (by dsimp; omega)
        linarith
      · rw [dif_neg h1b]
        have h2a : ¬ (pos₂.val < p - k) := by omega
        have h2b : ¬ (pos₂.val = p - k) := by omega
        rw [dif_neg h2a, dif_neg h2b]
        have hidx : (⟨p - pos₂.val, by omega⟩ : Fin p) < ⟨p - pos₁.val, by omega⟩ := by
          change p - pos₂.val < p - pos₁.val; omega
        linarith [hs_mono hidx]
  -- Relate ψ u = sign(σ) * det(ectMatrix sorted)
  have hdet_rel : (ectMatrix m aStar (p + 1) sorted).det =
      ((Equiv.Perm.sign σ : ℤ) : ℝ) * ψ u := by
    have hsub : ectMatrix m aStar (p + 1) sorted =
        (ectMatrix m aStar (p + 1) (rowVec u)).submatrix σ id := rfl
    rw [hsub, Matrix.det_permute]
  have hsgn_sq : (((Equiv.Perm.sign σ : ℤ) : ℝ)) ^ 2 = 1 := by
    rcases Int.units_eq_one_or (Equiv.Perm.sign σ) with h | h <;> simp [h]
  have hψ_rel : ψ u = ((Equiv.Perm.sign σ : ℤ) : ℝ) * (ectMatrix m aStar (p + 1) sorted).det := by
    rw [hdet_rel]; linear_combination -ψ u * hsgn_sq
  have hsame := lemma5_1_ect_collocation_det_same_sign m aStar (p + 1)
    tRef sorted htRef_pos htRef_mono hsorted_pos hsorted_mono
  have hD_sign : 0 < sgnD * (ectMatrix m aStar (p + 1) sorted).det := by
    dsimp [sgnD]
    split_ifs with hpos
    · rw [one_mul]; exact (mul_pos_iff_of_pos_left hpos).mp hsame
    · have hneg : (ectMatrix m aStar (p + 1) tRef).det < 0 := lt_of_le_of_ne (not_lt.mp hpos) hDref_ne
      have hsneg : (ectMatrix m aStar (p + 1) sorted).det < 0 := by nlinarith
      linarith
  have hsgn0_sq : sgn0 ^ 2 = 1 := by
    dsimp [sgn0]
    rcases Int.units_eq_one_or (Equiv.Perm.sign (insertRevPerm p 0 (Nat.zero_le p))) with h | h <;>
      simp [h]
  have hpow_sq : ((-1 : ℝ) ^ k) ^ 2 = 1 := by rw [← pow_mul, mul_comm, pow_mul]; norm_num
  rw [hψ_rel, insertRevPerm_sign_formula p k hk_le]
  have hcalc : ε0 * (-1 : ℝ) ^ k *
      ((-1 : ℝ) ^ k * sgn0 * (ectMatrix m aStar (p + 1) sorted).det) =
      ((-1 : ℝ) ^ k) ^ 2 * sgn0 ^ 2 * (sgnD * (ectMatrix m aStar (p + 1) sorted).det) := by
    dsimp [ε0]; ring
  change 0 < ε0 * (-1 : ℝ) ^ k * ((-1 : ℝ) ^ k * sgn0 * (ectMatrix m aStar (p + 1) sorted).det)
  rw [hcalc, hpow_sq, hsgn0_sq, one_mul, one_mul]
  exact hD_sign

/-! ### Section 2: Lemma 5(2) — General-`d` Gap-`d` Backward Recovery -/

/-- Leibniz differentiation rule for one-sided convolution `conv f v` when `f` is continuous
and `v` is `C¹` with `v 0 = 0`: `(conv f v)'(t) = conv f v' t`. -/
lemma hasDerivAt_conv_of_hasDerivAt {f v v' : ℝ → ℝ} (hf : Continuous f)
    (hv : Continuous v) (hv' : Continuous v') (hd : ∀ x, HasDerivAt v (v' x) x)
    (hv0 : v 0 = 0) (t0 : ℝ) :
    HasDerivAt (HuntingtonCAG.conv f v) (HuntingtonCAG.conv f v' t0) t0 := by
  -- Split conv f v t = ∫_0^{t0} f(s) v(t - s) ds + ∫_{t0}^t f(s) v(t - s) ds
  have hsplit : ∀ t, HuntingtonCAG.conv f v t =
      (∫ s in (0 : ℝ)..t0, f s * v (t - s)) + (∫ s in t0..t, f s * v (t - s)) := fun t => by
    unfold HuntingtonCAG.conv
    have hc : Continuous (fun s => f s * v (t - s)) :=
      hf.mul (hv.comp (continuous_const.sub continuous_id))
    exact (intervalIntegral.integral_add_adjacent_intervals
      (hc.intervalIntegrable 0 t0) (hc.intervalIntegrable t0 t)).symm
  -- Term 1: fixed endpoints [0, t0], differentiate under integral sign
  have hd1 : HasDerivAt (fun t => ∫ s in (0 : ℝ)..t0, f s * v (t - s))
      (∫ s in (0 : ℝ)..t0, f s * v' (t0 - s)) t0 := by
    let F : ℝ → ℝ → ℝ := fun t s => f s * v (t - s)
    let F' : ℝ → ℝ → ℝ := fun t s => f s * v' (t - s)
    obtain ⟨Bf, hBf⟩ := (isCompact_uIcc (a := (0 : ℝ)) (b := t0)).exists_bound_of_continuousOn
      hf.continuousOn
    let R : ℝ := |t0| + 1
    obtain ⟨Bv', hBv'⟩ := isCompact_Icc.exists_bound_of_continuousOn
      (s := Set.Icc (-2 * R) (2 * R)) hv'.continuousOn
    let C : ℝ := max Bf 0 * max Bv' 0
    have hdom := intervalIntegral.hasDerivAt_integral_of_dominated_loc_of_deriv_le
      (μ := volume) (F := F) (F' := F') (x₀ := t0) (s := Metric.ball t0 1)
      (bound := fun _ => C) (a := 0) (b := t0)
      (Metric.ball_mem_nhds t0 zero_lt_one)
      (Eventually.of_forall fun t =>
        (hf.mul (hv.comp (continuous_const.sub continuous_id))).aestronglyMeasurable)
      ((hf.mul (hv.comp (continuous_const.sub continuous_id))).intervalIntegrable 0 t0)
      ((hf.mul (hv'.comp (continuous_const.sub continuous_id))).aestronglyMeasurable)
      (Eventually.of_forall fun s hs t ht => by
        have hs_uIcc : s ∈ Set.uIcc (0 : ℝ) t0 := Set.uIoc_subset_uIcc hs
        have hfs : |f s| ≤ max Bf 0 :=
          le_trans (by simpa [Real.norm_eq_abs] using hBf s hs_uIcc) (le_max_left _ _)
        have hts_mem : t - s ∈ Set.Icc (-2 * R) (2 * R) := by
          have ht_dist : |t - t0| < 1 := by simpa [Metric.mem_ball, Real.dist_eq] using ht
          have ht_abs : |t| ≤ R := by
            have := abs_sub_abs_le_abs_sub t t0; dsimp [R]; linarith [abs_nonneg t0]
          have hs_abs : |s| ≤ |t0| := by
            rw [Set.mem_uIcc] at hs_uIcc
            rcases hs_uIcc with ⟨h1, h2⟩ | ⟨h1, h2⟩
            · rw [abs_of_nonneg h1]; exact le_trans h2 (le_abs_self t0)
            · rw [abs_of_nonpos h2]; have := neg_le_abs t0; linarith
          have hsub_abs : |t - s| ≤ 2 * R := by
            calc |t - s| ≤ |t| + |s| := abs_sub t s
              _ ≤ R + |t0| := add_le_add ht_abs hs_abs
              _ ≤ 2 * R := by dsimp [R]; linarith [abs_nonneg t0]
          have habs := abs_le.mp hsub_abs
          exact ⟨by linarith [habs.1], habs.2⟩
        have hv's : |v' (t - s)| ≤ max Bv' 0 :=
          le_trans (by simpa [Real.norm_eq_abs] using hBv' (t - s) hts_mem) (le_max_left _ _)
        simp only [F', Real.norm_eq_abs, abs_mul]
        exact mul_le_mul hfs hv's (abs_nonneg _) (le_max_right _ _))
      intervalIntegrable_const
      (Eventually.of_forall fun s _ t _ => by
        have hsub : HasDerivAt (fun x : ℝ => x - s) 1 t := by
          simpa using (hasDerivAt_id t).sub_const s
        have hcomp : HasDerivAt (fun x : ℝ => v (x - s)) (v' (t - s)) t := by
          have hc := HasDerivAt.comp t (hd (t - s)) hsub
          rw [mul_one] at hc
          exact hc
        exact hcomp.const_mul (f s))
    exact hdom.2
  -- Term 2: ∫_{t0}^t f(s) v(t - s) ds has derivative 0 at t0 since v 0 = 0
  have hd2 : HasDerivAt (fun t => ∫ s in t0..t, f s * v (t - s)) 0 t0 := by
    rw [hasDerivAt_iff_tendsto_slope_zero]
    simp only [intervalIntegral.integral_same, sub_zero, smul_eq_mul]
    rw [Metric.tendsto_nhds]
    intro ε hε
    -- Bound |f| on [t0 - 1, t0 + 1] by Mf ≥ 1
    obtain ⟨Bf, hBf⟩ := isCompact_Icc.exists_bound_of_continuousOn
      (s := Set.Icc (t0 - 1) (t0 + 1)) hf.continuousOn
    let Mf : ℝ := max Bf 1
    have hMf_pos : 0 < Mf := lt_of_lt_of_le zero_lt_one (le_max_right _ _)
    -- By continuity of v at 0 with v 0 = 0, pick δ ∈ (0, 1] such that |x| < δ → |v x| < ε / (2 Mf)
    have hv_cont0 : Tendsto v (𝓝 0) (𝓝 0) := by
      simpa [hv0] using (hv.continuousAt (x := (0 : ℝ))).tendsto
    rw [Metric.tendsto_nhds_nhds] at hv_cont0
    obtain ⟨δ₀, hδ₀, hv_small⟩ := hv_cont0 (ε / (2 * Mf)) (div_pos hε (mul_pos two_pos hMf_pos))
    let δ : ℝ := min (δ₀ / 2) 1
    have hδ_pos : 0 < δ := lt_min (half_pos hδ₀) zero_lt_one
    rw [eventually_nhdsWithin_iff, Metric.eventually_nhds_iff]
    refine ⟨δ, hδ_pos, fun h hh hne => ?_⟩
    rw [Real.dist_eq, sub_zero] at hh ⊢
    have hh_abs : |h| < δ := hh
    have hh_le1 : |h| ≤ 1 := le_trans hh_abs.le (min_le_right _ _)
    have hh_lt_δ0 : |h| < δ₀ := lt_of_lt_of_le hh_abs (le_trans (min_le_left _ _) (by linarith))
    have hbound : ∀ s ∈ Set.uIoc t0 (t0 + h), ‖f s * v (t0 + h - s)‖ ≤ Mf * (ε / (2 * Mf)) := by
      intro s hs
      have hs_uIcc := Set.uIoc_subset_uIcc hs
      have hs_in : s ∈ Set.Icc (t0 - 1) (t0 + 1) := by
        rw [Set.mem_uIcc] at hs_uIcc
        have hab := abs_le.mp hh_le1
        rcases hs_uIcc with ⟨h1, h2⟩ | ⟨h1, h2⟩ <;> constructor <;> linarith
      have hfs : |f s| ≤ Mf :=
        le_trans (by simpa [Real.norm_eq_abs] using hBf s hs_in) (le_max_left _ _)
      have hdiff_le : |t0 + h - s| ≤ |h| := by
        rw [Set.mem_uIcc] at hs_uIcc
        rcases hs_uIcc with ⟨h1, h2⟩ | ⟨h1, h2⟩
        · rw [abs_of_nonneg (by linarith), abs_of_nonneg (by linarith)]; linarith
        · rw [abs_of_nonpos (by linarith), abs_of_nonpos (by linarith)]; linarith
      have hvs : |v (t0 + h - s)| < ε / (2 * Mf) := by
        have hdist : dist (t0 + h - s) 0 < δ₀ := by
          rw [Real.dist_eq, sub_zero]; exact lt_of_le_of_lt hdiff_le hh_lt_δ0
        simpa [Real.dist_eq] using hv_small hdist
      rw [Real.norm_eq_abs, abs_mul]
      exact mul_le_mul hfs hvs.le (abs_nonneg _) hMf_pos.le
    have hint_norm := intervalIntegral.norm_integral_le_of_norm_le_const hbound
    rw [Real.norm_eq_abs, add_sub_cancel_left] at hint_norm
    rw [abs_mul, abs_inv]
    have hmul_le : |h|⁻¹ * |∫ s in t0..(t0 + h), f s * v (t0 + h - s)| ≤
        |h|⁻¹ * (Mf * (ε / (2 * Mf)) * |h|) :=
      mul_le_mul_of_nonneg_left hint_norm (inv_nonneg.mpr (abs_nonneg h))
    have hsimp : |h|⁻¹ * (Mf * (ε / (2 * Mf)) * |h|) = ε / 2 := by
      have hhne : |h| ≠ 0 := abs_ne_zero.mpr hne
      field_simp [hhne, hMf_pos.ne']
    linarith
  have hsum := hd1.add hd2
  have hfn : ((fun t => ∫ s in (0 : ℝ)..t0, f s * v (t - s)) + fun t => ∫ s in t0..t, f s * v (t - s)) =
      HuntingtonCAG.conv f v := by
    ext t; exact (hsplit t).symm
  rw [hfn, add_zero] at hsum
  exact hsum

/-- Exact Chapman–Kolmogorov factorization for arbitrary gap `d ≥ 1` and `i : ℕ`:
`q_{a, a+d+i}(t) = (f_{a → a+d} ⋆ q_{a+d, a+d+i})(t)` where
`f_{a → a+d}(s) = λ_{a+d-1} q_{a, a+d-1}(s)`. -/
theorem chapman_kolmogorov_gap_d (m : HuntingtonCAG.Model) (a : ℕ) {d : ℕ} (hd : 1 ≤ d) :
    ∀ (i : ℕ) (t : ℝ),
      HuntingtonCAG.q m a (a + d + i) t =
        HuntingtonCAG.conv (fun s => m.lam (a + d - 1) * HuntingtonCAG.q m a (a + d - 1) s)
          (HuntingtonCAG.q m (a + d) (a + d + i)) t := by
  let f : ℝ → ℝ := fun s => m.lam (a + d - 1) * HuntingtonCAG.q m a (a + d - 1) s
  have hf_cont : Continuous f := continuous_const.mul (HuntingtonCAG.q_continuous m a (a + d - 1))
  intro i
  induction i with
  | zero =>
    intro t
    have hidx : a + d + 0 = (a + d - 1) + 1 := by omega
    rw [hidx, HuntingtonCAG.q_succ m (by omega) t, HuntingtonCAG.conv_const_mul_left]
    have hself : HuntingtonCAG.q m (a + d) ((a + d - 1) + 1) =
        HuntingtonCAG.expKernel (m.gamma ((a + d - 1) + 1)) := by
      ext s; rw [← hidx, add_zero, HuntingtonCAG.q_self]
    rw [hself]
  | succ i ih =>
    intro t
    have hidx : a + d + (i + 1) = (a + d + i) + 1 := by omega
    refine HuntingtonCAG.ode_unique
      (h₁ := HuntingtonCAG.q m a (a + d + (i + 1)))
      (h₂ := HuntingtonCAG.conv f (HuntingtonCAG.q m (a + d) (a + d + (i + 1))))
      (u := fun s => m.lam (a + d + i) * HuntingtonCAG.q m a (a + d + i) s)
      (γ := m.gamma (a + d + (i + 1))) ?_ ?_ ?_ t
    · intro x
      rw [hidx]; exact HuntingtonCAG.hasDerivAt_q_succ m (by omega) x
    · intro x
      have hv_d : ∀ y, HasDerivAt (HuntingtonCAG.q m (a + d) (a + d + (i + 1)))
          (m.lam (a + d + i) * HuntingtonCAG.q m (a + d) (a + d + i) y -
            m.gamma (a + d + (i + 1)) * HuntingtonCAG.q m (a + d) (a + d + (i + 1)) y) y :=
        fun y => by rw [hidx]; exact HuntingtonCAG.hasDerivAt_q_succ m (by omega) y
      have hv'_cont : Continuous (fun y =>
          m.lam (a + d + i) * HuntingtonCAG.q m (a + d) (a + d + i) y -
            m.gamma (a + d + (i + 1)) * HuntingtonCAG.q m (a + d) (a + d + (i + 1)) y) :=
        (continuous_const.mul (HuntingtonCAG.q_continuous m (a + d) (a + d + i))).sub
          (continuous_const.mul (HuntingtonCAG.q_continuous m (a + d) (a + d + (i + 1))))
      have hd_conv := hasDerivAt_conv_of_hasDerivAt hf_cont
        (HuntingtonCAG.q_continuous m (a + d) (a + d + (i + 1))) hv'_cont hv_d
        (HuntingtonCAG.q_zero_ne m (by omega)) x
      refine hd_conv.congr_deriv ?_
      unfold HuntingtonCAG.conv
      have hi1 : IntervalIntegrable (fun s => f s * (m.lam (a + d + i) *
          HuntingtonCAG.q m (a + d) (a + d + i) (x - s))) volume 0 x :=
        (hf_cont.mul (continuous_const.mul ((HuntingtonCAG.q_continuous m (a + d) (a + d + i)).comp
          (continuous_const.sub continuous_id)))).intervalIntegrable 0 x
      have hi2 : IntervalIntegrable (fun s => f s * (m.gamma (a + d + (i + 1)) *
          HuntingtonCAG.q m (a + d) (a + d + (i + 1)) (x - s))) volume 0 x :=
        (hf_cont.mul (continuous_const.mul ((HuntingtonCAG.q_continuous m (a + d) (a + d + (i + 1))).comp
          (continuous_const.sub continuous_id)))).intervalIntegrable 0 x
      have hsub : (fun s => f s * (m.lam (a + d + i) * HuntingtonCAG.q m (a + d) (a + d + i) (x - s) -
          m.gamma (a + d + (i + 1)) * HuntingtonCAG.q m (a + d) (a + d + (i + 1)) (x - s))) =
          fun s => f s * (m.lam (a + d + i) * HuntingtonCAG.q m (a + d) (a + d + i) (x - s)) -
            f s * (m.gamma (a + d + (i + 1)) * HuntingtonCAG.q m (a + d) (a + d + (i + 1)) (x - s)) := by
        ext s; ring
      rw [hsub, intervalIntegral.integral_sub hi1 hi2]
      have hpull1 : ∫ s in (0 : ℝ)..x, f s * (m.lam (a + d + i) *
          HuntingtonCAG.q m (a + d) (a + d + i) (x - s)) =
          m.lam (a + d + i) * HuntingtonCAG.q m a (a + d + i) x := by
        rw [ih x]; unfold HuntingtonCAG.conv
        rw [← intervalIntegral.integral_const_mul]
        refine intervalIntegral.integral_congr fun s _ => by ring
      have hpull2 : ∫ s in (0 : ℝ)..x, f s * (m.gamma (a + d + (i + 1)) *
          HuntingtonCAG.q m (a + d) (a + d + (i + 1)) (x - s)) =
          m.gamma (a + d + (i + 1)) * ∫ s in (0 : ℝ)..x, f s *
            HuntingtonCAG.q m (a + d) (a + d + (i + 1)) (x - s) := by
        rw [← intervalIntegral.integral_const_mul]
        refine intervalIntegral.integral_congr fun s _ => by ring
      rw [hpull1, hpull2]
    · rw [HuntingtonCAG.q_zero_ne m (by omega), HuntingtonCAG.conv_zero]

/-- Inductive annihilation by a product of first-order real-root differential operators
`∏_{α ∈ L} (d/dt + α)`. -/
def AnnihilatedBy : List ℝ → (ℝ → ℝ) → Prop
  | [], g => ∀ t, g t = 0
  | α :: L, g => ∃ g' : ℝ → ℝ, (∀ t, HasDerivAt g (g' t) t) ∧
      AnnihilatedBy L (fun t => g' t + α * g t)

/-- General-order Rolle zero bound: if `g` is annihilated by a product of `L.length` first-order
real-root operators `(d/dt + α)` and vanishes at `L.length` strictly increasing points,
then `g ≡ 0` identically on all of `ℝ`! -/
theorem annihilatedBy_rolle_zero_bound :
    ∀ (L : List ℝ) (g : ℝ → ℝ), AnnihilatedBy L g →
      (∃ t : Fin L.length → ℝ, StrictMono t ∧ ∀ j, g (t j) = 0) →
      ∀ s, g s = 0 := by
  intro L
  induction L with
  | nil =>
    intro g hg _ s; exact hg s
  | cons α L ih =>
    intro g ⟨g', hg', hL⟩ ⟨t, ht_mono, ht_zero⟩
    let H : ℝ → ℝ := fun x => Real.exp (α * x) * g x
    have hH_deriv : ∀ x, HasDerivAt H (Real.exp (α * x) * (g' x + α * g x)) x := fun x => by
      have hexp : HasDerivAt (fun u => Real.exp (α * u)) (α * Real.exp (α * x)) x := by
        have hlin : HasDerivAt (fun u : ℝ => α * u) α x := by
          simpa using (hasDerivAt_id x).const_mul α
        exact hlin.exp.congr_deriv (by ring)
      exact (hexp.mul (hg' x)).congr_deriv (by ring)
    have hH_zero : ∀ j : Fin (L.length + 1), H (t j) = 0 := fun j => by
      dsimp [H]; rw [ht_zero j, mul_zero]
    have hrolle : ∀ j : Fin L.length,
        ∃ u ∈ Set.Ioo (t j.castSucc) (t j.succ), g' u + α * g u = 0 := by
      intro j
      have hlt : t j.castSucc < t j.succ := ht_mono Fin.castSucc_lt_succ
      have hcont : ContinuousOn H (Set.Icc (t j.castSucc) (t j.succ)) := fun x _ =>
        (hH_deriv x).continuousAt.continuousWithinAt
      obtain ⟨u, hu_mem, hu_d⟩ := exists_hasDerivAt_eq_zero hlt hcont
        (by rw [hH_zero j.castSucc, hH_zero j.succ]) (fun x _ => hH_deriv x)
      exact ⟨u, hu_mem, (mul_eq_zero.mp hu_d).resolve_left (Real.exp_pos _).ne'⟩
    choose u hu_mem hu_zero using hrolle
    have hu_mono : StrictMono u := by
      intro j₁ j₂ hlt
      have hle : j₁.succ ≤ j₂.castSucc := by
        change j₁.val + 1 ≤ j₂.val; exact Nat.succ_le_of_lt hlt
      exact lt_of_le_of_lt (le_trans (hu_mem j₁).2.le (ht_mono.monotone hle)) (hu_mem j₂).1
    have hred_zero : ∀ x, g' x + α * g x = 0 := ih _ hL ⟨u, hu_mono, hu_zero⟩
    have hH_d0 : ∀ x, HasDerivAt H 0 x := fun x => by
      simpa [hred_zero x] using hH_deriv x
    intro s
    have hconst : H s = H (t 0) := is_const_of_deriv_eq_zero
      (fun x => (hH_d0 x).differentiableAt) (fun x => (hH_d0 x).deriv) s (t 0)
    rw [hH_zero 0] at hconst
    exact (mul_eq_zero.mp hconst).resolve_left (Real.exp_pos _).ne'

/-- Finite linear span of `{q m a (a + k) | k ≤ n}`. -/
def IsQSpan (m : HuntingtonCAG.Model) (a n : ℕ) (h : ℝ → ℝ) : Prop :=
  ∃ c : Fin (n + 1) → ℝ, ∀ t, h t = ∑ k : Fin (n + 1), c k * HuntingtonCAG.q m a (a + k.val) t

lemma isQSpan_neg {m : HuntingtonCAG.Model} {a n : ℕ} {h : ℝ → ℝ}
    (hh : IsQSpan m a n h) : IsQSpan m a n (fun t => -h t) := by
  rcases hh with ⟨c, hc⟩
  refine ⟨fun k => -c k, fun t => ?_⟩
  dsimp only
  rw [hc t, ← Finset.sum_neg_distrib]
  refine Finset.sum_congr rfl fun k _ => by ring

/-- `(d/dt + α)` maps `IsQSpan m a n` into `IsQSpan m a n`. -/
lemma isQSpan_deriv_shift {m : HuntingtonCAG.Model} {a n : ℕ} {h : ℝ → ℝ}
    (hh : IsQSpan m a n h) (α : ℝ) :
    ∃ h' : ℝ → ℝ, (∀ t, HasDerivAt h (h' t) t) ∧ IsQSpan m a n (fun t => h' t + α * h t) := by
  rcases hh with ⟨c, hc⟩
  let h' : ℝ → ℝ := fun t => ∑ k : Fin (n + 1), c k * HuntingtonCAG.qDeriv m a (a + k.val) t
  have hderiv : ∀ t, HasDerivAt h (h' t) t := by
    intro t
    have hfn : h = fun s => ∑ k : Fin (n + 1), c k * HuntingtonCAG.q m a (a + k.val) s :=
      funext hc
    rw [hfn]
    exact HasDerivAt.fun_sum fun k _ => (HuntingtonCAG.hasDerivAt_q m a (a + k.val) t).const_mul (c k)
  let c' : Fin (n + 1) → ℝ := fun k =>
    c k * (α - m.gamma (a + k.val)) +
      if hk : k.val + 1 < n + 1 then c ⟨k.val + 1, hk⟩ * m.lam (a + k.val) else 0
  refine ⟨h', hderiv, c', fun t => ?_⟩
  dsimp only
  rw [hc t]
  dsimp only [h']
  rw [Finset.mul_sum, ← Finset.sum_add_distrib]
  -- Expand qDeriv m a (a + k) = λ_{a+k-1} q_{a, a+k-1} - γ_{a+k} q_{a, a+k}
  have hterm : ∀ k : Fin (n + 1),
      c k * HuntingtonCAG.qDeriv m a (a + k.val) t + α * (c k * HuntingtonCAG.q m a (a + k.val) t) =
      c k * (α - m.gamma (a + k.val)) * HuntingtonCAG.q m a (a + k.val) t +
      (if hk : 0 < k.val then
        c k * m.lam (a + (k.val - 1)) * HuntingtonCAG.q m a (a + (k.val - 1)) t else 0) := by
    intro k
    unfold HuntingtonCAG.qDeriv
    have hnotlt : ¬ (a + k.val < a) := by omega
    rw [if_neg hnotlt]
    by_cases hk0 : k.val = 0
    · have heq : a + k.val = a := by omega
      have hnpos : ¬ (0 < k.val) := by omega
      rw [if_pos heq, dif_neg hnpos, hk0, add_zero]; ring
    · have hne : a + k.val ≠ a := by omega
      have hpos : 0 < k.val := by omega
      have hsub : a + k.val - 1 = a + (k.val - 1) := by omega
      rw [if_neg hne, dif_pos hpos, hsub]; ring
  simp_rw [hterm, Finset.sum_add_distrib]
  -- Reindex the shifted sum
  have hshift : (∑ k : Fin (n + 1),
      if hk : 0 < k.val then
        c k * m.lam (a + (k.val - 1)) * HuntingtonCAG.q m a (a + (k.val - 1)) t else 0) =
      ∑ k : Fin (n + 1),
        (if hk : k.val + 1 < n + 1 then c ⟨k.val + 1, hk⟩ * m.lam (a + k.val) else 0) *
          HuntingtonCAG.q m a (a + k.val) t := by
    rw [Fin.sum_univ_succ, Fin.sum_univ_castSucc]
    have hlast : ¬ ((Fin.last n).val + 1 < n + 1) := by simp [Fin.last]
    simp only [Fin.val_zero, lt_self_iff_false, ↓reduceDIte, zero_add, hlast, zero_mul, add_zero]
    refine Finset.sum_congr rfl fun i _ => ?_
    have hpos : 0 < i.succ.val := Nat.succ_pos i.val
    have hlt : i.castSucc.val + 1 < n + 1 := Nat.succ_lt_succ i.isLt
    rw [dif_pos hpos, dif_pos hlt]
    have h1 : i.succ.val - 1 = i.castSucc.val := by simp [Fin.succ, Fin.castSucc]
    have h2 : (⟨i.castSucc.val + 1, hlt⟩ : Fin (n + 1)) = i.succ := Fin.ext (by simp)
    rw [h1, h2]
  rw [hshift, ← Finset.sum_add_distrib]
  refine Finset.sum_congr rfl fun k _ => by dsimp only [c']; ring

/-- Every function in `IsQSpan m a n` is annihilated by a list of `n + 1` real rates
`(d/dt + γ_{a+n}) ⋯ (d/dt + γ_a)`. -/
lemma isQSpan_annihilatedBy (m : HuntingtonCAG.Model) (a : ℕ) :
    ∀ (n : ℕ) (h : ℝ → ℝ), IsQSpan m a n h →
      ∃ L : List ℝ, L.length = n + 1 ∧ AnnihilatedBy L h := by
  intro n
  induction n with
  | zero =>
    intro h ⟨c, hc⟩
    refine ⟨[m.gamma a], rfl, fun t => c 0 * (-m.gamma a * HuntingtonCAG.q m a a t), ?_, ?_⟩
    · intro t
      have hfn : h = fun s => c 0 * HuntingtonCAG.q m a a s := by
        ext s; rw [hc s, Fin.sum_univ_one]; simp
      rw [hfn]
      exact (HuntingtonCAG.hasDerivAt_q_self m a t).const_mul (c 0)
    · intro t
      dsimp only
      rw [hc t, Fin.sum_univ_one]; simp; ring
  | succ n ih =>
    intro h ⟨c, hc⟩
    -- Apply (d/dt + γ_{a+n+1}) to eliminate the top term q_{a, a+n+1}, landing in IsQSpan m a n!
    let h' : ℝ → ℝ := fun t => ∑ k : Fin (n + 2), c k * HuntingtonCAG.qDeriv m a (a + k.val) t
    have hderiv : ∀ t, HasDerivAt h (h' t) t := fun t => by
      have hfn : h = fun s => ∑ k : Fin (n + 2), c k * HuntingtonCAG.q m a (a + k.val) s :=
        funext hc
      rw [hfn]
      exact HasDerivAt.fun_sum fun k _ =>
        (HuntingtonCAG.hasDerivAt_q m a (a + k.val) t).const_mul (c k)
    let cRed : Fin (n + 1) → ℝ := fun k =>
      c k.castSucc * (m.gamma (a + (n + 1)) - m.gamma (a + k.val)) +
        c k.succ * m.lam (a + k.val)
    have hred_span : IsQSpan m a n (fun t => h' t + m.gamma (a + (n + 1)) * h t) := by
      refine ⟨cRed, fun t => ?_⟩
      dsimp only
      rw [hc t]; dsimp only [h']
      rw [Finset.mul_sum, ← Finset.sum_add_distrib]
      have hterm : ∀ k : Fin (n + 2),
          c k * HuntingtonCAG.qDeriv m a (a + k.val) t +
            m.gamma (a + (n + 1)) * (c k * HuntingtonCAG.q m a (a + k.val) t) =
          c k * (m.gamma (a + (n + 1)) - m.gamma (a + k.val)) * HuntingtonCAG.q m a (a + k.val) t +
          (if hk : 0 < k.val then
            c k * m.lam (a + (k.val - 1)) * HuntingtonCAG.q m a (a + (k.val - 1)) t else 0) := by
        intro k
        unfold HuntingtonCAG.qDeriv
        have hnotlt : ¬ (a + k.val < a) := by omega
        rw [if_neg hnotlt]
        by_cases hk0 : k.val = 0
        · have heq : a + k.val = a := by omega
          have hnpos : ¬ (0 < k.val) := by omega
          rw [if_pos heq, dif_neg hnpos, hk0, add_zero]; ring
        · have hne : a + k.val ≠ a := by omega
          have hpos : 0 < k.val := by omega
          have hsub : a + k.val - 1 = a + (k.val - 1) := by omega
          rw [if_neg hne, dif_pos hpos, hsub]; ring
      simp_rw [hterm, Finset.sum_add_distrib]
      have h1 : (∑ k : Fin (n + 2), c k * (m.gamma (a + (n + 1)) - m.gamma (a + k.val)) *
          HuntingtonCAG.q m a (a + k.val) t) =
          ∑ k : Fin (n + 1), c k.castSucc * (m.gamma (a + (n + 1)) - m.gamma (a + k.val)) *
            HuntingtonCAG.q m a (a + k.val) t := by
        rw [Fin.sum_univ_castSucc]
        simp [Fin.last]
      have h2 : (∑ k : Fin (n + 2),
          if hk : 0 < k.val then
            c k * m.lam (a + (k.val - 1)) * HuntingtonCAG.q m a (a + (k.val - 1)) t else 0) =
          ∑ k : Fin (n + 1), c k.succ * m.lam (a + k.val) * HuntingtonCAG.q m a (a + k.val) t := by
        rw [Fin.sum_univ_succ]
        simp only [Fin.val_zero, lt_self_iff_false, ↓reduceDIte, zero_add]
        refine Finset.sum_congr rfl fun k _ => ?_
        have hpos : 0 < k.succ.val := Nat.succ_pos k.val
        rw [dif_pos hpos]
        simp [Fin.succ]
      rw [h1, h2, ← Finset.sum_add_distrib]
      refine Finset.sum_congr rfl fun k _ => by dsimp only [cRed]; ring
    obtain ⟨L, hLlen, hLann⟩ := ih _ hred_span
    exact ⟨m.gamma (a + (n + 1)) :: L, by simp [hLlen], h', hderiv, hLann⟩

/-- Difference of two `QSpan` functions (from two models `m₁, m₂`) is annihilated by a list of
length `2 * (n + 1)`. -/
lemma annihilatedBy_qSpan_diff {m₁ m₂ : HuntingtonCAG.Model} {a n : ℕ}
    {h₁ h₂ : ℝ → ℝ} (hh₁ : IsQSpan m₁ a n h₁) (hh₂ : IsQSpan m₂ a n h₂) :
    ∃ L : List ℝ, L.length = 2 * (n + 1) ∧ AnnihilatedBy L (fun t => h₂ t - h₁ t) := by
  obtain ⟨L₂, hL₂_len, hL₂_ann⟩ := isQSpan_annihilatedBy m₂ a n h₂ hh₂
  have hcombine : ∀ (L : List ℝ) (f₂ f₁ : ℝ → ℝ),
      AnnihilatedBy L f₂ → IsQSpan m₁ a n f₁ →
      ∃ L' : List ℝ, L'.length = L.length + (n + 1) ∧ AnnihilatedBy L' (fun t => f₂ t - f₁ t) := by
    intro L
    induction L with
    | nil =>
      intro f₂ f₁ hf₂ hf₁
      obtain ⟨L₁, hL₁_len, hL₁_ann⟩ := isQSpan_annihilatedBy m₁ a n (fun t => -f₁ t) (isQSpan_neg hf₁)
      have heq : (fun t => f₂ t - f₁ t) = fun t => -f₁ t := by ext t; rw [hf₂ t, zero_sub]
      rw [heq]
      exact ⟨L₁, by simp [hL₁_len], hL₁_ann⟩
    | cons α L ih =>
      intro f₂ f₁ ⟨f₂', hf₂', hL⟩ hf₁
      obtain ⟨f₁', hf₁', hspan1⟩ := isQSpan_deriv_shift hf₁ α
      obtain ⟨L', hL'len, hL'ann⟩ := ih _ _ hL hspan1
      refine ⟨α :: L', by simp [hL'len]; omega, fun t => f₂' t - f₁' t,
        fun t => (hf₂' t).sub (hf₁' t), ?_⟩
      have heq : (fun t => (f₂' t - f₁' t) + α * (f₂ t - f₁ t)) =
          fun t => (f₂' t + α * f₂ t) - (f₁' t + α * f₁ t) := by ext t; ring
      rw [heq]
      exact hL'ann
  obtain ⟨L, hLlen, hLann⟩ := hcombine L₂ h₂ h₁ hL₂_ann hh₁
  exact ⟨L, by omega, hLann⟩

/-- Helper: sign-matching contradiction showing that if continuous `g` is annihilated by a list of
length `2 * d` and orthogonal to `{q_{a*, a*+i}(T - ·)}_{i < 2d}` on `[0, T]`, then `g ≡ 0` on `ℝ`. -/
lemma eq_zero_of_annihilated_and_ect_orthogonal (m : HuntingtonCAG.Model) (aStar d : ℕ)
    (_hd : 1 ≤ d) {T : ℝ} (hT : 0 < T) {g : ℝ → ℝ} (hg_cont : Continuous g)
    {L : List ℝ} (hL_len : L.length = 2 * d) (hL_ann : AnnihilatedBy L g)
    (horth : ∀ i : Fin (2 * d),
      ∫ s in (0 : ℝ)..T, g s * HuntingtonCAG.q m aStar (aStar + i.val) (T - s) = 0) :
    ∀ t : ℝ, g t = 0 := by
  -- Step 1: Show g vanishes identically on (0, T)
  have hzero_Ioo : ∀ t ∈ Set.Ioo (0 : ℝ) T, g t = 0 := by
    by_contra hne
    push Not at hne
    obtain ⟨t0, ht0_mem, ht0_ne⟩ := hne
    -- The zero set Z = {u ∈ (0, T) | g u = 0} has cardinality < 2 * d (hence finite!)
    let Z : Set ℝ := { u | u ∈ Set.Ioo (0 : ℝ) T ∧ g u = 0 }
    have hZ_fin_card : ∃ (Zfin : Finset ℝ), (∀ u, u ∈ Zfin ↔ u ∈ Z) ∧ Zfin.card < 2 * d := by
      have hZ_fin : Z.Finite := by
        by_contra hinf
        -- Any infinite set contains a Finset of size L.length = 2 * d
        obtain ⟨S, hS_sub, hS_card⟩ := (Set.Infinite.exists_subset_card_eq hinf L.length)
        let e : Fin L.length ≃o S := S.orderIsoOfFin hS_card
        have hstrict : StrictMono (fun j : Fin L.length => (e j : ℝ)) :=
          fun j₁ j₂ hlt => e.strictMono hlt
        have hall0 : ∀ j : Fin L.length, g (e j : ℝ) = 0 := fun j =>
          (hS_sub (e j).property).2
        exact ht0_ne (annihilatedBy_rolle_zero_bound L g hL_ann ⟨fun j => (e j : ℝ), hstrict, hall0⟩ t0)
      refine ⟨hZ_fin.toFinset, fun u => hZ_fin.mem_toFinset, ?_⟩
      by_contra hge
      push Not at hge
      rw [← hL_len] at hge
      obtain ⟨S, hS_sub, hS_card⟩ := Finset.exists_subset_card_eq hge
      let e : Fin L.length ≃o S := S.orderIsoOfFin hS_card
      have hstrict : StrictMono (fun j : Fin L.length => (e j : ℝ)) :=
        fun j₁ j₂ hlt => e.strictMono hlt
      have hall0 : ∀ j : Fin L.length, g (e j : ℝ) = 0 := fun j =>
        (hZ_fin.mem_toFinset.mp (hS_sub (e j).property)).2
      exact ht0_ne (annihilatedBy_rolle_zero_bound L g hL_ann ⟨fun j => (e j : ℝ), hstrict, hall0⟩ t0)
    obtain ⟨Zfin, hZfin_mem, hZfin_lt⟩ := hZ_fin_card
    let kZ : ℕ := Zfin.card
    let eZ : Fin kZ ≃o Zfin := Zfin.orderIsoOfFin rfl
    let z : Fin kZ → ℝ := fun j => (eZ j : ℝ)
    have hz_mono : StrictMono z := fun j₁ j₂ hlt => eZ.strictMono hlt
    have hz_in : ∀ j : Fin kZ, z j ∈ Set.Ioo (0 : ℝ) T ∧ g (z j) = 0 := fun j =>
      (hZfin_mem (z j)).mp (eZ j).property
    -- Endpoints array: e 0 = 0, e (j+1) = z j, e (kZ+1) = T
    let e : Fin (kZ + 2) → ℝ := fun j =>
      if h0 : j.val = 0 then 0
      else if hlast : j.val = kZ + 1 then T
      else z ⟨j.val - 1, by omega⟩
    have he_mono : StrictMono e := by
      intro j₁ j₂ hlt
      dsimp only [e]
      by_cases h10 : j₁.val = 0
      · rw [dif_pos h10]
        have h20 : j₂.val ≠ 0 := by omega
        rw [dif_neg h20]
        split_ifs
        · exact hT
        · exact (hz_in _).1.1
      · rw [dif_neg h10]
        have h1last : j₁.val ≠ kZ + 1 := by omega
        have h20 : j₂.val ≠ 0 := by omega
        rw [dif_neg h1last, dif_neg h20]
        split_ifs
        · exact (hz_in _).1.2
        · exact hz_mono (show (⟨j₁.val - 1, by omega⟩ : Fin kZ) < ⟨j₂.val - 1, by omega⟩ by
            change j₁.val - 1 < j₂.val - 1; omega)
    -- On each open interval (e j, e (j+1)), g never vanishes, so by IVT g has constant strict sign η j ∈ {1, -1}
    have hno_zero_int : ∀ (j : Fin (kZ + 1)) (u : ℝ), u ∈ Set.Ioo (e j.castSucc) (e j.succ) → g u ≠ 0 := by
      intro j u hu hgu0
      have hu_Ioo : u ∈ Set.Ioo (0 : ℝ) T := by
        have h0le : e 0 ≤ e j.castSucc := he_mono.monotone (Fin.zero_le _)
        have hleT : e j.succ ≤ e (Fin.last (kZ + 1)) := he_mono.monotone (Fin.le_last _)
        have he0 : e 0 = 0 := by simp [e]
        have heT : e (Fin.last (kZ + 1)) = T := by simp [e, Fin.last]
        exact ⟨lt_of_le_of_lt (he0 ▸ h0le) hu.1, lt_of_lt_of_le hu.2 (heT ▸ hleT)⟩
      have hu_in : u ∈ Zfin := (hZfin_mem u).mpr ⟨hu_Ioo, hgu0⟩
      let r : Fin kZ := eZ.symm ⟨u, hu_in⟩
      have hzr : z r = u := by dsimp [z]; simp [r]
      -- z r = e ⟨r.val + 1, _⟩ lies strictly between e j.castSucc and e j.succ, impossible!
      let rIdx : Fin (kZ + 2) := ⟨r.val + 1, by omega⟩
      have her : e rIdx = u := by
        dsimp [e, rIdx]
        rw [if_neg (by omega), hzr]
      rw [← her] at hu
      have h1 : j.castSucc < rIdx := he_mono.lt_iff_lt.mp hu.1
      have h2 : rIdx < j.succ := he_mono.lt_iff_lt.mp hu.2
      change j.val < r.val + 1 at h1
      change r.val + 1 < j.val + 1 at h2
      omega
    let mid : Fin (kZ + 1) → ℝ := fun j => (e j.castSucc + e j.succ) / 2
    have hmid_mem : ∀ j : Fin (kZ + 1), mid j ∈ Set.Ioo (e j.castSucc) (e j.succ) := fun j => by
      have hlt : e j.castSucc < e j.succ := he_mono Fin.castSucc_lt_succ
      exact ⟨by dsimp [mid]; linarith, by dsimp [mid]; linarith⟩
    let η : Fin (kZ + 1) → ℝ := fun j => if 0 < g (mid j) then 1 else -1
    have hη_pm : ∀ j, η j = 1 ∨ η j = -1 := fun j => by dsimp [η]; split_ifs <;> simp
    have hη_pos : ∀ (j : Fin (kZ + 1)) (u : ℝ),
        u ∈ Set.Ioo (e j.castSucc) (e j.succ) → 0 < η j * g u := by
      intro j u hu
      have hgm_ne : g (mid j) ≠ 0 := hno_zero_int j (mid j) (hmid_mem j)
      have hgu_ne : g u ≠ 0 := hno_zero_int j u hu
      -- Show g u and g (mid j) have the same sign by IVT on [min u (mid j), max u (mid j)]
      have hsame : 0 < g (mid j) * g u := by
        by_contra hle
        push Not at hle
        have hneg : g (mid j) * g u < 0 := lt_of_le_of_ne hle (mul_ne_zero hgm_ne hgu_ne)
        have hm := hmid_mem j
        rcases le_total u (mid j) with hle' | hge'
        · rcases lt_or_gt_of_ne hgu_ne with hu_neg | hu_pos
          · have hm_pos : 0 < g (mid j) := by nlinarith
            obtain ⟨c, hc, hgc⟩ := intermediate_value_Icc hle' hg_cont.continuousOn ⟨hu_neg.le, hm_pos.le⟩
            exact hno_zero_int j c ⟨lt_of_lt_of_le hu.1 hc.1, lt_of_le_of_lt hc.2 hm.2⟩ hgc
          · have hm_neg : g (mid j) < 0 := by nlinarith
            obtain ⟨c, hc, hgc⟩ := intermediate_value_Icc' hle' hg_cont.continuousOn ⟨hm_neg.le, hu_pos.le⟩
            exact hno_zero_int j c ⟨lt_of_lt_of_le hu.1 hc.1, lt_of_le_of_lt hc.2 hm.2⟩ hgc
        · rcases lt_or_gt_of_ne hgm_ne with hm_neg | hm_pos
          · have hu_pos : 0 < g u := by nlinarith
            obtain ⟨c, hc, hgc⟩ := intermediate_value_Icc hge' hg_cont.continuousOn ⟨hm_neg.le, hu_pos.le⟩
            exact hno_zero_int j c ⟨lt_of_lt_of_le hm.1 hc.1, lt_of_le_of_lt hc.2 hu.2⟩ hgc
          · have hu_neg : g u < 0 := by nlinarith
            obtain ⟨c, hc, hgc⟩ := intermediate_value_Icc' hge' hg_cont.continuousOn ⟨hu_neg.le, hm_pos.le⟩
            exact hno_zero_int j c ⟨lt_of_lt_of_le hm.1 hc.1, lt_of_le_of_lt hc.2 hu.2⟩ hgc
      dsimp only [η]
      split_ifs with hpos
      · rw [one_mul]; exact (mul_pos_iff_of_pos_left hpos).mp hsame
      · have hneg : g (mid j) < 0 := lt_of_le_of_ne (not_lt.mp hpos) hgm_ne
        have hu_neg : g u < 0 := by nlinarith
        linarith
    -- Extract the sign-change subset S_idx ⊆ Fin kZ where η j.castSucc ≠ η j.succ
    let S_idx : Finset (Fin kZ) := Finset.univ.filter fun j : Fin kZ => η j.castSucc ≠ η j.succ
    let p : ℕ := S_idx.card
    have hp_le : p ≤ kZ := by
      calc p ≤ (Finset.univ : Finset (Fin kZ)).card := Finset.card_filter_le _ _
        _ = kZ := Fintype.card_fin kZ
    have hp_lt : p < 2 * d := lt_of_le_of_lt hp_le hZfin_lt
    let eS : Fin p ≃o S_idx := S_idx.orderIsoOfFin rfl
    let s : Fin p → ℝ := fun r => z (eS r).val
    have hs_mono : StrictMono s := fun r₁ r₂ hlt => hz_mono (eS.strictMono hlt)
    have hs_pos : ∀ r, 0 < s r := fun r => (hz_in _).1.1
    have hs_lt : ∀ r, s r < T := fun r => (hz_in _).1.2
    -- Apply Lemma 5(1c) to build the exact sign-matching Chebyshev combination ψ!
    obtain ⟨c, ε0, hε0_pm, hψ_sign⟩ :=
      lemma5_1_ect_sign_matching m aStar p hT s hs_pos hs_lt hs_mono
    let ψ : ℝ → ℝ := fun u =>
      ∑ i : Fin (p + 1), c i * HuntingtonCAG.q m aStar (aStar + i.val) (T - u)
    -- Sign parity lemma: η j = η 0 * (-1) ^ #{i : Fin kZ | i.val < j.val ∧ i ∈ S_idx}
    have hη_parity : ∀ j : Fin (kZ + 1),
        η j = η 0 * (-1 : ℝ) ^ (Finset.univ.filter (fun i : Fin kZ => i.val < j.val ∧ i ∈ S_idx)).card := by
      intro j
      obtain ⟨jv, hjv⟩ := j
      induction jv with
      | zero =>
        have hempty : Finset.univ.filter (fun i : Fin kZ => i.val < 0 ∧ i ∈ S_idx) = ∅ := by
          ext i; simp
        rw [hempty, Finset.card_empty, pow_zero, mul_one]; rfl
      | succ jv ih =>
        let jPrev : Fin (kZ + 1) := ⟨jv, by omega⟩
        let jCur : Fin (kZ + 1) := ⟨jv + 1, hjv⟩
        let idx : Fin kZ := ⟨jv, by omega⟩
        have hprev_eq := ih (by omega)
        have hstep_set : Finset.univ.filter (fun i : Fin kZ => i.val < jv + 1 ∧ i ∈ S_idx) =
            (if idx ∈ S_idx then insert idx else id)
              (Finset.univ.filter (fun i : Fin kZ => i.val < jv ∧ i ∈ S_idx)) := by
          split_ifs with hmem
          · ext i; simp only [Finset.mem_filter, Finset.mem_univ, true_and, Finset.mem_insert]
            constructor
            · rintro ⟨hlt, hi⟩
              rcases Nat.lt_succ_iff_lt_or_eq.mp hlt with hlt' | heq
              · exact Or.inr ⟨hlt', hi⟩
              · exact Or.inl (Fin.ext heq)
            · rintro (rfl | ⟨hlt', hi⟩)
              · exact ⟨Nat.lt_succ_self _, hmem⟩
              · exact ⟨Nat.lt_succ_of_lt hlt', hi⟩
          · ext i; simp only [id, Finset.mem_filter, Finset.mem_univ, true_and]
            constructor
            · rintro ⟨hlt, hi⟩
              rcases Nat.lt_succ_iff_lt_or_eq.mp hlt with hlt' | heq
              · exact ⟨hlt', hi⟩
              · exact absurd (show idx ∈ S_idx by rw [show idx = i from Fin.ext heq.symm]; exact hi) hmem
            · rintro ⟨hlt', hi⟩
              exact ⟨Nat.lt_succ_of_lt hlt', hi⟩
        have hnot_in : idx ∉ Finset.univ.filter (fun i : Fin kZ => i.val < jv ∧ i ∈ S_idx) := by
          simp [idx]
        have hjPrev_eq : idx.castSucc = jPrev := rfl
        have hjCur_eq : idx.succ = jCur := Fin.ext (by simp [idx, jCur])
        by_cases hmem : idx ∈ S_idx
        · rw [hstep_set, if_pos hmem, Finset.card_insert_of_notMem hnot_in, pow_succ]
          have hne_η : η jPrev ≠ η jCur := by
            have := (Finset.mem_filter.mp hmem).2
            rwa [hjPrev_eq, hjCur_eq] at this
          have hflip : η jCur = -η jPrev := by
            rcases hη_pm jPrev with h1 | h1 <;> rcases hη_pm jCur with h2 | h2
            · exact absurd (by rw [h1, h2]) hne_η
            · rw [h1, h2]
            · rw [h1, h2]; ring
            · exact absurd (by rw [h1, h2]) hne_η
          rw [hflip, hprev_eq]; ring
        · rw [hstep_set, if_neg hmem]
          simp only [id]
          have heq_η : η jPrev = η jCur := by
            by_contra hne_η
            apply hmem
            refine Finset.mem_filter.mpr ⟨Finset.mem_univ _, ?_⟩
            rwa [hjPrev_eq, hjCur_eq]
          rw [← heq_η]; exact hprev_eq
    -- Relate rank_s(u) to #{i : Fin kZ | i.val < j.val ∧ i ∈ S_idx} for u ∈ (e j, e (j+1))!
    have hrank_eq : ∀ (j : Fin (kZ + 1)) (u : ℝ), u ∈ Set.Ioo (e j.castSucc) (e j.succ) →
        (Finset.univ.filter fun r : Fin p => s r < u).card =
          (Finset.univ.filter fun i : Fin kZ => i.val < j.val ∧ i ∈ S_idx).card := by
      intro j u hu
      refine Finset.card_bij (fun r _ => (eS r).val) ?_ ?_ ?_
      · intro r hr
        have hsr : z (eS r).val < u := (Finset.mem_filter.mp hr).2
        refine Finset.mem_filter.mpr ⟨Finset.mem_univ _, ?_, (eS r).property⟩
        -- z (eS r) = e ⟨(eS r).val + 1, _⟩ < u < e j.succ => (eS r).val + 1 < j.val + 1
        let idx : Fin (kZ + 2) := ⟨(eS r).val.val + 1, by omega⟩
        have heidx : e idx = z (eS r).val := by
          dsimp [e, idx]
          rw [if_neg (by omega)]
        have hlt_e : e idx < e j.succ := by rw [heidx]; exact lt_trans hsr hu.2
        have hlt_idx : idx < j.succ := he_mono.lt_iff_lt.mp hlt_e
        change (eS r).val.val + 1 < j.val + 1 at hlt_idx
        omega
      · intro r₁ _ r₂ _ h; exact eS.injective (Subtype.ext h)
      · intro i hi
        rcases (Finset.mem_filter.mp hi).2 with ⟨hilt, himem⟩
        refine ⟨eS.symm ⟨i, himem⟩, Finset.mem_filter.mpr ⟨Finset.mem_univ _, ?_⟩, by simp⟩
        dsimp [s]; simp only [OrderIso.apply_symm_apply]
        -- i.val < j.val => i.val + 1 ≤ j.val => z i = e ⟨i.val + 1, _⟩ ≤ e j.castSucc < u!
        let idx : Fin (kZ + 2) := ⟨i.val + 1, by omega⟩
        have heidx : e idx = z i := by
          dsimp [e, idx]
          rw [if_neg (by omega)]
        have hle_idx : idx ≤ j.castSucc := by change i.val + 1 ≤ j.val; omega
        exact lt_of_le_of_lt (heidx ▸ he_mono.monotone hle_idx) hu.1
    -- Every u ∈ (0, T) \ Z lies in some unique (e j.castSucc, e j.succ)
    have hcover : ∀ u ∈ Set.Ioo (0 : ℝ) T, g u ≠ 0 →
        ∃ j : Fin (kZ + 1), u ∈ Set.Ioo (e j.castSucc) (e j.succ) := by
      intro u hu hgu
      let k := (Finset.univ.filter fun i : Fin kZ => z i < u).card
      have hk_le : k ≤ kZ := by
        calc k ≤ (Finset.univ : Finset (Fin kZ)).card := Finset.card_filter_le _ _
          _ = kZ := Fintype.card_fin kZ
      have hu_ne_z : ∀ i : Fin kZ, u ≠ z i := fun i heq => hgu (heq ▸ (hz_in i).2)
      -- Downward-closed filter equality as in lemma5_1_ect_sign_matching
      have hlt_iff : ∀ i : Fin kZ, z i < u ↔ i.val < k := by
        have hcard_rhs : (Finset.univ.filter (fun i : Fin kZ => i.val < k)).card = k := by
          have hbij : (Finset.univ.filter (fun i : Fin kZ => i.val < k)).card =
              (Finset.range k).card :=
            Finset.card_bij (fun i _ => i.val)
              (fun i hi => Finset.mem_range.mpr (Finset.mem_filter.mp hi).2)
              (fun i₁ _ i₂ _ h => Fin.ext h)
              (fun n hn => ⟨⟨n, lt_of_lt_of_le (Finset.mem_range.mp hn) hk_le⟩,
                Finset.mem_filter.mpr ⟨Finset.mem_univ _, Finset.mem_range.mp hn⟩, rfl⟩)
          rw [hbij, Finset.card_range]
        have hfilt_eq : Finset.univ.filter (fun i : Fin kZ => z i < u) =
            Finset.univ.filter (fun i : Fin kZ => i.val < k) := by
          by_contra hneq
          have hns1 : ¬ (Finset.univ.filter (fun i : Fin kZ => z i < u) ⊆
              Finset.univ.filter (fun i : Fin kZ => i.val < k)) := fun hsub =>
            hneq (Finset.eq_of_subset_of_card_le hsub (by rw [hcard_rhs]))
          obtain ⟨i₁, hi₁_in, hi₁_not⟩ := Finset.not_subset.mp hns1
          have hns2 : ¬ (Finset.univ.filter (fun i : Fin kZ => i.val < k) ⊆
              Finset.univ.filter (fun i : Fin kZ => z i < u)) := fun hsub =>
            hneq (Finset.eq_of_subset_of_card_le hsub (by rw [hcard_rhs])).symm
          obtain ⟨i₂, hi₂_in, hi₂_not⟩ := Finset.not_subset.mp hns2
          have h1 : z i₁ < u := (Finset.mem_filter.mp hi₁_in).2
          have h1' : k ≤ i₁.val := not_lt.mp fun h => hi₁_not (Finset.mem_filter.mpr ⟨Finset.mem_univ _, h⟩)
          have h2' : i₂.val < k := (Finset.mem_filter.mp hi₂_in).2
          have h2 : ¬ (z i₂ < u) := fun h => hi₂_not (Finset.mem_filter.mpr ⟨Finset.mem_univ _, h⟩)
          exact h2 (lt_trans (hz_mono (Fin.lt_def.mpr (lt_of_lt_of_le h2' h1'))) h1)
        intro i
        have := Finset.ext_iff.mp hfilt_eq i
        simpa only [Finset.mem_filter, Finset.mem_univ, true_and] using this
      refine ⟨⟨k, Nat.lt_succ_of_le hk_le⟩, ?_, ?_⟩
      · dsimp [e]
        by_cases hk0 : k = 0
        · rw [dif_pos hk0]; exact hu.1
        · rw [dif_neg hk0, dif_neg (by omega)]
          exact (hlt_iff ⟨k - 1, by omega⟩).mpr (by dsimp; omega)
      · dsimp [e]
        split_ifs with hklast
        · exact hu.2
        · have hnotlt : ¬ (z ⟨k, by omega⟩ < u) := fun h => by
            have := (hlt_iff ⟨k, by omega⟩).mp h; simp at this
          exact lt_of_le_of_ne (not_lt.mp hnotlt) (hu_ne_z ⟨k, by omega⟩)
    -- Therefore (ε0 * η 0 * ψ u) * g u ≥ 0 on all of [0, T], and > 0 at t0!
    let prodFn : ℝ → ℝ := fun u => (ε0 * η 0 * ψ u) * g u
    have hψ_cont : Continuous ψ :=
      continuous_finsetSum _ fun i _ =>
        continuous_const.mul ((HuntingtonCAG.q_continuous m aStar (aStar + i.val)).comp
          (continuous_const.sub continuous_id))
    have hprod_cont : Continuous prodFn :=
      (continuous_const.mul hψ_cont).mul hg_cont
    have hprod_pos_of_ne : ∀ u ∈ Set.Ioo (0 : ℝ) T, g u ≠ 0 → 0 < prodFn u := by
      intro u hu hgu
      obtain ⟨j, hj⟩ := hcover u hu hgu
      have hu_ne_s : ∀ r : Fin p, u ≠ s r := fun r heq => hgu (heq ▸ (hz_in _).2)
      have h1 := hψ_sign u hu hu_ne_s
      have h2 := hη_pos j u hj
      rw [hrank_eq j u hj] at h1
      rw [hη_parity j] at h2
      have hsq : ((-1 : ℝ) ^ (Finset.univ.filter fun i : Fin kZ => i.val < j.val ∧ i ∈ S_idx).card) ^ 2 = 1 := by
        rw [← pow_mul, mul_comm, pow_mul]; norm_num
      have hmul_pos : 0 < (ε0 * (-1 : ℝ) ^ (Finset.univ.filter fun i : Fin kZ => i.val < j.val ∧ i ∈ S_idx).card * ψ u) *
          (η 0 * (-1 : ℝ) ^ (Finset.univ.filter fun i : Fin kZ => i.val < j.val ∧ i ∈ S_idx).card * g u) :=
        mul_pos h1 h2
      have hident : (ε0 * (-1 : ℝ) ^ (Finset.univ.filter fun i : Fin kZ => i.val < j.val ∧ i ∈ S_idx).card * ψ u) *
          (η 0 * (-1 : ℝ) ^ (Finset.univ.filter fun i : Fin kZ => i.val < j.val ∧ i ∈ S_idx).card * g u) =
          ((-1 : ℝ) ^ (Finset.univ.filter fun i : Fin kZ => i.val < j.val ∧ i ∈ S_idx).card) ^ 2 * prodFn u := by
        dsimp [prodFn]; ring
      rw [hident, hsq, one_mul] at hmul_pos
      exact hmul_pos
    have hprod_nn : ∀ u ∈ Set.Ioc (0 : ℝ) T, 0 ≤ prodFn u := by
      intro u hu
      rcases eq_or_lt_of_le hu.2 with hu_eq | huT
      · rw [hu_eq]
        -- By continuity from the left, prodFn T ≥ 0 since prodFn ≥ 0 on (0, T)!
        have hle_lim : Tendsto prodFn (𝓝[<] T) (𝓝 (prodFn T)) :=
          hprod_cont.continuousAt.tendsto.mono_left nhdsWithin_le_nhds
        refine ge_of_tendsto hle_lim ?_
        filter_upwards [Ioo_mem_nhdsLT hT] with x hx
        by_cases hgx : g x = 0
        · simp [prodFn, hgx]
        · exact (hprod_pos_of_ne x hx hgx).le
      · by_cases hgu : g u = 0
        · simp [prodFn, hgu]
        · exact (hprod_pos_of_ne u ⟨hu.1, huT⟩ hgu).le
    have hint_pos : 0 < ∫ u in (0 : ℝ)..T, prodFn u :=
      intervalIntegral.integral_pos hT hprod_cont.continuousOn hprod_nn
        ⟨t0, ⟨ht0_mem.1.le, ht0_mem.2.le⟩, hprod_pos_of_ne t0 ht0_mem ht0_ne⟩
    -- Yet ∫_0^T prodFn u du = 0 by orthogonality!
    have hint_zero : ∫ u in (0 : ℝ)..T, prodFn u = 0 := by
      have hrew : prodFn = fun u =>
          ∑ i : Fin (p + 1), (ε0 * η 0 * c i) *
            (g u * HuntingtonCAG.q m aStar (aStar + i.val) (T - u)) := by
        ext u; dsimp [prodFn, ψ]
        rw [Finset.mul_sum, Finset.sum_mul]
        refine Finset.sum_congr rfl fun i _ => by ring
      rw [hrew, intervalIntegral.integral_finsetSum]
      · refine Finset.sum_eq_zero fun i _ => ?_
        rw [intervalIntegral.integral_const_mul]
        have hi_lt : i.val < 2 * d := lt_of_lt_of_le i.isLt (Nat.succ_le_of_lt hp_lt)
        rw [horth ⟨i.val, hi_lt⟩, mul_zero]
      · intro i _
        exact (continuous_const.mul (hg_cont.mul ((HuntingtonCAG.q_continuous m aStar (aStar + i.val)).comp
          (continuous_const.sub continuous_id)))).intervalIntegrable 0 T
    linarith
  -- Step 2: Lift g = 0 on (0, T) to ALL of ℝ using L.length = 2 * d distinct points in (0, T)
  let pts : Fin L.length → ℝ := fun j => ((j.val + 1 : ℕ) : ℝ) / ((L.length + 1 : ℕ) : ℝ) * T
  have hpts_mono : StrictMono pts := fun j₁ j₂ hlt => by
    dsimp [pts]
    exact mul_lt_mul_of_pos_right
      (div_lt_div_of_pos_right (Nat.cast_lt.mpr (Nat.succ_lt_succ hlt))
        (Nat.cast_pos.mpr (Nat.succ_pos _))) hT
  have hpts_zero : ∀ j : Fin L.length, g (pts j) = 0 := fun j => by
    refine hzero_Ioo (pts j) ⟨?_, ?_⟩
    · dsimp [pts]; positivity
    · dsimp [pts]
      have hlt : ((j.val + 1 : ℕ) : ℝ) < ((L.length + 1 : ℕ) : ℝ) :=
        Nat.cast_lt.mpr (Nat.succ_lt_succ j.isLt)
      have hdiv : ((j.val + 1 : ℕ) : ℝ) / ((L.length + 1 : ℕ) : ℝ) < 1 :=
        (div_lt_one (Nat.cast_pos.mpr (Nat.succ_pos _))).mpr hlt
      nlinarith
  exact annihilatedBy_rolle_zero_bound L g hL_ann ⟨pts, hpts_mono, hpts_zero⟩

/-- Exact Laplace transform limit of `q m a (a + n)` for ANY `n : ℕ` and ANY `z > 0`
(uniformly valid for arbitrary confluent exit rates `γ_i = γ_j`, proved via 1D FTC and `0 ≤ q ≤ 1`). -/
theorem laplace_q_tendsto (m : HuntingtonCAG.Model) (a : ℕ) :
    ∀ (n : ℕ) {z : ℝ}, 0 < z →
      Tendsto (fun R : ℝ => ∫ t in (0 : ℝ)..R, Real.exp (-z * t) * HuntingtonCAG.q m a (a + n) t)
        atTop
        (𝓝 ((∏ j ∈ Finset.Ico a (a + n), m.lam j) /
          ∏ j ∈ Finset.range (n + 1), (z + m.gamma (a + j)))) := by
  intro n
  induction n with
  | zero =>
    intro z hz
    have hzg : 0 < z + m.gamma a := add_pos hz (m.gamma_pos a)
    have hlim_exp : Tendsto (fun R : ℝ => Real.exp (-(z + m.gamma a) * R)) atTop (𝓝 0) :=
      Real.tendsto_exp_atBot.comp (Tendsto.const_mul_atTop_of_neg (neg_lt_zero.mpr hzg) tendsto_id)
    have hlim : Tendsto (fun R : ℝ => (1 - Real.exp (-(z + m.gamma a) * R)) / (z + m.gamma a))
        atTop (𝓝 ((1 - 0) / (z + m.gamma a))) :=
      (tendsto_const_nhds.sub hlim_exp).div_const (z + m.gamma a)
    simp only [sub_zero, Finset.Ico_self, Finset.prod_empty, Nat.zero_add,
      Finset.prod_range_one, add_zero] at hlim ⊢
    refine hlim.congr fun R => ?_
    have hfn : (fun t => Real.exp (-z * t) * HuntingtonCAG.q m a a t) =
        fun t => Real.exp (-(z + m.gamma a) * t) := by
      ext t; rw [HuntingtonCAG.q_self]; unfold HuntingtonCAG.expKernel
      rw [← Real.exp_add]; congr 1; ring
    rw [hfn]
    have hftc := intervalIntegral.integral_eq_sub_of_hasDerivAt
      (f := fun t => -Real.exp (-(z + m.gamma a) * t) / (z + m.gamma a))
      (f' := fun t => Real.exp (-(z + m.gamma a) * t))
      (fun x _ => by
        have hlin : HasDerivAt (fun t : ℝ => -(z + m.gamma a) * t) (-(z + m.gamma a)) x := by
          simpa using (hasDerivAt_id x).const_mul (-(z + m.gamma a))
        refine (hlin.exp.neg.div_const (z + m.gamma a)).congr_deriv ?_
        field_simp [hzg.ne'])
      ((Real.continuous_exp.comp (continuous_const.mul continuous_id)).intervalIntegrable 0 R)
    rw [hftc]; simp only [mul_zero, Real.exp_zero]; ring
  | succ n ih =>
    intro z hz
    have hzg : 0 < z + m.gamma (a + n + 1) := add_pos hz (m.gamma_pos (a + n + 1))
    -- Bound 0 ≤ q m a (a + n + 1) R ≤ 1 for R ≥ 0 using sum_q_range_le_one
    have hq_le_one : ∀ R ≥ 0, HuntingtonCAG.q m a (a + (n + 1)) R ≤ 1 := fun R hR => by
      have hsum := HuntingtonCAG.sum_q_range_le_one m a hR (n + 1)
      have hsingle : HuntingtonCAG.q m a (a + (n + 1)) R ≤
          ∑ j ∈ Finset.range (n + 1 + 1), HuntingtonCAG.q m a (a + j) R :=
        Finset.single_le_sum (fun j _ => HuntingtonCAG.q_nonneg m a (a + j) hR)
          (Finset.mem_range.mpr (Nat.lt_succ_self _))
      exact le_trans hsingle hsum
    have hbd_lim : Tendsto (fun R : ℝ => Real.exp (-z * R) * HuntingtonCAG.q m a (a + (n + 1)) R)
        atTop (𝓝 0) := by
      have hexp0 : Tendsto (fun R : ℝ => Real.exp (-z * R)) atTop (𝓝 0) :=
        Real.tendsto_exp_atBot.comp (Tendsto.const_mul_atTop_of_neg (neg_lt_zero.mpr hz) tendsto_id)
      refine tendsto_of_tendsto_of_tendsto_of_le_of_le' tendsto_const_nhds hexp0 ?_ ?_
      · filter_upwards [eventually_ge_atTop (0 : ℝ)] with R hR
        exact mul_nonneg (Real.exp_pos _).le (HuntingtonCAG.q_nonneg m a (a + (n + 1)) hR)
      · filter_upwards [eventually_ge_atTop (0 : ℝ)] with R hR
        calc Real.exp (-z * R) * HuntingtonCAG.q m a (a + (n + 1)) R
            ≤ Real.exp (-z * R) * 1 := mul_le_mul_of_nonneg_left (hq_le_one R hR) (Real.exp_pos _).le
          _ = Real.exp (-z * R) := mul_one _
    -- Exact FTC relation: (z + γ_{a+n+1}) ∫_0^R e^{-zt} q_{a+n+1} = λ_{a+n} ∫_0^R e^{-zt} q_{a+n} - e^{-zR} q_{a+n+1}(R)
    have hftc_rel : ∀ R : ℝ,
        ∫ t in (0 : ℝ)..R, Real.exp (-z * t) * HuntingtonCAG.q m a (a + (n + 1)) t =
          (m.lam (a + n) * (∫ t in (0 : ℝ)..R, Real.exp (-z * t) * HuntingtonCAG.q m a (a + n) t) -
            Real.exp (-z * R) * HuntingtonCAG.q m a (a + (n + 1)) R) / (z + m.gamma (a + n + 1)) := by
      intro R
      have hidx : a + (n + 1) = (a + n) + 1 := by omega
      have hd : ∀ x ∈ Set.uIcc (0 : ℝ) R,
          HasDerivAt (fun t => Real.exp (-z * t) * HuntingtonCAG.q m a (a + (n + 1)) t)
            (m.lam (a + n) * (Real.exp (-z * x) * HuntingtonCAG.q m a (a + n) x) -
              (z + m.gamma (a + n + 1)) * (Real.exp (-z * x) * HuntingtonCAG.q m a (a + (n + 1)) x)) x := by
        intro x _
        have hexp : HasDerivAt (fun t => Real.exp (-z * t)) (-z * Real.exp (-z * x)) x := by
          have hlin : HasDerivAt (fun t : ℝ => -z * t) (-z) x := by
            simpa using (hasDerivAt_id x).const_mul (-z)
          exact hlin.exp.congr_deriv (by ring)
        have hq_d : HasDerivAt (HuntingtonCAG.q m a (a + (n + 1)))
            (m.lam (a + n) * HuntingtonCAG.q m a (a + n) x -
              m.gamma (a + n + 1) * HuntingtonCAG.q m a (a + (n + 1)) x) x := by
          rw [hidx]; exact HuntingtonCAG.hasDerivAt_q_succ m (by omega) x
        exact (hexp.mul hq_d).congr_deriv (by ring)
      have hc1 : Continuous (fun x => m.lam (a + n) * (Real.exp (-z * x) * HuntingtonCAG.q m a (a + n) x)) :=
        continuous_const.mul ((Real.continuous_exp.comp (continuous_const.mul continuous_id)).mul
          (HuntingtonCAG.q_continuous m a (a + n)))
      have hc2 : Continuous (fun x => (z + m.gamma (a + n + 1)) *
          (Real.exp (-z * x) * HuntingtonCAG.q m a (a + (n + 1)) x)) :=
        continuous_const.mul ((Real.continuous_exp.comp (continuous_const.mul continuous_id)).mul
          (HuntingtonCAG.q_continuous m a (a + (n + 1))))
      have hftc := intervalIntegral.integral_eq_sub_of_hasDerivAt hd ((hc1.sub hc2).intervalIntegrable 0 R)
      rw [HuntingtonCAG.q_zero_ne m (by omega), mul_zero, sub_zero,
          intervalIntegral.integral_sub (hc1.intervalIntegrable 0 R) (hc2.intervalIntegrable 0 R),
          intervalIntegral.integral_const_mul, intervalIntegral.integral_const_mul] at hftc
      rw [eq_div_iff hzg.ne']
      linarith
    have hcomb := (((ih hz).const_mul (m.lam (a + n))).sub hbd_lim).div_const (z + m.gamma (a + n + 1))
    have hlim_eq : (m.lam (a + n) * ((∏ j ∈ Finset.Ico a (a + n), m.lam j) /
        ∏ j ∈ Finset.range (n + 1), (z + m.gamma (a + j))) - 0) / (z + m.gamma (a + n + 1)) =
        (∏ j ∈ Finset.Ico a (a + (n + 1)), m.lam j) /
          ∏ j ∈ Finset.range (n + 1 + 1), (z + m.gamma (a + j)) := by
      have hnum : ∏ j ∈ Finset.Ico a (a + (n + 1)), m.lam j =
          m.lam (a + n) * ∏ j ∈ Finset.Ico a (a + n), m.lam j := by
        have hidx : a + (n + 1) = (a + n) + 1 := by omega
        rw [hidx, Finset.prod_Ico_succ_top (by omega)]; ring
      have hden : ∏ j ∈ Finset.range (n + 1 + 1), (z + m.gamma (a + j)) =
          (∏ j ∈ Finset.range (n + 1), (z + m.gamma (a + j))) * (z + m.gamma (a + n + 1)) := by
        rw [Finset.prod_range_succ, Nat.add_assoc]
      rw [hnum, hden, sub_zero, ← mul_div_assoc, div_div]
    rw [hlim_eq] at hcomb
    exact hcomb.congr fun R => (hftc_rel R).symm

/-- **Lemma 5(2) (Full General-`d` Gap-`d` Backward Recovery for ALL `d ≥ 1` and ALL `a : ℕ`)**:
Suppose models `m₁, m₂` agree on all repeat lengths `k ≥ a + d` and match the `2d` single-snapshot
values `{q_{a, a+d+i}(T)}_{i : Fin (2 * d)}` at age `T > 0`. Then:
1. Their entire first-passage densities match identically on ALL of `ℝ`:
   `∀ t, m₁.lam (a + d - 1) * q m₁ a (a + d - 1) t = m₂.lam (a + d - 1) * q m₂ a (a + d - 1) t`,
2. The expansion-rate product across the gap is uniquely determined:
   `∏ j ∈ Finset.Ico a (a + d), m₁.lam j = ∏ j ∈ Finset.Ico a (a + d), m₂.lam j`, and
3. The exact unordered exit-rate multiset across the gap is uniquely determined (even with
   arbitrary confluent multiplicities `γ_i = γ_j`):
   `(Finset.Ico a (a + d)).val.map m₁.gamma = (Finset.Ico a (a + d)).val.map m₂.gamma`! -/
theorem lemma5_2_general_gap_d_recovery {m₁ m₂ : HuntingtonCAG.Model} {a d : ℕ} (hd : 1 ≤ d)
    {T : ℝ} (hT : 0 < T)
    (htail : ∀ k, a + d ≤ k → m₁.lam k = m₂.lam k ∧ m₁.mu k = m₂.mu k)
    (hmatch : ∀ i : Fin (2 * d),
      HuntingtonCAG.q m₁ a (a + d + i.val) T = HuntingtonCAG.q m₂ a (a + d + i.val) T) :
    (∀ t : ℝ, m₁.lam (a + d - 1) * HuntingtonCAG.q m₁ a (a + d - 1) t =
      m₂.lam (a + d - 1) * HuntingtonCAG.q m₂ a (a + d - 1) t) ∧
    (∏ j ∈ Finset.Ico a (a + d), m₁.lam j = ∏ j ∈ Finset.Ico a (a + d), m₂.lam j) ∧
    ((Finset.Ico a (a + d)).val.map m₁.gamma = (Finset.Ico a (a + d)).val.map m₂.gamma) := by
  let f₁ : ℝ → ℝ := fun s => m₁.lam (a + d - 1) * HuntingtonCAG.q m₁ a (a + d - 1) s
  let f₂ : ℝ → ℝ := fun s => m₂.lam (a + d - 1) * HuntingtonCAG.q m₂ a (a + d - 1) s
  let g : ℝ → ℝ := fun s => f₂ s - f₁ s
  have htail_q : ∀ i : ℕ, HuntingtonCAG.q m₁ (a + d) (a + d + i) =
      HuntingtonCAG.q m₂ (a + d) (a + d + i) := by
    intro i; ext t
    exact HuntingtonCAG.q_congr_rates
      (fun j hj _ => (htail j hj).1)
      (fun j hj _ => by
        have h := htail j hj
        unfold HuntingtonCAG.Model.gamma; linarith) t
  -- Orthogonality of g = f₂ - f₁ against {q_{a+d, a+d+i}(T - ·)}_{i < 2d}
  have horth : ∀ i : Fin (2 * d),
      ∫ s in (0 : ℝ)..T, g s * HuntingtonCAG.q m₁ (a + d) (a + d + i.val) (T - s) = 0 := by
    intro i
    have h1 := chapman_kolmogorov_gap_d m₁ a hd i.val T
    have h2 := chapman_kolmogorov_gap_d m₂ a hd i.val T
    rw [← htail_q i.val] at h2
    have heq_conv : HuntingtonCAG.conv f₁ (HuntingtonCAG.q m₁ (a + d) (a + d + i.val)) T =
        HuntingtonCAG.conv f₂ (HuntingtonCAG.q m₁ (a + d) (a + d + i.val)) T := by
      rw [← h1, ← h2, hmatch i]
    have hsub : (fun s => g s * HuntingtonCAG.q m₁ (a + d) (a + d + i.val) (T - s)) =
        fun s => f₂ s * HuntingtonCAG.q m₁ (a + d) (a + d + i.val) (T - s) -
          f₁ s * HuntingtonCAG.q m₁ (a + d) (a + d + i.val) (T - s) := by
      ext s; dsimp [g]; ring
    have hc1 : Continuous (fun s => f₁ s * HuntingtonCAG.q m₁ (a + d) (a + d + i.val) (T - s)) :=
      (continuous_const.mul (HuntingtonCAG.q_continuous m₁ a (a + d - 1))).mul
        ((HuntingtonCAG.q_continuous m₁ (a + d) (a + d + i.val)).comp (continuous_const.sub continuous_id))
    have hc2 : Continuous (fun s => f₂ s * HuntingtonCAG.q m₁ (a + d) (a + d + i.val) (T - s)) :=
      (continuous_const.mul (HuntingtonCAG.q_continuous m₂ a (a + d - 1))).mul
        ((HuntingtonCAG.q_continuous m₁ (a + d) (a + d + i.val)).comp (continuous_const.sub continuous_id))
    rw [hsub, intervalIntegral.integral_sub (hc2.intervalIntegrable 0 T) (hc1.intervalIntegrable 0 T)]
    unfold HuntingtonCAG.conv at heq_conv
    linarith
  -- Both f₁, f₂ lie in QSpan of order d - 1, so g = f₂ - f₁ is annihilated by length 2*d
  have hspan1 : IsQSpan m₁ a (d - 1) f₁ := by
    refine ⟨fun k => if k = Fin.last (d - 1) then m₁.lam (a + d - 1) else 0, fun t => ?_⟩
    rw [Finset.sum_eq_single (Fin.last (d - 1))]
    · simp only [↓reduceIte, Fin.val_last, f₁]; congr 2; omega
    · intro k _ hne; simp [hne]
    · intro hmem; exact absurd (Finset.mem_univ _) hmem
  have hspan2 : IsQSpan m₂ a (d - 1) f₂ := by
    refine ⟨fun k => if k = Fin.last (d - 1) then m₂.lam (a + d - 1) else 0, fun t => ?_⟩
    rw [Finset.sum_eq_single (Fin.last (d - 1))]
    · simp only [↓reduceIte, Fin.val_last, f₂]; congr 2; omega
    · intro k _ hne; simp [hne]
    · intro hmem; exact absurd (Finset.mem_univ _) hmem
  obtain ⟨L, hLlen, hLann⟩ := annihilatedBy_qSpan_diff hspan1 hspan2
  have hLlen' : L.length = 2 * d := by omega
  have hg_cont : Continuous g :=
    (continuous_const.mul (HuntingtonCAG.q_continuous m₂ a (a + d - 1))).sub
      (continuous_const.mul (HuntingtonCAG.q_continuous m₁ a (a + d - 1)))
  have hg_zero : ∀ t, g t = 0 :=
    eq_zero_of_annihilated_and_ect_orthogonal m₁ (a + d) d hd hT hg_cont hLlen' hLann horth
  have hf_eq : ∀ t, f₁ t = f₂ t := fun t => by have := hg_zero t; dsimp [g] at this; linarith
  -- Deduce Laplace transforms agree for ALL z > 0!
  let P₁ : ℝ := ∏ j ∈ Finset.Ico a (a + d), m₁.lam j
  let P₂ : ℝ := ∏ j ∈ Finset.Ico a (a + d), m₂.lam j
  have hP₁_pos : 0 < P₁ := Finset.prod_pos fun j _ => m₁.lam_pos j
  have hP₂_pos : 0 < P₂ := Finset.prod_pos fun j _ => m₂.lam_pos j
  have hlap_eq : ∀ z > 0,
      P₁ / (∏ j ∈ Finset.range d, (z + m₁.gamma (a + j))) =
      P₂ / (∏ j ∈ Finset.range d, (z + m₂.gamma (a + j))) := by
    intro z hz
    have hidx : a + (d - 1) = a + d - 1 := by omega
    have hsub1 : d - 1 + 1 = d := by omega
    have hlim1 := (laplace_q_tendsto m₁ a (d - 1) hz).const_mul (m₁.lam (a + d - 1))
    have hlim2 := (laplace_q_tendsto m₂ a (d - 1) hz).const_mul (m₂.lam (a + d - 1))
    have hfn_eq : (fun R => m₁.lam (a + d - 1) *
        ∫ t in (0 : ℝ)..R, Real.exp (-z * t) * HuntingtonCAG.q m₁ a (a + (d - 1)) t) =
        fun R => m₂.lam (a + d - 1) *
        ∫ t in (0 : ℝ)..R, Real.exp (-z * t) * HuntingtonCAG.q m₂ a (a + (d - 1)) t := by
      ext R
      rw [← intervalIntegral.integral_const_mul, ← intervalIntegral.integral_const_mul]
      refine intervalIntegral.integral_congr fun t _ => ?_
      have ht := hf_eq t
      dsimp [f₁, f₂] at ht
      rw [hidx]
      calc m₁.lam (a + d - 1) * (Real.exp (-z * t) * HuntingtonCAG.q m₁ a (a + d - 1) t)
          = Real.exp (-z * t) * (m₁.lam (a + d - 1) * HuntingtonCAG.q m₁ a (a + d - 1) t) := by ring
        _ = Real.exp (-z * t) * (m₂.lam (a + d - 1) * HuntingtonCAG.q m₂ a (a + d - 1) t) := by rw [ht]
        _ = m₂.lam (a + d - 1) * (Real.exp (-z * t) * HuntingtonCAG.q m₂ a (a + d - 1) t) := by ring
    rw [hfn_eq] at hlim1
    have hval := tendsto_nhds_unique hlim1 hlim2
    have hP1_rew : m₁.lam (a + d - 1) * ∏ j ∈ Finset.Ico a (a + (d - 1)), m₁.lam j = P₁ := by
      dsimp [P₁]
      rw [hidx]
      conv_rhs => rw [show a + d = (a + d - 1) + 1 by omega, Finset.prod_Ico_succ_top (by omega)]
      ring
    have hP2_rew : m₂.lam (a + d - 1) * ∏ j ∈ Finset.Ico a (a + (d - 1)), m₂.lam j = P₂ := by
      dsimp [P₂]
      rw [hidx]
      conv_rhs => rw [show a + d = (a + d - 1) + 1 by omega, Finset.prod_Ico_succ_top (by omega)]
      ring
    rw [hsub1, ← mul_div_assoc, ← mul_div_assoc, hP1_rew, hP2_rew] at hval
    exact hval
  -- Lift rational identity on (0, ∞) to Polynomial ℝ[X] equality!
  let Q₁ : ℝ[X] := ∏ j ∈ Finset.range d, (X + C (m₁.gamma (a + j)))
  let Q₂ : ℝ[X] := ∏ j ∈ Finset.range d, (X + C (m₂.gamma (a + j)))
  have hQ₁_monic : Q₁.Monic := Polynomial.monic_prod_of_monic _ _ fun j _ => Polynomial.monic_X_add_C _
  have hQ₂_monic : Q₂.Monic := Polynomial.monic_prod_of_monic _ _ fun j _ => Polynomial.monic_X_add_C _
  have hpoly_eq : C P₁ * Q₂ = C P₂ * Q₁ := by
    apply Polynomial.eq_of_infinite_eval_eq (C P₁ * Q₂) (C P₂ * Q₁)
    refine (Set.Ioi_infinite (0 : ℝ)).mono fun z hz => ?_
    change (C P₁ * Q₂).eval z = (C P₂ * Q₁).eval z
    simp only [eval_mul, eval_C, Q₁, Q₂, eval_prod, eval_add, eval_X]
    have hd1 : 0 < ∏ j ∈ Finset.range d, (z + m₁.gamma (a + j)) :=
      Finset.prod_pos fun j _ => add_pos hz (m₁.gamma_pos _)
    have hd2 : 0 < ∏ j ∈ Finset.range d, (z + m₂.gamma (a + j)) :=
      Finset.prod_pos fun j _ => add_pos hz (m₂.gamma_pos _)
    exact (div_eq_div_iff hd1.ne' hd2.ne').mp (hlap_eq z hz)
  -- Compare leading coefficients to extract P₁ = P₂!
  have hP_eq : P₁ = P₂ := by
    have hlc := congrArg Polynomial.leadingCoeff hpoly_eq
    rw [Polynomial.leadingCoeff_mul, Polynomial.leadingCoeff_mul,
        Polynomial.leadingCoeff_C, Polynomial.leadingCoeff_C,
        hQ₁_monic.leadingCoeff, hQ₂_monic.leadingCoeff, mul_one, mul_one] at hlc
    exact hlc
  -- Cancel C P₁ = C P₂ ≠ 0 to get Q₂ = Q₁, then take Polynomial.roots!
  have hQ_eq : Q₁ = Q₂ := by
    rw [hP_eq] at hpoly_eq
    have hCne : (C P₂ : ℝ[X]) ≠ 0 := Polynomial.C_ne_zero.mpr hP₂_pos.ne'
    exact (mul_left_cancel₀ hCne hpoly_eq).symm
  -- Extract exact Multiset ℝ equality of {γ_{a}, ..., γ_{a+d-1}}!
  have hroots : ∀ (m : HuntingtonCAG.Model),
      (∏ j ∈ Finset.range d, (X + C (m.gamma (a + j)))).roots =
        ((Finset.Ico a (a + d)).val.map m.gamma).map Neg.neg := by
    intro m
    have hne : (∏ j ∈ Finset.range d, (X + C (m.gamma (a + j)))) ≠ 0 :=
      (Polynomial.monic_prod_of_monic _ _ fun j _ => Polynomial.monic_X_add_C _).ne_zero
    rw [Polynomial.roots_prod _ _ hne]
    have hroot_lin : ∀ j : ℕ, (X + C (m.gamma (a + j))).roots = {-m.gamma (a + j)} := fun j => by
      have : X + C (m.gamma (a + j)) = X - C (-m.gamma (a + j)) := by simp [sub_eq_add_neg]
      rw [this, Polynomial.roots_X_sub_C]
    simp_rw [hroot_lin]
    -- Convert bind of singletons over Finset.range d to map over Finset.Ico a (a + d)
    have hbind : (Finset.range d).val.bind (fun j => ({-m.gamma (a + j)} : Multiset ℝ)) =
        (Finset.range d).val.map (fun j => -m.gamma (a + j)) := by
      simp [Multiset.bind_singleton]
    rw [hbind]
    have hIco_eq : (Finset.Ico a (a + d)).val = (Finset.range d).val.map (fun j => a + j) := by
      let emb : ℕ ↪ ℕ := ⟨fun j => a + j, fun _ _ h => Nat.add_left_cancel h⟩
      have hemb : ∀ j, emb j = a + j := fun _ => rfl
      have hfin : Finset.Ico a (a + d) = (Finset.range d).map emb := by
        ext x; simp only [Finset.mem_Ico, Finset.mem_map, Finset.mem_range, hemb]
        constructor
        · rintro ⟨h1, h2⟩; exact ⟨x - a, by omega, by omega⟩
        · rintro ⟨j, hj, rfl⟩; exact ⟨by omega, by omega⟩
      rw [hfin]; rfl
    rw [hIco_eq, Multiset.map_map, Multiset.map_map]
    rfl
  have hneg_eq : ((Finset.Ico a (a + d)).val.map m₁.gamma).map Neg.neg =
      ((Finset.Ico a (a + d)).val.map m₂.gamma).map Neg.neg := by
    rw [← hroots m₁, ← hroots m₂]
    exact congrArg Polynomial.roots hQ_eq
  have hmultiset_eq : (Finset.Ico a (a + d)).val.map m₁.gamma =
      (Finset.Ico a (a + d)).val.map m₂.gamma := by
    have hmap2 := congrArg (Multiset.map Neg.neg) hneg_eq
    simpa [Multiset.map_map, Function.comp_def] using hmap2
  exact ⟨hf_eq, hP_eq, hmultiset_eq⟩

/-! ===========================================================================
    PART II: GENERAL-`d` FISHER INFORMATION, LOEWNER DPI, CRAMÉR–RAO,
    CHEBYSHEV ASSOCIATION, AND `f`-DIVERGENCE DPI (MANUSCRIPT THEOREM 5)
=========================================================================== -/

/-! ### Section 3: General-`d` Loewner Fisher Information Data Processing Inequality -/

/-- Path-space Fisher information matrix `I_path ∈ ℝ^{d × d}` for arbitrary dimension `d : ℕ`:
`(I_path)_{i, j} = ∑_ω π(ω) s(ω)_i s(ω)_j`. -/
def pathFisherMatrix {d : ℕ} {Ω : Type*} [Fintype Ω]
    (π : Ω → ℝ) (s : Ω → Fin d → ℝ) : Matrix (Fin d) (Fin d) ℝ :=
  fun i j => ∑ ω : Ω, π ω * s ω i * s ω j

/-- Marginal snapshot probability `P_Y(y) = ∑_{Y(ω) = y} π(ω)`. -/
def marginalProb {Ω β : Type*} [Fintype Ω] [DecidableEq β]
    (π : Ω → ℝ) (Y : Ω → β) (y : β) : ℝ :=
  ∑ ω ∈ Finset.univ.filter (fun ω => Y ω = y), π ω

/-- Conditional (projected) snapshot score `s_snap(y) = E[s | Y = y]`. -/
noncomputable def projectedScore {d : ℕ} {Ω β : Type*} [Fintype Ω] [DecidableEq β]
    (π : Ω → ℝ) (Y : Ω → β) (s : Ω → Fin d → ℝ) (y : β) (i : Fin d) : ℝ :=
  if marginalProb π Y y = 0 then 0
  else (∑ ω ∈ Finset.univ.filter (fun ω => Y ω = y), π ω * s ω i) / marginalProb π Y y

/-- Coarse-grained snapshot Fisher information matrix `I_snap ∈ ℝ^{d × d}` for arbitrary `d : ℕ`:
`(I_snap)_{i, j} = ∑_y P_Y(y) s_snap(y)_i s_snap(y)_j`. -/
noncomputable def snapFisherMatrix {d : ℕ} {Ω β : Type*} [Fintype Ω] [Fintype β] [DecidableEq β]
    (π : Ω → ℝ) (Y : Ω → β) (s : Ω → Fin d → ℝ) : Matrix (Fin d) (Fin d) ℝ :=
  fun i j => ∑ y : β, marginalProb π Y y *
    projectedScore π Y s y i * projectedScore π Y s y j

/-- **Theorem 5(1) — General-`d` Loewner-Order Fisher Information Data Processing Inequality**:
For ANY parameter dimension `d : ℕ`, ANY finite path space `Ω` with nonnegative weights `π`,
ANY coarse-graining / snapshot map `Y : Ω → β`, and ANY path score `s : Ω → Fin d → ℝ`:
1. Exact Law of Total Covariance identity for every `v : Fin d → ℝ`:
   `vᵀ (I_path - I_snap) v = ∑_y ∑_{Y(ω) = y} π(ω) (⟨v, s(ω) - s_snap(y)⟩)²`,
2. Exact Loewner positive-semidefinite dominance `I_snap ≼ I_path`:
   `Matrix.PosSemidef (I_path - I_snap)`,
3. Exact sufficiency equality condition: `vᵀ (I_path - I_snap) v = 0` iff for every `ω` with
   `π(ω) > 0`, `⟨v, s(ω)⟩ = ⟨v, s_snap(Y(ω))⟩` (no directional information lost by `Y`)! -/
theorem theorem5_fisher_dpi_loewner {d : ℕ} {Ω β : Type*} [Fintype Ω] [Fintype β] [DecidableEq β]
    (π : Ω → ℝ) (hπ : ∀ ω, 0 ≤ π ω) (Y : Ω → β) (s : Ω → Fin d → ℝ) :
    let I_path := pathFisherMatrix π s
    let I_snap := snapFisherMatrix π Y s
    (∀ v : Fin d → ℝ,
      dotProduct v ((I_path - I_snap) *ᵥ v) =
        ∑ y : β, ∑ ω ∈ Finset.univ.filter (fun ω => Y ω = y),
          π ω * (∑ i : Fin d, v i * (s ω i - projectedScore π Y s y i)) ^ 2) ∧
    (I_path - I_snap).PosSemidef ∧
    (∀ v : Fin d → ℝ,
      dotProduct v ((I_path - I_snap) *ᵥ v) = 0 ↔
        ∀ ω : Ω, 0 < π ω →
          (∑ i : Fin d, v i * s ω i) = (∑ i : Fin d, v i * projectedScore π Y s (Y ω) i)) := by
  intro I_path I_snap
  -- Quadratic form identity for I_path and I_snap
  have hquad_path : ∀ v : Fin d → ℝ,
      dotProduct v (I_path *ᵥ v) = ∑ ω : Ω, π ω * (∑ i : Fin d, v i * s ω i) ^ 2 := by
    intro v
    simp only [dotProduct, Matrix.mulVec, I_path, pathFisherMatrix]
    have h1 : ∀ i : Fin d, v i * ∑ j : Fin d, (∑ ω : Ω, π ω * s ω i * s ω j) * v j =
        ∑ ω : Ω, π ω * (v i * s ω i) * (∑ j : Fin d, v j * s ω j) := by
      intro i
      rw [Finset.mul_sum]
      calc ∑ j : Fin d, v i * ((∑ ω : Ω, π ω * s ω i * s ω j) * v j)
          = ∑ j : Fin d, ∑ ω : Ω, π ω * (v i * s ω i) * (v j * s ω j) := by
            refine Finset.sum_congr rfl fun j _ => ?_
            rw [Finset.sum_mul, Finset.mul_sum]
            refine Finset.sum_congr rfl fun ω _ => by ring
        _ = ∑ ω : Ω, ∑ j : Fin d, π ω * (v i * s ω i) * (v j * s ω j) := Finset.sum_comm
        _ = ∑ ω : Ω, π ω * (v i * s ω i) * ∑ j : Fin d, v j * s ω j := by
            refine Finset.sum_congr rfl fun ω _ => by rw [← Finset.mul_sum]
    simp_rw [h1]
    rw [Finset.sum_comm]
    refine Finset.sum_congr rfl fun ω _ => ?_
    rw [sq, ← Finset.sum_mul, ← Finset.mul_sum]
    ring
  have hquad_snap : ∀ v : Fin d → ℝ,
      dotProduct v (I_snap *ᵥ v) =
        ∑ y : β, marginalProb π Y y * (∑ i : Fin d, v i * projectedScore π Y s y i) ^ 2 := by
    intro v
    simp only [dotProduct, Matrix.mulVec, I_snap, snapFisherMatrix]
    have h1 : ∀ i : Fin d, v i * ∑ j : Fin d,
        (∑ y : β, marginalProb π Y y * projectedScore π Y s y i * projectedScore π Y s y j) * v j =
        ∑ y : β, marginalProb π Y y * (v i * projectedScore π Y s y i) *
          (∑ j : Fin d, v j * projectedScore π Y s y j) := by
      intro i
      rw [Finset.mul_sum]
      calc ∑ j : Fin d, v i * ((∑ y : β, marginalProb π Y y * projectedScore π Y s y i *
              projectedScore π Y s y j) * v j)
          = ∑ j : Fin d, ∑ y : β, marginalProb π Y y * (v i * projectedScore π Y s y i) *
              (v j * projectedScore π Y s y j) := by
            refine Finset.sum_congr rfl fun j _ => ?_
            rw [Finset.sum_mul, Finset.mul_sum]
            refine Finset.sum_congr rfl fun y _ => by ring
        _ = ∑ y : β, ∑ j : Fin d, marginalProb π Y y * (v i * projectedScore π Y s y i) *
              (v j * projectedScore π Y s y j) := Finset.sum_comm
        _ = ∑ y : β, marginalProb π Y y * (v i * projectedScore π Y s y i) *
              ∑ j : Fin d, v j * projectedScore π Y s y j := by
            refine Finset.sum_congr rfl fun y _ => by rw [← Finset.mul_sum]
    simp_rw [h1]
    rw [Finset.sum_comm]
    refine Finset.sum_congr rfl fun y _ => ?_
    rw [sq, ← Finset.sum_mul, ← Finset.mul_sum]
    ring
  -- Exact fiberwise conditional-variance decomposition!
  have hdecomp : ∀ v : Fin d → ℝ,
      dotProduct v ((I_path - I_snap) *ᵥ v) =
        ∑ y : β, ∑ ω ∈ Finset.univ.filter (fun ω => Y ω = y),
          π ω * (∑ i : Fin d, v i * (s ω i - projectedScore π Y s y i)) ^ 2 := by
    intro v
    rw [Matrix.sub_mulVec, dotProduct_sub, hquad_path v, hquad_snap v]
    have hpart : (∑ ω : Ω, π ω * (∑ i : Fin d, v i * s ω i) ^ 2) =
        ∑ y : β, ∑ ω ∈ Finset.univ.filter (fun ω => Y ω = y),
          π ω * (∑ i : Fin d, v i * s ω i) ^ 2 := by
      rw [← Finset.sum_fiberwise_of_maps_to (g := Y) (t := Finset.univ) (fun _ _ => Finset.mem_univ _)]
    rw [hpart, ← Finset.sum_sub_distrib]
    refine Finset.sum_congr rfl fun y _ => ?_
    let Fy := Finset.univ.filter (fun ω : Ω => Y ω = y)
    let μy : ℝ := ∑ i : Fin d, v i * projectedScore π Y s y i
    by_cases hPy : marginalProb π Y y = 0
    · -- All π ω = 0 on fiber Fy since π ≥ 0
      have hzero_fiber : ∀ ω ∈ Fy, π ω = 0 := fun ω hω =>
        le_antisymm (by
          have hle := Finset.single_le_sum (fun x _ => hπ x) hω
          unfold marginalProb at hPy; dsimp [Fy] at hle; linarith) (hπ ω)
      rw [hPy, zero_mul, sub_zero]
      have hL : ∑ ω ∈ Fy, π ω * (∑ i : Fin d, v i * s ω i) ^ 2 = 0 :=
        Finset.sum_eq_zero fun ω hω => by rw [hzero_fiber ω hω, zero_mul]
      have hR : ∑ ω ∈ Fy, π ω * (∑ i : Fin d, v i * (s ω i - projectedScore π Y s y i)) ^ 2 = 0 :=
        Finset.sum_eq_zero fun ω hω => by rw [hzero_fiber ω hω, zero_mul]
      rw [hL, hR]
    · -- Weighted mean identity on fiber Fy: ∑_{ω ∈ Fy} π(ω) ⟨v, s(ω)⟩ = P_Y(y) * μy
      have hmean : ∑ ω ∈ Fy, π ω * (∑ i : Fin d, v i * s ω i) = marginalProb π Y y * μy := by
        dsimp only [μy]
        rw [Finset.mul_sum]
        calc ∑ ω ∈ Fy, π ω * ∑ i : Fin d, v i * s ω i
            = ∑ ω ∈ Fy, ∑ i : Fin d, v i * (π ω * s ω i) := by
              refine Finset.sum_congr rfl fun ω _ => ?_
              rw [Finset.mul_sum]; refine Finset.sum_congr rfl fun i _ => by ring
          _ = ∑ i : Fin d, ∑ ω ∈ Fy, v i * (π ω * s ω i) := Finset.sum_comm
          _ = ∑ i : Fin d, marginalProb π Y y * (v i * projectedScore π Y s y i) := by
              refine Finset.sum_congr rfl fun i _ => ?_
              rw [← Finset.mul_sum]
              unfold projectedScore
              rw [if_neg hPy]
              dsimp only [Fy]
              field_simp [hPy]
      have hrew : ∀ ω ∈ Fy,
          π ω * (∑ i : Fin d, v i * (s ω i - projectedScore π Y s y i)) ^ 2 =
          π ω * (∑ i : Fin d, v i * s ω i) ^ 2 -
            2 * μy * (π ω * (∑ i : Fin d, v i * s ω i)) + π ω * μy ^ 2 := by
        intro ω _
        have hlin : (∑ i : Fin d, v i * (s ω i - projectedScore π Y s y i)) =
            (∑ i : Fin d, v i * s ω i) - μy := by
          dsimp only [μy]
          rw [← Finset.sum_sub_distrib]
          refine Finset.sum_congr rfl fun i _ => by ring
        rw [hlin]; ring
      rw [Finset.sum_congr rfl hrew, Finset.sum_add_distrib, Finset.sum_sub_distrib,
          ← Finset.mul_sum, ← Finset.sum_mul, hmean]
      have hsumFy : ∑ ω ∈ Fy, π ω = marginalProb π Y y := rfl
      rw [hsumFy]; ring
  have hherm : (I_path - I_snap).IsHermitian := by
    ext i j
    simp only [Matrix.conjTranspose_apply, Matrix.sub_apply, star_trivial,
      I_path, I_snap, pathFisherMatrix, snapFisherMatrix]
    congr 1 <;> (refine Finset.sum_congr rfl fun _ _ => by ring)
  have hpsd : (I_path - I_snap).PosSemidef := by
    rw [Matrix.posSemidef_iff_dotProduct_mulVec]
    refine ⟨hherm, fun v => ?_⟩
    simp only [star_trivial]
    rw [hdecomp v]
    exact Finset.sum_nonneg fun y _ => Finset.sum_nonneg fun ω _ =>
      mul_nonneg (hπ ω) (sq_nonneg _)
  refine ⟨hdecomp, hpsd, fun v => ?_⟩
  rw [hdecomp v]
  constructor
  · intro h0 ω hπω
    have hy0 : ∑ ω' ∈ Finset.univ.filter (fun x => Y x = Y ω),
        π ω' * (∑ i : Fin d, v i * (s ω' i - projectedScore π Y s (Y ω) i)) ^ 2 = 0 :=
      (Finset.sum_eq_zero_iff_of_nonneg fun y _ => Finset.sum_nonneg fun x _ =>
        mul_nonneg (hπ x) (sq_nonneg _)).mp h0 (Y ω) (Finset.mem_univ _)
    have hω0 : π ω * (∑ i : Fin d, v i * (s ω i - projectedScore π Y s (Y ω) i)) ^ 2 = 0 :=
      (Finset.sum_eq_zero_iff_of_nonneg fun x _ => mul_nonneg (hπ x) (sq_nonneg _)).mp hy0 ω
        (Finset.mem_filter.mpr ⟨Finset.mem_univ _, rfl⟩)
    have hdiff0 : ∑ i : Fin d, v i * (s ω i - projectedScore π Y s (Y ω) i) = 0 :=
      sq_eq_zero_iff.mp ((mul_eq_zero.mp hω0).resolve_left hπω.ne')
    have hsub : (∑ i : Fin d, v i * s ω i) - (∑ i : Fin d, v i * projectedScore π Y s (Y ω) i) = 0 := by
      rw [← Finset.sum_sub_distrib]
      simpa [mul_sub] using hdiff0
    linarith
  · intro hall
    refine Finset.sum_eq_zero fun y _ => Finset.sum_eq_zero fun ω hω => ?_
    have hy : Y ω = y := (Finset.mem_filter.mp hω).2
    rcases eq_or_lt_of_le (hπ ω) with h0 | hpos
    · rw [← h0, zero_mul]
    · have heq := hall ω hpos
      rw [hy] at heq
      have hsub0 : ∑ i : Fin d, v i * (s ω i - projectedScore π Y s y i) = 0 := by
        have : (∑ i : Fin d, v i * (s ω i - projectedScore π Y s y i)) =
            (∑ i : Fin d, v i * s ω i) - (∑ i : Fin d, v i * projectedScore π Y s y i) := by
          rw [← Finset.sum_sub_distrib]
          refine Finset.sum_congr rfl fun i _ => by ring
        linarith
      rw [hsub0]; ring

/-- Multi-cohort additive Loewner DPI across `r` donor cohorts with independent sample sizes `M_j ≥ 0`. -/
theorem theorem5_multi_cohort_loewner_dpi {d r : ℕ} {Ω β : Type*} [Fintype Ω] [Fintype β]
    [DecidableEq β] (M : Fin r → ℝ) (hM : ∀ j, 0 ≤ M j)
    (π : Fin r → Ω → ℝ) (hπ : ∀ j ω, 0 ≤ π j ω)
    (Y : Fin r → Ω → β) (s : Fin r → Ω → Fin d → ℝ) :
    ((∑ j : Fin r, M j • pathFisherMatrix (π j) (s j)) -
     (∑ j : Fin r, M j • snapFisherMatrix (π j) (Y j) (s j))).PosSemidef := by
  have hrew : (∑ j : Fin r, M j • pathFisherMatrix (π j) (s j)) -
      (∑ j : Fin r, M j • snapFisherMatrix (π j) (Y j) (s j)) =
      ∑ j : Fin r, M j • (pathFisherMatrix (π j) (s j) - snapFisherMatrix (π j) (Y j) (s j)) := by
    rw [← Finset.sum_sub_distrib]
    refine Finset.sum_congr rfl fun j _ => by rw [smul_sub]
  rw [hrew, Matrix.posSemidef_iff_dotProduct_mulVec]
  have hterm_psd : ∀ j : Fin r,
      (pathFisherMatrix (π j) (s j) - snapFisherMatrix (π j) (Y j) (s j)).PosSemidef :=
    fun j => (theorem5_fisher_dpi_loewner (π j) (hπ j) (Y j) (s j)).2.1
  constructor
  · ext i k
    simp only [Matrix.conjTranspose_apply, Matrix.sum_apply, Matrix.smul_apply, smul_eq_mul,
      star_trivial]
    refine Finset.sum_congr rfl fun j _ => ?_
    have hh := (hterm_psd j).1
    have hij := congrFun (congrFun hh k) i
    simp only [Matrix.conjTranspose_apply, star_trivial] at hij
    rw [hij]
  · intro v
    simp only [star_trivial, dotProduct, Matrix.mulVec, Matrix.sum_apply, Matrix.smul_apply,
      smul_eq_mul]
    have hsum_quad : (∑ i : Fin d, v i * ∑ k : Fin d,
        (∑ j : Fin r, M j * (pathFisherMatrix (π j) (s j) - snapFisherMatrix (π j) (Y j) (s j)) i k) * v k) =
        ∑ j : Fin r, M j * dotProduct v
          ((pathFisherMatrix (π j) (s j) - snapFisherMatrix (π j) (Y j) (s j)) *ᵥ v) := by
      calc ∑ i : Fin d, v i * ∑ k : Fin d,
            (∑ j : Fin r, M j * (pathFisherMatrix (π j) (s j) - snapFisherMatrix (π j) (Y j) (s j)) i k) * v k
          = ∑ i : Fin d, ∑ k : Fin d, ∑ j : Fin r,
            M j * (v i * ((pathFisherMatrix (π j) (s j) - snapFisherMatrix (π j) (Y j) (s j)) i k * v k)) := by
            refine Finset.sum_congr rfl fun i _ => ?_
            rw [Finset.mul_sum]
            refine Finset.sum_congr rfl fun k _ => ?_
            rw [Finset.sum_mul, Finset.mul_sum]
            refine Finset.sum_congr rfl fun j _ => by ring
        _ = ∑ i : Fin d, ∑ j : Fin r, ∑ k : Fin d,
            M j * (v i * ((pathFisherMatrix (π j) (s j) - snapFisherMatrix (π j) (Y j) (s j)) i k * v k)) := by
            refine Finset.sum_congr rfl fun i _ => Finset.sum_comm
        _ = ∑ j : Fin r, ∑ i : Fin d, ∑ k : Fin d,
            M j * (v i * ((pathFisherMatrix (π j) (s j) - snapFisherMatrix (π j) (Y j) (s j)) i k * v k)) :=
            Finset.sum_comm
        _ = ∑ j : Fin r, M j * dotProduct v
            ((pathFisherMatrix (π j) (s j) - snapFisherMatrix (π j) (Y j) (s j)) *ᵥ v) := by
            refine Finset.sum_congr rfl fun j _ => ?_
            simp only [dotProduct, Matrix.mulVec, Finset.mul_sum]
    rw [hsum_quad]
    refine Finset.sum_nonneg fun j _ => ?_
    have hj := (Matrix.posSemidef_iff_dotProduct_mulVec.mp (hterm_psd j)).2 v
    simp only [star_trivial] at hj
    exact mul_nonneg (hM j) hj

/-! ### Section 4: General-`d` Loewner Matrix-Inversion Monotonicity & Cramér–Rao Bounds -/

/-- General-`d` Loewner matrix-inversion antitone theorem (`0 ≺ A ≼ B → B⁻¹ ≼ A⁻¹`):
for ANY `d : ℕ` and symmetric matrices `A, B, A_inv, B_inv : Matrix (Fin d) (Fin d) ℝ`
with `A.PosSemidef`, `(B - A).PosSemidef`, `A * A_inv = 1`, `B * B_inv = 1`, `A_inv.IsHermitian`,
`B_inv.IsHermitian`, we have `(A_inv - B_inv).PosSemidef`! -/
theorem loewner_inv_antitone {d : ℕ} {A B A_inv B_inv : Matrix (Fin d) (Fin d) ℝ}
    (hA : A.PosSemidef) (hBA : (B - A).PosSemidef)
    (hAi_sym : A_inv.IsHermitian) (hBi_sym : B_inv.IsHermitian)
    (hAinv : A * A_inv = 1) (hBinv : B * B_inv = 1) :
    (A_inv - B_inv).PosSemidef := by
  rw [Matrix.posSemidef_iff_dotProduct_mulVec]
  have hherm : (A_inv - B_inv).IsHermitian := by
    ext i j
    simp only [Matrix.conjTranspose_apply, Matrix.sub_apply, star_trivial]
    have h1 := congrFun (congrFun hAi_sym j) i
    have h2 := congrFun (congrFun hBi_sym j) i
    simp only [Matrix.conjTranspose_apply, star_trivial] at h1 h2
    rw [h1, h2]
  refine ⟨hherm, fun v => ?_⟩
  simp only [star_trivial]
  let x : Fin d → ℝ := A_inv *ᵥ v
  let y : Fin d → ℝ := B_inv *ᵥ v
  have hAx : A *ᵥ x = v := by dsimp [x]; rw [Matrix.mulVec_mulVec, hAinv, Matrix.one_mulVec]
  have hBy : B *ᵥ y = v := by dsimp [y]; rw [Matrix.mulVec_mulVec, hBinv, Matrix.one_mulVec]
  -- 0 ≤ (x - y)ᵀ A (x - y) = vᵀ x - 2 vᵀ y + yᵀ A y
  have hquad_A : 0 ≤ dotProduct (x - y) (A *ᵥ (x - y)) := by
    have h := (Matrix.posSemidef_iff_dotProduct_mulVec.mp hA).2 (x - y)
    simpa only [star_trivial] using h
  -- yᵀ A y ≤ yᵀ B y = yᵀ v = vᵀ y
  have hquad_BA : 0 ≤ dotProduct y ((B - A) *ᵥ y) := by
    have h := (Matrix.posSemidef_iff_dotProduct_mulVec.mp hBA).2 y
    simpa only [star_trivial] using h
  have hsym_A : dotProduct y (A *ᵥ x) = dotProduct x (A *ᵥ y) := by
    have hAT : A.transpose = A := by
      ext i j; have := congrFun (congrFun hA.1 i) j
      simpa [Matrix.conjTranspose_apply, star_trivial] using this
    rw [Matrix.dotProduct_mulVec, ← Matrix.mulVec_transpose, hAT, dotProduct_comm]
  have hxy_expand : dotProduct (x - y) (A *ᵥ (x - y)) =
      dotProduct v x - 2 * dotProduct v y + dotProduct y (A *ᵥ y) := by
    rw [Matrix.mulVec_sub, dotProduct_sub, sub_dotProduct, sub_dotProduct, hAx]
    have hxv : dotProduct x v = dotProduct v x := dotProduct_comm x v
    have hyx : dotProduct y v = dotProduct v y := dotProduct_comm y v
    have hxy : dotProduct x (A *ᵥ y) = dotProduct v y := by
      rw [← hsym_A, hAx, dotProduct_comm]
    linarith [hxv, hyx, hxy]
  have hyBA : dotProduct y ((B - A) *ᵥ y) = dotProduct v y - dotProduct y (A *ᵥ y) := by
    rw [Matrix.sub_mulVec, dotProduct_sub, hBy, dotProduct_comm y v]
  rw [Matrix.sub_mulVec, dotProduct_sub]
  dsimp only [x, y] at hxy_expand hyBA hquad_A hquad_BA
  linarith

/-- Empirical covariance matrix `Cov(θ̂) ∈ ℝ^{d × d}` of an estimator `θ̂ : Ω → Fin d → ℝ`
around true parameter `θ : Fin d → ℝ`. -/
def estimatorCov {d : ℕ} {Ω : Type*} [Fintype Ω]
    (π : Ω → ℝ) (θhat : Ω → Fin d → ℝ) (θ : Fin d → ℝ) : Matrix (Fin d) (Fin d) ℝ :=
  fun i j => ∑ ω : Ω, π ω * (θhat ω i - θ i) * (θhat ω j - θ j)

/-- **Theorem 5(2) — General-`d` Multivariate Loewner Cramér–Rao Inequality & DPI Combination**:
For ANY `d : ℕ`, ANY unbiased estimator `θ̂` whose score covariance equals the identity
(`∑_ω π(ω) (θ̂(ω)_i - θ_i) s(ω)_j = δ_{ij}`), and symmetric Fisher inverse `I_inv` (`I * I_inv = 1`):
1. Loewner Cramér–Rao Bound: `(estimatorCov π θhat θ - I_inv).PosSemidef` (`Cov(θ̂) ≽ I⁻¹`),
2. Combined with Loewner DPI (`I_snap ≼ I_path`):
   `(estimatorCov π θhat θ - I_path_inv).PosSemidef` (`Cov(θ̂) ≽ I_snap⁻¹ ≽ I_path⁻¹`)! -/
theorem theorem5_cramer_rao_loewner_and_dpi {d : ℕ} {Ω : Type*} [Fintype Ω]
    (π : Ω → ℝ) (hπ : ∀ ω, 0 ≤ π ω)
    (s : Ω → Fin d → ℝ) (θhat : Ω → Fin d → ℝ) (θ : Fin d → ℝ)
    (hunbiased : ∀ i j : Fin d,
      ∑ ω : Ω, π ω * (θhat ω i - θ i) * s ω j = if i = j then 1 else 0)
    (I_inv : Matrix (Fin d) (Fin d) ℝ) (hIinv_sym : I_inv.IsHermitian)
    (hIinv : pathFisherMatrix π s * I_inv = 1) :
    (estimatorCov π θhat θ - I_inv).PosSemidef ∧
    (∀ (I_upper I_upper_inv : Matrix (Fin d) (Fin d) ℝ),
      (I_upper - pathFisherMatrix π s).PosSemidef →
      I_upper_inv.IsHermitian → I_upper * I_upper_inv = 1 →
      (estimatorCov π θhat θ - I_upper_inv).PosSemidef) := by
  let I := pathFisherMatrix π s
  have hI_psd : I.PosSemidef := by
    rw [Matrix.posSemidef_iff_dotProduct_mulVec]
    have hIherm : I.IsHermitian := by
      ext i j
      simp only [Matrix.conjTranspose_apply, star_trivial, I, pathFisherMatrix]
      refine Finset.sum_congr rfl fun _ _ => by ring
    refine ⟨hIherm, fun v => ?_⟩
    simp only [star_trivial]
    have hq : dotProduct v (I *ᵥ v) = ∑ ω : Ω, π ω * (∑ i : Fin d, v i * s ω i) ^ 2 := by
      simp only [dotProduct, Matrix.mulVec, I, pathFisherMatrix]
      have h1 : ∀ i : Fin d, v i * ∑ j : Fin d, (∑ ω : Ω, π ω * s ω i * s ω j) * v j =
          ∑ ω : Ω, π ω * (v i * s ω i) * (∑ j : Fin d, v j * s ω j) := fun i => by
        rw [Finset.mul_sum]
        calc ∑ j : Fin d, v i * ((∑ ω : Ω, π ω * s ω i * s ω j) * v j)
            = ∑ j : Fin d, ∑ ω : Ω, π ω * (v i * s ω i) * (v j * s ω j) := by
              refine Finset.sum_congr rfl fun j _ => ?_
              rw [Finset.sum_mul, Finset.mul_sum]; refine Finset.sum_congr rfl fun ω _ => by ring
          _ = ∑ ω : Ω, ∑ j : Fin d, π ω * (v i * s ω i) * (v j * s ω j) := Finset.sum_comm
          _ = ∑ ω : Ω, π ω * (v i * s ω i) * ∑ j : Fin d, v j * s ω j := by
              refine Finset.sum_congr rfl fun ω _ => by rw [← Finset.mul_sum]
      simp_rw [h1]; rw [Finset.sum_comm]
      refine Finset.sum_congr rfl fun ω _ => by rw [sq, ← Finset.sum_mul, ← Finset.mul_sum]; ring
    rw [hq]; exact Finset.sum_nonneg fun ω _ => mul_nonneg (hπ ω) (sq_nonneg _)
  have hcr : (estimatorCov π θhat θ - I_inv).PosSemidef := by
    rw [Matrix.posSemidef_iff_dotProduct_mulVec]
    have hherm : (estimatorCov π θhat θ - I_inv).IsHermitian := by
      ext i j
      simp only [Matrix.conjTranspose_apply, Matrix.sub_apply, star_trivial, estimatorCov]
      have h2 := congrFun (congrFun hIinv_sym j) i
      simp only [Matrix.conjTranspose_apply, star_trivial] at h2
      rw [h2]; congr 1; refine Finset.sum_congr rfl fun _ _ => by ring
    refine ⟨hherm, fun v => ?_⟩
    simp only [star_trivial]
    let w : Fin d → ℝ := I_inv *ᵥ v
    -- Compute 0 ≤ ∑_ω π(ω) (⟨v, θ̂(ω) - θ⟩ - ⟨w, s(ω)⟩)² = vᵀ Cov v - 2 vᵀ w + wᵀ I w = vᵀ (Cov - I_inv) v!
    have hnn : 0 ≤ ∑ ω : Ω, π ω *
        ((∑ i : Fin d, v i * (θhat ω i - θ i)) - (∑ j : Fin d, w j * s ω j)) ^ 2 :=
      Finset.sum_nonneg fun ω _ => mul_nonneg (hπ ω) (sq_nonneg _)
    have hcov_quad : dotProduct v (estimatorCov π θhat θ *ᵥ v) =
        ∑ ω : Ω, π ω * (∑ i : Fin d, v i * (θhat ω i - θ i)) ^ 2 := by
      simp only [dotProduct, Matrix.mulVec, estimatorCov]
      have h1 : ∀ i : Fin d, v i * ∑ j : Fin d,
          (∑ ω : Ω, π ω * (θhat ω i - θ i) * (θhat ω j - θ j)) * v j =
          ∑ ω : Ω, π ω * (v i * (θhat ω i - θ i)) * (∑ j : Fin d, v j * (θhat ω j - θ j)) := fun i => by
        rw [Finset.mul_sum]
        calc ∑ j : Fin d, v i * ((∑ ω : Ω, π ω * (θhat ω i - θ i) * (θhat ω j - θ j)) * v j)
            = ∑ j : Fin d, ∑ ω : Ω, π ω * (v i * (θhat ω i - θ i)) * (v j * (θhat ω j - θ j)) := by
              refine Finset.sum_congr rfl fun j _ => ?_
              rw [Finset.sum_mul, Finset.mul_sum]; refine Finset.sum_congr rfl fun ω _ => by ring
          _ = ∑ ω : Ω, ∑ j : Fin d, π ω * (v i * (θhat ω i - θ i)) * (v j * (θhat ω j - θ j)) :=
              Finset.sum_comm
          _ = ∑ ω : Ω, π ω * (v i * (θhat ω i - θ i)) * ∑ j : Fin d, v j * (θhat ω j - θ j) := by
              refine Finset.sum_congr rfl fun ω _ => by rw [← Finset.mul_sum]
      simp_rw [h1]; rw [Finset.sum_comm]
      refine Finset.sum_congr rfl fun ω _ => by rw [sq, ← Finset.sum_mul, ← Finset.mul_sum]; ring
    have hI_quad : dotProduct w (I *ᵥ w) =
        ∑ ω : Ω, π ω * (∑ j : Fin d, w j * s ω j) ^ 2 := by
      simp only [dotProduct, Matrix.mulVec, I, pathFisherMatrix]
      have h1 : ∀ i : Fin d, w i * ∑ j : Fin d, (∑ ω : Ω, π ω * s ω i * s ω j) * w j =
          ∑ ω : Ω, π ω * (w i * s ω i) * (∑ j : Fin d, w j * s ω j) := fun i => by
        rw [Finset.mul_sum]
        calc ∑ j : Fin d, w i * ((∑ ω : Ω, π ω * s ω i * s ω j) * w j)
            = ∑ j : Fin d, ∑ ω : Ω, π ω * (w i * s ω i) * (w j * s ω j) := by
              refine Finset.sum_congr rfl fun j _ => ?_
              rw [Finset.sum_mul, Finset.mul_sum]; refine Finset.sum_congr rfl fun ω _ => by ring
          _ = ∑ ω : Ω, ∑ j : Fin d, π ω * (w i * s ω i) * (w j * s ω j) := Finset.sum_comm
          _ = ∑ ω : Ω, π ω * (w i * s ω i) * ∑ j : Fin d, w j * s ω j := by
              refine Finset.sum_congr rfl fun ω _ => by rw [← Finset.mul_sum]
      simp_rw [h1]; rw [Finset.sum_comm]
      refine Finset.sum_congr rfl fun ω _ => by rw [sq, ← Finset.sum_mul, ← Finset.mul_sum]; ring
    have hcross : ∑ ω : Ω, π ω * (∑ i : Fin d, v i * (θhat ω i - θ i)) *
        (∑ j : Fin d, w j * s ω j) = dotProduct v w := by
      calc ∑ ω : Ω, π ω * (∑ i : Fin d, v i * (θhat ω i - θ i)) * (∑ j : Fin d, w j * s ω j)
          = ∑ ω : Ω, ∑ i : Fin d, ∑ j : Fin d,
              v i * w j * (π ω * (θhat ω i - θ i) * s ω j) := by
            refine Finset.sum_congr rfl fun ω _ => ?_
            rw [Finset.mul_sum (a := π ω), Finset.sum_mul]
            refine Finset.sum_congr rfl fun i _ => ?_
            rw [Finset.mul_sum]; refine Finset.sum_congr rfl fun j _ => by ring
        _ = ∑ i : Fin d, ∑ ω : Ω, ∑ j : Fin d,
              v i * w j * (π ω * (θhat ω i - θ i) * s ω j) := Finset.sum_comm
        _ = ∑ i : Fin d, ∑ j : Fin d, ∑ ω : Ω,
              v i * w j * (π ω * (θhat ω i - θ i) * s ω j) := by
            refine Finset.sum_congr rfl fun i _ => Finset.sum_comm
        _ = ∑ i : Fin d, ∑ j : Fin d, v i * w j * (if i = j then 1 else 0) := by
            refine Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun j _ => ?_
            rw [← Finset.mul_sum, hunbiased i j]
        _ = dotProduct v w := by
            unfold dotProduct
            refine Finset.sum_congr rfl fun i _ => ?_
            rw [Finset.sum_eq_single i]
            · simp
            · intro j _ hne; simp [Ne.symm hne]
            · intro hmem; exact absurd (Finset.mem_univ i) hmem
    have hIw : I *ᵥ w = v := by dsimp [w]; rw [Matrix.mulVec_mulVec, hIinv, Matrix.one_mulVec]
    have hwIw : dotProduct w (I *ᵥ w) = dotProduct v w := by rw [hIw, dotProduct_comm]
    have hexpand : (∑ ω : Ω, π ω *
        ((∑ i : Fin d, v i * (θhat ω i - θ i)) - (∑ j : Fin d, w j * s ω j)) ^ 2) =
        dotProduct v (estimatorCov π θhat θ *ᵥ v) - 2 * dotProduct v w + dotProduct w (I *ᵥ w) := by
      have hterm : ∀ ω : Ω, π ω *
          ((∑ i : Fin d, v i * (θhat ω i - θ i)) - (∑ j : Fin d, w j * s ω j)) ^ 2 =
          π ω * (∑ i : Fin d, v i * (θhat ω i - θ i)) ^ 2 -
          2 * (π ω * (∑ i : Fin d, v i * (θhat ω i - θ i)) * (∑ j : Fin d, w j * s ω j)) +
          π ω * (∑ j : Fin d, w j * s ω j) ^ 2 := fun ω => by ring
      simp_rw [hterm, Finset.sum_add_distrib, Finset.sum_sub_distrib, ← Finset.mul_sum]
      rw [hcov_quad, hcross, hI_quad]
    rw [Matrix.sub_mulVec, dotProduct_sub]
    dsimp only [w] at hwIw hexpand
    linarith
  refine ⟨hcr, fun I_upper I_upper_inv hdom hU_sym hU_inv => ?_⟩
  have hinv_le : (I_inv - I_upper_inv).PosSemidef :=
    loewner_inv_antitone hI_psd hdom hIinv_sym hU_sym hIinv hU_inv
  have hsum_eq : estimatorCov π θhat θ - I_upper_inv =
      (estimatorCov π θhat θ - I_inv) + (I_inv - I_upper_inv) := by abel
  rw [hsum_eq]
  exact hcr.add hinv_le

/-- **Postulated** `2d × 2d` diagonal formula `Matrix.diagonal (1/λ_i * occ_i, 1/μ_i * occ_i)`
matching the standard CTMC path-space Fisher expression for `d` repeat lengths `states : Fin d → ℕ`
across `r` donor ages `(M_j, T_j)`.
**Audit scope note:** This definition hardcodes the diagonal expression directly via `Matrix.diagonal`
rather than deriving it from a CTMC trajectory probability space or path log-likelihood; it is NOT
bridged in Lean to the finite-space (`[Fintype Ω]`) `theorem5_fisher_dpi_loewner` above. -/
noncomputable def ctmcPathFisherDiag {d r : ℕ} (m : HuntingtonCAG.Model) (k0 : ℕ)
    (states : Fin d → ℕ) (M T : Fin r → ℝ) :
    Matrix (Fin d ⊕ Fin d) (Fin d ⊕ Fin d) ℝ :=
  Matrix.diagonal fun idx => match idx with
    | Sum.inl i => (1 / m.lam (states i)) *
        ∑ j : Fin r, M j * ∫ t in (0 : ℝ)..(T j), HuntingtonCAG.q m k0 (states i) t
    | Sum.inr i => (1 / m.mu (states i)) *
        ∑ j : Fin r, M j * ∫ t in (0 : ℝ)..(T j), HuntingtonCAG.q m k0 (states i) t

/-- **Algebraic positivity and diagonal-inversion lemma for the postulated CTMC diagonal matrix
`ctmcPathFisherDiag`** (renamed from the overstated `theorem5_ctmc_path_fisher_diagonal`):
For ANY `m : Model`, `d : ℕ`, `r ≥ 1`, `states i ≥ k0` with `μ_{states i} > 0`, `M j > 0`, `T j > 0`:
1. Every integrated occupancy `occ i = ∑_j M_j ∫_0^{T_j} q_{k₀, states i}(t) dt` is strictly positive,
2. The postulated diagonal matrix `ctmcPathFisherDiag` is strictly positive definite (`Matrix.PosDef`),
3. Its diagonal entries satisfy `((diag_ii)⁻¹) / θ_i² = 1 / (θ_i * occ i)`.

**Explicit scope caveat:** This theorem proves positivity, `Matrix.PosDef`, and algebraic inverse
identities for the *postulated* `Matrix.diagonal` expression `ctmcPathFisherDiag`. It does NOT
formalize CTMC trajectory measures, path log-likelihood differentiation, or a formal bridge from
`theorem5_cramer_rao_loewner_and_dpi` (`[Fintype Ω]`) to continuous-time Markov paths. -/
theorem ctmc_path_fisher_diag_formula_posDef {d r : ℕ} (hr : 0 < r)
    (m : HuntingtonCAG.Model) (k0 : ℕ)
    (states : Fin d → ℕ) (hstates : ∀ i, k0 ≤ states i) (hmu : ∀ i, 0 < m.mu (states i))
    (M T : Fin r → ℝ) (hM : ∀ j, 0 < M j) (hT : ∀ j, 0 < T j) :
    let occ : Fin d → ℝ := fun i =>
      ∑ j : Fin r, M j * ∫ t in (0 : ℝ)..(T j), HuntingtonCAG.q m k0 (states i) t
    (∀ i : Fin d, 0 < occ i) ∧
    (ctmcPathFisherDiag m k0 states M T).PosDef ∧
    (∀ i : Fin d,
      ((ctmcPathFisherDiag m k0 states M T (Sum.inl i) (Sum.inl i))⁻¹) / (m.lam (states i)) ^ 2 =
        1 / (m.lam (states i) * occ i) ∧
      ((ctmcPathFisherDiag m k0 states M T (Sum.inr i) (Sum.inr i))⁻¹) / (m.mu (states i)) ^ 2 =
        1 / (m.mu (states i) * occ i)) := by
  intro occ
  have hocc_pos : ∀ i : Fin d, 0 < occ i := by
    intro i
    dsimp [occ]
    have hterm_pos : ∀ j : Fin r, 0 < M j * ∫ t in (0 : ℝ)..(T j), HuntingtonCAG.q m k0 (states i) t := by
      intro j
      refine mul_pos (hM j) ?_
      have hmid : T j / 2 ∈ Set.Icc (0 : ℝ) (T j) := ⟨(half_pos (hT j)).le, (half_lt_self (hT j)).le⟩
      exact intervalIntegral.integral_pos (hT j) (HuntingtonCAG.q_continuous m k0 (states i)).continuousOn
        (fun x hx => HuntingtonCAG.q_nonneg m k0 (states i) hx.1.le)
        ⟨T j / 2, hmid, HuntingtonCAG.q_pos m (hstates i) (half_pos (hT j))⟩
    have : Nonempty (Fin r) := ⟨⟨0, hr⟩⟩
    exact Finset.sum_pos (fun j _ => hterm_pos j) Finset.univ_nonempty
  have hdiag_pos : ∀ idx : Fin d ⊕ Fin d,
      0 < (fun idx => match idx with
        | Sum.inl i => (1 / m.lam (states i)) * occ i
        | Sum.inr i => (1 / m.mu (states i)) * occ i) idx := by
    intro idx
    cases idx with
    | inl i => exact mul_pos (div_pos one_pos (m.lam_pos _)) (hocc_pos i)
    | inr i => exact mul_pos (div_pos one_pos (hmu i)) (hocc_pos i)
  have hdiag_eq : ctmcPathFisherDiag m k0 states M T =
      Matrix.diagonal (fun idx => match idx with
        | Sum.inl i => (1 / m.lam (states i)) * occ i
        | Sum.inr i => (1 / m.mu (states i)) * occ i) := rfl
  have hpd : (ctmcPathFisherDiag m k0 states M T).PosDef := by
    rw [hdiag_eq, Matrix.posDef_iff_dotProduct_mulVec]
    refine ⟨Matrix.isHermitian_diagonal _, fun v hv => ?_⟩
    simp only [star_trivial, dotProduct, Matrix.mulVec, Matrix.diagonal_apply]
    have hterm : ∀ idx : Fin d ⊕ Fin d,
        v idx * ∑ j : Fin d ⊕ Fin d,
          (if idx = j then match idx with
            | Sum.inl i => 1 / m.lam (states i) * occ i
            | Sum.inr i => 1 / m.mu (states i) * occ i else 0) * v j =
        (match idx with
          | Sum.inl i => 1 / m.lam (states i) * occ i
          | Sum.inr i => 1 / m.mu (states i) * occ i) * (v idx) ^ 2 := by
      intro idx
      rw [Finset.sum_eq_single idx]
      · simp; ring
      · intro j _ hne; simp [Ne.symm hne]
      · intro hmem; exact absurd (Finset.mem_univ idx) hmem
    simp_rw [hterm]
    have hex : ∃ idx : Fin d ⊕ Fin d, v idx ≠ 0 := by
      by_contra hall; push Not at hall; exact hv (funext hall)
    rcases hex with ⟨idx0, hidx0⟩
    exact Finset.sum_pos'
      (fun idx _ => mul_nonneg (hdiag_pos idx).le (sq_nonneg _))
      ⟨idx0, Finset.mem_univ idx0, mul_pos (hdiag_pos idx0) (sq_pos_of_ne_zero hidx0)⟩
  refine ⟨hocc_pos, hpd, fun i => ?_⟩
  rw [hdiag_eq]
  simp only [Matrix.diagonal_apply_eq]
  have hli : m.lam (states i) ≠ 0 := (m.lam_pos _).ne'
  have hmi : m.mu (states i) ≠ 0 := (hmu i).ne'
  have hoi : occ i ≠ 0 := (hocc_pos i).ne'
  constructor
  · field_simp [hli, hoi]
  · field_simp [hmi, hoi]

/-- Deprecated alias for `ctmc_path_fisher_diag_formula_posDef`. Retained solely for
backwards name compatibility; see the scope caveat on `ctmc_path_fisher_diag_formula_posDef`
(postulated diagonal formula only, not a derived CTMC path-space Fisher matrix). -/
@[deprecated ctmc_path_fisher_diag_formula_posDef (since := "2026-12-30")]
theorem theorem5_ctmc_path_fisher_diagonal {d r : ℕ} (hr : 0 < r)
    (m : HuntingtonCAG.Model) (k0 : ℕ)
    (states : Fin d → ℕ) (hstates : ∀ i, k0 ≤ states i) (hmu : ∀ i, 0 < m.mu (states i))
    (M T : Fin r → ℝ) (hM : ∀ j, 0 < M j) (hT : ∀ j, 0 < T j) :
    let occ : Fin d → ℝ := fun i =>
      ∑ j : Fin r, M j * ∫ t in (0 : ℝ)..(T j), HuntingtonCAG.q m k0 (states i) t
    (∀ i : Fin d, 0 < occ i) ∧
    (ctmcPathFisherDiag m k0 states M T).PosDef ∧
    (∀ i : Fin d,
      ((ctmcPathFisherDiag m k0 states M T (Sum.inl i) (Sum.inl i))⁻¹) / (m.lam (states i)) ^ 2 =
        1 / (m.lam (states i) * occ i) ∧
      ((ctmcPathFisherDiag m k0 states M T (Sum.inr i) (Sum.inr i))⁻¹) / (m.mu (states i)) ^ 2 =
        1 / (m.mu (states i) * occ i)) :=
  ctmc_path_fisher_diag_formula_posDef hr m k0 states hstates hmu M T hM hT

/-! ### Section 5: General Chebyshev Association Inequality & Convex `f`-Divergence DPI -/

/-- General discrete weighted Chebyshev association (monotone covariance) inequality:
for ANY finite index set `ι`, nonnegative weights `w : ι → ℝ` (`∑ w = 1`), and any two
co-monotone functions `f, g : ι → ℝ` (`(f i - f j) * (g i - g j) ≥ 0` for all `i, j`):
1. Exact double-sum covariance identity:
   `Cov_w(f, g) = (∑ w_i f_i g_i) - (∑ w_i f_i)(∑ w_i g_i) = (1/2) ∑_i ∑_j w_i w_j (f_i - f_j)(g_i - g_j) ≥ 0`,
2. Strictly positive whenever there exists a pair `(i, j)` with `w_i > 0`, `w_j > 0`, and
   `(f_i - f_j)(g_i - g_j) > 0`. -/
theorem chebyshev_association_discrete {ι : Type*} [Fintype ι]
    (w f g : ι → ℝ) (hw : ∀ i, 0 ≤ w i) (hsum : ∑ i : ι, w i = 1)
    (hmono : ∀ i j : ι, 0 ≤ (f i - f j) * (g i - g j)) :
    (∑ i : ι, w i * f i * g i) - (∑ i : ι, w i * f i) * (∑ i : ι, w i * g i) =
      (1 / 2 : ℝ) * ∑ i : ι, ∑ j : ι, w i * w j * (f i - f j) * (g i - g j) ∧
    0 ≤ (∑ i : ι, w i * f i * g i) - (∑ i : ι, w i * f i) * (∑ i : ι, w i * g i) ∧
    ((∃ i j : ι, 0 < w i ∧ 0 < w j ∧ 0 < (f i - f j) * (g i - g j)) →
      0 < (∑ i : ι, w i * f i * g i) - (∑ i : ι, w i * f i) * (∑ i : ι, w i * g i)) := by
  have hident : (∑ i : ι, w i * f i * g i) - (∑ i : ι, w i * f i) * (∑ i : ι, w i * g i) =
      (1 / 2 : ℝ) * ∑ i : ι, ∑ j : ι, w i * w j * (f i - f j) * (g i - g j) := by
    have hexp : ∑ i : ι, ∑ j : ι, w i * w j * (f i - f j) * (g i - g j) =
        (∑ i : ι, ∑ j : ι, w i * f i * g i * w j) -
        (∑ i : ι, ∑ j : ι, (w i * f i) * (w j * g j)) -
        (∑ i : ι, ∑ j : ι, (w i * g i) * (w j * f j)) +
        (∑ i : ι, ∑ j : ι, w i * (w j * f j * g j)) := by
      have hterm : ∀ i j : ι, w i * w j * (f i - f j) * (g i - g j) =
          w i * f i * g i * w j - (w i * f i) * (w j * g j) -
          (w i * g i) * (w j * f j) + w i * (w j * f j * g j) := fun i j => by ring
      simp_rw [hterm, Finset.sum_add_distrib, Finset.sum_sub_distrib]
    have h1 : ∑ i : ι, ∑ j : ι, w i * f i * g i * w j = ∑ i : ι, w i * f i * g i := by
      refine Finset.sum_congr rfl fun i _ => by rw [← Finset.mul_sum, hsum, mul_one]
    have h2 : ∑ i : ι, ∑ j : ι, (w i * f i) * (w j * g j) =
        (∑ i : ι, w i * f i) * (∑ j : ι, w j * g j) := by
      rw [Finset.sum_mul_sum]
    have h3 : ∑ i : ι, ∑ j : ι, (w i * g i) * (w j * f j) =
        (∑ i : ι, w i * g i) * (∑ j : ι, w j * f j) := by
      rw [Finset.sum_mul_sum]
    have h4 : ∑ i : ι, ∑ j : ι, w i * (w j * f j * g j) = ∑ j : ι, w j * f j * g j := by
      rw [← Finset.sum_mul_sum, hsum, one_mul]
    rw [hexp, h1, h2, h3, h4]; ring
  refine ⟨hident, ?_, ?_⟩
  · rw [hident]
    refine mul_nonneg (by norm_num) (Finset.sum_nonneg fun i _ => Finset.sum_nonneg fun j _ => ?_)
    have : w i * w j * (f i - f j) * (g i - g j) = (w i * w j) * ((f i - f j) * (g i - g j)) := by ring
    rw [this]; exact mul_nonneg (mul_nonneg (hw i) (hw j)) (hmono i j)
  · rintro ⟨i0, j0, hwi0, hwj0, hfg0⟩
    rw [hident]
    refine mul_pos (by norm_num) ?_
    refine Finset.sum_pos' (fun i _ => Finset.sum_nonneg fun j _ => ?_) ⟨i0, Finset.mem_univ i0, ?_⟩
    · have : w i * w j * (f i - f j) * (g i - g j) = (w i * w j) * ((f i - f j) * (g i - g j)) := by ring
      rw [this]; exact mul_nonneg (mul_nonneg (hw i) (hw j)) (hmono i j)
    · refine Finset.sum_pos' (fun j _ => ?_) ⟨j0, Finset.mem_univ j0, ?_⟩
      · have : w i0 * w j * (f i0 - f j) * (g i0 - g j) =
            (w i0 * w j) * ((f i0 - f j) * (g i0 - g j)) := by ring
        rw [this]; exact mul_nonneg (mul_nonneg (hw i0) (hw j)) (hmono i0 j)
      · have : w i0 * w j0 * (f i0 - f j0) * (g i0 - g j0) =
            (w i0 * w j0) * ((f i0 - f j0) * (g i0 - g j0)) := by ring
        rw [this]; exact mul_pos (mul_pos hwi0 hwj0) hfg0

/-- General continuous probability-density Chebyshev association inequality on `[a, b]`:
for any continuous density `p ≥ 0` with `∫_a^b p = 1` and continuous co-monotone `f, g`:
`∫_a^b p(u) f(u) g(u) du ≥ (∫_a^b p(u) f(u) du) * (∫_a^b p(u) g(u) du)`. -/
theorem chebyshev_association_continuous {a b : ℝ} (hab : a ≤ b)
    {p f g : ℝ → ℝ} (hp : Continuous p) (hf : Continuous f) (hg : Continuous g)
    (hp_nn : ∀ u ∈ Set.Icc a b, 0 ≤ p u) (hp_one : ∫ u in a..b, p u = 1)
    (hmono : ∀ u ∈ Set.Icc a b, ∀ v ∈ Set.Icc a b, 0 ≤ (f u - f v) * (g u - g v)) :
    (∫ u in a..b, p u * f u) * (∫ u in a..b, p u * g u) ≤ ∫ u in a..b, p u * f u * g u := by
  -- Integrate the nonnegative function v ↦ p(v) * ∫_a^b p(u) (f(u) - f(v))(g(u) - g(v)) du ≥ 0!
  have hinner_nn : ∀ v ∈ Set.Icc a b,
      0 ≤ p v * ∫ u in a..b, p u * ((f u - f v) * (g u - g v)) := by
    intro v hv
    refine mul_nonneg (hp_nn v hv) (intervalIntegral.integral_nonneg hab fun u hu => ?_)
    exact mul_nonneg (hp_nn u hu) (hmono u hu v hv)
  have hinner_eq : ∀ v : ℝ,
      p v * ∫ u in a..b, p u * ((f u - f v) * (g u - g v)) =
        p v * (∫ u in a..b, p u * f u * g u) -
        (p v * g v) * (∫ u in a..b, p u * f u) -
        (p v * f v) * (∫ u in a..b, p u * g u) +
        (p v * f v * g v) * (∫ u in a..b, p u) := by
    intro v
    have hsplit : (fun u => p u * ((f u - f v) * (g u - g v))) =
        fun u => p u * f u * g u - g v * (p u * f u) - f v * (p u * g u) + f v * g v * p u := by
      ext u; ring
    have hc1 : Continuous (fun u => p u * f u * g u) := (hp.mul hf).mul hg
    have hc2 : Continuous (fun u => g v * (p u * f u)) := continuous_const.mul (hp.mul hf)
    have hc3 : Continuous (fun u => f v * (p u * g u)) := continuous_const.mul (hp.mul hg)
    have hc4 : Continuous (fun u => f v * g v * p u) := continuous_const.mul hp
    have hc12 : Continuous (fun u => p u * f u * g u - g v * (p u * f u)) := hc1.sub hc2
    have hc123 : Continuous (fun u => p u * f u * g u - g v * (p u * f u) - f v * (p u * g u)) :=
      hc12.sub hc3
    rw [hsplit,
        intervalIntegral.integral_add (hc123.intervalIntegrable a b) (hc4.intervalIntegrable a b),
        intervalIntegral.integral_sub (hc12.intervalIntegrable a b) (hc3.intervalIntegrable a b),
        intervalIntegral.integral_sub (hc1.intervalIntegrable a b) (hc2.intervalIntegrable a b),
        intervalIntegral.integral_const_mul, intervalIntegral.integral_const_mul,
        intervalIntegral.integral_const_mul]
    ring
  have houter_nn : 0 ≤ ∫ v in a..b, p v * ∫ u in a..b, p u * ((f u - f v) * (g u - g v)) :=
    intervalIntegral.integral_nonneg hab hinner_nn
  simp_rw [hinner_eq] at houter_nn
  let I_fg : ℝ := ∫ u in a..b, p u * f u * g u
  let I_f : ℝ := ∫ u in a..b, p u * f u
  let I_g : ℝ := ∫ u in a..b, p u * g u
  let I_p : ℝ := ∫ u in a..b, p u
  have hcA : Continuous (fun v => p v * I_fg) := hp.mul continuous_const
  have hcB : Continuous (fun v => (p v * g v) * I_f) := (hp.mul hg).mul continuous_const
  have hcC : Continuous (fun v => (p v * f v) * I_g) := (hp.mul hf).mul continuous_const
  have hcD : Continuous (fun v => (p v * f v * g v) * I_p) := ((hp.mul hf).mul hg).mul continuous_const
  have hcAB : Continuous (fun v => p v * I_fg - (p v * g v) * I_f) := hcA.sub hcB
  have hcABC : Continuous (fun v => p v * I_fg - (p v * g v) * I_f - (p v * f v) * I_g) :=
    hcAB.sub hcC
  change 0 ≤ ∫ v in a..b,
      (p v * I_fg - (p v * g v) * I_f - (p v * f v) * I_g) + (p v * f v * g v) * I_p at houter_nn
  rw [intervalIntegral.integral_add (hcABC.intervalIntegrable a b) (hcD.intervalIntegrable a b),
      intervalIntegral.integral_sub (hcAB.intervalIntegrable a b) (hcC.intervalIntegrable a b),
      intervalIntegral.integral_sub (hcA.intervalIntegrable a b) (hcB.intervalIntegrable a b),
      intervalIntegral.integral_mul_const, intervalIntegral.integral_mul_const,
      intervalIntegral.integral_mul_const, intervalIntegral.integral_mul_const] at houter_nn
  dsimp only [I_fg, I_f, I_g, I_p] at houter_nn
  rw [hp_one] at houter_nn
  linarith

/-- Finite `f`-divergence `D_f(P ‖ Q) = ∑_ω Q(ω) f(P(ω) / Q(ω))`. -/
noncomputable def fDivergence {Ω : Type*} [Fintype Ω] (f : ℝ → ℝ) (P Q : Ω → ℝ) : ℝ :=
  ∑ ω : Ω, Q ω * f (P ω / Q ω)

/-- **General Convex `f`-Divergence Data Processing Inequality**:
for ANY convex function `f : ℝ → ℝ` on `[0, ∞)`, ANY positive distributions `P, Q` on `Ω`
(`P ω ≥ 0`, `Q ω > 0`), and ANY coarse-graining map `Y : Ω → β` (with `P_Y(y), Q_Y(y)`
the fiberwise pushforwards):
`D_f(P_Y ‖ Q_Y) ≤ D_f(P ‖ Q)` (via exact fiberwise Jensen inequality)! -/
theorem f_divergence_dpi {Ω β : Type*} [Fintype Ω] [Fintype β] [DecidableEq β]
    {f : ℝ → ℝ} (hf : ConvexOn ℝ (Set.Ici (0 : ℝ)) f)
    (P Q : Ω → ℝ) (hP : ∀ ω, 0 ≤ P ω) (hQ : ∀ ω, 0 < Q ω)
    (Y : Ω → β) :
    (∑ y ∈ Finset.univ.filter (fun y => 0 < marginalProb Q Y y),
        marginalProb Q Y y * f (marginalProb P Y y / marginalProb Q Y y)) ≤
      fDivergence f P Q := by
  unfold fDivergence
  have hpart : (∑ ω : Ω, Q ω * f (P ω / Q ω)) =
      ∑ y : β, ∑ ω ∈ Finset.univ.filter (fun ω => Y ω = y), Q ω * f (P ω / Q ω) := by
    rw [← Finset.sum_fiberwise_of_maps_to (g := Y) (t := Finset.univ) (fun _ _ => Finset.mem_univ _)]
  rw [hpart]
  -- Drop fibers with Q_Y(y) = 0 (those fibers are empty since Q > 0!)
  have hsub_eq : (∑ y : β, ∑ ω ∈ Finset.univ.filter (fun ω => Y ω = y), Q ω * f (P ω / Q ω)) =
      ∑ y ∈ Finset.univ.filter (fun y => 0 < marginalProb Q Y y),
        ∑ ω ∈ Finset.univ.filter (fun ω => Y ω = y), Q ω * f (P ω / Q ω) := by
    rw [Finset.sum_filter]
    refine Finset.sum_congr rfl fun y _ => ?_
    split_ifs with hpos
    · rfl
    · have hempty : Finset.univ.filter (fun ω : Ω => Y ω = y) = ∅ := by
        by_contra hne
        obtain ⟨ω, hω⟩ := Finset.nonempty_iff_ne_empty.mpr hne
        have hgt : 0 < marginalProb Q Y y :=
          Finset.sum_pos' (fun x _ => (hQ x).le) ⟨ω, hω, hQ ω⟩
        exact hpos hgt
      rw [hempty, Finset.sum_empty]
  rw [hsub_eq]
  refine Finset.sum_le_sum fun y hy => ?_
  have hQy_pos : 0 < marginalProb Q Y y := (Finset.mem_filter.mp hy).2
  let Fy := Finset.univ.filter (fun ω : Ω => Y ω = y)
  -- Apply Jensen on fiber Fy with weights w(ω) = Q(ω) / Q_Y(y)
  have hw_nn : ∀ ω ∈ Fy, 0 ≤ Q ω / marginalProb Q Y y := fun ω _ =>
    div_nonneg (hQ ω).le hQy_pos.le
  have hw_sum : ∑ ω ∈ Fy, Q ω / marginalProb Q Y y = 1 := by
    rw [← Finset.sum_div]; exact div_self hQy_pos.ne'
  have hmem : ∀ ω ∈ Fy, P ω / Q ω ∈ Set.Ici (0 : ℝ) := fun ω _ =>
    div_nonneg (hP ω) (hQ ω).le
  have hjensen := hf.map_sum_le hw_nn hw_sum hmem
  have hcenter : ∑ ω ∈ Fy, (Q ω / marginalProb Q Y y) • (P ω / Q ω) =
      marginalProb P Y y / marginalProb Q Y y := by
    simp only [smul_eq_mul]
    have hterm : ∀ ω ∈ Fy, Q ω / marginalProb Q Y y * (P ω / Q ω) = P ω / marginalProb Q Y y := by
      intro ω _; field_simp [(hQ ω).ne', hQy_pos.ne']
    rw [Finset.sum_congr rfl hterm, ← Finset.sum_div]; rfl
  rw [hcenter] at hjensen
  have hmul := mul_le_mul_of_nonneg_left hjensen hQy_pos.le
  refine le_trans hmul ?_
  simp only [smul_eq_mul, Finset.mul_sum]
  refine le_of_eq (Finset.sum_congr rfl fun ω _ => ?_)
  field_simp [hQy_pos.ne']

end HuntingtonCAG.GeneralDimDPI
