import HuntingtonCAG
import Mathlib.LinearAlgebra.Matrix.PosDef
import Mathlib.Analysis.MeanInequalities
import Mathlib.Analysis.Calculus.LocalExtr.Basic

/-!
# Optimal Experimental Design (OED) for Multi-Age Somatic CAG Kinetics

Machine-checked Lean 4 formalization of Optimal Experimental Design (OED) for estimating
somatic repeat expansion and neuronal loss kinetics under a fixed total nucleus budget
`M = M₁ + M₂` (`w₁ + w₂ = 1`, `M_j = w_j M`) and observation ages `0 < T₁ ≤ T₂ ≤ T_max`.

Aligns directly with Theorem 4 (`logJacobianBlock`, `residenceTime`) and Theorem 5(3) of
`HuntingtonCAG.lean`: at target repeat length `k > k₀`, the local sensitivity of `ln q_{k₀,k}(T)`
with respect to `(ln λ_{k-1}, γ_k)` is `g(T) = (1, -m_k(T))ᵀ`, yielding the exact 2×2
asymptotic Fisher Information Matrix (FIM)
`F_M(T₁, T₂; w₁, w₂) = M [w₁ α(T₁) g(T₁) g(T₁)ᵀ + w₂ α(T₂) g(T₂) g(T₂)ᵀ]`
with state occupancy weight `α(T) = q_{k₀,k}(T)`.

## Main Theorems
1. `oed_fim2_quad_form`, `oed_fim2_det_formula`, `modelFIM2_eq_generalDesignFIM_logJacobian`:
   Exact quadratic form `vᵀ F_M v` and exact factored D-optimality determinant
   `det F_M = M² w₁ w₂ α₁ α₂ (m₂ - m₁)²`.
2. `oed_collapsed_design_singular` & `oed_modelFIM2_posDef_iff`:
   Exact singularity at collapsed designs (`T₁ = T₂`, `w₁ = 0`, or `w₂ = 0`) with explicit
   non-identifiability null vector `v = (m_k(T₁), 1)ᵀ`, and exact iff characterization of
   strict positive definiteness `PosDef (modelFIM2 ...) ↔ T₁ ≠ T₂ ∧ 0 < w₁ ∧ 0 < w₂`
   for EVERY `HuntingtonCAG.Model` via Law A (`lawA_q`).
3. `oed_D_optimal_allocation_half` & `oed_D_optimal_kiefer_wolfowitz_leverage`:
   Exact D-optimal budget split `w₁* = w₂* = 1/2` (`M₁ = M₂ = M/2`) with strict uniqueness,
   plus explicit `F_M⁻¹` achieving Kiefer–Wolfowitz standardized leverage `d(T₁) = d(T₂) = 2`.
4. `oed_c_optimal_gamma_allocation` & `oed_A_optimal_allocation`:
   Exact closed-form Neyman/Cauchy–Schwarz c-optimal allocation for `Var(γ̂_k)`
   (`w₁* = √α₂ / (√α₁ + √α₂)`, matching Theorem 5(3) at `w₁ = w₂ = 1/2` and strictly
   beating equal splitting whenever `α₁ ≠ α₂`), and exact A-optimal allocation for `tr(F_M⁻¹)`.
5. `oed_D_optimal_uniform_p_support`:
   General `p`-parameter D-optimality theorem for arbitrary `p ≥ 1`: for any nonsingular
   `p × p` design sensitivity matrix `G`, `det F_M = M^p (∏ w_j) (∏ α_j) (det G)²` is
   uniquely maximized by uniform allocation `w_j = 1 / p` via weighted AM–GM.
6. `oed_homoscedastic_boundary_optimal`:
   Under constant information weight `α(T) ≡ α₀`, the unique D-optimal observation ages on
   `[T_min, T_max]` are the extreme endpoints `(T_min, T_max)`.
7. `oed_constant_rate_exact_global_opt` & `oed_constant_rate_horizon_capped_opt`:
   Exact closed-form D-optimal observation ages `(T₁*, T₂*)` for constant-exit-rate CTMC
   kinetics (`γ_j ≡ γ > 0`, arbitrary state offset `n = k - k₀ ≥ 1`):
   - Unconstrained / long-horizon (`T_max ≥ ((n+1) + √(n+1))/γ`): unique global optimum
     `T₁* = ((n + 1) - √(n + 1)) / γ`, `T₂* = ((n + 1) + √(n + 1)) / γ` (roots of
     generalized Laguerre polynomial `L₂^{(n-1)}`), proved globally optimal via pure AM–GM
     and `exp` convexity.
   - Horizon-capped (`0 < T_max ≤ ((n+1) + √(n+1))/γ`): unique global optimum on `[0, T_max]`
     hits the upper horizon `T₂* = T_max` with exact quadratic root
     `T₁* = (γ T_max + n + 2 - √((γ T_max + n + 2)² - 4 n γ T_max)) / (2 γ) ∈ (0, T_max)`.
8. `oed_general_model_existence` & `oed_general_model_peak_bracketing`:
   For EVERY general non-homogeneous `HuntingtonCAG.Model`, every `k > k₀`, and every
   `T_max > 0`: existence of a strictly separated D-optimal age pair `0 < T₁* < T₂* ≤ T_max`,
   exact Euler–Lagrange first-order stationarity equations, and the Peak-Bracketing Theorem
   proving every interior optimum must bracket the transient occupancy mode of state `k`
   (`q'_k(T₁*) > 0` pre-peak and `q'_k(T₂*) < 0` post-peak).
-/

open MeasureTheory Filter Topology Set
open scoped BigOperators Matrix

namespace HuntingtonCAG.OptimalDesign

/-! ## Section 1: Multi-Age Fisher Information Matrix & Exact Determinant -/

/-- Exact 2×2 asymptotic Fisher Information Matrix for a 2-age experiment under fixed
total nucleus budget `M`, allocation weights `(w₁, w₂)`, per-nucleus information weights
`(α₁, α₂)`, and conditional residence times `(m₁, m₂)`. -/
def designFIM2 (M w₁ w₂ α₁ α₂ m₁ m₂ : ℝ) : Matrix (Fin 2) (Fin 2) ℝ :=
  !![M * (w₁ * α₁ + w₂ * α₂), -M * (w₁ * α₁ * m₁ + w₂ * α₂ * m₂);
     -M * (w₁ * α₁ * m₁ + w₂ * α₂ * m₂), M * (w₁ * α₁ * m₁ ^ 2 + w₂ * α₂ * m₂ ^ 2)]

/-- Model-specific 2×2 local Fisher Information Matrix at repeat state `k > k₀` using
occupancy weights `α_j = q_{k₀,k}(T_j)` and residence times `m_j = residenceTime m k₀ k T_j`. -/
noncomputable def modelFIM2 (m : HuntingtonCAG.Model) (k0 k : ℕ)
    (M w₁ w₂ T₁ T₂ : ℝ) : Matrix (Fin 2) (Fin 2) ℝ :=
  designFIM2 M w₁ w₂
    (HuntingtonCAG.q m k0 k T₁) (HuntingtonCAG.q m k0 k T₂)
    (HuntingtonCAG.residenceTime m k0 k T₁) (HuntingtonCAG.residenceTime m k0 k T₂)

/-- General `p`-parameter, `K`-support-point design Fisher Information Matrix:
`F_M = M * ∑_{r : Fin K} w_r α_r g_r g_rᵀ = M * Gᵀ diag(w_r α_r) G`. -/
def generalDesignFIM {p K : ℕ} (M : ℝ) (w α : Fin K → ℝ)
    (G : Matrix (Fin K) (Fin p) ℝ) : Matrix (Fin p) (Fin p) ℝ :=
  fun i j => M * ∑ r : Fin K, w r * α r * G r i * G r j

/-- `modelFIM2` coincides identically with `generalDesignFIM` using Theorem 4's `logJacobianBlock`. -/
theorem modelFIM2_eq_generalDesignFIM_logJacobian (m : HuntingtonCAG.Model) (k0 k : ℕ)
    (M w₁ w₂ T₁ T₂ : ℝ) :
    modelFIM2 m k0 k M w₁ w₂ T₁ T₂ =
      generalDesignFIM M ![w₁, w₂]
        ![HuntingtonCAG.q m k0 k T₁, HuntingtonCAG.q m k0 k T₂]
        (HuntingtonCAG.logJacobianBlock m k0 k T₁ T₂) := by
  ext i j
  fin_cases i <;> fin_cases j <;>
    simp [modelFIM2, designFIM2, generalDesignFIM, HuntingtonCAG.logJacobianBlock,
      Fin.sum_univ_two, -mul_eq_mul_left_iff] <;>
    ring

/-- Exact quadratic form of `designFIM2`:
`vᵀ F_M v = M [w₁ α₁ (v₀ - m₁ v₁)² + w₂ α₂ (v₀ - m₂ v₁)²]`. -/
theorem oed_fim2_quad_form (M w₁ w₂ α₁ α₂ m₁ m₂ : ℝ) (v : Fin 2 → ℝ) :
    dotProduct v ((designFIM2 M w₁ w₂ α₁ α₂ m₁ m₂) *ᵥ v) =
      M * (w₁ * α₁ * (v 0 - m₁ * v 1) ^ 2 + w₂ * α₂ * (v 0 - m₂ * v 1) ^ 2) := by
  simp only [dotProduct, Matrix.mulVec, designFIM2, Fin.sum_univ_two, Matrix.of_apply,
    Matrix.cons_val', Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val_fin_one]
  ring

/-- Symmetry (Hermitian property) of `designFIM2`. -/
lemma designFIM2_isHermitian (M w₁ w₂ α₁ α₂ m₁ m₂ : ℝ) :
    (designFIM2 M w₁ w₂ α₁ α₂ m₁ m₂).IsHermitian := by
  ext i j
  fin_cases i <;> fin_cases j <;> simp [designFIM2]

/-- Exact factored D-optimality determinant identity:
`det F_M = M² w₁ w₂ α₁ α₂ (m₂ - m₁)²`. -/
theorem oed_fim2_det_formula (M w₁ w₂ α₁ α₂ m₁ m₂ : ℝ) :
    (designFIM2 M w₁ w₂ α₁ α₂ m₁ m₂).det =
      M ^ 2 * (w₁ * w₂) * (α₁ * α₂) * (m₂ - m₁) ^ 2 := by
  unfold designFIM2
  rw [Matrix.det_fin_two]
  simp only [Matrix.of_apply, Matrix.cons_val', Matrix.cons_val_zero, Matrix.cons_val_one,
    Matrix.cons_val_fin_one]
  ring

/-! ## Section 2: Singularity at Collapsed Designs & Positive-Definiteness Boundary -/

/-- Collapsed-design singularity & non-identifiability theorem:
1. If `T₁ = T₂`, `w₁ = 0`, or `w₂ = 0`, then `det(modelFIM2) = 0`.
2. At any collapsed-age design `T₁ = T₂`, the nonzero sensitivity-null vector
   `v = ![residenceTime m k0 k T₁, 1]` lies in `ker(modelFIM2)`, reflecting exact local
   non-identifiability between `ln λ_{k-1}` and `γ_k`. -/
theorem oed_collapsed_design_singular (m : HuntingtonCAG.Model) (k0 k : ℕ)
    (M w₁ w₂ T₁ T₂ : ℝ) :
    (T₁ = T₂ ∨ w₁ = 0 ∨ w₂ = 0 → (modelFIM2 m k0 k M w₁ w₂ T₁ T₂).det = 0) ∧
    (let v : Fin 2 → ℝ := ![HuntingtonCAG.residenceTime m k0 k T₁, 1]
     v ≠ 0 ∧ modelFIM2 m k0 k M w₁ w₂ T₁ T₁ *ᵥ v = 0) := by
  constructor
  · intro h
    unfold modelFIM2
    rw [oed_fim2_det_formula]
    rcases h with rfl | rfl | rfl <;> ring
  · refine ⟨fun h0 => by have := congrFun h0 1; norm_num at this, ?_⟩
    ext i
    fin_cases i <;>
      simp [modelFIM2, designFIM2, Matrix.mulVec, dotProduct, Fin.sum_univ_two] <;> ring

/-- Complete PSD and PD characterization of `modelFIM2` for EVERY `HuntingtonCAG.Model`:
- `modelFIM2` is always symmetric positive semidefinite for `M ≥ 0, w_j ≥ 0, T_j > 0`;
- `det(modelFIM2) > 0` IF AND ONLY IF `T₁ ≠ T₂ ∧ 0 < w₁ ∧ 0 < w₂`;
- `Matrix.PosDef (modelFIM2)` IF AND ONLY IF `T₁ ≠ T₂ ∧ 0 < w₁ ∧ 0 < w₂`. -/
theorem oed_modelFIM2_posDef_iff (m : HuntingtonCAG.Model) {k0 k : ℕ} (hk : k0 < k)
    {M w₁ w₂ T₁ T₂ : ℝ} (hM : 0 < M) (hw₁ : 0 ≤ w₁) (hw₂ : 0 ≤ w₂)
    (hT₁ : 0 < T₁) (hT₂ : 0 < T₂) :
    (modelFIM2 m k0 k M w₁ w₂ T₁ T₂).PosSemidef ∧
    ((0 < (modelFIM2 m k0 k M w₁ w₂ T₁ T₂).det) ↔ (T₁ ≠ T₂ ∧ 0 < w₁ ∧ 0 < w₂)) ∧
    ((modelFIM2 m k0 k M w₁ w₂ T₁ T₂).PosDef ↔ (T₁ ≠ T₂ ∧ 0 < w₁ ∧ 0 < w₂)) := by
  have hq₁ : 0 < HuntingtonCAG.q m k0 k T₁ := HuntingtonCAG.q_pos m hk.le hT₁
  have hq₂ : 0 < HuntingtonCAG.q m k0 k T₂ := HuntingtonCAG.q_pos m hk.le hT₂
  have hm_ne : T₁ ≠ T₂ →
      HuntingtonCAG.residenceTime m k0 k T₁ ≠ HuntingtonCAG.residenceTime m k0 k T₂ := by
    intro hne
    rcases lt_or_gt_of_ne hne with hlt | hgt
    · exact ((HuntingtonCAG.lawA_q m (k0 := k0) (k := k - 1) (by omega) hT₁ hlt).1 (m.gamma k)).ne
    · exact ((HuntingtonCAG.lawA_q m (k0 := k0) (k := k - 1) (by omega) hT₂ hgt).1 (m.gamma k)).ne'
  have hpsd : (modelFIM2 m k0 k M w₁ w₂ T₁ T₂).PosSemidef := by
    rw [Matrix.posSemidef_iff_dotProduct_mulVec]
    refine ⟨designFIM2_isHermitian _ _ _ _ _ _ _, fun v => ?_⟩
    simp only [star_trivial]
    unfold modelFIM2
    rw [oed_fim2_quad_form]
    positivity
  have hdet_iff : (0 < (modelFIM2 m k0 k M w₁ w₂ T₁ T₂).det) ↔ (T₁ ≠ T₂ ∧ 0 < w₁ ∧ 0 < w₂) := by
    unfold modelFIM2
    rw [oed_fim2_det_formula]
    constructor
    · intro hpos
      refine ⟨?_, ?_, ?_⟩
      · intro heq; subst heq; simp at hpos
      · by_contra hle; have hw10 : w₁ = 0 := le_antisymm (not_lt.mp hle) hw₁
        rw [hw10] at hpos; simp at hpos
      · by_contra hle; have hw20 : w₂ = 0 := le_antisymm (not_lt.mp hle) hw₂
        rw [hw20] at hpos; simp at hpos
    · rintro ⟨hne, hw1p, hw2p⟩
      have hdiff : HuntingtonCAG.residenceTime m k0 k T₂ -
          HuntingtonCAG.residenceTime m k0 k T₁ ≠ 0 := sub_ne_zero.mpr (hm_ne hne).symm
      exact mul_pos (mul_pos (mul_pos (sq_pos_of_pos hM) (mul_pos hw1p hw2p)) (mul_pos hq₁ hq₂))
        (sq_pos_of_ne_zero hdiff)
  refine ⟨hpsd, hdet_iff, ?_⟩
  rw [Matrix.posDef_iff_dotProduct_mulVec]
  constructor
  · intro hpd
    refine ⟨?_, ?_, ?_⟩
    · intro heq; subst heq
      let v : Fin 2 → ℝ := ![HuntingtonCAG.residenceTime m k0 k T₁, 1]
      have hv : v ≠ 0 := fun h0 => by have := congrFun h0 1; norm_num [v] at this
      have hpos := hpd.2 hv
      simp only [star_trivial] at hpos
      unfold modelFIM2 at hpos
      rw [oed_fim2_quad_form] at hpos
      simp [v] at hpos
    · by_contra hle
      have hw10 : w₁ = 0 := le_antisymm (not_lt.mp hle) hw₁
      let v : Fin 2 → ℝ := ![HuntingtonCAG.residenceTime m k0 k T₂, 1]
      have hv : v ≠ 0 := fun h0 => by have := congrFun h0 1; norm_num [v] at this
      have hpos := hpd.2 hv
      simp only [star_trivial] at hpos
      unfold modelFIM2 at hpos
      rw [oed_fim2_quad_form, hw10] at hpos
      simp [v] at hpos
    · by_contra hle
      have hw20 : w₂ = 0 := le_antisymm (not_lt.mp hle) hw₂
      let v : Fin 2 → ℝ := ![HuntingtonCAG.residenceTime m k0 k T₁, 1]
      have hv : v ≠ 0 := fun h0 => by have := congrFun h0 1; norm_num [v] at this
      have hpos := hpd.2 hv
      simp only [star_trivial] at hpos
      unfold modelFIM2 at hpos
      rw [oed_fim2_quad_form, hw20] at hpos
      simp [v] at hpos
  · rintro ⟨hne, hw1p, hw2p⟩
    refine ⟨designFIM2_isHermitian _ _ _ _ _ _ _, fun v hv => ?_⟩
    simp only [star_trivial]
    unfold modelFIM2
    rw [oed_fim2_quad_form]
    have hdiff_ne : HuntingtonCAG.residenceTime m k0 k T₁ ≠
        HuntingtonCAG.residenceTime m k0 k T₂ := hm_ne hne
    have hnn1 : 0 ≤ w₁ * HuntingtonCAG.q m k0 k T₁ *
        (v 0 - HuntingtonCAG.residenceTime m k0 k T₁ * v 1) ^ 2 := by positivity
    have hnn2 : 0 ≤ w₂ * HuntingtonCAG.q m k0 k T₂ *
        (v 0 - HuntingtonCAG.residenceTime m k0 k T₂ * v 1) ^ 2 := by positivity
    have hsum_pos : 0 < w₁ * HuntingtonCAG.q m k0 k T₁ *
        (v 0 - HuntingtonCAG.residenceTime m k0 k T₁ * v 1) ^ 2 +
        w₂ * HuntingtonCAG.q m k0 k T₂ *
        (v 0 - HuntingtonCAG.residenceTime m k0 k T₂ * v 1) ^ 2 := by
      by_contra hle
      have h0 : w₁ * HuntingtonCAG.q m k0 k T₁ *
          (v 0 - HuntingtonCAG.residenceTime m k0 k T₁ * v 1) ^ 2 +
          w₂ * HuntingtonCAG.q m k0 k T₂ *
          (v 0 - HuntingtonCAG.residenceTime m k0 k T₂ * v 1) ^ 2 = 0 :=
        le_antisymm (not_lt.mp hle) (add_nonneg hnn1 hnn2)
      have h1 : w₁ * HuntingtonCAG.q m k0 k T₁ *
          (v 0 - HuntingtonCAG.residenceTime m k0 k T₁ * v 1) ^ 2 = 0 := by linarith
      have h2 : w₂ * HuntingtonCAG.q m k0 k T₂ *
          (v 0 - HuntingtonCAG.residenceTime m k0 k T₂ * v 1) ^ 2 = 0 := by linarith
      have he1 : v 0 - HuntingtonCAG.residenceTime m k0 k T₁ * v 1 = 0 :=
        sq_eq_zero_iff.mp ((mul_eq_zero.mp h1).resolve_left (mul_pos hw1p hq₁).ne')
      have he2 : v 0 - HuntingtonCAG.residenceTime m k0 k T₂ * v 1 = 0 :=
        sq_eq_zero_iff.mp ((mul_eq_zero.mp h2).resolve_left (mul_pos hw2p hq₂).ne')
      have hv1 : v 1 = 0 := by
        have hmul : (HuntingtonCAG.residenceTime m k0 k T₁ -
            HuntingtonCAG.residenceTime m k0 k T₂) * v 1 = 0 := by linarith
        exact (mul_eq_zero.mp hmul).resolve_left (sub_ne_zero.mpr hdiff_ne)
      have hv0 : v 0 = 0 := by rw [hv1, mul_zero, sub_zero] at he1; exact he1
      apply hv
      ext i; fin_cases i <;> assumption
    exact mul_pos hM hsum_pos

/-! ## Section 3: Exact Optimal Budget Allocation (D-, c-, A-Optimality & General-`p`) -/

/-- 2-parameter D-optimality budget theorem:
for any fixed ages with `α₁, α₂ > 0` and `m₁ ≠ m₂`, equal nucleus splitting `w₁ = w₂ = 1/2`
(`M₁ = M₂ = M/2`) uniquely maximizes `det F_M` over all `w₁ + w₂ = 1`. -/
theorem oed_D_optimal_allocation_half {M w₁ w₂ α₁ α₂ m₁ m₂ : ℝ}
    (hM : 0 < M) (hα₁ : 0 < α₁) (hα₂ : 0 < α₂) (hm : m₁ ≠ m₂)
    (hsum : w₁ + w₂ = 1) :
    (designFIM2 M w₁ w₂ α₁ α₂ m₁ m₂).det ≤
      (designFIM2 M (1 / 2) (1 / 2) α₁ α₂ m₁ m₂).det ∧
    ((designFIM2 M w₁ w₂ α₁ α₂ m₁ m₂).det =
      (designFIM2 M (1 / 2) (1 / 2) α₁ α₂ m₁ m₂).det ↔ w₁ = 1 / 2 ∧ w₂ = 1 / 2) := by
  rw [oed_fim2_det_formula, oed_fim2_det_formula]
  have hC : 0 < M ^ 2 * (α₁ * α₂) * (m₂ - m₁) ^ 2 :=
    mul_pos (mul_pos (sq_pos_of_pos hM) (mul_pos hα₁ hα₂)) (sq_pos_of_ne_zero (sub_ne_zero.mpr hm.symm))
  have hsq : w₁ * w₂ = 1 / 4 - (w₁ - 1 / 2) ^ 2 := by
    have hw2 : w₂ = 1 - w₁ := by linarith
    rw [hw2]; ring
  have hle : w₁ * w₂ ≤ (1 / 2 : ℝ) * (1 / 2) := by nlinarith only [hsq, sq_nonneg (w₁ - 1 / 2)]
  constructor
  · nlinarith only [hC, hle]
  · constructor
    · intro heq
      have hw_eq : w₁ * w₂ = (1 / 2 : ℝ) * (1 / 2) := by
        have hmul : (w₁ * w₂) * (M ^ 2 * (α₁ * α₂) * (m₂ - m₁) ^ 2) =
            ((1 / 2 : ℝ) * (1 / 2)) * (M ^ 2 * (α₁ * α₂) * (m₂ - m₁) ^ 2) := by linarith
        exact mul_right_cancel₀ hC.ne' hmul
      have hdiff0 : (w₁ - 1 / 2) ^ 2 = 0 := by linarith only [hsq, hw_eq]
      have hw1 : w₁ = 1 / 2 := by linarith only [sq_eq_zero_iff.mp hdiff0]
      exact ⟨hw1, by linarith only [hsum, hw1]⟩
    · rintro ⟨rfl, rfl⟩; rfl

/-- Explicit inverse `F_M⁻¹` for a nonsingular 2-age design. -/
noncomputable def designFIM2Inv (M w₁ w₂ α₁ α₂ m₁ m₂ : ℝ) : Matrix (Fin 2) (Fin 2) ℝ :=
  let D := M * w₁ * w₂ * α₁ * α₂ * (m₂ - m₁) ^ 2
  !![(w₁ * α₁ * m₁ ^ 2 + w₂ * α₂ * m₂ ^ 2) / D, (w₁ * α₁ * m₁ + w₂ * α₂ * m₂) / D;
     (w₁ * α₁ * m₁ + w₂ * α₂ * m₂) / D, (w₁ * α₁ + w₂ * α₂) / D]

/-- Exact inverse identity and Kiefer–Wolfowitz Equivalence Theorem leverage check:
1. `designFIM2 * designFIM2Inv = 1` whenever `M, w₁, w₂, α₁, α₂ > 0` and `m₁ ≠ m₂`.
2. At the D-optimal split `w₁ = w₂ = 1/2`, the standardized prediction variance (leverage)
   `d(T_j) = M * α_j * g_jᵀ F_M⁻¹ g_j` equals `2` (the parameter dimension `p = 2`) at BOTH
   support points `T₁` and `T₂`! -/
theorem oed_D_optimal_kiefer_wolfowitz_leverage {M w₁ w₂ α₁ α₂ m₁ m₂ : ℝ}
    (hM : 0 < M) (hw₁ : 0 < w₁) (hw₂ : 0 < w₂) (hα₁ : 0 < α₁) (hα₂ : 0 < α₂) (hm : m₁ ≠ m₂) :
    designFIM2 M w₁ w₂ α₁ α₂ m₁ m₂ * designFIM2Inv M w₁ w₂ α₁ α₂ m₁ m₂ = 1 ∧
    (let F_inv := designFIM2Inv M (1 / 2) (1 / 2) α₁ α₂ m₁ m₂
     let g₁ : Fin 2 → ℝ := ![1, -m₁]
     let g₂ : Fin 2 → ℝ := ![1, -m₂]
     M * α₁ * dotProduct g₁ (F_inv *ᵥ g₁) = 2 ∧
     M * α₂ * dotProduct g₂ (F_inv *ᵥ g₂) = 2) := by
  have hdm : m₂ - m₁ ≠ 0 := sub_ne_zero.mpr hm.symm
  have hD : M * w₁ * w₂ * α₁ * α₂ * (m₂ - m₁) ^ 2 ≠ 0 := by positivity
  have hDhalf : M * (1 / 2 : ℝ) * (1 / 2) * α₁ * α₂ * (m₂ - m₁) ^ 2 ≠ 0 := by positivity
  refine ⟨?_, ?_, ?_⟩
  · ext i j
    fin_cases i <;> fin_cases j
    · change (designFIM2 M w₁ w₂ α₁ α₂ m₁ m₂ * designFIM2Inv M w₁ w₂ α₁ α₂ m₁ m₂) 0 0 =
        (1 : Matrix (Fin 2) (Fin 2) ℝ) 0 0
      simp only [Matrix.mul_apply, Fin.sum_univ_two, designFIM2, designFIM2Inv, Matrix.one_apply_eq,
        Matrix.of_apply, Matrix.cons_val', Matrix.cons_val_zero, Matrix.cons_val_one,
        Matrix.cons_val_fin_one]
      field_simp [hD]; ring
    · change (designFIM2 M w₁ w₂ α₁ α₂ m₁ m₂ * designFIM2Inv M w₁ w₂ α₁ α₂ m₁ m₂) 0 1 =
        (1 : Matrix (Fin 2) (Fin 2) ℝ) 0 1
      have h01 : (0 : Fin 2) ≠ 1 := by decide
      simp only [Matrix.mul_apply, Fin.sum_univ_two, designFIM2, designFIM2Inv,
        Matrix.one_apply_ne h01, Matrix.of_apply, Matrix.cons_val', Matrix.cons_val_zero,
        Matrix.cons_val_one, Matrix.cons_val_fin_one]
      field_simp [hD]; ring
    · change (designFIM2 M w₁ w₂ α₁ α₂ m₁ m₂ * designFIM2Inv M w₁ w₂ α₁ α₂ m₁ m₂) 1 0 =
        (1 : Matrix (Fin 2) (Fin 2) ℝ) 1 0
      have h10 : (1 : Fin 2) ≠ 0 := by decide
      simp only [Matrix.mul_apply, Fin.sum_univ_two, designFIM2, designFIM2Inv,
        Matrix.one_apply_ne h10, Matrix.of_apply, Matrix.cons_val', Matrix.cons_val_zero,
        Matrix.cons_val_one, Matrix.cons_val_fin_one]
      field_simp [hD]; ring
    · change (designFIM2 M w₁ w₂ α₁ α₂ m₁ m₂ * designFIM2Inv M w₁ w₂ α₁ α₂ m₁ m₂) 1 1 =
        (1 : Matrix (Fin 2) (Fin 2) ℝ) 1 1
      simp only [Matrix.mul_apply, Fin.sum_univ_two, designFIM2, designFIM2Inv, Matrix.one_apply_eq,
        Matrix.of_apply, Matrix.cons_val', Matrix.cons_val_zero, Matrix.cons_val_one,
        Matrix.cons_val_fin_one]
      field_simp [hD]; ring
  · simp only [dotProduct, Matrix.mulVec, designFIM2Inv, Fin.sum_univ_two, Matrix.of_apply,
      Matrix.cons_val', Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val_fin_one]
    field_simp [hDhalf]; ring
  · simp only [dotProduct, Matrix.mulVec, designFIM2Inv, Fin.sum_univ_two, Matrix.of_apply,
      Matrix.cons_val', Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val_fin_one]
    field_simp [hDhalf]; ring

/-- Exact c-optimality budget theorem for minimizing asymptotic variance of `γ̂_k`
(`(F_M⁻¹)_{1,1}`, generalizing Theorem 5(3) of `main.tex` to arbitrary splits `w₁ + w₂ = 1`):
1. `(F_M⁻¹)_{1,1} = (1 / (M (m₂ - m₁)²)) * (1 / (w₁ α₁) + 1 / (w₂ α₂))`.
2. By Cauchy–Schwarz, `(F_M⁻¹)_{1,1} ≥ (α₁^{-1/2} + α₂^{-1/2})² / (M (m₂ - m₁)²)`.
3. Equality holds IF AND ONLY IF the Neyman inverse-sqrt allocation
   `w₁ = √α₂ / (√α₁ + √α₂)` and `w₂ = √α₁ / (√α₁ + √α₂)` is used! -/
theorem oed_c_optimal_gamma_allocation {M w₁ w₂ α₁ α₂ m₁ m₂ : ℝ}
    (hM : 0 < M) (hw₁ : 0 < w₁) (hw₂ : 0 < w₂) (hα₁ : 0 < α₁) (hα₂ : 0 < α₂) (hm : m₁ ≠ m₂)
    (hsum : w₁ + w₂ = 1) :
    let varGam := designFIM2Inv M w₁ w₂ α₁ α₂ m₁ m₂ 1 1
    let w1Star := Real.sqrt α₂ / (Real.sqrt α₁ + Real.sqrt α₂)
    let w2Star := Real.sqrt α₁ / (Real.sqrt α₁ + Real.sqrt α₂)
    varGam = (1 / (M * (m₂ - m₁) ^ 2)) * (1 / (w₁ * α₁) + 1 / (w₂ * α₂)) ∧
    w1Star + w2Star = 1 ∧ 0 < w1Star ∧ 0 < w2Star ∧
    designFIM2Inv M w1Star w2Star α₁ α₂ m₁ m₂ 1 1 ≤ varGam ∧
    (designFIM2Inv M w1Star w2Star α₁ α₂ m₁ m₂ 1 1 = varGam ↔ w₁ = w1Star ∧ w₂ = w2Star) := by
  intro varGam w1Star w2Star
  have hdm : m₂ - m₁ ≠ 0 := sub_ne_zero.mpr hm.symm
  have hs1 : 0 < Real.sqrt α₁ := Real.sqrt_pos.mpr hα₁
  have hs2 : 0 < Real.sqrt α₂ := Real.sqrt_pos.mpr hα₂
  have hs_sum : 0 < Real.sqrt α₁ + Real.sqrt α₂ := add_pos hs1 hs2
  have hw1s_pos : 0 < w1Star := div_pos hs2 hs_sum
  have hw2s_pos : 0 < w2Star := div_pos hs1 hs_sum
  have hsum_star : w1Star + w2Star = 1 := by
    dsimp [w1Star, w2Star]; field_simp [hs_sum.ne']; ring
  have hvar_eq : ∀ u₁ u₂ : ℝ, 0 < u₁ → 0 < u₂ →
      designFIM2Inv M u₁ u₂ α₁ α₂ m₁ m₂ 1 1 =
      (1 / (M * (m₂ - m₁) ^ 2)) * (1 / (u₁ * α₁) + 1 / (u₂ * α₂)) := by
    intro u₁ u₂ hu₁ hu₂
    simp only [designFIM2Inv, Matrix.of_apply, Matrix.cons_val',
      Matrix.cons_val_one, Matrix.cons_val_fin_one]
    have hD : M * u₁ * u₂ * α₁ * α₂ * (m₂ - m₁) ^ 2 ≠ 0 := by positivity
    field_simp [hD, hM.ne', hdm, hu₁.ne', hu₂.ne', hα₁.ne', hα₂.ne']
    ring
  have hstar_val : 1 / (w1Star * α₁) + 1 / (w2Star * α₂) =
      (Real.sqrt α₁ + Real.sqrt α₂) ^ 2 / (α₁ * α₂) := by
    dsimp [w1Star, w2Star]
    have hsq1 : Real.sqrt α₁ ^ 2 = α₁ := Real.sq_sqrt hα₁.le
    have hsq2 : Real.sqrt α₂ ^ 2 = α₂ := Real.sq_sqrt hα₂.le
    field_simp [hs1.ne', hs2.ne', hs_sum.ne', hα₁.ne', hα₂.ne']
    set s₁ := Real.sqrt α₁
    set s₂ := Real.sqrt α₂
    rw [← hsq1, ← hsq2]
    ring
  -- Exact Cauchy-Schwarz difference identity
  have hcs_id : (1 / (w₁ * α₁) + 1 / (w₂ * α₂)) -
      (Real.sqrt α₁ + Real.sqrt α₂) ^ 2 / (α₁ * α₂) =
      (w₂ * Real.sqrt α₂ - w₁ * Real.sqrt α₁) ^ 2 / (w₁ * w₂ * α₁ * α₂) := by
    have hsq1 : Real.sqrt α₁ ^ 2 = α₁ := Real.sq_sqrt hα₁.le
    have hsq2 : Real.sqrt α₂ ^ 2 = α₂ := Real.sq_sqrt hα₂.le
    field_simp [hw₁.ne', hw₂.ne', hα₁.ne', hα₂.ne']
    have h1 : (w₂ * α₂ + w₁ * α₁) * (w₁ + w₂) - (Real.sqrt α₁ + Real.sqrt α₂) ^ 2 * (w₁ * w₂) =
        (w₂ * Real.sqrt α₂ - w₁ * Real.sqrt α₁) ^ 2 := by
      set s₁ := Real.sqrt α₁
      set s₂ := Real.sqrt α₂
      rw [← hsq1, ← hsq2]; ring
    rw [hsum, mul_one] at h1
    linarith only [h1]
  have hpref : 0 < 1 / (M * (m₂ - m₁) ^ 2) := by positivity
  refine ⟨hvar_eq w₁ w₂ hw₁ hw₂, hsum_star, hw1s_pos, hw2s_pos, ?_, ?_⟩
  · dsimp only [varGam]
    rw [hvar_eq w1Star w2Star hw1s_pos hw2s_pos, hvar_eq w₁ w₂ hw₁ hw₂, hstar_val]
    have hnn : 0 ≤ (w₂ * Real.sqrt α₂ - w₁ * Real.sqrt α₁) ^ 2 / (w₁ * w₂ * α₁ * α₂) := by
      positivity
    nlinarith only [hpref, hcs_id, hnn]
  · dsimp only [varGam]
    rw [hvar_eq w1Star w2Star hw1s_pos hw2s_pos, hvar_eq w₁ w₂ hw₁ hw₂, hstar_val]
    constructor
    · intro heq
      have h0 : (w₂ * Real.sqrt α₂ - w₁ * Real.sqrt α₁) ^ 2 / (w₁ * w₂ * α₁ * α₂) = 0 := by
        have hEq2 := mul_left_cancel₀ hpref.ne' heq
        linarith only [hcs_id, hEq2]
      have hden : w₁ * w₂ * α₁ * α₂ ≠ 0 := by positivity
      have hnum : w₂ * Real.sqrt α₂ - w₁ * Real.sqrt α₁ = 0 :=
        sq_eq_zero_iff.mp ((div_eq_zero_iff.mp h0).resolve_right hden)
      have hw1_eq : w₁ = w1Star := by
        dsimp [w1Star]
        rw [eq_div_iff hs_sum.ne']
        linear_combination Real.sqrt α₂ * hsum - hnum
      exact ⟨hw1_eq, by linarith only [hsum, hsum_star, hw1_eq]⟩
    · rintro ⟨rfl, rfl⟩; rw [hstar_val]

/-- Exact A-optimality budget theorem for minimizing `tr(F_M⁻¹) = Var(ln λ̂_{k-1}) + Var(γ̂_k)`:
`tr(F_M⁻¹) = (1 / (M (m₂ - m₁)²)) * ((1 + m₂²) / (w₁ α₁) + (1 + m₁²) / (w₂ α₂))`,
uniquely minimized by `w₁* = √c₁ / (√c₁ + √c₂)` where `c₁ = (1 + m₂²)/α₁`, `c₂ = (1 + m₁²)/α₂`. -/
theorem oed_A_optimal_allocation {M w₁ w₂ α₁ α₂ m₁ m₂ : ℝ}
    (hM : 0 < M) (hw₁ : 0 < w₁) (hw₂ : 0 < w₂) (hα₁ : 0 < α₁) (hα₂ : 0 < α₂) (hm : m₁ ≠ m₂)
    (hsum : w₁ + w₂ = 1) :
    let c₁ := (1 + m₂ ^ 2) / α₁
    let c₂ := (1 + m₁ ^ 2) / α₂
    let w1Star := Real.sqrt c₁ / (Real.sqrt c₁ + Real.sqrt c₂)
    let w2Star := Real.sqrt c₂ / (Real.sqrt c₁ + Real.sqrt c₂)
    Matrix.trace (designFIM2Inv M w₁ w₂ α₁ α₂ m₁ m₂) =
      (1 / (M * (m₂ - m₁) ^ 2)) * (c₁ / w₁ + c₂ / w₂) ∧
    w1Star + w2Star = 1 ∧ 0 < w1Star ∧ 0 < w2Star ∧
    Matrix.trace (designFIM2Inv M w1Star w2Star α₁ α₂ m₁ m₂) ≤
      Matrix.trace (designFIM2Inv M w₁ w₂ α₁ α₂ m₁ m₂) ∧
    (Matrix.trace (designFIM2Inv M w1Star w2Star α₁ α₂ m₁ m₂) =
      Matrix.trace (designFIM2Inv M w₁ w₂ α₁ α₂ m₁ m₂) ↔ w₁ = w1Star ∧ w₂ = w2Star) := by
  intro c₁ c₂ w1Star w2Star
  have hdm : m₂ - m₁ ≠ 0 := sub_ne_zero.mpr hm.symm
  have hc₁ : 0 < c₁ := div_pos (by positivity) hα₁
  have hc₂ : 0 < c₂ := div_pos (by positivity) hα₂
  have hs1 : 0 < Real.sqrt c₁ := Real.sqrt_pos.mpr hc₁
  have hs2 : 0 < Real.sqrt c₂ := Real.sqrt_pos.mpr hc₂
  have hs_sum : 0 < Real.sqrt c₁ + Real.sqrt c₂ := add_pos hs1 hs2
  have hw1s : 0 < w1Star := div_pos hs1 hs_sum
  have hw2s : 0 < w2Star := div_pos hs2 hs_sum
  have hsum_star : w1Star + w2Star = 1 := by
    dsimp [w1Star, w2Star]; field_simp [hs_sum.ne']
  have htr_eq : ∀ u₁ u₂ : ℝ, 0 < u₁ → 0 < u₂ →
      Matrix.trace (designFIM2Inv M u₁ u₂ α₁ α₂ m₁ m₂) =
      (1 / (M * (m₂ - m₁) ^ 2)) * (c₁ / u₁ + c₂ / u₂) := by
    intro u₁ u₂ hu₁ hu₂
    simp only [Matrix.trace, Matrix.diag, Fin.sum_univ_two, designFIM2Inv, Matrix.of_apply,
      Matrix.cons_val', Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val_fin_one, c₁, c₂]
    have hD : M * u₁ * u₂ * α₁ * α₂ * (m₂ - m₁) ^ 2 ≠ 0 := by positivity
    field_simp [hD, hM.ne', hdm, hu₁.ne', hu₂.ne', hα₁.ne', hα₂.ne']
    ring
  have hstar_val : c₁ / w1Star + c₂ / w2Star = (Real.sqrt c₁ + Real.sqrt c₂) ^ 2 := by
    dsimp [w1Star, w2Star]
    have hsq1 : Real.sqrt c₁ ^ 2 = c₁ := Real.sq_sqrt hc₁.le
    have hsq2 : Real.sqrt c₂ ^ 2 = c₂ := Real.sq_sqrt hc₂.le
    field_simp [hs1.ne', hs2.ne', hs_sum.ne']
    set s₁ := Real.sqrt c₁
    set s₂ := Real.sqrt c₂
    rw [← hsq1, ← hsq2]; ring
  have hcs_id : (c₁ / w₁ + c₂ / w₂) - (Real.sqrt c₁ + Real.sqrt c₂) ^ 2 =
      (w₂ * Real.sqrt c₁ - w₁ * Real.sqrt c₂) ^ 2 / (w₁ * w₂) := by
    have hsq1 : Real.sqrt c₁ ^ 2 = c₁ := Real.sq_sqrt hc₁.le
    have hsq2 : Real.sqrt c₂ ^ 2 = c₂ := Real.sq_sqrt hc₂.le
    field_simp [hw₁.ne', hw₂.ne']
    have h1 : (c₁ * w₂ + c₂ * w₁) * (w₁ + w₂) - (Real.sqrt c₁ + Real.sqrt c₂) ^ 2 * (w₁ * w₂) =
        (w₂ * Real.sqrt c₁ - w₁ * Real.sqrt c₂) ^ 2 := by
      set s₁ := Real.sqrt c₁
      set s₂ := Real.sqrt c₂
      rw [← hsq1, ← hsq2]; ring
    rw [hsum, mul_one] at h1
    linarith only [h1]
  have hpref : 0 < 1 / (M * (m₂ - m₁) ^ 2) := by positivity
  refine ⟨htr_eq w₁ w₂ hw₁ hw₂, hsum_star, hw1s, hw2s, ?_, ?_⟩
  · rw [htr_eq w1Star w2Star hw1s hw2s, htr_eq w₁ w₂ hw₁ hw₂, hstar_val]
    have hnn : 0 ≤ (w₂ * Real.sqrt c₁ - w₁ * Real.sqrt c₂) ^ 2 / (w₁ * w₂) := by positivity
    nlinarith only [hpref, hcs_id, hnn]
  · rw [htr_eq w1Star w2Star hw1s hw2s, htr_eq w₁ w₂ hw₁ hw₂, hstar_val]
    constructor
    · intro heq
      have h0 : (w₂ * Real.sqrt c₁ - w₁ * Real.sqrt c₂) ^ 2 / (w₁ * w₂) = 0 := by
        have hEq2 := mul_left_cancel₀ hpref.ne' heq
        linarith only [hcs_id, hEq2]
      have hnum : w₂ * Real.sqrt c₁ - w₁ * Real.sqrt c₂ = 0 :=
        sq_eq_zero_iff.mp ((div_eq_zero_iff.mp h0).resolve_right (mul_pos hw₁ hw₂).ne')
      have hw1_eq : w₁ = w1Star := by
        dsimp [w1Star]; rw [eq_div_iff hs_sum.ne']; linear_combination Real.sqrt c₁ * hsum - hnum
      exact ⟨hw1_eq, by linarith only [hsum, hsum_star, hw1_eq]⟩
    · rintro ⟨rfl, rfl⟩; rw [hstar_val]

/-- General `p`-parameter D-optimality uniform budget allocation theorem (arbitrary `p ≥ 1`):
for any nonsingular `p × p` sensitivity matrix `G` (`G.det ≠ 0`), budget `M > 0`, positive
weights `α : Fin p → ℝ`, and probability allocation `w : Fin p → ℝ` (`w ≥ 0`, `∑ w = 1`):
1. `det (generalDesignFIM M w α G) = M^p * (∏ w) * (∏ α) * (det G)²`,
2. `det (generalDesignFIM M w α G) ≤ det (generalDesignFIM M (fun _ => 1/p) α G)`,
3. equality holds IF AND ONLY IF `w` is uniform (`∀ i, w i = 1 / p`). -/
theorem oed_D_optimal_uniform_p_support {p : ℕ} (hp : 0 < p) {M : ℝ} (hM : 0 < M)
    (w α : Fin p → ℝ) (hw : ∀ i, 0 ≤ w i) (hsum : ∑ i : Fin p, w i = 1)
    (hα : ∀ i, 0 < α i) (G : Matrix (Fin p) (Fin p) ℝ) (hG : G.det ≠ 0) :
    (generalDesignFIM M w α G).det =
      M ^ p * (∏ i : Fin p, w i) * (∏ i : Fin p, α i) * (G.det) ^ 2 ∧
    (generalDesignFIM M w α G).det ≤
      (generalDesignFIM M (fun _ => 1 / (p : ℝ)) α G).det ∧
    ((generalDesignFIM M w α G).det =
      (generalDesignFIM M (fun _ => 1 / (p : ℝ)) α G).det ↔
      ∀ i : Fin p, w i = 1 / (p : ℝ)) := by
  have hdet_eq : ∀ u : Fin p → ℝ, (generalDesignFIM M u α G).det =
      M ^ p * (∏ i : Fin p, u i) * (∏ i : Fin p, α i) * (G.det) ^ 2 := by
    intro u
    have hmat : generalDesignFIM M u α G =
        G.transpose * Matrix.diagonal (fun r => M * u r * α r) * G := by
      ext i j
      simp only [generalDesignFIM, Matrix.mul_apply, Matrix.transpose_apply,
        Matrix.diagonal_apply, Finset.mul_sum]
      have hinner : ∀ k : Fin p,
          (∑ x : Fin p, G x i * (if x = k then M * u x * α x else 0)) * G k j =
          M * (u k * α k * G k i * G k j) := by
        intro k
        rw [Finset.sum_eq_single k]
        · simp; ring
        · intro x _ hne; simp [hne]
        · intro hmem; exact absurd (Finset.mem_univ k) hmem
      simp_rw [hinner]
    rw [hmat, Matrix.det_mul, Matrix.det_mul, Matrix.det_transpose, Matrix.det_diagonal]
    have hprod : ∏ r : Fin p, M * u r * α r =
        M ^ p * (∏ r : Fin p, u r) * (∏ r : Fin p, α r) := by
      simp only [Finset.prod_mul_distrib, Finset.prod_const, Finset.card_univ, Fintype.card_fin]
    rw [hprod]; ring
  have hp_pos : (0 : ℝ) < (p : ℝ) := Nat.cast_pos.mpr hp
  have hC_pos : 0 < M ^ p * (∏ i : Fin p, α i) * (G.det) ^ 2 :=
    mul_pos (mul_pos (pow_pos hM p) (Finset.prod_pos fun i _ => hα i)) (sq_pos_of_ne_zero hG)
  -- Elementary AM-GM via exp: w_i / (1/p) ≤ exp(p w_i - 1), equality iff p w_i = 1
  have hamgm : ∏ i : Fin p, w i ≤ (1 / (p : ℝ)) ^ p := by
    have hstep : ∀ i : Fin p, p * w i ≤ Real.exp (p * w i - 1) := fun i => by
      have := Real.add_one_le_exp ((p : ℝ) * w i - 1); linarith
    have hprod_le : ∏ i : Fin p, (p : ℝ) * w i ≤ ∏ i : Fin p, Real.exp ((p : ℝ) * w i - 1) :=
      Finset.prod_le_prod (fun i _ => mul_nonneg hp_pos.le (hw i)) (fun i _ => hstep i)
    rw [Finset.prod_mul_distrib, Finset.prod_const, Finset.card_univ, Fintype.card_fin,
      ← Real.exp_sum] at hprod_le
    have hsum_zero : ∑ i : Fin p, ((p : ℝ) * w i - 1) = 0 := by
      rw [Finset.sum_sub_distrib, ← Finset.mul_sum, hsum, mul_one,
        Finset.sum_const, Finset.card_univ, Fintype.card_fin, nsmul_eq_mul, mul_one, sub_self]
    rw [hsum_zero, Real.exp_zero] at hprod_le
    have hpp : 0 < (p : ℝ) ^ p := pow_pos hp_pos p
    rw [one_div, inv_pow, ← one_div, le_div_iff₀ hpp]
    linarith only [hprod_le]
  have hunif_prod : ∏ _i : Fin p, (1 / (p : ℝ)) = (1 / (p : ℝ)) ^ p := by
    rw [Finset.prod_const, Finset.card_univ, Fintype.card_fin]
  refine ⟨hdet_eq w, ?_, ?_⟩
  · rw [hdet_eq w, hdet_eq (fun _ => 1 / (p : ℝ)), hunif_prod]
    nlinarith only [hC_pos, hamgm]
  · rw [hdet_eq w, hdet_eq (fun _ => 1 / (p : ℝ)), hunif_prod]
    constructor
    · intro heq
      have hpeq : ∏ i : Fin p, w i = (1 / (p : ℝ)) ^ p := by
        have hmul : (∏ i : Fin p, w i) * (M ^ p * (∏ i : Fin p, α i) * (G.det) ^ 2) =
            (1 / (p : ℝ)) ^ p * (M ^ p * (∏ i : Fin p, α i) * (G.det) ^ 2) := by linarith
        exact mul_right_cancel₀ hC_pos.ne' hmul
      have hprod_one : ∏ i : Fin p, (p : ℝ) * w i = 1 := by
        rw [Finset.prod_mul_distrib, Finset.prod_const, Finset.card_univ, Fintype.card_fin, hpeq,
          one_div, inv_pow, mul_inv_cancel₀ (pow_pos hp_pos p).ne']
      have hpos_w : ∀ i : Fin p, 0 < w i := by
        intro i
        by_contra hle
        have h0 : w i = 0 := le_antisymm (not_lt.mp hle) (hw i)
        have hzero : ∏ j : Fin p, (p : ℝ) * w j = 0 :=
          Finset.prod_eq_zero (Finset.mem_univ i) (by simp [h0])
        linarith
      intro i
      by_contra hne
      have hstrict : (p : ℝ) * w i < Real.exp ((p : ℝ) * w i - 1) := by
        have hne0 : (p : ℝ) * w i - 1 ≠ 0 := by
          intro h0; apply hne
          rw [eq_div_iff hp_pos.ne']; linarith
        have := Real.add_one_lt_exp hne0; linarith
      have hrest_le : ∏ j ∈ Finset.univ.erase i, (p : ℝ) * w j ≤
          ∏ j ∈ Finset.univ.erase i, Real.exp ((p : ℝ) * w j - 1) :=
        Finset.prod_le_prod (fun j _ => mul_nonneg hp_pos.le (hw j))
          (fun j _ => by have := Real.add_one_le_exp ((p : ℝ) * w j - 1); linarith)
      have hrest_pos : 0 < ∏ j ∈ Finset.univ.erase i, (p : ℝ) * w j :=
        Finset.prod_pos fun j _ => mul_pos hp_pos (hpos_w j)
      have hprod_lt : ∏ j : Fin p, (p : ℝ) * w j < ∏ j : Fin p, Real.exp ((p : ℝ) * w j - 1) := by
        rw [← Finset.mul_prod_erase _ _ (Finset.mem_univ i),
            ← Finset.mul_prod_erase _ _ (Finset.mem_univ i)]
        calc (p : ℝ) * w i * ∏ j ∈ Finset.univ.erase i, (p : ℝ) * w j
            < Real.exp ((p : ℝ) * w i - 1) * ∏ j ∈ Finset.univ.erase i, (p : ℝ) * w j :=
              mul_lt_mul_of_pos_right hstrict hrest_pos
          _ ≤ Real.exp ((p : ℝ) * w i - 1) * ∏ j ∈ Finset.univ.erase i, Real.exp ((p : ℝ) * w j - 1) :=
              mul_le_mul_of_nonneg_left hrest_le (Real.exp_pos _).le
      rw [← Real.exp_sum] at hprod_lt
      have hsum_zero : ∑ j : Fin p, ((p : ℝ) * w j - 1) = 0 := by
        rw [Finset.sum_sub_distrib, ← Finset.mul_sum, hsum, mul_one,
          Finset.sum_const, Finset.card_univ, Fintype.card_fin, nsmul_eq_mul, mul_one, sub_self]
      rw [hsum_zero, Real.exp_zero, hprod_one] at hprod_lt
      exact lt_irrefl _ hprod_lt
    · intro hall
      have hw_fn : w = fun _ => 1 / (p : ℝ) := funext hall
      rw [hw_fn, hunif_prod]

/-! ## Section 4: Exact Optimal Observation Ages `(T₁*, T₂*)` on `[0, T_max]` -/

/-- Homoscedastic boundary optimality theorem:
when the information weight `α(T) ≡ α₀ > 0` is constant across ages on `[T_min, T_max]`
(`0 < T_min < T_max`), the unique D-optimal age pair is the extreme boundary `(T_min, T_max)`. -/
theorem oed_homoscedastic_boundary_optimal (m : HuntingtonCAG.Model) {k0 k : ℕ} (hk : k0 < k)
    {M α0 Tmin Tmax T₁ T₂ : ℝ} (hM : 0 < M) (hα0 : 0 < α0)
    (hTmin : 0 < Tmin) (hT1_lo : Tmin ≤ T₁) (hT12 : T₁ ≤ T₂) (hT2_hi : T₂ ≤ Tmax) :
    (designFIM2 M (1 / 2) (1 / 2) α0 α0
      (HuntingtonCAG.residenceTime m k0 k T₁) (HuntingtonCAG.residenceTime m k0 k T₂)).det ≤
    (designFIM2 M (1 / 2) (1 / 2) α0 α0
      (HuntingtonCAG.residenceTime m k0 k Tmin) (HuntingtonCAG.residenceTime m k0 k Tmax)).det ∧
    ((designFIM2 M (1 / 2) (1 / 2) α0 α0
      (HuntingtonCAG.residenceTime m k0 k T₁) (HuntingtonCAG.residenceTime m k0 k T₂)).det =
     (designFIM2 M (1 / 2) (1 / 2) α0 α0
      (HuntingtonCAG.residenceTime m k0 k Tmin) (HuntingtonCAG.residenceTime m k0 k Tmax)).det ↔
      T₁ = Tmin ∧ T₂ = Tmax) := by
  have hm_mono : ∀ a b, 0 < a → a < b →
      HuntingtonCAG.residenceTime m k0 k a < HuntingtonCAG.residenceTime m k0 k b :=
    fun a b ha hab =>
      (HuntingtonCAG.lawA_q m (k0 := k0) (k := k - 1) (by omega) ha hab).1 (m.gamma k)
  have hm_le : ∀ a b, 0 < a → a ≤ b →
      HuntingtonCAG.residenceTime m k0 k a ≤ HuntingtonCAG.residenceTime m k0 k b := by
    intro a b ha hab
    rcases eq_or_lt_of_le hab with rfl | hlt
    · exact le_rfl
    · exact (hm_mono a b ha hlt).le
  have h1 : HuntingtonCAG.residenceTime m k0 k Tmin ≤ HuntingtonCAG.residenceTime m k0 k T₁ :=
    hm_le Tmin T₁ hTmin hT1_lo
  have h2 : HuntingtonCAG.residenceTime m k0 k T₁ ≤ HuntingtonCAG.residenceTime m k0 k T₂ :=
    hm_le T₁ T₂ (lt_of_lt_of_le hTmin hT1_lo) hT12
  have h3 : HuntingtonCAG.residenceTime m k0 k T₂ ≤ HuntingtonCAG.residenceTime m k0 k Tmax :=
    hm_le T₂ Tmax (lt_of_lt_of_le hTmin (le_trans hT1_lo hT12)) hT2_hi
  have hdiff_le : HuntingtonCAG.residenceTime m k0 k T₂ - HuntingtonCAG.residenceTime m k0 k T₁ ≤
      HuntingtonCAG.residenceTime m k0 k Tmax - HuntingtonCAG.residenceTime m k0 k Tmin := by
    linarith
  have hdiff_nn : 0 ≤ HuntingtonCAG.residenceTime m k0 k T₂ -
      HuntingtonCAG.residenceTime m k0 k T₁ := sub_nonneg.mpr h2
  have hC : 0 < M ^ 2 * ((1 / 2 : ℝ) * (1 / 2)) * (α0 * α0) := by positivity
  rw [oed_fim2_det_formula, oed_fim2_det_formula]
  constructor
  · have hsq_le : (HuntingtonCAG.residenceTime m k0 k T₂ -
        HuntingtonCAG.residenceTime m k0 k T₁) ^ 2 ≤
        (HuntingtonCAG.residenceTime m k0 k Tmax -
        HuntingtonCAG.residenceTime m k0 k Tmin) ^ 2 := by nlinarith
    exact mul_le_mul_of_nonneg_left hsq_le hC.le
  · constructor
    · intro heq
      have hsq_eq : (HuntingtonCAG.residenceTime m k0 k T₂ -
          HuntingtonCAG.residenceTime m k0 k T₁) ^ 2 =
          (HuntingtonCAG.residenceTime m k0 k Tmax -
          HuntingtonCAG.residenceTime m k0 k Tmin) ^ 2 :=
        mul_left_cancel₀ hC.ne' heq
      have hdeq : HuntingtonCAG.residenceTime m k0 k T₂ - HuntingtonCAG.residenceTime m k0 k T₁ =
          HuntingtonCAG.residenceTime m k0 k Tmax - HuntingtonCAG.residenceTime m k0 k Tmin := by
        nlinarith
      have he1 : HuntingtonCAG.residenceTime m k0 k T₁ =
          HuntingtonCAG.residenceTime m k0 k Tmin := by linarith
      have he2 : HuntingtonCAG.residenceTime m k0 k T₂ =
          HuntingtonCAG.residenceTime m k0 k Tmax := by linarith
      constructor
      · rcases eq_or_lt_of_le hT1_lo with h | hlt
        · exact h.symm
        · exact absurd he1 (hm_mono Tmin T₁ hTmin hlt).ne'
      · rcases eq_or_lt_of_le hT2_hi with h | hlt
        · exact h
        · exact absurd he2 (hm_mono T₂ Tmax (lt_of_lt_of_le hTmin (le_trans hT1_lo hT12)) hlt).ne
    · rintro ⟨rfl, rfl⟩; rfl

/-- Dimensionless constant-rate D-optimality kernel `Ψ_n(x, y) = x^n y^n e^{-(x+y)} (y - x)²`. -/
noncomputable def laguerreDetKernel (n : ℕ) (x y : ℝ) : ℝ :=
  x ^ n * y ^ n * Real.exp (-(x + y)) * (y - x) ^ 2

/-- Elementary AM–GM upper bound for `u^n (1 - u)` on `[0, 1]` (`n ≥ 1`):
`u^n (1 - u) ≤ n^n / (n + 1)^{n+1}`, with equality IF AND ONLY IF `u = n / (n + 1)`. -/
lemma pow_mul_one_sub_le {n : ℕ} (hn : 1 ≤ n) {u : ℝ} (hu0 : 0 ≤ u) (hu1 : u ≤ 1) :
    u ^ n * (1 - u) ≤ (n : ℝ) ^ n / ((n + 1 : ℕ) : ℝ) ^ (n + 1) ∧
    (u ^ n * (1 - u) = (n : ℝ) ^ n / ((n + 1 : ℕ) : ℝ) ^ (n + 1) ↔
      u = (n : ℝ) / ((n + 1 : ℕ) : ℝ)) := by
  have hn_pos : (0 : ℝ) < (n : ℝ) := Nat.cast_pos.mpr (by omega)
  have hn1_pos : (0 : ℝ) < ((n + 1 : ℕ) : ℝ) := Nat.cast_pos.mpr (Nat.succ_pos n)
  have hn1_cast : ((n + 1 : ℕ) : ℝ) = (n : ℝ) + 1 := by push_cast; rfl
  -- Use x ≤ exp(x - 1) on a = (n+1)u/n and b = (n+1)(1-u)
  let a : ℝ := ((n + 1 : ℕ) : ℝ) * u / (n : ℝ)
  let b : ℝ := ((n + 1 : ℕ) : ℝ) * (1 - u)
  have ha_nn : 0 ≤ a := by dsimp [a]; positivity
  have hb_nn : 0 ≤ b := by dsimp [b]; nlinarith
  have ha_exp : a ≤ Real.exp (a - 1) := by have := Real.add_one_le_exp (a - 1); linarith
  have hb_exp : b ≤ Real.exp (b - 1) := by have := Real.add_one_le_exp (b - 1); linarith
  have hsum_ab : (n : ℝ) * (a - 1) + (b - 1) = 0 := by
    dsimp [a, b]; rw [hn1_cast]; field_simp [hn_pos.ne']; ring
  have hprod_le : a ^ n * b ≤ 1 := by
    have h1 : a ^ n ≤ Real.exp (a - 1) ^ n := pow_le_pow_left₀ ha_nn ha_exp n
    have h2 : a ^ n * b ≤ Real.exp (a - 1) ^ n * Real.exp (b - 1) :=
      mul_le_mul h1 hb_exp hb_nn (pow_nonneg (Real.exp_pos _).le n)
    rw [← Real.exp_nat_mul, ← Real.exp_add, hsum_ab, Real.exp_zero] at h2
    exact h2
  have hab_id : a ^ n * b = u ^ n * (1 - u) * (((n + 1 : ℕ) : ℝ) ^ (n + 1) / (n : ℝ) ^ n) := by
    dsimp [a, b]
    rw [div_pow, mul_pow, pow_succ]
    field_simp [hn_pos.ne']
  have hle : u ^ n * (1 - u) ≤ (n : ℝ) ^ n / ((n + 1 : ℕ) : ℝ) ^ (n + 1) := by
    rw [hab_id] at hprod_le
    rw [le_div_iff₀ (pow_pos hn1_pos (n + 1))]
    have hmul := mul_le_mul_of_nonneg_right hprod_le (pow_pos hn_pos n).le
    rw [one_mul] at hmul
    have hcancel : u ^ n * (1 - u) * (((n + 1 : ℕ) : ℝ) ^ (n + 1) / (n : ℝ) ^ n) * (n : ℝ) ^ n =
        u ^ n * (1 - u) * ((n + 1 : ℕ) : ℝ) ^ (n + 1) := by
      field_simp [(pow_pos hn_pos n).ne']
    linarith only [hmul, hcancel]
  refine ⟨hle, ?_⟩
  constructor
  · intro heq
    have hab1 : a ^ n * b = 1 := by
      rw [hab_id, heq]
      field_simp [(pow_pos hn_pos n).ne', (pow_pos hn1_pos (n + 1)).ne']
    have ha_pos : 0 < a := by
      by_contra h0; have ha0 : a = 0 := le_antisymm (not_lt.mp h0) ha_nn
      rw [ha0, zero_pow (by omega), zero_mul] at hab1; linarith
    by_contra hne
    have hb_ne1 : b - 1 ≠ 0 := by
      intro hb1; apply hne
      have hb_eq1 : b = 1 := by linarith
      dsimp [b] at hb_eq1
      rw [hn1_cast] at hb_eq1
      rw [eq_div_iff hn1_pos.ne', hn1_cast]; linarith
    have hb_lt : b < Real.exp (b - 1) := by have := Real.add_one_lt_exp hb_ne1; linarith
    have h1 : a ^ n ≤ Real.exp (a - 1) ^ n := pow_le_pow_left₀ ha_nn ha_exp n
    have hlt : a ^ n * b < Real.exp (a - 1) ^ n * Real.exp (b - 1) :=
      calc a ^ n * b < a ^ n * Real.exp (b - 1) := mul_lt_mul_of_pos_left hb_lt (pow_pos ha_pos n)
        _ ≤ Real.exp (a - 1) ^ n * Real.exp (b - 1) := mul_le_mul_of_nonneg_right h1 (Real.exp_pos _).le
    rw [← Real.exp_nat_mul, ← Real.exp_add, hsum_ab, Real.exp_zero, hab1] at hlt
    exact lt_irrefl _ hlt
  · intro rfl
    have h1 : 1 - (n : ℝ) / ((n + 1 : ℕ) : ℝ) = 1 / ((n + 1 : ℕ) : ℝ) := by
      rw [hn1_cast]; field_simp [hn1_pos.ne']; linarith
    rw [h1, div_pow, pow_succ]
    field_simp [(pow_pos hn1_pos n).ne', hn1_pos.ne']

/-- Exact unconstrained global maximum of `laguerreDetKernel n x y = x^n y^n e^{-(x+y)} (y - x)²`:
uniquely maximized on `0 ≤ x ≤ y` at the generalized Laguerre roots
`x* = (n + 1) - √(n + 1)`, `y* = (n + 1) + √(n + 1)`! -/
theorem laguerreDetKernel_global_max {n : ℕ} (hn : 1 ≤ n) {x y : ℝ}
    (hx : 0 ≤ x) (hxy : x ≤ y) :
    let xStar : ℝ := (n + 1 : ℝ) - Real.sqrt (n + 1 : ℝ)
    let yStar : ℝ := (n + 1 : ℝ) + Real.sqrt (n + 1 : ℝ)
    0 < xStar ∧ xStar < yStar ∧
    laguerreDetKernel n x y ≤ laguerreDetKernel n xStar yStar ∧
    (laguerreDetKernel n x y = laguerreDetKernel n xStar yStar ↔ x = xStar ∧ y = yStar) := by
  intro xStar yStar
  have hn1_pos : (0 : ℝ) < (n + 1 : ℝ) := by positivity
  have hn1_gt1 : (1 : ℝ) < (n + 1 : ℝ) := by
    have : (1 : ℝ) ≤ (n : ℝ) := Nat.one_le_cast.mpr hn
    linarith
  have hsqrt_pos : 0 < Real.sqrt (n + 1 : ℝ) := Real.sqrt_pos.mpr hn1_pos
  have hsqrt_sq : Real.sqrt (n + 1 : ℝ) ^ 2 = (n + 1 : ℝ) := Real.sq_sqrt hn1_pos.le
  have hsqrt_lt : Real.sqrt (n + 1 : ℝ) < (n + 1 : ℝ) := by
    nlinarith [hsqrt_sq, hn1_gt1]
  have hxStar_pos : 0 < xStar := sub_pos.mpr hsqrt_lt
  have hxyStar : xStar < yStar := by dsimp [xStar, yStar]; linarith
  -- Evaluate laguerreDetKernel at (x*, y*)
  have hsum_star : xStar + yStar = 2 * ((n + 1 : ℝ)) := by dsimp [xStar, yStar]; ring
  have hdiff_star : (yStar - xStar) ^ 2 = 4 * (n + 1 : ℝ) := by
    dsimp [xStar, yStar]; nlinarith [hsqrt_sq]
  have hprod_star : xStar * yStar = (n : ℝ) * (n + 1 : ℝ) := by
    dsimp [xStar, yStar]; nlinarith [hsqrt_sq]
  have hval_star : laguerreDetKernel n xStar yStar =
      (n : ℝ) ^ n * (n + 1 : ℝ) ^ (n + 1) * 4 * Real.exp (-(2 * (n + 1 : ℝ))) := by
    unfold laguerreDetKernel
    rw [← mul_pow, hprod_star, hsum_star, hdiff_star, mul_pow, pow_succ]
    ring
  have hval_star_pos : 0 < laguerreDetKernel n xStar yStar := by
    rw [hval_star]; positivity
  -- Split case s = x + y = 0 vs s > 0
  have hle_and_iff : laguerreDetKernel n x y ≤ laguerreDetKernel n xStar yStar ∧
      (laguerreDetKernel n x y = laguerreDetKernel n xStar yStar ↔ x = xStar ∧ y = yStar) := by
    by_cases hs0 : x + y = 0
    · have hx0 : x = 0 := by linarith
      have hy0 : y = 0 := by linarith
      subst hx0; subst hy0
      have hzero : laguerreDetKernel n 0 0 = 0 := by unfold laguerreDetKernel; simp
      rw [hzero]
      refine ⟨hval_star_pos.le, ?_⟩
      constructor
      · intro h; linarith
      · rintro ⟨h, _⟩; linarith
    · have hs_pos : 0 < x + y := lt_of_le_of_ne (by linarith) (Ne.symm hs0)
      let s : ℝ := x + y
      let u : ℝ := 4 * x * y / s ^ 2
      have hy_nn : 0 ≤ y := le_trans hx hxy
      have hu0 : 0 ≤ u := div_nonneg (mul_nonneg (mul_nonneg (by norm_num) hx) hy_nn) (sq_nonneg s)
      have hu1 : u ≤ 1 := by
        dsimp only [u]
        rw [div_le_one (sq_pos_of_pos hs_pos)]
        change 4 * x * y ≤ (x + y) ^ 2
        nlinarith only [sq_nonneg (y - x)]
      -- Rewrite laguerreDetKernel n x y = (s^{2n+2} e^{-s} / 4^n) * u^n (1 - u)
      have hfactor : laguerreDetKernel n x y =
          (s ^ (2 * n + 2) * Real.exp (-s) / 4 ^ n) * (u ^ n * (1 - u)) := by
        unfold laguerreDetKernel
        have h1u : 1 - u = (y - x) ^ 2 / s ^ 2 := by
          dsimp only [u, s]; field_simp [hs_pos.ne']; ring
        have hun : u ^ n = 4 ^ n * x ^ n * y ^ n / s ^ (2 * n) := by
          dsimp only [u]
          rw [div_pow, mul_pow, mul_pow, ← pow_mul]
        rw [h1u, hun]
        have hs_pow : s ^ (2 * n + 2) = s ^ (2 * n) * s ^ 2 := by rw [pow_add]
        rw [hs_pow]
        have h4 : (4 : ℝ) ^ n ≠ 0 := by positivity
        have hs2n : s ^ (2 * n) ≠ 0 := (pow_pos hs_pos _).ne'
        have hs2 : s ^ 2 ≠ 0 := (sq_pos_of_pos hs_pos).ne'
        have hs_ne : s ≠ 0 := hs_pos.ne'
        have hxy_eq : x + y = s := rfl
        rw [hxy_eq]
        field_simp [h4, hs2n, hs2, hs_ne]
      -- Step 1: u^n (1 - u) ≤ n^n / (n + 1)^{n + 1}
      have hbound_u := pow_mul_one_sub_le hn hu0 hu1
      -- Step 2: s^{2n+2} e^{-s} ≤ (2n+2)^{2n+2} e^{-(2n+2)}
      let S0 : ℝ := 2 * (n + 1 : ℝ)
      have hS0_pos : 0 < S0 := by dsimp [S0]; positivity
      have h2n2_eq : ((2 * n + 2 : ℕ) : ℝ) = S0 := by dsimp [S0]; push_cast; ring
      have hs_exp : s / S0 ≤ Real.exp (s / S0 - 1) := by
        have := Real.add_one_le_exp (s / S0 - 1); linarith
      have hs_bound : s ^ (2 * n + 2) * Real.exp (-s) ≤ S0 ^ (2 * n + 2) * Real.exp (-S0) := by
        have hpow : (s / S0) ^ (2 * n + 2) ≤ Real.exp (s / S0 - 1) ^ (2 * n + 2) :=
          pow_le_pow_left₀ (div_nonneg hs_pos.le hS0_pos.le) hs_exp (2 * n + 2)
        rw [div_pow, ← Real.exp_nat_mul, h2n2_eq] at hpow
        have hexp_eq : S0 * (s / S0 - 1) = s - S0 := by field_simp [hS0_pos.ne']
        rw [hexp_eq] at hpow
        have hmul := mul_le_mul_of_nonneg_right hpow (mul_pos (pow_pos hS0_pos (2 * n + 2))
          (Real.exp_pos (-s))).le
        have hLHS : s ^ (2 * n + 2) / S0 ^ (2 * n + 2) *
            (S0 ^ (2 * n + 2) * Real.exp (-s)) = s ^ (2 * n + 2) * Real.exp (-s) := by
          field_simp [(pow_pos hS0_pos (2 * n + 2)).ne']
        have hRHS : Real.exp (s - S0) * (S0 ^ (2 * n + 2) * Real.exp (-s)) =
            S0 ^ (2 * n + 2) * Real.exp (-S0) := by
          have : Real.exp (s - S0) * Real.exp (-s) = Real.exp (-S0) := by
            rw [← Real.exp_add]; congr 1; ring
          calc Real.exp (s - S0) * (S0 ^ (2 * n + 2) * Real.exp (-s))
              = S0 ^ (2 * n + 2) * (Real.exp (s - S0) * Real.exp (-s)) := by ring
            _ = S0 ^ (2 * n + 2) * Real.exp (-S0) := by rw [this]
        linarith only [hmul, hLHS, hRHS]
      -- Product of the two upper bounds equals laguerreDetKernel n xStar yStar!
      have hmax_id : (S0 ^ (2 * n + 2) * Real.exp (-S0) / 4 ^ n) *
          ((n : ℝ) ^ n / ((n + 1 : ℕ) : ℝ) ^ (n + 1)) = laguerreDetKernel n xStar yStar := by
        rw [hval_star]
        have hS0_pow : S0 ^ (2 * n + 2) = 4 ^ n * 4 * (n + 1 : ℝ) ^ (2 * n + 2) := by
          dsimp [S0]
          rw [mul_pow]
          have h2pow : (2 : ℝ) ^ (2 * n + 2) = 4 ^ n * 4 := by
            rw [pow_add, pow_mul]; norm_num
          rw [h2pow]
        have hcast : ((n + 1 : ℕ) : ℝ) = (n + 1 : ℝ) := by push_cast; rfl
        rw [hS0_pow, hcast]
        have hsplit : (n + 1 : ℝ) ^ (2 * n + 2) = (n + 1 : ℝ) ^ (n + 1) * (n + 1 : ℝ) ^ (n + 1) := by
          rw [← pow_add]; congr 1; omega
        rw [hsplit]
        dsimp only [S0]
        have h4 : (4 : ℝ) ^ n ≠ 0 := by positivity
        have hn1p : (n + 1 : ℝ) ^ (n + 1) ≠ 0 := by positivity
        field_simp [h4, hn1p]
      have hB_nn : 0 ≤ u ^ n * (1 - u) := mul_nonneg (pow_nonneg hu0 n) (sub_nonneg.mpr hu1)
      have hA_le : s ^ (2 * n + 2) * Real.exp (-s) / 4 ^ n ≤
          S0 ^ (2 * n + 2) * Real.exp (-S0) / 4 ^ n :=
        div_le_div_of_nonneg_right hs_bound (by positivity)
      have hle : laguerreDetKernel n x y ≤ laguerreDetKernel n xStar yStar := by
        rw [hfactor, ← hmax_id]
        exact mul_le_mul hA_le hbound_u.1 hB_nn (by positivity)
      refine ⟨hle, ?_⟩
      constructor
      · intro heq
        rw [hfactor, ← hmax_id] at heq
        have hA_pos : 0 < s ^ (2 * n + 2) * Real.exp (-s) / 4 ^ n := by positivity
        have hB_max_pos : 0 < (n : ℝ) ^ n / ((n + 1 : ℕ) : ℝ) ^ (n + 1) := by
          have : (0 : ℝ) < (n : ℝ) := Nat.cast_pos.mpr (by omega)
          positivity
        -- Force BOTH inequalities to be equalities
        have hB_eq : u ^ n * (1 - u) = (n : ℝ) ^ n / ((n + 1 : ℕ) : ℝ) ^ (n + 1) := by
          by_contra hne
          have hlt : u ^ n * (1 - u) < (n : ℝ) ^ n / ((n + 1 : ℕ) : ℝ) ^ (n + 1) :=
            lt_of_le_of_ne hbound_u.1 hne
          have hprod_lt : (s ^ (2 * n + 2) * Real.exp (-s) / 4 ^ n) * (u ^ n * (1 - u)) <
              (S0 ^ (2 * n + 2) * Real.exp (-S0) / 4 ^ n) *
              ((n : ℝ) ^ n / ((n + 1 : ℕ) : ℝ) ^ (n + 1)) :=
            calc (s ^ (2 * n + 2) * Real.exp (-s) / 4 ^ n) * (u ^ n * (1 - u))
                < (s ^ (2 * n + 2) * Real.exp (-s) / 4 ^ n) *
                    ((n : ℝ) ^ n / ((n + 1 : ℕ) : ℝ) ^ (n + 1)) := mul_lt_mul_of_pos_left hlt hA_pos
              _ ≤ (S0 ^ (2 * n + 2) * Real.exp (-S0) / 4 ^ n) *
                    ((n : ℝ) ^ n / ((n + 1 : ℕ) : ℝ) ^ (n + 1)) :=
                  mul_le_mul_of_nonneg_right hA_le hB_max_pos.le
          linarith only [heq, hprod_lt]
        have hA_eq : s ^ (2 * n + 2) * Real.exp (-s) = S0 ^ (2 * n + 2) * Real.exp (-S0) := by
          have heq' : (s ^ (2 * n + 2) * Real.exp (-s) / 4 ^ n) *
              ((n : ℝ) ^ n / ((n + 1 : ℕ) : ℝ) ^ (n + 1)) =
              (S0 ^ (2 * n + 2) * Real.exp (-S0) / 4 ^ n) *
              ((n : ℝ) ^ n / ((n + 1 : ℕ) : ℝ) ^ (n + 1)) := by
            rwa [hB_eq] at heq
          have h1 : s ^ (2 * n + 2) * Real.exp (-s) / 4 ^ n =
              S0 ^ (2 * n + 2) * Real.exp (-S0) / 4 ^ n :=
            mul_right_cancel₀ hB_max_pos.ne' heq'
          exact (div_left_inj' (by positivity : (4 : ℝ) ^ n ≠ 0)).mp h1
        have hu_eq : u = (n : ℝ) / ((n + 1 : ℕ) : ℝ) := hbound_u.2.mp hB_eq
        have hs_eq : s = S0 := by
          by_contra hne
          have hne0 : s / S0 - 1 ≠ 0 := by
            intro h0; apply hne
            exact (div_eq_one_iff_eq hS0_pos.ne').mp (by linarith only [h0] : s / S0 = 1)
          have hlt : s / S0 < Real.exp (s / S0 - 1) := by
            have := Real.add_one_lt_exp hne0; linarith only [this]
          have hpow_lt : (s / S0) ^ (2 * n + 2) < Real.exp (s / S0 - 1) ^ (2 * n + 2) :=
            pow_lt_pow_left₀ hlt (div_nonneg hs_pos.le hS0_pos.le) (by omega)
          rw [div_pow, ← Real.exp_nat_mul, h2n2_eq] at hpow_lt
          have hexp_eq : S0 * (s / S0 - 1) = s - S0 := by field_simp [hS0_pos.ne']
          rw [hexp_eq] at hpow_lt
          have hmul := mul_lt_mul_of_pos_right hpow_lt
            (mul_pos (pow_pos hS0_pos (2 * n + 2)) (Real.exp_pos (-s)))
          have hLHS : s ^ (2 * n + 2) / S0 ^ (2 * n + 2) *
              (S0 ^ (2 * n + 2) * Real.exp (-s)) = s ^ (2 * n + 2) * Real.exp (-s) := by
            field_simp [(pow_pos hS0_pos (2 * n + 2)).ne']
          have hRHS : Real.exp (s - S0) * (S0 ^ (2 * n + 2) * Real.exp (-s)) =
              S0 ^ (2 * n + 2) * Real.exp (-S0) := by
            have : Real.exp (s - S0) * Real.exp (-s) = Real.exp (-S0) := by
              rw [← Real.exp_add]; congr 1; ring
            calc Real.exp (s - S0) * (S0 ^ (2 * n + 2) * Real.exp (-s))
                = S0 ^ (2 * n + 2) * (Real.exp (s - S0) * Real.exp (-s)) := by ring
              _ = S0 ^ (2 * n + 2) * Real.exp (-S0) := by rw [this]
          linarith only [hmul, hLHS, hRHS, hA_eq]
        -- Recover x = xStar, y = yStar from x + y = 2(n+1) and (y - x)² = 4(n+1)
        have hcast : ((n + 1 : ℕ) : ℝ) = (n + 1 : ℝ) := by push_cast; rfl
        have hdiff_sq : (y - x) ^ 2 = 4 * (n + 1 : ℝ) := by
          have h1u : 1 - u = (y - x) ^ 2 / s ^ 2 := by
            dsimp only [u, s]; field_simp [hs_pos.ne']; ring
          rw [hu_eq, hcast, hs_eq] at h1u
          have hS02 : S0 ^ 2 = 4 * (n + 1 : ℝ) ^ 2 := by dsimp [S0]; ring
          rw [hS02] at h1u
          have hsub : 1 - (n : ℝ) / (n + 1 : ℝ) = 1 / (n + 1 : ℝ) := by
            field_simp [hn1_pos.ne']; ring
          rw [hsub] at h1u
          have hmul4 : (y - x) ^ 2 = (1 / (n + 1 : ℝ)) * (4 * (n + 1 : ℝ) ^ 2) := by
            have hden : 4 * (n + 1 : ℝ) ^ 2 ≠ 0 := by positivity
            exact ((eq_div_iff hden).mp h1u).symm
          rw [hmul4]; field_simp [hn1_pos.ne']
        have hdiff_eq : y - x = 2 * Real.sqrt (n + 1 : ℝ) := by
          have hsq : (y - x) ^ 2 = (2 * Real.sqrt (n + 1 : ℝ)) ^ 2 := by
            rw [hdiff_sq, mul_pow, hsqrt_sq]; ring
          have hprod0 : ((y - x) - 2 * Real.sqrt (n + 1 : ℝ)) *
              ((y - x) + 2 * Real.sqrt (n + 1 : ℝ)) = 0 := by linarith only [hsq]
          have hsum_pos2 : 0 < (y - x) + 2 * Real.sqrt (n + 1 : ℝ) := by
            linarith only [sub_nonneg.mpr hxy, hsqrt_pos]
          have hsub0 := (mul_eq_zero.mp hprod0).resolve_right hsum_pos2.ne'
          linarith only [hsub0]
        have hs_eq' : x + y = 2 * (n + 1 : ℝ) := hs_eq
        dsimp only [xStar, yStar]
        constructor <;> linarith only [hs_eq', hdiff_eq]
      · rintro ⟨rfl, rfl⟩; rfl
  exact ⟨hxStar_pos, hxyStar, hle_and_iff⟩

/-- Constant-rate CTMC exact global D-optimal observation ages theorem:
for any `m : Model`, `k > k0` (`n := k - k0 ≥ 1`), constant exit rate `γ_j ≡ γ > 0` on
`[k0, k]`, and budget `M > 0`:
1. `det (modelFIM2 m k0 k M (1/2) (1/2) T₁ T₂) = C * laguerreDetKernel n (γ T₁) (γ T₂)`
   with explicit constant `C > 0` independent of `(T₁, T₂)`;
2. The UNIQUE globally D-optimal observation age pair over all `0 < T₁ ≤ T₂` (and on
   `[0, T_max]` whenever `T_max ≥ ((n + 1) + √(n + 1)) / γ`) is
   `T₁* = ((n + 1) - √(n + 1)) / γ`, `T₂* = ((n + 1) + √(n + 1)) / γ`! -/
theorem oed_constant_rate_exact_global_opt (m : HuntingtonCAG.Model) {k0 k : ℕ} (hk : k0 < k)
    {γ M : ℝ} (hconst : ∀ j, k0 ≤ j → j ≤ k → m.gamma j = γ) (hM : 0 < M) :
    let n : ℕ := k - k0
    let T1Star : ℝ := ((n + 1 : ℝ) - Real.sqrt (n + 1 : ℝ)) / γ
    let T2Star : ℝ := ((n + 1 : ℝ) + Real.sqrt (n + 1 : ℝ)) / γ
    0 < γ ∧ 0 < T1Star ∧ T1Star < T2Star ∧
    (∀ T₁ T₂ : ℝ, 0 < T₁ → T₁ ≤ T₂ →
      (modelFIM2 m k0 k M (1 / 2) (1 / 2) T₁ T₂).det ≤
        (modelFIM2 m k0 k M (1 / 2) (1 / 2) T1Star T2Star).det ∧
      ((modelFIM2 m k0 k M (1 / 2) (1 / 2) T₁ T₂).det =
        (modelFIM2 m k0 k M (1 / 2) (1 / 2) T1Star T2Star).det ↔
        T₁ = T1Star ∧ T₂ = T2Star)) := by
  intro n T1Star T2Star
  have hγ_pos : 0 < γ := by rw [← hconst k0 le_rfl hk.le]; exact m.gamma_pos k0
  have hn : 1 ≤ n := by dsimp [n]; omega
  -- Exact closed form of q m k0 k T under constant γ on [k0, k]
  let m' : HuntingtonCAG.Model :=
    ⟨fun j => if k0 ≤ j ∧ j ≤ k then m.lam j else γ / 2,
     fun j => if k0 ≤ j ∧ j ≤ k then m.mu j else γ / 2,
     fun j => by split_ifs; exact m.lam_pos j; exact half_pos hγ_pos,
     fun j => by split_ifs; exact m.mu_nonneg j; exact (half_pos hγ_pos).le⟩
  have hm'_gam : ∀ j, k0 ≤ j → m'.gamma j = γ + 0 * ((j - k0 : ℕ) : ℝ) := fun j hj => by
    simp only [HuntingtonCAG.Model.gamma, m', zero_mul, add_zero]
    by_cases hle : j ≤ k
    · simp only [hj, hle, and_self, ↓reduceIte]; exact hconst j hj hle
    · simp only [hj, hle, and_false, ↓reduceIte]; ring
  let P : ℝ := (∏ j ∈ Finset.Ico k0 k, m.lam j) / (n.factorial : ℝ)
  have hP_pos : 0 < P := div_pos (Finset.prod_pos fun j _ => m.lam_pos j)
    (Nat.cast_pos.mpr (Nat.factorial_pos n))
  have hq_form : ∀ T : ℝ, HuntingtonCAG.q m k0 k T = P * T ^ n * Real.exp (-γ * T) := by
    intro T
    have hcongr : HuntingtonCAG.q m k0 k T = HuntingtonCAG.q m' k0 k T :=
      HuntingtonCAG.q_congr_rates
        (fun j h1 h2 => by simp [m', h1, h2.le])
        (fun j h1 h2 => by simp [HuntingtonCAG.Model.gamma, m', h1, h2]) T
    rw [hcongr, HuntingtonCAG.q_affine_gamma m' hm'_gam le_rfl hk.le T]
    have hprod : ∏ j ∈ Finset.Ico k0 k, m'.lam j = ∏ j ∈ Finset.Ico k0 k, m.lam j :=
      Finset.prod_congr rfl fun j hj => by
        rw [Finset.mem_Ico] at hj; simp [m', hj.1, hj.2.le]
    simp only [Nat.sub_self, Nat.cast_zero, mul_zero, add_zero, HuntingtonCAG.affineStep,
      ↓reduceIte, hprod]
    dsimp [P, n]; ring
  let C : ℝ := M ^ 2 * (1 / 4 : ℝ) * P ^ 2 / (((n + 1 : ℕ) : ℝ) ^ 2 * γ ^ (2 * n + 2))
  have hC_pos : 0 < C := by
    have hn1 : (0 : ℝ) < ((n + 1 : ℕ) : ℝ) := Nat.cast_pos.mpr (Nat.succ_pos n)
    positivity
  have hdet_factor : ∀ T₁ T₂ : ℝ, 0 < T₁ → 0 < T₂ →
      (modelFIM2 m k0 k M (1 / 2) (1 / 2) T₁ T₂).det =
        C * laguerreDetKernel n (γ * T₁) (γ * T₂) := by
    intro T₁ T₂ hT₁ hT₂
    unfold modelFIM2
    rw [oed_fim2_det_formula, hq_form T₁, hq_form T₂,
      HuntingtonCAG.theorem4_3a_constant_rate_residence_time m hk hconst hT₁,
      HuntingtonCAG.theorem4_3a_constant_rate_residence_time m hk hconst hT₂]
    unfold laguerreDetKernel
    have hexp : Real.exp (-γ * T₁) * Real.exp (-γ * T₂) = Real.exp (-(γ * T₁ + γ * T₂)) := by
      rw [← Real.exp_add]; congr 1; ring
    have hγpow : γ ^ (2 * n + 2) = γ ^ n * γ ^ n * γ ^ 2 := by
      rw [← pow_add, ← pow_add]; congr 1; omega
    have hn1_ne : ((n + 1 : ℕ) : ℝ) ≠ 0 := Nat.cast_ne_zero.mpr (Nat.succ_ne_zero n)
    dsimp only [C, n]
    rw [mul_pow, mul_pow, hγpow]
    have hdiff : γ * T₂ - γ * T₁ = γ * (T₂ - T₁) := by ring
    rw [hdiff, mul_pow]
    have hγn : γ ^ n ≠ 0 := (pow_pos hγ_pos n).ne'
    have hγ2 : γ ^ 2 ≠ 0 := (sq_pos_of_pos hγ_pos).ne'
    rw [← hexp]
    field_simp [hn1_ne, hγn, hγ2]
    ring
  have hbase := laguerreDetKernel_global_max hn
    (x := (n + 1 : ℝ) - Real.sqrt (n + 1 : ℝ)) (y := (n + 1 : ℝ) + Real.sqrt (n + 1 : ℝ))
  have hxStar_pos : 0 < (n + 1 : ℝ) - Real.sqrt (n + 1 : ℝ) := by
    have hn1_gt1 : (1 : ℝ) < (n + 1 : ℝ) := by
      have : (1 : ℝ) ≤ (n : ℝ) := Nat.one_le_cast.mpr hn; linarith
    have hsq : Real.sqrt (n + 1 : ℝ) ^ 2 = (n + 1 : ℝ) := Real.sq_sqrt (by linarith)
    nlinarith [Real.sqrt_pos.mpr (by linarith : (0 : ℝ) < (n + 1 : ℝ))]
  have hT1Star_pos : 0 < T1Star := div_pos hxStar_pos hγ_pos
  have hT12Star : T1Star < T2Star := by
    dsimp [T1Star, T2Star]
    exact div_lt_div_of_pos_right (by linarith [Real.sqrt_pos.mpr (by positivity : (0 : ℝ) < (n + 1 : ℝ))]) hγ_pos
  have hT2Star_pos : 0 < T2Star := lt_trans hT1Star_pos hT12Star
  refine ⟨hγ_pos, hT1Star_pos, hT12Star, fun T₁ T₂ hT₁ hT12 => ?_⟩
  have hT₂ : 0 < T₂ := lt_of_lt_of_le hT₁ hT12
  rw [hdet_factor T₁ T₂ hT₁ hT₂, hdet_factor T1Star T2Star hT1Star_pos hT2Star_pos]
  have hmul1 : γ * T1Star = (n + 1 : ℝ) - Real.sqrt (n + 1 : ℝ) :=
    mul_div_cancel₀ _ hγ_pos.ne'
  have hmul2 : γ * T2Star = (n + 1 : ℝ) + Real.sqrt (n + 1 : ℝ) :=
    mul_div_cancel₀ _ hγ_pos.ne'
  rw [hmul1, hmul2]
  have hmax := laguerreDetKernel_global_max hn
    (mul_pos hγ_pos hT₁).le (mul_le_mul_of_nonneg_left hT12 hγ_pos.le)
  constructor
  · exact mul_le_mul_of_nonneg_left hmax.2.2.1 hC_pos.le
  · constructor
    · intro heq
      have hkeq := mul_left_cancel₀ hC_pos.ne' heq
      rcases hmax.2.2.2.mp hkeq with ⟨hx_eq, hy_eq⟩
      exact ⟨by rw [← hmul1] at hx_eq; exact mul_left_cancel₀ hγ_pos.ne' hx_eq,
             by rw [← hmul2] at hy_eq; exact mul_left_cancel₀ hγ_pos.ne' hy_eq⟩
    · rintro ⟨rfl, rfl⟩; rw [hmul1, hmul2]

/-- Exact horizon-capped first-stage optimal root `x*(Y)` for fixed upper age `Y = γ T₂ > 0`:
`x*(Y) = ((Y + n + 2) - √((Y + n + 2)² - 4 n Y)) / 2`. -/
noncomputable def horizonOptX (n : ℕ) (Y : ℝ) : ℝ :=
  ((Y + (n : ℝ) + 2) - Real.sqrt ((Y + (n : ℝ) + 2) ^ 2 - 4 * (n : ℝ) * Y)) / 2

/-- Exact horizon-capped optimal age theorem for constant-rate CTMC kinetics (`n ≥ 1`, `Y > 0`):
1. For any fixed upper dimensionless age `Y > 0`, `x*(Y) ∈ (0, Y)` is the UNIQUE maximizer of
   `x ↦ laguerreDetKernel n x Y` on `[0, Y]`, satisfying `n / x* - 1 - 2 / (Y - x*) = 0`.
2. Whenever `0 < Y ≤ (n + 1) + √(n + 1)` (horizon-capped regime), the optimal profile value
   `Y ↦ laguerreDetKernel n (x*(Y)) Y` is strictly increasing on `(0, Y_max]`, so on `[0, T_max]`
   with `γ T_max ≤ (n + 1) + √(n + 1)` the UNIQUE global D-optimal design hits the horizon cap:
   `T₂* = T_max` and `T₁* = horizonOptX n (γ T_max) / γ`! -/
theorem oed_constant_rate_horizon_capped_opt {n : ℕ} (hn : 1 ≤ n) {Ymax : ℝ}
    (hYmax_pos : 0 < Ymax) (hYmax_le : Ymax ≤ (n + 1 : ℝ) + Real.sqrt (n + 1 : ℝ)) :
    (∀ Y > 0,
      let xs := horizonOptX n Y
      0 < xs ∧ xs < Y ∧
      (n : ℝ) / xs - 1 - 2 / (Y - xs) = 0 ∧
      (∀ x ∈ Set.Icc (0 : ℝ) Y,
        laguerreDetKernel n x Y ≤ laguerreDetKernel n xs Y ∧
        (laguerreDetKernel n x Y = laguerreDetKernel n xs Y ↔ x = xs))) ∧
    (∀ x y : ℝ, 0 ≤ x → x ≤ y → y ≤ Ymax →
      laguerreDetKernel n x y ≤ laguerreDetKernel n (horizonOptX n Ymax) Ymax ∧
      (laguerreDetKernel n x y = laguerreDetKernel n (horizonOptX n Ymax) Ymax ↔
        x = horizonOptX n Ymax ∧ y = Ymax)) := by
  have hn_pos : (0 : ℝ) < (n : ℝ) := Nat.cast_pos.mpr (by omega)
  have hdisc_pos : ∀ Y > 0, 0 < (Y + (n : ℝ) + 2) ^ 2 - 4 * (n : ℝ) * Y := fun Y hY => by
    have : (Y + (n : ℝ) + 2) ^ 2 - 4 * (n : ℝ) * Y = (Y - (n : ℝ)) ^ 2 + 4 * Y + 4 * (n : ℝ) + 4 := by
      ring
    rw [this]; positivity
  -- Part 1: Exact unique maximizer x*(Y) for any fixed Y > 0
  have hpart1 : ∀ Y > 0,
      let xs := horizonOptX n Y
      0 < xs ∧ xs < Y ∧
      (n : ℝ) / xs - 1 - 2 / (Y - xs) = 0 ∧
      (∀ x ∈ Set.Icc (0 : ℝ) Y,
        laguerreDetKernel n x Y ≤ laguerreDetKernel n xs Y ∧
        (laguerreDetKernel n x Y = laguerreDetKernel n xs Y ↔ x = xs)) := by
    intro Y hY
    dsimp only
    let B : ℝ := Y + (n : ℝ) + 2
    let Δ : ℝ := B ^ 2 - 4 * (n : ℝ) * Y
    have hΔ_pos : 0 < Δ := hdisc_pos Y hY
    have hsΔ_pos : 0 < Real.sqrt Δ := Real.sqrt_pos.mpr hΔ_pos
    have hsΔ_sq : Real.sqrt Δ ^ 2 = Δ := Real.sq_sqrt hΔ_pos.le
    let xs := horizonOptX n Y
    have hxs_def : xs = (B - Real.sqrt Δ) / 2 := rfl
    have hquad : xs ^ 2 - B * xs + (n : ℝ) * Y = 0 := by
      rw [hxs_def]; nlinarith [hsΔ_sq]
    have hxs_pos : 0 < xs := by
      have hlt : Real.sqrt Δ < B := by nlinarith [hsΔ_sq, mul_pos hn_pos hY]
      rw [hxs_def]; linarith
    have hxs_lt : xs < Y := by
      -- (2Y - B)² = (Y - n - 2)², while Δ = (Y - n - 2)² + 8Y > (2Y - B)²
      have hgt : B - 2 * Y < Real.sqrt Δ := by
        have hdiff : Δ - (B - 2 * Y) ^ 2 = 8 * Y := by dsimp [Δ, B]; ring
        nlinarith [hsΔ_sq, hdiff]
      rw [hxs_def]; linarith
    have hstat : (n : ℝ) / xs - 1 - 2 / (Y - xs) = 0 := by
      have hYx : Y - xs ≠ 0 := (sub_pos.mpr hxs_lt).ne'
      field_simp [hxs_pos.ne', hYx]
      dsimp [B] at hquad; linarith
    -- Show f(x) = x^n e^{-x} (Y - x)² is strictly increasing on (0, xs) and strictly decreasing on (xs, Y)
    let f : ℝ → ℝ := fun x => x ^ n * Real.exp (-x) * (Y - x) ^ 2
    have hkern_eq : ∀ x, laguerreDetKernel n x Y = Y ^ n * Real.exp (-Y) * f x := fun x => by
      unfold laguerreDetKernel; dsimp [f]
      have hexp : Real.exp (-(x + Y)) = Real.exp (-Y) * Real.exp (-x) := by
        rw [← Real.exp_add]; congr 1; ring
      rw [hexp]; ring
    have hpref_pos : 0 < Y ^ n * Real.exp (-Y) := mul_pos (pow_pos hY n) (Real.exp_pos _)
    have hf_deriv : ∀ x, HasDerivAt f
        (x ^ (n - 1) * Real.exp (-x) * (Y - x) * (x ^ 2 - B * x + (n : ℝ) * Y)) x := by
      intro x
      have h1 : HasDerivAt (fun t : ℝ => t ^ n) ((n : ℝ) * x ^ (n - 1)) x := by
        simpa using hasDerivAt_pow n x
      have h2 : HasDerivAt (fun t : ℝ => Real.exp (-t)) (-Real.exp (-x)) x := by
        simpa using (hasDerivAt_id x).neg.exp
      have h3 : HasDerivAt (fun t : ℝ => (Y - t) ^ 2) (-2 * (Y - x)) x := by
        have hsub : HasDerivAt (fun t : ℝ => Y - t) (-1) x :=
          ((hasDerivAt_const x Y).sub (hasDerivAt_id x)).congr_deriv (by ring)
        have hmul : HasDerivAt (fun t : ℝ => (Y - t) * (Y - t)) (-2 * (Y - x)) x :=
          (hsub.mul hsub).congr_deriv (by ring)
        have hfn : (fun t : ℝ => (Y - t) * (Y - t)) = fun t => (Y - t) ^ 2 := by ext t; ring
        rwa [hfn] at hmul
      have hprod := (h1.mul h2).mul h3
      refine hprod.congr_deriv ?_
      dsimp only [Pi.mul_apply]
      have hxn : x ^ n = x * x ^ (n - 1) := by
        have : n = (n - 1) + 1 := by omega
        conv_lhs => rw [this, pow_succ]
        ring
      rw [hxn]; dsimp [B]; ring
    -- Sign of quadratic x² - B x + n Y: roots are xs < Y < (B + √Δ)/2
    have hroot2_gt : Y < (B + Real.sqrt Δ) / 2 := by
      have hdiff : Δ - (2 * Y - B) ^ 2 = 8 * Y := by dsimp [Δ, B]; ring
      nlinarith only [hsΔ_sq, hdiff, hsΔ_pos, hY]
    have hquad_factor : ∀ x, x ^ 2 - B * x + (n : ℝ) * Y =
        (x - xs) * (x - (B + Real.sqrt Δ) / 2) := fun x => by
      rw [hxs_def]; nlinarith only [hsΔ_sq]
    have hf_cont : Continuous f :=
      ((continuous_pow n).mul (Real.continuous_exp.comp continuous_neg)).mul
        ((continuous_const.sub continuous_id).pow 2)
    have hf_inc : StrictMonoOn f (Set.Icc 0 xs) := by
      refine strictMonoOn_of_deriv_pos (convex_Icc 0 xs) hf_cont.continuousOn fun x hx => ?_
      rw [interior_Icc] at hx
      rw [(hf_deriv x).deriv, hquad_factor x]
      have hx1 : 0 < x ^ (n - 1) := pow_pos hx.1 _
      have hx2 : 0 < Y - x := by linarith only [hx.2, hxs_lt]
      have hx3 : x - xs < 0 := sub_neg.mpr hx.2
      have hx4 : x - (B + Real.sqrt Δ) / 2 < 0 := by linarith only [hx.2, hxs_lt, hroot2_gt]
      exact mul_pos (mul_pos (mul_pos hx1 (Real.exp_pos _)) hx2) (mul_pos_of_neg_of_neg hx3 hx4)
    have hf_dec : StrictAntiOn f (Set.Icc xs Y) := by
      refine strictAntiOn_of_deriv_neg (convex_Icc xs Y) hf_cont.continuousOn fun x hx => ?_
      rw [interior_Icc] at hx
      rw [(hf_deriv x).deriv, hquad_factor x]
      have hx1 : 0 < x ^ (n - 1) := pow_pos (lt_trans hxs_pos hx.1) _
      have hx2 : 0 < Y - x := sub_pos.mpr hx.2
      have hx3 : 0 < x - xs := sub_pos.mpr hx.1
      have hx4 : x - (B + Real.sqrt Δ) / 2 < 0 := by linarith only [hx.2, hroot2_gt]
      exact mul_neg_of_pos_of_neg (mul_pos (mul_pos hx1 (Real.exp_pos _)) hx2)
        (mul_neg_of_pos_of_neg hx3 hx4)
    refine ⟨hxs_pos, hxs_lt, hstat, fun x hx => ?_⟩
    rw [hkern_eq x, hkern_eq xs]
    rcases le_total x xs with hle | hge
    · have hfl : f x ≤ f xs := hf_inc.monotoneOn ⟨hx.1, hle⟩ ⟨hxs_pos.le, le_rfl⟩ hle
      refine ⟨mul_le_mul_of_nonneg_left hfl hpref_pos.le, ?_⟩
      constructor
      · intro heq
        have hfeq := mul_left_cancel₀ hpref_pos.ne' heq
        rcases eq_or_lt_of_le hle with rfl | hlt
        · rfl
        · exact absurd hfeq (hf_inc ⟨hx.1, hle⟩ ⟨hxs_pos.le, le_rfl⟩ hlt).ne
      · rintro rfl; rfl
    · have hfl : f x ≤ f xs := hf_dec.antitoneOn ⟨le_rfl, hxs_lt.le⟩ ⟨hge, hx.2⟩ hge
      refine ⟨mul_le_mul_of_nonneg_left hfl hpref_pos.le, ?_⟩
      constructor
      · intro heq
        have hfeq := mul_left_cancel₀ hpref_pos.ne' heq
        rcases eq_or_lt_of_le hge with rfl | hlt
        · rfl
        · exact absurd hfeq (hf_dec ⟨le_rfl, hxs_lt.le⟩ ⟨hge, hx.2⟩ hlt).ne
      · rintro rfl; rfl
  -- Part 2: Prove profile value g(Y) = laguerreDetKernel n (horizonOptX n Y) Y is strictly increasing on (0, Ymax]
  let g : ℝ → ℝ := fun Y => laguerreDetKernel n (horizonOptX n Y) Y
  have hxs_deriv : ∀ Y > 0, HasDerivAt (horizonOptX n)
      ((1 - (Y - (n : ℝ) + 2) / Real.sqrt ((Y + (n : ℝ) + 2) ^ 2 - 4 * (n : ℝ) * Y)) / 2) Y := by
    intro Y hY
    have hΔp : 0 < (Y + (n : ℝ) + 2) ^ 2 - 4 * (n : ℝ) * Y := hdisc_pos Y hY
    have h1 : HasDerivAt (fun y : ℝ => y + (n : ℝ) + 2) 1 Y := by
      simpa using ((hasDerivAt_id Y).add_const (n : ℝ)).add_const (2 : ℝ)
    have h2 : HasDerivAt (fun y : ℝ => (y + (n : ℝ) + 2) ^ 2 - 4 * (n : ℝ) * y)
        (2 * (Y + (n : ℝ) + 2) - 4 * (n : ℝ)) Y := by
      have ha : HasDerivAt (fun y : ℝ => (y + (n : ℝ) + 2) ^ 2) (2 * (Y + (n : ℝ) + 2)) Y := by
        have hmul : HasDerivAt (fun y : ℝ => (y + (n : ℝ) + 2) * (y + (n : ℝ) + 2))
            (2 * (Y + (n : ℝ) + 2)) Y := (h1.mul h1).congr_deriv (by ring)
        have hfn : (fun y : ℝ => (y + (n : ℝ) + 2) * (y + (n : ℝ) + 2)) =
            fun y => (y + (n : ℝ) + 2) ^ 2 := by ext y; ring
        rwa [hfn] at hmul
      have hb : HasDerivAt (fun y : ℝ => 4 * (n : ℝ) * y) (4 * (n : ℝ)) Y := by
        simpa using (hasDerivAt_id Y).const_mul (4 * (n : ℝ))
      exact ha.sub hb
    have hsqrt_deriv : ∀ {u : ℝ}, 0 < u → HasDerivAt Real.sqrt (1 / (2 * Real.sqrt u)) u := by
      intro u hu
      rw [hasDerivAt_iff_tendsto_slope]
      have hlim : Filter.Tendsto (fun y : ℝ => 1 / (Real.sqrt y + Real.sqrt u))
          (nhdsWithin u {u}ᶜ) (𝓝 (1 / (2 * Real.sqrt u))) := by
        have hc : Filter.Tendsto (fun y : ℝ => Real.sqrt y + Real.sqrt u)
            (nhdsWithin u {u}ᶜ) (𝓝 (Real.sqrt u + Real.sqrt u)) :=
          (Real.continuous_sqrt.continuousAt.tendsto.mono_left nhdsWithin_le_nhds).add tendsto_const_nhds
        have h2u : Real.sqrt u + Real.sqrt u = 2 * Real.sqrt u := by ring
        rw [h2u] at hc
        exact tendsto_const_nhds.div hc (mul_ne_zero two_ne_zero (Real.sqrt_pos.mpr hu).ne')
      refine hlim.congr' ?_
      have hpos_nhds : Set.Ioi (0 : ℝ) ∈ nhdsWithin u {u}ᶜ :=
        nhdsWithin_le_nhds (Ioi_mem_nhds hu)
      filter_upwards [hpos_nhds, self_mem_nhdsWithin] with y hy hyne
      have hyne' : y ≠ u := Set.mem_compl_singleton_iff.mp hyne
      have hsum_pos : 0 < Real.sqrt y + Real.sqrt u :=
        add_pos (Real.sqrt_pos.mpr hy) (Real.sqrt_pos.mpr hu)
      rw [slope_def_field]
      have hdiff : y - u = (Real.sqrt y - Real.sqrt u) * (Real.sqrt y + Real.sqrt u) := by
        have hsqy := Real.sq_sqrt hy.le
        have hsqu := Real.sq_sqrt hu.le
        nlinarith only [hsqy, hsqu]
      have hsne : Real.sqrt y - Real.sqrt u ≠ 0 := by
        intro h0; apply hyne'
        have : Real.sqrt y = Real.sqrt u := sub_eq_zero.mp h0
        rw [← Real.sq_sqrt hy.le, ← Real.sq_sqrt hu.le, this]
      rw [hdiff]
      field_simp [hsne, hsum_pos.ne']
    have h3 : HasDerivAt (fun y : ℝ => Real.sqrt ((y + (n : ℝ) + 2) ^ 2 - 4 * (n : ℝ) * y))
        ((1 / (2 * Real.sqrt ((Y + (n : ℝ) + 2) ^ 2 - 4 * (n : ℝ) * Y))) *
          (2 * (Y + (n : ℝ) + 2) - 4 * (n : ℝ))) Y :=
      (hsqrt_deriv hΔp).comp Y h2
    have h4 := (h1.sub h3).div_const 2
    refine h4.congr_deriv ?_
    have hsne : Real.sqrt ((Y + (n : ℝ) + 2) ^ 2 - 4 * (n : ℝ) * Y) ≠ 0 :=
      (Real.sqrt_pos.mpr hΔp).ne'
    field_simp [hsne]
    ring
  have hg_deriv : ∀ Y > 0, HasDerivAt g
      (g Y * ((n : ℝ) / Y - 1 + 2 / (Y - horizonOptX n Y))) Y := by
    intro Y hY
    have hp := hpart1 Y hY
    let xs := horizonOptX n Y
    let xs' := (1 - (Y - (n : ℝ) + 2) / Real.sqrt ((Y + (n : ℝ) + 2) ^ 2 - 4 * (n : ℝ) * Y)) / 2
    have hxd : HasDerivAt (horizonOptX n) xs' Y := hxs_deriv Y hY
    have hx_pos : 0 < xs := hp.1
    have hYx_pos : 0 < Y - xs := sub_pos.mpr hp.2.1
    have hstat : (n : ℝ) / xs - 1 - 2 / (Y - xs) = 0 := hp.2.2.1
    have hd1 : HasDerivAt (fun y => (horizonOptX n y) ^ n) ((n : ℝ) * xs ^ (n - 1) * xs') Y :=
      (hasDerivAt_pow n xs).comp Y hxd
    have hd2 : HasDerivAt (fun y => y ^ n) ((n : ℝ) * Y ^ (n - 1)) Y := hasDerivAt_pow n Y
    have hd3 : HasDerivAt (fun y => Real.exp (-(horizonOptX n y + y)))
        (-(xs' + 1) * Real.exp (-(xs + Y))) Y := by
      have hneg : HasDerivAt (fun y => -(horizonOptX n y + y)) (-(xs' + 1)) Y :=
        (hxd.add (hasDerivAt_id Y)).neg
      exact hneg.exp.congr_deriv (by ring)
    have hd4 : HasDerivAt (fun y => (y - horizonOptX n y) ^ 2)
        (2 * (Y - xs) * (1 - xs')) Y := by
      have hsub : HasDerivAt (fun y => y - horizonOptX n y) (1 - xs') Y :=
        (hasDerivAt_id Y).sub hxd
      have hmul : HasDerivAt (fun y => (y - horizonOptX n y) * (y - horizonOptX n y))
          (2 * (Y - xs) * (1 - xs')) Y := (hsub.mul hsub).congr_deriv (by ring)
      have hfn : (fun y => (y - horizonOptX n y) * (y - horizonOptX n y)) =
          fun y => (y - horizonOptX n y) ^ 2 := by ext y; ring
      rwa [hfn] at hmul
    have hfull := ((hd1.mul hd2).mul hd3).mul hd4
    refine hfull.congr_deriv ?_
    dsimp only [Pi.mul_apply]
    change (((n : ℝ) * xs ^ (n - 1) * xs' * Y ^ n + xs ^ n * ((n : ℝ) * Y ^ (n - 1))) *
        Real.exp (-(xs + Y)) +
        xs ^ n * Y ^ n * (-(xs' + 1) * Real.exp (-(xs + Y)))) * (Y - xs) ^ 2 +
      xs ^ n * Y ^ n * Real.exp (-(xs + Y)) * (2 * (Y - xs) * (1 - xs')) =
      g Y * ((n : ℝ) / Y - 1 + 2 / (Y - xs))
    -- Envelope theorem: the xs' coefficient is g(Y) * (n/xs - 1 - 2/(Y - xs)) = 0!
    have hxs_pow : xs ^ n = xs * xs ^ (n - 1) := by
      have : n = (n - 1) + 1 := by omega
      conv_lhs => rw [this, pow_succ]
      ring
    have hY_pow : Y ^ n = Y * Y ^ (n - 1) := by
      have : n = (n - 1) + 1 := by omega
      conv_lhs => rw [this, pow_succ]
      ring
    have hg_def : g Y = xs ^ n * Y ^ n * Real.exp (-(xs + Y)) * (Y - xs) ^ 2 := rfl
    have hstat_clear : (n : ℝ) * (Y - xs) - xs * (Y - xs) - 2 * xs = 0 := by
      have := hstat
      field_simp [hx_pos.ne', hYx_pos.ne'] at this
      linarith only [this]
    have hRHS_rew : g Y * ((n : ℝ) / Y - 1 + 2 / (Y - xs)) =
        xs ^ (n - 1) * Y ^ (n - 1) * Real.exp (-(xs + Y)) * (Y - xs) *
          (xs * ((n : ℝ) * (Y - xs) - Y * (Y - xs) + 2 * Y)) := by
      rw [hg_def, hxs_pow, hY_pow]
      field_simp [hY.ne', hYx_pos.ne']
    rw [hRHS_rew, hxs_pow, hY_pow]
    linear_combination (xs' * xs ^ (n - 1) * Y ^ (n - 1) * Y * Real.exp (-(xs + Y)) * (Y - xs)) * hstat_clear
  -- Sign of envelope factor (n/Y - 1 + 2/(Y - xs)) > 0 for 0 < Y < (n + 1) + √(n + 1)!
  have henv_pos' : ∀ Y, 0 < Y → Y < (n + 1 : ℝ) + Real.sqrt (n + 1 : ℝ) →
      0 < (n : ℝ) / Y - 1 + 2 / (Y - horizonOptX n Y) := by
    intro Y hY hYlt
    have hp := hpart1 Y hY
    let xs := horizonOptX n Y
    have hx_pos : 0 < xs := hp.1
    have hYx_pos : 0 < Y - xs := sub_pos.mpr hp.2.1
    have hstat : (n : ℝ) / xs - 1 - 2 / (Y - xs) = 0 := hp.2.2.1
    have hrew : (n : ℝ) / Y - 1 + 2 / (Y - xs) = ((n : ℝ) * (Y + xs) - 2 * Y * xs) / (Y * xs) := by
      have h2 : 2 / (Y - xs) = (n : ℝ) / xs - 1 := by linarith only [hstat]
      rw [h2]; field_simp [hY.ne', hx_pos.ne']; ring
    rw [hrew]
    refine div_pos ?_ (mul_pos hY hx_pos)
    by_cases h2Y : 2 * Y ≤ (n : ℝ)
    · nlinarith only [h2Y, hx_pos, hn_pos, hY]
    · push Not at h2Y
      have h2Yn_pos : 0 < 2 * Y - (n : ℝ) := sub_pos.mpr h2Y
      let B : ℝ := Y + (n : ℝ) + 2
      let Δ : ℝ := B ^ 2 - 4 * (n : ℝ) * Y
      have hΔ_pos : 0 < Δ := hdisc_pos Y hY
      have hsΔ_pos : 0 < Real.sqrt Δ := Real.sqrt_pos.mpr hΔ_pos
      have hsΔ_sq : Real.sqrt Δ ^ 2 = Δ := Real.sq_sqrt hΔ_pos.le
      suffices hgoal : (2 * Y - (n : ℝ)) * B - 2 * (n : ℝ) * Y < (2 * Y - (n : ℝ)) * Real.sqrt Δ by
        have hxs_def : xs = (B - Real.sqrt Δ) / 2 := rfl
        rw [hxs_def]; linarith only [hgoal]
      by_cases hL : (2 * Y - (n : ℝ)) * B - 2 * (n : ℝ) * Y ≤ 0
      · exact lt_of_le_of_lt hL (mul_pos h2Yn_pos hsΔ_pos)
      · push Not at hL
        have hsq_diff : ((2 * Y - (n : ℝ)) * Real.sqrt Δ) ^ 2 -
            ((2 * Y - (n : ℝ)) * B - 2 * (n : ℝ) * Y) ^ 2 =
            -8 * (n : ℝ) * Y * ((Y - (n + 1 : ℝ)) ^ 2 - (n + 1 : ℝ)) := by
          have h1 : ((2 * Y - (n : ℝ)) * Real.sqrt Δ) ^ 2 = (2 * Y - (n : ℝ)) ^ 2 * Δ := by
            rw [mul_pow, hsΔ_sq]
          rw [h1]; dsimp [Δ, B]; ring
        have hsqrt_n1_pos : 0 < Real.sqrt (n + 1 : ℝ) := Real.sqrt_pos.mpr (by positivity)
        have hsqrt_sq : Real.sqrt (n + 1 : ℝ) ^ 2 = (n + 1 : ℝ) := Real.sq_sqrt (by positivity)
        have hY_gt_lo : (n + 1 : ℝ) - Real.sqrt (n + 1 : ℝ) < Y := by
          by_contra hle
          push Not at hle
          have h78 : 7 * (n : ℝ) + 8 < (3 * (n : ℝ) + 8) * Real.sqrt (n + 1 : ℝ) := by
            have hdiff9 : ((3 * (n : ℝ) + 8) * Real.sqrt (n + 1 : ℝ)) ^ 2 - (7 * (n : ℝ) + 8) ^ 2 =
                9 * (n : ℝ) ^ 3 + 8 * (n : ℝ) ^ 2 := by
              rw [mul_pow, hsqrt_sq]; ring
            have hpos9 : 0 < 9 * (n : ℝ) ^ 3 + 8 * (n : ℝ) ^ 2 := by positivity
            have hsq : (7 * (n : ℝ) + 8) ^ 2 < ((3 * (n : ℝ) + 8) * Real.sqrt (n + 1 : ℝ)) ^ 2 := by
              linarith only [hdiff9, hpos9]
            have hL_pos : 0 < 7 * (n : ℝ) + 8 := by linarith only [hn_pos]
            have hR_pos : 0 < (3 * (n : ℝ) + 8) * Real.sqrt (n + 1 : ℝ) :=
              mul_pos (by linarith only [hn_pos]) hsqrt_n1_pos
            nlinarith only [hsq, hL_pos, hR_pos]
          let yL : ℝ := (n + 1 : ℝ) - Real.sqrt (n + 1 : ℝ)
          have hyL_quad : (yL - (n + 1 : ℝ)) ^ 2 - (n + 1 : ℝ) = 0 := by
            dsimp [yL]; linarith only [hsqrt_sq]
          have hyL_neg : 2 * yL ^ 2 - ((n : ℝ) - 4) * yL - (n : ℝ) * ((n : ℝ) + 2) < 0 := by
            have hid : 2 * yL ^ 2 - ((n : ℝ) - 4) * yL - (n : ℝ) * ((n : ℝ) + 2) =
                2 * ((yL - (n + 1 : ℝ)) ^ 2 - (n + 1 : ℝ)) +
                ((7 * (n : ℝ) + 8) - (3 * (n : ℝ) + 8) * Real.sqrt (n + 1 : ℝ)) := by
              dsimp [yL]; ring
            linarith only [hid, hyL_quad, h78]
          have h0_neg : (2 * (0 : ℝ) ^ 2 - ((n : ℝ) - 4) * 0 - (n : ℝ) * ((n : ℝ) + 2)) < 0 := by
            nlinarith only [hn_pos]
          have hyL_pos : 0 < yL := by
            have hn1 : (1 : ℝ) ≤ (n : ℝ) := Nat.one_le_cast.mpr hn
            dsimp [yL]; nlinarith only [hn1, hsqrt_sq, hsqrt_n1_pos]
          have hYle : Y ≤ yL := hle
          have hconv : (2 * Y ^ 2 - ((n : ℝ) - 4) * Y - (n : ℝ) * ((n : ℝ) + 2)) * yL =
              (2 * (0 : ℝ) ^ 2 - ((n : ℝ) - 4) * 0 - (n : ℝ) * ((n : ℝ) + 2)) * (yL - Y) +
              (2 * yL ^ 2 - ((n : ℝ) - 4) * yL - (n : ℝ) * ((n : ℝ) + 2)) * Y -
              2 * Y * (yL - Y) * yL := by ring
          have hterm1 : (2 * (0 : ℝ) ^ 2 - ((n : ℝ) - 4) * 0 - (n : ℝ) * ((n : ℝ) + 2)) * (yL - Y) ≤ 0 :=
            mul_nonpos_of_nonpos_of_nonneg h0_neg.le (sub_nonneg.mpr hYle)
          have hterm2 : (2 * yL ^ 2 - ((n : ℝ) - 4) * yL - (n : ℝ) * ((n : ℝ) + 2)) * Y < 0 :=
            mul_neg_of_neg_of_pos hyL_neg hY
          have hterm3 : 0 ≤ 2 * Y * (yL - Y) * yL := by
            exact mul_nonneg (mul_nonneg (mul_nonneg (by norm_num) hY.le) (sub_nonneg.mpr hYle)) hyL_pos.le
          have hprod_neg : (2 * Y ^ 2 - ((n : ℝ) - 4) * Y - (n : ℝ) * ((n : ℝ) + 2)) * yL < 0 := by
            linarith only [hconv, hterm1, hterm2, hterm3]
          have hqY_neg : 2 * Y ^ 2 - ((n : ℝ) - 4) * Y - (n : ℝ) * ((n : ℝ) + 2) < 0 :=
            (mul_neg_iff.mp hprod_neg).resolve_left (fun h => not_lt.mpr hyL_pos.le h.2) |>.1
          have hL_eq : (2 * Y - (n : ℝ)) * B - 2 * (n : ℝ) * Y =
              2 * Y ^ 2 - ((n : ℝ) - 4) * Y - (n : ℝ) * ((n : ℝ) + 2) := by dsimp [B]; ring
          linarith only [hL, hL_eq, hqY_neg]
        have hquad_neg : (Y - (n + 1 : ℝ)) ^ 2 - (n + 1 : ℝ) < 0 := by
          have hfac : (Y - (n + 1 : ℝ)) ^ 2 - (n + 1 : ℝ) =
              (Y - ((n + 1 : ℝ) - Real.sqrt (n + 1 : ℝ))) *
              (Y - ((n + 1 : ℝ) + Real.sqrt (n + 1 : ℝ))) := by
            have : Real.sqrt (n + 1 : ℝ) ^ 2 = (n + 1 : ℝ) := hsqrt_sq
            nlinarith only [this]
          rw [hfac]
          exact mul_neg_of_pos_of_neg (sub_pos.mpr hY_gt_lo) (sub_neg.mpr hYlt)
        have hsq_gt : ((2 * Y - (n : ℝ)) * B - 2 * (n : ℝ) * Y) ^ 2 <
            ((2 * Y - (n : ℝ)) * Real.sqrt Δ) ^ 2 := by
          have hpos8 : 0 < 8 * (n : ℝ) * Y := by positivity
          have hrhs_pos : 0 < -8 * (n : ℝ) * Y * ((Y - (n + 1 : ℝ)) ^ 2 - (n + 1 : ℝ)) := by
            nlinarith only [hpos8, hquad_neg]
          linarith only [hsq_diff, hrhs_pos]
        nlinarith only [hsq_gt, hL, mul_pos h2Yn_pos hsΔ_pos]
  -- Deduce g is strictly increasing on (0, Ymax]
  have hg_cont_pos : ContinuousOn g (Set.Ioc 0 Ymax) := fun Y hY =>
    (hg_deriv Y hY.1).continuousAt.continuousWithinAt
  have hg_strictMono : StrictMonoOn g (Set.Ioc 0 Ymax) := by
    refine strictMonoOn_of_deriv_pos (convex_Ioc 0 Ymax) hg_cont_pos fun Y hY => ?_
    rw [interior_Ioc] at hY
    rw [(hg_deriv Y hY.1).deriv]
    have hp := hpart1 Y hY.1
    have hg_pos : 0 < g Y := by
      dsimp [g]; unfold laguerreDetKernel
      exact mul_pos (mul_pos (mul_pos (pow_pos hp.1 n) (pow_pos hY.1 n)) (Real.exp_pos _))
        (sq_pos_of_pos (sub_pos.mpr hp.2.1))
    exact mul_pos hg_pos (henv_pos' Y hY.1 (lt_of_lt_of_le hY.2 hYmax_le))
  refine ⟨hpart1, fun x y hx hxy hy => ?_⟩
  by_cases hy0 : y = 0
  · subst hy0
    have hx0 : x = 0 := le_antisymm hxy hx
    subst hx0
    have h0 : laguerreDetKernel n 0 0 = 0 := by unfold laguerreDetKernel; simp
    have hpm := hpart1 Ymax hYmax_pos
    have hpos_max : 0 < laguerreDetKernel n (horizonOptX n Ymax) Ymax := by
      unfold laguerreDetKernel
      exact mul_pos (mul_pos (mul_pos (pow_pos hpm.1 n) (pow_pos hYmax_pos n)) (Real.exp_pos _))
        (sq_pos_of_pos (sub_pos.mpr hpm.2.1))
    rw [h0]
    refine ⟨hpos_max.le, ?_⟩
    constructor
    · intro h; linarith
    · rintro ⟨_, h⟩; linarith
  · have hy_pos : 0 < y := lt_of_le_of_ne (le_trans hx hxy) (Ne.symm hy0)
    have h1 := (hpart1 y hy_pos).2.2.2 x ⟨hx, hxy⟩
    have h2 : g y ≤ g Ymax := hg_strictMono.monotoneOn ⟨hy_pos, hy⟩ ⟨hYmax_pos, le_rfl⟩ hy
    refine ⟨le_trans h1.1 h2, ?_⟩
    constructor
    · intro heq
      have hgy_eq : g y = g Ymax := le_antisymm h2 (by linarith [h1.1])
      have hy_eq : y = Ymax := by
        rcases eq_or_lt_of_le hy with rfl | hlt
        · rfl
        · exact absurd hgy_eq (hg_strictMono ⟨hy_pos, hy⟩ ⟨hYmax_pos, le_rfl⟩ hlt).ne
      subst hy_eq
      exact ⟨h1.2.mp heq, rfl⟩
    · rintro ⟨rfl, rfl⟩; rfl

/-! ## Section 5: General Non-Homogeneous `Model` Optimal Age Existence & Peak-Bracketing -/

/-- Auxiliary continuous D-optimality objective on `[0, T_max] × [0, T_max]` (for fixed `w₁=w₂=1/2`):
`detObj m k0 k M (T₁, T₂) = (modelFIM2 m k0 k M (1/2) (1/2) T₁ T₂).det`. -/
noncomputable def detObj (m : HuntingtonCAG.Model) (k0 k : ℕ) (M : ℝ) (p : ℝ × ℝ) : ℝ :=
  M ^ 2 * ((1 / 2 : ℝ) * (1 / 2)) *
    (HuntingtonCAG.q m k0 k p.1 * HuntingtonCAG.q m k0 k p.2) *
    (HuntingtonCAG.residenceTime m k0 k p.2 - HuntingtonCAG.residenceTime m k0 k p.1) ^ 2

lemma detObj_eq_det (m : HuntingtonCAG.Model) (k0 k : ℕ) (M T₁ T₂ : ℝ) :
    detObj m k0 k M (T₁, T₂) = (modelFIM2 m k0 k M (1 / 2) (1 / 2) T₁ T₂).det := by
  unfold detObj modelFIM2
  exact (oed_fim2_det_formula _ _ _ _ _ _ _).symm

/-- Exact bounds `0 ≤ residenceTime m k0 k T ≤ T` for all `T ≥ 0` and `k > k0`. -/
lemma residenceTime_nonneg_le (m : HuntingtonCAG.Model) {k0 k : ℕ} (hk : k0 < k)
    {T : ℝ} (hT : 0 ≤ T) :
    0 ≤ HuntingtonCAG.residenceTime m k0 k T ∧ HuntingtonCAG.residenceTime m k0 k T ≤ T := by
  rcases eq_or_lt_of_le hT with rfl | hTpos
  · unfold HuntingtonCAG.residenceTime HuntingtonCAG.meanRes HuntingtonCAG.M HuntingtonCAG.Z
    simp
  · have hle : k0 ≤ k - 1 := by omega
    have hZpos : 0 < HuntingtonCAG.Z (HuntingtonCAG.q m k0 (k - 1)) T (m.gamma k) :=
      HuntingtonCAG.Z_pos (HuntingtonCAG.q_continuous m k0 (k - 1))
        (fun _ ht => HuntingtonCAG.q_pos m hle ht)
        (fun _ ht => HuntingtonCAG.q_nonneg m k0 (k - 1) ht) hTpos (m.gamma k)
    have hMnn : 0 ≤ HuntingtonCAG.M (HuntingtonCAG.q m k0 (k - 1)) T (m.gamma k) := by
      unfold HuntingtonCAG.M
      refine intervalIntegral.integral_nonneg hTpos.le fun u hu => ?_
      have hqnn := HuntingtonCAG.q_nonneg m k0 (k - 1) (sub_nonneg.mpr hu.2)
      have hexp := (Real.exp_pos (-m.gamma k * u)).le
      exact mul_nonneg (mul_nonneg hu.1 hexp) hqnn
    have hMle : HuntingtonCAG.M (HuntingtonCAG.q m k0 (k - 1)) T (m.gamma k) ≤
        T * HuntingtonCAG.Z (HuntingtonCAG.q m k0 (k - 1)) T (m.gamma k) := by
      unfold HuntingtonCAG.M HuntingtonCAG.Z
      rw [← intervalIntegral.integral_const_mul]
      refine intervalIntegral.integral_mono_on hTpos.le ?_ ?_ fun u hu => ?_
      · exact ((continuous_id.mul (Real.continuous_exp.comp (continuous_const.mul continuous_id))).mul
          ((HuntingtonCAG.q_continuous m k0 (k - 1)).comp (continuous_const.sub continuous_id))).intervalIntegrable 0 T
      · exact (continuous_const.mul ((Real.continuous_exp.comp (continuous_const.mul continuous_id)).mul
          ((HuntingtonCAG.q_continuous m k0 (k - 1)).comp (continuous_const.sub continuous_id)))).intervalIntegrable 0 T
      · have hqnn := HuntingtonCAG.q_nonneg m k0 (k - 1) (sub_nonneg.mpr hu.2)
        have hexp := (Real.exp_pos (-m.gamma k * u)).le
        have hfac : 0 ≤ Real.exp (-m.gamma k * u) * HuntingtonCAG.q m k0 (k - 1) (T - u) :=
          mul_nonneg hexp hqnn
        have hmul := mul_le_mul_of_nonneg_right hu.2 hfac
        linarith
    unfold HuntingtonCAG.residenceTime HuntingtonCAG.meanRes
    exact ⟨div_nonneg hMnn hZpos.le, (div_le_iff₀ hZpos).mpr hMle⟩

/-- Continuity of `residenceTime m k0 k` on `[0, ∞)` (including right-continuity at `T = 0`). -/
lemma continuousOn_residenceTime (m : HuntingtonCAG.Model) {k0 k : ℕ} (hk : k0 < k) :
    ContinuousOn (HuntingtonCAG.residenceTime m k0 k) (Set.Ici (0 : ℝ)) := by
  intro T hT
  rcases eq_or_lt_of_le (Set.mem_Ici.mp hT) with rfl | hTpos
  · -- At T = 0: 0 ≤ m_k(t) ≤ t → 0 = m_k(0)
    have hm0 : HuntingtonCAG.residenceTime m k0 k 0 = 0 := by
      unfold HuntingtonCAG.residenceTime HuntingtonCAG.meanRes HuntingtonCAG.M HuntingtonCAG.Z
      simp
    rw [ContinuousWithinAt, hm0]
    refine tendsto_of_tendsto_of_tendsto_of_le_of_le' tendsto_const_nhds
      (continuous_id.continuousWithinAt) ?_ ?_
    · filter_upwards [self_mem_nhdsWithin] with t ht
      exact (residenceTime_nonneg_le m hk ht).1
    · filter_upwards [self_mem_nhdsWithin] with t ht
      exact (residenceTime_nonneg_le m hk ht).2
  · -- At T > 0: ratio of continuous (e_{γ_k} ⋆ q_k) and positive q_k
    have hcont_num : Continuous (fun t =>
        HuntingtonCAG.conv (HuntingtonCAG.expKernel (m.gamma k)) (HuntingtonCAG.q m k0 k) t) := by
      have hcomm : (fun t => HuntingtonCAG.conv (HuntingtonCAG.expKernel (m.gamma k))
          (HuntingtonCAG.q m k0 k) t) =
          fun t => HuntingtonCAG.conv (HuntingtonCAG.q m k0 k)
            (HuntingtonCAG.expKernel (m.gamma k)) t := by
        ext t; exact HuntingtonCAG.conv_comm _ _ t
      rw [hcomm]
      exact HuntingtonCAG.continuous_conv_expKernel (HuntingtonCAG.q_continuous m k0 k) (m.gamma k)
    have hdiv : ContinuousAt
        (fun t => HuntingtonCAG.conv (HuntingtonCAG.expKernel (m.gamma k))
          (HuntingtonCAG.q m k0 k) t / HuntingtonCAG.q m k0 k t) T :=
      hcont_num.continuousAt.div (HuntingtonCAG.q_continuous m k0 k).continuousAt
        (HuntingtonCAG.q_pos m hk.le hTpos).ne'
    have hfun : HuntingtonCAG.residenceTime m k0 k = fun t =>
        HuntingtonCAG.conv (HuntingtonCAG.expKernel (m.gamma k))
          (HuntingtonCAG.q m k0 k) t / HuntingtonCAG.q m k0 k t := by
      ext t; exact HuntingtonCAG.theorem4_1_augmented_identity m hk t
    rw [hfun]
    exact hdiv.continuousWithinAt

/-- Exact derivative and strict positivity of `m'_k(T)` for EVERY `m : Model`, EVERY `k > k0`,
and EVERY `T > 0`:
1. `HasDerivAt (residenceTime m k0 k) (1 - (γ_k + q'_k(T)/q_k(T)) * m_k(T)) T`,
2. `0 < 1 - (γ_k + q'_k(T)/q_k(T)) * m_k(T)` strictly (proved directly via Lemma 2 strict
   log-concavity `q_logDeriv_strictAnti` — covering BOTH `k = k0 + 1` and `k ≥ k0 + 2`!). -/
theorem hasDerivAt_residenceTime_and_pos (m : HuntingtonCAG.Model) {k0 k : ℕ} (hk : k0 < k)
    {T : ℝ} (hT : 0 < T) :
    let m' : ℝ := 1 - (m.gamma k + HuntingtonCAG.qDeriv m k0 k T / HuntingtonCAG.q m k0 k T) *
      HuntingtonCAG.residenceTime m k0 k T
    HasDerivAt (HuntingtonCAG.residenceTime m k0 k) m' T ∧ 0 < m' := by
  intro m'
  have hq_pos : 0 < HuntingtonCAG.q m k0 k T := HuntingtonCAG.q_pos m hk.le hT
  have hfun : HuntingtonCAG.residenceTime m k0 k = fun t =>
      HuntingtonCAG.conv (HuntingtonCAG.q m k0 k) (HuntingtonCAG.expKernel (m.gamma k)) t /
        HuntingtonCAG.q m k0 k t := by
    ext t
    rw [HuntingtonCAG.theorem4_1_augmented_identity m hk t, HuntingtonCAG.conv_comm]
  have hd_num : HasDerivAt
      (fun t => HuntingtonCAG.conv (HuntingtonCAG.q m k0 k) (HuntingtonCAG.expKernel (m.gamma k)) t)
      (HuntingtonCAG.q m k0 k T - m.gamma k *
        HuntingtonCAG.conv (HuntingtonCAG.q m k0 k) (HuntingtonCAG.expKernel (m.gamma k)) T) T :=
    HuntingtonCAG.hasDerivAt_conv_expKernel (HuntingtonCAG.q_continuous m k0 k) (m.gamma k) T
  have hd_den : HasDerivAt (HuntingtonCAG.q m k0 k) (HuntingtonCAG.qDeriv m k0 k T) T :=
    HuntingtonCAG.hasDerivAt_q m k0 k T
  have hderiv : HasDerivAt (HuntingtonCAG.residenceTime m k0 k) m' T := by
    rw [hfun]
    refine (hd_num.div hd_den hq_pos.ne').congr_deriv ?_
    dsimp only [m']
    rw [HuntingtonCAG.theorem4_1_augmented_identity m hk T, HuntingtonCAG.conv_comm]
    field_simp [hq_pos.ne']
    ring
  -- Strict positivity of m' via Lemma 2 strict log-concavity of q_{k0, k}:
  -- Let W(t) = exp(γ_k t) q_k(t). Then W'(t)/W(t) = γ_k + q'_k(t)/q_k(t) is strictly decreasing!
  -- Integrating W'(T) W(t) < W(T) W'(t) over t ∈ (0, T) gives W'(T) ∫_0^T W(t) dt < W(T)²!
  have hpos : 0 < m' := by
    let W : ℝ → ℝ := fun t => Real.exp (m.gamma k * t) * HuntingtonCAG.q m k0 k t
    let W' : ℝ → ℝ := fun t => Real.exp (m.gamma k * t) *
      (m.gamma k * HuntingtonCAG.q m k0 k t + HuntingtonCAG.qDeriv m k0 k t)
    have hW_cont : Continuous W :=
      (Real.continuous_exp.comp (continuous_const.mul continuous_id)).mul
        (HuntingtonCAG.q_continuous m k0 k)
    have hW'_cont : Continuous W' :=
      (Real.continuous_exp.comp (continuous_const.mul continuous_id)).mul
        ((continuous_const.mul (HuntingtonCAG.q_continuous m k0 k)).add
          (HuntingtonCAG.qDeriv_continuous m k0 k))
    have hW_deriv : ∀ t, HasDerivAt W (W' t) t := fun t => by
      have hexp : HasDerivAt (fun s => Real.exp (m.gamma k * s))
          (m.gamma k * Real.exp (m.gamma k * t)) t := by
        have hlin : HasDerivAt (fun s : ℝ => m.gamma k * s) (m.gamma k) t := by
          simpa using (hasDerivAt_id t).const_mul (m.gamma k)
        exact hlin.exp.congr_deriv (by ring)
      exact (hexp.mul (HuntingtonCAG.hasDerivAt_q m k0 k t)).congr_deriv (by dsimp [W']; ring)
    have hW0 : W 0 = 0 := by
      dsimp [W]; rw [HuntingtonCAG.q_zero_ne m (by omega), mul_zero]
    have hWT_pos : 0 < W T := mul_pos (Real.exp_pos _) hq_pos
    have hpt_lt : ∀ t ∈ Set.Ioo (0 : ℝ) T, W' T * W t < W T * W' t := by
      intro t ht
      have hqt_pos : 0 < HuntingtonCAG.q m k0 k t := HuntingtonCAG.q_pos m hk.le ht.1
      have hWt_pos : 0 < W t := mul_pos (Real.exp_pos _) hqt_pos
      have hstrict := HuntingtonCAG.q_logDeriv_strictAnti m hk ht.1 hT ht.2
      dsimp only at hstrict
      have hrat : W' T / W T < W' t / W t := by
        have h1 : W' T / W T = m.gamma k + HuntingtonCAG.qDeriv m k0 k T / HuntingtonCAG.q m k0 k T := by
          dsimp [W, W']; field_simp [(Real.exp_pos _).ne', hq_pos.ne']
        have h2 : W' t / W t = m.gamma k + HuntingtonCAG.qDeriv m k0 k t / HuntingtonCAG.q m k0 k t := by
          dsimp [W, W']; field_simp [(Real.exp_pos _).ne', hqt_pos.ne']
        rw [h1, h2]; linarith
      have hlt_mul := (div_lt_div_iff₀ hWT_pos hWt_pos).mp hrat
      linarith only [hlt_mul]
    -- Strict integral inequality on [0, T]: ∫_0^T (W T * W' t - W' T * W t) dt > 0
    have hdiff_cont : Continuous (fun t => W T * W' t - W' T * W t) :=
      (continuous_const.mul hW'_cont).sub (continuous_const.mul hW_cont)
    have hdiff_nn : ∀ t ∈ Set.Icc (0 : ℝ) T, 0 ≤ W T * W' t - W' T * W t := by
      intro t ht
      rcases eq_or_lt_of_le ht.1 with rfl | ht0
      · have hW'0_nn : 0 ≤ W' 0 := by
          dsimp [W']
          have hq0 : HuntingtonCAG.q m k0 k 0 = 0 := HuntingtonCAG.q_zero_ne m (by omega)
          have hqd0 : 0 ≤ HuntingtonCAG.qDeriv m k0 k 0 := by
            unfold HuntingtonCAG.qDeriv
            have h1 : ¬ (k < k0) := by omega
            have h2 : ¬ (k = k0) := by omega
            rw [if_neg h1, if_neg h2, hq0, mul_zero, sub_zero]
            exact mul_nonneg (m.lam_pos _).le (HuntingtonCAG.q_nonneg m k0 (k - 1) le_rfl)
          rw [hq0, mul_zero, zero_add]
          exact mul_nonneg (Real.exp_pos _).le hqd0
        rw [hW0, mul_zero, sub_zero]
        exact mul_nonneg hWT_pos.le hW'0_nn
      · rcases eq_or_lt_of_le ht.2 with rfl | htT
        · linarith
        · exact sub_nonneg.mpr (hpt_lt t ⟨ht0, htT⟩).le
    have hmid_mem : T / 2 ∈ Set.Ioo (0 : ℝ) T := ⟨half_pos hT, half_lt_self hT⟩
    have hdiff_mid_pos : 0 < W T * W' (T / 2) - W' T * W (T / 2) :=
      sub_pos.mpr (hpt_lt (T / 2) hmid_mem)
    have hint_pos : 0 < ∫ t in (0 : ℝ)..T, (W T * W' t - W' T * W t) :=
      intervalIntegral.integral_pos hT hdiff_cont.continuousOn
        (fun x hx => hdiff_nn x ⟨hx.1.le, hx.2⟩)
        ⟨T / 2, ⟨hmid_mem.1.le, hmid_mem.2.le⟩, hdiff_mid_pos⟩
    have hftc_W : ∫ t in (0 : ℝ)..T, W' t = W T := by
      have h := intervalIntegral.integral_eq_sub_of_hasDerivAt (fun x _ => hW_deriv x)
        (hW'_cont.intervalIntegrable 0 T)
      rw [hW0, sub_zero] at h
      exact h
    have hsplit : ∫ t in (0 : ℝ)..T, (W T * W' t - W' T * W t) =
        W T ^ 2 - W' T * ∫ t in (0 : ℝ)..T, W t := by
      have hi1 : IntervalIntegrable (fun t => W T * W' t) volume 0 T :=
        (continuous_const.mul hW'_cont).intervalIntegrable 0 T
      have hi2 : IntervalIntegrable (fun t => W' T * W t) volume 0 T :=
        (continuous_const.mul hW_cont).intervalIntegrable 0 T
      rw [intervalIntegral.integral_sub hi1 hi2,
          intervalIntegral.integral_const_mul, intervalIntegral.integral_const_mul, hftc_W]
      ring
    rw [hsplit] at hint_pos
    -- Relate ∫_0^T W t dt to conv(q_k, e_{γ_k})(T) = exp(-γ_k T) * ∫_0^T W t dt
    have hconv_eq : HuntingtonCAG.conv (HuntingtonCAG.q m k0 k)
        (HuntingtonCAG.expKernel (m.gamma k)) T =
        Real.exp (-m.gamma k * T) * ∫ t in (0 : ℝ)..T, W t :=
      HuntingtonCAG.conv_expKernel_eq (HuntingtonCAG.q m k0 k) (m.gamma k) T
    have hm_eq : HuntingtonCAG.residenceTime m k0 k T = (∫ t in (0 : ℝ)..T, W t) / W T := by
      rw [HuntingtonCAG.theorem4_1_augmented_identity m hk T, HuntingtonCAG.conv_comm, hconv_eq]
      have hexp : Real.exp (-m.gamma k * T) * Real.exp (m.gamma k * T) = 1 := by
        rw [← Real.exp_add]; simp
      have hWT_ne : W T ≠ 0 := hWT_pos.ne'
      rw [eq_div_iff hWT_ne, div_mul_eq_mul_div, div_eq_iff hq_pos.ne']
      dsimp only [W]
      calc Real.exp (-m.gamma k * T) * (∫ t in (0 : ℝ)..T, Real.exp (m.gamma k * t) * HuntingtonCAG.q m k0 k t) *
              (Real.exp (m.gamma k * T) * HuntingtonCAG.q m k0 k T)
          = (Real.exp (-m.gamma k * T) * Real.exp (m.gamma k * T)) *
              ((∫ t in (0 : ℝ)..T, Real.exp (m.gamma k * t) * HuntingtonCAG.q m k0 k t) * HuntingtonCAG.q m k0 k T) := by ring
        _ = (∫ t in (0 : ℝ)..T, Real.exp (m.gamma k * t) * HuntingtonCAG.q m k0 k t) * HuntingtonCAG.q m k0 k T := by
            rw [hexp, one_mul]
    have hlog_eq : m.gamma k + HuntingtonCAG.qDeriv m k0 k T / HuntingtonCAG.q m k0 k T = W' T / W T := by
      dsimp [W, W']; field_simp [(Real.exp_pos _).ne', hq_pos.ne']
    dsimp only [m']
    rw [hlog_eq, hm_eq]
    have hrew : 1 - (W' T / W T) * ((∫ t in (0 : ℝ)..T, W t) / W T) =
        (W T ^ 2 - W' T * ∫ t in (0 : ℝ)..T, W t) / W T ^ 2 := by
      field_simp [hWT_pos.ne']
    rw [hrew]
    exact div_pos hint_pos (sq_pos_of_pos hWT_pos)
  exact ⟨hderiv, hpos⟩

/-- General non-homogeneous `Model` D-optimal design existence theorem on `[0, T_max]`:
for ANY `m : Model`, ANY `k > k0`, ANY budget `M > 0`, and ANY horizon `T_max > 0`,
there exists a strictly separated D-optimal observation age pair `0 < T₁* < T₂* ≤ T_max`
maximizing `det (modelFIM2 m k0 k M (1/2) (1/2) T₁ T₂)` over the entire feasible simplex
`0 ≤ T₁ ≤ T₂ ≤ T_max` (with strictly positive Fisher determinant). -/
theorem oed_general_model_existence (m : HuntingtonCAG.Model) {k0 k : ℕ} (hk : k0 < k)
    {M Tmax : ℝ} (hM : 0 < M) (hTmax : 0 < Tmax) :
    ∃ T1Star T2Star : ℝ,
      0 < T1Star ∧ T1Star < T2Star ∧ T2Star ≤ Tmax ∧
      0 < (modelFIM2 m k0 k M (1 / 2) (1 / 2) T1Star T2Star).det ∧
      ∀ T₁ T₂ : ℝ, 0 ≤ T₁ → T₁ ≤ T₂ → T₂ ≤ Tmax →
        (modelFIM2 m k0 k M (1 / 2) (1 / 2) T₁ T₂).det ≤
          (modelFIM2 m k0 k M (1 / 2) (1 / 2) T1Star T2Star).det := by
  let S : Set (ℝ × ℝ) := { p | 0 ≤ p.1 ∧ p.1 ≤ p.2 ∧ p.2 ≤ Tmax }
  have hS_sub : S ⊆ Set.Icc (0 : ℝ) Tmax ×ˢ Set.Icc (0 : ℝ) Tmax := fun p hp =>
    ⟨⟨hp.1, le_trans hp.2.1 hp.2.2⟩, ⟨le_trans hp.1 hp.2.1, hp.2.2⟩⟩
  have hS_closed : IsClosed S := by
    have h1 : IsClosed { p : ℝ × ℝ | (0 : ℝ) ≤ p.1 } := isClosed_le continuous_const continuous_fst
    have h2 : IsClosed { p : ℝ × ℝ | p.1 ≤ p.2 } := isClosed_le continuous_fst continuous_snd
    have h3 : IsClosed { p : ℝ × ℝ | p.2 ≤ Tmax } := isClosed_le continuous_snd continuous_const
    exact h1.inter (h2.inter h3)
  have hS_compact : IsCompact S :=
    (isCompact_Icc.prod isCompact_Icc).of_isClosed_subset hS_closed hS_sub
  have hS_nonempty : S.Nonempty := ⟨(0, 0), ⟨le_rfl, le_rfl, hTmax.le⟩⟩
  have hcont : ContinuousOn (detObj m k0 k M) S := by
    unfold detObj
    have hq1 : ContinuousOn (fun p : ℝ × ℝ => HuntingtonCAG.q m k0 k p.1) S :=
      ((HuntingtonCAG.q_continuous m k0 k).comp continuous_fst).continuousOn
    have hq2 : ContinuousOn (fun p : ℝ × ℝ => HuntingtonCAG.q m k0 k p.2) S :=
      ((HuntingtonCAG.q_continuous m k0 k).comp continuous_snd).continuousOn
    have hm1 : ContinuousOn (fun p : ℝ × ℝ => HuntingtonCAG.residenceTime m k0 k p.1) S :=
      (continuousOn_residenceTime m hk).comp continuous_fst.continuousOn (fun p hp => hp.1)
    have hm2 : ContinuousOn (fun p : ℝ × ℝ => HuntingtonCAG.residenceTime m k0 k p.2) S :=
      (continuousOn_residenceTime m hk).comp continuous_snd.continuousOn
        (fun p hp => le_trans hp.1 hp.2.1)
    have hprod_q : ContinuousOn (fun p : ℝ × ℝ =>
        M ^ 2 * ((1 / 2 : ℝ) * (1 / 2)) *
          (HuntingtonCAG.q m k0 k p.1 * HuntingtonCAG.q m k0 k p.2)) S :=
      continuousOn_const.mul (hq1.mul hq2)
    have hdiff_m : ContinuousOn (fun p : ℝ × ℝ =>
        (HuntingtonCAG.residenceTime m k0 k p.2 - HuntingtonCAG.residenceTime m k0 k p.1) ^ 2) S :=
      (hm2.sub hm1).pow 2
    exact hprod_q.mul hdiff_m
  obtain ⟨⟨T1Star, T2Star⟩, hmem, hmax⟩ := hS_compact.exists_isMaxOn hS_nonempty hcont
  have hmem1 : 0 ≤ T1Star := hmem.1
  have hmem12 : T1Star ≤ T2Star := hmem.2.1
  have hmem2 : T2Star ≤ Tmax := hmem.2.2
  -- Show detObj > 0 by comparing with interior test pair (Tmax / 3, 2 * Tmax / 3)
  have htest_mem : (Tmax / 3, 2 * Tmax / 3) ∈ S := ⟨by linarith, by linarith, by linarith⟩
  have htest_pos : 0 < detObj m k0 k M (Tmax / 3, 2 * Tmax / 3) := by
    unfold detObj
    have ht1 : 0 < Tmax / 3 := by linarith
    have ht12 : Tmax / 3 < 2 * Tmax / 3 := by linarith
    have hq1 : 0 < HuntingtonCAG.q m k0 k (Tmax / 3) := HuntingtonCAG.q_pos m hk.le ht1
    have hq2 : 0 < HuntingtonCAG.q m k0 k (2 * Tmax / 3) :=
      HuntingtonCAG.q_pos m hk.le (lt_trans ht1 ht12)
    have hdm : 0 < HuntingtonCAG.residenceTime m k0 k (2 * Tmax / 3) -
        HuntingtonCAG.residenceTime m k0 k (Tmax / 3) :=
      sub_pos.mpr ((HuntingtonCAG.lawA_q m (k0 := k0) (k := k - 1) (by omega) ht1 ht12).1 (m.gamma k))
    positivity
  have hopt_obj_pos : 0 < detObj m k0 k M (T1Star, T2Star) :=
    lt_of_lt_of_le htest_pos (hmax htest_mem)
  have hT1_pos : 0 < T1Star := by
    rcases eq_or_lt_of_le hmem1 with h0 | hpos
    · exfalso
      have hdet0 : detObj m k0 k M (T1Star, T2Star) = 0 := by
        unfold detObj
        rw [← h0, HuntingtonCAG.q_zero_ne m (by omega)]
        ring
      linarith only [hopt_obj_pos, hdet0]
    · exact hpos
  have hT12_lt : T1Star < T2Star := by
    rcases eq_or_lt_of_le hmem12 with heq | hlt
    · exfalso
      have hdet0 : detObj m k0 k M (T1Star, T2Star) = 0 := by
        unfold detObj; rw [heq]; ring
      linarith only [hopt_obj_pos, hdet0]
    · exact hlt
  have hopt_pos : 0 < (modelFIM2 m k0 k M (1 / 2) (1 / 2) T1Star T2Star).det := by
    rw [← detObj_eq_det]; exact hopt_obj_pos
  refine ⟨T1Star, T2Star, hT1_pos, hT12_lt, hmem2, hopt_pos, fun T₁ T₂ h1 h12 h2 => ?_⟩
  rw [← detObj_eq_det, ← detObj_eq_det]
  exact hmax ⟨h1, h12, h2⟩

/-- General non-homogeneous `Model` Euler–Lagrange Stationarity & Peak-Bracketing Theorem:
for ANY `m : Model`, ANY `k > k0`, ANY budget `M > 0`, and ANY interior D-optimal pair
`0 < T₁* < T₂* < T_max` maximizing `det (modelFIM2 m k0 k M (1/2) (1/2) T₁ T₂)` on
`0 ≤ T₁ ≤ T₂ ≤ T_max`:
1. Exact Euler–Lagrange first-order equations:
   `q'_k(T₁*) / q_k(T₁*) = 2 * m'_k(T₁*) / (m_k(T₂*) - m_k(T₁*))`,
   `q'_k(T₂*) / q_k(T₂*) = -2 * m'_k(T₂*) / (m_k(T₂*) - m_k(T₁*))`.
2. Peak-Bracketing Law: `0 < q'_k(T₁*)` (strictly pre-peak rising occupancy) AND
   `q'_k(T₂*) < 0` (strictly post-peak falling occupancy)! -/
theorem oed_general_model_peak_bracketing (m : HuntingtonCAG.Model) {k0 k : ℕ} (hk : k0 < k)
    {M Tmax T1Star T2Star : ℝ} (hM : 0 < M)
    (h1_pos : 0 < T1Star) (h12_lt : T1Star < T2Star) (h2_lt : T2Star < Tmax)
    (hmax : ∀ T₁ T₂ : ℝ, 0 ≤ T₁ → T₁ ≤ T₂ → T₂ ≤ Tmax →
      (modelFIM2 m k0 k M (1 / 2) (1 / 2) T₁ T₂).det ≤
        (modelFIM2 m k0 k M (1 / 2) (1 / 2) T1Star T2Star).det) :
    let m1' := 1 - (m.gamma k + HuntingtonCAG.qDeriv m k0 k T1Star / HuntingtonCAG.q m k0 k T1Star) *
      HuntingtonCAG.residenceTime m k0 k T1Star
    let m2' := 1 - (m.gamma k + HuntingtonCAG.qDeriv m k0 k T2Star / HuntingtonCAG.q m k0 k T2Star) *
      HuntingtonCAG.residenceTime m k0 k T2Star
    let Δm := HuntingtonCAG.residenceTime m k0 k T2Star - HuntingtonCAG.residenceTime m k0 k T1Star
    HuntingtonCAG.qDeriv m k0 k T1Star / HuntingtonCAG.q m k0 k T1Star = 2 * m1' / Δm ∧
    HuntingtonCAG.qDeriv m k0 k T2Star / HuntingtonCAG.q m k0 k T2Star = -(2 * m2' / Δm) ∧
    0 < HuntingtonCAG.qDeriv m k0 k T1Star ∧
    HuntingtonCAG.qDeriv m k0 k T2Star < 0 := by
  intro m1' m2' Δm
  have h2_pos : 0 < T2Star := lt_trans h1_pos h12_lt
  have hq1_pos : 0 < HuntingtonCAG.q m k0 k T1Star := HuntingtonCAG.q_pos m hk.le h1_pos
  have hq2_pos : 0 < HuntingtonCAG.q m k0 k T2Star := HuntingtonCAG.q_pos m hk.le h2_pos
  have hΔm_pos : 0 < Δm := sub_pos.mpr
    ((HuntingtonCAG.lawA_q m (k0 := k0) (k := k - 1) (by omega) h1_pos h12_lt).1 (m.gamma k))
  have hm1 := hasDerivAt_residenceTime_and_pos m hk h1_pos
  have hm2 := hasDerivAt_residenceTime_and_pos m hk h2_pos
  -- 1D slice in T₁ at fixed T₂* has local max at T₁* ∈ (0, T₂*)
  let f₁ : ℝ → ℝ := fun T₁ =>
    HuntingtonCAG.q m k0 k T₁ *
      (HuntingtonCAG.residenceTime m k0 k T2Star - HuntingtonCAG.residenceTime m k0 k T₁) ^ 2
  have hf1_local : IsLocalMax f₁ T1Star := by
    have hIoo : Set.Ioo (0 : ℝ) T2Star ∈ 𝓝 T1Star := Ioo_mem_nhds h1_pos h12_lt
    filter_upwards [hIoo] with T₁ hT₁
    have hle := hmax T₁ T2Star hT₁.1.le hT₁.2.le h2_lt.le
    unfold modelFIM2 at hle
    rw [oed_fim2_det_formula, oed_fim2_det_formula] at hle
    have hC : 0 < M ^ 2 * ((1 / 2 : ℝ) * (1 / 2)) * HuntingtonCAG.q m k0 k T2Star := by positivity
    have hrew1 : M ^ 2 * ((1 / 2 : ℝ) * (1 / 2)) *
        (HuntingtonCAG.q m k0 k T₁ * HuntingtonCAG.q m k0 k T2Star) *
        (HuntingtonCAG.residenceTime m k0 k T2Star - HuntingtonCAG.residenceTime m k0 k T₁) ^ 2 =
        (M ^ 2 * ((1 / 2 : ℝ) * (1 / 2)) * HuntingtonCAG.q m k0 k T2Star) * f₁ T₁ := by
      dsimp [f₁]; ring
    have hrew2 : M ^ 2 * ((1 / 2 : ℝ) * (1 / 2)) *
        (HuntingtonCAG.q m k0 k T1Star * HuntingtonCAG.q m k0 k T2Star) *
        (HuntingtonCAG.residenceTime m k0 k T2Star - HuntingtonCAG.residenceTime m k0 k T1Star) ^ 2 =
        (M ^ 2 * ((1 / 2 : ℝ) * (1 / 2)) * HuntingtonCAG.q m k0 k T2Star) * f₁ T1Star := by
      dsimp [f₁]; ring
    rw [hrew1, hrew2] at hle
    exact le_of_mul_le_mul_left hle hC
  have hf1_deriv : HasDerivAt f₁
      (HuntingtonCAG.qDeriv m k0 k T1Star * Δm ^ 2 -
        2 * HuntingtonCAG.q m k0 k T1Star * Δm * m1') T1Star := by
    have hd_sub : HasDerivAt (fun T₁ => HuntingtonCAG.residenceTime m k0 k T2Star -
        HuntingtonCAG.residenceTime m k0 k T₁) (-m1') T1Star :=
      ((hasDerivAt_const T1Star _).sub hm1.1).congr_deriv (by ring)
    have hd_sq : HasDerivAt (fun T₁ => (HuntingtonCAG.residenceTime m k0 k T2Star -
        HuntingtonCAG.residenceTime m k0 k T₁) ^ 2) (2 * Δm * (-m1')) T1Star := by
      have hmul : HasDerivAt (fun T₁ =>
          (HuntingtonCAG.residenceTime m k0 k T2Star - HuntingtonCAG.residenceTime m k0 k T₁) *
          (HuntingtonCAG.residenceTime m k0 k T2Star - HuntingtonCAG.residenceTime m k0 k T₁))
          (2 * Δm * (-m1')) T1Star := (hd_sub.mul hd_sub).congr_deriv (by dsimp [Δm]; ring)
      have hfn : (fun T₁ =>
          (HuntingtonCAG.residenceTime m k0 k T2Star - HuntingtonCAG.residenceTime m k0 k T₁) *
          (HuntingtonCAG.residenceTime m k0 k T2Star - HuntingtonCAG.residenceTime m k0 k T₁)) =
          fun T₁ => (HuntingtonCAG.residenceTime m k0 k T2Star -
            HuntingtonCAG.residenceTime m k0 k T₁) ^ 2 := by ext T₁; ring
      rwa [hfn] at hmul
    exact ((HuntingtonCAG.hasDerivAt_q m k0 k T1Star).mul hd_sq).congr_deriv (by dsimp [Δm]; ring)
  have hf1_zero : HuntingtonCAG.qDeriv m k0 k T1Star * Δm ^ 2 -
      2 * HuntingtonCAG.q m k0 k T1Star * Δm * m1' = 0 :=
    hf1_local.hasDerivAt_eq_zero hf1_deriv
  -- 1D slice in T₂ at fixed T₁* has local max at T₂* ∈ (T₁*, Tmax)
  let f₂ : ℝ → ℝ := fun T₂ =>
    HuntingtonCAG.q m k0 k T₂ *
      (HuntingtonCAG.residenceTime m k0 k T₂ - HuntingtonCAG.residenceTime m k0 k T1Star) ^ 2
  have hf2_local : IsLocalMax f₂ T2Star := by
    have hIoo : Set.Ioo T1Star Tmax ∈ 𝓝 T2Star := Ioo_mem_nhds h12_lt h2_lt
    filter_upwards [hIoo] with T₂ hT₂
    have hle := hmax T1Star T₂ h1_pos.le hT₂.1.le hT₂.2.le
    unfold modelFIM2 at hle
    rw [oed_fim2_det_formula, oed_fim2_det_formula] at hle
    have hC : 0 < M ^ 2 * ((1 / 2 : ℝ) * (1 / 2)) * HuntingtonCAG.q m k0 k T1Star := by positivity
    have hrew1 : M ^ 2 * ((1 / 2 : ℝ) * (1 / 2)) *
        (HuntingtonCAG.q m k0 k T1Star * HuntingtonCAG.q m k0 k T₂) *
        (HuntingtonCAG.residenceTime m k0 k T₂ - HuntingtonCAG.residenceTime m k0 k T1Star) ^ 2 =
        (M ^ 2 * ((1 / 2 : ℝ) * (1 / 2)) * HuntingtonCAG.q m k0 k T1Star) * f₂ T₂ := by
      dsimp [f₂]; ring
    have hrew2 : M ^ 2 * ((1 / 2 : ℝ) * (1 / 2)) *
        (HuntingtonCAG.q m k0 k T1Star * HuntingtonCAG.q m k0 k T2Star) *
        (HuntingtonCAG.residenceTime m k0 k T2Star - HuntingtonCAG.residenceTime m k0 k T1Star) ^ 2 =
        (M ^ 2 * ((1 / 2 : ℝ) * (1 / 2)) * HuntingtonCAG.q m k0 k T1Star) * f₂ T2Star := by
      dsimp [f₂]; ring
    rw [hrew1, hrew2] at hle
    exact le_of_mul_le_mul_left hle hC
  have hf2_deriv : HasDerivAt f₂
      (HuntingtonCAG.qDeriv m k0 k T2Star * Δm ^ 2 +
        2 * HuntingtonCAG.q m k0 k T2Star * Δm * m2') T2Star := by
    have hd_sub : HasDerivAt (fun T₂ => HuntingtonCAG.residenceTime m k0 k T₂ -
        HuntingtonCAG.residenceTime m k0 k T1Star) m2' T2Star :=
      (hm2.1.sub (hasDerivAt_const T2Star _)).congr_deriv (by ring)
    have hd_sq : HasDerivAt (fun T₂ => (HuntingtonCAG.residenceTime m k0 k T₂ -
        HuntingtonCAG.residenceTime m k0 k T1Star) ^ 2) (2 * Δm * m2') T2Star := by
      have hmul : HasDerivAt (fun T₂ =>
          (HuntingtonCAG.residenceTime m k0 k T₂ - HuntingtonCAG.residenceTime m k0 k T1Star) *
          (HuntingtonCAG.residenceTime m k0 k T₂ - HuntingtonCAG.residenceTime m k0 k T1Star))
          (2 * Δm * m2') T2Star := (hd_sub.mul hd_sub).congr_deriv (by dsimp [Δm]; ring)
      have hfn : (fun T₂ =>
          (HuntingtonCAG.residenceTime m k0 k T₂ - HuntingtonCAG.residenceTime m k0 k T1Star) *
          (HuntingtonCAG.residenceTime m k0 k T₂ - HuntingtonCAG.residenceTime m k0 k T1Star)) =
          fun T₂ => (HuntingtonCAG.residenceTime m k0 k T₂ -
            HuntingtonCAG.residenceTime m k0 k T1Star) ^ 2 := by ext T₂; ring
      rwa [hfn] at hmul
    exact ((HuntingtonCAG.hasDerivAt_q m k0 k T2Star).mul hd_sq).congr_deriv (by dsimp [Δm]; ring)
  have hf2_zero : HuntingtonCAG.qDeriv m k0 k T2Star * Δm ^ 2 +
      2 * HuntingtonCAG.q m k0 k T2Star * Δm * m2' = 0 :=
    hf2_local.hasDerivAt_eq_zero hf2_deriv
  have hel1 : HuntingtonCAG.qDeriv m k0 k T1Star / HuntingtonCAG.q m k0 k T1Star = 2 * m1' / Δm := by
    field_simp [hq1_pos.ne', hΔm_pos.ne']
    have : (HuntingtonCAG.qDeriv m k0 k T1Star * Δm - 2 * HuntingtonCAG.q m k0 k T1Star * m1') * Δm = 0 := by
      linarith [hf1_zero]
    have h0 := (mul_eq_zero.mp this).resolve_right hΔm_pos.ne'
    linarith
  have hel2 : HuntingtonCAG.qDeriv m k0 k T2Star / HuntingtonCAG.q m k0 k T2Star = -(2 * m2' / Δm) := by
    field_simp [hq2_pos.ne', hΔm_pos.ne']
    have : (HuntingtonCAG.qDeriv m k0 k T2Star * Δm + 2 * HuntingtonCAG.q m k0 k T2Star * m2') * Δm = 0 := by
      linarith [hf2_zero]
    have h0 := (mul_eq_zero.mp this).resolve_right hΔm_pos.ne'
    linarith
  have hqd1_pos : 0 < HuntingtonCAG.qDeriv m k0 k T1Star := by
    have hdiv : 0 < HuntingtonCAG.qDeriv m k0 k T1Star / HuntingtonCAG.q m k0 k T1Star := by
      rw [hel1]; exact div_pos (mul_pos two_pos hm1.2) hΔm_pos
    exact (div_pos_iff_of_pos_right hq1_pos).mp hdiv
  have hqd2_neg : HuntingtonCAG.qDeriv m k0 k T2Star < 0 := by
    have hdiv : HuntingtonCAG.qDeriv m k0 k T2Star / HuntingtonCAG.q m k0 k T2Star < 0 := by
      rw [hel2]; exact neg_lt_zero.mpr (div_pos (mul_pos two_pos hm2.2) hΔm_pos)
    exact (div_neg_iff.mp hdiv).resolve_left (fun h => not_lt.mpr hq2_pos.le h.2) |>.1
  exact ⟨hel1, hel2, hqd1_pos, hqd2_neg⟩

end HuntingtonCAG.OptimalDesign
