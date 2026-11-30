import Mathlib.Analysis.SpecialFunctions.ExpDeriv
import Mathlib.Analysis.SpecialFunctions.Log.Deriv
import Mathlib.Analysis.SpecialFunctions.Pow.Real
import Mathlib.MeasureTheory.Integral.IntervalIntegral.FundThmCalculus
import Mathlib.MeasureTheory.Integral.IntervalIntegral.IntegrationByParts
import Mathlib.Analysis.Calculus.ParametricIntervalIntegral
import Mathlib.Topology.Algebra.InfiniteSum.Order
import Mathlib.Topology.Algebra.InfiniteSum.Ring
import Mathlib.LinearAlgebra.Matrix.Determinant.Basic

/-!
# Joint Identifiability, Aliasing, and Conditioning of Somatic CAG Repeat Expansion
# and Threshold Neuronal Loss from Cross-Sectional Snapshots

Machine-checked Lean 4 formalization of the pure birth-with-killing continuous-time
Markov chain (CTMC) model for somatic DNA repeat expansion (`k → k + 1` at rate `λ_k > 0`)
and length-dependent neuronal death (`k → Δ` at hazard `μ_k ≥ 0`).

## Contents
1. **Section 1 (Volterra Convolution & Lemma 1)**: Exponential kernels, one-sided
   convolution, forward/backward Kolmogorov ODEs, exact positivity, survival fraction
   `S_{k₀}(t)`, conditioned survivor distribution `p_{k₀,t}(k)`, and the non-explosive
   survival identity `S_{k₀}(T) = 1 ↔ ∀ k ≥ k₀, μ_k = 0`.
2. **Section 2 (Core Analytical Engine — Lemmas 2, 3, 4, 6)**: Elementary strict
   log-concavity `(log q_{k₀,k})'' < 0`, strict Monotone Likelihood Ratio Laws A
   (age-ordering) and B (allele-ordering), self-contained Karlin–Proschan MLR
   convolution preservation, and the exact closed-form affine-exit-rate identity.
3. **Section 3 (Theorem 1 — Single-Snapshot Dichotomy)**: Zero-death rigidity
   (`S_{k₀}(T) = 1`), universal continuous non-explosive aliasing whenever `S_{k₀}(T) < 1`,
   and explicit closed-form affine-death aliasing.
4. **Section 4 (Theorem 2 — Two-Age Global Uniqueness & Gauge)**: Exact conditioned-only
   constant-shift gauge characterization, single-survival-count global injectivity,
   and closed-form algebraic recovery of `S_{k₀}(T₂)`.
5. **Section 5 (Theorem 3 & Corollary 3.1 — Multi-Allele Classification & HD Cohort Paradox)**:
   Sufficient seed + gap-≤2 global injectivity (forward Type 1/2 seed + backward Gap-1/2
   recovery), the non-asymptotic Huntington's Cohort Paradox (strictly decreasing ages
   always fail global injectivity for every `r ≥ 1`), leading gap-≥3 permutation aliasing,
   two-snapshot allele-gap aliasing (`k₁ ≥ k₀ + 2`), mixed survival-count failure across
   distinct alleles, and the complete iff classification for all 2-snapshot designs.
6. **Section 6 (Theorem 4 — Block-Triangular Log-Jacobian & Residence-Time Conditioning)**:
   Exact augmented residence-time identity `m_k(T) = (e_{γ_k} ⋆ q_k)(T) / q_k(T)`,
   `2 × 2` log-Jacobian determinant `det(J_k) = -(m_k(T₂) - m_k(T₁)) < 0`,
   constant-rate closed form `T / (k - k₀ + 1)`, and exact `O(γ_k⁻²)` asymptotic collapse.
-/

open MeasureTheory Filter Topology Set
open scoped BigOperators

namespace HuntingtonCAG

/-! ## Section 1: Volterra Convolution Engine & CTMC Kolmogorov ODEs (Lemma 1) -/

/-- Exponential kernel `e_γ(t) = exp (-γ * t)`. -/
noncomputable def expKernel (γ t : ℝ) : ℝ := Real.exp (-γ * t)

/-- One-sided Volterra convolution `(f ⋆ g)(t) = ∫ s in 0..t, f s * g (t - s)`. -/
noncomputable def conv (f g : ℝ → ℝ) (t : ℝ) : ℝ :=
  ∫ s in (0 : ℝ)..t, f s * g (t - s)

lemma expKernel_zero (γ : ℝ) : expKernel γ 0 = 1 := by
  simp [expKernel]

lemma expKernel_pos (γ t : ℝ) : 0 < expKernel γ t :=
  Real.exp_pos _

lemma expKernel_continuous (γ : ℝ) : Continuous (expKernel γ) :=
  Real.continuous_exp.comp (continuous_const.mul continuous_id)

lemma hasDerivAt_expKernel (γ t : ℝ) :
    HasDerivAt (expKernel γ) (-γ * expKernel γ t) t := by
  have h1 : HasDerivAt (fun x : ℝ => -γ * x) (-γ) t := by
    simpa using (hasDerivAt_id t).const_mul (-γ)
  have h2 : HasDerivAt (fun x : ℝ => Real.exp (-γ * x)) (Real.exp (-γ * t) * (-γ)) t :=
    h1.exp
  exact h2.congr_deriv (by unfold expKernel; ring)

lemma conv_zero (f g : ℝ → ℝ) : conv f g 0 = 0 := by
  simp [conv]

lemma conv_comm (f g : ℝ → ℝ) (t : ℝ) : conv f g t = conv g f t := by
  unfold conv
  have h := intervalIntegral.integral_comp_sub_left (fun s => f s * g (t - s)) t (a := (0 : ℝ)) (b := t)
  simp only [sub_zero, sub_self] at h
  rw [← h]
  refine intervalIntegral.integral_congr fun s _ => ?_
  ring_nf

lemma conv_expKernel_eq (f : ℝ → ℝ) (γ t : ℝ) :
    conv f (expKernel γ) t = Real.exp (-γ * t) * ∫ s in (0 : ℝ)..t, Real.exp (γ * s) * f s := by
  unfold conv expKernel
  rw [← intervalIntegral.integral_const_mul]
  refine intervalIntegral.integral_congr fun s _ => ?_
  have h1 : Real.exp (-γ * (t - s)) = Real.exp (-γ * t) * Real.exp (γ * s) := by
    rw [← Real.exp_add]
    congr 1
    ring
  rw [h1]
  ring

lemma conv_const_mul_left (c : ℝ) (f g : ℝ → ℝ) (t : ℝ) :
    conv (fun s => c * f s) g t = c * conv f g t := by
  unfold conv
  rw [← intervalIntegral.integral_const_mul]
  refine intervalIntegral.integral_congr fun s _ => by ring

lemma conv_const_mul_right (c : ℝ) (f g : ℝ → ℝ) (t : ℝ) :
    conv f (fun s => c * g s) t = c * conv f g t := by
  rw [conv_comm, conv_const_mul_left, conv_comm]

lemma conv_tilt (c : ℝ) (f g : ℝ → ℝ) (t : ℝ) :
    Real.exp (c * t) * conv f g t =
      conv (fun s => Real.exp (c * s) * f s) (fun s => Real.exp (c * s) * g s) t := by
  unfold conv
  rw [← intervalIntegral.integral_const_mul]
  refine intervalIntegral.integral_congr fun s _ => ?_
  have hexp : Real.exp (c * t) = Real.exp (c * s) * Real.exp (c * (t - s)) := by
    rw [← Real.exp_add]
    congr 1
    ring
  rw [hexp]
  ring

lemma hasDerivAt_conv_expKernel {f : ℝ → ℝ} (hf : Continuous f) (γ t : ℝ) :
    HasDerivAt (conv f (expKernel γ)) (f t - γ * conv f (expKernel γ) t) t := by
  have heq : conv f (expKernel γ) =
      fun x => Real.exp (-γ * x) * ∫ s in (0 : ℝ)..x, Real.exp (γ * s) * f s := by
    ext x
    exact conv_expKernel_eq f γ x
  rw [heq]
  have hw : Continuous (fun s => Real.exp (γ * s) * f s) :=
    (Real.continuous_exp.comp (continuous_const.mul continuous_id)).mul hf
  have hInt : HasDerivAt (fun x => ∫ s in (0 : ℝ)..x, Real.exp (γ * s) * f s)
      (Real.exp (γ * t) * f t) t :=
    intervalIntegral.integral_hasDerivAt_right (hw.intervalIntegrable 0 t)
      (hw.stronglyMeasurableAtFilter volume (𝓝 t)) hw.continuousAt
  have hExp : HasDerivAt (fun x => Real.exp (-γ * x)) (-γ * Real.exp (-γ * t)) t :=
    hasDerivAt_expKernel γ t
  refine (hExp.mul hInt).congr_deriv ?_
  have hcancel : Real.exp (-γ * t) * Real.exp (γ * t) = 1 := by
    rw [← Real.exp_add]
    simp
  calc
    -γ * Real.exp (-γ * t) * (∫ s in (0 : ℝ)..t, Real.exp (γ * s) * f s) +
          Real.exp (-γ * t) * (Real.exp (γ * t) * f t)
        = (Real.exp (-γ * t) * Real.exp (γ * t)) * f t -
          γ * (Real.exp (-γ * t) * ∫ s in (0 : ℝ)..t, Real.exp (γ * s) * f s) := by ring
    _ = f t - γ * (Real.exp (-γ * t) * ∫ s in (0 : ℝ)..t, Real.exp (γ * s) * f s) := by
          rw [hcancel, one_mul]

lemma continuous_conv_expKernel {f : ℝ → ℝ} (hf : Continuous f) (γ : ℝ) :
    Continuous (conv f (expKernel γ)) :=
  continuous_iff_continuousAt.mpr fun t => (hasDerivAt_conv_expKernel hf γ t).continuousAt

/-- Uniqueness of solutions to the linear first-order ODE `h'(t) = u(t) - γ h(t)`. -/
lemma ode_unique {h₁ h₂ u : ℝ → ℝ} {γ : ℝ}
    (hh₁ : ∀ t, HasDerivAt h₁ (u t - γ * h₁ t) t)
    (hh₂ : ∀ t, HasDerivAt h₂ (u t - γ * h₂ t) t)
    (h0 : h₁ 0 = h₂ 0) (t : ℝ) : h₁ t = h₂ t := by
  let g : ℝ → ℝ := fun x => Real.exp (γ * x) * (h₁ x - h₂ x)
  have hg : ∀ x, HasDerivAt g 0 x := by
    intro x
    have hExp : HasDerivAt (fun y => Real.exp (γ * y)) (γ * Real.exp (γ * x)) x := by
      have h1 : HasDerivAt (fun y : ℝ => γ * y) γ x := by
        simpa using (hasDerivAt_id x).const_mul γ
      simpa [mul_comm] using h1.exp
    have hDiff : HasDerivAt (fun y => h₁ y - h₂ y) (-γ * (h₁ x - h₂ x)) x :=
      ((hh₁ x).sub (hh₂ x)).congr_deriv (by ring)
    exact (hExp.mul hDiff).congr_deriv (by ring)
  have hconst : g t = g 0 := is_const_of_deriv_eq_zero
    (fun x => (hg x).differentiableAt) (fun x => (hg x).deriv) t 0
  have hg0 : g 0 = 0 := by simp [g, h0]
  rw [hg0] at hconst
  have hpos : Real.exp (γ * t) ≠ 0 := (Real.exp_pos _).ne'
  have hsub : h₁ t - h₂ t = 0 := (mul_eq_zero.mp hconst).resolve_left hpos
  linarith

/-- If `v(0) = 0` and `v'(t) = u(t) - b * v(t)`, then `h(t) = (v ⋆ e_a)(t)` satisfies
`h'(t) = (u ⋆ e_a)(t) - b * h(t)`. -/
lemma hasDerivAt_conv_expKernel_of_ode {u v : ℝ → ℝ} {a b : ℝ}
    (hu : Continuous u) (hv : Continuous v)
    (hv_ode : ∀ t, HasDerivAt v (u t - b * v t) t) (hv0 : v 0 = 0) (t : ℝ) :
    HasDerivAt (conv v (expKernel a))
      (conv u (expKernel a) t - b * conv v (expKernel a) t) t := by
  have h1 := hasDerivAt_conv_expKernel hv a t
  -- Integration by parts on ∫_0^t exp(a*s) * v'(s) ds
  have hExp : ∀ x ∈ Set.uIcc (0 : ℝ) t,
      HasDerivAt (fun s => Real.exp (a * s)) (a * Real.exp (a * x)) x := fun x _ => by
    have hlin : HasDerivAt (fun s : ℝ => a * s) a x := by
      simpa using (hasDerivAt_id x).const_mul a
    simpa [mul_comm] using hlin.exp
  have hExp'_int : IntervalIntegrable (fun s => a * Real.exp (a * s)) volume 0 t :=
    (continuous_const.mul (Real.continuous_exp.comp (continuous_const.mul continuous_id))).intervalIntegrable 0 t
  have hv'_int : IntervalIntegrable (fun s => u s - b * v s) volume 0 t :=
    (hu.sub (continuous_const.mul hv)).intervalIntegrable 0 t
  have hibp := intervalIntegral.integral_mul_deriv_eq_deriv_mul hExp
    (fun x _ => hv_ode x) hExp'_int hv'_int
  have hsplit : ∫ s in (0 : ℝ)..t, Real.exp (a * s) * (u s - b * v s) =
      (∫ s in (0 : ℝ)..t, Real.exp (a * s) * u s) -
      b * (∫ s in (0 : ℝ)..t, Real.exp (a * s) * v s) := by
    have heq : (fun s => Real.exp (a * s) * (u s - b * v s)) =
        fun s => Real.exp (a * s) * u s - b * (Real.exp (a * s) * v s) := by
      ext s; ring
    rw [heq, intervalIntegral.integral_sub, intervalIntegral.integral_const_mul]
    · exact ((Real.continuous_exp.comp (continuous_const.mul continuous_id)).mul hu).intervalIntegrable 0 t
    · exact (continuous_const.mul ((Real.continuous_exp.comp (continuous_const.mul continuous_id)).mul hv)).intervalIntegrable 0 t
  have hconst : ∫ s in (0 : ℝ)..t, a * Real.exp (a * s) * v s =
      a * ∫ s in (0 : ℝ)..t, Real.exp (a * s) * v s := by
    rw [← intervalIntegral.integral_const_mul]
    refine intervalIntegral.integral_congr fun s _ => by ring
  rw [hsplit, hconst, hv0, mul_zero, sub_zero] at hibp
  have hmul : Real.exp (-a * t) * (Real.exp (a * t) * v t -
      a * ∫ s in (0 : ℝ)..t, Real.exp (a * s) * v s) =
      Real.exp (-a * t) * ((∫ s in (0 : ℝ)..t, Real.exp (a * s) * u s) -
      b * ∫ s in (0 : ℝ)..t, Real.exp (a * s) * v s) := by
    rw [hibp]
  have hcancel : Real.exp (-a * t) * Real.exp (a * t) = 1 := by
    rw [← Real.exp_add]; simp
  have hident : v t - a * conv v (expKernel a) t =
      conv u (expKernel a) t - b * conv v (expKernel a) t := by
    rw [conv_expKernel_eq v a t, conv_expKernel_eq u a t]
    have hL : Real.exp (-a * t) * (Real.exp (a * t) * v t -
        a * ∫ s in (0 : ℝ)..t, Real.exp (a * s) * v s) =
        v t - a * (Real.exp (-a * t) * ∫ s in (0 : ℝ)..t, Real.exp (a * s) * v s) := by
      calc Real.exp (-a * t) * (Real.exp (a * t) * v t -
            a * ∫ s in (0 : ℝ)..t, Real.exp (a * s) * v s)
          = (Real.exp (-a * t) * Real.exp (a * t)) * v t -
            a * (Real.exp (-a * t) * ∫ s in (0 : ℝ)..t, Real.exp (a * s) * v s) := by ring
        _ = v t - a * (Real.exp (-a * t) * ∫ s in (0 : ℝ)..t, Real.exp (a * s) * v s) := by
            rw [hcancel, one_mul]
    linarith [hmul, hL]
  rwa [hident] at h1

/-- Commutativity of successive exponential-kernel convolutions:
`((f ⋆ e_a) ⋆ e_b)(t) = ((f ⋆ e_b) ⋆ e_a)(t)` for any continuous `f` and `a, b ∈ ℝ`. -/
lemma conv_expKernel_comm {f : ℝ → ℝ} (hf : Continuous f) (a b t : ℝ) :
    conv (conv f (expKernel a)) (expKernel b) t =
      conv (conv f (expKernel b)) (expKernel a) t := by
  refine ode_unique (u := conv f (expKernel a)) (γ := b) ?_ ?_ ?_ t
  · intro x
    exact hasDerivAt_conv_expKernel (continuous_conv_expKernel hf a) b x
  · intro x
    exact hasDerivAt_conv_expKernel_of_ode hf (continuous_conv_expKernel hf b)
      (hasDerivAt_conv_expKernel hf b) (conv_zero f (expKernel b)) x
  · simp [conv_zero]

/-- Double convolution with the same exponential kernel equals the first-moment integral:
`((f ⋆ e_γ) ⋆ e_γ)(t) = ∫ u in 0..t, u * exp (-γ * u) * f (t - u)`. -/
lemma conv_expKernel_self_eq {f : ℝ → ℝ} (hf : Continuous f) (γ t : ℝ) :
    conv (conv f (expKernel γ)) (expKernel γ) t =
      ∫ u in (0 : ℝ)..t, u * Real.exp (-γ * u) * f (t - u) := by
  let w : ℝ → ℝ := fun s => Real.exp (γ * s) * f s
  have hw : Continuous w :=
    (Real.continuous_exp.comp (continuous_const.mul continuous_id)).mul hf
  have h1 : ∀ x, Real.exp (γ * x) * conv (conv f (expKernel γ)) (expKernel γ) x =
      ∫ u in (0 : ℝ)..x, ∫ s in (0 : ℝ)..u, w s := by
    intro x
    rw [conv_expKernel_eq (conv f (expKernel γ)) γ x]
    have hc : Real.exp (γ * x) * Real.exp (-γ * x) = 1 := by rw [← Real.exp_add]; simp
    calc Real.exp (γ * x) * (Real.exp (-γ * x) *
          ∫ u in (0 : ℝ)..x, Real.exp (γ * u) * conv f (expKernel γ) u)
        = (Real.exp (γ * x) * Real.exp (-γ * x)) *
          ∫ u in (0 : ℝ)..x, Real.exp (γ * u) * conv f (expKernel γ) u := by ring
      _ = ∫ u in (0 : ℝ)..x, Real.exp (γ * u) * conv f (expKernel γ) u := by rw [hc, one_mul]
      _ = ∫ u in (0 : ℝ)..x, ∫ s in (0 : ℝ)..u, w s := by
          refine intervalIntegral.integral_congr fun u _ => ?_
          rw [conv_expKernel_eq f γ u]
          have hcu : Real.exp (γ * u) * Real.exp (-γ * u) = 1 := by rw [← Real.exp_add]; simp
          calc Real.exp (γ * u) * (Real.exp (-γ * u) * ∫ s in (0 : ℝ)..u, w s)
              = (Real.exp (γ * u) * Real.exp (-γ * u)) * ∫ s in (0 : ℝ)..u, w s := by ring
            _ = ∫ s in (0 : ℝ)..u, w s := by rw [hcu, one_mul]
  have h2 : ∀ x, Real.exp (γ * x) * (∫ u in (0 : ℝ)..x, u * Real.exp (-γ * u) * f (x - u)) =
      x * (∫ s in (0 : ℝ)..x, w s) - ∫ s in (0 : ℝ)..x, s * w s := by
    intro x
    have hsub := intervalIntegral.integral_comp_sub_left
      (fun u => u * Real.exp (-γ * u) * f (x - u)) x (a := (0 : ℝ)) (b := x)
    simp only [sub_zero, sub_self, sub_sub_cancel] at hsub
    rw [← hsub, ← intervalIntegral.integral_const_mul]
    have hEq : (fun s => Real.exp (γ * x) * ((x - s) * Real.exp (-γ * (x - s)) * f s)) =
        fun s => x * w s - s * w s := by
      ext s
      have he : Real.exp (γ * x) * Real.exp (-γ * (x - s)) = Real.exp (γ * s) := by
        rw [← Real.exp_add]; congr 1; ring
      dsimp only [w]
      calc Real.exp (γ * x) * ((x - s) * Real.exp (-γ * (x - s)) * f s)
          = (x - s) * (Real.exp (γ * x) * Real.exp (-γ * (x - s))) * f s := by ring
        _ = (x - s) * Real.exp (γ * s) * f s := by rw [he]
        _ = x * (Real.exp (γ * s) * f s) - s * (Real.exp (γ * s) * f s) := by ring
    rw [hEq, intervalIntegral.integral_sub, intervalIntegral.integral_const_mul]
    · exact (continuous_const.mul hw).intervalIntegrable 0 x
    · exact (continuous_id.mul hw).intervalIntegrable 0 x
  let G₁ : ℝ → ℝ := fun x => ∫ u in (0 : ℝ)..x, ∫ s in (0 : ℝ)..u, w s
  let G₂ : ℝ → ℝ := fun x => x * (∫ s in (0 : ℝ)..x, w s) - ∫ s in (0 : ℝ)..x, s * w s
  have hWcont : Continuous (fun u => ∫ s in (0 : ℝ)..u, w s) :=
    continuous_iff_continuousAt.mpr fun u =>
      (intervalIntegral.integral_hasDerivAt_right (hw.intervalIntegrable 0 u)
        (hw.stronglyMeasurableAtFilter volume (𝓝 u)) hw.continuousAt).continuousAt
  have hG1 : ∀ x, HasDerivAt G₁ (∫ s in (0 : ℝ)..x, w s) x := fun x =>
    intervalIntegral.integral_hasDerivAt_right (hWcont.intervalIntegrable 0 x)
      (hWcont.stronglyMeasurableAtFilter volume (𝓝 x)) hWcont.continuousAt
  have hsw : Continuous (fun s => s * w s) := continuous_id.mul hw
  have hG2 : ∀ x, HasDerivAt G₂ (∫ s in (0 : ℝ)..x, w s) x := fun x => by
    have hW : HasDerivAt (fun y => ∫ s in (0 : ℝ)..y, w s) (w x) x :=
      intervalIntegral.integral_hasDerivAt_right (hw.intervalIntegrable 0 x)
        (hw.stronglyMeasurableAtFilter volume (𝓝 x)) hw.continuousAt
    have hSW : HasDerivAt (fun y => ∫ s in (0 : ℝ)..y, s * w s) (x * w x) x :=
      intervalIntegral.integral_hasDerivAt_right (hsw.intervalIntegrable 0 x)
        (hsw.stronglyMeasurableAtFilter volume (𝓝 x)) hsw.continuousAt
    exact (((hasDerivAt_id x).mul hW).sub hSW).congr_deriv (by dsimp only [id]; ring)
  have hdiff : ∀ x, HasDerivAt (fun y => G₁ y - G₂ y) 0 x := fun x =>
    ((hG1 x).sub (hG2 x)).congr_deriv (by ring)
  have hconst : G₁ t - G₂ t = G₁ 0 - G₂ 0 := is_const_of_deriv_eq_zero
    (fun x => (hdiff x).differentiableAt) (fun x => (hdiff x).deriv) t 0
  have h0 : G₁ 0 - G₂ 0 = 0 := by simp [G₁, G₂]
  have hGeq : G₁ t = G₂ t := by linarith
  have hmul : Real.exp (γ * t) * conv (conv f (expKernel γ)) (expKernel γ) t =
      Real.exp (γ * t) * (∫ u in (0 : ℝ)..t, u * Real.exp (-γ * u) * f (t - u)) := by
    rw [h1 t, h2 t]; exact hGeq
  exact mul_left_cancel₀ (Real.exp_pos _).ne' hmul

lemma conv_nonneg {f g : ℝ → ℝ}
    (hf0 : ∀ s, 0 ≤ s → 0 ≤ f s) (hg0 : ∀ s, 0 ≤ s → 0 ≤ g s) {t : ℝ} (ht : 0 ≤ t) :
    0 ≤ conv f g t := by
  unfold conv
  exact intervalIntegral.integral_nonneg ht fun s hs =>
    mul_nonneg (hf0 s hs.1) (hg0 (t - s) (sub_nonneg.mpr hs.2))

lemma conv_pos {f g : ℝ → ℝ} (hf : Continuous f) (hg : Continuous g)
    (hf0 : ∀ s, 0 < s → 0 < f s) (hg0 : ∀ s, 0 < s → 0 < g s)
    (hf_nn : ∀ s, 0 ≤ s → 0 ≤ f s) (hg_nn : ∀ s, 0 ≤ s → 0 ≤ g s)
    {t : ℝ} (ht : 0 < t) :
    0 < conv f g t := by
  unfold conv
  have hcont : ContinuousOn (fun s => f s * g (t - s)) (Set.Icc 0 t) :=
    (hf.mul (hg.comp (continuous_const.sub continuous_id))).continuousOn
  refine intervalIntegral.integral_pos ht hcont ?_ ?_
  · intro s hs
    exact mul_nonneg (hf_nn s (le_of_lt hs.1)) (hg_nn (t - s) (sub_nonneg.mpr hs.2))
  · refine ⟨t / 2, ⟨by linarith, by linarith⟩, ?_⟩
    have h1 : 0 < t / 2 := by linarith
    have h2 : 0 < t - t / 2 := by linarith
    exact mul_pos (hf0 (t / 2) h1) (hg0 (t - t / 2) h2)

/-- A pure birth-with-killing CTMC model of somatic CAG repeat expansion (`lam k > 0`)
and length-dependent neuronal death (`mu k ≥ 0`). -/
structure Model where
  lam : ℕ → ℝ
  mu : ℕ → ℝ
  lam_pos : ∀ k, 0 < lam k
  mu_nonneg : ∀ k, 0 ≤ mu k

namespace Model

/-- Total exit rate out of state `k`: `γ_k = λ_k + μ_k`. -/
def gamma (m : Model) (k : ℕ) : ℝ := m.lam k + m.mu k

lemma gamma_pos (m : Model) (k : ℕ) : 0 < m.gamma k :=
  add_pos_of_pos_of_nonneg (m.lam_pos k) (m.mu_nonneg k)

lemma lam_le_gamma (m : Model) (k : ℕ) : m.lam k ≤ m.gamma k :=
  le_add_of_nonneg_right (m.mu_nonneg k)

lemma mu_eq_gamma_sub_lam (m : Model) (k : ℕ) : m.mu k = m.gamma k - m.lam k := by
  simp [gamma]

/-- Non-explosiveness criterion (Lemma 1(1)):
`∑_{k ≥ 0} (1 + μ_k) / γ_k = ∞`. -/
def NonExplosive (m : Model) : Prop :=
  ¬ Summable (fun k : ℕ => (1 + m.mu k) / m.gamma k)

end Model

/-- Step-indexed unconditioned survivor mass: `qStep m k0 n t = q_{k0, k0 + n}(t)`. -/
noncomputable def qStep (m : Model) (k0 : ℕ) : ℕ → ℝ → ℝ
  | 0, t => expKernel (m.gamma k0) t
  | n + 1, t => m.lam (k0 + n) * conv (qStep m k0 n) (expKernel (m.gamma (k0 + n + 1))) t

/-- Exact unconditioned survivor mass `q_{k0, k}(t) = P_{k0}(K(t) = k, t < ζ)`. -/
noncomputable def q (m : Model) (k0 k : ℕ) (t : ℝ) : ℝ :=
  if k0 ≤ k then qStep m k0 (k - k0) t else 0

lemma q_of_le (m : Model) {k0 k : ℕ} (h : k0 ≤ k) (t : ℝ) :
    q m k0 k t = qStep m k0 (k - k0) t := by
  simp [q, h]

lemma q_of_lt (m : Model) {k0 k : ℕ} (h : k < k0) (t : ℝ) :
    q m k0 k t = 0 := by
  simp [q, not_le.mpr h]

lemma q_self (m : Model) (k0 : ℕ) (t : ℝ) :
    q m k0 k0 t = expKernel (m.gamma k0) t := by
  simp [q, qStep]

lemma q_succ (m : Model) {k0 k : ℕ} (h : k0 ≤ k) (t : ℝ) :
    q m k0 (k + 1) t = m.lam k * conv (q m k0 k) (expKernel (m.gamma (k + 1))) t := by
  have h1 : k0 ≤ k + 1 := Nat.le_succ_of_le h
  have hsub : k + 1 - k0 = (k - k0) + 1 := by omega
  have hadd : k0 + (k - k0) = k := Nat.add_sub_of_le h
  rw [q_of_le m h1, hsub]
  simp only [qStep, hadd]
  have hfn : qStep m k0 (k - k0) = q m k0 k := by
    ext s; exact (q_of_le m h s).symm
  rw [hfn]

lemma q_zero_self (m : Model) (k0 : ℕ) : q m k0 k0 0 = 1 := by
  rw [q_self, expKernel_zero]

lemma q_zero_ne (m : Model) {k0 k : ℕ} (h : k ≠ k0) : q m k0 k 0 = 0 := by
  by_cases hle : k0 ≤ k
  · obtain ⟨n, rfl⟩ : ∃ n, k = k0 + n + 1 := ⟨k - k0 - 1, by omega⟩
    rw [q_succ m (by omega), conv_zero, mul_zero]
  · exact q_of_lt m (by omega) 0

lemma qStep_continuous (m : Model) (k0 : ℕ) : ∀ n, Continuous (qStep m k0 n)
  | 0 => expKernel_continuous (m.gamma k0)
  | n + 1 => continuous_const.mul (continuous_conv_expKernel (qStep_continuous m k0 n) _)

lemma q_continuous (m : Model) (k0 k : ℕ) : Continuous (q m k0 k) := by
  by_cases h : k0 ≤ k
  · have : q m k0 k = qStep m k0 (k - k0) := by ext t; exact q_of_le m h t
    rw [this]; exact qStep_continuous m k0 (k - k0)
  · have : q m k0 k = fun _ => 0 := by ext t; exact q_of_lt m (by omega) t
    rw [this]; exact continuous_const

lemma qStep_nonneg (m : Model) (k0 : ℕ) : ∀ n {t : ℝ}, 0 ≤ t → 0 ≤ qStep m k0 n t
  | 0, _, _ => (expKernel_pos _ _).le
  | n + 1, _, ht =>
    mul_nonneg (m.lam_pos _).le
      (conv_nonneg (fun _ hs => qStep_nonneg m k0 n hs) (fun _ _ => (expKernel_pos _ _).le) ht)

lemma q_nonneg (m : Model) (k0 k : ℕ) {t : ℝ} (ht : 0 ≤ t) : 0 ≤ q m k0 k t := by
  by_cases h : k0 ≤ k
  · rw [q_of_le m h]; exact qStep_nonneg m k0 (k - k0) ht
  · rw [q_of_lt m (by omega)]

lemma qStep_pos (m : Model) (k0 : ℕ) : ∀ n {t : ℝ}, 0 < t → 0 < qStep m k0 n t
  | 0, _, _ => expKernel_pos _ _
  | n + 1, _, ht =>
    mul_pos (m.lam_pos _)
      (conv_pos (qStep_continuous m k0 n) (expKernel_continuous _)
        (fun _ hs => qStep_pos m k0 n hs) (fun _ _ => expKernel_pos _ _)
        (fun _ hs => qStep_nonneg m k0 n hs) (fun _ _ => (expKernel_pos _ _).le) ht)

lemma q_pos (m : Model) {k0 k : ℕ} (h : k0 ≤ k) {t : ℝ} (ht : 0 < t) : 0 < q m k0 k t := by
  rw [q_of_le m h]; exact qStep_pos m k0 (k - k0) ht

/-- Explicit forward Kolmogorov ODE right-hand side `q'_{k0, k}(t)`. -/
noncomputable def qDeriv (m : Model) (k0 k : ℕ) (t : ℝ) : ℝ :=
  if k < k0 then 0
  else if k = k0 then -m.gamma k0 * q m k0 k0 t
  else m.lam (k - 1) * q m k0 (k - 1) t - m.gamma k * q m k0 k t

lemma qDeriv_continuous (m : Model) (k0 k : ℕ) : Continuous (qDeriv m k0 k) := by
  unfold qDeriv
  split_ifs
  · exact continuous_const
  · exact continuous_const.mul (q_continuous m k0 k0)
  · exact (continuous_const.mul (q_continuous m k0 (k - 1))).sub
      (continuous_const.mul (q_continuous m k0 k))

/-- Lemma 1(2a): Exact lower-bidiagonal Kolmogorov forward ODE at `k = k0`. -/
theorem hasDerivAt_q_self (m : Model) (k0 : ℕ) (t : ℝ) :
    HasDerivAt (q m k0 k0) (-m.gamma k0 * q m k0 k0 t) t := by
  have heq : q m k0 k0 = expKernel (m.gamma k0) := by ext s; exact q_self m k0 s
  rw [heq]
  exact hasDerivAt_expKernel (m.gamma k0) t

/-- Lemma 1(2b): Exact lower-bidiagonal Kolmogorov forward ODE for `k ≥ k0` at state `k + 1`. -/
theorem hasDerivAt_q_succ (m : Model) {k0 k : ℕ} (h : k0 ≤ k) (t : ℝ) :
    HasDerivAt (q m k0 (k + 1)) (m.lam k * q m k0 k t - m.gamma (k + 1) * q m k0 (k + 1) t) t := by
  have heq : q m k0 (k + 1) =
      fun x => m.lam k * conv (q m k0 k) (expKernel (m.gamma (k + 1))) x := by
    ext x; exact q_succ m h x
  rw [heq]
  exact ((hasDerivAt_conv_expKernel (q_continuous m k0 k) (m.gamma (k + 1)) t).const_mul (m.lam k)).congr_deriv (by ring)

lemma hasDerivAt_q (m : Model) (k0 k : ℕ) (t : ℝ) :
    HasDerivAt (q m k0 k) (qDeriv m k0 k t) t := by
  unfold qDeriv
  split_ifs with hlt heq
  · have hfn : q m k0 k = fun _ => 0 := by ext s; exact q_of_lt m hlt s
    rw [hfn]; exact hasDerivAt_const t (0 : ℝ)
  · rw [heq]; exact hasDerivAt_q_self m k0 t
  · have hle : k0 ≤ k - 1 := by omega
    have hk : k - 1 + 1 = k := by omega
    have hd := hasDerivAt_q_succ m hle t
    rwa [hk] at hd

/-- Lemma 1(2c): Exact Kolmogorov backward convolution representation. -/
theorem q_backward_conv (m : Model) {k0 k : ℕ} (h : k0 ≤ k) (t : ℝ) :
    q m k0 (k + 1) t = m.lam k0 * conv (expKernel (m.gamma k0)) (q m (k0 + 1) (k + 1)) t := by
  obtain ⟨n, rfl⟩ : ∃ n, k = k0 + n := ⟨k - k0, by omega⟩
  induction n generalizing t with
  | zero =>
    rw [add_zero, q_succ m le_rfl]
    have h1 : q m k0 k0 = expKernel (m.gamma k0) := by ext s; exact q_self m k0 s
    have h2 : q m (k0 + 1) (k0 + 1) = expKernel (m.gamma (k0 + 1)) := by
      ext s; exact q_self m (k0 + 1) s
    rw [h1, h2]
  | succ n ih =>
    have hle1 : k0 ≤ k0 + n + 1 := by omega
    have hle2 : k0 + 1 ≤ k0 + n + 1 := by omega
    refine ode_unique (h₁ := q m k0 (k0 + (n + 1) + 1))
      (h₂ := fun y => m.lam k0 * conv (expKernel (m.gamma k0)) (q m (k0 + 1) (k0 + (n + 1) + 1)) y)
      (u := fun s => m.lam (k0 + n + 1) * q m k0 (k0 + n + 1) s)
      (γ := m.gamma (k0 + n + 2)) ?_ ?_ ?_ t
    · intro x
      simpa [add_assoc] using hasDerivAt_q_succ m hle1 x
    · intro x
      have hcomm : (fun y => m.lam k0 * conv (expKernel (m.gamma k0)) (q m (k0 + 1) (k0 + (n + 1) + 1)) y) =
          fun y => m.lam k0 * conv (q m (k0 + 1) (k0 + (n + 1) + 1)) (expKernel (m.gamma k0)) y := by
        ext y; rw [conv_comm]
      rw [hcomm]
      have hu_cont : Continuous (fun s => m.lam (k0 + n + 1) * q m (k0 + 1) (k0 + n + 1) s) :=
        continuous_const.mul (q_continuous m (k0 + 1) (k0 + n + 1))
      have hstep := hasDerivAt_conv_expKernel_of_ode (a := m.gamma k0) (b := m.gamma (k0 + n + 2))
        hu_cont (q_continuous m (k0 + 1) (k0 + (n + 1) + 1))
        (fun y => by simpa [add_assoc] using hasDerivAt_q_succ m hle2 y)
        (q_zero_ne m (by omega)) x
      refine (hstep.const_mul (m.lam k0)).congr_deriv ?_
      have hconv : m.lam k0 * conv (fun s => m.lam (k0 + n + 1) * q m (k0 + 1) (k0 + n + 1) s)
          (expKernel (m.gamma k0)) x = m.lam (k0 + n + 1) * q m k0 (k0 + n + 1) x := by
        rw [conv_const_mul_left, conv_comm, ih x (by omega)]
        ring
      have hcomm_x : conv (q m (k0 + 1) (k0 + (n + 1) + 1)) (expKernel (m.gamma k0)) x =
          conv (expKernel (m.gamma k0)) (q m (k0 + 1) (k0 + (n + 1) + 1)) x := conv_comm _ _ _
      rw [hcomm_x] at *
      linarith
    · rw [q_zero_ne m (by omega), conv_zero, mul_zero]

/-- Lemma 1(2d): Exact Kolmogorov backward ODE. -/
theorem hasDerivAt_q_backward (m : Model) {k0 k : ℕ} (h : k0 ≤ k) (t : ℝ) :
    HasDerivAt (q m k0 (k + 1))
      (-m.gamma k0 * q m k0 (k + 1) t + m.lam k0 * q m (k0 + 1) (k + 1) t) t := by
  have heq : q m k0 (k + 1) =
      fun x => m.lam k0 * conv (q m (k0 + 1) (k + 1)) (expKernel (m.gamma k0)) x := by
    ext x; rw [q_backward_conv m h x, conv_comm]
  rw [heq]
  exact ((hasDerivAt_conv_expKernel (q_continuous m (k0 + 1) (k + 1)) (m.gamma k0) t).const_mul (m.lam k0)).congr_deriv (by ring)

/-- `q m k0 k t` depends only on `λ_j` (`k0 ≤ j < k`) and `γ_j` (`k0 ≤ j ≤ k`). -/
lemma q_congr_rates {m₁ m₂ : Model} {k0 k : ℕ}
    (hlam : ∀ j, k0 ≤ j → j < k → m₁.lam j = m₂.lam j)
    (hgam : ∀ j, k0 ≤ j → j ≤ k → m₁.gamma j = m₂.gamma j) (t : ℝ) :
    q m₁ k0 k t = q m₂ k0 k t := by
  by_cases hle : k0 ≤ k
  · obtain ⟨n, rfl⟩ : ∃ n, k = k0 + n := ⟨k - k0, by omega⟩
    clear hle
    induction n generalizing t with
    | zero =>
      rw [add_zero, q_self, q_self, hgam k0 le_rfl (by omega)]
    | succ n ih =>
      have hidx : k0 + (n + 1) = (k0 + n) + 1 := by omega
      rw [hidx, q_succ m₁ (by omega), q_succ m₂ (by omega)]
      rw [hlam (k0 + n) (by omega) (by omega), hgam (k0 + n + 1) (by omega) (by omega)]
      have hfn : q m₁ k0 (k0 + n) = q m₂ k0 (k0 + n) := by
        ext s
        exact ih s (fun j h1 h2 => hlam j h1 (by omega)) (fun j h1 h2 => hgam j h1 (by omega))
      rw [hfn]
  · rw [q_of_lt m₁ (by omega), q_of_lt m₂ (by omega)]

/-- Exponential scaling of `q` under a constant death-rate shift `γ' = γ + c`, `λ' = λ`. -/
lemma q_shift {m₁ m₂ : Model} {k0 k : ℕ} {c : ℝ}
    (hlam : ∀ j, k0 ≤ j → j < k → m₂.lam j = m₁.lam j)
    (hgam : ∀ j, k0 ≤ j → j ≤ k → m₂.gamma j = m₁.gamma j + c) (t : ℝ) :
    q m₂ k0 k t = Real.exp (-c * t) * q m₁ k0 k t := by
  by_cases hle : k0 ≤ k
  · obtain ⟨n, rfl⟩ : ∃ n, k = k0 + n := ⟨k - k0, by omega⟩
    clear hle
    induction n generalizing t with
    | zero =>
      rw [add_zero, q_self, q_self, hgam k0 le_rfl (by omega)]
      simp only [expKernel, ← Real.exp_add]
      congr 1; ring
    | succ n ih =>
      have hidx : k0 + (n + 1) = (k0 + n) + 1 := by omega
      rw [hidx, q_succ m₂ (by omega), q_succ m₁ (by omega)]
      rw [hlam (k0 + n) (by omega) (by omega), hgam (k0 + n + 1) (by omega) (by omega)]
      have hfn : q m₂ k0 (k0 + n) = fun s => Real.exp (-c * s) * q m₁ k0 (k0 + n) s := by
        ext s
        exact ih s (fun j h1 h2 => hlam j h1 (by omega)) (fun j h1 h2 => hgam j h1 (by omega))
      have hk : expKernel (m₁.gamma (k0 + n + 1) + c) =
          fun s => Real.exp (-c * s) * expKernel (m₁.gamma (k0 + n + 1)) s := by
        ext s; simp only [expKernel, ← Real.exp_add]; congr 1; ring
      rw [hfn, hk, ← conv_tilt (-c)]
      ring
  · rw [q_of_lt m₂ (by omega), q_of_lt m₁ (by omega), mul_zero]

/-- Exact finite-horizon telescoping mass-conservation identity:
`∑_{j=0}^{N} q_{k0, k0+j}(T) + ∑_{j=0}^{N} μ_{k0+j} ∫_0^T q_{k0, k0+j}(s) ds + λ_{k0+N} ∫_0^T q_{k0, k0+N}(s) ds = 1`. -/
lemma survival_partial_sum_identity (m : Model) (k0 : ℕ) (T : ℝ) (N : ℕ) :
    (∑ j ∈ Finset.range (N + 1), q m k0 (k0 + j) T) +
      (∑ j ∈ Finset.range (N + 1), m.mu (k0 + j) * ∫ s in (0 : ℝ)..T, q m k0 (k0 + j) s) +
      m.lam (k0 + N) * (∫ s in (0 : ℝ)..T, q m k0 (k0 + N) s) = 1 := by
  induction N with
  | zero =>
    simp only [Nat.zero_add, Finset.sum_range_one, add_zero]
    have hftc := intervalIntegral.integral_eq_sub_of_hasDerivAt
      (fun x _ => hasDerivAt_q_self m k0 x)
      ((continuous_const.mul (q_continuous m k0 k0)).intervalIntegrable 0 T)
    rw [intervalIntegral.integral_const_mul, q_zero_self] at hftc
    have hg : m.gamma k0 = m.lam k0 + m.mu k0 := rfl
    rw [hg] at hftc
    linarith
  | succ N ih =>
    have hsplit1 : ∑ j ∈ Finset.range (N + 1 + 1), q m k0 (k0 + j) T =
        (∑ j ∈ Finset.range (N + 1), q m k0 (k0 + j) T) + q m k0 (k0 + (N + 1)) T :=
      Finset.sum_range_succ _ (N + 1)
    have hsplit2 : ∑ j ∈ Finset.range (N + 1 + 1), m.mu (k0 + j) * ∫ s in (0 : ℝ)..T, q m k0 (k0 + j) s =
        (∑ j ∈ Finset.range (N + 1), m.mu (k0 + j) * ∫ s in (0 : ℝ)..T, q m k0 (k0 + j) s) +
        m.mu (k0 + (N + 1)) * ∫ s in (0 : ℝ)..T, q m k0 (k0 + (N + 1)) s :=
      Finset.sum_range_succ _ (N + 1)
    rw [hsplit1, hsplit2]
    have hftc := intervalIntegral.integral_eq_sub_of_hasDerivAt
      (fun x _ => hasDerivAt_q_succ m (k := k0 + N) (by omega) x)
      (((continuous_const.mul (q_continuous m k0 (k0 + N))).sub
        (continuous_const.mul (q_continuous m k0 (k0 + N + 1)))).intervalIntegrable 0 T)
    have hsub : ∫ y in (0 : ℝ)..T,
        (m.lam (k0 + N) * q m k0 (k0 + N) y - m.gamma (k0 + N + 1) * q m k0 (k0 + N + 1) y) =
        m.lam (k0 + N) * (∫ y in (0 : ℝ)..T, q m k0 (k0 + N) y) -
        m.gamma (k0 + N + 1) * (∫ y in (0 : ℝ)..T, q m k0 (k0 + N + 1) y) := by
      have hi1 : IntervalIntegrable (fun y => m.lam (k0 + N) * q m k0 (k0 + N) y) volume 0 T :=
        (continuous_const.mul (q_continuous m k0 (k0 + N))).intervalIntegrable 0 T
      have hi2 : IntervalIntegrable (fun y => m.gamma (k0 + N + 1) * q m k0 (k0 + N + 1) y) volume 0 T :=
        (continuous_const.mul (q_continuous m k0 (k0 + N + 1))).intervalIntegrable 0 T
      rw [intervalIntegral.integral_sub hi1 hi2,
        intervalIntegral.integral_const_mul, intervalIntegral.integral_const_mul]
    rw [hsub, q_zero_ne m (by omega), sub_zero] at hftc
    have hg : m.gamma (k0 + N + 1) = m.lam (k0 + N + 1) + m.mu (k0 + N + 1) := rfl
    rw [hg] at hftc
    have hidx : k0 + (N + 1) = k0 + N + 1 := by omega
    rw [hidx]
    linarith

lemma sum_q_range_le_one (m : Model) (k0 : ℕ) {T : ℝ} (hT : 0 ≤ T) (N : ℕ) :
    ∑ j ∈ Finset.range (N + 1), q m k0 (k0 + j) T ≤ 1 := by
  have hid := survival_partial_sum_identity m k0 T N
  have h1 : 0 ≤ ∑ j ∈ Finset.range (N + 1), m.mu (k0 + j) * ∫ s in (0 : ℝ)..T, q m k0 (k0 + j) s :=
    Finset.sum_nonneg fun j _ =>
      mul_nonneg (m.mu_nonneg _) (intervalIntegral.integral_nonneg hT fun s hs => q_nonneg m k0 _ hs.1)
  have h2 : 0 ≤ m.lam (k0 + N) * ∫ s in (0 : ℝ)..T, q m k0 (k0 + N) s :=
    mul_nonneg (m.lam_pos _).le (intervalIntegral.integral_nonneg hT fun s hs => q_nonneg m k0 _ hs.1)
  linarith

lemma summable_q_shift (m : Model) (k0 : ℕ) {T : ℝ} (hT : 0 ≤ T) :
    Summable (fun j : ℕ => q m k0 (k0 + j) T) := by
  refine summable_of_sum_range_le (c := 1) (fun j => q_nonneg m k0 _ hT) fun n => ?_
  cases n with
  | zero => simp
  | succ m' => exact sum_q_range_le_one m k0 hT m'

lemma summable_q (m : Model) (k0 : ℕ) {T : ℝ} (hT : 0 ≤ T) :
    Summable (fun k : ℕ => q m k0 k T) :=
  (summable_nat_add_iff k0).mp (by simpa [Nat.add_comm] using summable_q_shift m k0 hT)

/-- Surviving cell fraction `S_{k0}(t) = ∑' k, q_{k0, k}(t)`. -/
noncomputable def S (m : Model) (k0 : ℕ) (t : ℝ) : ℝ :=
  ∑' k : ℕ, q m k0 k t

/-- Conditioned survivor repeat-length distribution `p_{k0, t}(k) = q_{k0, k}(t) / S_{k0}(t)`. -/
noncomputable def p (m : Model) (k0 : ℕ) (t : ℝ) (k : ℕ) : ℝ :=
  q m k0 k t / S m k0 t

lemma S_eq_tsum_shift (m : Model) (k0 : ℕ) {T : ℝ} (hT : 0 ≤ T) :
    S m k0 T = ∑' j : ℕ, q m k0 (k0 + j) T := by
  unfold S
  rw [← (summable_q m k0 hT).sum_add_tsum_nat_add k0]
  have h0 : ∑ i ∈ Finset.range k0, q m k0 i T = 0 :=
    Finset.sum_eq_zero fun i hi => q_of_lt m (Finset.mem_range.mp hi) T
  rw [h0, zero_add]
  congr 1; ext j; rw [Nat.add_comm]

lemma S_pos (m : Model) (k0 : ℕ) {T : ℝ} (hT : 0 ≤ T) : 0 < S m k0 T := by
  unfold S
  calc (0 : ℝ) < q m k0 k0 T := by rw [q_self]; exact expKernel_pos _ _
    _ ≤ ∑' k : ℕ, q m k0 k T :=
      (summable_q m k0 hT).le_tsum k0 (fun k _ => q_nonneg m k0 k hT)

lemma S_le_one (m : Model) (k0 : ℕ) {T : ℝ} (hT : 0 ≤ T) : S m k0 T ≤ 1 := by
  rw [S_eq_tsum_shift m k0 hT]
  refine (summable_q_shift m k0 hT).tsum_le_of_sum_range_le fun n => ?_
  cases n with
  | zero => simp
  | succ m' => exact sum_q_range_le_one m k0 hT m'

lemma q_eq_S_mul_p (m : Model) (k0 k : ℕ) {T : ℝ} (hT : 0 ≤ T) :
    q m k0 k T = S m k0 T * p m k0 T k := by
  unfold p
  rw [mul_div_cancel₀ _ (S_pos m k0 hT).ne']

lemma p_pos (m : Model) {k0 k : ℕ} (h : k0 ≤ k) {T : ℝ} (hT : 0 < T) : 0 < p m k0 T k :=
  div_pos (q_pos m h hT) (S_pos m k0 hT.le)

lemma S_shift {m₁ m₂ : Model} {k0 : ℕ} {c : ℝ}
    (hlam : ∀ j, k0 ≤ j → m₂.lam j = m₁.lam j)
    (hgam : ∀ j, k0 ≤ j → m₂.gamma j = m₁.gamma j + c) (T : ℝ) :
    S m₂ k0 T = Real.exp (-c * T) * S m₁ k0 T := by
  unfold S
  have hfun : (fun k => q m₂ k0 k T) = fun k => Real.exp (-c * T) * q m₁ k0 k T := by
    ext k
    exact q_shift (fun j hj _ => hlam j hj) (fun j hj _ => hgam j hj) T
  rw [hfun, tsum_mul_left]

lemma p_shift {m₁ m₂ : Model} {k0 : ℕ} {c : ℝ}
    (hlam : ∀ j, k0 ≤ j → m₂.lam j = m₁.lam j)
    (hgam : ∀ j, k0 ≤ j → m₂.gamma j = m₁.gamma j + c) (T : ℝ) (k : ℕ) :
    p m₂ k0 T k = p m₁ k0 T k := by
  unfold p
  rw [q_shift (fun j hj _ => hlam j hj) (fun j hj _ => hgam j hj) T,
      S_shift hlam hgam T,
      mul_div_mul_left _ _ (Real.exp_pos _).ne']

/-- Lemma 1(3a): Exact survival identity for every non-explosive model:
`S_{k0}(T) + ∑'_{j} μ_{k0+j} ∫_0^T q_{k0, k0+j}(s) ds = 1`. -/
theorem survival_identity_nonExplosive (m : Model) (hne : m.NonExplosive)
    (k0 : ℕ) {T : ℝ} (hT : 0 ≤ T) :
    S m k0 T + ∑' j : ℕ, m.mu (k0 + j) * (∫ s in (0 : ℝ)..T, q m k0 (k0 + j) s) = 1 := by
  let I : ℕ → ℝ := fun j => ∫ s in (0 : ℝ)..T, q m k0 (k0 + j) s
  let F : ℕ → ℝ := fun j => m.lam (k0 + j) * I j
  have hI_nn : ∀ j, 0 ≤ I j := fun j =>
    intervalIntegral.integral_nonneg hT fun s hs => q_nonneg m k0 _ hs.1
  have hF_nn : ∀ j, 0 ≤ F j := fun j => mul_nonneg (m.lam_pos _).le (hI_nn j)
  have hmuI_sum : Summable (fun j => m.mu (k0 + j) * I j) := by
    refine summable_of_sum_range_le (c := 1) (fun j => mul_nonneg (m.mu_nonneg _) (hI_nn j)) fun n => ?_
    cases n with
    | zero => simp
    | succ N =>
      have hid := survival_partial_sum_identity m k0 T N
      have hq_nn : 0 ≤ ∑ j ∈ Finset.range (N + 1), q m k0 (k0 + j) T :=
        Finset.sum_nonneg fun j _ => q_nonneg m k0 _ hT
      linarith [hF_nn N]
  -- F is antitone since F N - F (N + 1) = q_{k0, k0+N+1}(T) + μ_{k0+N+1} I_{N+1} ≥ 0
  have hF_step : ∀ N, F (N + 1) ≤ F N := fun N => by
    have hid1 := survival_partial_sum_identity m k0 T N
    have hid2 := survival_partial_sum_identity m k0 T (N + 1)
    have hs1 : ∑ j ∈ Finset.range (N + 1 + 1), q m k0 (k0 + j) T =
        (∑ j ∈ Finset.range (N + 1), q m k0 (k0 + j) T) + q m k0 (k0 + (N + 1)) T :=
      Finset.sum_range_succ _ (N + 1)
    have hs2 : ∑ j ∈ Finset.range (N + 1 + 1), m.mu (k0 + j) * ∫ s in (0 : ℝ)..T, q m k0 (k0 + j) s =
        (∑ j ∈ Finset.range (N + 1), m.mu (k0 + j) * ∫ s in (0 : ℝ)..T, q m k0 (k0 + j) s) +
        m.mu (k0 + (N + 1)) * ∫ s in (0 : ℝ)..T, q m k0 (k0 + (N + 1)) s :=
      Finset.sum_range_succ _ (N + 1)
    rw [hs1, hs2] at hid2
    have hq_nn : 0 ≤ q m k0 (k0 + (N + 1)) T := q_nonneg m k0 _ hT
    have hm_nn : 0 ≤ m.mu (k0 + (N + 1)) * I (N + 1) := mul_nonneg (m.mu_nonneg _) (hI_nn _)
    dsimp only [F, I] at *
    linarith
  have hF_anti : Antitone F := antitone_nat_of_succ_le hF_step
  have hF_tendsto : Tendsto F atTop (nhds (⨅ j, F j)) :=
    tendsto_atTop_ciInf hF_anti ⟨0, fun _ ⟨j, hj⟩ => hj ▸ hF_nn j⟩
  set L : ℝ := ⨅ j, F j
  have hL_nn : 0 ≤ L := le_ciInf hF_nn
  have hL_le : ∀ j, L ≤ F j := fun j => ciInf_le ⟨0, fun _ ⟨i, hi⟩ => hi ▸ hF_nn i⟩ j
  -- Prove L = 0 using NonExplosive
  have hL_zero : L = 0 := by
    by_contra hne0
    have hL_pos : 0 < L := lt_of_le_of_ne hL_nn (Ne.symm hne0)
    have hsum_bd : ∀ n, ∑ j ∈ Finset.range n, (1 + m.mu (k0 + j)) / m.gamma (k0 + j) ≤ (T + 1) / L := by
      intro n
      cases n with
      | zero => simp; exact div_nonneg (by linarith) hL_nn
      | succ N =>
        -- ∑ I_j ≤ T
        have hsum_I : ∑ j ∈ Finset.range (N + 1), I j ≤ T := by
          have hswap : ∑ j ∈ Finset.range (N + 1), I j =
              ∫ s in (0 : ℝ)..T, ∑ j ∈ Finset.range (N + 1), q m k0 (k0 + j) s :=
            (intervalIntegral.integral_finsetSum fun j _ =>
              (q_continuous m k0 (k0 + j)).intervalIntegrable 0 T).symm
          rw [hswap]
          calc ∫ s in (0 : ℝ)..T, ∑ j ∈ Finset.range (N + 1), q m k0 (k0 + j) s
              ≤ ∫ _ in (0 : ℝ)..T, (1 : ℝ) := by
                refine intervalIntegral.integral_mono_on hT ?_ intervalIntegrable_const fun s hs => ?_
                · exact (continuous_finsetSum _ fun j _ => q_continuous m k0 (k0 + j)).intervalIntegrable 0 T
                · exact sum_q_range_le_one m k0 hs.1 N
            _ = T := by simp
        -- ∑ μ_j I_j ≤ 1
        have hsum_muI : ∑ j ∈ Finset.range (N + 1), m.mu (k0 + j) * I j ≤ 1 := by
          have hid := survival_partial_sum_identity m k0 T N
          have hq_nn : 0 ≤ ∑ j ∈ Finset.range (N + 1), q m k0 (k0 + j) T :=
            Finset.sum_nonneg fun j _ => q_nonneg m k0 _ hT
          linarith [hF_nn N]
        have hterm : ∀ j, L * ((1 + m.mu (k0 + j)) / m.gamma (k0 + j)) ≤
            I j + m.mu (k0 + j) * I j := fun j => by
          have hlam_pos := m.lam_pos (k0 + j)
          have hgam_pos := m.gamma_pos (k0 + j)
          have hle : L ≤ m.gamma (k0 + j) * I j := by
            calc L ≤ F j := hL_le j
              _ = m.lam (k0 + j) * I j := rfl
              _ ≤ m.gamma (k0 + j) * I j :=
                mul_le_mul_of_nonneg_right (m.lam_le_gamma _) (hI_nn j)
          have hdiv : L / m.gamma (k0 + j) ≤ I j := (div_le_iff₀ hgam_pos).mpr (by linarith)
          have h1mu : 0 ≤ 1 + m.mu (k0 + j) := by linarith [m.mu_nonneg (k0 + j)]
          calc L * ((1 + m.mu (k0 + j)) / m.gamma (k0 + j))
              = (1 + m.mu (k0 + j)) * (L / m.gamma (k0 + j)) := by ring
            _ ≤ (1 + m.mu (k0 + j)) * I j := mul_le_mul_of_nonneg_left hdiv h1mu
            _ = I j + m.mu (k0 + j) * I j := by ring
        have hmul_sum : L * ∑ j ∈ Finset.range (N + 1), (1 + m.mu (k0 + j)) / m.gamma (k0 + j) ≤ T + 1 := by
          rw [Finset.mul_sum]
          calc ∑ j ∈ Finset.range (N + 1), L * ((1 + m.mu (k0 + j)) / m.gamma (k0 + j))
              ≤ ∑ j ∈ Finset.range (N + 1), (I j + m.mu (k0 + j) * I j) :=
                Finset.sum_le_sum fun j _ => hterm j
            _ = (∑ j ∈ Finset.range (N + 1), I j) + ∑ j ∈ Finset.range (N + 1), m.mu (k0 + j) * I j :=
                Finset.sum_add_distrib
            _ ≤ T + 1 := add_le_add hsum_I hsum_muI
        exact (le_div_iff₀ hL_pos).mpr (by linarith)
    have hsumm_shift : Summable (fun j => (1 + m.mu (k0 + j)) / m.gamma (k0 + j)) :=
      summable_of_sum_range_le
        (fun j => div_nonneg (by linarith [m.mu_nonneg (k0 + j)]) (m.gamma_pos _).le) hsum_bd
    have hsumm : Summable (fun k => (1 + m.mu k) / m.gamma k) :=
      (summable_nat_add_iff k0).mp (by simpa [Nat.add_comm] using hsumm_shift)
    exact hne hsumm
  rw [hL_zero] at hF_tendsto
  -- Take N → ∞ in survival_partial_sum_identity
  have hq_lim : Tendsto (fun N => ∑ j ∈ Finset.range (N + 1), q m k0 (k0 + j) T)
      atTop (nhds (S m k0 T)) := by
    rw [S_eq_tsum_shift m k0 hT]
    exact ((summable_q_shift m k0 hT).hasSum.tendsto_sum_nat).comp (tendsto_add_atTop_nat 1)
  have hmu_lim : Tendsto (fun N => ∑ j ∈ Finset.range (N + 1), m.mu (k0 + j) * I j)
      atTop (nhds (∑' j, m.mu (k0 + j) * I j)) :=
    (hmuI_sum.hasSum.tendsto_sum_nat).comp (tendsto_add_atTop_nat 1)
  have hsum_lim := (hq_lim.add hmu_lim).add hF_tendsto
  have hconst_lim : Tendsto (fun N =>
      (∑ j ∈ Finset.range (N + 1), q m k0 (k0 + j) T) +
      (∑ j ∈ Finset.range (N + 1), m.mu (k0 + j) * I j) + F N) atTop (nhds 1) := by
    refine tendsto_const_nhds.congr fun N => ?_
    exact (survival_partial_sum_identity m k0 T N).symm
  have heq := tendsto_nhds_unique hsum_lim hconst_lim
  linarith

/-- Lemma 1(3b): For any non-explosive model and `T > 0`,
`S_{k0}(T) = 1 ↔ ∀ k ≥ k0, μ_k = 0`. -/
theorem S_eq_one_iff_mu_zero (m : Model) (hne : m.NonExplosive)
    (k0 : ℕ) {T : ℝ} (hT : 0 < T) :
    S m k0 T = 1 ↔ ∀ k, k0 ≤ k → m.mu k = 0 := by
  have hid := survival_identity_nonExplosive m hne k0 hT.le
  let I : ℕ → ℝ := fun j => ∫ s in (0 : ℝ)..T, q m k0 (k0 + j) s
  have hI_pos : ∀ j, 0 < I j := fun j => by
    refine intervalIntegral.integral_pos hT (q_continuous m k0 (k0 + j)).continuousOn
      (fun s hs => q_nonneg m k0 (k0 + j) hs.1.le) ?_
    exact ⟨T / 2, ⟨by linarith, by linarith⟩, q_pos m (by omega) (by linarith)⟩
  have hmuI_sum : Summable (fun j => m.mu (k0 + j) * I j) := by
    refine summable_of_sum_range_le (c := 1)
      (fun j => mul_nonneg (m.mu_nonneg _) (hI_pos j).le) fun n => ?_
    cases n with
    | zero => simp
    | succ N =>
      have h1 := survival_partial_sum_identity m k0 T N
      have hq_nn : 0 ≤ ∑ j ∈ Finset.range (N + 1), q m k0 (k0 + j) T :=
        Finset.sum_nonneg fun j _ => q_nonneg m k0 _ hT.le
      have hF_nn : 0 ≤ m.lam (k0 + N) * I N := mul_nonneg (m.lam_pos _).le (hI_pos N).le
      linarith
  constructor
  · intro hS k hk
    have htsum0 : ∑' j, m.mu (k0 + j) * I j = 0 := by linarith
    have hterm0 : m.mu (k0 + (k - k0)) * I (k - k0) = 0 := by
      have hle : m.mu (k0 + (k - k0)) * I (k - k0) ≤ ∑' j, m.mu (k0 + j) * I j :=
        hmuI_sum.le_tsum (k - k0) fun j _ => mul_nonneg (m.mu_nonneg _) (hI_pos j).le
      have hnn : 0 ≤ m.mu (k0 + (k - k0)) * I (k - k0) :=
        mul_nonneg (m.mu_nonneg _) (hI_pos _).le
      linarith
    have hmu0 : m.mu (k0 + (k - k0)) = 0 :=
      (mul_eq_zero.mp hterm0).resolve_right (hI_pos _).ne'
    rwa [Nat.add_sub_of_le hk] at hmu0
  · intro hmu
    have htsum0 : ∑' j, m.mu (k0 + j) * I j = 0 := by
      have hfun : (fun j => m.mu (k0 + j) * I j) = fun _ => 0 := by
        ext j; rw [hmu (k0 + j) (by omega), zero_mul]
      rw [hfun, tsum_zero]
    linarith

/-! ## Section 2: Core Analytical Engine (Lemmas 2, 3, 4, and 6) -/

/-- Lemma 2 (General convolution step): Convolving a positive `C¹` log-concave function `f`
(with either `f(0) > 0` or strictly decreasing `f'/f`) against any exponential kernel `e_γ`
yields a strictly log-concave function `h = f ⋆ e_γ` whose log-derivative `h'/h` has strictly
negative derivative everywhere on `(0, ∞)`. -/
lemma conv_expKernel_strictLogConcave {f f' : ℝ → ℝ} (hf : Continuous f) (hf' : Continuous f')
    (hderiv : ∀ t, HasDerivAt f (f' t) t)
    (hf_pos : ∀ t, 0 < t → 0 < f t) (hf0 : 0 ≤ f 0)
    (hanti : AntitoneOn (fun t => f' t / f t) (Ioi 0))
    (hstrict : 0 < f 0 ∨ StrictAntiOn (fun t => f' t / f t) (Ioi 0)) (γ : ℝ) :
    (∀ t, 0 < t → ∃ d < 0,
      HasDerivAt (fun x => (f x - γ * conv f (expKernel γ) x) / conv f (expKernel γ) x) d t) ∧
    StrictAntiOn (fun x => (f x - γ * conv f (expKernel γ) x) / conv f (expKernel γ) x) (Ioi 0) := by
  let w : ℝ → ℝ := fun s => Real.exp (γ * s) * f s
  let w' : ℝ → ℝ := fun s => Real.exp (γ * s) * (γ * f s + f' s)
  let W : ℝ → ℝ := fun x => ∫ s in (0 : ℝ)..x, w s
  have hw_cont : Continuous w :=
    (Real.continuous_exp.comp (continuous_const.mul continuous_id)).mul hf
  have hw'_cont : Continuous w' :=
    (Real.continuous_exp.comp (continuous_const.mul continuous_id)).mul ((continuous_const.mul hf).add hf')
  have hw_deriv : ∀ s, HasDerivAt w (w' s) s := fun s => by
    have hExp : HasDerivAt (fun y => Real.exp (γ * y)) (γ * Real.exp (γ * s)) s := by
      have h1 : HasDerivAt (fun y : ℝ => γ * y) γ s := by
        simpa using (hasDerivAt_id s).const_mul γ
      simpa [mul_comm] using h1.exp
    exact (hExp.mul (hderiv s)).congr_deriv (by dsimp only [w']; ring)
  have hf_nn : ∀ s, 0 ≤ s → 0 ≤ f s := fun s hs => by
    rcases eq_or_lt_of_le hs with rfl | hlt
    · exact hf0
    · exact (hf_pos s hlt).le
  have hw_nn : ∀ s, 0 ≤ s → 0 ≤ w s := fun s hs =>
    mul_nonneg (Real.exp_pos _).le (hf_nn s hs)
  have hw_pos : ∀ s, 0 < s → 0 < w s := fun s hs =>
    mul_pos (Real.exp_pos _) (hf_pos s hs)
  have hW_pos : ∀ t, 0 < t → 0 < W t := fun t ht => by
    refine intervalIntegral.integral_pos ht hw_cont.continuousOn (fun s hs => hw_nn s hs.1.le) ?_
    exact ⟨t / 2, ⟨by linarith, by linarith⟩, hw_pos (t / 2) (by linarith)⟩
  have hW_deriv : ∀ t, HasDerivAt W (w t) t := fun t =>
    intervalIntegral.integral_hasDerivAt_right (hw_cont.intervalIntegrable 0 t)
      (hw_cont.stronglyMeasurableAtFilter volume (𝓝 t)) hw_cont.continuousAt
  -- Rewrite log-derivative of h = conv f (expKernel γ) as w(x)/W(x) - γ for x > 0
  have hlog_eq : ∀ x, 0 < x →
      (f x - γ * conv f (expKernel γ) x) / conv f (expKernel γ) x = w x / W x - γ := by
    intro x hx
    rw [conv_expKernel_eq f γ x]
    have hWne : W x ≠ 0 := (hW_pos x hx).ne'
    have hEne : Real.exp (-γ * x) ≠ 0 := (Real.exp_pos _).ne'
    have hc : Real.exp (-γ * x) * Real.exp (γ * x) = 1 := by rw [← Real.exp_add]; simp
    have hdiv : (f x - γ * (Real.exp (-γ * x) * W x)) / (Real.exp (-γ * x) * W x) =
        f x / (Real.exp (-γ * x) * W x) - γ := by
      rw [sub_div, mul_div_cancel_right₀ _ (mul_ne_zero hEne hWne)]
    change (f x - γ * (Real.exp (-γ * x) * W x)) / (Real.exp (-γ * x) * W x) = w x / W x - γ
    rw [hdiv]
    congr 1
    dsimp only [w]
    rw [div_eq_div_iff (mul_ne_zero hEne hWne) hWne]
    calc f x * W x = f x * (Real.exp (-γ * x) * Real.exp (γ * x)) * W x := by rw [hc, mul_one]
      _ = Real.exp (γ * x) * f x * (Real.exp (-γ * x) * W x) := by ring
  -- Main derivative bound at each t > 0
  have hpoint : ∀ t, 0 < t → ∃ d < 0,
      HasDerivAt (fun x => (f x - γ * conv f (expKernel γ) x) / conv f (expKernel γ) x) d t := by
    intro t ht
    have hWt_pos := hW_pos t ht
    have hd_wW : HasDerivAt (fun x => w x / W x - γ)
        ((w' t * W t - w t * w t) / (W t) ^ 2) t :=
      ((hw_deriv t).div (hW_deriv t) hWt_pos.ne').sub_const γ
    have hcongr : (fun x => (f x - γ * conv f (expKernel γ) x) / conv f (expKernel γ) x) =ᶠ[𝓝 t]
        fun x => w x / W x - γ := by
      filter_upwards [eventually_gt_nhds ht] with x hx
      exact hlog_eq x hx
    have hd := hd_wW.congr_of_eventuallyEq hcongr
    -- Show w'(t) * W(t) < w(t)^2
    have hineq_le : ∀ s ∈ Set.Icc (0 : ℝ) t, w' t * w s ≤ w t * w' s := by
      intro s hs
      rcases eq_or_lt_of_le hs.1 with rfl | hs_pos
      · -- By continuity from the right, since it holds for all u ∈ (0, t)
        have hlim1 : Tendsto (fun u => w' t * w u) (𝓝[>] 0) (nhds (w' t * w 0)) :=
          ((continuous_const.mul hw_cont).continuousAt.tendsto).mono_left nhdsWithin_le_nhds
        have hlim2 : Tendsto (fun u => w t * w' u) (𝓝[>] 0) (nhds (w t * w' 0)) :=
          ((continuous_const.mul hw'_cont).continuousAt.tendsto).mono_left nhdsWithin_le_nhds
        refine le_of_tendsto_of_tendsto hlim1 hlim2 ?_
        filter_upwards [self_mem_nhdsWithin, eventually_nhdsWithin_of_eventually_nhds (eventually_lt_nhds ht)] with u hu0 hut
        have hrat : f' t / f t ≤ f' u / f u := hanti hu0 ht hut.le
        have h1 : w' t / w t ≤ w' u / w u := by
          have hwt : w' t / w t = γ + f' t / f t := by
            dsimp only [w, w']; field_simp [(Real.exp_pos _).ne', (hf_pos t ht).ne']
          have hwu : w' u / w u = γ + f' u / f u := by
            dsimp only [w, w']; field_simp [(Real.exp_pos _).ne', (hf_pos u hu0).ne']
          linarith
        have hpos_t := hw_pos t ht
        have hpos_u := hw_pos u hu0
        have := (div_le_div_iff₀ hpos_t hpos_u).mp h1
        linarith
      · have hrat : f' t / f t ≤ f' s / f s := hanti hs_pos ht hs.2
        have h1 : w' t / w t ≤ w' s / w s := by
          have hwt : w' t / w t = γ + f' t / f t := by
            dsimp only [w, w']; field_simp [(Real.exp_pos _).ne', (hf_pos t ht).ne']
          have hws : w' s / w s = γ + f' s / f s := by
            dsimp only [w, w']; field_simp [(Real.exp_pos _).ne', (hf_pos s hs_pos).ne']
          linarith
        have := (div_le_div_iff₀ (hw_pos t ht) (hw_pos s hs_pos)).mp h1
        linarith
    have hftc : ∫ s in (0 : ℝ)..t, w' s = w t - w 0 :=
      intervalIntegral.integral_eq_sub_of_hasDerivAt (fun x _ => hw_deriv x) (hw'_cont.intervalIntegrable 0 t)
    have hnum_lt : w' t * W t - w t * w t < 0 := by
      rcases hstrict with hf0_pos | hstrict_anti
      · have hint_le : ∫ s in (0 : ℝ)..t, w' t * w s ≤ ∫ s in (0 : ℝ)..t, w t * w' s :=
          intervalIntegral.integral_mono_on ht.le
            ((continuous_const.mul hw_cont).intervalIntegrable 0 t)
            ((continuous_const.mul hw'_cont).intervalIntegrable 0 t) hineq_le
        rw [intervalIntegral.integral_const_mul, intervalIntegral.integral_const_mul, hftc] at hint_le
        have hw0_pos : 0 < w 0 := by simp [w, hf0_pos]
        have hwt_pos : 0 < w t := hw_pos t ht
        have hprod_pos : 0 < w t * w 0 := mul_pos hwt_pos hw0_pos
        dsimp only [W]
        linarith
      · have hstrict_pt : w' t * w (t / 2) < w t * w' (t / 2) := by
          have ht2_pos : 0 < t / 2 := by linarith
          have ht2_lt : t / 2 < t := by linarith
          have hrat : f' t / f t < f' (t / 2) / f (t / 2) := hstrict_anti ht2_pos ht ht2_lt
          have h1 : w' t / w t < w' (t / 2) / w (t / 2) := by
            have hwt : w' t / w t = γ + f' t / f t := by
              dsimp only [w, w']; field_simp [(Real.exp_pos _).ne', (hf_pos t ht).ne']
            have hws : w' (t / 2) / w (t / 2) = γ + f' (t / 2) / f (t / 2) := by
              dsimp only [w, w']; field_simp [(Real.exp_pos _).ne', (hf_pos (t / 2) ht2_pos).ne']
            linarith
          have := (div_lt_div_iff₀ (hw_pos t ht) (hw_pos (t / 2) ht2_pos)).mp h1
          linarith
        have hint_lt : ∫ s in (0 : ℝ)..t, w' t * w s < ∫ s in (0 : ℝ)..t, w t * w' s :=
          intervalIntegral.integral_lt_integral_of_continuousOn_of_le_of_exists_lt ht
            (continuous_const.mul hw_cont).continuousOn (continuous_const.mul hw'_cont).continuousOn
            (fun s hs => hineq_le s ⟨hs.1.le, hs.2⟩) ⟨t / 2, ⟨by linarith, by linarith⟩, hstrict_pt⟩
        rw [intervalIntegral.integral_const_mul, intervalIntegral.integral_const_mul, hftc] at hint_lt
        have hw0_nn : 0 ≤ w 0 := hw_nn 0 le_rfl
        have hwt_pos : 0 < w t := hw_pos t ht
        have hprod_nn : 0 ≤ w t * w 0 := mul_nonneg hwt_pos.le hw0_nn
        dsimp only [W]
        linarith
    exact ⟨(w' t * W t - w t * w t) / (W t) ^ 2, div_neg_of_neg_of_pos hnum_lt (sq_pos_of_pos hWt_pos), hd⟩
  refine ⟨hpoint, ?_⟩
  refine strictAntiOn_of_deriv_neg (convex_Ioi (0 : ℝ)) ?_ ?_
  · exact fun x hx => (hpoint x hx).choose_spec.2.continuousAt.continuousWithinAt
  · intro x hx
    rw [interior_Ioi] at hx
    obtain ⟨d, hd_neg, hderiv_x⟩ := hpoint x hx
    rwa [hderiv_x.deriv]

/-- Lemma 2 (Log-concavity of `q`): For every model `m` and `k ≥ k0`, `t ↦ q'_{k0,k}(t) / q_{k0,k}(t)`
is non-increasing on `(0, ∞)`, and strictly decreasing with strictly negative derivative for `k > k0`. -/
theorem q_logDeriv_antitone_and_strict (m : Model) {k0 k : ℕ} (hk : k0 ≤ k) :
    AntitoneOn (fun t => qDeriv m k0 k t / q m k0 k t) (Ioi 0) ∧
    (k0 < k → StrictAntiOn (fun t => qDeriv m k0 k t / q m k0 k t) (Ioi 0) ∧
      ∀ t, 0 < t → ∃ d < 0, HasDerivAt (fun x => qDeriv m k0 k x / q m k0 k x) d t) := by
  obtain ⟨n, rfl⟩ : ∃ n, k = k0 + n := ⟨k - k0, by omega⟩
  clear hk
  induction n with
  | zero =>
    rw [add_zero]
    have hconst : ∀ t, 0 < t → qDeriv m k0 k0 t / q m k0 k0 t = -m.gamma k0 := fun t ht => by
      simp only [qDeriv, lt_self_iff_false, ↓reduceIte]
      exact mul_div_cancel_right₀ _ (q_pos m le_rfl ht).ne'
    refine ⟨?_, fun h => absurd h (lt_irrefl _)⟩
    intro a ha b hb _
    dsimp only
    rw [hconst a ha, hconst b hb]
  | succ n ih =>
    have hidx : k0 + (n + 1) = (k0 + n) + 1 := by omega
    rw [hidx]
    have hstep_eq : ∀ x, qDeriv m k0 (k0 + n + 1) x / q m k0 (k0 + n + 1) x =
        (q m k0 (k0 + n) x - m.gamma (k0 + n + 1) * conv (q m k0 (k0 + n)) (expKernel (m.gamma (k0 + n + 1))) x) /
          conv (q m k0 (k0 + n)) (expKernel (m.gamma (k0 + n + 1))) x := fun x => by
      have hne : ¬ (k0 + n + 1 < k0) := by omega
      have hne2 : ¬ (k0 + n + 1 = k0) := by omega
      simp only [qDeriv, hne, hne2, ↓reduceIte, Nat.add_sub_cancel]
      rw [q_succ m (by omega)]
      have hlam_ne : m.lam (k0 + n) ≠ 0 := (m.lam_pos _).ne'
      have hnum : m.lam (k0 + n) * q m k0 (k0 + n) x -
          m.gamma (k0 + n + 1) * (m.lam (k0 + n) * conv (q m k0 (k0 + n)) (expKernel (m.gamma (k0 + n + 1))) x) =
          m.lam (k0 + n) * (q m k0 (k0 + n) x -
          m.gamma (k0 + n + 1) * conv (q m k0 (k0 + n)) (expKernel (m.gamma (k0 + n + 1))) x) := by ring
      rw [hnum, mul_div_mul_left _ _ hlam_ne]
    have hstrict_hyp : 0 < q m k0 (k0 + n) 0 ∨
        StrictAntiOn (fun t => qDeriv m k0 (k0 + n) t / q m k0 (k0 + n) t) (Ioi 0) := by
      cases n with
      | zero => left; rw [add_zero, q_zero_self]; exact zero_lt_one
      | succ n' => right; exact (ih.2 (by omega)).1
    obtain ⟨hpt, hstrict⟩ := conv_expKernel_strictLogConcave
      (q_continuous m k0 (k0 + n)) (qDeriv_continuous m k0 (k0 + n))
      (hasDerivAt_q m k0 (k0 + n))
      (fun t ht => q_pos m (by omega) ht) (q_nonneg m k0 (k0 + n) le_rfl)
      ih.1 hstrict_hyp (m.gamma (k0 + n + 1))
    have hfn_eq : (fun x => qDeriv m k0 (k0 + n + 1) x / q m k0 (k0 + n + 1) x) =
        fun x => (q m k0 (k0 + n) x - m.gamma (k0 + n + 1) * conv (q m k0 (k0 + n)) (expKernel (m.gamma (k0 + n + 1))) x) /
          conv (q m k0 (k0 + n)) (expKernel (m.gamma (k0 + n + 1))) x := funext hstep_eq
    rw [hfn_eq]
    exact ⟨hstrict.antitoneOn, fun _ => ⟨hstrict, hpt⟩⟩

lemma q_logDeriv_antitone (m : Model) {k0 k : ℕ} (hk : k0 ≤ k) :
    AntitoneOn (fun t => qDeriv m k0 k t / q m k0 k t) (Ioi 0) :=
  (q_logDeriv_antitone_and_strict m hk).1

lemma q_logDeriv_strictAnti (m : Model) {k0 k : ℕ} (hk : k0 < k) :
    StrictAntiOn (fun t => qDeriv m k0 k t / q m k0 k t) (Ioi 0) :=
  ((q_logDeriv_antitone_and_strict m hk.le).2 hk).1

theorem q_log_second_deriv_neg (m : Model) {k0 k : ℕ} (hk : k0 < k) {t : ℝ} (ht : 0 < t) :
    ∃ d < 0, HasDerivAt (fun x => qDeriv m k0 k x / q m k0 k x) d t :=
  ((q_logDeriv_antitone_and_strict m hk.le).2 hk).2 t ht

/-- Any `C¹` positive function with non-increasing log-derivative satisfies the PF2
(discrete log-concavity) inequality `f(a) * f(b + δ) ≤ f(a + δ) * f(b)` for `0 < a ≤ b`, `δ ≥ 0`. -/
lemma logConcave_pf2 {f f' : ℝ → ℝ}
    (hderiv : ∀ t, HasDerivAt f (f' t) t)
    (hf_pos : ∀ t, 0 < t → 0 < f t)
    (hanti : AntitoneOn (fun t => f' t / f t) (Ioi 0))
    {a b δ : ℝ} (ha : 0 < a) (hab : a ≤ b) (hδ : 0 ≤ δ) :
    f a * f (b + δ) ≤ f (a + δ) * f b := by
  let g : ℝ → ℝ := fun t => Real.log (f (t + δ)) - Real.log (f t)
  have hg_deriv : ∀ t, 0 < t → HasDerivAt g (f' (t + δ) / f (t + δ) - f' t / f t) t := by
    intro t ht
    have h1 : HasDerivAt (fun x => f (x + δ)) (f' (t + δ)) t := by
      have hcomp := (hderiv (t + δ)).comp t ((hasDerivAt_id t).add_const δ)
      simpa [Function.comp_def] using hcomp
    have h2 : HasDerivAt (fun x => Real.log (f (x + δ))) (f' (t + δ) / f (t + δ)) t :=
      h1.log (hf_pos (t + δ) (by linarith)).ne'
    have h3 : HasDerivAt (fun x => Real.log (f x)) (f' t / f t) t :=
      (hderiv t).log (hf_pos t ht).ne'
    exact h2.sub h3
  have hg_anti : AntitoneOn g (Ioi 0) := by
    refine antitoneOn_of_deriv_nonpos (convex_Ioi (0 : ℝ)) ?_ ?_ ?_
    · exact fun x hx => (hg_deriv x hx).continuousAt.continuousWithinAt
    · intro x hx
      rw [interior_Ioi] at hx
      exact (hg_deriv x hx).differentiableAt.differentiableWithinAt
    · intro x hx
      rw [interior_Ioi] at hx
      have hx0 : 0 < x := hx
      rw [(hg_deriv x hx0).deriv]
      have hle : f' (x + δ) / f (x + δ) ≤ f' x / f x :=
        hanti hx0 (show 0 < x + δ by linarith) (by linarith)
      linarith
  have hgb_le : g b ≤ g a := hg_anti ha (lt_of_lt_of_le ha hab) hab
  have hexp : Real.exp (g b) ≤ Real.exp (g a) := Real.exp_le_exp.mpr hgb_le
  have hpos_a := hf_pos a ha
  have hpos_b := hf_pos b (lt_of_lt_of_le ha hab)
  have hpos_ad := hf_pos (a + δ) (by linarith)
  have hpos_bd := hf_pos (b + δ) (by linarith)
  have hga : Real.exp (g a) = f (a + δ) / f a := by
    dsimp only [g]
    rw [Real.exp_sub, Real.exp_log hpos_ad, Real.exp_log hpos_a]
  have hgb : Real.exp (g b) = f (b + δ) / f b := by
    dsimp only [g]
    rw [Real.exp_sub, Real.exp_log hpos_bd, Real.exp_log hpos_b]
  rw [hga, hgb] at hexp
  have := (div_le_div_iff₀ hpos_b hpos_a).mp hexp
  linarith

lemma q_pf2 (m : Model) {k0 k : ℕ} (hk : k0 ≤ k)
    {a b δ : ℝ} (ha : 0 < a) (hab : a ≤ b) (hδ : 0 ≤ δ) :
    q m k0 k a * q m k0 k (b + δ) ≤ q m k0 k (a + δ) * q m k0 k b :=
  logConcave_pf2 (hasDerivAt_q m k0 k) (fun _ ht => q_pos m hk ht) (q_logDeriv_antitone m hk) ha hab hδ

/-- For any positive log-concave `f`, the ratio `t ↦ (f ⋆ e_γ)(t) / f(t)` is strictly increasing on `(0, ∞)`. -/
lemma conv_expKernel_ratio_strictMono {f f' : ℝ → ℝ} (hf : Continuous f)
    (hderiv : ∀ t, HasDerivAt f (f' t) t)
    (hf_pos : ∀ t, 0 < t → 0 < f t) (hf_nn : ∀ t, 0 ≤ t → 0 ≤ f t)
    (hanti : AntitoneOn (fun t => f' t / f t) (Ioi 0)) (γ : ℝ) :
    StrictMonoOn (fun t => conv f (expKernel γ) t / f t) (Ioi 0) := by
  intro t₁ ht₁ t₂ ht₂ hlt
  have hrew : ∀ t, 0 < t → conv f (expKernel γ) t / f t =
      ∫ s in (0 : ℝ)..t, expKernel γ s * (f (t - s) / f t) := fun t _ => by
    rw [conv_comm]
    unfold conv
    rw [div_eq_mul_inv, mul_comm, ← intervalIntegral.integral_const_mul]
    refine intervalIntegral.integral_congr fun s _ => by ring
  dsimp only
  rw [hrew t₁ ht₁, hrew t₂ ht₂]
  have hc2 : Continuous (fun s => expKernel γ s * (f (t₂ - s) / f t₂)) :=
    (expKernel_continuous γ).mul ((hf.comp (continuous_const.sub continuous_id)).div_const _)
  have hc1 : Continuous (fun s => expKernel γ s * (f (t₁ - s) / f t₁)) :=
    (expKernel_continuous γ).mul ((hf.comp (continuous_const.sub continuous_id)).div_const _)
  rw [← intervalIntegral.integral_add_adjacent_intervals (hc2.intervalIntegrable 0 t₁) (hc2.intervalIntegrable t₁ t₂)]
  have hpart1 : ∫ s in (0 : ℝ)..t₁, expKernel γ s * (f (t₁ - s) / f t₁) ≤
      ∫ s in (0 : ℝ)..t₁, expKernel γ s * (f (t₂ - s) / f t₂) := by
    refine intervalIntegral.integral_mono_on ht₁.le (hc1.intervalIntegrable 0 t₁) (hc2.intervalIntegrable 0 t₁) fun s hs => ?_
    refine mul_le_mul_of_nonneg_left ?_ (expKernel_pos γ s).le
    rcases eq_or_lt_of_le hs.2 with heq | hs_lt
    · rw [heq]
      have hlim1 : Tendsto (fun u => f (t₁ - u) / f t₁) (𝓝[<] t₁) (nhds (f (t₁ - t₁) / f t₁)) :=
        (((hf.comp (continuous_const.sub continuous_id)).div_const _).continuousAt.tendsto).mono_left nhdsWithin_le_nhds
      have hlim2 : Tendsto (fun u => f (t₂ - u) / f t₂) (𝓝[<] t₁) (nhds (f (t₂ - t₁) / f t₂)) :=
        (((hf.comp (continuous_const.sub continuous_id)).div_const _).continuousAt.tendsto).mono_left nhdsWithin_le_nhds
      refine le_of_tendsto_of_tendsto hlim1 hlim2 ?_
      filter_upwards [self_mem_nhdsWithin, eventually_nhdsWithin_of_eventually_nhds (eventually_gt_nhds ht₁)] with u hu_lt hu_pos
      have hu_lt' : u < t₁ := hu_lt
      have hpf := logConcave_pf2 hderiv hf_pos hanti (a := t₁ - u) (b := t₁) (δ := t₂ - t₁)
        (by linarith) (by linarith) (by linarith)
      have heq1 : t₁ - u + (t₂ - t₁) = t₂ - u := by ring
      have heq2 : t₁ + (t₂ - t₁) = t₂ := by ring
      rw [heq1, heq2] at hpf
      exact (div_le_div_iff₀ (hf_pos t₁ ht₁) (hf_pos t₂ ht₂)).mpr (by linarith)
    · have hpf := logConcave_pf2 hderiv hf_pos hanti (a := t₁ - s) (b := t₁) (δ := t₂ - t₁)
        (by linarith) (by linarith [hs.1]) (by linarith)
      have heq1 : t₁ - s + (t₂ - t₁) = t₂ - s := by ring
      have heq2 : t₁ + (t₂ - t₁) = t₂ := by ring
      rw [heq1, heq2] at hpf
      exact (div_le_div_iff₀ (hf_pos t₁ ht₁) (hf_pos t₂ ht₂)).mpr (by linarith)
  have hpart2 : 0 < ∫ s in t₁..t₂, expKernel γ s * (f (t₂ - s) / f t₂) := by
    refine intervalIntegral.integral_pos hlt hc2.continuousOn ?_ ?_
    · intro s hs
      exact mul_nonneg (expKernel_pos γ s).le (div_nonneg (hf_nn _ (by linarith [hs.2])) (hf_pos t₂ ht₂).le)
    · refine ⟨(t₁ + t₂) / 2, ⟨by linarith, by linarith⟩, ?_⟩
      exact mul_pos (expKernel_pos _ _) (div_pos (hf_pos _ (by linarith)) (hf_pos t₂ ht₂))
  linarith

/-- For `k0 < k1 ≤ k`, the allele ratio `t ↦ q_{k0, k}(t) / q_{k1, k}(t)` is strictly increasing on `(0, ∞)`. -/
lemma q_allele_ratio_strictMono (m : Model) {k0 k1 k : ℕ} (h01 : k0 < k1) (h1k : k1 ≤ k) :
    StrictMonoOn (fun t => q m k0 k t / q m k1 k t) (Ioi 0) := by
  obtain ⟨d, rfl⟩ : ∃ d, k1 = k0 + (d + 1) := ⟨k1 - k0 - 1, by omega⟩
  clear h01
  induction d generalizing k0 with
  | zero =>
    have hstep : (fun t => q m k0 k t / q m (k0 + 1) k t) =
        fun t => m.lam k0 * (conv (q m (k0 + 1) k) (expKernel (m.gamma k0)) t / q m (k0 + 1) k t) := by
      ext t
      have hk : k = (k - 1) + 1 := by omega
      rw [hk, q_backward_conv m (by omega), conv_comm]
      have hk' : k - 1 + 1 = k := by omega
      rw [hk', mul_div_assoc]
    rw [hstep]
    have hmono := conv_expKernel_ratio_strictMono (q_continuous m (k0 + 1) k)
      (hasDerivAt_q m (k0 + 1) k) (fun _ ht => q_pos m h1k ht)
      (fun _ ht => q_nonneg m (k0 + 1) k ht) (q_logDeriv_antitone m h1k) (m.gamma k0)
    intro a ha b hb hab
    exact mul_lt_mul_of_pos_left (hmono ha hb hab) (m.lam_pos k0)
  | succ d ih =>
    have h1 : StrictMonoOn (fun t => q m k0 k t / q m (k0 + 1) k t) (Ioi 0) := by
      have hstep : (fun t => q m k0 k t / q m (k0 + 1) k t) =
          fun t => m.lam k0 * (conv (q m (k0 + 1) k) (expKernel (m.gamma k0)) t / q m (k0 + 1) k t) := by
        ext t
        have hk : k = (k - 1) + 1 := by omega
        rw [hk, q_backward_conv m (by omega), conv_comm]
        have hk' : k - 1 + 1 = k := by omega
        rw [hk', mul_div_assoc]
      rw [hstep]
      have hmono := conv_expKernel_ratio_strictMono (q_continuous m (k0 + 1) k)
        (hasDerivAt_q m (k0 + 1) k) (fun _ ht => q_pos m (by omega) ht)
        (fun _ ht => q_nonneg m (k0 + 1) k ht) (q_logDeriv_antitone m (by omega)) (m.gamma k0)
      intro a ha b hb hab
      exact mul_lt_mul_of_pos_left (hmono ha hb hab) (m.lam_pos k0)
    have h2 : StrictMonoOn (fun t => q m (k0 + 1) k t / q m (k0 + (d + 1 + 1)) k t) (Ioi 0) := by
      have hidx : k0 + (d + 1 + 1) = (k0 + 1) + (d + 1) := by omega
      rw [hidx]
      exact ih (by omega)
    intro a ha b hb hab
    have hpos1 : 0 < q m k0 k a / q m (k0 + 1) k a :=
      div_pos (q_pos m (by omega) ha) (q_pos m (by omega) ha)
    have hpos2 : 0 < q m (k0 + 1) k b / q m (k0 + (d + 1 + 1)) k b :=
      div_pos (q_pos m (by omega) hb) (q_pos m h1k hb)
    have hprod := mul_lt_mul'' (h1 ha hb hab) (h2 ha hb hab) hpos1.le
      (div_pos (q_pos m (by omega) ha) (q_pos m h1k ha)).le
    have hca : q m k0 k a / q m (k0 + 1) k a * (q m (k0 + 1) k a / q m (k0 + (d + 1 + 1)) k a) =
        q m k0 k a / q m (k0 + (d + 1 + 1)) k a :=
      div_mul_div_cancel₀ (q_pos m (by omega) ha).ne'
    have hcb : q m k0 k b / q m (k0 + 1) k b * (q m (k0 + 1) k b / q m (k0 + (d + 1 + 1)) k b) =
        q m k0 k b / q m (k0 + (d + 1 + 1)) k b :=
      div_mul_div_cancel₀ (q_pos m (by omega) hb).ne'
    dsimp only at hprod ⊢
    rw [hca, hcb] at hprod
    exact hprod

/-- Weighted Laplace-type convolution integral `Z(f, T; γ) = ∫_0^T exp (-γ u) f(T - u) du`. -/
noncomputable def Z (f : ℝ → ℝ) (T γ : ℝ) : ℝ :=
  ∫ u in (0 : ℝ)..T, Real.exp (-γ * u) * f (T - u)

/-- First backward-residence-time moment `M(f, T; γ) = ∫_0^T u exp (-γ u) f(T - u) du`. -/
noncomputable def M (f : ℝ → ℝ) (T γ : ℝ) : ℝ :=
  ∫ u in (0 : ℝ)..T, u * Real.exp (-γ * u) * f (T - u)

/-- Conditional mean backward residence time `m(f, T; γ) = M(f, T; γ) / Z(f, T; γ)`. -/
noncomputable def meanRes (f : ℝ → ℝ) (T γ : ℝ) : ℝ :=
  M f T γ / Z f T γ

lemma Z_eq_conv (f : ℝ → ℝ) (T γ : ℝ) : Z f T γ = conv f (expKernel γ) T := by
  rw [conv_comm]
  rfl

lemma Z_pos {f : ℝ → ℝ} (hf : Continuous f) (hf_pos : ∀ s, 0 < s → 0 < f s)
    (hf_nn : ∀ s, 0 ≤ s → 0 ≤ f s) {T : ℝ} (hT : 0 < T) (γ : ℝ) : 0 < Z f T γ := by
  rw [Z_eq_conv]
  exact conv_pos hf (expKernel_continuous γ) hf_pos (fun _ _ => expKernel_pos _ _)
    hf_nn (fun _ _ => (expKernel_pos _ _).le) hT

/-- Differentiation under the integral sign: `∂/∂γ Z(f, T; γ) = -M(f, T; γ)`. -/
lemma hasDerivAt_Z {f : ℝ → ℝ} (hf : Continuous f) {T : ℝ} (hT : 0 ≤ T) (γ : ℝ) :
    HasDerivAt (Z f T) (-M f T γ) γ := by
  let F : ℝ → ℝ → ℝ := fun g u => Real.exp (-g * u) * f (T - u)
  let F' : ℝ → ℝ → ℝ := fun g u => -(u * Real.exp (-g * u) * f (T - u))
  have hfc : Continuous (fun u => f (T - u)) := hf.comp (continuous_const.sub continuous_id)
  obtain ⟨B, hB⟩ := isCompact_Icc.exists_bound_of_continuousOn (s := Set.Icc 0 T) hfc.continuousOn
  let C : ℝ := T * Real.exp ((|γ| + 1) * T) * max B 0
  have hdom := intervalIntegral.hasDerivAt_integral_of_dominated_loc_of_deriv_le
    (μ := volume) (F := F) (F' := F') (x₀ := γ) (s := Metric.ball γ 1)
    (bound := fun _ => C) (a := 0) (b := T)
    (Metric.ball_mem_nhds γ zero_lt_one)
    (Eventually.of_forall fun g =>
      ((Real.continuous_exp.comp (continuous_const.mul continuous_id)).mul hfc).aestronglyMeasurable)
    (((Real.continuous_exp.comp (continuous_const.mul continuous_id)).mul hfc).intervalIntegrable 0 T)
    (((continuous_id.mul (Real.continuous_exp.comp (continuous_const.mul continuous_id))).mul hfc).neg.aestronglyMeasurable)
    (Eventually.of_forall fun u hu g hg => by
      rw [Set.uIoc_of_le hT] at hu
      have hu_icc : u ∈ Set.Icc (0 : ℝ) T := ⟨hu.1.le, hu.2⟩
      have hfu : |f (T - u)| ≤ max B 0 := le_trans (by simpa [Real.norm_eq_abs] using hB u hu_icc) (le_max_left _ _)
      have hg_abs : |g| ≤ |γ| + 1 := by
        have hdist : |g - γ| < 1 := by simpa [Metric.mem_ball, Real.dist_eq] using hg
        have := abs_sub_abs_le_abs_sub g γ
        linarith
      have hexp_le : Real.exp (-g * u) ≤ Real.exp ((|γ| + 1) * T) := by
        apply Real.exp_le_exp.mpr
        have h1 : -g * u ≤ |g| * u := by
          have := neg_le_abs g
          exact mul_le_mul_of_nonneg_right this hu_icc.1
        have h2 : |g| * u ≤ (|γ| + 1) * T :=
          mul_le_mul hg_abs hu_icc.2 hu_icc.1 (by positivity)
        linarith
      simp only [F', Real.norm_eq_abs, abs_neg, abs_mul, abs_of_nonneg hu_icc.1,
        abs_of_pos (Real.exp_pos _)]
      dsimp only [C]
      have h1 : u * Real.exp (-g * u) ≤ T * Real.exp ((|γ| + 1) * T) :=
        mul_le_mul hu_icc.2 hexp_le (Real.exp_pos _).le hT
      exact mul_le_mul h1 hfu (abs_nonneg _) (by positivity))
    intervalIntegrable_const
    (Eventually.of_forall fun u _ g _ => by
      have h1 : HasDerivAt (fun x : ℝ => -x * u) (-u) g := by
        have := ((hasDerivAt_id g).neg).mul_const u
        simpa using this
      have h2 := (h1.exp).mul_const (f (T - u))
      exact h2.congr_deriv (by dsimp only [F']; ring))
  have hneg : ∫ u in (0 : ℝ)..T, F' γ u = -M f T γ := by
    simp only [F', M, intervalIntegral.integral_neg]
  rw [hneg] at hdom
  exact hdom.2

lemma hasDerivAt_Z_ratio {f₁ f₂ : ℝ → ℝ} (hf₁ : Continuous f₁) (hf₂ : Continuous f₂)
    (hf₁_pos : ∀ s, 0 < s → 0 < f₁ s) (hf₁_nn : ∀ s, 0 ≤ s → 0 ≤ f₁ s)
    (hf₂_pos : ∀ s, 0 < s → 0 < f₂ s) (hf₂_nn : ∀ s, 0 ≤ s → 0 ≤ f₂ s)
    {T₁ T₂ : ℝ} (hT₁ : 0 < T₁) (hT₂ : 0 < T₂) (γ : ℝ) :
    HasDerivAt (fun g => Z f₂ T₂ g / Z f₁ T₁ g)
      ((Z f₂ T₂ γ / Z f₁ T₁ γ) * (meanRes f₁ T₁ γ - meanRes f₂ T₂ γ)) γ := by
  have hd1 := hasDerivAt_Z hf₁ hT₁.le γ
  have hd2 := hasDerivAt_Z hf₂ hT₂.le γ
  have hZ1_ne : Z f₁ T₁ γ ≠ 0 := (Z_pos hf₁ hf₁_pos hf₁_nn hT₁ γ).ne'
  have hZ2_ne : Z f₂ T₂ γ ≠ 0 := (Z_pos hf₂ hf₂_pos hf₂_nn hT₂ γ).ne'
  refine (hd2.div hd1 hZ1_ne).congr_deriv ?_
  dsimp only [meanRes]
  field_simp [hZ1_ne, hZ2_ne]
  ring

/-- Master zero-Fubini MLR mean-ordering lemma: if `g₂/g₁` is non-decreasing on `(0, T₁)`
and either `T₁ < T₂` or `g₂/g₁` is strictly increasing on `(0, T₁)`, then
`meanRes f₁ T₁ γ < meanRes f₂ T₂ γ` for every `γ ∈ ℝ`. -/
lemma meanRes_lt_of_mlr {f₁ f₂ : ℝ → ℝ} (hf₁ : Continuous f₁) (hf₂ : Continuous f₂)
    (hf₁_pos : ∀ s, 0 < s → 0 < f₁ s) (hf₁_nn : ∀ s, 0 ≤ s → 0 ≤ f₁ s)
    (hf₂_pos : ∀ s, 0 < s → 0 < f₂ s) (hf₂_nn : ∀ s, 0 ≤ s → 0 ≤ f₂ s)
    {T₁ T₂ : ℝ} (hT₁ : 0 < T₁) (hT₁₂ : T₁ ≤ T₂)
    (hmlr : ∀ u v, 0 < u → u < v → v < T₁ →
      f₂ (T₂ - u) * f₁ (T₁ - v) ≤ f₂ (T₂ - v) * f₁ (T₁ - u))
    (hstrict : T₁ < T₂ ∨ ∀ u v, 0 < u → u < v → v < T₁ →
      f₂ (T₂ - u) * f₁ (T₁ - v) < f₂ (T₂ - v) * f₁ (T₁ - u)) (γ : ℝ) :
    meanRes f₁ T₁ γ < meanRes f₂ T₂ γ := by
  have hT₂ : 0 < T₂ := lt_of_lt_of_le hT₁ hT₁₂
  have hZ1_pos := Z_pos hf₁ hf₁_pos hf₁_nn hT₁ γ
  have hZ2_pos := Z_pos hf₂ hf₂_pos hf₂_nn hT₂ γ
  unfold meanRes
  rw [div_lt_div_iff₀ hZ1_pos hZ2_pos]
  let g₁ : ℝ → ℝ := fun u => Real.exp (-γ * u) * f₁ (T₁ - u)
  let g₂ : ℝ → ℝ := fun u => Real.exp (-γ * u) * f₂ (T₂ - u)
  have hg1_cont : Continuous g₁ :=
    (Real.continuous_exp.comp (continuous_const.mul continuous_id)).mul (hf₁.comp (continuous_const.sub continuous_id))
  have hg2_cont : Continuous g₂ :=
    (Real.continuous_exp.comp (continuous_const.mul continuous_id)).mul (hf₂.comp (continuous_const.sub continuous_id))
  have hg1_nn : ∀ u ∈ Set.Icc 0 T₁, 0 ≤ g₁ u := fun u hu =>
    mul_nonneg (Real.exp_pos _).le (hf₁_nn _ (by linarith [hu.2]))
  have hg2_nn : ∀ u ∈ Set.Icc 0 T₂, 0 ≤ g₂ u := fun u hu =>
    mul_nonneg (Real.exp_pos _).le (hf₂_nn _ (by linarith [hu.2]))
  -- Split M₂ * Z₁ - M₁ * Z₂ into [0, T₁]² symmetrized part + [T₁, T₂] × [0, T₁] tail part
  let A1 : ℝ := ∫ u in (0 : ℝ)..T₁, ∫ v in (0 : ℝ)..T₁, (u - v) * (g₂ u * g₁ v - g₂ v * g₁ u)
  let A2 : ℝ := ∫ u in T₁..T₂, ∫ v in (0 : ℝ)..T₁, (u - v) * g₂ u * g₁ v
  have hI_g1 : IntervalIntegrable g₁ volume 0 T₁ := hg1_cont.intervalIntegrable 0 T₁
  have hI_vg1 : IntervalIntegrable (fun v => v * g₁ v) volume 0 T₁ :=
    (continuous_id.mul hg1_cont).intervalIntegrable 0 T₁
  have hI_g2_1 : IntervalIntegrable g₂ volume 0 T₁ := hg2_cont.intervalIntegrable 0 T₁
  have hI_ug2_1 : IntervalIntegrable (fun u => u * g₂ u) volume 0 T₁ :=
    (continuous_id.mul hg2_cont).intervalIntegrable 0 T₁
  have hI_g2_2 : IntervalIntegrable g₂ volume T₁ T₂ := hg2_cont.intervalIntegrable T₁ T₂
  have hI_ug2_2 : IntervalIntegrable (fun u => u * g₂ u) volume T₁ T₂ :=
    (continuous_id.mul hg2_cont).intervalIntegrable T₁ T₂
  have hA1_eq : A1 = 2 * ((∫ u in (0 : ℝ)..T₁, u * g₂ u) * (∫ v in (0 : ℝ)..T₁, g₁ v) -
      (∫ u in (0 : ℝ)..T₁, g₂ u) * (∫ v in (0 : ℝ)..T₁, v * g₁ v)) := by
    let I1 := ∫ v in (0 : ℝ)..T₁, g₁ v
    let I2 := ∫ v in (0 : ℝ)..T₁, g₂ v
    let J1 := ∫ v in (0 : ℝ)..T₁, v * g₁ v
    let J2 := ∫ v in (0 : ℝ)..T₁, v * g₂ v
    have hinner : ∀ u, (∫ v in (0 : ℝ)..T₁, (u - v) * (g₂ u * g₁ v - g₂ v * g₁ u)) =
        u * g₂ u * I1 - u * g₁ u * I2 - g₂ u * J1 + g₁ u * J2 := fun u => by
      have hexp : (fun v => (u - v) * (g₂ u * g₁ v - g₂ v * g₁ u)) =
          fun v => ((u * g₂ u) * g₁ v - (u * g₁ u) * g₂ v - g₂ u * (v * g₁ v)) + g₁ u * (v * g₂ v) := by
        ext v; ring
      rw [hexp]
      have ha1 := hI_g1.const_mul (u * g₂ u)
      have ha2 := hI_g2_1.const_mul (u * g₁ u)
      have ha3 := hI_vg1.const_mul (g₂ u)
      have ha4 := hI_ug2_1.const_mul (g₁ u)
      rw [intervalIntegral.integral_add ((ha1.sub ha2).sub ha3) ha4,
          intervalIntegral.integral_sub (ha1.sub ha2) ha3,
          intervalIntegral.integral_sub ha1 ha2,
          intervalIntegral.integral_const_mul, intervalIntegral.integral_const_mul,
          intervalIntegral.integral_const_mul, intervalIntegral.integral_const_mul]
    dsimp only [A1]
    simp_rw [hinner]
    have hb1 := hI_ug2_1.mul_const I1
    have hb2 := hI_vg1.mul_const I2
    have hb3 := hI_g2_1.mul_const J1
    have hb4 := hI_g1.mul_const J2
    rw [intervalIntegral.integral_add ((hb1.sub hb2).sub hb3) hb4,
        intervalIntegral.integral_sub (hb1.sub hb2) hb3,
        intervalIntegral.integral_sub hb1 hb2,
        intervalIntegral.integral_mul_const, intervalIntegral.integral_mul_const,
        intervalIntegral.integral_mul_const, intervalIntegral.integral_mul_const]
    dsimp only [I1, I2, J1, J2]
    ring
  have hA2_eq : A2 = (∫ u in T₁..T₂, u * g₂ u) * (∫ v in (0 : ℝ)..T₁, g₁ v) -
      (∫ u in T₁..T₂, g₂ u) * (∫ v in (0 : ℝ)..T₁, v * g₁ v) := by
    let I1 := ∫ v in (0 : ℝ)..T₁, g₁ v
    let J1 := ∫ v in (0 : ℝ)..T₁, v * g₁ v
    have hinner : ∀ u, (∫ v in (0 : ℝ)..T₁, (u - v) * g₂ u * g₁ v) =
        u * g₂ u * I1 - g₂ u * J1 := fun u => by
      have hexp : (fun v => (u - v) * g₂ u * g₁ v) = fun v => (u * g₂ u) * g₁ v - g₂ u * (v * g₁ v) := by
        ext v; ring
      rw [hexp, intervalIntegral.integral_sub (hI_g1.const_mul _) (hI_vg1.const_mul _),
          intervalIntegral.integral_const_mul, intervalIntegral.integral_const_mul]
    dsimp only [A2]
    simp_rw [hinner]
    rw [intervalIntegral.integral_sub (hI_ug2_2.mul_const I1) (hI_g2_2.mul_const J1),
        intervalIntegral.integral_mul_const, intervalIntegral.integral_mul_const]
  have hsplit_M2 : M f₂ T₂ γ = (∫ u in (0 : ℝ)..T₁, u * g₂ u) + ∫ u in T₁..T₂, u * g₂ u := by
    dsimp only [M, g₂]
    have h := (intervalIntegral.integral_add_adjacent_intervals hI_ug2_1 hI_ug2_2).symm
    have h1 : (∫ u in (0 : ℝ)..T₂, u * Real.exp (-γ * u) * f₂ (T₂ - u)) =
        ∫ u in (0 : ℝ)..T₂, u * g₂ u :=
      intervalIntegral.integral_congr fun u _ => by dsimp only [g₂]; ring
    rw [h1, h]
  have hsplit_Z2 : Z f₂ T₂ γ = (∫ u in (0 : ℝ)..T₁, g₂ u) + ∫ u in T₁..T₂, g₂ u :=
    (intervalIntegral.integral_add_adjacent_intervals hI_g2_1 hI_g2_2).symm
  have hM1 : M f₁ T₁ γ = ∫ v in (0 : ℝ)..T₁, v * g₁ v := by
    dsimp only [M, g₁]; refine intervalIntegral.integral_congr fun v _ => by ring
  have hZ1 : Z f₁ T₁ γ = ∫ v in (0 : ℝ)..T₁, g₁ v := rfl
  have hmaster : M f₂ T₂ γ * Z f₁ T₁ γ - M f₁ T₁ γ * Z f₂ T₂ γ = A1 / 2 + A2 := by
    rw [hsplit_M2, hsplit_Z2, hM1, hZ1, hA1_eq, hA2_eq]; ring
  -- Pointwise nonnegativity of the symmetrized integrand on [0, T₁]²
  have hsym_nn : ∀ u ∈ Set.Icc (0 : ℝ) T₁, ∀ v ∈ Set.Icc (0 : ℝ) T₁,
      0 ≤ (u - v) * (g₂ u * g₁ v - g₂ v * g₁ u) := by
    intro u hu v hv
    have hcore : ∀ x y, 0 ≤ x → x ≤ y → y ≤ T₁ → g₂ x * g₁ y ≤ g₂ y * g₁ x := by
      intro x y hx hxy hy
      rcases eq_or_lt_of_le hxy with rfl | hlt
      · exact le_rfl
      · -- Approximate from interior (0, T₁) if on boundary
        by_cases hInt : 0 < x ∧ y < T₁
        · have h := hmlr x y hInt.1 hlt hInt.2
          dsimp only [g₁, g₂]
          have hpos : 0 < Real.exp (-γ * x) * Real.exp (-γ * y) :=
            mul_pos (Real.exp_pos _) (Real.exp_pos _)
          have := mul_le_mul_of_nonneg_left h hpos.le
          linarith
        · -- Continuity closure from the open triangle 0 < a < b < T₁
          have hlim1 : Tendsto (fun t : ℝ => g₂ ((1 - t) * x + t * ((x + y) / 2)) *
              g₁ ((1 - t) * y + t * ((x + y) / 2))) (𝓝[>] 0) (nhds (g₂ x * g₁ y)) := by
            have hc : Continuous (fun t : ℝ => g₂ ((1 - t) * x + t * ((x + y) / 2)) *
                g₁ ((1 - t) * y + t * ((x + y) / 2))) :=
              (hg2_cont.comp (((continuous_const.sub continuous_id).mul continuous_const).add
                (continuous_id.mul continuous_const))).mul
              (hg1_cont.comp (((continuous_const.sub continuous_id).mul continuous_const).add
                (continuous_id.mul continuous_const)))
            have h0 : g₂ ((1 - (0 : ℝ)) * x + 0 * ((x + y) / 2)) *
                g₁ ((1 - (0 : ℝ)) * y + 0 * ((x + y) / 2)) = g₂ x * g₁ y := by simp
            simpa [h0] using (hc.continuousAt (x := (0 : ℝ))).tendsto.mono_left nhdsWithin_le_nhds
          have hlim2 : Tendsto (fun t : ℝ => g₂ ((1 - t) * y + t * ((x + y) / 2)) *
              g₁ ((1 - t) * x + t * ((x + y) / 2))) (𝓝[>] 0) (nhds (g₂ y * g₁ x)) := by
            have hc : Continuous (fun t : ℝ => g₂ ((1 - t) * y + t * ((x + y) / 2)) *
                g₁ ((1 - t) * x + t * ((x + y) / 2))) :=
              (hg2_cont.comp (((continuous_const.sub continuous_id).mul continuous_const).add
                (continuous_id.mul continuous_const))).mul
              (hg1_cont.comp (((continuous_const.sub continuous_id).mul continuous_const).add
                (continuous_id.mul continuous_const)))
            have h0 : g₂ ((1 - (0 : ℝ)) * y + 0 * ((x + y) / 2)) *
                g₁ ((1 - (0 : ℝ)) * x + 0 * ((x + y) / 2)) = g₂ y * g₁ x := by simp
            simpa [h0] using (hc.continuousAt (x := (0 : ℝ))).tendsto.mono_left nhdsWithin_le_nhds
          refine le_of_tendsto_of_tendsto hlim1 hlim2 ?_
          filter_upwards [self_mem_nhdsWithin,
            eventually_nhdsWithin_of_eventually_nhds (eventually_lt_nhds (zero_lt_one' ℝ))] with t ht0 ht1
          have ht0' : 0 < t := ht0
          have hx' : 0 < (1 - t) * x + t * ((x + y) / 2) := by nlinarith
          have hy' : (1 - t) * y + t * ((x + y) / 2) < T₁ := by nlinarith
          have hlt' : (1 - t) * x + t * ((x + y) / 2) < (1 - t) * y + t * ((x + y) / 2) := by nlinarith
          have h := hmlr _ _ hx' hlt' hy'
          dsimp only [g₁, g₂]
          have hpos : 0 < Real.exp (-γ * ((1 - t) * x + t * ((x + y) / 2))) *
              Real.exp (-γ * ((1 - t) * y + t * ((x + y) / 2))) :=
            mul_pos (Real.exp_pos _) (Real.exp_pos _)
          have := mul_le_mul_of_nonneg_left h hpos.le
          linarith
    rcases le_total v u with hvu | huv
    · exact mul_nonneg (by linarith) (sub_nonneg.mpr (hcore v u hv.1 hvu hu.2))
    · have h1 := hcore u v hu.1 huv hv.2
      exact mul_nonneg_of_nonpos_of_nonpos (by linarith) (by linarith)
  have hA1_nn : 0 ≤ A1 :=
    intervalIntegral.integral_nonneg hT₁.le fun u hu =>
      intervalIntegral.integral_nonneg hT₁.le fun v hv => hsym_nn u hu v hv
  have hA2_nn : 0 ≤ A2 :=
    intervalIntegral.integral_nonneg hT₁₂ fun u hu =>
      intervalIntegral.integral_nonneg hT₁.le fun v hv =>
        mul_nonneg (mul_nonneg (by linarith [hu.1, hv.2]) (hg2_nn u ⟨by linarith [hu.1], hu.2⟩))
          (hg1_nn v hv)
  -- Strict positivity from either T₁ < T₂ (giving A2 > 0) or strict MLR (giving A1 > 0)
  have hpos_sum : 0 < A1 / 2 + A2 := by
    rcases hstrict with hT_lt | hmlr_strict
    · have hA2_pos : 0 < A2 := by
        let F2 : ℝ → ℝ := fun u => ∫ v in (0 : ℝ)..T₁, (u - v) * g₂ u * g₁ v
        have hF2_cont : Continuous F2 := by
          have hrew : F2 = fun u => u * g₂ u * (∫ v in (0 : ℝ)..T₁, g₁ v) -
              g₂ u * (∫ v in (0 : ℝ)..T₁, v * g₁ v) := by
            ext u
            dsimp only [F2]
            have hexp : (fun v => (u - v) * g₂ u * g₁ v) =
                fun v => (u * g₂ u) * g₁ v - g₂ u * (v * g₁ v) := by ext v; ring
            rw [hexp, intervalIntegral.integral_sub (hI_g1.const_mul _) (hI_vg1.const_mul _),
                intervalIntegral.integral_const_mul, intervalIntegral.integral_const_mul]
          rw [hrew]
          exact ((continuous_id.mul hg2_cont).mul continuous_const).sub (hg2_cont.mul continuous_const)
        refine intervalIntegral.integral_pos hT_lt hF2_cont.continuousOn ?_ ?_
        · intro u hu
          exact intervalIntegral.integral_nonneg hT₁.le fun v hv =>
            mul_nonneg (mul_nonneg (by linarith [hu.1, hv.2]) (hg2_nn u ⟨by linarith [hu.1], hu.2⟩))
              (hg1_nn v hv)
        · refine ⟨(T₁ + T₂) / 2, ⟨by linarith, by linarith⟩, ?_⟩
          have hc_inner : Continuous (fun v => ((T₁ + T₂) / 2 - v) * g₂ ((T₁ + T₂) / 2) * g₁ v) :=
            ((continuous_const.sub continuous_id).mul continuous_const).mul hg1_cont
          refine intervalIntegral.integral_pos hT₁ hc_inner.continuousOn ?_ ?_
          · intro v hv
            exact mul_nonneg (mul_nonneg (by linarith [hv.2])
              (hg2_nn _ ⟨by linarith, by linarith⟩)) (hg1_nn v ⟨hv.1.le, hv.2⟩)
          · refine ⟨T₁ / 2, ⟨by linarith, by linarith⟩, ?_⟩
            have hg2_p : 0 < g₂ ((T₁ + T₂) / 2) := mul_pos (Real.exp_pos _) (hf₂_pos _ (by linarith))
            have hg1_p : 0 < g₁ (T₁ / 2) := mul_pos (Real.exp_pos _) (hf₁_pos _ (by linarith))
            exact mul_pos (mul_pos (by linarith) hg2_p) hg1_p
      linarith
    · have hA1_pos : 0 < A1 := by
        let F1 : ℝ → ℝ := fun u => ∫ v in (0 : ℝ)..T₁, (u - v) * (g₂ u * g₁ v - g₂ v * g₁ u)
        have hF1_cont : Continuous F1 := by
          have hrew : F1 = fun u => u * g₂ u * (∫ v in (0 : ℝ)..T₁, g₁ v) -
              u * g₁ u * (∫ v in (0 : ℝ)..T₁, g₂ v) - g₂ u * (∫ v in (0 : ℝ)..T₁, v * g₁ v) +
              g₁ u * (∫ v in (0 : ℝ)..T₁, v * g₂ v) := by
            ext u
            dsimp only [F1]
            have hexp : (fun v => (u - v) * (g₂ u * g₁ v - g₂ v * g₁ u)) =
                fun v => ((u * g₂ u) * g₁ v - (u * g₁ u) * g₂ v - g₂ u * (v * g₁ v)) + g₁ u * (v * g₂ v) := by
              ext v; ring
            rw [hexp, intervalIntegral.integral_add
                  (((hI_g1.const_mul _).sub (hI_g2_1.const_mul _)).sub (hI_vg1.const_mul _))
                  (hI_ug2_1.const_mul _),
                intervalIntegral.integral_sub
                  ((hI_g1.const_mul _).sub (hI_g2_1.const_mul _)) (hI_vg1.const_mul _),
                intervalIntegral.integral_sub (hI_g1.const_mul _) (hI_g2_1.const_mul _),
                intervalIntegral.integral_const_mul, intervalIntegral.integral_const_mul,
                intervalIntegral.integral_const_mul, intervalIntegral.integral_const_mul]
          rw [hrew]
          exact (((((continuous_id.mul hg2_cont).mul continuous_const).sub
            ((continuous_id.mul hg1_cont).mul continuous_const)).sub
            (hg2_cont.mul continuous_const)).add (hg1_cont.mul continuous_const))
        refine intervalIntegral.integral_pos hT₁ hF1_cont.continuousOn ?_ ?_
        · intro u hu
          exact intervalIntegral.integral_nonneg hT₁.le fun v hv => hsym_nn u ⟨hu.1.le, hu.2⟩ v hv
        · refine ⟨3 * T₁ / 4, ⟨by linarith, by linarith⟩, ?_⟩
          have hc_inner : Continuous (fun v => (3 * T₁ / 4 - v) *
              (g₂ (3 * T₁ / 4) * g₁ v - g₂ v * g₁ (3 * T₁ / 4))) :=
            (continuous_const.sub continuous_id).mul
              ((continuous_const.mul hg1_cont).sub (hg2_cont.mul continuous_const))
          refine intervalIntegral.integral_pos hT₁ hc_inner.continuousOn ?_ ?_
          · intro v hv
            exact hsym_nn (3 * T₁ / 4) ⟨by linarith, by linarith⟩ v ⟨hv.1.le, hv.2⟩
          · refine ⟨T₁ / 4, ⟨by linarith, by linarith⟩, ?_⟩
            have hst := hmlr_strict (T₁ / 4) (3 * T₁ / 4) (by linarith) (by linarith) (by linarith)
            have hpos_e : 0 < Real.exp (-γ * (T₁ / 4)) * Real.exp (-γ * (3 * T₁ / 4)) :=
              mul_pos (Real.exp_pos _) (Real.exp_pos _)
            have hdiff : 0 < g₂ (3 * T₁ / 4) * g₁ (T₁ / 4) - g₂ (T₁ / 4) * g₁ (3 * T₁ / 4) := by
              dsimp only [g₁, g₂]
              have := mul_lt_mul_of_pos_left hst hpos_e
              linarith
            exact mul_pos (by linarith) hdiff
      linarith
  linarith

/-- Lemma 3 (Law A — Age-Ordering Monotonicity, general `C¹` log-concave version):
For any positive `C¹` log-concave `f` and `0 < T₁ < T₂`:
`meanRes f T₁ γ < meanRes f T₂ γ` and `γ ↦ Z f T₂ γ / Z f T₁ γ` is strictly decreasing on `ℝ`. -/
theorem lawA_general {f f' : ℝ → ℝ} (hf : Continuous f)
    (hderiv : ∀ t, HasDerivAt f (f' t) t)
    (hf_pos : ∀ t, 0 < t → 0 < f t) (hf_nn : ∀ t, 0 ≤ t → 0 ≤ f t)
    (hanti : AntitoneOn (fun t => f' t / f t) (Ioi 0))
    {T₁ T₂ : ℝ} (hT₁ : 0 < T₁) (hT₁₂ : T₁ < T₂) :
    (∀ γ, meanRes f T₁ γ < meanRes f T₂ γ) ∧
    StrictAnti (fun γ => Z f T₂ γ / Z f T₁ γ) := by
  have hmean : ∀ γ, meanRes f T₁ γ < meanRes f T₂ γ := fun γ => by
    refine meanRes_lt_of_mlr hf hf hf_pos hf_nn hf_pos hf_nn hT₁ hT₁₂.le ?_ (Or.inl hT₁₂) γ
    intro u v hu huv hv
    have hpf := logConcave_pf2 hderiv hf_pos hanti (a := T₁ - v) (b := T₁ - u) (δ := T₂ - T₁)
      (by linarith) (by linarith) (by linarith)
    have h1 : T₁ - v + (T₂ - T₁) = T₂ - v := by ring
    have h2 : T₁ - u + (T₂ - T₁) = T₂ - u := by ring
    rw [h1, h2] at hpf
    linarith
  refine ⟨hmean, ?_⟩
  refine strictAnti_of_deriv_neg ?_
  intro γ
  have hd := hasDerivAt_Z_ratio hf hf hf_pos hf_nn hf_pos hf_nn hT₁ (lt_trans hT₁ hT₁₂) γ
  rw [hd.deriv]
  have hZratio_pos : 0 < Z f T₂ γ / Z f T₁ γ :=
    div_pos (Z_pos hf hf_pos hf_nn (lt_trans hT₁ hT₁₂) γ) (Z_pos hf hf_pos hf_nn hT₁ γ)
  exact mul_neg_of_pos_of_neg hZratio_pos (sub_neg.mpr (hmean γ))

/-- Lemma 3 (Law A for `q_{k0, k}`): For every `k ≥ k0` and `0 < T₁ < T₂`,
`γ ↦ Z (q m k0 k) T₂ γ / Z (q m k0 k) T₁ γ` is strictly decreasing on all of `ℝ`. -/
theorem lawA_q (m : Model) {k0 k : ℕ} (hk : k0 ≤ k) {T₁ T₂ : ℝ} (hT₁ : 0 < T₁) (hT₁₂ : T₁ < T₂) :
    (∀ γ, meanRes (q m k0 k) T₁ γ < meanRes (q m k0 k) T₂ γ) ∧
    StrictAnti (fun γ => Z (q m k0 k) T₂ γ / Z (q m k0 k) T₁ γ) :=
  lawA_general (q_continuous m k0 k) (hasDerivAt_q m k0 k)
    (fun _ ht => q_pos m hk ht) (fun _ ht => q_nonneg m k0 k ht)
    (q_logDeriv_antitone m hk) hT₁ hT₁₂

/-- Lemma 3 (Law B — Allele-Ordering Monotonicity): For every `k0 < k1 ≤ k` and `0 < T₁ ≤ T₂`,
`meanRes (q m k0 k) T₁ γ < meanRes (q m k1 k) T₂ γ` and
`γ ↦ Z (q m k0 k) T₁ γ / Z (q m k1 k) T₂ γ` is strictly increasing on all of `ℝ`. -/
theorem lawB_q (m : Model) {k0 k1 k : ℕ} (h01 : k0 < k1) (h1k : k1 ≤ k)
    {T₁ T₂ : ℝ} (hT₁ : 0 < T₁) (hT₁₂ : T₁ ≤ T₂) :
    (∀ γ, meanRes (q m k0 k) T₁ γ < meanRes (q m k1 k) T₂ γ) ∧
    StrictMono (fun γ => Z (q m k0 k) T₁ γ / Z (q m k1 k) T₂ γ) := by
  have h0k : k0 ≤ k := le_trans h01.le h1k
  have hT₂ : 0 < T₂ := lt_of_lt_of_le hT₁ hT₁₂
  have hmlr_strict : ∀ u v, 0 < u → u < v → v < T₁ →
      q m k1 k (T₂ - u) * q m k0 k (T₁ - v) < q m k1 k (T₂ - v) * q m k0 k (T₁ - u) := by
    intro u v hu huv hv
    -- Step 1: allele ordering at (T₁ - v) < (T₁ - u)
    have h1 := q_allele_ratio_strictMono m h01 h1k (show 0 < T₁ - v by linarith)
      (show 0 < T₁ - u by linarith) (by linarith)
    have hp1 : q m k0 k (T₁ - v) * q m k1 k (T₁ - u) < q m k0 k (T₁ - u) * q m k1 k (T₁ - v) :=
      (div_lt_div_iff₀ (q_pos m h1k (by linarith)) (q_pos m h1k (by linarith))).mp h1
    -- Step 2: log-concavity of q_{k1, k} from T₁ - v ≤ T₁ - u with shift δ = T₂ - T₁ ≥ 0
    have h2 := q_pf2 m h1k (a := T₁ - v) (b := T₁ - u) (δ := T₂ - T₁)
      (by linarith) (by linarith) (by linarith)
    have he1 : T₁ - v + (T₂ - T₁) = T₂ - v := by ring
    have he2 : T₁ - u + (T₂ - T₁) = T₂ - u := by ring
    rw [he1, he2] at h2
    -- Combine: q1(T₂-u) q0(T₁-v) q1(T₁-u) ≤ q1(T₂-v) q1(T₁-u) q0(T₁-v)... wait:
    -- q1(T₂-u)/q1(T₁-u) ≤ q1(T₂-v)/q1(T₁-v) and q1(T₁-u)/q0(T₁-u) < q1(T₁-v)/q0(T₁-v)
    have hpos_a := q_pos m h1k (show 0 < T₁ - u by linarith)
    have hpos_b := q_pos m h1k (show 0 < T₁ - v by linarith)
    have hpos_c := q_pos m h0k (show 0 < T₁ - u by linarith)
    have hpos_d := q_pos m h0k (show 0 < T₁ - v by linarith)
    have hcomb1 : q m k1 k (T₂ - u) / q m k1 k (T₁ - u) ≤ q m k1 k (T₂ - v) / q m k1 k (T₁ - v) :=
      (div_le_div_iff₀ hpos_a hpos_b).mpr (by linarith)
    have hcomb2 : q m k1 k (T₁ - u) / q m k0 k (T₁ - u) < q m k1 k (T₁ - v) / q m k0 k (T₁ - v) :=
      (div_lt_div_iff₀ hpos_c hpos_d).mpr (by linarith)
    have hmul : q m k1 k (T₂ - u) / q m k1 k (T₁ - u) * (q m k1 k (T₁ - u) / q m k0 k (T₁ - u)) <
        q m k1 k (T₂ - v) / q m k1 k (T₁ - v) * (q m k1 k (T₁ - v) / q m k0 k (T₁ - v)) :=
      calc q m k1 k (T₂ - u) / q m k1 k (T₁ - u) * (q m k1 k (T₁ - u) / q m k0 k (T₁ - u))
          < q m k1 k (T₂ - u) / q m k1 k (T₁ - u) * (q m k1 k (T₁ - v) / q m k0 k (T₁ - v)) :=
            mul_lt_mul_of_pos_left hcomb2 (div_pos (q_pos m h1k (by linarith)) hpos_a)
        _ ≤ q m k1 k (T₂ - v) / q m k1 k (T₁ - v) * (q m k1 k (T₁ - v) / q m k0 k (T₁ - v)) :=
            mul_le_mul_of_nonneg_right hcomb1 (div_pos hpos_b hpos_d).le
    have hlhs : q m k1 k (T₂ - u) / q m k1 k (T₁ - u) * (q m k1 k (T₁ - u) / q m k0 k (T₁ - u)) =
        q m k1 k (T₂ - u) / q m k0 k (T₁ - u) :=
      div_mul_div_cancel₀ hpos_a.ne'
    have hrhs : q m k1 k (T₂ - v) / q m k1 k (T₁ - v) * (q m k1 k (T₁ - v) / q m k0 k (T₁ - v)) =
        q m k1 k (T₂ - v) / q m k0 k (T₁ - v) :=
      div_mul_div_cancel₀ hpos_b.ne'
    rw [hlhs, hrhs] at hmul
    exact (div_lt_div_iff₀ hpos_c hpos_d).mp hmul
  have hmean : ∀ γ, meanRes (q m k0 k) T₁ γ < meanRes (q m k1 k) T₂ γ := fun γ =>
    meanRes_lt_of_mlr (q_continuous m k0 k) (q_continuous m k1 k)
      (fun _ ht => q_pos m h0k ht) (fun _ ht => q_nonneg m k0 k ht)
      (fun _ ht => q_pos m h1k ht) (fun _ ht => q_nonneg m k1 k ht)
      hT₁ hT₁₂ (fun u v hu huv hv => (hmlr_strict u v hu huv hv).le) (Or.inr hmlr_strict) γ
  refine ⟨hmean, ?_⟩
  refine strictMono_of_deriv_pos ?_
  intro γ
  have hd := hasDerivAt_Z_ratio (q_continuous m k1 k) (q_continuous m k0 k)
    (fun _ ht => q_pos m h1k ht) (fun _ ht => q_nonneg m k1 k ht)
    (fun _ ht => q_pos m h0k ht) (fun _ ht => q_nonneg m k0 k ht) hT₂ hT₁ γ
  rw [hd.deriv]
  have hZratio_pos : 0 < Z (q m k0 k) T₁ γ / Z (q m k1 k) T₂ γ :=
    div_pos (Z_pos (q_continuous m k0 k) (fun _ ht => q_pos m h0k ht) (fun _ ht => q_nonneg m k0 k ht) hT₁ γ)
      (Z_pos (q_continuous m k1 k) (fun _ ht => q_pos m h1k ht) (fun _ ht => q_nonneg m k1 k ht) hT₂ γ)
  exact mul_pos hZratio_pos (sub_pos.mpr (hmean γ))

/-- Lemma 4 (Self-contained Karlin–Proschan MLR Convolution Preservation):
If `f/g` is strictly increasing on `(0, ∞)` and `h` is positive and PF2 (log-concave) on `(0, ∞)`,
then `(f ⋆ h) / (g ⋆ h)` is strictly increasing on `(0, ∞)`. -/
theorem karlin_proschan_conv {f g h : ℝ → ℝ}
    (hf : Continuous f) (hg : Continuous g) (hh : Continuous h)
    (hg_pos : ∀ t, 0 < t → 0 < g t) (hg_nn : ∀ t, 0 ≤ t → 0 ≤ g t)
    (hh_pos : ∀ t, 0 < t → 0 < h t) (hh_nn : ∀ t, 0 ≤ t → 0 ≤ h t)
    (hmlr : StrictMonoOn (fun t => f t / g t) (Ioi 0))
    (hpf2 : ∀ a b δ, 0 < a → a ≤ b → 0 ≤ δ → h a * h (b + δ) ≤ h (a + δ) * h b) :
    StrictMonoOn (fun t => conv f h t / conv g h t) (Ioi 0) := by
  intro t₁ ht₁ t₂ ht₂ hlt
  have ht₁0 : 0 < t₁ := ht₁
  have ht₂0 : 0 < t₂ := ht₂
  have hgh1 : 0 < conv g h t₁ := conv_pos hg hh hg_pos hh_pos hg_nn hh_nn ht₁0
  have hgh2 : 0 < conv g h t₂ := conv_pos hg hh hg_pos hh_pos hg_nn hh_nn ht₂0
  rw [div_lt_div_iff₀ hgh1 hgh2]
  let h1 : ℝ → ℝ := fun u => h (t₁ - u)
  let h2 : ℝ → ℝ := fun u => h (t₂ - u)
  have hh1_c : Continuous h1 := hh.comp (continuous_const.sub continuous_id)
  have hh2_c : Continuous h2 := hh.comp (continuous_const.sub continuous_id)
  have hIf1 : IntervalIntegrable (fun u => f u * h1 u) volume 0 t₁ := (hf.mul hh1_c).intervalIntegrable 0 t₁
  have hIf2_1 : IntervalIntegrable (fun u => f u * h2 u) volume 0 t₁ := (hf.mul hh2_c).intervalIntegrable 0 t₁
  have hIf2_2 : IntervalIntegrable (fun u => f u * h2 u) volume t₁ t₂ := (hf.mul hh2_c).intervalIntegrable t₁ t₂
  have hIg1 : IntervalIntegrable (fun u => g u * h1 u) volume 0 t₁ := (hg.mul hh1_c).intervalIntegrable 0 t₁
  have hIg2_1 : IntervalIntegrable (fun u => g u * h2 u) volume 0 t₁ := (hg.mul hh2_c).intervalIntegrable 0 t₁
  have hIg2_2 : IntervalIntegrable (fun u => g u * h2 u) volume t₁ t₂ := (hg.mul hh2_c).intervalIntegrable t₁ t₂
  -- Decompose (f⋆h)(t₂)(g⋆h)(t₁) - (f⋆h)(t₁)(g⋆h)(t₂) = A1/2 + A2
  let A1 : ℝ := ∫ u in (0 : ℝ)..t₁, ∫ v in (0 : ℝ)..t₁,
    (f u * g v - f v * g u) * (h2 u * h1 v - h1 u * h2 v)
  let A2 : ℝ := ∫ u in t₁..t₂, ∫ v in (0 : ℝ)..t₁,
    (f u * g v - f v * g u) * h2 u * h1 v
  have hA1_eq : A1 = 2 * ((∫ u in (0 : ℝ)..t₁, f u * h2 u) * (∫ v in (0 : ℝ)..t₁, g v * h1 v) -
      (∫ u in (0 : ℝ)..t₁, f u * h1 u) * (∫ v in (0 : ℝ)..t₁, g v * h2 v)) := by
    let If1 := ∫ v in (0 : ℝ)..t₁, f v * h1 v
    let If2 := ∫ v in (0 : ℝ)..t₁, f v * h2 v
    let Ig1 := ∫ v in (0 : ℝ)..t₁, g v * h1 v
    let Ig2 := ∫ v in (0 : ℝ)..t₁, g v * h2 v
    have hinner : ∀ u, (∫ v in (0 : ℝ)..t₁, (f u * g v - f v * g u) * (h2 u * h1 v - h1 u * h2 v)) =
        f u * h2 u * Ig1 - f u * h1 u * Ig2 - g u * h2 u * If1 + g u * h1 u * If2 := fun u => by
      have hexp : (fun v => (f u * g v - f v * g u) * (h2 u * h1 v - h1 u * h2 v)) =
          fun v => ((f u * h2 u) * (g v * h1 v) - (f u * h1 u) * (g v * h2 v) -
            (g u * h2 u) * (f v * h1 v)) + (g u * h1 u) * (f v * h2 v) := by ext v; ring
      rw [hexp,
          intervalIntegral.integral_add
            (((hIg1.const_mul _).sub (hIg2_1.const_mul _)).sub (hIf1.const_mul _))
            (hIf2_1.const_mul _),
          intervalIntegral.integral_sub ((hIg1.const_mul _).sub (hIg2_1.const_mul _)) (hIf1.const_mul _),
          intervalIntegral.integral_sub (hIg1.const_mul _) (hIg2_1.const_mul _),
          intervalIntegral.integral_const_mul, intervalIntegral.integral_const_mul,
          intervalIntegral.integral_const_mul, intervalIntegral.integral_const_mul]
    dsimp only [A1]
    simp_rw [hinner]
    rw [intervalIntegral.integral_add
          (((hIf2_1.mul_const _).sub (hIf1.mul_const _)).sub (hIg2_1.mul_const _))
          (hIg1.mul_const _),
        intervalIntegral.integral_sub ((hIf2_1.mul_const _).sub (hIf1.mul_const _)) (hIg2_1.mul_const _),
        intervalIntegral.integral_sub (hIf2_1.mul_const _) (hIf1.mul_const _),
        intervalIntegral.integral_mul_const, intervalIntegral.integral_mul_const,
        intervalIntegral.integral_mul_const, intervalIntegral.integral_mul_const]
    dsimp only [If1, If2, Ig1, Ig2]; ring
  have hA2_eq : A2 = (∫ u in t₁..t₂, f u * h2 u) * (∫ v in (0 : ℝ)..t₁, g v * h1 v) -
      (∫ u in t₁..t₂, g u * h2 u) * (∫ v in (0 : ℝ)..t₁, f v * h1 v) := by
    let If1 := ∫ v in (0 : ℝ)..t₁, f v * h1 v
    let Ig1 := ∫ v in (0 : ℝ)..t₁, g v * h1 v
    have hinner : ∀ u, (∫ v in (0 : ℝ)..t₁, (f u * g v - f v * g u) * h2 u * h1 v) =
        f u * h2 u * Ig1 - g u * h2 u * If1 := fun u => by
      have hexp : (fun v => (f u * g v - f v * g u) * h2 u * h1 v) =
          fun v => (f u * h2 u) * (g v * h1 v) - (g u * h2 u) * (f v * h1 v) := by ext v; ring
      rw [hexp, intervalIntegral.integral_sub (hIg1.const_mul _) (hIf1.const_mul _),
          intervalIntegral.integral_const_mul, intervalIntegral.integral_const_mul]
    dsimp only [A2]
    simp_rw [hinner]
    rw [intervalIntegral.integral_sub (hIf2_2.mul_const Ig1) (hIg2_2.mul_const If1),
        intervalIntegral.integral_mul_const, intervalIntegral.integral_mul_const]
  have hsplit_fh : conv f h t₂ = (∫ u in (0 : ℝ)..t₁, f u * h2 u) + ∫ u in t₁..t₂, f u * h2 u :=
    (intervalIntegral.integral_add_adjacent_intervals hIf2_1 hIf2_2).symm
  have hsplit_gh : conv g h t₂ = (∫ u in (0 : ℝ)..t₁, g u * h2 u) + ∫ u in t₁..t₂, g u * h2 u :=
    (intervalIntegral.integral_add_adjacent_intervals hIg2_1 hIg2_2).symm
  have hmaster : conv f h t₂ * conv g h t₁ - conv f h t₁ * conv g h t₂ = A1 / 2 + A2 := by
    have hfh1 : conv f h t₁ = ∫ u in (0 : ℝ)..t₁, f u * h1 u := rfl
    have hgh1' : conv g h t₁ = ∫ u in (0 : ℝ)..t₁, g u * h1 u := rfl
    rw [hsplit_fh, hsplit_gh, hfh1, hgh1', hA1_eq, hA2_eq]; ring
  -- Helper: f(u)g(v) ≥ f(v)g(u) for 0 ≤ v ≤ u (by continuity at v = 0)
  have hfg_le : ∀ v u, 0 ≤ v → v ≤ u → f v * g u ≤ f u * g v := by
    intro v u hv hvu
    rcases eq_or_lt_of_le hvu with rfl | hvu_lt
    · exact le_rfl
    · rcases eq_or_lt_of_le hv with rfl | hv_pos
      · have hlim1 : Tendsto (fun x => f x * g u) (𝓝[>] 0) (nhds (f 0 * g u)) :=
          ((hf.mul continuous_const).continuousAt.tendsto).mono_left nhdsWithin_le_nhds
        have hlim2 : Tendsto (fun x => f u * g x) (𝓝[>] 0) (nhds (f u * g 0)) :=
          ((continuous_const.mul hg).continuousAt.tendsto).mono_left nhdsWithin_le_nhds
        refine le_of_tendsto_of_tendsto hlim1 hlim2 ?_
        filter_upwards [self_mem_nhdsWithin,
          eventually_nhdsWithin_of_eventually_nhds (eventually_lt_nhds hvu_lt)] with x hx0 hxu
        exact ((div_lt_div_iff₀ (hg_pos x hx0) (hg_pos u hvu_lt)).mp (hmlr hx0 hvu_lt hxu)).le
      · exact ((div_lt_div_iff₀ (hg_pos v hv_pos) (hg_pos u (lt_trans hv_pos hvu_lt))).mp
          (hmlr hv_pos (lt_trans hv_pos hvu_lt) hvu_lt)).le
  -- Helper: h2(u)h1(v) ≥ h1(u)h2(v) for 0 ≤ v ≤ u ≤ t₁
  have hh_le_clean : ∀ v u, 0 ≤ v → v ≤ u → u ≤ t₁ → h1 u * h2 v ≤ h2 u * h1 v := by
    intro v u hv hvu hu
    rcases eq_or_lt_of_le hvu with rfl | hvu_lt
    · linarith
    · rcases eq_or_lt_of_le hu with heq | hu_lt
      · rw [heq]
        have hlim1 : Tendsto (fun x => h1 x * h2 v) (𝓝[<] t₁) (nhds (h1 t₁ * h2 v)) :=
          ((hh1_c.mul continuous_const).continuousAt.tendsto).mono_left nhdsWithin_le_nhds
        have hlim2 : Tendsto (fun x => h2 x * h1 v) (𝓝[<] t₁) (nhds (h2 t₁ * h1 v)) :=
          ((hh2_c.mul continuous_const).continuousAt.tendsto).mono_left nhdsWithin_le_nhds
        refine le_of_tendsto_of_tendsto hlim1 hlim2 ?_
        filter_upwards [self_mem_nhdsWithin,
          eventually_nhdsWithin_of_eventually_nhds (eventually_gt_nhds (by linarith : v < t₁))] with x hx_lt hvx
        have hx_lt' : x < t₁ := hx_lt
        have hpf := hpf2 (t₁ - x) (t₁ - v) (t₂ - t₁) (by linarith) (by linarith) (by linarith)
        have e1 : t₁ - x + (t₂ - t₁) = t₂ - x := by ring
        have e2 : t₁ - v + (t₂ - t₁) = t₂ - v := by ring
        dsimp only [h1, h2]
        rw [e1, e2] at hpf
        linarith
      · have hpf := hpf2 (t₁ - u) (t₁ - v) (t₂ - t₁) (by linarith) (by linarith) (by linarith)
        have e1 : t₁ - u + (t₂ - t₁) = t₂ - u := by ring
        have e2 : t₁ - v + (t₂ - t₁) = t₂ - v := by ring
        dsimp only [h1, h2]
        rw [e1, e2] at hpf
        linarith
  have hA1_nn : 0 ≤ A1 :=
    intervalIntegral.integral_nonneg ht₁0.le fun u hu =>
      intervalIntegral.integral_nonneg ht₁0.le fun v hv => by
        rcases le_total v u with hvu | huv
        · exact mul_nonneg (sub_nonneg.mpr (hfg_le v u hv.1 hvu))
            (sub_nonneg.mpr (hh_le_clean v u hv.1 hvu hu.2))
        · exact mul_nonneg_of_nonpos_of_nonpos
            (sub_nonpos.mpr (hfg_le u v hu.1 huv))
            (by linarith [hh_le_clean u v hu.1 huv hv.2])
  have hA2_pos : 0 < A2 := by
    let F2 : ℝ → ℝ := fun u => ∫ v in (0 : ℝ)..t₁, (f u * g v - f v * g u) * h2 u * h1 v
    have hF2_cont : Continuous F2 := by
      have hrew : F2 = fun u => f u * h2 u * (∫ v in (0 : ℝ)..t₁, g v * h1 v) -
          g u * h2 u * (∫ v in (0 : ℝ)..t₁, f v * h1 v) := by
        ext u; dsimp only [F2]
        have hexp : (fun v => (f u * g v - f v * g u) * h2 u * h1 v) =
            fun v => (f u * h2 u) * (g v * h1 v) - (g u * h2 u) * (f v * h1 v) := by ext v; ring
        rw [hexp, intervalIntegral.integral_sub (hIg1.const_mul _) (hIf1.const_mul _),
            intervalIntegral.integral_const_mul, intervalIntegral.integral_const_mul]
      rw [hrew]
      exact ((hf.mul hh2_c).mul continuous_const).sub ((hg.mul hh2_c).mul continuous_const)
    refine intervalIntegral.integral_pos hlt hF2_cont.continuousOn ?_ ?_
    · intro u hu
      exact intervalIntegral.integral_nonneg ht₁0.le fun v hv =>
        mul_nonneg (mul_nonneg (sub_nonneg.mpr (hfg_le v u hv.1 (by linarith [hu.1, hv.2])))
          (hh_nn _ (by linarith [hu.2]))) (hh_nn _ (by linarith [hv.2]))
    · refine ⟨(t₁ + t₂) / 2, ⟨by linarith, by linarith⟩, ?_⟩
      have hc_in : Continuous (fun v => (f ((t₁ + t₂) / 2) * g v - f v * g ((t₁ + t₂) / 2)) *
          h2 ((t₁ + t₂) / 2) * h1 v) :=
        (((continuous_const.mul hg).sub (hf.mul continuous_const)).mul continuous_const).mul hh1_c
      refine intervalIntegral.integral_pos ht₁0 hc_in.continuousOn ?_ ?_
      · intro v hv
        exact mul_nonneg (mul_nonneg (sub_nonneg.mpr (hfg_le v _ hv.1.le (by linarith [hv.2])))
          (hh_nn _ (by linarith))) (hh_nn _ (by linarith [hv.2]))
      · refine ⟨t₁ / 2, ⟨by linarith, by linarith⟩, ?_⟩
        have hst := hmlr (show 0 < t₁ / 2 by linarith) (show 0 < (t₁ + t₂) / 2 by linarith) (by linarith)
        have hfg_p : 0 < f ((t₁ + t₂) / 2) * g (t₁ / 2) - f (t₁ / 2) * g ((t₁ + t₂) / 2) := by
          have := (div_lt_div_iff₀ (hg_pos _ (by linarith)) (hg_pos _ (by linarith))).mp hst
          linarith
        exact mul_pos (mul_pos hfg_p (hh_pos _ (by linarith))) (hh_pos _ (by linarith))
  linarith

/-- Step factor `y_c(t) = (1 - exp (-c * t)) / c` (continuously extended to `t` at `c = 0`). -/
noncomputable def affineStep (c t : ℝ) : ℝ :=
  if c = 0 then t else (1 - Real.exp (-c * t)) / c

lemma affineStep_zero (c : ℝ) : affineStep c 0 = 0 := by
  unfold affineStep; split_ifs <;> simp

lemma hasDerivAt_affineStep (c t : ℝ) :
    HasDerivAt (affineStep c) (1 - c * affineStep c t) t := by
  unfold affineStep
  split_ifs with hc
  · subst hc
    have h : HasDerivAt (fun x : ℝ => x) 1 t := hasDerivAt_id t
    simpa using h
  · have h1 : HasDerivAt (fun x : ℝ => -c * x) (-c) t := by
      simpa using (hasDerivAt_id t).const_mul (-c)
    have h2 : HasDerivAt (fun x : ℝ => (1 - Real.exp (-c * x)) / c)
        ((0 - Real.exp (-c * t) * (-c)) / c) t :=
      ((hasDerivAt_const t (1 : ℝ)).sub h1.exp).div_const c
    refine h2.congr_deriv ?_
    field_simp [hc]
    ring

lemma affineStep_pos {c t : ℝ} (ht : 0 < t) : 0 < affineStep c t := by
  unfold affineStep
  split_ifs with hc
  · exact ht
  · rcases lt_or_gt_of_ne hc with hneg | hpos
    · have hlt : 1 < Real.exp (-c * t) := Real.one_lt_exp_iff.mpr (by nlinarith)
      exact div_pos_of_neg_of_neg (by linarith) hneg
    · have hlt : Real.exp (-c * t) < 1 := Real.exp_lt_one_iff.mpr (by nlinarith)
      exact div_pos (by linarith) hpos

/-- Lemma 6 (Exact Closed-Form Affine-Exit-Rate Identity):
Whenever `γ_k = γ₀ + c (k - k₀)` for all `k ≥ k₀`, for every `k₀ ≤ a ≤ k` and `t : ℝ`,
`q_{a, k}(t) = exp (-(γ₀ + c(a - k₀)) t) * (∏_{j=a}^{k-1} λ_j) * affineStep(c, t)^(k - a) / (k - a)!`. -/
theorem q_affine_gamma (m : Model) {k0 : ℕ} {γ0 c : ℝ}
    (hgam : ∀ j, k0 ≤ j → m.gamma j = γ0 + c * ((j - k0 : ℕ) : ℝ))
    {a k : ℕ} (ha : k0 ≤ a) (hak : a ≤ k) (t : ℝ) :
    q m a k t = Real.exp (-(γ0 + c * ((a - k0 : ℕ) : ℝ)) * t) *
      (∏ j ∈ Finset.Ico a k, m.lam j) * (affineStep c t) ^ (k - a) / ((k - a).factorial : ℝ) := by
  obtain ⟨n, rfl⟩ : ∃ n, k = a + n := ⟨k - a, by omega⟩
  clear hak
  induction n generalizing t with
  | zero =>
    simp only [add_zero, Nat.sub_self, Finset.Ico_self, Finset.prod_empty, pow_zero,
      Nat.factorial_zero, Nat.cast_one, mul_one, div_one]
    rw [q_self, hgam a ha]
    rfl
  | succ n ih =>
    have hidx : a + (n + 1) = (a + n) + 1 := by omega
    rw [hidx]
    let u : ℝ → ℝ := fun x =>
      Real.exp (-(γ0 + c * ((a - k0 : ℕ) : ℝ)) * x) *
      (∏ j ∈ Finset.Ico a (a + n + 1), m.lam j) *
      (affineStep c x) ^ (n + 1) / ((n + 1).factorial : ℝ)
    have hsub : a + n + 1 - a = n + 1 := by omega
    rw [hsub]
    change q m a (a + n + 1) t = u t
    refine ode_unique (h₁ := q m a (a + n + 1)) (h₂ := u)
      (u := fun x => m.lam (a + n) * q m a (a + n) x) (γ := m.gamma (a + n + 1)) ?_ ?_ ?_ t
    · intro x; exact hasDerivAt_q_succ m (by omega) x
    · intro x
      have hExp : HasDerivAt (fun y => Real.exp (-(γ0 + c * ((a - k0 : ℕ) : ℝ)) * y))
          (-(γ0 + c * ((a - k0 : ℕ) : ℝ)) * Real.exp (-(γ0 + c * ((a - k0 : ℕ) : ℝ)) * x)) x :=
        hasDerivAt_expKernel (γ0 + c * ((a - k0 : ℕ) : ℝ)) x
      have hPow : HasDerivAt (fun y => (affineStep c y) ^ (n + 1))
          (((n + 1 : ℕ) : ℝ) * (affineStep c x) ^ n * (1 - c * affineStep c x)) x :=
        (hasDerivAt_affineStep c x).pow (n + 1)
      have hu_d' : HasDerivAt u
          (((-(γ0 + c * ((a - k0 : ℕ) : ℝ)) * Real.exp (-(γ0 + c * ((a - k0 : ℕ) : ℝ)) * x) *
              (∏ j ∈ Finset.Ico a (a + n + 1), m.lam j)) * (affineStep c x) ^ (n + 1) +
            (Real.exp (-(γ0 + c * ((a - k0 : ℕ) : ℝ)) * x) *
              (∏ j ∈ Finset.Ico a (a + n + 1), m.lam j)) *
              (((n + 1 : ℕ) : ℝ) * (affineStep c x) ^ n * (1 - c * affineStep c x))) /
            ((n + 1).factorial : ℝ)) x :=
        ((hExp.mul_const _).mul hPow).div_const _
      refine hu_d'.congr_deriv ?_
      rw [ih x]
      have hsubn : a + n - a = n := by omega
      rw [hsubn]
      have hprod : ∏ j ∈ Finset.Ico a (a + n + 1), m.lam j =
          (∏ j ∈ Finset.Ico a (a + n), m.lam j) * m.lam (a + n) := by
        rw [Finset.prod_Ico_succ_top (by omega)]
      have hgam_n : m.gamma (a + n + 1) = γ0 + c * ((a - k0 : ℕ) : ℝ) + c * ((n + 1 : ℕ) : ℝ) := by
        rw [hgam (a + n + 1) (by omega)]
        have hcast : ((a + n + 1 - k0 : ℕ) : ℝ) = ((a - k0 : ℕ) : ℝ) + ((n + 1 : ℕ) : ℝ) := by
          norm_cast; omega
        rw [hcast]; ring
      have hfac : ((n + 1).factorial : ℝ) = ((n + 1 : ℕ) : ℝ) * (n.factorial : ℝ) := by
        rw [Nat.factorial_succ]; push_cast; ring
      have hfac_ne : (n.factorial : ℝ) ≠ 0 := Nat.cast_ne_zero.mpr (Nat.factorial_ne_zero n)
      have hn1_ne : ((n + 1 : ℕ) : ℝ) ≠ 0 := Nat.cast_ne_zero.mpr (Nat.succ_ne_zero n)
      dsimp only [u]
      rw [hprod, hgam_n, hfac]
      field_simp [hfac_ne, hn1_ne]
      ring
    · rw [q_zero_ne m (by omega)]
      simp [u, affineStep_zero]

/-! ## Section 3: Theorem 1 — Single-Snapshot Dichotomy -/

lemma M_pos {f : ℝ → ℝ} (hf : Continuous f) (hf_pos : ∀ s, 0 < s → 0 < f s)
    (hf_nn : ∀ s, 0 ≤ s → 0 ≤ f s) {T : ℝ} (hT : 0 < T) (γ : ℝ) : 0 < M f T γ := by
  unfold M
  have hc : Continuous (fun u => u * Real.exp (-γ * u) * f (T - u)) :=
    (continuous_id.mul (Real.continuous_exp.comp (continuous_const.mul continuous_id))).mul
      (hf.comp (continuous_const.sub continuous_id))
  refine intervalIntegral.integral_pos hT hc.continuousOn ?_ ?_
  · intro u hu
    exact mul_nonneg (mul_nonneg hu.1.le (Real.exp_pos _).le) (hf_nn _ (by linarith [hu.2]))
  · refine ⟨T / 2, ⟨by linarith, by linarith⟩, ?_⟩
    exact mul_pos (mul_pos (by linarith) (Real.exp_pos _)) (hf_pos _ (by linarith))

lemma Z_strictAnti {f : ℝ → ℝ} (hf : Continuous f) (hf_pos : ∀ s, 0 < s → 0 < f s)
    (hf_nn : ∀ s, 0 ≤ s → 0 ≤ f s) {T : ℝ} (hT : 0 < T) : StrictAnti (Z f T) := by
  refine strictAnti_of_deriv_neg fun γ => ?_
  rw [(hasDerivAt_Z hf hT.le γ).deriv]
  exact neg_lt_zero.mpr (M_pos hf hf_pos hf_nn hT γ)

lemma Z_continuous {f : ℝ → ℝ} (hf : Continuous f) {T : ℝ} (hT : 0 ≤ T) : Continuous (Z f T) :=
  continuous_iff_continuousAt.mpr fun γ => (hasDerivAt_Z hf hT γ).continuousAt

lemma Z_tendsto_zero_atTop {f : ℝ → ℝ} (hf : Continuous f)
    (hf_nn : ∀ s, 0 ≤ s → 0 ≤ f s) {T : ℝ} (hT : 0 < T) :
    Tendsto (Z f T) atTop (nhds 0) := by
  have hfc : Continuous (fun u => f (T - u)) := hf.comp (continuous_const.sub continuous_id)
  obtain ⟨B, hB⟩ := isCompact_Icc.exists_bound_of_continuousOn (s := Set.Icc 0 T) hfc.continuousOn
  let C : ℝ := max B 0
  have hC_nn : 0 ≤ C := le_max_right _ _
  have hbound : ∀ᶠ γ : ℝ in atTop, 0 ≤ Z f T γ ∧ Z f T γ ≤ C / γ := by
    filter_upwards [eventually_gt_atTop (0 : ℝ)] with γ hγ
    refine ⟨?_, ?_⟩
    · unfold Z
      exact intervalIntegral.integral_nonneg hT.le fun u hu =>
        mul_nonneg (Real.exp_pos _).le (hf_nn _ (by linarith [hu.2]))
    · have h1 : Z f T γ ≤ ∫ u in (0 : ℝ)..T, Real.exp (-γ * u) * C := by
        unfold Z
        refine intervalIntegral.integral_mono_on hT.le
          (((Real.continuous_exp.comp (continuous_const.mul continuous_id)).mul hfc).intervalIntegrable 0 T)
          (((Real.continuous_exp.comp (continuous_const.mul continuous_id)).mul continuous_const).intervalIntegrable 0 T)
          fun u hu => ?_
        refine mul_le_mul_of_nonneg_left ?_ (Real.exp_pos _).le
        have hfu : |f (T - u)| ≤ C := le_trans (by simpa [Real.norm_eq_abs] using hB u hu) (le_max_left _ _)
        exact le_trans (le_abs_self _) hfu
      have h2 : ∫ u in (0 : ℝ)..T, Real.exp (-γ * u) * C = C * ((1 - Real.exp (-γ * T)) / γ) := by
        rw [intervalIntegral.integral_mul_const]
        have hftc := intervalIntegral.integral_eq_sub_of_hasDerivAt
          (f := fun u => -Real.exp (-γ * u) / γ) (f' := fun u => Real.exp (-γ * u))
          (fun x _ => by
            have h1 := ((hasDerivAt_expKernel γ x).neg).div_const γ
            refine h1.congr_deriv ?_
            unfold expKernel; field_simp [hγ.ne'])
          ((Real.continuous_exp.comp (continuous_const.mul continuous_id)).intervalIntegrable 0 T)
        rw [hftc]
        simp only [mul_zero, Real.exp_zero]
        field_simp [hγ.ne']
        ring
      have h3 : (1 - Real.exp (-γ * T)) / γ ≤ 1 / γ :=
        div_le_div_of_nonneg_right (by linarith [Real.exp_pos (-γ * T)]) hγ.le
      calc Z f T γ ≤ C * ((1 - Real.exp (-γ * T)) / γ) := by linarith
        _ ≤ C * (1 / γ) := mul_le_mul_of_nonneg_left h3 hC_nn
        _ = C / γ := by ring
  refine tendsto_of_tendsto_of_tendsto_of_le_of_le' tendsto_const_nhds
    (tendsto_const_nhds.div_atTop tendsto_id)
    (hbound.mono fun _ h => h.1) (hbound.mono fun _ h => h.2)

/-- Theorem 1(a) (Zero-Death Rigidity at `m = 1`):
If `m₁, m₂` are non-explosive, `S_{k0}(T) = 1`, and `q m₁ k0 k T = q m₂ k0 k T` for all `k ≥ k0`,
then `μ ≡ 0` and `λ₁ = λ₂` identically for all `k ≥ k0`. -/
theorem theorem1a_zero_death_rigidity {m₁ m₂ : Model} (hne₁ : m₁.NonExplosive) (hne₂ : m₂.NonExplosive)
    {k0 : ℕ} {T : ℝ} (hT : 0 < T) (hS1 : S m₁ k0 T = 1)
    (hq : ∀ k, k0 ≤ k → q m₁ k0 k T = q m₂ k0 k T) :
    ∀ k, k0 ≤ k → m₁.lam k = m₂.lam k ∧ m₁.mu k = 0 ∧ m₂.mu k = 0 := by
  have hS2 : S m₂ k0 T = 1 := by
    rw [S_eq_tsum_shift m₂ k0 hT.le, ← hS1, S_eq_tsum_shift m₁ k0 hT.le]
    congr 1; ext j; exact (hq (k0 + j) (by omega)).symm
  have hmu1 : ∀ k, k0 ≤ k → m₁.mu k = 0 := (S_eq_one_iff_mu_zero m₁ hne₁ k0 hT).mp hS1
  have hmu2 : ∀ k, k0 ≤ k → m₂.mu k = 0 := (S_eq_one_iff_mu_zero m₂ hne₂ k0 hT).mp hS2
  have hlam : ∀ n, m₁.lam (k0 + n) = m₂.lam (k0 + n) ∧ (∀ t, q m₁ k0 (k0 + n) t = q m₂ k0 (k0 + n) t) := by
    intro n
    induction n with
    | zero =>
      rw [add_zero]
      have h0 := hq k0 le_rfl
      rw [q_self, q_self] at h0
      unfold expKernel at h0
      have hgam : m₁.gamma k0 = m₂.gamma k0 := by
        have hinj := Real.exp_injective h0
        nlinarith
      have hlam0 : m₁.lam k0 = m₂.lam k0 := by
        have g1 : m₁.gamma k0 = m₁.lam k0 + m₁.mu k0 := rfl
        have g2 : m₂.gamma k0 = m₂.lam k0 + m₂.mu k0 := rfl
        rw [hmu1 k0 le_rfl, add_zero] at g1
        rw [hmu2 k0 le_rfl, add_zero] at g2
        linarith
      refine ⟨hlam0, fun t => ?_⟩
      rw [q_self, q_self, hgam]
    | succ n ih =>
      have hidx : k0 + (n + 1) = (k0 + n) + 1 := by omega
      rw [hidx]
      have hT_eq := hq (k0 + n + 1) (by omega)
      rw [q_succ m₁ (by omega), q_succ m₂ (by omega)] at hT_eq
      have hfn : q m₁ k0 (k0 + n) = q m₂ k0 (k0 + n) := funext ih.2
      rw [← hfn, ← ih.1] at hT_eq
      have hZ_eq : Z (q m₁ k0 (k0 + n)) T (m₁.gamma (k0 + n + 1)) =
          Z (q m₁ k0 (k0 + n)) T (m₂.gamma (k0 + n + 1)) := by
        rw [Z_eq_conv, Z_eq_conv]
        exact mul_left_cancel₀ (m₁.lam_pos _).ne' hT_eq
      have hgam : m₁.gamma (k0 + n + 1) = m₂.gamma (k0 + n + 1) :=
        (Z_strictAnti (q_continuous m₁ k0 (k0 + n)) (fun _ ht => q_pos m₁ (by omega) ht)
          (fun _ ht => q_nonneg m₁ k0 (k0 + n) ht) hT).injective hZ_eq
      have hlam_s : m₁.lam (k0 + n + 1) = m₂.lam (k0 + n + 1) := by
        have g1 : m₁.gamma (k0 + n + 1) = m₁.lam (k0 + n + 1) + m₁.mu (k0 + n + 1) := rfl
        have g2 : m₂.gamma (k0 + n + 1) = m₂.lam (k0 + n + 1) + m₂.mu (k0 + n + 1) := rfl
        rw [hmu1 _ (by omega), add_zero] at g1
        rw [hmu2 _ (by omega), add_zero] at g2
        linarith
      refine ⟨hlam_s, fun t => ?_⟩
      rw [q_succ m₁ (by omega), q_succ m₂ (by omega), ← hfn, ← ih.1, hgam]
  intro k hk
  obtain ⟨n, rfl⟩ : ∃ n, k = k0 + n := ⟨k - k0, by omega⟩
  exact ⟨(hlam n).1, hmu1 _ hk, hmu2 _ hk⟩

/-- Theorem 1(a) in observed `(p, S)` form. -/
theorem theorem1a_zero_death_rigidity_pS {m₁ m₂ : Model} (hne₁ : m₁.NonExplosive) (hne₂ : m₂.NonExplosive)
    {k0 : ℕ} {T : ℝ} (hT : 0 < T) (hS1 : S m₁ k0 T = 1) (hS : S m₁ k0 T = S m₂ k0 T)
    (hp : ∀ k, k0 ≤ k → p m₁ k0 T k = p m₂ k0 T k) :
    ∀ k, k0 ≤ k → m₁.lam k = m₂.lam k ∧ m₁.mu k = 0 ∧ m₂.mu k = 0 :=
  theorem1a_zero_death_rigidity hne₁ hne₂ hT hS1 fun k hk => by
    rw [q_eq_S_mul_p m₁ k0 k hT.le, q_eq_S_mul_p m₂ k0 k hT.le, hS, hp k hk]

/-- Elementary inequality: for `x > 0`, `1 - exp (-x) < x`, hence `x / (1 - exp (-x)) > 1`. -/
lemma one_sub_exp_neg_lt {x : ℝ} (hx : 0 < x) : 1 - Real.exp (-x) < x := by
  have h := Real.add_one_lt_exp (neg_ne_zero.mpr hx.ne')
  linarith

/-- Theorem 1(c) & Theorem 3(b4)(1) (Explicit Closed-Form Affine-Death Aliasing Family):
For any constant-rate model `(λ₀, γ₀ - λ₀)` with positive death `γ₀ > λ₀ > 0` and any `T > 0`,
there exists `c_max > 0` such that for every `c ∈ (0, c_max]`, the distinct non-explosive linear-death
model with `λ' = λ₀ c T / (1 - e^{-cT}) > λ₀` and `γ'_k = γ₀ + c (k - k₀)` matches:
- `q'_{k₀, k}(T) = q_{k₀, k}(T)` for all `k ≥ k₀` (hence `p'_{k₀, T} = p_{k₀, T}` and `S'_{k₀}(T) = S_{k₀}(T)`),
- AND for every allele `a ≥ k₀`, `p'_{a, T} = p_{a, T}` identically! -/
theorem theorem1c_affine_death_aliasing (k0 : ℕ) {lam₀ γ₀ T : ℝ}
    (hlam : 0 < lam₀) (hμ : lam₀ < γ₀) (hT : 0 < T) :
    ∃ c_max > 0, ∀ c ∈ Set.Ioc (0 : ℝ) c_max,
      let m₁ : Model := ⟨fun _ => lam₀, fun _ => γ₀ - lam₀, fun _ => hlam, fun _ => by linarith⟩
      ∃ m₂ : Model,
        m₁.NonExplosive ∧ m₂.NonExplosive ∧
        m₁.lam k0 < m₂.lam k0 ∧
        (∀ k, k0 ≤ k → q m₂ k0 k T = q m₁ k0 k T) ∧
        S m₂ k0 T = S m₁ k0 T ∧
        (∀ a, k0 ≤ a → ∀ k, p m₂ a T k = p m₁ a T k) := by
  -- Choose c_max so that for all c ∈ (0, c_max], lam₀ * c*T / (1 - exp(-c*T)) ≤ γ₀
  -- Using 1 - exp(-x) ≥ x - x²/2 = x(1 - x/2) for x > 0 (since exp(-x) ≤ 1 - x + x²/2),
  -- wait: simpler! exp(x) ≥ 1 + x implies exp(-x) ≤ 1 / (1 + x), so 1 - exp(-x) ≥ x / (1 + x)!
  -- Hence x / (1 - exp(-x)) ≤ 1 + x for ALL x > 0!!
  have hratio_le : ∀ x : ℝ, 0 < x → x / (1 - Real.exp (-x)) ≤ 1 + x := by
    intro x hx
    have h1 : 1 + x ≤ Real.exp x := by linarith [Real.add_one_le_exp x]
    have h2 : Real.exp (-x) ≤ 1 / (1 + x) := by
      rw [Real.exp_neg, one_div]
      exact inv_anti₀ (by linarith) h1
    have hdenom_pos : 0 < 1 - Real.exp (-x) := by
      have : Real.exp (-x) < 1 := Real.exp_lt_one_iff.mpr (by linarith)
      linarith
    have h3 : x / (1 + x) ≤ 1 - Real.exp (-x) := by
      have : 1 - 1 / (1 + x) = x / (1 + x) := by field_simp [(by linarith : (1 : ℝ) + x ≠ 0)]; ring
      linarith
    rw [div_le_iff₀ hdenom_pos]
    have h4 : x = (x / (1 + x)) * (1 + x) := by field_simp [(by linarith : (1 : ℝ) + x ≠ 0)]
    nlinarith
  let c_max : ℝ := (γ₀ - lam₀) / (lam₀ * T)
  have hc_max_pos : 0 < c_max := div_pos (by linarith) (mul_pos hlam hT)
  refine ⟨c_max, hc_max_pos, fun c hc => ?_⟩
  have hc_pos : 0 < c := hc.1
  have hcT_pos : 0 < c * T := mul_pos hc_pos hT
  have hdenom_pos : 0 < 1 - Real.exp (-(c * T)) := by
    have : Real.exp (-(c * T)) < 1 := Real.exp_lt_one_iff.mpr (by linarith)
    linarith
  let lam' : ℝ := lam₀ * (c * T / (1 - Real.exp (-(c * T))))
  have hlam'_gt : lam₀ < lam' := by
    have hgt1 : 1 < c * T / (1 - Real.exp (-(c * T))) :=
      (one_lt_div hdenom_pos).mpr (one_sub_exp_neg_lt hcT_pos)
    dsimp only [lam']; nlinarith
  have hlam'_pos : 0 < lam' := lt_trans hlam hlam'_gt
  have hlam'_le : lam' ≤ γ₀ := by
    have h1 := hratio_le (c * T) hcT_pos
    have h2 : c * T ≤ (γ₀ - lam₀) / lam₀ := by
      have := hc.2
      dsimp only [c_max] at this
      have h3 := (le_div_iff₀ (mul_pos hlam hT)).mp this
      exact (le_div_iff₀ hlam).mpr (by linarith)
    dsimp only [lam']
    have h3 : lam₀ * (1 + c * T) ≤ γ₀ := by
      have := (le_div_iff₀ hlam).mp h2
      linarith
    nlinarith
  let m₁ : Model := ⟨fun _ => lam₀, fun _ => γ₀ - lam₀, fun _ => hlam, fun _ => by linarith⟩
  let m₂ : Model :=
    ⟨fun _ => lam',
     fun k => if k0 ≤ k then γ₀ + c * ((k - k0 : ℕ) : ℝ) - lam' else γ₀ - lam',
     fun _ => hlam'_pos,
     fun k => by
       split_ifs
       · have : (0 : ℝ) ≤ c * ((k - k0 : ℕ) : ℝ) := mul_nonneg hc_pos.le (Nat.cast_nonneg _)
         linarith
       · linarith⟩
  have hne1 : m₁.NonExplosive := by
    intro hsum
    have htend := hsum.tendsto_atTop_zero
    have hconst : (fun k : ℕ => (1 + m₁.mu k) / m₁.gamma k) = fun _ => (1 + (γ₀ - lam₀)) / γ₀ := by
      ext k; simp only [m₁, Model.gamma]; congr 1; ring
    rw [hconst] at htend
    have h0 := tendsto_nhds_unique htend tendsto_const_nhds
    have hpos : 0 < (1 + (γ₀ - lam₀)) / γ₀ := div_pos (by linarith) (by linarith)
    linarith
  have hne2 : m₂.NonExplosive := by
    intro hsum
    have htend := hsum.tendsto_atTop_zero
    have hge : ∀ᶠ k : ℕ in atTop, (1 : ℝ) / 2 ≤ (1 + m₂.mu k) / m₂.gamma k := by
      obtain ⟨N, hN⟩ := exists_nat_gt (2 * lam' / c)
      filter_upwards [eventually_ge_atTop (k0 + N)] with k hk
      have hge0 : k0 ≤ k := by omega
      have hgam_eq : m₂.gamma k = γ₀ + c * ((k - k0 : ℕ) : ℝ) := by
        simp only [Model.gamma, m₂, hge0, ↓reduceIte]; ring
      have hmu_eq : m₂.mu k = γ₀ + c * ((k - k0 : ℕ) : ℝ) - lam' := by
        simp only [m₂, hge0, ↓reduceIte]
      have hgam_pos : 0 < m₂.gamma k := m₂.gamma_pos k
      rw [le_div_iff₀ hgam_pos, hgam_eq, hmu_eq]
      have hck : 2 * lam' < c * ((k - k0 : ℕ) : ℝ) := by
        have hNle : (N : ℝ) ≤ ((k - k0 : ℕ) : ℝ) := by exact_mod_cast (by omega : N ≤ k - k0)
        have h1 : 2 * lam' / c < ((k - k0 : ℕ) : ℝ) := lt_of_lt_of_le hN hNle
        linarith [(div_lt_iff₀ hc_pos).mp h1]
      linarith
    have h0le := le_of_tendsto_of_tendsto tendsto_const_nhds htend hge
    linarith
  have hgam1 : ∀ j, k0 ≤ j → m₁.gamma j = γ₀ + 0 * ((j - k0 : ℕ) : ℝ) := fun j _ => by
    simp only [Model.gamma, m₁]; ring
  have hgam2 : ∀ j, k0 ≤ j → m₂.gamma j = γ₀ + c * ((j - k0 : ℕ) : ℝ) := fun j hj => by
    simp only [Model.gamma, m₂, hj, ↓reduceIte]; ring
  have hscale : ∀ a, k0 ≤ a → ∀ k, q m₂ a k T = Real.exp (-c * ((a - k0 : ℕ) : ℝ) * T) * q m₁ a k T := by
    intro a ha k
    by_cases hak : a ≤ k
    · rw [q_affine_gamma m₂ hgam2 ha hak T, q_affine_gamma m₁ hgam1 ha hak T]
      have hstep_eq : lam' * affineStep c T = lam₀ * affineStep 0 T := by
        simp only [affineStep, hc_pos.ne', ↓reduceIte, lam']
        have hneg : -c * T = -(c * T) := by ring
        rw [hneg]
        field_simp [hc_pos.ne', hdenom_pos.ne']
      have hprod1 : ∏ _j ∈ Finset.Ico a k, m₁.lam _j = lam₀ ^ (k - a) := by
        simp [m₁, Finset.prod_const, Nat.card_Ico]
      have hprod2 : ∏ _j ∈ Finset.Ico a k, m₂.lam _j = lam' ^ (k - a) := by
        simp [m₂, Finset.prod_const, Nat.card_Ico]
      rw [hprod1, hprod2]
      have hpow : lam' ^ (k - a) * (affineStep c T) ^ (k - a) =
          lam₀ ^ (k - a) * (affineStep 0 T) ^ (k - a) := by
        rw [← mul_pow, ← mul_pow, hstep_eq]
      have hexp : Real.exp (-(γ₀ + c * ((a - k0 : ℕ) : ℝ)) * T) =
          Real.exp (-c * ((a - k0 : ℕ) : ℝ) * T) * Real.exp (-(γ₀ + 0 * ((a - k0 : ℕ) : ℝ)) * T) := by
        rw [← Real.exp_add]; congr 1; ring
      rw [hexp]
      calc Real.exp (-c * ((a - k0 : ℕ) : ℝ) * T) * Real.exp (-(γ₀ + 0 * ((a - k0 : ℕ) : ℝ)) * T) *
            lam' ^ (k - a) * (affineStep c T) ^ (k - a) / ((k - a).factorial : ℝ)
          = Real.exp (-c * ((a - k0 : ℕ) : ℝ) * T) * Real.exp (-(γ₀ + 0 * ((a - k0 : ℕ) : ℝ)) * T) *
            (lam' ^ (k - a) * (affineStep c T) ^ (k - a)) / ((k - a).factorial : ℝ) := by ring
        _ = Real.exp (-c * ((a - k0 : ℕ) : ℝ) * T) * Real.exp (-(γ₀ + 0 * ((a - k0 : ℕ) : ℝ)) * T) *
            (lam₀ ^ (k - a) * (affineStep 0 T) ^ (k - a)) / ((k - a).factorial : ℝ) := by rw [hpow]
        _ = Real.exp (-c * ((a - k0 : ℕ) : ℝ) * T) *
            (Real.exp (-(γ₀ + 0 * ((a - k0 : ℕ) : ℝ)) * T) * lam₀ ^ (k - a) *
              (affineStep 0 T) ^ (k - a) / ((k - a).factorial : ℝ)) := by ring
    · rw [q_of_lt m₂ (by omega), q_of_lt m₁ (by omega), mul_zero]
  refine ⟨m₂, hne1, hne2, hlam'_gt, ?_, ?_, ?_⟩
  · intro k _
    have h := hscale k0 le_rfl k
    simpa using h
  · unfold S
    have hfn : (fun k => q m₂ k0 k T) = fun k => q m₁ k0 k T := by
      ext k; simpa using hscale k0 le_rfl k
    rw [hfn]
  · intro a ha k
    unfold p S
    have hfn : (fun j => q m₂ a j T) = fun j => Real.exp (-c * ((a - k0 : ℕ) : ℝ) * T) * q m₁ a j T :=
      funext (hscale a ha)
    rw [hscale a ha k, hfn, tsum_mul_left, mul_div_mul_left _ _ (Real.exp_pos _).ne']

/-- Inductive step data for Theorem 1(b) (universal Karlin–Proschan non-explosive aliasing). -/
private structure AliasStepData (m : Model) (k0 k_star : ℕ) (T s : ℝ) (n : ℕ) where
  γ : ℝ
  q' : ℝ → ℝ
  q'D : ℝ → ℝ
  hγ_gt : m.gamma (k_star + 1 + n) < γ
  hq'_cont : Continuous q'
  hq'D_cont : Continuous q'D
  hq'_deriv : ∀ t, HasDerivAt q' (q'D t) t
  hq'_pos : ∀ t, 0 < t → 0 < q' t
  hq'_nn : ∀ t, 0 ≤ t → 0 ≤ q' t
  hq'_logStrict : StrictAntiOn (fun t => q'D t / q' t) (Ioi 0)
  hq'_match : q' T = q m k0 (k_star + 1 + n) T
  hq'_mlr : StrictMonoOn (fun t => q m k0 (k_star + 1 + n) t / q' t) (Ioi 0)

private noncomputable def buildAliasBase (m : Model) {k0 k_star : ℕ} (hk : k0 ≤ k_star)
    (hmu : 0 < m.mu k_star) {T s : ℝ} (hT : 0 < T) (hs : s ∈ Set.Ioc (0 : ℝ) 1) :
    { d : AliasStepData m k0 k_star T s 0 //
      d.q' = fun t => (m.lam k_star + s * m.mu k_star) * conv (q m k0 k_star) (expKernel d.γ) t } := by
  let lam' : ℝ := m.lam k_star + s * m.mu k_star
  have hlam'_gt : m.lam k_star < lam' := by dsimp only [lam']; nlinarith [hs.1]
  have hlam'_pos : 0 < lam' := lt_trans (m.lam_pos _) hlam'_gt
  let Φ : ℝ → ℝ := fun γ => lam' * Z (q m k0 k_star) T γ
  let target : ℝ := q m k0 (k_star + 1) T
  have hΦ_cont : Continuous Φ := continuous_const.mul (Z_continuous (q_continuous m k0 k_star) hT.le)
  have hΦ_lo : target < Φ (m.gamma (k_star + 1)) := by
    dsimp only [Φ, target]
    rw [q_succ m hk T, Z_eq_conv]
    exact mul_lt_mul_of_pos_right hlam'_gt
      (conv_pos (q_continuous m k0 k_star) (expKernel_continuous _)
        (fun _ ht => q_pos m hk ht) (fun _ _ => expKernel_pos _ _)
        (fun _ ht => q_nonneg m k0 k_star ht) (fun _ _ => (expKernel_pos _ _).le) hT)
  have hΦ_lim : Tendsto Φ atTop (nhds 0) := by
    simpa [Φ, mul_zero] using (Z_tendsto_zero_atTop (q_continuous m k0 k_star)
      (fun _ ht => q_nonneg m k0 k_star ht) hT).const_mul lam'
  have htarget_pos : 0 < target := q_pos m (by omega) hT
  have hex_hi : ∃ B > m.gamma (k_star + 1), Φ B < target := by
    have hev := (tendsto_order.mp hΦ_lim).2 target htarget_pos
    rw [eventually_atTop] at hev
    obtain ⟨B0, hB0⟩ := hev
    refine ⟨max B0 (m.gamma (k_star + 1) + 1), by linarith [le_max_right B0 (m.gamma (k_star + 1) + 1)],
      hB0 _ (le_max_left _ _)⟩
  let B := Classical.choose hex_hi
  have hB : B > m.gamma (k_star + 1) ∧ Φ B < target := Classical.choose_spec hex_hi
  have hmem : target ∈ Set.Icc (Φ B) (Φ (m.gamma (k_star + 1))) := ⟨hB.2.le, hΦ_lo.le⟩
  have hivt := intermediate_value_Icc' hB.1.le hΦ_cont.continuousOn hmem
  let γ' := Classical.choose hivt
  have hγ'_spec : γ' ∈ Set.Icc (m.gamma (k_star + 1)) B ∧ Φ γ' = target := Classical.choose_spec hivt
  have hγ'_gt : m.gamma (k_star + 1) < γ' := by
    rcases eq_or_lt_of_le hγ'_spec.1.1 with heq | hlt
    · exfalso; rw [← heq] at hγ'_spec; linarith [hΦ_lo, hγ'_spec.2]
    · exact hlt
  let q' : ℝ → ℝ := fun t => lam' * conv (q m k0 k_star) (expKernel γ') t
  let q'D : ℝ → ℝ := fun t => lam' * (q m k0 k_star t - γ' * conv (q m k0 k_star) (expKernel γ') t)
  have hstrict_prev : 0 < q m k0 k_star 0 ∨
      StrictAntiOn (fun t => qDeriv m k0 k_star t / q m k0 k_star t) (Ioi 0) := by
    rcases eq_or_lt_of_le hk with rfl | hlt
    · left; rw [q_zero_self]; exact zero_lt_one
    · right; exact q_logDeriv_strictAnti m hlt
  have hlc := (conv_expKernel_strictLogConcave (q_continuous m k0 k_star) (qDeriv_continuous m k0 k_star)
    (hasDerivAt_q m k0 k_star) (fun _ ht => q_pos m hk ht) (q_nonneg m k0 k_star le_rfl)
    (q_logDeriv_antitone m hk) hstrict_prev γ').2
  have hlog_eq : (fun t => q'D t / q' t) =
      fun t => (q m k0 k_star t - γ' * conv (q m k0 k_star) (expKernel γ') t) /
        conv (q m k0 k_star) (expKernel γ') t := by
    ext t; dsimp only [q', q'D]; exact mul_div_mul_left _ _ hlam'_pos.ne'
  have hmlr_exp : StrictMonoOn (fun t => expKernel (m.gamma (k_star + 1)) t / expKernel γ' t) (Ioi 0) := by
    intro a _ b _ hab
    simp only [expKernel, ← Real.exp_sub]
    exact Real.exp_lt_exp.mpr (by nlinarith)
  have hkp := karlin_proschan_conv (expKernel_continuous (m.gamma (k_star + 1))) (expKernel_continuous γ')
    (q_continuous m k0 k_star)
    (fun _ _ => expKernel_pos _ _) (fun _ _ => (expKernel_pos _ _).le)
    (fun _ ht => q_pos m hk ht) (fun _ ht => q_nonneg m k0 k_star ht)
    hmlr_exp (fun a b δ ha hab hδ => q_pf2 m hk ha hab hδ)
  have hmlr : StrictMonoOn (fun t => q m k0 (k_star + 1) t / q' t) (Ioi 0) := by
    have hrew : (fun t => q m k0 (k_star + 1) t / q' t) =
        fun t => (m.lam k_star / lam') *
          (conv (expKernel (m.gamma (k_star + 1))) (q m k0 k_star) t /
            conv (expKernel γ') (q m k0 k_star) t) := by
      ext t
      dsimp only [q']
      rw [q_succ m hk t, conv_comm (q m k0 k_star) (expKernel (m.gamma (k_star + 1))) t,
          conv_comm (q m k0 k_star) (expKernel γ') t, mul_div_mul_comm]
    rw [hrew]
    intro a ha b hb hab
    exact mul_lt_mul_of_pos_left (hkp ha hb hab) (div_pos (m.lam_pos _) hlam'_pos)
  exact ⟨⟨γ', q', q'D, by simpa using hγ'_gt,
    continuous_const.mul (continuous_conv_expKernel (q_continuous m k0 k_star) γ'),
    continuous_const.mul ((q_continuous m k0 k_star).sub
      (continuous_const.mul (continuous_conv_expKernel (q_continuous m k0 k_star) γ'))),
    fun t => (hasDerivAt_conv_expKernel (q_continuous m k0 k_star) γ' t).const_mul lam',
    fun t ht => mul_pos hlam'_pos (conv_pos (q_continuous m k0 k_star) (expKernel_continuous _)
      (fun _ hs => q_pos m hk hs) (fun _ _ => expKernel_pos _ _)
      (fun _ hs => q_nonneg m k0 k_star hs) (fun _ _ => (expKernel_pos _ _).le) ht),
    fun t ht => mul_nonneg hlam'_pos.le (conv_nonneg
      (fun _ hs => q_nonneg m k0 k_star hs) (fun _ _ => (expKernel_pos _ _).le) ht),
    by rwa [hlog_eq],
    by simpa [q', Φ, Z_eq_conv, target] using hγ'_spec.2,
    by simpa using hmlr⟩, rfl⟩

private noncomputable def buildAliasNext (m : Model) {k0 k_star : ℕ} (hk : k0 ≤ k_star)
    {T s : ℝ} (hT : 0 < T) (n : ℕ) (prev : AliasStepData m k0 k_star T s n) :
    { d : AliasStepData m k0 k_star T s (n + 1) //
      d.q' = fun t => m.lam (k_star + 1 + n) * conv prev.q' (expKernel d.γ) t } := by
  let kprev := k_star + 1 + n
  have hkprev : k0 ≤ kprev := by omega
  let lam_p := m.lam kprev
  have hlam_pos : 0 < lam_p := m.lam_pos kprev
  let Φ : ℝ → ℝ := fun γ => lam_p * Z prev.q' T γ
  let target : ℝ := q m k0 (kprev + 1) T
  have hΦ_cont : Continuous Φ := continuous_const.mul (Z_continuous prev.hq'_cont hT.le)
  -- Since q_{kprev}/q'_prev is strictly increasing and equals 1 at T, q_{kprev}(t) < q'_prev(t) on (0, T)
  have hlt_on : ∀ t, 0 < t → t < T → q m k0 kprev t < prev.q' t := by
    intro t ht htT
    have h1 := prev.hq'_mlr ht hT htT
    dsimp only at h1
    rw [prev.hq'_match, div_self (q_pos m hkprev hT).ne'] at h1
    exact (div_lt_one (prev.hq'_pos t ht)).mp h1
  have hΦ_lo : target < Φ (m.gamma (kprev + 1)) := by
    dsimp only [Φ, target]
    rw [q_succ m hkprev T, Z_eq_conv]
    refine mul_lt_mul_of_pos_left ?_ hlam_pos
    unfold conv
    refine intervalIntegral.integral_lt_integral_of_continuousOn_of_le_of_exists_lt hT
      ((q_continuous m k0 kprev).mul ((expKernel_continuous _).comp (continuous_const.sub continuous_id))).continuousOn
      (prev.hq'_cont.mul ((expKernel_continuous _).comp (continuous_const.sub continuous_id))).continuousOn
      ?_ ?_
    · intro u hu
      refine mul_le_mul_of_nonneg_right ?_ (expKernel_pos _ _).le
      rcases eq_or_lt_of_le hu.2 with rfl | hu_lt
      · exact prev.hq'_match.symm.le
      · exact (hlt_on u hu.1 hu_lt).le
    · refine ⟨T / 2, ⟨by linarith, by linarith⟩, ?_⟩
      exact mul_lt_mul_of_pos_right (hlt_on (T / 2) (by linarith) (by linarith)) (expKernel_pos _ _)
  have hΦ_lim : Tendsto Φ atTop (nhds 0) := by
    simpa [Φ, mul_zero] using (Z_tendsto_zero_atTop prev.hq'_cont prev.hq'_nn hT).const_mul lam_p
  have htarget_pos : 0 < target := q_pos m (by omega) hT
  have hex_hi : ∃ B > m.gamma (kprev + 1), Φ B < target := by
    have hev := (tendsto_order.mp hΦ_lim).2 target htarget_pos
    rw [eventually_atTop] at hev
    obtain ⟨B0, hB0⟩ := hev
    refine ⟨max B0 (m.gamma (kprev + 1) + 1), by linarith [le_max_right B0 (m.gamma (kprev + 1) + 1)],
      hB0 _ (le_max_left _ _)⟩
  let B := Classical.choose hex_hi
  have hB : B > m.gamma (kprev + 1) ∧ Φ B < target := Classical.choose_spec hex_hi
  have hivt := intermediate_value_Icc' hB.1.le hΦ_cont.continuousOn ⟨hB.2.le, hΦ_lo.le⟩
  let γ' := Classical.choose hivt
  have hγ'_spec : γ' ∈ Set.Icc (m.gamma (kprev + 1)) B ∧ Φ γ' = target := Classical.choose_spec hivt
  have hγ'_gt : m.gamma (kprev + 1) < γ' := by
    rcases eq_or_lt_of_le hγ'_spec.1.1 with heq | hlt
    · exfalso; rw [← heq] at hγ'_spec; linarith [hΦ_lo, hγ'_spec.2]
    · exact hlt
  let q' : ℝ → ℝ := fun t => lam_p * conv prev.q' (expKernel γ') t
  let q'D : ℝ → ℝ := fun t => lam_p * (prev.q' t - γ' * conv prev.q' (expKernel γ') t)
  have hlc := (conv_expKernel_strictLogConcave prev.hq'_cont prev.hq'D_cont prev.hq'_deriv
    prev.hq'_pos (prev.hq'_nn 0 le_rfl) prev.hq'_logStrict.antitoneOn (Or.inr prev.hq'_logStrict) γ').2
  have hlog_eq : (fun t => q'D t / q' t) =
      fun t => (prev.q' t - γ' * conv prev.q' (expKernel γ') t) / conv prev.q' (expKernel γ') t := by
    ext t; dsimp only [q', q'D]; exact mul_div_mul_left _ _ hlam_pos.ne'
  -- MLR via two applications of Karlin-Proschan (Lemma 4)
  have hkp1 := karlin_proschan_conv (q_continuous m k0 kprev) prev.hq'_cont
    (expKernel_continuous (m.gamma (kprev + 1)))
    prev.hq'_pos prev.hq'_nn (fun _ _ => expKernel_pos _ _) (fun _ _ => (expKernel_pos _ _).le)
    prev.hq'_mlr (fun a b δ _ _ _ => by
      simp only [expKernel, ← Real.exp_add]; exact le_of_eq (congrArg Real.exp (by ring)))
  have hmlr_exp : StrictMonoOn (fun t => expKernel (m.gamma (kprev + 1)) t / expKernel γ' t) (Ioi 0) := by
    intro a _ b _ hab
    simp only [expKernel, ← Real.exp_sub]
    exact Real.exp_lt_exp.mpr (by nlinarith)
  have hkp2 := karlin_proschan_conv (expKernel_continuous (m.gamma (kprev + 1))) (expKernel_continuous γ')
    prev.hq'_cont
    (fun _ _ => expKernel_pos _ _) (fun _ _ => (expKernel_pos _ _).le)
    prev.hq'_pos prev.hq'_nn hmlr_exp
    (fun a b δ ha hab hδ => logConcave_pf2 prev.hq'_deriv prev.hq'_pos prev.hq'_logStrict.antitoneOn ha hab hδ)
  have hmlr : StrictMonoOn (fun t => q m k0 (kprev + 1) t / q' t) (Ioi 0) := by
    intro a ha b hb hab
    have h1 := hkp1 ha hb hab
    have h2 := hkp2 ha hb hab
    have hp1a : 0 < conv (q m k0 kprev) (expKernel (m.gamma (kprev + 1))) a /
        conv prev.q' (expKernel (m.gamma (kprev + 1))) a :=
      div_pos (conv_pos (q_continuous m k0 kprev) (expKernel_continuous _)
          (fun _ hs => q_pos m hkprev hs) (fun _ _ => expKernel_pos _ _)
          (fun _ hs => q_nonneg m k0 kprev hs) (fun _ _ => (expKernel_pos _ _).le) ha)
        (conv_pos prev.hq'_cont (expKernel_continuous _) prev.hq'_pos (fun _ _ => expKernel_pos _ _)
          prev.hq'_nn (fun _ _ => (expKernel_pos _ _).le) ha)
    have hp2a : 0 < conv (expKernel (m.gamma (kprev + 1))) prev.q' a / conv (expKernel γ') prev.q' a :=
      div_pos (conv_pos (expKernel_continuous _) prev.hq'_cont (fun _ _ => expKernel_pos _ _) prev.hq'_pos
          (fun _ _ => (expKernel_pos _ _).le) prev.hq'_nn ha)
        (conv_pos (expKernel_continuous _) prev.hq'_cont (fun _ _ => expKernel_pos _ _) prev.hq'_pos
          (fun _ _ => (expKernel_pos _ _).le) prev.hq'_nn ha)
    have hprod := mul_lt_mul'' h1 h2 hp1a.le hp2a.le
    have hfac : ∀ t, 0 < t → q m k0 (kprev + 1) t / q' t =
        (conv (q m k0 kprev) (expKernel (m.gamma (kprev + 1))) t /
          conv prev.q' (expKernel (m.gamma (kprev + 1))) t) *
        (conv (expKernel (m.gamma (kprev + 1))) prev.q' t / conv (expKernel γ') prev.q' t) := fun t ht => by
      dsimp only [q']
      rw [q_succ m hkprev t, mul_div_mul_left _ _ hlam_pos.ne',
          conv_comm (expKernel (m.gamma (kprev + 1))) prev.q' t,
          conv_comm (expKernel γ') prev.q' t]
      have hne : conv prev.q' (expKernel (m.gamma (kprev + 1))) t ≠ 0 :=
        (conv_pos prev.hq'_cont (expKernel_continuous _) prev.hq'_pos (fun _ _ => expKernel_pos _ _)
          prev.hq'_nn (fun _ _ => (expKernel_pos _ _).le) ht).ne'
      exact (div_mul_div_cancel₀ hne).symm
    dsimp only at hprod ⊢
    rw [hfac a ha, hfac b hb]
    exact hprod
  have hidx : k_star + 1 + (n + 1) = kprev + 1 := by omega
  exact ⟨⟨γ', q', q'D, by rwa [hidx],
    continuous_const.mul (continuous_conv_expKernel prev.hq'_cont γ'),
    continuous_const.mul (prev.hq'_cont.sub (continuous_const.mul (continuous_conv_expKernel prev.hq'_cont γ'))),
    fun t => (hasDerivAt_conv_expKernel prev.hq'_cont γ' t).const_mul lam_p,
    fun t ht => mul_pos hlam_pos (conv_pos prev.hq'_cont (expKernel_continuous _) prev.hq'_pos
      (fun _ _ => expKernel_pos _ _) prev.hq'_nn (fun _ _ => (expKernel_pos _ _).le) ht),
    fun t ht => mul_nonneg hlam_pos.le (conv_nonneg prev.hq'_nn (fun _ _ => (expKernel_pos _ _).le) ht),
    by rwa [hlog_eq],
    by rw [hidx]; simpa [q', Φ, Z_eq_conv, target] using hγ'_spec.2,
    by rw [hidx]; exact hmlr⟩, rfl⟩

private noncomputable def aliasSeq (m : Model) {k0 k_star : ℕ} (hk : k0 ≤ k_star)
    (hmu : 0 < m.mu k_star) {T s : ℝ} (hT : 0 < T) (hs : s ∈ Set.Ioc (0 : ℝ) 1) :
    ∀ n : ℕ, AliasStepData m k0 k_star T s n
  | 0 => (buildAliasBase m hk hmu hT hs).1
  | n + 1 => (buildAliasNext m hk hT n (aliasSeq m hk hmu hT hs n)).1

/-- Theorem 1(b) (Universal Non-Zero-Death Aliasing at `m = 1`):
For EVERY non-explosive model `m` with `S_{k0}(T) < 1`, there exists an injective 1-parameter
family of distinct non-explosive models `alias s` (`s ∈ (0, 1]`) all matching `q_{k0, k}(T)`
(and hence `p_{k0, T}` and `S_{k0}(T)`) identically for every `k ≥ k0`. -/
theorem theorem1b_universal_aliasing (m : Model) (hne : m.NonExplosive)
    (k0 : ℕ) {T : ℝ} (hT : 0 < T) (hS_lt : S m k0 T < 1) :
    ∃ (k_star : ℕ) (fam : ℝ → Model), k0 ≤ k_star ∧
      (∀ s ∈ Set.Ioc (0 : ℝ) 1,
        (fam s).NonExplosive ∧
        (fam s).lam k_star ≠ m.lam k_star ∧
        (∀ k, q (fam s) k0 k T = q m k0 k T) ∧
        S (fam s) k0 T = S m k0 T ∧
        (∀ k, p (fam s) k0 T k = p m k0 T k)) ∧
      (∀ s₁ ∈ Set.Ioc (0 : ℝ) 1, ∀ s₂ ∈ Set.Ioc (0 : ℝ) 1, s₁ ≠ s₂ →
        (fam s₁).lam k_star ≠ (fam s₂).lam k_star) := by
  have hex_mu : ∃ k_star ≥ k0, 0 < m.mu k_star := by
    by_contra hall
    push Not at hall
    have hzero : ∀ k, k0 ≤ k → m.mu k = 0 := fun k hk => le_antisymm (hall k hk) (m.mu_nonneg k)
    have hS1 := (S_eq_one_iff_mu_zero m hne k0 hT).mpr hzero
    linarith
  obtain ⟨k_star, hk_star, hmu_pos⟩ := hex_mu
  let buildModel : ∀ s : ℝ, s ∈ Set.Ioc (0 : ℝ) 1 → Model := fun s hs =>
    let seq := aliasSeq m hk_star hmu_pos hT hs
    { lam := fun k => if k = k_star then m.lam k + s * m.mu k else m.lam k
      mu := fun k =>
        if k < k_star then m.mu k
        else if k = k_star then (1 - s) * m.mu k
        else (seq (k - (k_star + 1))).γ - m.lam k
      lam_pos := fun k => by
        split_ifs
        · nlinarith [m.lam_pos k, hs.1, m.mu_nonneg k]
        · exact m.lam_pos k
      mu_nonneg := fun k => by
        split_ifs with h1 h2
        · exact m.mu_nonneg k
        · nlinarith [hs.2, m.mu_nonneg k]
        · have hk_gt : k_star + 1 + (k - (k_star + 1)) = k := by omega
          have hgt := (seq (k - (k_star + 1))).hγ_gt
          rw [hk_gt] at hgt
          have hle := m.lam_le_gamma k
          linarith }
  let fam : ℝ → Model := fun s => if hs : s ∈ Set.Ioc (0 : ℝ) 1 then buildModel s hs else m
  refine ⟨k_star, fam, hk_star, ?_, ?_⟩
  · intro s hs
    have hal : fam s = buildModel s hs := dif_pos hs
    rw [hal]
    set m' := buildModel s hs
    set seq := aliasSeq m hk_star hmu_pos hT hs
    -- Verify m'.gamma at every k
    have hgam_le : ∀ k, k ≤ k_star → m'.gamma k = m.gamma k := fun k hk => by
      simp only [Model.gamma, m', buildModel]
      rcases lt_or_eq_of_le hk with hlt | rfl
      · simp [hlt, hlt.ne]
      · simp only [lt_self_iff_false, ↓reduceIte]; ring
    have hgam_gt : ∀ n, m'.gamma (k_star + 1 + n) = (seq n).γ := fun n => by
      have h1 : ¬ (k_star + 1 + n = k_star) := by omega
      have h2 : ¬ (k_star + 1 + n < k_star) := by omega
      have h3 : k_star + 1 + n - (k_star + 1) = n := by omega
      simp only [Model.gamma, m', buildModel, h1, h2, ↓reduceIte]
      rw [h3]
      change m.lam (k_star + 1 + n) + ((seq n).γ - m.lam (k_star + 1 + n)) = (seq n).γ
      ring
    -- Verify q m' k0 k = q m k0 k for k ≤ k_star
    have hq_le : ∀ k, k ≤ k_star → ∀ t, q m' k0 k t = q m k0 k t := fun k hk t => by
      refine q_congr_rates ?_ (fun j _ hj => hgam_le j (by omega)) t
      intro j _ hj
      have hjne : j ≠ k_star := by omega
      simp [m', buildModel, hjne]
    -- Verify q m' k0 (k_star + 1 + n) = (seq n).q'
    have hq_gt : ∀ n t, q m' k0 (k_star + 1 + n) t = (seq n).q' t := by
      intro n
      induction n with
      | zero =>
        intro t
        rw [add_zero, q_succ m' hk_star t]
        have hfn : q m' k0 k_star = q m k0 k_star := funext (hq_le k_star le_rfl)
        have hlam_ks : m'.lam k_star = m.lam k_star + s * m.mu k_star := by
          simp [m', buildModel]
        have hg0 : m'.gamma (k_star + 1) = (seq 0).γ := by simpa using hgam_gt 0
        rw [hfn, hlam_ks, hg0]
        exact congrFun (buildAliasBase m hk_star hmu_pos hT hs).2.symm t
      | succ n ih =>
        intro t
        have hidx : k_star + 1 + (n + 1) = (k_star + 1 + n) + 1 := by omega
        rw [hidx, q_succ m' (by omega) t]
        have hfn : q m' k0 (k_star + 1 + n) = (seq n).q' := funext ih
        have hlam_n : m'.lam (k_star + 1 + n) = m.lam (k_star + 1 + n) := by
          have : k_star + 1 + n ≠ k_star := by omega
          simp [m', buildModel, this]
        have hgs : m'.gamma (k_star + 1 + n + 1) = (seq (n + 1)).γ := by
          rw [← hidx]; exact hgam_gt (n + 1)
        rw [hfn, hlam_n, hgs]
        exact congrFun (buildAliasNext m hk_star hT n (seq n)).2.symm t
    -- Exact match at time T for every k : ℕ
    have hq_match : ∀ k, q m' k0 k T = q m k0 k T := fun k => by
      by_cases hk : k ≤ k_star
      · exact hq_le k hk T
      · obtain ⟨n, rfl⟩ : ∃ n, k = k_star + 1 + n := ⟨k - (k_star + 1), by omega⟩
        rw [hq_gt n T]
        exact (seq n).hq'_match
    -- Non-explosiveness of m'
    have hne' : m'.NonExplosive := by
      intro hsum'
      have htend := hsum'.tendsto_atTop_zero
      have hev_lt : ∀ᶠ k : ℕ in atTop, (1 + m'.mu k) / m'.gamma k < (1 : ℝ) / 2 :=
        (tendsto_order.mp htend).2 (1 / 2) (by norm_num)
      rw [eventually_atTop] at hev_lt
      obtain ⟨N0, hN0⟩ := hev_lt
      let N := max N0 (k_star + 1)
      have hdom : ∀ j : ℕ, (1 + m.mu (N + j)) / (2 * m.gamma (N + j)) ≤
          (1 + m'.mu (N + j)) / m'.gamma (N + j) := fun j => by
        let k := N + j
        have hk_ge : k_star + 1 ≤ k := by omega
        have hk_N0 : N0 ≤ k := by omega
        have hlt_half := hN0 k hk_N0
        have hlam_eq : m'.lam k = m.lam k := by
          have : k ≠ k_star := by omega
          simp [m', buildModel, this]
        have hgam_gt_k : m.gamma k < m'.gamma k := by
          obtain ⟨n, hn⟩ : ∃ n, k = k_star + 1 + n := ⟨k - (k_star + 1), by omega⟩
          rw [hn, hgam_gt n]
          exact (seq n).hγ_gt
        have hmu_gt_k : m.mu k < m'.mu k := by
          have g1 : m.gamma k = m.lam k + m.mu k := rfl
          have g2 : m'.gamma k = m'.lam k + m'.mu k := rfl
          linarith
        have hgam'_pos := m'.gamma_pos k
        have hgam_pos := m.gamma_pos k
        have hmu'_lt : m'.mu k / m'.gamma k < 1 / 2 := by
          have h1 : m'.mu k / m'.gamma k ≤ (1 + m'.mu k) / m'.gamma k :=
            div_le_div_of_nonneg_right (by linarith) hgam'_pos.le
          linarith
        have hgam'_lt : m'.gamma k < 2 * m.gamma k := by
          have g2 : m'.gamma k = m.lam k + m'.mu k := by rw [← hlam_eq]; rfl
          have h1 : m'.mu k < m'.gamma k / 2 := by
            have := (div_lt_iff₀ hgam'_pos).mp hmu'_lt
            linarith
          have h2 : m.lam k ≤ m.gamma k := m.lam_le_gamma k
          linarith
        calc (1 + m.mu k) / (2 * m.gamma k)
            ≤ (1 + m'.mu k) / (2 * m.gamma k) :=
              div_le_div_of_nonneg_right (by linarith) (by positivity)
          _ ≤ (1 + m'.mu k) / m'.gamma k :=
              div_le_div_of_nonneg_left (by linarith [m'.mu_nonneg k]) hgam'_pos hgam'_lt.le
      have hsum'_shift : Summable (fun j => (1 + m'.mu (N + j)) / m'.gamma (N + j)) := by
        simpa [Nat.add_comm] using (summable_nat_add_iff N).mpr hsum'
      have hsum_half : Summable (fun j => (1 + m.mu (N + j)) / (2 * m.gamma (N + j))) :=
        Summable.of_nonneg_of_le (fun j => div_nonneg (by linarith [m.mu_nonneg (N + j)])
          (mul_pos zero_lt_two (m.gamma_pos (N + j))).le)
          hdom hsum'_shift
      have hsum_shift : Summable (fun j => (1 + m.mu (N + j)) / m.gamma (N + j)) := by
        have h2 := hsum_half.mul_left 2
        refine h2.congr fun j => ?_
        field_simp [(m.gamma_pos (N + j)).ne']
      exact hne ((summable_nat_add_iff N).mp (by simpa [Nat.add_comm] using hsum_shift))
    have hlam_ne : m'.lam k_star ≠ m.lam k_star := by
      simp only [m', buildModel, ↓reduceIte]
      linarith [mul_pos hs.1 hmu_pos]
    have hS_eq : S m' k0 T = S m k0 T := by
      unfold S; congr 1; exact funext hq_match
    refine ⟨hne', hlam_ne, hq_match, hS_eq, fun k => ?_⟩
    unfold p; rw [hq_match k, hS_eq]
  · intro s₁ hs₁ s₂ hs₂ hne_s
    simp only [fam, dif_pos hs₁, dif_pos hs₂, buildModel, ↓reduceIte]
    intro heq
    have hmul : s₁ * m.mu k_star = s₂ * m.mu k_star := by linarith
    exact hne_s (mul_right_cancel₀ hmu_pos.ne' hmul)

/-! ## Section 4: Theorem 2 — Single-Allele Two-Age Global Uniqueness & Gauge -/

/-- Theorem 2(a) (Conditioned-Only Exact Gauge Characterization):
For ANY `k0` and ANY `0 < T₁ < T₂`, two models produce identical conditioned survivor
distributions `(p_{k0, T₁}, p_{k0, T₂})` if and only if they have identical expansion rates
`λ_k` and differ only by a constant shift `μ'_k = μ_k + c` for all `k ≥ k0`. -/
theorem theorem2a_conditioned_gauge (m₁ m₂ : Model) (k0 : ℕ) {T₁ T₂ : ℝ}
    (hT₁ : 0 < T₁) (hT₁₂ : T₁ < T₂) :
    (∀ k, k0 ≤ k → p m₁ k0 T₁ k = p m₂ k0 T₁ k ∧ p m₁ k0 T₂ k = p m₂ k0 T₂ k) ↔
    (∃ c : ℝ, ∀ k, k0 ≤ k → m₂.lam k = m₁.lam k ∧ m₂.mu k = m₁.mu k + c) := by
  have hT₂ : 0 < T₂ := lt_trans hT₁ hT₁₂
  constructor
  · intro hp
    let c : ℝ := m₂.gamma k0 - m₁.gamma k0
    -- Establish S₂(T_j) = exp(-c T_j) S₁(T_j) and hence q₂(k, T_j) = exp(-c T_j) q₁(k, T_j)
    have hS_ratio : ∀ T, 0 < T → p m₁ k0 T k0 = p m₂ k0 T k0 →
        S m₂ k0 T = Real.exp (-c * T) * S m₁ k0 T := by
      intro T hT hp0
      have h1 := q_eq_S_mul_p m₁ k0 k0 hT.le
      have h2 := q_eq_S_mul_p m₂ k0 k0 hT.le
      rw [q_self] at h1
      rw [q_self] at h2
      have hrat : expKernel (m₂.gamma k0) T = Real.exp (-c * T) * expKernel (m₁.gamma k0) T := by
        simp only [expKernel, ← Real.exp_add]; congr 1; dsimp only [c]; ring
      rw [hrat, h1, ← hp0] at h2
      have hp0_ne : p m₁ k0 T k0 ≠ 0 := (p_pos m₁ le_rfl hT).ne'
      exact mul_right_cancel₀ hp0_ne (by linarith)
    have hS1 : S m₂ k0 T₁ = Real.exp (-c * T₁) * S m₁ k0 T₁ := hS_ratio T₁ hT₁ (hp k0 le_rfl).1
    have hS2 : S m₂ k0 T₂ = Real.exp (-c * T₂) * S m₁ k0 T₂ := hS_ratio T₂ hT₂ (hp k0 le_rfl).2
    have hq_match1 : ∀ k, k0 ≤ k → q m₂ k0 k T₁ = Real.exp (-c * T₁) * q m₁ k0 k T₁ := fun k hk => by
      rw [q_eq_S_mul_p m₂ k0 k hT₁.le, q_eq_S_mul_p m₁ k0 k hT₁.le, hS1, ← (hp k hk).1]; ring
    have hq_match2 : ∀ k, k0 ≤ k → q m₂ k0 k T₂ = Real.exp (-c * T₂) * q m₁ k0 k T₂ := fun k hk => by
      rw [q_eq_S_mul_p m₂ k0 k hT₂.le, q_eq_S_mul_p m₁ k0 k hT₂.le, hS2, ← (hp k hk).2]; ring
    -- Induction on n: m₂.gamma (k0 + n) = m₁.gamma (k0 + n) + c and q₂ = exp(-c t) q₁
    have hind : ∀ n, m₂.gamma (k0 + n) = m₁.gamma (k0 + n) + c ∧
        (∀ t, q m₂ k0 (k0 + n) t = Real.exp (-c * t) * q m₁ k0 (k0 + n) t) ∧
        (∀ j, j < n → m₂.lam (k0 + j) = m₁.lam (k0 + j)) := by
      intro n
      induction n with
      | zero =>
        rw [add_zero]
        refine ⟨by dsimp only [c]; ring, fun t => ?_, fun j hj => absurd hj (Nat.not_lt_zero j)⟩
        rw [q_self, q_self]; simp only [expKernel, ← Real.exp_add]; congr 1; dsimp only [c]; ring
      | succ n ih =>
        have hidx : k0 + (n + 1) = (k0 + n) + 1 := by omega
        rw [hidx]
        have hq2_formula : ∀ t, q m₂ k0 (k0 + n + 1) t =
            m₂.lam (k0 + n) * Real.exp (-c * t) *
              Z (q m₁ k0 (k0 + n)) t (m₂.gamma (k0 + n + 1) - c) := fun t => by
          rw [q_succ m₂ (by omega) t]
          have hfn : q m₂ k0 (k0 + n) = fun s => Real.exp (-c * s) * q m₁ k0 (k0 + n) s := funext ih.2.1
          have hk : expKernel (m₂.gamma (k0 + n + 1)) =
              fun s => Real.exp (-c * s) * expKernel (m₂.gamma (k0 + n + 1) - c) s := by
            ext s; simp only [expKernel, ← Real.exp_add]; congr 1; ring
          rw [hfn, hk, ← conv_tilt (-c), ← Z_eq_conv]
          ring
        have hq1_formula : ∀ t, q m₁ k0 (k0 + n + 1) t =
            m₁.lam (k0 + n) * Z (q m₁ k0 (k0 + n)) t (m₁.gamma (k0 + n + 1)) := fun t => by
          rw [q_succ m₁ (by omega) t, Z_eq_conv]
        have hm1 := hq_match1 (k0 + n + 1) (by omega)
        have hm2 := hq_match2 (k0 + n + 1) (by omega)
        rw [hq2_formula T₁, hq1_formula T₁] at hm1
        rw [hq2_formula T₂, hq1_formula T₂] at hm2
        -- Cancel exp(-c T_j) > 0
        have heq1 : m₂.lam (k0 + n) * Z (q m₁ k0 (k0 + n)) T₁ (m₂.gamma (k0 + n + 1) - c) =
            m₁.lam (k0 + n) * Z (q m₁ k0 (k0 + n)) T₁ (m₁.gamma (k0 + n + 1)) :=
          mul_left_cancel₀ (Real.exp_pos (-c * T₁)).ne' (by linarith)
        have heq2 : m₂.lam (k0 + n) * Z (q m₁ k0 (k0 + n)) T₂ (m₂.gamma (k0 + n + 1) - c) =
            m₁.lam (k0 + n) * Z (q m₁ k0 (k0 + n)) T₂ (m₁.gamma (k0 + n + 1)) :=
          mul_left_cancel₀ (Real.exp_pos (-c * T₂)).ne' (by linarith)
        -- Take ratio T₂ / T₁ to eliminate λ_{k0+n}
        have hZ1_pos_a := Z_pos (q_continuous m₁ k0 (k0 + n)) (fun _ ht => q_pos m₁ (by omega) ht)
          (fun _ ht => q_nonneg m₁ k0 (k0 + n) ht) hT₁ (m₂.gamma (k0 + n + 1) - c)
        have hZ1_pos_b := Z_pos (q_continuous m₁ k0 (k0 + n)) (fun _ ht => q_pos m₁ (by omega) ht)
          (fun _ ht => q_nonneg m₁ k0 (k0 + n) ht) hT₁ (m₁.gamma (k0 + n + 1))
        have hrat : Z (q m₁ k0 (k0 + n)) T₂ (m₂.gamma (k0 + n + 1) - c) /
              Z (q m₁ k0 (k0 + n)) T₁ (m₂.gamma (k0 + n + 1) - c) =
            Z (q m₁ k0 (k0 + n)) T₂ (m₁.gamma (k0 + n + 1)) /
              Z (q m₁ k0 (k0 + n)) T₁ (m₁.gamma (k0 + n + 1)) := by
          rw [div_eq_div_iff hZ1_pos_a.ne' hZ1_pos_b.ne']
          have hmul : (m₂.lam (k0 + n) * Z (q m₁ k0 (k0 + n)) T₂ (m₂.gamma (k0 + n + 1) - c)) *
              (m₁.lam (k0 + n) * Z (q m₁ k0 (k0 + n)) T₁ (m₁.gamma (k0 + n + 1))) =
              (m₁.lam (k0 + n) * Z (q m₁ k0 (k0 + n)) T₂ (m₁.gamma (k0 + n + 1))) *
              (m₂.lam (k0 + n) * Z (q m₁ k0 (k0 + n)) T₁ (m₂.gamma (k0 + n + 1) - c)) := by
            rw [heq1, heq2]
          exact mul_left_cancel₀ (mul_pos (m₂.lam_pos (k0 + n)) (m₁.lam_pos (k0 + n))).ne' (by linarith)
        -- Apply Lemma 3 (Law A) on all of ℝ!
        have hgam_sub : m₂.gamma (k0 + n + 1) - c = m₁.gamma (k0 + n + 1) :=
          (lawA_q m₁ (by omega) hT₁ hT₁₂).2.injective hrat
        have hgam_s : m₂.gamma (k0 + n + 1) = m₁.gamma (k0 + n + 1) + c := by linarith
        rw [hgam_sub] at heq1
        have hlam_s : m₂.lam (k0 + n) = m₁.lam (k0 + n) :=
          mul_right_cancel₀ hZ1_pos_b.ne' heq1
        refine ⟨hgam_s, fun t => ?_, fun j hj => ?_⟩
        · rw [hq2_formula t, hq1_formula t, hgam_sub, hlam_s]; ring
        · rcases Nat.lt_succ_iff_lt_or_eq.mp hj with hlt | rfl
          · exact ih.2.2 j hlt
          · exact hlam_s
    refine ⟨c, fun k hk => ?_⟩
    obtain ⟨n, rfl⟩ : ∃ n, k = k0 + n := ⟨k - k0, by omega⟩
    have hlam_eq : m₂.lam (k0 + n) = m₁.lam (k0 + n) := (hind (n + 1)).2.2 n (Nat.lt_succ_self n)
    have hgam_eq : m₂.gamma (k0 + n) = m₁.gamma (k0 + n) + c := (hind n).1
    have hmu_eq : m₂.mu (k0 + n) = m₁.mu (k0 + n) + c := by
      have g1 : m₁.gamma (k0 + n) = m₁.lam (k0 + n) + m₁.mu (k0 + n) := rfl
      have g2 : m₂.gamma (k0 + n) = m₂.lam (k0 + n) + m₂.mu (k0 + n) := rfl
      linarith
    exact ⟨hlam_eq, hmu_eq⟩
  · rintro ⟨c, hc⟩ k _
    have hlam : ∀ j, k0 ≤ j → m₂.lam j = m₁.lam j := fun j hj => (hc j hj).1
    have hgam : ∀ j, k0 ≤ j → m₂.gamma j = m₁.gamma j + c := fun j hj => by
      have g1 : m₁.gamma j = m₁.lam j + m₁.mu j := rfl
      have g2 : m₂.gamma j = m₂.lam j + m₂.mu j := rfl
      linarith [(hc j hj).1, (hc j hj).2]
    exact ⟨(p_shift hlam hgam T₁ k).symm, (p_shift hlam hgam T₂ k).symm⟩

/-- Corollary of Theorem 2(a): Conditioned survivor histograms at two ages uniquely identify
all expansion rates `λ_k` and all relative death hazards `μ_k - μ_{k0}`. -/
theorem theorem2a_expansion_and_relative_death_unique {m₁ m₂ : Model} {k0 : ℕ} {T₁ T₂ : ℝ}
    (hT₁ : 0 < T₁) (hT₁₂ : T₁ < T₂)
    (hp : ∀ k, k0 ≤ k → p m₁ k0 T₁ k = p m₂ k0 T₁ k ∧ p m₁ k0 T₂ k = p m₂ k0 T₂ k) :
    ∀ k, k0 ≤ k → m₁.lam k = m₂.lam k ∧ m₁.mu k - m₁.mu k0 = m₂.mu k - m₂.mu k0 := by
  obtain ⟨c, hc⟩ := (theorem2a_conditioned_gauge m₁ m₂ k0 hT₁ hT₁₂).mp hp
  intro k hk
  refine ⟨(hc k hk).1.symm, ?_⟩
  linarith [(hc k hk).2, (hc k0 le_rfl).2]

/-- Theorem 2(b) (Single-Survival-Count Global Injectivity):
Adding ANY single absolute survival fraction `S_{k1}(T₃)` (`k₁ ≥ k₀, T₃ > 0`) to the
two-age conditioned histograms `(p_{k0, T₁}, p_{k0, T₂})` renders the forward map
globally injective on ALL of `Model` (including confluent `γ_i = γ_j` and boundary `μ_k = 0`). -/
theorem theorem2b_single_survival_global_injectivity {m₁ m₂ : Model} {k0 k₁ : ℕ} {T₁ T₂ T₃ : ℝ}
    (hT₁ : 0 < T₁) (hT₁₂ : T₁ < T₂) (hk₁ : k0 ≤ k₁) (hT₃ : 0 < T₃)
    (hp₁ : ∀ k, k0 ≤ k → p m₁ k0 T₁ k = p m₂ k0 T₁ k)
    (hp₂ : ∀ k, k0 ≤ k → p m₁ k0 T₂ k = p m₂ k0 T₂ k)
    (hS : S m₁ k₁ T₃ = S m₂ k₁ T₃) :
    ∀ k, k0 ≤ k → m₁.lam k = m₂.lam k ∧ m₁.mu k = m₂.mu k := by
  obtain ⟨c, hc⟩ := (theorem2a_conditioned_gauge m₁ m₂ k0 hT₁ hT₁₂).mp fun k hk => ⟨hp₁ k hk, hp₂ k hk⟩
  have hS_sc := S_shift (k0 := k₁) (c := c) (fun j hj => (hc j (le_trans hk₁ hj)).1)
    (fun j hj => by
      have g1 : m₁.gamma j = m₁.lam j + m₁.mu j := rfl
      have g2 : m₂.gamma j = m₂.lam j + m₂.mu j := rfl
      linarith [(hc j (le_trans hk₁ hj)).1, (hc j (le_trans hk₁ hj)).2]) T₃
  rw [← hS] at hS_sc
  have hexp1 : Real.exp (-c * T₃) = 1 :=
    mul_right_cancel₀ (S_pos m₁ k₁ hT₃.le).ne' (by linarith)
  have hc0 : c = 0 := by
    have h0 : -c * T₃ = 0 := Real.exp_injective (by simpa using hexp1)
    nlinarith
  intro k hk
  refine ⟨(hc k hk).1.symm, ?_⟩
  linarith [(hc k hk).2]

/-- Theorem 2 (Unconditioned Two-Age Global Uniqueness):
Matching unconditioned masses `q_{k0, k}(T₁)` and `q_{k0, k}(T₂)` for all `k ≥ k0`
at any two distinct ages `0 < T₁ < T₂` uniquely determines all `(λ_k, μ_k)_{k ≥ k0}`. -/
theorem theorem2_unconditioned_global_uniqueness {m₁ m₂ : Model} {k0 : ℕ} {T₁ T₂ : ℝ}
    (hT₁ : 0 < T₁) (hT₁₂ : T₁ < T₂)
    (hq₁ : ∀ k, k0 ≤ k → q m₁ k0 k T₁ = q m₂ k0 k T₁)
    (hq₂ : ∀ k, k0 ≤ k → q m₁ k0 k T₂ = q m₂ k0 k T₂) :
    ∀ k, k0 ≤ k → m₁.lam k = m₂.lam k ∧ m₁.mu k = m₂.mu k := by
  have hS1 : S m₁ k0 T₁ = S m₂ k0 T₁ := by
    rw [S_eq_tsum_shift m₁ k0 hT₁.le, S_eq_tsum_shift m₂ k0 hT₁.le]
    congr 1; ext j; exact hq₁ (k0 + j) (by omega)
  have hS2 : S m₁ k0 T₂ = S m₂ k0 T₂ := by
    rw [S_eq_tsum_shift m₁ k0 (lt_trans hT₁ hT₁₂).le, S_eq_tsum_shift m₂ k0 (lt_trans hT₁ hT₁₂).le]
    congr 1; ext j; exact hq₂ (k0 + j) (by omega)
  refine theorem2b_single_survival_global_injectivity hT₁ hT₁₂ le_rfl hT₁ ?_ ?_ hS1
  · intro k hk; unfold p; rw [hq₁ k hk, hS1]
  · intro k hk; unfold p; rw [hq₂ k hk, hS2]

/-- Theorem 2(c) (Closed-Form Algebraic Recovery of Unobserved `S_{k0}(T₂)`):
`S_{k0}(T₂) = (S_{k0}(T₁) * p_{k0, T₁}(k₀)) ^ (T₂ / T₁) / p_{k0, T₂}(k₀)`. -/
theorem theorem2c_survival_recovery (m : Model) (k0 : ℕ) {T₁ T₂ : ℝ} (hT₁ : 0 < T₁) (hT₂ : 0 < T₂) :
    S m k0 T₂ = (S m k0 T₁ * p m k0 T₁ k0) ^ (T₂ / T₁) / p m k0 T₂ k0 := by
  rw [← q_eq_S_mul_p m k0 k0 hT₁.le, q_self]
  unfold expKernel
  rw [← Real.exp_mul]
  have hpow : -m.gamma k0 * T₁ * (T₂ / T₁) = -m.gamma k0 * T₂ := by
    field_simp [hT₁.ne']
  rw [hpow]
  have h2 := q_eq_S_mul_p m k0 k0 hT₂.le
  rw [q_self] at h2
  unfold expKernel at h2
  rw [h2, mul_div_cancel_right₀ _ (p_pos m le_rfl hT₂).ne']

/-! ## Section 5: Theorem 3 & Corollary 3.1 — Multi-Allele Cohort Classification & HD Cohort Paradox -/

/-- Theorem 3(a) (Type-2 Seed — Adjacent Alleles with Non-Decreasing Ages `T₁ ≤ T₂`):
Full snapshots at `(k0, T₁)` and `(k0 + 1, T₂)` with `0 < T₁ ≤ T₂` globally uniquely
identify all `(λ_k, μ_k)` for `k ≥ k0` (even at the same age `T₁ = T₂`!). -/
theorem theorem3a_adjacent_nondecreasing {m₁ m₂ : Model} {k0 : ℕ} {T₁ T₂ : ℝ}
    (hT₁ : 0 < T₁) (hT₁₂ : T₁ ≤ T₂)
    (hq₁ : ∀ k, k0 ≤ k → q m₁ k0 k T₁ = q m₂ k0 k T₁)
    (hq₂ : ∀ k, k0 + 1 ≤ k → q m₁ (k0 + 1) k T₂ = q m₂ (k0 + 1) k T₂) :
    ∀ k, k0 ≤ k → m₁.lam k = m₂.lam k ∧ m₁.mu k = m₂.mu k := by
  have hT₂ : 0 < T₂ := lt_of_lt_of_le hT₁ hT₁₂
  -- Base: γ_{k0}, γ_{k0+1}, and λ_{k0}
  have hgam0 : m₁.gamma k0 = m₂.gamma k0 := by
    have h0 := hq₁ k0 le_rfl
    rw [q_self, q_self] at h0
    unfold expKernel at h0
    have hinj := Real.exp_injective h0
    nlinarith
  have hgam1 : m₁.gamma (k0 + 1) = m₂.gamma (k0 + 1) := by
    have h1 := hq₂ (k0 + 1) le_rfl
    rw [q_self, q_self] at h1
    unfold expKernel at h1
    have hinj := Real.exp_injective h1
    nlinarith
  have hlam0 : m₁.lam k0 = m₂.lam k0 := by
    have h := hq₁ (k0 + 1) (by omega)
    rw [q_succ m₁ le_rfl, q_succ m₂ le_rfl] at h
    have hfn : q m₁ k0 k0 = q m₂ k0 k0 := by ext s; rw [q_self, q_self, hgam0]
    rw [hfn, hgam1] at h
    have hpos : 0 < conv (q m₂ k0 k0) (expKernel (m₂.gamma (k0 + 1))) T₁ :=
      conv_pos (q_continuous m₂ k0 k0) (expKernel_continuous _)
        (fun _ ht => q_pos m₂ le_rfl ht) (fun _ _ => expKernel_pos _ _)
        (fun _ ht => q_nonneg m₂ k0 k0 ht) (fun _ _ => (expKernel_pos _ _).le) hT₁
    exact mul_right_cancel₀ hpos.ne' h
  -- Induction for k = k0 + 1 + n: recover γ_{k0 + 1 + n} and λ_{k0 + n}
  have hind : ∀ n, m₁.gamma (k0 + 1 + n) = m₂.gamma (k0 + 1 + n) ∧
      m₁.lam (k0 + n) = m₂.lam (k0 + n) ∧
      (∀ t, q m₁ k0 (k0 + 1 + n) t = q m₂ k0 (k0 + 1 + n) t) ∧
      (∀ t, q m₁ (k0 + 1) (k0 + 1 + n) t = q m₂ (k0 + 1) (k0 + 1 + n) t) := by
    intro n
    induction n with
    | zero =>
      refine ⟨by simpa using hgam1, by simpa using hlam0, fun t => ?_, fun t => ?_⟩
      · rw [add_zero, q_succ m₁ le_rfl, q_succ m₂ le_rfl, hlam0, hgam1]
        have hfn : q m₁ k0 k0 = q m₂ k0 k0 := by ext s; rw [q_self, q_self, hgam0]
        rw [hfn]
      · rw [add_zero, q_self, q_self, hgam1]
    | succ n ih =>
      have hidx : k0 + 1 + (n + 1) = (k0 + 1 + n) + 1 := by omega
      rw [hidx]
      have hq1_eq := hq₁ (k0 + 1 + n + 1) (by omega)
      have hq2_eq := hq₂ (k0 + 1 + n + 1) (by omega)
      rw [q_succ m₁ (by omega), q_succ m₂ (by omega), ← Z_eq_conv, ← Z_eq_conv] at hq1_eq
      rw [q_succ m₁ (by omega), q_succ m₂ (by omega), ← Z_eq_conv, ← Z_eq_conv] at hq2_eq
      have hfn0 : q m₁ k0 (k0 + 1 + n) = q m₂ k0 (k0 + 1 + n) := funext ih.2.2.1
      have hfn1 : q m₁ (k0 + 1) (k0 + 1 + n) = q m₂ (k0 + 1) (k0 + 1 + n) := funext ih.2.2.2
      rw [← hfn0] at hq1_eq
      rw [← hfn1] at hq2_eq
      -- Ratio eliminates λ_{k0 + 1 + n}
      have hZ1_a := Z_pos (q_continuous m₁ (k0 + 1) (k0 + 1 + n))
        (fun _ ht => q_pos m₁ (by omega) ht) (fun _ ht => q_nonneg m₁ (k0 + 1) _ ht) hT₂ (m₁.gamma (k0 + 1 + n + 1))
      have hZ1_b := Z_pos (q_continuous m₁ (k0 + 1) (k0 + 1 + n))
        (fun _ ht => q_pos m₁ (by omega) ht) (fun _ ht => q_nonneg m₁ (k0 + 1) _ ht) hT₂ (m₂.gamma (k0 + 1 + n + 1))
      have hrat : Z (q m₁ k0 (k0 + 1 + n)) T₁ (m₁.gamma (k0 + 1 + n + 1)) /
            Z (q m₁ (k0 + 1) (k0 + 1 + n)) T₂ (m₁.gamma (k0 + 1 + n + 1)) =
          Z (q m₁ k0 (k0 + 1 + n)) T₁ (m₂.gamma (k0 + 1 + n + 1)) /
            Z (q m₁ (k0 + 1) (k0 + 1 + n)) T₂ (m₂.gamma (k0 + 1 + n + 1)) := by
        rw [div_eq_div_iff hZ1_a.ne' hZ1_b.ne']
        have hmul : (m₁.lam (k0 + 1 + n) * Z (q m₁ k0 (k0 + 1 + n)) T₁ (m₁.gamma (k0 + 1 + n + 1))) *
            (m₂.lam (k0 + 1 + n) * Z (q m₁ (k0 + 1) (k0 + 1 + n)) T₂ (m₂.gamma (k0 + 1 + n + 1))) =
            (m₂.lam (k0 + 1 + n) * Z (q m₁ k0 (k0 + 1 + n)) T₁ (m₂.gamma (k0 + 1 + n + 1))) *
            (m₁.lam (k0 + 1 + n) * Z (q m₁ (k0 + 1) (k0 + 1 + n)) T₂ (m₁.gamma (k0 + 1 + n + 1))) := by
          rw [hq1_eq, hq2_eq]
        exact mul_left_cancel₀ (mul_pos (m₁.lam_pos _) (m₂.lam_pos _)).ne' (by linarith)
      -- Law B (allele ordering) forces γ_{k0 + 1 + n + 1} equal!
      have hgam_s : m₁.gamma (k0 + 1 + n + 1) = m₂.gamma (k0 + 1 + n + 1) :=
        (lawB_q m₁ (by omega) (by omega) hT₁ hT₁₂).2.injective hrat
      rw [hgam_s] at hq2_eq
      have hlam_s : m₁.lam (k0 + 1 + n) = m₂.lam (k0 + 1 + n) :=
        mul_right_cancel₀ hZ1_b.ne' hq2_eq
      have hidx_lam : k0 + (n + 1) = k0 + 1 + n := by omega
      refine ⟨hgam_s, by rwa [hidx_lam], fun t => ?_, fun t => ?_⟩
      · rw [q_succ m₁ (by omega), q_succ m₂ (by omega), hfn0, hlam_s, hgam_s]
      · rw [q_succ m₁ (by omega), q_succ m₂ (by omega), hfn1, hlam_s, hgam_s]
  intro k hk
  obtain ⟨n, rfl⟩ : ∃ n, k = k0 + n := ⟨k - k0, by omega⟩
  have hlam_eq : m₁.lam (k0 + n) = m₂.lam (k0 + n) := (hind n).2.1
  have hgam_eq : m₁.gamma (k0 + n) = m₂.gamma (k0 + n) := by
    cases n with
    | zero => simpa using hgam0
    | succ n' =>
      have hidx : k0 + (n' + 1) = k0 + 1 + n' := by omega
      rw [hidx]; exact (hind n').1
  have hmu_eq : m₁.mu (k0 + n) = m₂.mu (k0 + n) := by
    have g1 : m₁.gamma (k0 + n) = m₁.lam (k0 + n) + m₁.mu (k0 + n) := rfl
    have g2 : m₂.gamma (k0 + n) = m₂.lam (k0 + n) + m₂.mu (k0 + n) := rfl
    linarith
  exact ⟨hlam_eq, hmu_eq⟩

/-- Theorem 3(a) backward Gap-1 recovery: knowing `(λ, μ)` on `k ≥ a + 1` plus a single
snapshot at `(a, T)` uniquely determines `(λ_a, μ_a)`. -/
theorem backward_gap1_recovery {m₁ m₂ : Model} {a : ℕ} {T : ℝ} (hT : 0 < T)
    (htail : ∀ k, a + 1 ≤ k → m₁.lam k = m₂.lam k ∧ m₁.mu k = m₂.mu k)
    (hq0 : q m₁ a a T = q m₂ a a T) (hq1 : q m₁ a (a + 1) T = q m₂ a (a + 1) T) :
    ∀ k, a ≤ k → m₁.lam k = m₂.lam k ∧ m₁.mu k = m₂.mu k := by
  have hgam_a : m₁.gamma a = m₂.gamma a := by
    rw [q_self, q_self] at hq0; unfold expKernel at hq0
    have := Real.exp_injective hq0; nlinarith
  have hgam_a1 : m₁.gamma (a + 1) = m₂.gamma (a + 1) := by
    have := htail (a + 1) le_rfl
    have g1 : m₁.gamma (a + 1) = m₁.lam (a + 1) + m₁.mu (a + 1) := rfl
    have g2 : m₂.gamma (a + 1) = m₂.lam (a + 1) + m₂.mu (a + 1) := rfl
    linarith
  have hlam_a : m₁.lam a = m₂.lam a := by
    rw [q_succ m₁ le_rfl, q_succ m₂ le_rfl] at hq1
    have hfn : q m₁ a a = q m₂ a a := by ext s; rw [q_self, q_self, hgam_a]
    rw [hfn, hgam_a1] at hq1
    have hpos := conv_pos (q_continuous m₂ a a) (expKernel_continuous (m₂.gamma (a + 1)))
      (fun _ ht => q_pos m₂ le_rfl ht) (fun _ _ => expKernel_pos (m₂.gamma (a + 1)) _)
      (fun _ ht => q_nonneg m₂ a a ht) (fun _ _ => (expKernel_pos (m₂.gamma (a + 1)) _).le) hT
    exact mul_right_cancel₀ hpos.ne' hq1
  have hmu_a : m₁.mu a = m₂.mu a := by
    have g1 : m₁.gamma a = m₁.lam a + m₁.mu a := rfl
    have g2 : m₂.gamma a = m₂.lam a + m₂.mu a := rfl
    linarith
  intro k hk
  rcases eq_or_lt_of_le hk with rfl | hlt
  · exact ⟨hlam_a, hmu_a⟩
  · exact htail k hlt

/-- Theorem 3(a) backward Gap-2 recovery: knowing `(λ, μ)` on `k ≥ a + 2` plus a single
snapshot at `(a, T)` uniquely determines `(λ_k, μ_k)` for all `k ≥ a`! -/
theorem backward_gap2_recovery {m₁ m₂ : Model} {a : ℕ} {T : ℝ} (hT : 0 < T)
    (htail : ∀ k, a + 2 ≤ k → m₁.lam k = m₂.lam k ∧ m₁.mu k = m₂.mu k)
    (hq : ∀ k, a ≤ k → q m₁ a k T = q m₂ a k T) :
    ∀ k, a ≤ k → m₁.lam k = m₂.lam k ∧ m₁.mu k = m₂.mu k := by
  have hgam_a : m₁.gamma a = m₂.gamma a := by
    have h0 := hq a le_rfl; rw [q_self, q_self] at h0; unfold expKernel at h0
    have := Real.exp_injective h0; nlinarith
  have hgam_tail : ∀ k, a + 2 ≤ k → m₁.gamma k = m₂.gamma k := fun k hk => by
    have := htail k hk
    have g1 : m₁.gamma k = m₁.lam k + m₁.mu k := rfl
    have g2 : m₂.gamma k = m₂.lam k + m₂.mu k := rfl
    linarith
  let γa := m₁.gamma a
  let γ2 := m₁.gamma (a + 2)
  let γ3 := m₁.gamma (a + 3)
  let h₀ : ℝ → ℝ := conv (expKernel γa) (expKernel γ2)
  let h₁ : ℝ → ℝ := conv h₀ (expKernel γ3)
  have hh0_cont : Continuous h₀ := continuous_conv_expKernel (expKernel_continuous γa) γ2
  have hh1_cont : Continuous h₁ := continuous_conv_expKernel hh0_cont γ3
  have hh0_pos : ∀ t, 0 < t → 0 < h₀ t := fun t ht =>
    conv_pos (expKernel_continuous γa) (expKernel_continuous γ2)
      (fun _ _ => expKernel_pos _ _) (fun _ _ => expKernel_pos _ _)
      (fun _ _ => (expKernel_pos _ _).le) (fun _ _ => (expKernel_pos _ _).le) ht
  have hh0_nn : ∀ t, 0 ≤ t → 0 ≤ h₀ t := fun t ht =>
    conv_nonneg (fun _ _ => (expKernel_pos _ _).le) (fun _ _ => (expKernel_pos _ _).le) ht
  have hh1_pos : ∀ t, 0 < t → 0 < h₁ t := fun t ht =>
    conv_pos hh0_cont (expKernel_continuous γ3) hh0_pos (fun _ _ => expKernel_pos _ _)
      hh0_nn (fun _ _ => (expKernel_pos _ _).le) ht
  have hh1_nn : ∀ t, 0 ≤ t → 0 ≤ h₁ t := fun t ht =>
    conv_nonneg hh0_nn (fun _ _ => (expKernel_pos _ _).le) ht
  -- h₀ is log-concave by Lemma 2, so h₁/h₀ is strictly increasing on (0, ∞)
  have hh0_lc := (conv_expKernel_strictLogConcave (expKernel_continuous γa)
    (continuous_const.mul (expKernel_continuous γa)) (hasDerivAt_expKernel γa)
    (fun _ _ => expKernel_pos _ _) (expKernel_pos γa 0).le
    (fun x _ y _ _ => by
      dsimp only [Pi.mul_apply]
      rw [mul_div_cancel_right₀ _ (expKernel_pos γa x).ne',
          mul_div_cancel_right₀ _ (expKernel_pos γa y).ne'])
    (Or.inl (expKernel_pos γa 0)) γ2).2
  have hh10_mono : StrictMonoOn (fun t => h₁ t / h₀ t) (Ioi 0) :=
    conv_expKernel_ratio_strictMono hh0_cont (hasDerivAt_conv_expKernel (expKernel_continuous γa) γ2)
      hh0_pos hh0_nn hh0_lc.antitoneOn γ3
  -- Hence meanRes h₁ T γ < meanRes h₀ T γ and γ ↦ Z h₁ T γ / Z h₀ T γ is strictly increasing
  have hmlr_h : ∀ u v, 0 < u → u < v → v < T → h₀ (T - u) * h₁ (T - v) < h₀ (T - v) * h₁ (T - u) := by
    intro u v _ huv hv
    have hlt := hh10_mono (show 0 < T - v by linarith) (show 0 < T - u by linarith) (by linarith)
    have := (div_lt_div_iff₀ (hh0_pos _ (by linarith)) (hh0_pos _ (by linarith))).mp hlt
    linarith
  have hmean_lt : ∀ γ, meanRes h₁ T γ < meanRes h₀ T γ := fun γ =>
    meanRes_lt_of_mlr hh1_cont hh0_cont hh1_pos hh1_nn hh0_pos hh0_nn hT le_rfl
      (fun u v hu huv hv => (hmlr_h u v hu huv hv).le) (Or.inr hmlr_h) γ
  have hZratio_mono : StrictMono (fun γ => Z h₁ T γ / Z h₀ T γ) := by
    refine strictMono_of_deriv_pos fun γ => ?_
    rw [(hasDerivAt_Z_ratio hh0_cont hh1_cont hh0_pos hh0_nn hh1_pos hh1_nn hT hT γ).deriv]
    exact mul_pos (div_pos (Z_pos hh1_cont hh1_pos hh1_nn hT γ) (Z_pos hh0_cont hh0_pos hh0_nn hT γ))
      (sub_pos.mpr (hmean_lt γ))
  -- Express q m a (a+2) and q m a (a+3) via Z h₀ and Z h₁ using conv_expKernel_comm
  have hq_a2 : ∀ m : Model, m.gamma a = γa → m.gamma (a + 2) = γ2 → ∀ t,
      q m a (a + 2) t = m.lam a * m.lam (a + 1) * Z h₀ t (m.gamma (a + 1)) := by
    intro m ha0 ha2 t
    rw [q_succ m (by omega) t, Z_eq_conv]
    have hfn : q m a (a + 1) = fun s => m.lam a * conv (expKernel γa) (expKernel (m.gamma (a + 1))) s := by
      ext s; rw [q_succ m le_rfl s]
      have h0 : q m a a = expKernel γa := by ext x; rw [q_self, ha0]
      rw [h0]
    rw [hfn, conv_const_mul_left, ha2, conv_expKernel_comm (expKernel_continuous γa)]
    dsimp only [h₀]; ring
  have hq_a3 : ∀ m : Model, m.gamma a = γa → m.gamma (a + 2) = γ2 → m.gamma (a + 3) = γ3 → ∀ t,
      q m a (a + 3) t = m.lam a * m.lam (a + 1) * m.lam (a + 2) * Z h₁ t (m.gamma (a + 1)) := by
    intro m ha0 ha2 ha3 t
    rw [q_succ m (by omega) t, Z_eq_conv]
    have hfn : q m a (a + 2) = fun s => (m.lam a * m.lam (a + 1)) * conv h₀ (expKernel (m.gamma (a + 1))) s := by
      ext s; rw [hq_a2 m ha0 ha2 s, Z_eq_conv]
    rw [hfn, conv_const_mul_left, ha3, conv_expKernel_comm hh0_cont]
    dsimp only [h₁]; ring
  have heq2 := hq (a + 2) (by omega)
  have heq3 := hq (a + 3) (by omega)
  rw [hq_a2 m₁ rfl rfl T, hq_a2 m₂ hgam_a.symm (hgam_tail (a + 2) le_rfl).symm T] at heq2
  rw [hq_a3 m₁ rfl rfl rfl T,
      hq_a3 m₂ hgam_a.symm (hgam_tail (a + 2) le_rfl).symm (hgam_tail (a + 3) (by omega)).symm T] at heq3
  have hlam2 : m₁.lam (a + 2) = m₂.lam (a + 2) := (htail (a + 2) le_rfl).1
  rw [← hlam2] at heq3
  have hZ0_1 := Z_pos hh0_cont hh0_pos hh0_nn hT (m₁.gamma (a + 1))
  have hZ0_2 := Z_pos hh0_cont hh0_pos hh0_nn hT (m₂.gamma (a + 1))
  have hrat : Z h₁ T (m₁.gamma (a + 1)) / Z h₀ T (m₁.gamma (a + 1)) =
      Z h₁ T (m₂.gamma (a + 1)) / Z h₀ T (m₂.gamma (a + 1)) := by
    rw [div_eq_div_iff hZ0_1.ne' hZ0_2.ne']
    have hprod_pos : 0 < (m₁.lam a * m₁.lam (a + 1)) * (m₂.lam a * m₂.lam (a + 1)) * m₁.lam (a + 2) :=
      mul_pos (mul_pos (mul_pos (m₁.lam_pos _) (m₁.lam_pos _)) (mul_pos (m₂.lam_pos _) (m₂.lam_pos _)))
        (m₁.lam_pos _)
    have hmul : (m₁.lam a * m₁.lam (a + 1) * m₁.lam (a + 2) * Z h₁ T (m₁.gamma (a + 1))) *
        (m₂.lam a * m₂.lam (a + 1) * Z h₀ T (m₂.gamma (a + 1))) =
        (m₂.lam a * m₂.lam (a + 1) * m₁.lam (a + 2) * Z h₁ T (m₂.gamma (a + 1))) *
        (m₁.lam a * m₁.lam (a + 1) * Z h₀ T (m₁.gamma (a + 1))) := by
      rw [heq2, heq3]
    exact mul_left_cancel₀ hprod_pos.ne' (by linarith)
  have hgam_a1 : m₁.gamma (a + 1) = m₂.gamma (a + 1) := hZratio_mono.injective hrat
  -- Recover λ_a from q(a, a+1, T), then λ_{a+1} from q(a, a+2, T)
  have hlam_a : m₁.lam a = m₂.lam a := by
    have h1 := hq (a + 1) (by omega)
    rw [q_succ m₁ le_rfl, q_succ m₂ le_rfl] at h1
    have hfn : q m₁ a a = q m₂ a a := by ext s; rw [q_self, q_self, hgam_a]
    rw [hfn, hgam_a1] at h1
    have hpos := conv_pos (q_continuous m₂ a a) (expKernel_continuous (m₂.gamma (a + 1)))
      (fun _ ht => q_pos m₂ le_rfl ht) (fun _ _ => expKernel_pos (m₂.gamma (a + 1)) _)
      (fun _ ht => q_nonneg m₂ a a ht) (fun _ _ => (expKernel_pos (m₂.gamma (a + 1)) _).le) hT
    exact mul_right_cancel₀ hpos.ne' h1
  have hlam_a1 : m₁.lam (a + 1) = m₂.lam (a + 1) := by
    rw [hlam_a, hgam_a1] at heq2
    exact mul_left_cancel₀ (m₂.lam_pos a).ne' (mul_right_cancel₀ hZ0_2.ne' (by linarith))
  have hmu_a : m₁.mu a = m₂.mu a := by
    have g1 : m₁.gamma a = m₁.lam a + m₁.mu a := rfl
    have g2 : m₂.gamma a = m₂.lam a + m₂.mu a := rfl
    linarith
  have hmu_a1 : m₁.mu (a + 1) = m₂.mu (a + 1) := by
    have g1 : m₁.gamma (a + 1) = m₁.lam (a + 1) + m₁.mu (a + 1) := rfl
    have g2 : m₂.gamma (a + 1) = m₂.lam (a + 1) + m₂.mu (a + 1) := rfl
    linarith
  intro k hk
  by_cases h0 : k = a
  · subst h0; exact ⟨hlam_a, hmu_a⟩
  · by_cases h1 : k = a + 1
    · subst h1; exact ⟨hlam_a1, hmu_a1⟩
    · exact htail k (by omega)

/-- Theorem 3(a) (General Multi-Allele Sufficient Condition):
Given an ascending chain of observed alleles `a 0 < a 1 < ... < a s` with every gap
`a (i + 1) - a i ≤ 2`, if the top allele `a s` is a forward-identifying seed
(either Type 1: two ages at `a s`, or Type 2: adjacent `a s + 1` with non-decreasing age),
then full snapshots at these alleles globally uniquely identify `(λ_k, μ_k)` for ALL `k ≥ a 0`. -/
theorem theorem3a_general_seed_and_gaps {m₁ m₂ : Model} {s : ℕ}
    (a : Fin (s + 1) → ℕ) (T : Fin (s + 1) → ℝ)
    (hT_pos : ∀ i, 0 < T i)
    (hgap : ∀ i : Fin s, a i.castSucc < a i.succ ∧ a i.succ ≤ a i.castSucc + 2)
    (hmatch : ∀ i : Fin (s + 1), ∀ k, a i ≤ k → q m₁ (a i) k (T i) = q m₂ (a i) k (T i))
    (hseed :
      (∃ T' > T (Fin.last s), ∀ k, a (Fin.last s) ≤ k → q m₁ (a (Fin.last s)) k T' = q m₂ (a (Fin.last s)) k T') ∨
      (∃ T' ≥ T (Fin.last s), ∀ k, a (Fin.last s) + 1 ≤ k →
        q m₁ (a (Fin.last s) + 1) k T' = q m₂ (a (Fin.last s) + 1) k T')) :
    ∀ k, a 0 ≤ k → m₁.lam k = m₂.lam k ∧ m₁.mu k = m₂.mu k := by
  -- Forward recovery at a (Fin.last s)
  have htail_last : ∀ k, a (Fin.last s) ≤ k → m₁.lam k = m₂.lam k ∧ m₁.mu k = m₂.mu k := by
    rcases hseed with ⟨T', hT'_gt, hq'⟩ | ⟨T', hT'_ge, hq'⟩
    · exact theorem2_unconditioned_global_uniqueness (hT_pos (Fin.last s)) hT'_gt
        (hmatch (Fin.last s)) hq'
    · exact theorem3a_adjacent_nondecreasing (hT_pos (Fin.last s)) hT'_ge
        (hmatch (Fin.last s)) hq'
  -- Backward induction from Fin.last s down to 0
  have hback : ∀ d : ℕ, (hd : d ≤ s) →
      ∀ k, a ⟨s - d, by omega⟩ ≤ k → m₁.lam k = m₂.lam k ∧ m₁.mu k = m₂.mu k := by
    intro d
    induction d with
    | zero =>
      intro _ k hk
      exact htail_last k (by simpa [Fin.last] using hk)
    | succ d ih =>
      intro hd
      have hprev := ih (by omega)
      let idx : Fin s := ⟨s - (d + 1), by omega⟩
      have hcast : idx.castSucc = ⟨s - (d + 1), by omega⟩ := rfl
      have hsucc : idx.succ = ⟨s - d, by omega⟩ := by ext; simp [idx]; omega
      have hgap_i := hgap idx
      rw [hcast, hsucc] at hgap_i
      have hcases : a ⟨s - d, by omega⟩ = a ⟨s - (d + 1), by omega⟩ + 1 ∨
          a ⟨s - d, by omega⟩ = a ⟨s - (d + 1), by omega⟩ + 2 := by omega
      rcases hcases with h1 | h2
      · rw [h1] at hprev
        exact backward_gap1_recovery (hT_pos ⟨s - (d + 1), by omega⟩) hprev
          (hmatch ⟨s - (d + 1), by omega⟩ _ le_rfl)
          (hmatch ⟨s - (d + 1), by omega⟩ _ (by omega))
      · rw [h2] at hprev
        exact backward_gap2_recovery (hT_pos ⟨s - (d + 1), by omega⟩) hprev
          (hmatch ⟨s - (d + 1), by omega⟩)
  have h0 := hback s le_rfl
  simpa using h0

/-! ### Helper Machinery for Theorem 3(b1) (Huntington's Cohort Paradox) & Theorem 4(3) -/

/-- Iterated primitive operator `P w d t = ∫_0^t ((t - y)^d / d!) * w(y) dy`. -/
noncomputable def iterPrim (w : ℝ → ℝ) (d : ℕ) (t : ℝ) : ℝ :=
  ∫ y in (0 : ℝ)..t, ((t - y) ^ d / (d.factorial : ℝ)) * w y

lemma iterPrim_zero_val (w : ℝ → ℝ) (d : ℕ) : iterPrim w d 0 = 0 := by
  simp [iterPrim]

lemma iterPrim_zero_order (w : ℝ → ℝ) (t : ℝ) : iterPrim w 0 t = ∫ y in (0 : ℝ)..t, w y := by
  simp [iterPrim]

/-- Integration-by-parts recursion: `iterPrim w (d + 1) t = iterPrim (fun y => ∫_0^y w) d t`. -/
lemma iterPrim_succ_eq {w : ℝ → ℝ} (hw : Continuous w) (d : ℕ) (t : ℝ) :
    iterPrim w (d + 1) t = iterPrim (fun y => ∫ z in (0 : ℝ)..y, w z) d t := by
  let W : ℝ → ℝ := fun y => ∫ z in (0 : ℝ)..y, w z
  have hW_deriv : ∀ y, HasDerivAt W (w y) y := fun y =>
    intervalIntegral.integral_hasDerivAt_right (hw.intervalIntegrable 0 y)
      (hw.stronglyMeasurableAtFilter volume (𝓝 y)) hw.continuousAt
  have hW_cont : Continuous W := continuous_iff_continuousAt.mpr fun y => (hW_deriv y).continuousAt
  have hu_deriv : ∀ y ∈ Set.uIcc (0 : ℝ) t,
      HasDerivAt (fun x => (t - x) ^ (d + 1) / ((d + 1).factorial : ℝ))
        (-((t - y) ^ d / (d.factorial : ℝ))) y := fun y _ => by
    have h1 : HasDerivAt (fun x : ℝ => t - x) (-1) y :=
      ((hasDerivAt_const y t).sub (hasDerivAt_id y)).congr_deriv (by ring)
    have h2 : HasDerivAt (fun x => (t - x) ^ (d + 1))
        (((d + 1 : ℕ) : ℝ) * (t - y) ^ d * (-1)) y := h1.pow (d + 1)
    refine (h2.div_const ((d + 1).factorial : ℝ)).congr_deriv ?_
    have hfac : ((d + 1).factorial : ℝ) = ((d + 1 : ℕ) : ℝ) * (d.factorial : ℝ) := by
      rw [Nat.factorial_succ]; push_cast; ring
    have hd1_ne : ((d + 1 : ℕ) : ℝ) ≠ 0 := Nat.cast_ne_zero.mpr (Nat.succ_ne_zero d)
    have hfac_ne : (d.factorial : ℝ) ≠ 0 := Nat.cast_ne_zero.mpr (Nat.factorial_ne_zero d)
    rw [hfac]; field_simp [hd1_ne, hfac_ne]
  have hu'_int : IntervalIntegrable (fun y => -((t - y) ^ d / (d.factorial : ℝ))) volume 0 t :=
    ((((continuous_const.sub continuous_id).pow d).div_const _).neg).intervalIntegrable 0 t
  have hibp := intervalIntegral.integral_mul_deriv_eq_deriv_mul hu_deriv
    (fun y _ => hW_deriv y) hu'_int (hw.intervalIntegrable 0 t)
  have hW0 : W 0 = 0 := by simp [W]
  have hneg : ∫ x in (0 : ℝ)..t, -((t - x) ^ d / (d.factorial : ℝ)) * W x =
      -∫ x in (0 : ℝ)..t, ((t - x) ^ d / (d.factorial : ℝ)) * W x := by
    have : (fun x => -((t - x) ^ d / (d.factorial : ℝ)) * W x) =
        fun x => -(((t - x) ^ d / (d.factorial : ℝ)) * W x) := by ext x; ring
    rw [this, intervalIntegral.integral_neg]
  simp only [sub_self, zero_pow (Nat.succ_ne_zero d), zero_div, zero_mul, hW0, mul_zero,
    sub_zero, hneg, sub_neg_eq_add, zero_add] at hibp
  exact hibp

lemma hasDerivAt_iterPrim_succ {w : ℝ → ℝ} (hw : Continuous w) :
    ∀ d t, HasDerivAt (iterPrim w (d + 1)) (iterPrim w d t) t := by
  intro d
  induction d generalizing w with
  | zero =>
    intro t
    have heq : iterPrim w 1 = fun x => ∫ y in (0 : ℝ)..x, ∫ z in (0 : ℝ)..y, w z := by
      ext x; rw [iterPrim_succ_eq hw 0 x, iterPrim_zero_order]
    rw [heq, iterPrim_zero_order]
    have hW_cont : Continuous (fun y => ∫ z in (0 : ℝ)..y, w z) :=
      continuous_iff_continuousAt.mpr fun y =>
        (intervalIntegral.integral_hasDerivAt_right (hw.intervalIntegrable 0 y)
          (hw.stronglyMeasurableAtFilter volume (𝓝 y)) hw.continuousAt).continuousAt
    exact intervalIntegral.integral_hasDerivAt_right (hW_cont.intervalIntegrable 0 t)
      (hW_cont.stronglyMeasurableAtFilter volume (𝓝 t)) hW_cont.continuousAt
  | succ d ih =>
    intro t
    let W : ℝ → ℝ := fun y => ∫ z in (0 : ℝ)..y, w z
    have hW_cont : Continuous W :=
      continuous_iff_continuousAt.mpr fun y =>
        (intervalIntegral.integral_hasDerivAt_right (hw.intervalIntegrable 0 y)
          (hw.stronglyMeasurableAtFilter volume (𝓝 y)) hw.continuousAt).continuousAt
    have heq : iterPrim w (d + 2) = iterPrim W (d + 1) := by
      ext x; exact iterPrim_succ_eq hw (d + 1) x
    rw [heq, iterPrim_succ_eq hw d t]
    exact ih hW_cont t

lemma iterPrim_nonneg {w : ℝ → ℝ} (hw_nn : ∀ y, 0 ≤ y → 0 ≤ w y) (d : ℕ) {t : ℝ} (ht : 0 ≤ t) :
    0 ≤ iterPrim w d t := by
  unfold iterPrim
  exact intervalIntegral.integral_nonneg ht fun y hy =>
    mul_nonneg (div_nonneg (pow_nonneg (by linarith [hy.2]) d) (Nat.cast_nonneg _)) (hw_nn y hy.1)

lemma iterPrim_monotoneOn {w : ℝ → ℝ} (hw : Continuous w) (hw_nn : ∀ y, 0 ≤ y → 0 ≤ w y) (d : ℕ) :
    MonotoneOn (iterPrim w d) (Ici 0) := by
  cases d with
  | zero =>
    have heq : iterPrim w 0 = fun t => ∫ y in (0 : ℝ)..t, w y := funext (iterPrim_zero_order w)
    rw [heq]
    intro a ha b hb hab
    have h := intervalIntegral.integral_add_adjacent_intervals
      (hw.intervalIntegrable (μ := volume) 0 a) (hw.intervalIntegrable (μ := volume) a b)
    have hnn : 0 ≤ ∫ y in a..b, w y :=
      intervalIntegral.integral_nonneg hab fun y hy => hw_nn y (le_trans ha hy.1)
    linarith
  | succ d =>
    refine monotoneOn_of_deriv_nonneg (convex_Ici (0 : ℝ)) ?_ ?_ ?_
    · exact fun x _ => (hasDerivAt_iterPrim_succ hw d x).continuousAt.continuousWithinAt
    · exact fun x _ => (hasDerivAt_iterPrim_succ hw d x).differentiableAt.differentiableWithinAt
    · intro x hx
      rw [interior_Ici] at hx
      rw [(hasDerivAt_iterPrim_succ hw d x).deriv]
      exact iterPrim_nonneg hw_nn d hx.out.le

/-- Repeated convolution with a fixed exponential kernel `e_β`:
`repeatExpConv β 0 u = u`, `repeatExpConv β (d + 1) u = (repeatExpConv β d u) ⋆ e_β`. -/
noncomputable def repeatExpConv (β : ℝ) : ℕ → (ℝ → ℝ) → ℝ → ℝ
  | 0, u, t => u t
  | d + 1, u, t => conv (repeatExpConv β d u) (expKernel β) t

lemma repeatExpConv_continuous (β : ℝ) {u : ℝ → ℝ} (hu : Continuous u) :
    ∀ d, Continuous (repeatExpConv β d u)
  | 0 => hu
  | d + 1 => continuous_conv_expKernel (repeatExpConv_continuous β hu d) β

lemma repeatExpConv_comm_expKernel (β γ : ℝ) {u : ℝ → ℝ} (hu : Continuous u) :
    ∀ d t, repeatExpConv β d (conv u (expKernel γ)) t =
      conv (repeatExpConv β d u) (expKernel γ) t
  | 0, _ => rfl
  | d + 1, t => by
    change conv (repeatExpConv β d (conv u (expKernel γ))) (expKernel β) t =
      conv (conv (repeatExpConv β d u) (expKernel β)) (expKernel γ) t
    have hfn : repeatExpConv β d (conv u (expKernel γ)) = conv (repeatExpConv β d u) (expKernel γ) :=
      funext (repeatExpConv_comm_expKernel β γ hu d)
    rw [hfn, conv_expKernel_comm (repeatExpConv_continuous β hu d)]

/-- Exact integral formula for repeated exponential convolution (`d ≥ 1`):
`repeatExpConv β (d + 1) u t = ∫ s in 0..t, (s^d / d!) * exp(-β s) * u(t - s)`. -/
lemma repeatExpConv_eq_integral (β : ℝ) {u : ℝ → ℝ} (hu : Continuous u) :
    ∀ d t, repeatExpConv β (d + 1) u t =
      ∫ s in (0 : ℝ)..t, (s ^ d / (d.factorial : ℝ)) * Real.exp (-β * s) * u (t - s) := by
  let w : ℝ → ℝ := fun y => Real.exp (β * y) * u y
  have hw : Continuous w := (Real.continuous_exp.comp (continuous_const.mul continuous_id)).mul hu
  have hrew : ∀ d t, Real.exp (-β * t) * iterPrim w d t =
      ∫ s in (0 : ℝ)..t, (s ^ d / (d.factorial : ℝ)) * Real.exp (-β * s) * u (t - s) := by
    intro d t
    have hsub := intervalIntegral.integral_comp_sub_left
      (fun s => (s ^ d / (d.factorial : ℝ)) * Real.exp (-β * s) * u (t - s)) t (a := (0 : ℝ)) (b := t)
    simp only [sub_zero, sub_self, sub_sub_cancel] at hsub
    rw [← hsub]
    unfold iterPrim
    rw [← intervalIntegral.integral_const_mul]
    refine intervalIntegral.integral_congr fun y _ => ?_
    have hexp : Real.exp (-β * t) * Real.exp (β * y) = Real.exp (-β * (t - y)) := by
      rw [← Real.exp_add]; congr 1; ring
    dsimp only [w]
    calc Real.exp (-β * t) * ((t - y) ^ d / (d.factorial : ℝ) * (Real.exp (β * y) * u y))
        = (t - y) ^ d / (d.factorial : ℝ) * (Real.exp (-β * t) * Real.exp (β * y)) * u y := by ring
      _ = (t - y) ^ d / (d.factorial : ℝ) * Real.exp (-β * (t - y)) * u y := by rw [hexp]
  intro d
  induction d with
  | zero =>
    intro t
    rw [← hrew 0 t, iterPrim_zero_order]
    change conv u (expKernel β) t = Real.exp (-β * t) * ∫ y in (0 : ℝ)..t, Real.exp (β * y) * u y
    exact conv_expKernel_eq u β t
  | succ d ih =>
    intro t
    rw [← hrew (d + 1) t]
    have hfn_prev : repeatExpConv β (d + 1) u = fun x => Real.exp (-β * x) * iterPrim w d x := by
      ext x; rw [ih x, hrew d x]
    refine ode_unique (h₁ := repeatExpConv β (d + 2) u)
      (h₂ := fun x => Real.exp (-β * x) * iterPrim w (d + 1) x)
      (u := repeatExpConv β (d + 1) u) (γ := β) ?_ ?_ ?_ t
    · intro x
      exact hasDerivAt_conv_expKernel (repeatExpConv_continuous β hu (d + 1)) β x
    · intro x
      have hd := (hasDerivAt_expKernel β x).mul (hasDerivAt_iterPrim_succ hw d x)
      refine hd.congr_deriv ?_
      rw [hfn_prev]; unfold expKernel; ring
    · change conv (repeatExpConv β (d + 1) u) (expKernel β) 0 =
        Real.exp (-β * 0) * iterPrim w (d + 1) 0
      rw [conv_zero, iterPrim_zero_val, mul_zero]

/-- Elementary Laplace/Watson concentration lemma: for any `d : ℕ`, `T > 0`, and continuous `f`,
`(∫_0^T s^d e^{-β s} f(T - s) ds) / (∫_0^T s^d e^{-β s} ds) → f(T)` as `β → +∞`. -/
lemma watson_ratio_tendsto (d : ℕ) {f : ℝ → ℝ} (hf : Continuous f) {T : ℝ} (hT : 0 < T) :
    Tendsto (fun β : ℝ =>
      (∫ s in (0 : ℝ)..T, s ^ d * Real.exp (-β * s) * f (T - s)) /
      (∫ s in (0 : ℝ)..T, s ^ d * Real.exp (-β * s))) atTop (nhds (f T)) := by
  let num : ℝ → ℝ := fun β => ∫ s in (0 : ℝ)..T, s ^ d * Real.exp (-β * s) * f (T - s)
  let den : ℝ → ℝ := fun β => ∫ s in (0 : ℝ)..T, s ^ d * Real.exp (-β * s)
  have hden_pos : ∀ β, 0 < den β := fun β => by
    refine intervalIntegral.integral_pos hT
      ((continuous_id.pow d).mul (Real.continuous_exp.comp (continuous_const.mul continuous_id))).continuousOn
      (fun s hs => mul_nonneg (pow_nonneg hs.1.le d) (Real.exp_pos _).le) ?_
    exact ⟨T / 2, ⟨by linarith, by linarith⟩, mul_pos (pow_pos (by linarith) d) (Real.exp_pos _)⟩
  rw [Metric.tendsto_atTop]
  intro ε hε
  -- Choose δ ∈ (0, T) so |f(T - s) - f T| < ε / 2 on [0, δ]
  have hfc : ContinuousAt (fun s => f (T - s)) 0 :=
    (hf.comp (continuous_const.sub continuous_id)).continuousAt
  have hdist := Metric.continuousAt_iff.mp hfc (ε / 2) (by linarith)
  obtain ⟨δ₀, hδ₀_pos, hδ₀⟩ := hdist
  let δ : ℝ := min (δ₀ / 2) (T / 2)
  have hδ_pos : 0 < δ := lt_min (by linarith) (by linarith)
  have hδ_lt_T : δ < T := lt_of_le_of_lt (min_le_right _ _) (by linarith)
  have hsmall : ∀ s ∈ Set.Icc (0 : ℝ) δ, |f (T - s) - f T| ≤ ε / 2 := fun s hs => by
    have hlt : dist s 0 < δ₀ := by
      rw [Real.dist_eq, sub_zero, abs_of_nonneg hs.1]
      exact lt_of_le_of_lt hs.2 (lt_of_le_of_lt (min_le_left _ _) (by linarith))
    have := hδ₀ hlt
    simp only [sub_zero, Real.dist_eq] at this
    exact this.le
  -- Bound |f(T - s) - f T| ≤ M on [0, T]
  have hdiff_cont : Continuous (fun s => f (T - s) - f T) :=
    (hf.comp (continuous_const.sub continuous_id)).sub continuous_const
  obtain ⟨M₀, hM₀⟩ := isCompact_Icc.exists_bound_of_continuousOn (s := Set.Icc 0 T) hdiff_cont.continuousOn
  let M : ℝ := max M₀ 1
  have hM_pos : 0 < M := lt_of_lt_of_le zero_lt_one (le_max_right _ _)
  have hbig : ∀ s ∈ Set.Icc (0 : ℝ) T, |f (T - s) - f T| ≤ M := fun s hs =>
    le_trans (by simpa [Real.norm_eq_abs] using hM₀ s hs) (le_max_left _ _)
  -- Exponential decay bound on tail ratio for β > 0:
  -- tail ≤ M * T * T^d * exp(-β δ), while den ≥ (δ/4) * (δ/4)^d * exp(-β (δ/2))
  let C : ℝ := M * (T * T ^ d) / ((δ / 4) * (δ / 4) ^ d)
  have hC_pos : 0 < C := div_pos (mul_pos hM_pos (mul_pos hT (pow_pos hT d)))
    (mul_pos (by linarith) (pow_pos (by linarith) d))
  -- Choose β₀ > 0 large enough that C * exp(-β * (δ / 2)) < ε / 2
  let β₀ : ℝ := max 1 ((Real.log (2 * C / ε) + 1) / (δ / 2))
  refine ⟨β₀, fun β hβ => ?_⟩
  have hβ_pos : 0 < β := lt_of_lt_of_le zero_lt_one (le_trans (le_max_left _ _) hβ)
  rw [Real.dist_eq]
  -- Write |num β / den β - f T| = |∫_0^T s^d e^{-β s} (f(T - s) - f T) ds| / den β
  have hsub_eq : num β / den β - f T =
      (∫ s in (0 : ℝ)..T, s ^ d * Real.exp (-β * s) * (f (T - s) - f T)) / den β := by
    have h1 : (∫ s in (0 : ℝ)..T, s ^ d * Real.exp (-β * s) * (f (T - s) - f T)) =
        num β - f T * den β := by
      have hexp : (fun s => s ^ d * Real.exp (-β * s) * (f (T - s) - f T)) =
          fun s => s ^ d * Real.exp (-β * s) * f (T - s) - f T * (s ^ d * Real.exp (-β * s)) := by
        ext s; ring
      have hc1 : Continuous (fun s => s ^ d * Real.exp (-β * s) * f (T - s)) :=
        ((continuous_id.pow d).mul (Real.continuous_exp.comp (continuous_const.mul continuous_id))).mul
          (hf.comp (continuous_const.sub continuous_id))
      have hc2 : Continuous (fun s => f T * (s ^ d * Real.exp (-β * s))) :=
        continuous_const.mul ((continuous_id.pow d).mul (Real.continuous_exp.comp (continuous_const.mul continuous_id)))
      rw [hexp, intervalIntegral.integral_sub (hc1.intervalIntegrable 0 T) (hc2.intervalIntegrable 0 T),
          intervalIntegral.integral_const_mul]
    rw [h1, sub_div, mul_div_cancel_right₀ _ (hden_pos β).ne']
  rw [hsub_eq, abs_div, abs_of_pos (hden_pos β)]
  have hker_c : Continuous (fun s => s ^ d * Real.exp (-β * s)) :=
    (continuous_id.pow d).mul (Real.continuous_exp.comp (continuous_const.mul continuous_id))
  have hint_c : Continuous (fun s => s ^ d * Real.exp (-β * s) * (f (T - s) - f T)) :=
    hker_c.mul hdiff_cont
  -- Split integral into [0, δ] and [δ, T]
  rw [← intervalIntegral.integral_add_adjacent_intervals (hint_c.intervalIntegrable 0 δ) (hint_c.intervalIntegrable δ T)]
  have htri : |((∫ s in (0 : ℝ)..δ, s ^ d * Real.exp (-β * s) * (f (T - s) - f T)) +
      ∫ s in δ..T, s ^ d * Real.exp (-β * s) * (f (T - s) - f T))| ≤
      (∫ s in (0 : ℝ)..δ, |s ^ d * Real.exp (-β * s) * (f (T - s) - f T)|) +
      (∫ s in δ..T, |s ^ d * Real.exp (-β * s) * (f (T - s) - f T)|) := by
    calc _ ≤ |∫ s in (0 : ℝ)..δ, s ^ d * Real.exp (-β * s) * (f (T - s) - f T)| +
             |∫ s in δ..T, s ^ d * Real.exp (-β * s) * (f (T - s) - f T)| := abs_add_le _ _
      _ ≤ _ := add_le_add
          (intervalIntegral.abs_integral_le_integral_abs hδ_pos.le)
          (intervalIntegral.abs_integral_le_integral_abs hδ_lt_T.le)
  -- Bound part 1 ≤ (ε / 2) * den β
  have hp1 : ∫ s in (0 : ℝ)..δ, |s ^ d * Real.exp (-β * s) * (f (T - s) - f T)| ≤ (ε / 2) * den β := by
    have h1 : ∫ s in (0 : ℝ)..δ, |s ^ d * Real.exp (-β * s) * (f (T - s) - f T)| ≤
        ∫ s in (0 : ℝ)..δ, (ε / 2) * (s ^ d * Real.exp (-β * s)) := by
      refine intervalIntegral.integral_mono_on hδ_pos.le (hint_c.abs.intervalIntegrable 0 δ)
        ((continuous_const.mul hker_c).intervalIntegrable 0 δ) fun s hs => ?_
      rw [abs_mul, abs_of_nonneg (mul_nonneg (pow_nonneg hs.1 d) (Real.exp_pos _).le)]
      have := hsmall s hs
      have hnn : 0 ≤ s ^ d * Real.exp (-β * s) := mul_nonneg (pow_nonneg hs.1 d) (Real.exp_pos _).le
      nlinarith
    have h2 : ∫ s in (0 : ℝ)..δ, s ^ d * Real.exp (-β * s) ≤ den β := by
      dsimp only [den]
      rw [← intervalIntegral.integral_add_adjacent_intervals (hker_c.intervalIntegrable 0 δ) (hker_c.intervalIntegrable δ T)]
      have hnn : 0 ≤ ∫ s in δ..T, s ^ d * Real.exp (-β * s) :=
        intervalIntegral.integral_nonneg hδ_lt_T.le fun s hs =>
          mul_nonneg (pow_nonneg (le_trans hδ_pos.le hs.1) d) (Real.exp_pos _).le
      linarith
    rw [intervalIntegral.integral_const_mul] at h1
    nlinarith
  -- Bound part 2 ≤ M * T * T^d * exp(-β δ)
  have hp2 : ∫ s in δ..T, |s ^ d * Real.exp (-β * s) * (f (T - s) - f T)| ≤
      M * (T * T ^ d) * Real.exp (-β * δ) := by
    have h1 : ∫ s in δ..T, |s ^ d * Real.exp (-β * s) * (f (T - s) - f T)| ≤
        ∫ _ in δ..T, T ^ d * Real.exp (-β * δ) * M := by
      refine intervalIntegral.integral_mono_on hδ_lt_T.le (hint_c.abs.intervalIntegrable δ T)
        intervalIntegrable_const fun s hs => ?_
      rw [abs_mul, abs_of_nonneg (mul_nonneg (pow_nonneg (le_trans hδ_pos.le hs.1) d) (Real.exp_pos _).le)]
      have hpow : s ^ d ≤ T ^ d := pow_le_pow_left₀ (le_trans hδ_pos.le hs.1) hs.2 d
      have hexp : Real.exp (-β * s) ≤ Real.exp (-β * δ) := Real.exp_le_exp.mpr (by nlinarith [hs.1])
      have hker_le : s ^ d * Real.exp (-β * s) ≤ T ^ d * Real.exp (-β * δ) :=
        mul_le_mul hpow hexp (Real.exp_pos _).le (pow_nonneg hT.le d)
      exact mul_le_mul hker_le (hbig s ⟨le_trans hδ_pos.le hs.1, hs.2⟩) (abs_nonneg _)
        (mul_nonneg (pow_nonneg hT.le d) (Real.exp_pos _).le)
    simp only [intervalIntegral.integral_const, smul_eq_mul] at h1
    have hlen : T - δ ≤ T := by linarith
    have hnn : 0 ≤ T ^ d * Real.exp (-β * δ) * M := by positivity
    nlinarith
  -- Lower bound den β ≥ (δ/4) * (δ/4)^d * exp(-β (δ/2))
  have hden_lo : (δ / 4) * (δ / 4) ^ d * Real.exp (-β * (δ / 2)) ≤ den β := by
    have hsp1 := intervalIntegral.integral_add_adjacent_intervals
      (hker_c.intervalIntegrable (μ := volume) 0 (δ / 4)) (hker_c.intervalIntegrable (μ := volume) (δ / 4) (δ / 2))
    have hsp2 := intervalIntegral.integral_add_adjacent_intervals
      (hker_c.intervalIntegrable (μ := volume) 0 (δ / 2)) (hker_c.intervalIntegrable (μ := volume) (δ / 2) T)
    have hnn1 : 0 ≤ ∫ s in (0 : ℝ)..(δ / 4), s ^ d * Real.exp (-β * s) :=
      intervalIntegral.integral_nonneg (by linarith) fun s hs => mul_nonneg (pow_nonneg hs.1 d) (Real.exp_pos _).le
    have hnn2 : 0 ≤ ∫ s in (δ / 2)..T, s ^ d * Real.exp (-β * s) :=
      intervalIntegral.integral_nonneg (by linarith) fun s hs =>
        mul_nonneg (pow_nonneg (by linarith [hs.1]) d) (Real.exp_pos _).le
    have hmid : (δ / 4) * (δ / 4) ^ d * Real.exp (-β * (δ / 2)) ≤
        ∫ s in (δ / 4)..(δ / 2), s ^ d * Real.exp (-β * s) := by
      have h1 : ∫ _ in (δ / 4)..(δ / 2), (δ / 4) ^ d * Real.exp (-β * (δ / 2)) ≤
          ∫ s in (δ / 4)..(δ / 2), s ^ d * Real.exp (-β * s) := by
        refine intervalIntegral.integral_mono_on (by linarith) intervalIntegrable_const
          (hker_c.intervalIntegrable _ _) fun s hs => ?_
        have hpow : (δ / 4) ^ d ≤ s ^ d := pow_le_pow_left₀ (by linarith) hs.1 d
        have hexp : Real.exp (-β * (δ / 2)) ≤ Real.exp (-β * s) := Real.exp_le_exp.mpr (by nlinarith [hs.2])
        exact mul_le_mul hpow hexp (Real.exp_pos _).le (pow_nonneg (by linarith [hs.1]) d)
      simp only [intervalIntegral.integral_const, smul_eq_mul] at h1
      linarith
    dsimp only [den]; linarith
  -- Bound part 2 / den β ≤ C * exp(-β (δ / 2)) < ε / 2
  have hp2_div : (∫ s in δ..T, |s ^ d * Real.exp (-β * s) * (f (T - s) - f T)|) / den β < ε / 2 := by
    have hexp_split : Real.exp (-β * δ) = Real.exp (-β * (δ / 2)) * Real.exp (-β * (δ / 2)) := by
      rw [← Real.exp_add]; congr 1; ring
    have hle1 : (∫ s in δ..T, |s ^ d * Real.exp (-β * s) * (f (T - s) - f T)|) / den β ≤
        C * Real.exp (-β * (δ / 2)) := by
      rw [div_le_iff₀ (hden_pos β)]
      have hCeq : C * ((δ / 4) * (δ / 4) ^ d) = M * (T * T ^ d) :=
        div_mul_cancel₀ _ (mul_pos (by linarith) (pow_pos (by linarith) d)).ne'
      calc ∫ s in δ..T, |s ^ d * Real.exp (-β * s) * (f (T - s) - f T)|
          ≤ M * (T * T ^ d) * (Real.exp (-β * (δ / 2)) * Real.exp (-β * (δ / 2))) := by
            rw [← hexp_split]; exact hp2
        _ = (C * Real.exp (-β * (δ / 2))) * ((δ / 4) * (δ / 4) ^ d * Real.exp (-β * (δ / 2))) := by
            rw [← hCeq]; ring
        _ ≤ (C * Real.exp (-β * (δ / 2))) * den β :=
            mul_le_mul_of_nonneg_left hden_lo (mul_nonneg hC_pos.le (Real.exp_pos _).le)
    have hlt2 : C * Real.exp (-β * (δ / 2)) < ε / 2 := by
      have hlog : Real.log (2 * C / ε) < β * (δ / 2) := by
        have h1 : (Real.log (2 * C / ε) + 1) / (δ / 2) ≤ β := le_trans (le_max_right _ _) hβ
        have h2 := (div_le_iff₀ (show 0 < δ / 2 by linarith)).mp h1
        linarith
      have hexp_lt : Real.exp (-(β * (δ / 2))) < ε / (2 * C) := by
        have hgt : 2 * C / ε < Real.exp (β * (δ / 2)) := by
          calc 2 * C / ε = Real.exp (Real.log (2 * C / ε)) := (Real.exp_log (div_pos (by linarith) hε)).symm
            _ < Real.exp (β * (δ / 2)) := Real.exp_lt_exp.mpr hlog
        have hinv_lt : (Real.exp (β * (δ / 2)))⁻¹ < (2 * C / ε)⁻¹ :=
          inv_strictAnti₀ (div_pos (by linarith) hε) hgt
        rw [Real.exp_neg]
        have hinv_eq : (2 * C / ε)⁻¹ = ε / (2 * C) := by field_simp [hε.ne', hC_pos.ne']
        rwa [hinv_eq] at hinv_lt
      have hneg : -β * (δ / 2) = -(β * (δ / 2)) := by ring
      rw [hneg]
      have hmul := mul_lt_mul_of_pos_left hexp_lt hC_pos
      have hcancel : C * (ε / (2 * C)) = ε / 2 := by field_simp [hC_pos.ne']
      linarith
    exact lt_of_le_of_lt hle1 hlt2
  have hdiv_le : ((∫ s in (0 : ℝ)..δ, |s ^ d * Real.exp (-β * s) * (f (T - s) - f T)|) +
      ∫ s in δ..T, |s ^ d * Real.exp (-β * s) * (f (T - s) - f T)|) / den β < ε := by
    rw [add_div]
    have hp1_div : (∫ s in (0 : ℝ)..δ, |s ^ d * Real.exp (-β * s) * (f (T - s) - f T)|) / den β ≤ ε / 2 :=
      (div_le_iff₀ (hden_pos β)).mpr hp1
    linarith
  exact lt_of_le_of_lt (div_le_div_of_nonneg_right htri (hden_pos β).le) hdiv_le

/-- Multi-fold exponential convolution `e_{γ(a)} ⋆ e_{γ(a+1)} ⋆ ... ⋆ e_{γ(a+n)}`. -/
noncomputable def multiExpConv (γ : ℕ → ℝ) (a : ℕ) : ℕ → ℝ → ℝ
  | 0, t => expKernel (γ a) t
  | n + 1, t => conv (multiExpConv γ a n) (expKernel (γ (a + n + 1))) t

lemma multiExpConv_continuous (γ : ℕ → ℝ) (a : ℕ) : ∀ n, Continuous (multiExpConv γ a n)
  | 0 => expKernel_continuous (γ a)
  | n + 1 => continuous_conv_expKernel (multiExpConv_continuous γ a n) _

lemma multiExpConv_nonneg (γ : ℕ → ℝ) (a : ℕ) : ∀ n {t : ℝ}, 0 ≤ t → 0 ≤ multiExpConv γ a n t
  | 0, _, _ => (expKernel_pos _ _).le
  | n + 1, _, ht => conv_nonneg (fun _ hs => multiExpConv_nonneg γ a n hs) (fun _ _ => (expKernel_pos _ _).le) ht

lemma multiExpConv_pos (γ : ℕ → ℝ) (a : ℕ) : ∀ n {t : ℝ}, 0 < t → 0 < multiExpConv γ a n t
  | 0, _, _ => expKernel_pos _ _
  | n + 1, _, ht => conv_pos (multiExpConv_continuous γ a n) (expKernel_continuous _)
      (fun _ hs => multiExpConv_pos γ a n hs) (fun _ _ => expKernel_pos _ _)
      (fun _ hs => multiExpConv_nonneg γ a n hs) (fun _ _ => (expKernel_pos _ _).le) ht

lemma q_eq_prod_multiExpConv (m : Model) (a : ℕ) : ∀ n t,
    q m a (a + n) t = (∏ j ∈ Finset.Ico a (a + n), m.lam j) * multiExpConv m.gamma a n t
  | 0, t => by simp [q_self, multiExpConv]
  | n + 1, t => by
    have hidx : a + (n + 1) = (a + n) + 1 := by omega
    rw [hidx, q_succ m (by omega) t, Finset.prod_Ico_succ_top (by omega)]
    have hfn : q m a (a + n) = fun s => (∏ j ∈ Finset.Ico a (a + n), m.lam j) * multiExpConv m.gamma a n s :=
      funext (q_eq_prod_multiExpConv m a n)
    rw [hfn, conv_const_mul_left]
    change m.lam (a + n) * ((∏ j ∈ Finset.Ico a (a + n), m.lam j) * multiExpConv m.gamma a (n + 1) t) = _
    ring

lemma multiExpConv_congr {γ₁ γ₂ : ℕ → ℝ} {a : ℕ} : ∀ n,
    (∀ j, a ≤ j → j ≤ a + n → γ₁ j = γ₂ j) → ∀ t, multiExpConv γ₁ a n t = multiExpConv γ₂ a n t
  | 0, h, t => by simp [multiExpConv, h a le_rfl (by omega)]
  | n + 1, h, t => by
    change conv (multiExpConv γ₁ a n) (expKernel (γ₁ (a + n + 1))) t =
      conv (multiExpConv γ₂ a n) (expKernel (γ₂ (a + n + 1))) t
    have hfn : multiExpConv γ₁ a n = multiExpConv γ₂ a n :=
      funext (multiExpConv_congr n (fun j h1 h2 => h j h1 (by omega)))
    rw [hfn, h (a + n + 1) (by omega) (by omega)]

/-- Prepending `d` copies of `expKernel β` before `multiExpConv γ b n` equals `repeatExpConv β d`. -/
lemma multiExpConv_prepend_const {γ : ℕ → ℝ} {a b : ℕ} (hab : a ≤ b) {β : ℝ}
    (hpre : ∀ j, a ≤ j → j < b → γ j = β) :
    ∀ n t, multiExpConv γ a (b - a + n) t = repeatExpConv β (b - a) (multiExpConv γ b n) t := by
  intro n
  induction n with
  | zero =>
    rw [add_zero]
    obtain ⟨d, rfl⟩ : ∃ d, b = a + d := ⟨b - a, by omega⟩
    have hsub : a + d - a = d := by omega
    rw [hsub]
    clear hab hsub
    induction d generalizing a with
    | zero =>
      intro t; simp [multiExpConv, repeatExpConv]
    | succ d ih =>
      intro t
      have hidx : a + (d + 1) = (a + d) + 1 := by omega
      change conv (multiExpConv γ a d) (expKernel (γ (a + d + 1))) t =
        conv (repeatExpConv β d (expKernel (γ (a + (d + 1))))) (expKernel β) t
      rw [← hidx]
      -- Wait: multiExpConv γ a d is d+1 copies of β, i.e., repeatExpConv β d (expKernel β)
      have hconst : ∀ m x, (∀ j, a ≤ j → j ≤ a + m → γ j = β) →
          multiExpConv γ a m x = repeatExpConv β m (expKernel β) x := by
        intro m
        induction m with
        | zero => intro x hm; simp [multiExpConv, repeatExpConv, hm a le_rfl (by omega)]
        | succ m ihm =>
          intro x hm
          change conv (multiExpConv γ a m) (expKernel (γ (a + m + 1))) x =
            conv (repeatExpConv β m (expKernel β)) (expKernel β) x
          rw [funext (fun s => ihm s (fun j h1 h2 => hm j h1 (by omega))), hm (a + m + 1) (by omega) (by omega)]
      have hfn : multiExpConv γ a d = repeatExpConv β d (expKernel β) :=
        funext fun s => hconst d s (fun j h1 h2 => hpre j h1 (by omega))
      rw [hfn, ← repeatExpConv_comm_expKernel β (γ (a + (d + 1))) (expKernel_continuous β) d t]
      -- Now LHS = repeatExpConv β d (conv (expKernel β) (expKernel (γ (a + (d + 1))))) t
      -- RHS = conv (repeatExpConv β d (expKernel (γ (a + (d + 1))))) (expKernel β) t
      rw [← repeatExpConv_comm_expKernel β β (expKernel_continuous (γ (a + (d + 1)))) d t]
      have hcomm : conv (expKernel β) (expKernel (γ (a + (d + 1)))) =
          conv (expKernel (γ (a + (d + 1)))) (expKernel β) := funext (conv_comm _ _)
      rw [hcomm]
  | succ n ih =>
    intro t
    have hidx : b - a + (n + 1) = (b - a + n) + 1 := by omega
    rw [hidx]
    change conv (multiExpConv γ a (b - a + n)) (expKernel (γ (a + (b - a + n) + 1))) t =
      repeatExpConv β (b - a) (conv (multiExpConv γ b n) (expKernel (γ (b + n + 1)))) t
    have hidx2 : a + (b - a + n) + 1 = b + n + 1 := by omega
    rw [hidx2, funext ih, repeatExpConv_comm_expKernel β (γ (b + n + 1)) (multiExpConv_continuous γ b n)]

/-- Every `multiExpConv` is log-concave (`AntitoneOn` of `u'/u` on `(0, ∞)`), so Law A applies to it! -/
lemma multiExpConv_lawA (γ : ℕ → ℝ) (a n : ℕ) {T₁ T₂ : ℝ} (hT₁ : 0 < T₁) (hT₁₂ : T₁ < T₂) :
    StrictAnti (fun g => Z (multiExpConv γ a n) T₂ g / Z (multiExpConv γ a n) T₁ g) := by
  -- Construct a dummy Model whose gamma is shifted by a positive constant C so all rates are positive
  let C : ℝ := 1 + ∑ j ∈ Finset.range (a + n + 1), |γ j|
  have hC_gt : ∀ j ≤ a + n, 0 < γ j + C := fun j hj => by
    have habs : |γ j| ≤ ∑ i ∈ Finset.range (a + n + 1), |γ i| :=
      Finset.single_le_sum (fun i _ => abs_nonneg (γ i)) (Finset.mem_range.mpr (by omega))
    have := neg_abs_le (γ j)
    dsimp only [C]; linarith
  let m : Model :=
    { lam := fun _ => 1
      mu := fun j => if j ≤ a + n then γ j + C else 1
      lam_pos := fun _ => zero_lt_one
      mu_nonneg := fun j => by
        split_ifs with h
        · exact (hC_gt j h).le
        · exact zero_le_one }
  -- Note m.gamma j = γ j + (C + 1) for j ≤ a + n, so q m a (a + n) t = exp(-(C + 1) t) * multiExpConv γ a n t
  have hscale : ∀ k ≤ n, ∀ t, q m a (a + k) t = Real.exp (-(C + 1) * t) * multiExpConv γ a k t := by
    intro k
    induction k with
    | zero =>
      intro _ t
      rw [add_zero, q_self]
      have hg : m.gamma a = γ a + (C + 1) := by
        simp only [Model.gamma, m, show a ≤ a + n by omega, ↓reduceIte]; ring
      rw [hg]; simp only [multiExpConv, expKernel, ← Real.exp_add]; congr 1; ring
    | succ k ih =>
      intro hk t
      have hidx : a + (k + 1) = (a + k) + 1 := by omega
      rw [hidx, q_succ m (by omega) t]
      have hlam : m.lam (a + k) = 1 := rfl
      have hg : m.gamma (a + k + 1) = γ (a + k + 1) + (C + 1) := by
        simp only [Model.gamma, m, show a + k + 1 ≤ a + n by omega, ↓reduceIte]; ring
      have hfn : q m a (a + k) = fun s => Real.exp (-(C + 1) * s) * multiExpConv γ a k s :=
        funext (ih (by omega))
      have hek : expKernel (m.gamma (a + k + 1)) =
          fun s => Real.exp (-(C + 1) * s) * expKernel (γ (a + k + 1)) s := by
        ext s; rw [hg]; simp only [expKernel, ← Real.exp_add]; congr 1; ring
      rw [hlam, one_mul, hfn, hek, ← conv_tilt (-(C + 1))]
      rfl
  have hZ_rel : ∀ T g, Z (q m a (a + n)) T (g + (C + 1)) =
      Real.exp (-(C + 1) * T) * Z (multiExpConv γ a n) T g := fun T g => by
    rw [Z_eq_conv, Z_eq_conv]
    have hfn : q m a (a + n) = fun s => Real.exp (-(C + 1) * s) * multiExpConv γ a n s :=
      funext (hscale n le_rfl)
    have hek : expKernel (g + (C + 1)) = fun s => Real.exp (-(C + 1) * s) * expKernel g s := by
      ext s; simp only [expKernel, ← Real.exp_add]; congr 1; ring
    rw [hfn, hek, ← conv_tilt (-(C + 1))]
  have hlaw := (lawA_q m (k0 := a) (k := a + n) (Nat.le_add_right a n) hT₁ hT₁₂).2
  intro g₁ g₂ hlt
  have h1 := hlaw (show g₁ + (C + 1) < g₂ + (C + 1) by linarith)
  dsimp only at h1 ⊢
  rw [hZ_rel T₂ g₂, hZ_rel T₁ g₂, hZ_rel T₂ g₁, hZ_rel T₁ g₁] at h1
  have hratio_eq : ∀ g, (Real.exp (-(C + 1) * T₂) * Z (multiExpConv γ a n) T₂ g) /
      (Real.exp (-(C + 1) * T₁) * Z (multiExpConv γ a n) T₁ g) =
      (Real.exp (-(C + 1) * T₂) / Real.exp (-(C + 1) * T₁)) *
        (Z (multiExpConv γ a n) T₂ g / Z (multiExpConv γ a n) T₁ g) := fun g => by ring
  rw [hratio_eq g₂, hratio_eq g₁] at h1
  exact lt_of_mul_lt_mul_left h1 (div_pos (Real.exp_pos _) (Real.exp_pos _)).le

/-- Non-asymptotic coupling lower bound (zero probability spaces — pure 1D substitution!):
At `β = Λ / 2`, for any continuous nonnegative `u` (`u > 0` on `(0, ∞)`), `d ≥ 1`, `T > 0`, `Λ > 0`:
`repeatExpConv (Λ/2) d (u ⋆ e_{4Λ}) T / repeatExpConv (Λ/2) d (u ⋆ e_{2Λ}) T ≥ 3 / 7`. -/
lemma coupling_ratio_ge_three_sevenths {u : ℝ → ℝ} (hu : Continuous u)
    (hu_pos : ∀ t, 0 < t → 0 < u t) (hu_nn : ∀ t, 0 ≤ t → 0 ≤ u t)
    {d : ℕ} (hd : 1 ≤ d) {Λ T : ℝ} (hT : 0 < T) :
    (3 : ℝ) / 7 ≤
      repeatExpConv (Λ / 2) d (conv u (expKernel (4 * Λ))) T /
      repeatExpConv (Λ / 2) d (conv u (expKernel (2 * Λ))) T := by
  obtain ⟨d', rfl⟩ : ∃ d', d = d' + 1 := ⟨d - 1, by omega⟩
  let β : ℝ := Λ / 2
  let v : ℝ → ℝ := fun y => Real.exp (β * y) * u y
  have hv_cont : Continuous v := (Real.continuous_exp.comp (continuous_const.mul continuous_id)).mul hu
  have hv_nn : ∀ y, 0 ≤ y → 0 ≤ v y := fun y hy => mul_nonneg (Real.exp_pos _).le (hu_nn y hy)
  let w : ℝ → ℝ := iterPrim v d'
  have hw_mono : MonotoneOn w (Ici 0) := iterPrim_monotoneOn hv_cont hv_nn d'
  have hw_nn : ∀ y, 0 ≤ y → 0 ≤ w y := fun y hy => iterPrim_nonneg hv_nn d' hy
  have hw_cont : Continuous w := by
    cases d' with
    | zero =>
      have : w = fun t => ∫ y in (0 : ℝ)..t, v y := funext (iterPrim_zero_order v)
      rw [this]
      exact continuous_iff_continuousAt.mpr fun t =>
        (intervalIntegral.integral_hasDerivAt_right (hv_cont.intervalIntegrable 0 t)
          (hv_cont.stronglyMeasurableAtFilter volume (𝓝 t)) hv_cont.continuousAt).continuousAt
    | succ d'' =>
      exact continuous_iff_continuousAt.mpr fun t => (hasDerivAt_iterPrim_succ hv_cont d'' t).continuousAt
  -- Relate exp(β T) * repeatExpConv β (d'+1) (u ⋆ e_γ) T = ∫_0^T w(T - s) exp(-(γ - β) s) ds
  have hrep_eq : ∀ γ, Real.exp (β * T) * repeatExpConv β (d' + 1) (conv u (expKernel γ)) T =
      ∫ s in (0 : ℝ)..T, w (T - s) * Real.exp (-(γ - β) * s) := by
    intro γ
    rw [repeatExpConv_comm_expKernel β γ hu (d' + 1) T]
    have hw_eq : ∀ x, Real.exp (β * x) * repeatExpConv β (d' + 1) u x = w x := fun x => by
      rw [repeatExpConv_eq_integral β hu d' x]
      have hsub := intervalIntegral.integral_comp_sub_left
        (fun s => (s ^ d' / (d'.factorial : ℝ)) * Real.exp (-β * s) * u (x - s)) x (a := (0 : ℝ)) (b := x)
      simp only [sub_zero, sub_self, sub_sub_cancel] at hsub
      rw [← hsub, ← intervalIntegral.integral_const_mul]
      unfold w iterPrim
      refine intervalIntegral.integral_congr fun y _ => ?_
      have hexp : Real.exp (β * x) * Real.exp (-β * (x - y)) = Real.exp (β * y) := by
        rw [← Real.exp_add]; congr 1; ring
      dsimp only [v]
      calc Real.exp (β * x) * ((x - y) ^ d' / (d'.factorial : ℝ) * Real.exp (-β * (x - y)) * u y)
          = (x - y) ^ d' / (d'.factorial : ℝ) * ((Real.exp (β * x) * Real.exp (-β * (x - y))) * u y) := by ring
        _ = (x - y) ^ d' / (d'.factorial : ℝ) * (Real.exp (β * y) * u y) := by rw [hexp]
    rw [conv_tilt β]
    have hfn1 : (fun s => Real.exp (β * s) * repeatExpConv β (d' + 1) u s) = w := funext hw_eq
    have hfn2 : (fun s => Real.exp (β * s) * expKernel γ s) = expKernel (γ - β) := by
      ext s; simp only [expKernel, ← Real.exp_add]; congr 1; ring
    rw [hfn1, hfn2, conv_comm]
    unfold conv expKernel
    refine intervalIntegral.integral_congr fun s _ => by ring
  -- Positivity of denominator
  have hden_pos : 0 < repeatExpConv β (d' + 1) (conv u (expKernel (2 * Λ))) T := by
    rw [repeatExpConv_eq_integral β (continuous_conv_expKernel hu _) d' T]
    refine intervalIntegral.integral_pos hT
      ((((continuous_id.pow d').div_const _).mul (Real.continuous_exp.comp (continuous_const.mul continuous_id))).mul
        ((continuous_conv_expKernel hu _).comp (continuous_const.sub continuous_id))).continuousOn
      (fun s hs => mul_nonneg (mul_nonneg (div_nonneg (pow_nonneg hs.1.le d') (Nat.cast_nonneg _))
        (Real.exp_pos _).le) (conv_nonneg hu_nn (fun _ _ => (expKernel_pos _ _).le) (by linarith [hs.2]))) ?_
    refine ⟨T / 2, ⟨by linarith, by linarith⟩, mul_pos (mul_pos (div_pos (pow_pos (by linarith) d')
      (Nat.cast_pos.mpr (Nat.factorial_pos d'))) (Real.exp_pos _))
      (conv_pos hu (expKernel_continuous _) hu_pos (fun _ _ => expKernel_pos _ _)
        hu_nn (fun _ _ => (expKernel_pos _ _).le) (by linarith))⟩
  rw [le_div_iff₀ hden_pos]
  -- Multiply both sides by exp(β T) > 0
  suffices hscaled : (3 : ℝ) / 7 * (∫ x in (0 : ℝ)..T, w (T - x) * Real.exp (-(2 * Λ - β) * x)) ≤
      ∫ s in (0 : ℝ)..T, w (T - s) * Real.exp (-(4 * Λ - β) * s) by
    have hmul : Real.exp (β * T) * ((3 : ℝ) / 7 * repeatExpConv β (d' + 1) (conv u (expKernel (2 * Λ))) T) ≤
        Real.exp (β * T) * repeatExpConv β (d' + 1) (conv u (expKernel (4 * Λ))) T := by
      have hL : Real.exp (β * T) * ((3 : ℝ) / 7 * repeatExpConv β (d' + 1) (conv u (expKernel (2 * Λ))) T) =
          (3 : ℝ) / 7 * (Real.exp (β * T) * repeatExpConv β (d' + 1) (conv u (expKernel (2 * Λ))) T) := by ring
      rw [hL, hrep_eq (2 * Λ), hrep_eq (4 * Λ)]
      exact hscaled
    exact le_of_mul_le_mul_left hmul (Real.exp_pos _)
  -- Step 1: Truncate [0, T] to [0, (3/7)*T]
  let g4 : ℝ → ℝ := fun s => w (T - s) * Real.exp (-(4 * Λ - β) * s)
  have hg4_c : Continuous g4 :=
    (hw_cont.comp (continuous_const.sub continuous_id)).mul
      (Real.continuous_exp.comp (continuous_const.mul continuous_id))
  have htrunc : ∫ s in (0 : ℝ)..((3 : ℝ) / 7 * T), g4 s ≤ ∫ s in (0 : ℝ)..T, g4 s := by
    rw [← intervalIntegral.integral_add_adjacent_intervals
      (hg4_c.intervalIntegrable 0 ((3 : ℝ) / 7 * T)) (hg4_c.intervalIntegrable ((3 : ℝ) / 7 * T) T)]
    have htail_nn : 0 ≤ ∫ s in ((3 : ℝ) / 7 * T)..T, g4 s :=
      intervalIntegral.integral_nonneg (by linarith) fun s hs =>
        mul_nonneg (hw_nn _ (by linarith [hs.2])) (Real.exp_pos _).le
    linarith
  -- Step 2: Substitute s = (3/7) * x via integral_comp_mul_left
  have h37 : ((3 : ℝ) / 7) ≠ 0 := by norm_num
  have hsub := intervalIntegral.integral_comp_mul_left g4 (c := (3 : ℝ) / 7) (a := (0 : ℝ)) (b := T) h37
  simp only [mul_zero, smul_eq_mul] at hsub
  have hcomp_eq : (3 : ℝ) / 7 * (∫ x in (0 : ℝ)..T, g4 ((3 : ℝ) / 7 * x)) =
      ∫ s in (0 : ℝ)..((3 : ℝ) / 7 * T), g4 s := by
    calc (3 : ℝ) / 7 * (∫ x in (0 : ℝ)..T, g4 ((3 : ℝ) / 7 * x))
        = (3 : ℝ) / 7 * (((3 : ℝ) / 7)⁻¹ * ∫ s in (0 : ℝ)..((3 : ℝ) / 7 * T), g4 s) := by rw [hsub]
      _ = ∫ s in (0 : ℝ)..((3 : ℝ) / 7 * T), g4 s := by rw [← mul_assoc, mul_inv_cancel₀ h37, one_mul]
  -- Step 3: Monotonicity of w gives w(T - (3/7) x) ≥ w(T - x) and (4Λ - β)*(3/7) = 2Λ - β!
  have hmono_int : ∫ x in (0 : ℝ)..T, w (T - x) * Real.exp (-(2 * Λ - β) * x) ≤
      ∫ x in (0 : ℝ)..T, g4 ((3 : ℝ) / 7 * x) := by
    refine intervalIntegral.integral_mono_on hT.le
      (((hw_cont.comp (continuous_const.sub continuous_id)).mul
        (Real.continuous_exp.comp (continuous_const.mul continuous_id))).intervalIntegrable 0 T)
      ((hg4_c.comp (continuous_const.mul continuous_id)).intervalIntegrable 0 T) fun x hx => ?_
    dsimp only [g4]
    have hexp_eq : -(4 * Λ - β) * ((3 : ℝ) / 7 * x) = -(2 * Λ - β) * x := by
      dsimp only [β]; ring
    rw [hexp_eq]
    refine mul_le_mul_of_nonneg_right ?_ (Real.exp_pos _).le
    exact hw_mono (show 0 ≤ T - x by linarith [hx.2]) (show 0 ≤ T - 3 / 7 * x by linarith [hx.1, hx.2])
      (by linarith [hx.1])
  calc (3 : ℝ) / 7 * (∫ x in (0 : ℝ)..T, w (T - x) * Real.exp (-(2 * Λ - β) * x))
      ≤ (3 : ℝ) / 7 * (∫ x in (0 : ℝ)..T, g4 ((3 : ℝ) / 7 * x)) :=
        mul_le_mul_of_nonneg_left hmono_int (by norm_num)
    _ = ∫ s in (0 : ℝ)..((3 : ℝ) / 7 * T), g4 s := hcomp_eq
    _ ≤ ∫ s in (0 : ℝ)..T, g4 s := htrunc

/-- Theorem 3(b1) — THE HUNTINGTON'S COHORT PARADOX (Strictly Decreasing-Age Anti-Identifiability)
AND Theorem 3(b3) (Leading Gap-≥3 Permutation Aliasing):
For EVERY `r ≥ 1`, EVERY strictly increasing allele sequence `a 0 < ... < a (r - 1)`,
and EVERY strictly decreasing age sequence `T 0 > ... > T (r - 1) > 0`,
there exist TWO DISTINCT non-explosive models `m₁, m₂` (differing only on `{a(r-1), a(r-1)+1, a(r-1)+2}`
via an exact `γ_{a(r-1)+1} ↔ γ_{a(r-1)+2}` swap at scale `Λ = log(6r+2) / T(r-1)`) such that:
1. `q m₁ (a j) k (T j) = q m₂ (a j) k (T j)` for EVERY `j : Fin r` and EVERY `k : ℕ`,
2. `S m₁ (a j) (T j) = S m₂ (a j) (T j)` and `p m₁ (a j) (T j) = p m₂ (a j) (T j)` for EVERY `j : Fin r`,
3. `q m₁ m_tail k t = q m₂ m_tail k t` for EVERY `m_tail ≥ a(r-1) + 3`, EVERY `k : ℕ`, and EVERY `t : ℝ`! -/
theorem theorem3b1_huntington_cohort_paradox {r : ℕ} (hr : 1 ≤ r)
    (a : Fin r → ℕ) (T : Fin r → ℝ)
    (ha_strict : StrictMono a) (hT_strict : StrictAnti T) (hT_pos : ∀ j, 0 < T j) :
    ∃ m₁ m₂ : Model,
      m₁.NonExplosive ∧ m₂.NonExplosive ∧
      m₁.gamma (a ⟨r - 1, by omega⟩ + 1) ≠ m₂.gamma (a ⟨r - 1, by omega⟩ + 1) ∧
      (∀ j : Fin r, ∀ k, q m₁ (a j) k (T j) = q m₂ (a j) k (T j)) ∧
      (∀ j : Fin r, S m₁ (a j) (T j) = S m₂ (a j) (T j) ∧
        ∀ k, p m₁ (a j) (T j) k = p m₂ (a j) (T j) k) ∧
      (∀ m_tail, a ⟨r - 1, by omega⟩ + 3 ≤ m_tail → ∀ k t, q m₁ m_tail k t = q m₂ m_tail k t) := by
  have : NeZero r := ⟨by omega⟩
  let last : Fin r := ⟨r - 1, by omega⟩
  let a_last : ℕ := a last
  let T_last : ℝ := T last
  have hT_last_pos : 0 < T_last := hT_pos last
  -- Explicit non-asymptotic scale Λ = log(6r + 2) / T_last
  let Λ : ℝ := Real.log (6 * (r : ℝ) + 2) / T_last
  have h6r : (8 : ℝ) ≤ 6 * (r : ℝ) + 2 := by
    have hr1 : (1 : ℝ) ≤ (r : ℝ) := by exact_mod_cast hr
    linarith
  have hΛ_pos : 0 < Λ := div_pos (Real.log_pos (by linarith)) hT_last_pos
  have hexp_val : Real.exp (-Λ * T_last) = 1 / (6 * (r : ℝ) + 2) := by
    have hmul : -Λ * T_last = -Real.log (6 * (r : ℝ) + 2) := by
      dsimp only [Λ]; field_simp [hT_last_pos.ne']
    rw [hmul, Real.exp_neg, Real.exp_log (by linarith), one_div]
  -- Exact closed-form evaluation of (e_Λ ⋆ e_γ)(T_last) for γ ≠ Λ
  have hconv_two : ∀ γ, γ ≠ Λ →
      conv (expKernel Λ) (expKernel γ) T_last =
        (Real.exp (-Λ * T_last) - Real.exp (-γ * T_last)) / (γ - Λ) := by
    intro γ hne
    rw [conv_expKernel_eq (expKernel Λ) γ T_last]
    have hsub : γ - Λ ≠ 0 := sub_ne_zero.mpr hne
    have hftc := intervalIntegral.integral_eq_sub_of_hasDerivAt
      (f := fun s => Real.exp ((γ - Λ) * s) / (γ - Λ))
      (f' := fun s => Real.exp (γ * s) * expKernel Λ s)
      (fun x _ => by
        have h1 : HasDerivAt (fun s => (γ - Λ) * s) (γ - Λ) x := by
          simpa using (hasDerivAt_id x).const_mul (γ - Λ)
        refine (h1.exp.div_const (γ - Λ)).congr_deriv ?_
        have heq : Real.exp ((γ - Λ) * x) = Real.exp (γ * x) * expKernel Λ x := by
          unfold expKernel; rw [← Real.exp_add]; congr 1; ring
        rw [heq]; field_simp [hsub])
      (((Real.continuous_exp.comp (continuous_const.mul continuous_id)).mul (expKernel_continuous Λ)).intervalIntegrable 0 T_last)
    rw [hftc]
    simp only [mul_zero, Real.exp_zero]
    have h1 : Real.exp (-(γ * T_last)) * Real.exp (T_last * (γ - Λ)) = Real.exp (-(T_last * Λ)) := by
      rw [← Real.exp_add]; congr 1; ring
    field_simp [hsub]
    linarith
  let ρ : ℝ := conv (expKernel Λ) (expKernel (4 * Λ)) T_last / conv (expKernel Λ) (expKernel (2 * Λ)) T_last
  have hρ_formula : ρ = (1 + Real.exp (-Λ * T_last) + (Real.exp (-Λ * T_last)) ^ 2) / 3 := by
    dsimp only [ρ]
    rw [hconv_two (4 * Λ) (by linarith), hconv_two (2 * Λ) (by linarith)]
    set x := Real.exp (-Λ * T_last)
    have hx_pos : 0 < x := Real.exp_pos _
    have hx_lt1 : x < 1 := by rw [show x = 1 / (6 * (r : ℝ) + 2) from hexp_val]; exact (div_lt_one (by linarith)).mpr (by linarith)
    have h2 : Real.exp (-(2 * Λ) * T_last) = x ^ 2 := by
      dsimp only [x]; rw [sq, ← Real.exp_add]; congr 1; ring
    have h4 : Real.exp (-(4 * Λ) * T_last) = x ^ 4 := by
      dsimp only [x]; rw [show x ^ 4 = x * x * x * x by ring, ← Real.exp_add, ← Real.exp_add, ← Real.exp_add]; congr 1; ring
    rw [h2, h4]
    have h1mx : 1 - x ≠ 0 := by linarith
    have h3Λ : 4 * Λ - Λ = 3 * Λ := by ring
    have h1Λ : 2 * Λ - Λ = Λ := by ring
    rw [h3Λ, h1Λ]
    field_simp [hΛ_pos.ne', hx_pos.ne', h1mx]
    ring
  have hρ_pos : 0 < ρ := by
    rw [hρ_formula]; positivity
  have hρ_lt : ρ < 3 / 7 := by
    rw [hρ_formula, hexp_val]
    have hx_le : (1 : ℝ) / (6 * (r : ℝ) + 2) ≤ 1 / 8 :=
      one_div_le_one_div_of_le (by norm_num) h6r
    have hx_nn : (0 : ℝ) ≤ 1 / (6 * (r : ℝ) + 2) := by positivity
    nlinarith
  have hρ_lt1 : ρ < 1 := lt_trans hρ_lt (by norm_num)
  -- Backward induction constructing γs on [a(r - 1 - d), a_last] with constant ratio ρ!
  have hback : ∀ d : ℕ, (hd : d < r) →
      ∃ γs : ℕ → ℝ,
        (∀ i, a ⟨r - 1 - d, by omega⟩ ≤ i → i ≤ a_last → 0 < γs i) ∧
        (∀ j : Fin r, r - 1 - d ≤ j.val →
          conv (multiExpConv γs (a j) (a_last - a j)) (expKernel (4 * Λ)) (T j) /
            conv (multiExpConv γs (a j) (a_last - a j)) (expKernel (2 * Λ)) (T j) = ρ) := by
    intro d
    induction d with
    | zero =>
      intro _
      refine ⟨fun _ => Λ, fun _ _ _ => hΛ_pos, fun j hj => ?_⟩
      have hj_eq : j = last := by ext; dsimp only [last]; omega
      subst hj_eq
      simp only [a_last, Nat.sub_self, multiExpConv]
      rfl
    | succ d ih =>
      intro hd
      obtain ⟨γ_prev, hγ_pos, hγ_match⟩ := ih (by omega)
      let j₀ : Fin r := ⟨r - 1 - (d + 1), by omega⟩
      let j₁ : Fin r := ⟨r - 1 - d, by omega⟩
      have hj01 : j₀ < j₁ := by change j₀.val < j₁.val; dsimp only [j₀, j₁]; omega
      have ha_lt : a j₀ < a j₁ := ha_strict hj01
      have hT_gt : T j₁ < T j₀ := hT_strict hj01
      let gap : ℕ := a j₁ - a j₀
      have hgap_pos : 1 ≤ gap := by omega
      let u : ℝ → ℝ := multiExpConv γ_prev (a j₁) (a_last - a j₁)
      have hu_cont : Continuous u := multiExpConv_continuous γ_prev (a j₁) (a_last - a j₁)
      have hu_pos : ∀ t, 0 < t → 0 < u t := fun t ht => multiExpConv_pos γ_prev (a j₁) (a_last - a j₁) ht
      have hu_nn : ∀ t, 0 ≤ t → 0 ≤ u t := fun t ht => multiExpConv_nonneg γ_prev (a j₁) (a_last - a j₁) ht
      let R : ℝ → ℝ := fun β =>
        repeatExpConv β gap (conv u (expKernel (4 * Λ))) (T j₀) /
        repeatExpConv β gap (conv u (expKernel (2 * Λ))) (T j₀)
      -- R is continuous on ℝ
      have hrep_cont : ∀ g, Continuous (fun β => repeatExpConv β gap (conv u (expKernel g)) (T j₀)) := by
        intro g
        obtain ⟨gap', hgap'⟩ : ∃ gap', gap = gap' + 1 := ⟨gap - 1, by omega⟩
        rw [hgap']
        have hrew : (fun β => repeatExpConv β (gap' + 1) (conv u (expKernel g)) (T j₀)) =
            fun β => Z (fun x => ((T j₀ - x) ^ gap' / (gap'.factorial : ℝ)) * conv u (expKernel g) x) (T j₀) β := by
          ext β
          rw [repeatExpConv_eq_integral β (continuous_conv_expKernel hu_cont g) gap' (T j₀)]
          unfold Z
          refine intervalIntegral.integral_congr fun s _ => ?_
          dsimp only
          have : T j₀ - (T j₀ - s) = s := by ring
          rw [this]; ring
        rw [hrew]
        exact Z_continuous ((((continuous_const.sub continuous_id).pow gap').div_const _).mul
          (continuous_conv_expKernel hu_cont g)) (hT_pos j₀).le
      have hden_pos : ∀ β, 0 < repeatExpConv β gap (conv u (expKernel (2 * Λ))) (T j₀) := by
        intro β
        obtain ⟨gap', hgap'⟩ : ∃ gap', gap = gap' + 1 := ⟨gap - 1, by omega⟩
        rw [hgap', repeatExpConv_eq_integral β (continuous_conv_expKernel hu_cont _) gap' (T j₀)]
        refine intervalIntegral.integral_pos (hT_pos j₀)
          ((((continuous_id.pow gap').div_const _).mul (Real.continuous_exp.comp (continuous_const.mul continuous_id))).mul
            ((continuous_conv_expKernel hu_cont _).comp (continuous_const.sub continuous_id))).continuousOn
          (fun s hs => mul_nonneg (mul_nonneg (div_nonneg (pow_nonneg hs.1.le gap') (Nat.cast_nonneg _))
            (Real.exp_pos _).le) (conv_nonneg hu_nn (fun _ _ => (expKernel_pos _ _).le) (by linarith [hs.2]))) ?_
        refine ⟨T j₀ / 2, ⟨by linarith [hT_pos j₀], by linarith [hT_pos j₀]⟩,
          mul_pos (mul_pos (div_pos (pow_pos (by linarith [hT_pos j₀]) gap')
            (Nat.cast_pos.mpr (Nat.factorial_pos gap'))) (Real.exp_pos _))
            (conv_pos hu_cont (expKernel_continuous _) hu_pos (fun _ _ => expKernel_pos _ _)
              hu_nn (fun _ _ => (expKernel_pos _ _).le) (by linarith [hT_pos j₀]))⟩
      have hR_cont : Continuous R := (hrep_cont (4 * Λ)).div (hrep_cont (2 * Λ)) (fun β => (hden_pos β).ne')
      -- Lower endpoint: R(Λ / 2) ≥ 3/7 > ρ
      have hR_lo : ρ < R (Λ / 2) :=
        lt_of_lt_of_le hρ_lt (coupling_ratio_ge_three_sevenths hu_cont hu_pos hu_nn hgap_pos (hT_pos j₀))
      -- Upper limit: R(β) → (u ⋆ e_{4Λ})(T j₀) / (u ⋆ e_{2Λ})(T j₀) < ρ as β → +∞
      have hlim_lt : conv u (expKernel (4 * Λ)) (T j₀) / conv u (expKernel (2 * Λ)) (T j₀) < ρ := by
        have hprev_eq := hγ_match j₁ le_rfl
        have hlawA := multiExpConv_lawA γ_prev (a j₁) (a_last - a j₁) (hT_pos j₁) hT_gt
        have hlt := hlawA (show 2 * Λ < 4 * Λ by linarith)
        dsimp only at hlt
        rw [Z_eq_conv, Z_eq_conv, Z_eq_conv, Z_eq_conv] at hlt
        have hp_2_0 : 0 < conv u (expKernel (2 * Λ)) (T j₀) :=
          conv_pos hu_cont (expKernel_continuous _) hu_pos (fun _ _ => expKernel_pos _ _)
            hu_nn (fun _ _ => (expKernel_pos _ _).le) (hT_pos j₀)
        have hp_2_1 : 0 < conv u (expKernel (2 * Λ)) (T j₁) :=
          conv_pos hu_cont (expKernel_continuous _) hu_pos (fun _ _ => expKernel_pos _ _)
            hu_nn (fun _ _ => (expKernel_pos _ _).le) (hT_pos j₁)
        have hp_4_1 : 0 < conv u (expKernel (4 * Λ)) (T j₁) :=
          conv_pos hu_cont (expKernel_continuous _) hu_pos (fun _ _ => expKernel_pos _ _)
            hu_nn (fun _ _ => (expKernel_pos _ _).le) (hT_pos j₁)
        have hcross := (div_lt_div_iff₀ hp_4_1 hp_2_1).mp hlt
        have hrat_lt : conv u (expKernel (4 * Λ)) (T j₀) / conv u (expKernel (2 * Λ)) (T j₀) <
            conv u (expKernel (4 * Λ)) (T j₁) / conv u (expKernel (2 * Λ)) (T j₁) :=
          (div_lt_div_iff₀ hp_2_0 hp_2_1).mpr (by linarith)
        exact lt_of_lt_of_eq hrat_lt hprev_eq
      have hR_tendsto : Tendsto R atTop
          (nhds (conv u (expKernel (4 * Λ)) (T j₀) / conv u (expKernel (2 * Λ)) (T j₀))) := by
        obtain ⟨gap', hgap'⟩ : ∃ gap', gap = gap' + 1 := ⟨gap - 1, by omega⟩
        have hw4 := watson_ratio_tendsto gap' (continuous_conv_expKernel hu_cont (4 * Λ)) (hT_pos j₀)
        have hw2 := watson_ratio_tendsto gap' (continuous_conv_expKernel hu_cont (2 * Λ)) (hT_pos j₀)
        have hp2_0 : 0 < conv u (expKernel (2 * Λ)) (T j₀) :=
          conv_pos hu_cont (expKernel_continuous _) hu_pos (fun _ _ => expKernel_pos _ _)
            hu_nn (fun _ _ => (expKernel_pos _ _).le) (hT_pos j₀)
        have hdiv := hw4.div hw2 hp2_0.ne'
        refine hdiv.congr fun β => ?_
        dsimp only [R]
        rw [hgap', repeatExpConv_eq_integral β (continuous_conv_expKernel hu_cont (4 * Λ)) gap' (T j₀),
            repeatExpConv_eq_integral β (continuous_conv_expKernel hu_cont (2 * Λ)) gap' (T j₀)]
        have hfac_ne : (gap'.factorial : ℝ) ≠ 0 := Nat.cast_ne_zero.mpr (Nat.factorial_ne_zero gap')
        have hden_w_pos : 0 < ∫ s in (0 : ℝ)..(T j₀), s ^ gap' * Real.exp (-β * s) := by
          refine intervalIntegral.integral_pos (hT_pos j₀)
            ((continuous_id.pow gap').mul (Real.continuous_exp.comp (continuous_const.mul continuous_id))).continuousOn
            (fun s hs => mul_nonneg (pow_nonneg hs.1.le gap') (Real.exp_pos _).le) ?_
          exact ⟨T j₀ / 2, ⟨by linarith [hT_pos j₀], by linarith [hT_pos j₀]⟩,
            mul_pos (pow_pos (by linarith [hT_pos j₀]) gap') (Real.exp_pos _)⟩
        have hpull : ∀ g, (∫ s in (0 : ℝ)..(T j₀), s ^ gap' / (gap'.factorial : ℝ) * Real.exp (-β * s) *
            conv u (expKernel g) (T j₀ - s)) =
            (gap'.factorial : ℝ)⁻¹ * ∫ s in (0 : ℝ)..(T j₀), s ^ gap' * Real.exp (-β * s) *
              conv u (expKernel g) (T j₀ - s) := fun g => by
          rw [← intervalIntegral.integral_const_mul]
          refine intervalIntegral.integral_congr fun s _ => by ring
        dsimp only [Pi.div_apply]
        rw [hpull (4 * Λ), hpull (2 * Λ), mul_div_mul_left _ _ (inv_ne_zero hfac_ne),
            div_div_div_cancel_right₀ hden_w_pos.ne']
      -- IVT gives β_star > Λ / 2 > 0 with R(β_star) = ρ
      have hev_lt := (tendsto_order.mp hR_tendsto).2 ρ hlim_lt
      rw [eventually_atTop] at hev_lt
      obtain ⟨B0, hB0⟩ := hev_lt
      let B : ℝ := max B0 (Λ / 2 + 1)
      have hB_gt : Λ / 2 < B := by dsimp only [B]; linarith [le_max_right B0 (Λ / 2 + 1)]
      have hR_hi : R B < ρ := hB0 B (le_max_left _ _)
      obtain ⟨β_star, hβ_mem, hR_eq⟩ := intermediate_value_Icc' hB_gt.le hR_cont.continuousOn ⟨hR_hi.le, hR_lo.le⟩
      have hβ_pos : 0 < β_star := lt_of_lt_of_le (by linarith) hβ_mem.1
      -- Extend γ_prev on [a j₀, a j₁) by β_star
      let γ_new : ℕ → ℝ := fun i => if i < a j₁ then β_star else γ_prev i
      refine ⟨γ_new, ?_, ?_⟩
      · intro i hi1 hi2
        dsimp only [γ_new]
        split_ifs with hlt
        · exact hβ_pos
        · exact hγ_pos i (show a j₁ ≤ i by omega) hi2
      · intro j hj
        by_cases hj_eq : j = j₀
        · subst hj_eq
          have hpre : ∀ i, a j₀ ≤ i → i < a j₁ → γ_new i = β_star := fun i _ hlt => if_pos hlt
          have htail_eq : multiExpConv γ_new (a j₁) (a_last - a j₁) = u := by
            ext t
            exact multiExpConv_congr (a_last - a j₁) (fun i hi _ => if_neg (by omega)) t
          have hsplit_idx : a_last - a j₀ = a j₁ - a j₀ + (a_last - a j₁) := by
            have hle : a j₁ ≤ a_last := ha_strict.monotone (show j₁ ≤ last by change j₁.val ≤ last.val; dsimp only [j₁, last]; omega)
            omega
          have hm_eq : multiExpConv γ_new (a j₀) (a_last - a j₀) = repeatExpConv β_star gap u := by
            ext t
            rw [hsplit_idx, multiExpConv_prepend_const ha_lt.le hpre (a_last - a j₁) t, htail_eq]
          rw [hm_eq,
              ← repeatExpConv_comm_expKernel β_star (4 * Λ) hu_cont gap (T j₀),
              ← repeatExpConv_comm_expKernel β_star (2 * Λ) hu_cont gap (T j₀)]
          exact hR_eq
        · have hj_ge : r - 1 - d ≤ j.val := by
            have hne : j.val ≠ r - 1 - (d + 1) := fun h => hj_eq (Fin.ext h)
            omega
          have ha_ge : a j₁ ≤ a j := ha_strict.monotone (show j₁ ≤ j by exact hj_ge)
          have hm_eq : multiExpConv γ_new (a j) (a_last - a j) = multiExpConv γ_prev (a j) (a_last - a j) := by
            ext t; exact multiExpConv_congr (a_last - a j) (fun i hi _ => if_neg (by omega)) t
          rw [hm_eq]
          exact hγ_match j hj_ge
  -- Obtain the constructed γs for all i ∈ [a 0, a_last]
  obtain ⟨γs, hγs_pos, hγs_match⟩ := hback (r - 1) (by omega)
  let M : ℕ := a_last + 1
  -- Build the two explicit non-explosive aliasing models differing ONLY at {a_last, M, M+1}
  let m₁ : Model :=
    { lam := fun k =>
        if k < a_last then (if a ⟨0, by omega⟩ ≤ k then γs k / 2 else 1)
        else if k = a_last then ρ / 2 * γs a_last
        else if k = M then Λ
        else if k = M + 1 then Λ
        else 1
      mu := fun k =>
        if k < a_last then (if a ⟨0, by omega⟩ ≤ k then γs k / 2 else 1)
        else if k = a_last then (1 - ρ / 2) * γs a_last
        else if k = M then Λ
        else if k = M + 1 then 3 * Λ
        else 1
      lam_pos := fun k => by
        split_ifs with h1 h2 h3 h4 h5
        · exact half_pos (hγs_pos k (by simpa using h2) (by omega))
        · exact zero_lt_one
        · exact mul_pos (half_pos hρ_pos) (hγs_pos a_last (by simpa using ha_strict.monotone (Fin.zero_le last)) le_rfl)
        · exact hΛ_pos
        · exact hΛ_pos
        · exact zero_lt_one
      mu_nonneg := fun k => by
        split_ifs with h1 h2 h3 h4 h5
        · exact (half_pos (hγs_pos k (by simpa using h2) (by omega))).le
        · exact zero_le_one
        · exact mul_nonneg (by linarith) (hγs_pos a_last (by simpa using ha_strict.monotone (Fin.zero_le last)) le_rfl).le
        · exact hΛ_pos.le
        · linarith
        · exact zero_le_one }
  let m₂ : Model :=
    { lam := fun k =>
        if k < a_last then (if a ⟨0, by omega⟩ ≤ k then γs k / 2 else 1)
        else if k = a_last then γs a_last / 2
        else if k = M then ρ * Λ
        else if k = M + 1 then Λ
        else 1
      mu := fun k =>
        if k < a_last then (if a ⟨0, by omega⟩ ≤ k then γs k / 2 else 1)
        else if k = a_last then γs a_last / 2
        else if k = M then (4 - ρ) * Λ
        else if k = M + 1 then Λ
        else 1
      lam_pos := fun k => by
        split_ifs with h1 h2 h3 h4 h5
        · exact half_pos (hγs_pos k (by simpa using h2) (by omega))
        · exact zero_lt_one
        · exact half_pos (hγs_pos a_last (by simpa using ha_strict.monotone (Fin.zero_le last)) le_rfl)
        · exact mul_pos hρ_pos hΛ_pos
        · exact hΛ_pos
        · exact zero_lt_one
      mu_nonneg := fun k => by
        split_ifs with h1 h2 h3 h4 h5
        · exact (half_pos (hγs_pos k (by simpa using h2) (by omega))).le
        · exact zero_le_one
        · exact (half_pos (hγs_pos a_last (by simpa using ha_strict.monotone (Fin.zero_le last)) le_rfl)).le
        · exact mul_nonneg (by linarith) hΛ_pos.le
        · exact hΛ_pos.le
        · exact zero_le_one }
  -- Verify key rate identities
  have hgam1_le : ∀ k, a ⟨0, by omega⟩ ≤ k → k ≤ a_last → m₁.gamma k = γs k := fun k hk1 hk2 => by
    simp only [Model.gamma, m₁]
    rcases lt_or_eq_of_le hk2 with hlt | rfl
    · simp only [hlt, hk1, ↓reduceIte]; ring
    · simp only [lt_self_iff_false, ↓reduceIte]; ring
  have hgam2_le : ∀ k, a ⟨0, by omega⟩ ≤ k → k ≤ a_last → m₂.gamma k = γs k := fun k hk1 hk2 => by
    simp only [Model.gamma, m₂]
    rcases lt_or_eq_of_le hk2 with hlt | rfl
    · simp only [hlt, hk1, ↓reduceIte]; ring
    · simp only [lt_self_iff_false, ↓reduceIte]; ring
  have hlam_lt : ∀ k, k < a_last → m₁.lam k = m₂.lam k := fun k hk => by
    simp only [m₁, m₂, hk, ↓reduceIte]
  have hgam1_M : m₁.gamma M = 2 * Λ := by
    have h1 : ¬ (M < a_last) := by omega
    have h2 : ¬ (M = a_last) := by omega
    simp only [Model.gamma, m₁, h1, h2, ↓reduceIte]; ring
  have hgam2_M : m₂.gamma M = 4 * Λ := by
    have h1 : ¬ (M < a_last) := by omega
    have h2 : ¬ (M = a_last) := by omega
    simp only [Model.gamma, m₂, h1, h2, ↓reduceIte]; ring
  have hgam1_M1 : m₁.gamma (M + 1) = 4 * Λ := by
    have h1 : ¬ (M + 1 < a_last) := by omega
    have h2 : ¬ (M + 1 = a_last) := by omega
    have h3 : ¬ (M + 1 = M) := by omega
    simp only [Model.gamma, m₁, h1, h2, h3, ↓reduceIte]; ring
  have hgam2_M1 : m₂.gamma (M + 1) = 2 * Λ := by
    have h1 : ¬ (M + 1 < a_last) := by omega
    have h2 : ¬ (M + 1 = a_last) := by omega
    have h3 : ¬ (M + 1 = M) := by omega
    simp only [Model.gamma, m₂, h1, h2, h3, ↓reduceIte]; ring
  have hlam_prod_eq : m₁.lam a_last * m₁.lam M = m₂.lam a_last * m₂.lam M := by
    have h1 : ¬ (M < a_last) := by omega
    have h2 : ¬ (M = a_last) := by omega
    simp only [m₁, m₂, lt_self_iff_false, h1, h2, ↓reduceIte]; ring
  have htail_lam : ∀ k, M + 1 ≤ k → m₁.lam k = m₂.lam k := fun k hk => by
    have h1 : ¬ (k < a_last) := by omega
    have h2 : ¬ (k = a_last) := by omega
    have h3 : ¬ (k = M) := by omega
    simp only [m₁, m₂, h1, h2, h3, ↓reduceIte]
  have htail_gam : ∀ k, M + 2 ≤ k → m₁.gamma k = m₂.gamma k := fun k hk => by
    have h1 : ¬ (k < a_last) := by omega
    have h2 : ¬ (k = a_last) := by omega
    have h3 : ¬ (k = M) := by omega
    have h4 : ¬ (k = M + 1) := by omega
    simp only [Model.gamma, m₁, m₂, h1, h2, h3, h4, ↓reduceIte]
  -- Non-explosiveness: for all k ≥ M + 2, (1 + mu k) / gamma k = 1
  have hne_tail : ∀ m : Model, (∀ k, M + 2 ≤ k → m.lam k = 1 ∧ m.mu k = 1) → m.NonExplosive := by
    intro m hm hsum
    have htend := hsum.tendsto_atTop_zero
    have hev : ∀ᶠ k : ℕ in atTop, (1 + m.mu k) / m.gamma k = 1 := by
      filter_upwards [eventually_ge_atTop (M + 2)] with k hk
      obtain ⟨hl, hu⟩ := hm k hk
      simp only [Model.gamma, hl, hu]; norm_num
    have h1 : Tendsto (fun k => (1 + m.mu k) / m.gamma k) atTop (nhds 1) :=
      tendsto_const_nhds.congr' (hev.mono fun _ h => h.symm)
    have h01 := tendsto_nhds_unique htend h1
    norm_num at h01
  have hne1 : m₁.NonExplosive := hne_tail m₁ fun k hk => by
    have h1 : ¬ (k < a_last) := by omega
    have h2 : ¬ (k = a_last) := by omega
    have h3 : ¬ (k = M) := by omega
    have h4 : ¬ (k = M + 1) := by omega
    simp [m₁, h1, h2, h3, h4]
  have hne2 : m₂.NonExplosive := hne_tail m₂ fun k hk => by
    have h1 : ¬ (k < a_last) := by omega
    have h2 : ¬ (k = a_last) := by omega
    have h3 : ¬ (k = M) := by omega
    have h4 : ¬ (k = M + 1) := by omega
    simp [m₂, h1, h2, h3, h4]
  -- Exact matching of q m₁ (a j) k (T j) = q m₂ (a j) k (T j)
  have hq_match : ∀ j : Fin r, ∀ k, q m₁ (a j) k (T j) = q m₂ (a j) k (T j) := by
    intro j k
    have haj_le : a j ≤ a_last := ha_strict.monotone (show j ≤ last by change j.val ≤ last.val; dsimp only [last]; omega)
    have ha0_le : a ⟨0, by omega⟩ ≤ a j := ha_strict.monotone (Fin.zero_le j)
    -- Step A: k ≤ a_last (identical rates)
    have hle_last : ∀ k' ≤ a_last, ∀ t, q m₁ (a j) k' t = q m₂ (a j) k' t := fun k' hk' t =>
      q_congr_rates (fun i _ hi => hlam_lt i (by omega))
        (fun i hi1 hi2 => by rw [hgam1_le i (by omega) (by omega), hgam2_le i (by omega) (by omega)]) t
    -- Step B: k = M = a_last + 1 at t = T j (via constant ratio ρ!)
    have hM_match : q m₁ (a j) M (T j) = q m₂ (a j) M (T j) := by
      have hM_eq : M = a_last + 1 := rfl
      rw [hM_eq, q_succ m₁ haj_le (T j), q_succ m₂ haj_le (T j), ← hM_eq, hgam1_M, hgam2_M]
      have hsub_eq : a_last = a j + (a_last - a j) := by omega
      have hq1_last : q m₁ (a j) a_last = fun s =>
          (∏ i ∈ Finset.Ico (a j) a_last, m₁.lam i) * multiExpConv γs (a j) (a_last - a j) s := by
        ext s
        conv_lhs => rw [hsub_eq]
        rw [q_eq_prod_multiExpConv m₁ (a j) (a_last - a j) s, ← hsub_eq]
        congr 1
        exact multiExpConv_congr (a_last - a j) (fun i hi1 hi2 => hgam1_le i (by omega) (by omega)) s
      have hq2_last : q m₂ (a j) a_last = q m₁ (a j) a_last := funext (fun s => (hle_last a_last le_rfl s).symm)
      rw [hq2_last, hq1_last, conv_const_mul_left, conv_const_mul_left]
      have hrat_j := hγs_match j (by omega)
      have hconv2_pos : 0 < conv (multiExpConv γs (a j) (a_last - a j)) (expKernel (2 * Λ)) (T j) :=
        conv_pos (multiExpConv_continuous γs (a j) _) (expKernel_continuous _)
          (fun _ ht => multiExpConv_pos γs (a j) _ ht) (fun _ _ => expKernel_pos _ _)
          (fun _ ht => multiExpConv_nonneg γs (a j) _ ht) (fun _ _ => (expKernel_pos _ _).le) (hT_pos j)
      have hconv_eq : conv (multiExpConv γs (a j) (a_last - a j)) (expKernel (4 * Λ)) (T j) =
          ρ * conv (multiExpConv γs (a j) (a_last - a j)) (expKernel (2 * Λ)) (T j) :=
        (div_eq_iff hconv2_pos.ne').mp hrat_j
      rw [hconv_eq]
      have hlam_rel : m₁.lam a_last = ρ * m₂.lam a_last := by
        simp only [m₁, m₂, lt_self_iff_false, ↓reduceIte]; ring
      rw [hlam_rel]; ring
    -- Step C: k = M + 1 = a_last + 2 for ALL t (exact convolution commutativity swap!)
    have hM1_all : ∀ t, q m₁ (a j) (M + 1) t = q m₂ (a j) (M + 1) t := fun t => by
      rw [q_succ m₁ (by omega) t, q_succ m₂ (by omega) t, hgam1_M1, hgam2_M1]
      have hq1_M : q m₁ (a j) M = fun s => m₁.lam a_last * conv (q m₁ (a j) a_last) (expKernel (2 * Λ)) s := by
        ext s; change q m₁ (a j) (a_last + 1) s = _; rw [q_succ m₁ haj_le s, ← hgam1_M]
      have hq2_M : q m₂ (a j) M = fun s => m₂.lam a_last * conv (q m₁ (a j) a_last) (expKernel (4 * Λ)) s := by
        ext s; change q m₂ (a j) (a_last + 1) s = _
        rw [q_succ m₂ haj_le s, ← hgam2_M, funext (fun x => (hle_last a_last le_rfl x).symm)]
      rw [hq1_M, hq2_M, conv_const_mul_left, conv_const_mul_left,
          conv_expKernel_comm (q_continuous m₁ (a j) a_last) (2 * Λ) (4 * Λ) t]
      have : m₁.lam M * (m₁.lam a_last * conv (conv (q m₁ (a j) a_last) (expKernel (4 * Λ))) (expKernel (2 * Λ)) t) =
          (m₁.lam a_last * m₁.lam M) * conv (conv (q m₁ (a j) a_last) (expKernel (4 * Λ))) (expKernel (2 * Λ)) t := by ring
      rw [this, hlam_prod_eq]; ring
    -- Step D: k ≥ M + 1 for ALL t by induction
    have hge_M1 : ∀ n t, q m₁ (a j) (M + 1 + n) t = q m₂ (a j) (M + 1 + n) t := by
      intro n
      induction n with
      | zero => simpa using hM1_all
      | succ n ih =>
        intro t
        have hidx : M + 1 + (n + 1) = (M + 1 + n) + 1 := by omega
        rw [hidx, q_succ m₁ (by omega) t, q_succ m₂ (by omega) t,
            funext ih, htail_lam (M + 1 + n) (by omega), htail_gam (M + 1 + n + 1) (by omega)]
    by_cases h1 : k ≤ a_last
    · exact hle_last k h1 (T j)
    · by_cases h2 : k = M
      · subst h2; exact hM_match
      · obtain ⟨n, rfl⟩ : ∃ n, k = M + 1 + n := ⟨k - (M + 1), by omega⟩
        exact hge_M1 n (T j)
  refine ⟨m₁, m₂, hne1, hne2, ?_, hq_match, ?_, ?_⟩
  · change m₁.gamma M ≠ m₂.gamma M
    rw [hgam1_M, hgam2_M]; linarith
  · intro j
    have hS : S m₁ (a j) (T j) = S m₂ (a j) (T j) := by
      unfold S; congr 1; exact funext (hq_match j)
    refine ⟨hS, fun k => ?_⟩
    unfold p; rw [hq_match j k, hS]
  · intro m_tail hm_tail k t
    have hm_tail' : M + 2 ≤ m_tail := by dsimp only [M, a_last, last]; omega
    refine q_congr_rates (fun i hi _ => htail_lam i (by omega))
      (fun i hi _ => htail_gam i (by omega)) t

/-! ### Watson's-Lemma Two-Term Expansion, Theorem 3(b2), Theorem 3(b4)(2), and Corollary 3.1 -/

/-- Exact 1-term Watson limit for `Z`: `γ * Z f T γ → f T` as `γ → +∞`. -/
lemma Z_mul_gamma_tendsto {f : ℝ → ℝ} (hf : Continuous f) {T : ℝ} (hT : 0 < T) :
    Tendsto (fun γ : ℝ => γ * Z f T γ) atTop (nhds (f T)) := by
  have hw := watson_ratio_tendsto 0 hf hT
  have h1 : Tendsto (fun γ : ℝ => 1 - Real.exp (-γ * T)) atTop (nhds (1 - 0)) := by
    refine tendsto_const_nhds.sub ?_
    have hmul : Tendsto (fun γ : ℝ => -γ * T) atTop atBot := by
      have : (fun γ : ℝ => -γ * T) = fun γ => -(γ * T) := by ext γ; ring
      rw [this]
      exact tendsto_neg_atTop_atBot.comp (Tendsto.atTop_mul_const hT tendsto_id)
    exact Real.tendsto_exp_atBot.comp hmul
  rw [sub_zero] at h1
  have hprod := hw.mul h1
  rw [mul_one] at hprod
  refine hprod.congr' ?_
  filter_upwards [eventually_gt_atTop (0 : ℝ)] with γ hγ
  have hden : ∫ s in (0 : ℝ)..T, s ^ 0 * Real.exp (-γ * s) = (1 - Real.exp (-γ * T)) / γ := by
    simp only [pow_zero, one_mul]
    have hftc := intervalIntegral.integral_eq_sub_of_hasDerivAt
      (f := fun s => -Real.exp (-γ * s) / γ) (f' := fun s => Real.exp (-γ * s))
      (fun x _ => by
        refine (((hasDerivAt_expKernel γ x).neg).div_const γ).congr_deriv ?_
        unfold expKernel; field_simp [hγ.ne'])
      ((Real.continuous_exp.comp (continuous_const.mul continuous_id)).intervalIntegrable 0 T)
    rw [hftc]; simp only [mul_zero, Real.exp_zero]; field_simp [hγ.ne']; ring
  have hnum : ∫ s in (0 : ℝ)..T, s ^ 0 * Real.exp (-γ * s) * f (T - s) = Z f T γ := by
    unfold Z; simp only [pow_zero, one_mul]
  have h1m_ne : 1 - Real.exp (-γ * T) ≠ 0 := by
    have : Real.exp (-γ * T) < 1 := Real.exp_lt_one_iff.mpr (by nlinarith)
    linarith
  have h1m_ne' : 1 - Real.exp (-(γ * T)) ≠ 0 := by simpa [neg_mul] using h1m_ne
  rw [hnum, hden]
  field_simp [hγ.ne', h1m_ne, h1m_ne']

/-- Exact 1-step IBP identity: `γ * Z f T γ = f T - exp(-γ T) * f 0 - Z f' T γ`. -/
lemma Z_ibp_identity {f f' : ℝ → ℝ} (hf' : Continuous f')
    (hderiv : ∀ t, HasDerivAt f (f' t) t) (T γ : ℝ) :
    γ * Z f T γ = f T - Real.exp (-γ * T) * f 0 - Z f' T γ := by
  have hu : ∀ u ∈ Set.uIcc (0 : ℝ) T,
      HasDerivAt (fun x => Real.exp (-γ * x)) (-γ * Real.exp (-γ * u)) u :=
    fun u _ => hasDerivAt_expKernel γ u
  have hv : ∀ u ∈ Set.uIcc (0 : ℝ) T,
      HasDerivAt (fun x => f (T - x)) (-f' (T - u)) u := fun u _ => by
    have hsub : HasDerivAt (fun x : ℝ => T - x) (-1) u :=
      ((hasDerivAt_const u T).sub (hasDerivAt_id u)).congr_deriv (by ring)
    have hcomp := (hderiv (T - u)).comp u hsub
    simpa [Function.comp_def] using hcomp.congr_deriv (by ring)
  have hu'_int : IntervalIntegrable (fun u => -γ * Real.exp (-γ * u)) volume 0 T :=
    (continuous_const.mul (Real.continuous_exp.comp (continuous_const.mul continuous_id))).intervalIntegrable 0 T
  have hv'_int : IntervalIntegrable (fun u => -f' (T - u)) volume 0 T :=
    (hf'.comp (continuous_const.sub continuous_id)).neg.intervalIntegrable 0 T
  have hibp := intervalIntegral.integral_mul_deriv_eq_deriv_mul hu hv hu'_int hv'_int
  have hL : ∫ u in (0 : ℝ)..T, Real.exp (-γ * u) * (-f' (T - u)) = -Z f' T γ := by
    have : (fun u => Real.exp (-γ * u) * (-f' (T - u))) = fun u => -(Real.exp (-γ * u) * f' (T - u)) := by
      ext u; ring
    rw [this, intervalIntegral.integral_neg]; rfl
  have hR : ∫ u in (0 : ℝ)..T, -γ * Real.exp (-γ * u) * f (T - u) = -(γ * Z f T γ) := by
    have : (fun u => -γ * Real.exp (-γ * u) * f (T - u)) = fun u => (-γ) * (Real.exp (-γ * u) * f (T - u)) := by
      ext u; ring
    rw [this, intervalIntegral.integral_const_mul]; unfold Z; ring
  rw [hL, hR, sub_self, mul_zero, Real.exp_zero, one_mul, sub_zero] at hibp
  linarith

/-- Polynomial-times-exponential decay: `γ ^ n * exp (-γ * T) → 0` as `γ → +∞` for `T > 0`. -/
lemma pow_mul_exp_neg_tendsto_zero (n : ℕ) {T : ℝ} (hT : 0 < T) :
    Tendsto (fun γ : ℝ => γ ^ n * Real.exp (-γ * T)) atTop (nhds 0) := by
  have hbase : Tendsto (fun x : ℝ => x ^ n * Real.exp (-x)) atTop (nhds 0) := by
    simpa [Real.exp_neg, div_eq_mul_inv] using
      (Real.tendsto_pow_mul_exp_neg_atTop_nhds_zero n)
  have hcomp := hbase.comp (Tendsto.atTop_mul_const hT tendsto_id)
  have hmul := hcomp.const_mul (T ^ n)⁻¹
  rw [mul_zero] at hmul
  refine hmul.congr fun γ => ?_
  dsimp only [Function.comp_def, id]
  have hne : T ^ n ≠ 0 := (pow_pos hT n).ne'
  have hneg : -(γ * T) = -γ * T := by ring
  rw [hneg, mul_pow]
  field_simp [hne]

/-- Two-term Watson expansion for any `C¹` function `f`:
`γ * (γ * Z f T γ - f T) → -f' T` as `γ → +∞`. -/
lemma Z_two_term_tendsto {f f' : ℝ → ℝ} (hf' : Continuous f')
    (hderiv : ∀ t, HasDerivAt f (f' t) t) {T : ℝ} (hT : 0 < T) :
    Tendsto (fun γ : ℝ => γ * (γ * Z f T γ - f T)) atTop (nhds (-f' T)) := by
  have h1 := (pow_mul_exp_neg_tendsto_zero 1 hT).mul_const (f 0)
  rw [zero_mul] at h1
  have h2 := Z_mul_gamma_tendsto hf' hT
  have hcomb := h1.neg.sub h2
  rw [neg_zero, zero_sub] at hcomb
  refine hcomb.congr fun γ => ?_
  have hibp := Z_ibp_identity hf' hderiv T γ
  have : γ * Z f T γ - f T = -Real.exp (-γ * T) * f 0 - Z f' T γ := by linarith
  rw [this]; ring

/-- Limit of `f(T) / Z f T γ - γ` as `γ → +∞` equals `f'(T) / f(T)`. -/
lemma Z_inv_sub_gamma_tendsto {f f' : ℝ → ℝ} (hf : Continuous f) (hf' : Continuous f')
    (hderiv : ∀ t, HasDerivAt f (f' t) t) {T : ℝ} (hT : 0 < T) (hfT : 0 < f T) :
    Tendsto (fun γ : ℝ => f T / Z f T γ - γ) atTop (nhds (f' T / f T)) := by
  have hnum := (Z_two_term_tendsto hf' hderiv hT).neg
  have hden := Z_mul_gamma_tendsto hf hT
  have hdiv := hnum.div hden hfT.ne'
  rw [neg_neg] at hdiv
  refine hdiv.congr' ?_
  have hev_pos : ∀ᶠ γ : ℝ in atTop, 0 < γ * Z f T γ :=
    (tendsto_order.mp hden).1 0 hfT
  filter_upwards [eventually_gt_atTop (0 : ℝ), hev_pos] with γ hγ hγZ
  have hZ_ne : Z f T γ ≠ 0 := fun h => by rw [h, mul_zero] at hγZ; linarith
  dsimp only [Pi.div_apply]
  field_simp [hγ.ne', hZ_ne]
  ring

/-- Limit of `γ * (Z f₀ T₁ γ / Z f₁ T₂ γ - f₀(T₁)/f₁(T₂))` as `γ → +∞` equals
`(f₀(T₁)/f₁(T₂)) * (f₁'(T₂)/f₁(T₂) - f₀'(T₁)/f₀(T₁))`. -/
lemma Z_ratio_two_term_tendsto {f₀ f₀' f₁ f₁' : ℝ → ℝ}
    (hf₀' : Continuous f₀') (hd₀ : ∀ t, HasDerivAt f₀ (f₀' t) t)
    (hf₁ : Continuous f₁) (hf₁' : Continuous f₁') (hd₁ : ∀ t, HasDerivAt f₁ (f₁' t) t)
    {T₁ T₂ : ℝ} (hT₁ : 0 < T₁) (hT₂ : 0 < T₂) (hf₁T : 0 < f₁ T₂) :
    Tendsto (fun γ : ℝ => γ * (Z f₀ T₁ γ / Z f₁ T₂ γ - f₀ T₁ / f₁ T₂)) atTop
      (nhds ((f₀ T₁ * f₁' T₂ - f₀' T₁ * f₁ T₂) / (f₁ T₂) ^ 2)) := by
  have hA0 := Z_two_term_tendsto hf₀' hd₀ hT₁
  have hA1 := Z_two_term_tendsto hf₁' hd₁ hT₂
  have hD1 := Z_mul_gamma_tendsto hf₁ hT₂
  have hnum := (hA0.mul_const (f₁ T₂)).sub (hA1.const_mul (f₀ T₁))
  have hden := hD1.const_mul (f₁ T₂)
  have hdiv := hnum.div hden (mul_pos hf₁T hf₁T).ne'
  have hlim_eq : (-f₀' T₁ * f₁ T₂ - f₀ T₁ * -f₁' T₂) / (f₁ T₂ * f₁ T₂) =
      (f₀ T₁ * f₁' T₂ - f₀' T₁ * f₁ T₂) / (f₁ T₂) ^ 2 := by ring
  rw [hlim_eq] at hdiv
  refine hdiv.congr' ?_
  have hev_pos : ∀ᶠ γ : ℝ in atTop, 0 < γ * Z f₁ T₂ γ :=
    (tendsto_order.mp hD1).1 0 hf₁T
  filter_upwards [eventually_gt_atTop (0 : ℝ), hev_pos] with γ hγ hγZ
  have hZ_ne : Z f₁ T₂ γ ≠ 0 := fun h => by rw [h, mul_zero] at hγZ; linarith
  dsimp only [Pi.div_apply]
  field_simp [hγ.ne', hZ_ne, hf₁T.ne']
  ring

/-- Inductive step data for unified Watson's-Lemma joint aliasing (Theorems 3(b2) & 3(b4)(2)). -/
private structure WatsonAliasStep (T₁ T₂ κ : ℝ) where
  γ₁ : ℝ
  γ₂ : ℝ
  f₀ : ℝ → ℝ
  f₀' : ℝ → ℝ
  f₁ : ℝ → ℝ
  f₁' : ℝ → ℝ
  g₀ : ℝ → ℝ
  g₀' : ℝ → ℝ
  g₁ : ℝ → ℝ
  g₁' : ℝ → ℝ
  hγ₁_pos : 0 < γ₁
  hγ₂_pos : 0 < γ₂
  hf₀_c : Continuous f₀
  hf₀'_c : Continuous f₀'
  hf₀_d : ∀ t, HasDerivAt f₀ (f₀' t) t
  hf₀_pos : ∀ t, 0 < t → 0 < f₀ t
  hf₀_nn : ∀ t, 0 ≤ t → 0 ≤ f₀ t
  hf₁_c : Continuous f₁
  hf₁'_c : Continuous f₁'
  hf₁_d : ∀ t, HasDerivAt f₁ (f₁' t) t
  hf₁_pos : ∀ t, 0 < t → 0 < f₁ t
  hf₁_nn : ∀ t, 0 ≤ t → 0 ≤ f₁ t
  hg₀_c : Continuous g₀
  hg₀'_c : Continuous g₀'
  hg₀_d : ∀ t, HasDerivAt g₀ (g₀' t) t
  hg₀_pos : ∀ t, 0 < t → 0 < g₀ t
  hg₀_nn : ∀ t, 0 ≤ t → 0 ≤ g₀ t
  hg₁_c : Continuous g₁
  hg₁'_c : Continuous g₁'
  hg₁_d : ∀ t, HasDerivAt g₁ (g₁' t) t
  hg₁_pos : ∀ t, 0 < t → 0 < g₁ t
  hg₁_nn : ∀ t, 0 ≤ t → 0 ≤ g₁ t
  hmatch₀ : g₀ T₁ = f₀ T₁
  hmatch₁ : g₁ T₂ = κ * f₁ T₂
  hdiff₁ : f₁' T₂ / f₁ T₂ < f₀' T₁ / f₀ T₁
  hdiff₂ : g₁' T₂ / g₁ T₂ < g₀' T₁ / g₀ T₁

private noncomputable def watsonAliasAdvance {T₁ T₂ κ : ℝ} (hT₁ : 0 < T₁) (hT₂ : 0 < T₂)
    (hκ : 0 < κ) (st : WatsonAliasStep T₁ T₂ κ) :
    { p : WatsonAliasStep T₁ T₂ κ × ℝ × ℝ //
      0 < p.2.1 ∧ p.2.1 ≤ st.γ₁ / 2 ∧
      0 < p.2.2 ∧ p.2.2 ≤ st.γ₂ / 2 ∧
      p.1.f₀ = (fun t => p.2.1 * conv st.f₀ (expKernel p.1.γ₁) t) ∧
      p.1.f₁ = (fun t => p.2.1 * conv st.f₁ (expKernel p.1.γ₁) t) ∧
      p.1.g₀ = (fun t => p.2.2 * conv st.g₀ (expKernel p.1.γ₂) t) ∧
      p.1.g₁ = (fun t => p.2.2 * conv st.g₁ (expKernel p.1.γ₂) t) } := by
  let L : ℝ := st.f₀ T₁ / st.f₁ T₂
  have hL_pos : 0 < L := div_pos (st.hf₀_pos T₁ hT₁) (st.hf₁_pos T₂ hT₂)
  let H₁ : ℝ → ℝ := fun γ => Z st.f₀ T₁ γ / Z st.f₁ T₂ γ
  let H₂ : ℝ → ℝ := fun γ => κ * (Z st.g₀ T₁ γ / Z st.g₁ T₂ γ)
  have hH1_c : Continuous H₁ :=
    (Z_continuous st.hf₀_c hT₁.le).div (Z_continuous st.hf₁_c hT₂.le)
      (fun γ => (Z_pos st.hf₁_c st.hf₁_pos st.hf₁_nn hT₂ γ).ne')
  have hH2_c : Continuous H₂ :=
    continuous_const.mul ((Z_continuous st.hg₀_c hT₁.le).div (Z_continuous st.hg₁_c hT₂.le)
      (fun γ => (Z_pos st.hg₁_c st.hg₁_pos st.hg₁_nn hT₂ γ).ne'))
  -- H₁(γ) → L and γ*(H₁(γ) - L) → negative limit
  have hH1_lim : Tendsto H₁ atTop (nhds L) := by
    have h0 := Z_mul_gamma_tendsto st.hf₀_c hT₁
    have h1 := Z_mul_gamma_tendsto st.hf₁_c hT₂
    refine (h0.div h1 (st.hf₁_pos T₂ hT₂).ne').congr' ?_
    filter_upwards [eventually_gt_atTop (0 : ℝ)] with γ hγ
    dsimp only [H₁, Pi.div_apply]; exact mul_div_mul_left _ _ hγ.ne'
  have hH2_lim : Tendsto H₂ atTop (nhds L) := by
    have h0 := Z_mul_gamma_tendsto st.hg₀_c hT₁
    have h1 := Z_mul_gamma_tendsto st.hg₁_c hT₂
    have hdiv := (h0.div h1 (st.hg₁_pos T₂ hT₂).ne').const_mul κ
    have hLeq : κ * (st.g₀ T₁ / st.g₁ T₂) = L := by
      rw [st.hmatch₀, st.hmatch₁]; dsimp only [L]; field_simp [hκ.ne', (st.hf₁_pos T₂ hT₂).ne']
    rw [hLeq] at hdiv
    refine hdiv.congr' ?_
    filter_upwards [eventually_gt_atTop (0 : ℝ)] with γ hγ
    dsimp only [H₂, Pi.div_apply]; congr 1; exact mul_div_mul_left _ _ hγ.ne'
  have hH1_below : ∀ᶠ γ : ℝ in atTop, H₁ γ < L := by
    have h2 := Z_ratio_two_term_tendsto st.hf₀'_c st.hf₀_d st.hf₁_c st.hf₁'_c st.hf₁_d
      hT₁ hT₂ (st.hf₁_pos T₂ hT₂)
    have hlim_neg : (st.f₀ T₁ * st.f₁' T₂ - st.f₀' T₁ * st.f₁ T₂) / (st.f₁ T₂) ^ 2 < 0 := by
      refine div_neg_of_neg_of_pos ?_ (sq_pos_of_pos (st.hf₁_pos T₂ hT₂))
      have := (div_lt_div_iff₀ (st.hf₁_pos T₂ hT₂) (st.hf₀_pos T₁ hT₁)).mp st.hdiff₁
      linarith
    have hev := (tendsto_order.mp h2).2 0 hlim_neg
    filter_upwards [eventually_gt_atTop (0 : ℝ), hev] with γ hγ hneg
    have hsub : H₁ γ - L < 0 := neg_of_mul_neg_right hneg hγ.le
    linarith
  have hH2_below : ∀ᶠ γ : ℝ in atTop, H₂ γ < L := by
    have h2 := Z_ratio_two_term_tendsto st.hg₀'_c st.hg₀_d st.hg₁_c st.hg₁'_c st.hg₁_d
      hT₁ hT₂ (st.hg₁_pos T₂ hT₂)
    have hlim_neg : (st.g₀ T₁ * st.g₁' T₂ - st.g₀' T₁ * st.g₁ T₂) / (st.g₁ T₂) ^ 2 < 0 := by
      refine div_neg_of_neg_of_pos ?_ (sq_pos_of_pos (st.hg₁_pos T₂ hT₂))
      have := (div_lt_div_iff₀ (st.hg₁_pos T₂ hT₂) (st.hg₀_pos T₁ hT₁)).mp st.hdiff₂
      linarith
    have hev := (tendsto_order.mp h2).2 0 hlim_neg
    filter_upwards [eventually_gt_atTop (0 : ℝ), hev] with γ hγ hneg
    have hsub : Z st.g₀ T₁ γ / Z st.g₁ T₂ γ - st.g₀ T₁ / st.g₁ T₂ < 0 := neg_of_mul_neg_right hneg hγ.le
    have hLeq : κ * (st.g₀ T₁ / st.g₁ T₂) = L := by
      rw [st.hmatch₀, st.hmatch₁]; dsimp only [L]; field_simp [hκ.ne', (st.hf₁_pos T₂ hT₂).ne']
    have := mul_lt_mul_of_pos_left hsub hκ
    dsimp only [H₂]; linarith
  -- Next step derivative-ratio inequalities hold for all sufficiently large γ
  have hdiff1_ev : ∀ᶠ γ : ℝ in atTop, st.f₁ T₂ / Z st.f₁ T₂ γ < st.f₀ T₁ / Z st.f₀ T₁ γ := by
    have h1 := (Z_inv_sub_gamma_tendsto st.hf₁_c st.hf₁'_c st.hf₁_d hT₂ (st.hf₁_pos T₂ hT₂)).sub
      (Z_inv_sub_gamma_tendsto st.hf₀_c st.hf₀'_c st.hf₀_d hT₁ (st.hf₀_pos T₁ hT₁))
    have hev := (tendsto_order.mp h1).2 0 (sub_neg.mpr st.hdiff₁)
    filter_upwards [hev] with γ hlt
    linarith
  have hdiff2_ev : ∀ᶠ γ : ℝ in atTop, st.g₁ T₂ / Z st.g₁ T₂ γ < st.g₀ T₁ / Z st.g₀ T₁ γ := by
    have h1 := (Z_inv_sub_gamma_tendsto st.hg₁_c st.hg₁'_c st.hg₁_d hT₂ (st.hg₁_pos T₂ hT₂)).sub
      (Z_inv_sub_gamma_tendsto st.hg₀_c st.hg₀'_c st.hg₀_d hT₁ (st.hg₀_pos T₁ hT₁))
    have hev := (tendsto_order.mp h1).2 0 (sub_neg.mpr st.hdiff₂)
    filter_upwards [hev] with γ hlt
    linarith
  have hall_ev := (hH1_below.and hH2_below).and ((hdiff1_ev.and hdiff2_ev).and (eventually_gt_atTop (1 : ℝ)))
  rw [eventually_atTop] at hall_ev
  let M : ℝ := max 1 (Classical.choose hall_ev)
  have hM_spec : ∀ γ ≥ M,
      (H₁ γ < L ∧ H₂ γ < L) ∧
      (st.f₁ T₂ / Z st.f₁ T₂ γ < st.f₀ T₁ / Z st.f₀ T₁ γ ∧
       st.g₁ T₂ / Z st.g₁ T₂ γ < st.g₀ T₁ / Z st.g₀ T₁ γ) ∧ 1 < γ := fun γ hγ =>
    Classical.choose_spec hall_ev γ (le_trans (le_max_right _ _) hγ)
  -- Pick shared target value y_star ∈ (max (H₁ M) (H₂ M), L)
  let y_star : ℝ := (max (H₁ M) (H₂ M) + L) / 2
  have hM_lo1 : H₁ M < y_star := by
    have h1 := (hM_spec M le_rfl).1.1
    have h2 := (hM_spec M le_rfl).1.2
    have hmax : max (H₁ M) (H₂ M) < L := max_lt h1 h2
    dsimp only [y_star]; linarith [le_max_left (H₁ M) (H₂ M)]
  have hM_lo2 : H₂ M < y_star := by
    have h1 := (hM_spec M le_rfl).1.1
    have h2 := (hM_spec M le_rfl).1.2
    have hmax : max (H₁ M) (H₂ M) < L := max_lt h1 h2
    dsimp only [y_star]; linarith [le_max_right (H₁ M) (H₂ M)]
  have hy_lt_L : y_star < L := by
    have hmax : max (H₁ M) (H₂ M) < L := max_lt (hM_spec M le_rfl).1.1 (hM_spec M le_rfl).1.2
    dsimp only [y_star]; linarith
  -- IVT gives γ₁ ≥ M with H₁ γ₁ = y_star and γ₂ ≥ M with H₂ γ₂ = y_star
  have hex1 : ∃ γ ≥ M, H₁ γ = y_star := by
    have hev := (tendsto_order.mp hH1_lim).1 y_star hy_lt_L
    rw [eventually_atTop] at hev
    obtain ⟨B0, hB0⟩ := hev
    let B := max B0 (M + 1)
    have hBM : M ≤ B := by dsimp only [B]; linarith [le_max_right B0 (M + 1)]
    have hB_gt : y_star < H₁ B := hB0 B (le_max_left _ _)
    obtain ⟨γ, hγ_mem, hγ_eq⟩ := intermediate_value_Icc hBM hH1_c.continuousOn ⟨hM_lo1.le, hB_gt.le⟩
    exact ⟨γ, hγ_mem.1, hγ_eq⟩
  have hex2 : ∃ γ ≥ M, H₂ γ = y_star := by
    have hev := (tendsto_order.mp hH2_lim).1 y_star hy_lt_L
    rw [eventually_atTop] at hev
    obtain ⟨B0, hB0⟩ := hev
    let B := max B0 (M + 1)
    have hBM : M ≤ B := by dsimp only [B]; linarith [le_max_right B0 (M + 1)]
    have hB_gt : y_star < H₂ B := hB0 B (le_max_left _ _)
    obtain ⟨γ, hγ_mem, hγ_eq⟩ := intermediate_value_Icc hBM hH2_c.continuousOn ⟨hM_lo2.le, hB_gt.le⟩
    exact ⟨γ, hγ_mem.1, hγ_eq⟩
  let γ₁ := Classical.choose hex1
  have hγ₁ : γ₁ ≥ M ∧ H₁ γ₁ = y_star := Classical.choose_spec hex1
  let γ₂ := Classical.choose hex2
  have hγ₂ : γ₂ ≥ M ∧ H₂ γ₂ = y_star := Classical.choose_spec hex2
  have hγ₁_pos : 0 < γ₁ := lt_trans zero_lt_one (hM_spec γ₁ hγ₁.1).2.2
  have hγ₂_pos : 0 < γ₂ := lt_trans zero_lt_one (hM_spec γ₂ hγ₂.1).2.2
  -- Choose λ₁ ∈ (0, γ_prev₁ / 2] and λ₂ = r_ratio * λ₁ ∈ (0, γ_prev₂ / 2]
  have hZ1_pos := Z_pos st.hf₁_c st.hf₁_pos st.hf₁_nn hT₂ γ₁
  have hZg1_pos := Z_pos st.hg₁_c st.hg₁_pos st.hg₁_nn hT₂ γ₂
  let r_rat : ℝ := κ * Z st.f₁ T₂ γ₁ / Z st.g₁ T₂ γ₂
  have hr_pos : 0 < r_rat := div_pos (mul_pos hκ hZ1_pos) hZg1_pos
  let lam₁ : ℝ := min (st.γ₁ / 2) (st.γ₂ / (2 * r_rat))
  let lam₂ : ℝ := r_rat * lam₁
  have hlam₁_pos : 0 < lam₁ := lt_min (half_pos st.hγ₁_pos) (div_pos st.hγ₂_pos (mul_pos zero_lt_two hr_pos))
  have hlam₁_le : lam₁ ≤ st.γ₁ / 2 := min_le_left _ _
  have hlam₂_pos : 0 < lam₂ := mul_pos hr_pos hlam₁_pos
  have hlam₂_le : lam₂ ≤ st.γ₂ / 2 := by
    have h1 : lam₁ ≤ st.γ₂ / (2 * r_rat) := min_le_right _ _
    have h2 : r_rat * (st.γ₂ / (2 * r_rat)) = st.γ₂ / 2 := by field_simp [hr_pos.ne']
    dsimp only [lam₂]
    have := mul_le_mul_of_nonneg_left h1 hr_pos.le
    linarith
  -- Define next functions and verify matching & derivative invariants
  let f₀_n : ℝ → ℝ := fun t => lam₁ * conv st.f₀ (expKernel γ₁) t
  let f₀'_n : ℝ → ℝ := fun t => lam₁ * (st.f₀ t - γ₁ * conv st.f₀ (expKernel γ₁) t)
  let f₁_n : ℝ → ℝ := fun t => lam₁ * conv st.f₁ (expKernel γ₁) t
  let f₁'_n : ℝ → ℝ := fun t => lam₁ * (st.f₁ t - γ₁ * conv st.f₁ (expKernel γ₁) t)
  let g₀_n : ℝ → ℝ := fun t => lam₂ * conv st.g₀ (expKernel γ₂) t
  let g₀'_n : ℝ → ℝ := fun t => lam₂ * (st.g₀ t - γ₂ * conv st.g₀ (expKernel γ₂) t)
  let g₁_n : ℝ → ℝ := fun t => lam₂ * conv st.g₁ (expKernel γ₂) t
  let g₁'_n : ℝ → ℝ := fun t => lam₂ * (st.g₁ t - γ₂ * conv st.g₁ (expKernel γ₂) t)
  have hm1_eq : g₁_n T₂ = κ * f₁_n T₂ := by
    dsimp only [g₁_n, f₁_n, lam₂, r_rat]
    rw [← Z_eq_conv, ← Z_eq_conv]
    field_simp [hZg1_pos.ne']
  have hm0_eq : g₀_n T₁ = f₀_n T₁ := by
    dsimp only [g₀_n, f₀_n, lam₂, r_rat]
    rw [← Z_eq_conv, ← Z_eq_conv]
    have hH_eq : κ * (Z st.g₀ T₁ γ₂ / Z st.g₁ T₂ γ₂) = Z st.f₀ T₁ γ₁ / Z st.f₁ T₂ γ₁ :=
      hγ₂.2.trans hγ₁.2.symm
    have hcross : κ * Z st.g₀ T₁ γ₂ * Z st.f₁ T₂ γ₁ = Z st.f₀ T₁ γ₁ * Z st.g₁ T₂ γ₂ := by
      have h1 : κ * Z st.g₀ T₁ γ₂ / Z st.g₁ T₂ γ₂ = Z st.f₀ T₁ γ₁ / Z st.f₁ T₂ γ₁ := by
        simpa [mul_div_assoc] using hH_eq
      exact (div_eq_div_iff hZg1_pos.ne' hZ1_pos.ne').mp h1
    field_simp [hZg1_pos.ne']
    linarith [congrArg (· * lam₁) hcross]
  have hd1_next : f₁'_n T₂ / f₁_n T₂ < f₀'_n T₁ / f₀_n T₁ := by
    have hZ0_pos := Z_pos st.hf₀_c st.hf₀_pos st.hf₀_nn hT₁ γ₁
    have he1 : f₁'_n T₂ / f₁_n T₂ = st.f₁ T₂ / Z st.f₁ T₂ γ₁ - γ₁ := by
      dsimp only [f₁'_n, f₁_n]; rw [← Z_eq_conv, mul_div_mul_left _ _ hlam₁_pos.ne', sub_div, mul_div_cancel_right₀ _ hZ1_pos.ne']
    have he0 : f₀'_n T₁ / f₀_n T₁ = st.f₀ T₁ / Z st.f₀ T₁ γ₁ - γ₁ := by
      dsimp only [f₀'_n, f₀_n]; rw [← Z_eq_conv, mul_div_mul_left _ _ hlam₁_pos.ne', sub_div, mul_div_cancel_right₀ _ hZ0_pos.ne']
    rw [he1, he0]
    linarith [(hM_spec γ₁ hγ₁.1).2.1.1]
  have hd2_next : g₁'_n T₂ / g₁_n T₂ < g₀'_n T₁ / g₀_n T₁ := by
    have hZg0_pos := Z_pos st.hg₀_c st.hg₀_pos st.hg₀_nn hT₁ γ₂
    have he1 : g₁'_n T₂ / g₁_n T₂ = st.g₁ T₂ / Z st.g₁ T₂ γ₂ - γ₂ := by
      dsimp only [g₁'_n, g₁_n]; rw [← Z_eq_conv, mul_div_mul_left _ _ hlam₂_pos.ne', sub_div, mul_div_cancel_right₀ _ hZg1_pos.ne']
    have he0 : g₀'_n T₁ / g₀_n T₁ = st.g₀ T₁ / Z st.g₀ T₁ γ₂ - γ₂ := by
      dsimp only [g₀'_n, g₀_n]; rw [← Z_eq_conv, mul_div_mul_left _ _ hlam₂_pos.ne', sub_div, mul_div_cancel_right₀ _ hZg0_pos.ne']
    rw [he1, he0]
    linarith [(hM_spec γ₂ hγ₂.1).2.1.2]
  exact ⟨(⟨γ₁, γ₂, f₀_n, f₀'_n, f₁_n, f₁'_n, g₀_n, g₀'_n, g₁_n, g₁'_n,
    hγ₁_pos, hγ₂_pos,
    continuous_const.mul (continuous_conv_expKernel st.hf₀_c γ₁),
    continuous_const.mul (st.hf₀_c.sub (continuous_const.mul (continuous_conv_expKernel st.hf₀_c γ₁))),
    fun t => (hasDerivAt_conv_expKernel st.hf₀_c γ₁ t).const_mul lam₁,
    fun t ht => mul_pos hlam₁_pos (conv_pos st.hf₀_c (expKernel_continuous _) st.hf₀_pos (fun _ _ => expKernel_pos _ _) st.hf₀_nn (fun _ _ => (expKernel_pos _ _).le) ht),
    fun t ht => mul_nonneg hlam₁_pos.le (conv_nonneg st.hf₀_nn (fun _ _ => (expKernel_pos _ _).le) ht),
    continuous_const.mul (continuous_conv_expKernel st.hf₁_c γ₁),
    continuous_const.mul (st.hf₁_c.sub (continuous_const.mul (continuous_conv_expKernel st.hf₁_c γ₁))),
    fun t => (hasDerivAt_conv_expKernel st.hf₁_c γ₁ t).const_mul lam₁,
    fun t ht => mul_pos hlam₁_pos (conv_pos st.hf₁_c (expKernel_continuous _) st.hf₁_pos (fun _ _ => expKernel_pos _ _) st.hf₁_nn (fun _ _ => (expKernel_pos _ _).le) ht),
    fun t ht => mul_nonneg hlam₁_pos.le (conv_nonneg st.hf₁_nn (fun _ _ => (expKernel_pos _ _).le) ht),
    continuous_const.mul (continuous_conv_expKernel st.hg₀_c γ₂),
    continuous_const.mul (st.hg₀_c.sub (continuous_const.mul (continuous_conv_expKernel st.hg₀_c γ₂))),
    fun t => (hasDerivAt_conv_expKernel st.hg₀_c γ₂ t).const_mul lam₂,
    fun t ht => mul_pos hlam₂_pos (conv_pos st.hg₀_c (expKernel_continuous _) st.hg₀_pos (fun _ _ => expKernel_pos _ _) st.hg₀_nn (fun _ _ => (expKernel_pos _ _).le) ht),
    fun t ht => mul_nonneg hlam₂_pos.le (conv_nonneg st.hg₀_nn (fun _ _ => (expKernel_pos _ _).le) ht),
    continuous_const.mul (continuous_conv_expKernel st.hg₁_c γ₂),
    continuous_const.mul (st.hg₁_c.sub (continuous_const.mul (continuous_conv_expKernel st.hg₁_c γ₂))),
    fun t => (hasDerivAt_conv_expKernel st.hg₁_c γ₂ t).const_mul lam₂,
    fun t ht => mul_pos hlam₂_pos (conv_pos st.hg₁_c (expKernel_continuous _) st.hg₁_pos (fun _ _ => expKernel_pos _ _) st.hg₁_nn (fun _ _ => (expKernel_pos _ _).le) ht),
    fun t ht => mul_nonneg hlam₂_pos.le (conv_nonneg st.hg₁_nn (fun _ _ => (expKernel_pos _ _).le) ht),
    hm0_eq, hm1_eq, hd1_next, hd2_next⟩, lam₁, lam₂),
    hlam₁_pos, hlam₁_le, hlam₂_pos, hlam₂_le, rfl, rfl, rfl, rfl⟩

private noncomputable def watsonAliasSeq {T₁ T₂ κ : ℝ} (hT₁ : 0 < T₁) (hT₂ : 0 < T₂) (hκ : 0 < κ)
    (base : WatsonAliasStep T₁ T₂ κ) : ℕ → WatsonAliasStep T₁ T₂ κ
  | 0 => base
  | n + 1 => (watsonAliasAdvance hT₁ hT₂ hκ (watsonAliasSeq hT₁ hT₂ hκ base n)).1.1

/-- Unified Theorem 3(b2) & Theorem 3(b4)(2) (Watson's-Lemma Joint Inductive Aliasing):
For any `(k0, T₁)` and `(k1, T₂)` (`T₁, T₂ > 0`) and `κ ∈ (0, 1]`, whenever EITHER
- **Theorem 3(b2)**: `k1 ≥ k0 + 2` and `κ = 1` (arbitrary `T₁, T₂ > 0`), OR
- **Theorem 3(b4)(2)**: `k1 = k0 + 1` and `κ ∈ (0, 1)` (missing `S_{k0+1}(T₂)`),
there exist TWO DISTINCT non-explosive models `m₁, m₂` satisfying:
- `q m₂ k0 k T₁ = q m₁ k0 k T₁` for ALL `k` (hence identical `p_{k0, T₁}` and `S_{k0}(T₁)`),
- `q m₂ k1 k T₂ = κ * q m₁ k1 k T₂` for ALL `k` (hence identical `p_{k1, T₂}` and `S_{k1}(T₂)` when `κ = 1`)! -/
theorem theorem3b2_3b4_unified_aliasing (k0 k1 : ℕ) {T₁ T₂ κ : ℝ}
    (hT₁ : 0 < T₁) (hT₂ : 0 < T₂) (hκ_pos : 0 < κ) (hκ_le : κ ≤ 1)
    (hcase : (k0 + 2 ≤ k1 ∧ κ = 1) ∨ (k1 = k0 + 1 ∧ κ < 1)) :
    ∃ m₁ m₂ : Model,
      m₁.NonExplosive ∧ m₂.NonExplosive ∧
      (∃ k, k0 ≤ k ∧ (m₁.lam k ≠ m₂.lam k ∨ m₁.mu k ≠ m₂.mu k)) ∧
      (∀ k, q m₂ k0 k T₁ = q m₁ k0 k T₁) ∧
      (∀ k, q m₂ k1 k T₂ = κ * q m₁ k1 k T₂) ∧
      S m₂ k0 T₁ = S m₁ k0 T₁ ∧
      (∀ k, p m₂ k0 T₁ k = p m₁ k0 T₁ k) ∧
      S m₂ k1 T₂ = κ * S m₁ k1 T₂ ∧
      (∀ k, p m₂ k1 T₂ k = p m₁ k1 T₂ k) := by
  -- Build base prefix (lam₁_pre, lam₂_pre, γ₁_pre, γ₂_pre) on [k0, k1]
  have hprefix : ∃ (p1 p2 : Model),
      (∀ k, k0 ≤ k → k < k1 → p1.lam k ≤ p1.gamma k / 2 ∧ p2.lam k ≤ p2.gamma k / 2) ∧
      (∃ k, k0 ≤ k ∧ k ≤ k1 ∧ ((k < k1 ∧ p1.lam k ≠ p2.lam k) ∨ p1.gamma k ≠ p2.gamma k)) ∧
      (∀ k, k0 ≤ k → k ≤ k1 → q p2 k0 k T₁ = q p1 k0 k T₁) ∧
      q p2 k1 k1 T₂ = κ * q p1 k1 k1 T₂ := by
    rcases hcase with ⟨hgap2, rfl⟩ | ⟨hk1_eq, hκ_lt⟩
    · -- Case (b2): k1 ≥ k0 + 2, κ = 1
      -- Fix γ₁(k0)=γ₂(k0)=1, λ₁(k0)=1/4, λ₂(k0)=1/2, γ₁(k0+1)=1, pick γ₂(k0+1)>1 by IVT
      let target : ℝ := (1 / 4 : ℝ) * Z (expKernel 1) T₁ 1
      let Φ : ℝ → ℝ := fun γ => (1 / 2 : ℝ) * Z (expKernel 1) T₁ γ
      have hΦ_c : Continuous Φ := continuous_const.mul (Z_continuous (expKernel_continuous 1) hT₁.le)
      have hZ1_p : 0 < Z (expKernel 1) T₁ 1 :=
        Z_pos (expKernel_continuous 1) (fun _ _ => expKernel_pos _ _) (fun _ _ => (expKernel_pos _ _).le) hT₁ 1
      have hΦ_lo : target < Φ 1 := by dsimp only [target, Φ]; linarith
      have hΦ_lim : Tendsto Φ atTop (nhds 0) := by
        simpa [Φ, mul_zero] using (Z_tendsto_zero_atTop (expKernel_continuous 1)
          (fun _ _ => (expKernel_pos _ _).le) hT₁).const_mul (1 / 2 : ℝ)
      have hev := (tendsto_order.mp hΦ_lim).2 target (by dsimp only [target]; positivity)
      rw [eventually_atTop] at hev
      obtain ⟨B0, hB0⟩ := hev
      let B := max B0 2
      have hB_gt : (1 : ℝ) ≤ B := by dsimp only [B]; linarith [le_max_right B0 (2 : ℝ)]
      obtain ⟨γ₂_1, hγ₂_1_mem, hγ₂_1_eq⟩ := intermediate_value_Icc' hB_gt hΦ_c.continuousOn
        ⟨(hB0 B (le_max_left _ _)).le, hΦ_lo.le⟩
      have hγ₂_1_gt : 1 < γ₂_1 := by
        rcases eq_or_lt_of_le hγ₂_1_mem.1 with heq | hlt
        · exfalso; rw [← heq] at hγ₂_1_eq; linarith
        · exact hlt
      -- Closed-form prefix rates via multiExpConv telescoping!
      let γ₁_fn : ℕ → ℝ := fun _ => 1
      let γ₂_fn : ℕ → ℝ := fun k => if k = k0 + 1 then γ₂_1 else 1
      let M₁ : ℕ → ℝ := fun n => multiExpConv γ₁_fn k0 n T₁
      let M₂ : ℕ → ℝ := fun n => multiExpConv γ₂_fn k0 n T₁
      have hM1_pos : ∀ n, 0 < M₁ n := fun n => multiExpConv_pos γ₁_fn k0 n hT₁
      have hM2_pos : ∀ n, 0 < M₂ n := fun n => multiExpConv_pos γ₂_fn k0 n hT₁
      let r_step : ℕ → ℝ := fun n => (M₁ (n + 1) / M₁ n) / (M₂ (n + 1) / M₂ n)
      have hr_pos : ∀ n, 0 < r_step n := fun n =>
        div_pos (div_pos (hM1_pos _) (hM1_pos _)) (div_pos (hM2_pos _) (hM2_pos _))
      let lam₁_fn : ℕ → ℝ := fun k =>
        if k = k0 then 1 / 4
        else if k0 < k then min (1 / 2) (1 / (2 * r_step (k - k0)))
        else 1 / 2
      let lam₂_fn : ℕ → ℝ := fun k =>
        if k = k0 then 1 / 2
        else if k0 < k then r_step (k - k0) * min (1 / 2) (1 / (2 * r_step (k - k0)))
        else 1 / 2
      have hlam1_pos : ∀ k, 0 < lam₁_fn k := fun k => by
        dsimp only [lam₁_fn]
        split_ifs
        · norm_num
        · exact lt_min (by norm_num) (div_pos zero_lt_one (mul_pos zero_lt_two (hr_pos _)))
        · norm_num
      have hlam2_pos : ∀ k, 0 < lam₂_fn k := fun k => by
        dsimp only [lam₂_fn]
        split_ifs
        · norm_num
        · exact mul_pos (hr_pos _) (lt_min (by norm_num) (div_pos zero_lt_one (mul_pos zero_lt_two (hr_pos _))))
        · norm_num
      have hlam1_le : ∀ k, lam₁_fn k ≤ γ₁_fn k / 2 := fun k => by
        dsimp only [lam₁_fn, γ₁_fn]
        split_ifs
        · norm_num
        · exact min_le_left _ _
        · norm_num
      have hlam2_le : ∀ k, lam₂_fn k ≤ γ₂_fn k / 2 := fun k => by
        have hγ2_ge1 : 1 ≤ γ₂_fn k := by dsimp only [γ₂_fn]; split_ifs <;> linarith
        dsimp only [lam₂_fn]
        split_ifs
        · linarith
        · have h1 : min ((1 : ℝ) / 2) (1 / (2 * r_step (k - k0))) ≤ 1 / (2 * r_step (k - k0)) := min_le_right _ _
          have h2 : r_step (k - k0) * (1 / (2 * r_step (k - k0))) = 1 / 2 := by
            field_simp [(hr_pos (k - k0)).ne']
          have h3 := mul_le_mul_of_nonneg_left h1 (hr_pos (k - k0)).le
          linarith
        · linarith
      let p1 : Model := ⟨lam₁_fn, fun k => γ₁_fn k - lam₁_fn k, hlam1_pos, fun k => by
        have hγ1 : 0 < γ₁_fn k := by simp [γ₁_fn]
        linarith [hlam1_le k]⟩
      let p2 : Model := ⟨lam₂_fn, fun k => γ₂_fn k - lam₂_fn k, hlam2_pos, fun k => by
        have hγ2 : 0 < γ₂_fn k := by dsimp only [γ₂_fn]; split_ifs <;> linarith
        linarith [hlam2_le k]⟩
      have hp1_gam : ∀ k, p1.gamma k = γ₁_fn k := fun k => by simp [Model.gamma, p1]
      have hp2_gam : ∀ k, p2.gamma k = γ₂_fn k := fun k => by simp [Model.gamma, p2]
      -- Verify telescoping product identity for all n ≥ 0
      have hprod_match : ∀ n,
          (∏ j ∈ Finset.Ico k0 (k0 + n), p2.lam j) * M₂ n =
          (∏ j ∈ Finset.Ico k0 (k0 + n), p1.lam j) * M₁ n := by
        intro n
        induction n with
        | zero =>
          simp only [add_zero, Finset.Ico_self, Finset.prod_empty, one_mul, M₁, M₂, multiExpConv, γ₁_fn, γ₂_fn]
          have hne : ¬ (k0 = k0 + 1) := by omega
          simp only [hne, ↓reduceIte]
        | succ n ih =>
          cases n with
          | zero =>
            simp only [Nat.zero_add, Finset.prod_Ico_succ_top le_rfl, Finset.Ico_self,
              Finset.prod_empty, one_mul]
            have hM1_1 : M₁ 1 = Z (expKernel 1) T₁ 1 := by
              simp [M₁, multiExpConv, γ₁_fn, Z_eq_conv]
            have hM2_1 : M₂ 1 = Z (expKernel 1) T₁ γ₂_1 := by
              simp [M₂, multiExpConv, γ₂_fn, Z_eq_conv]
            have hl1 : p1.lam k0 = 1 / 4 := by simp [p1, lam₁_fn]
            have hl2 : p2.lam k0 = 1 / 2 := by simp [p2, lam₂_fn]
            rw [hM1_1, hM2_1, hl1, hl2]
            exact hγ₂_1_eq
          | succ m =>
            have hidx : k0 + (m + 1 + 1) = (k0 + (m + 1)) + 1 := by omega
            rw [hidx, Finset.prod_Ico_succ_top (by omega), Finset.prod_Ico_succ_top (by omega)]
            have hgt : k0 < k0 + (m + 1) := by omega
            have hne : ¬ (k0 + (m + 1) = k0) := by omega
            have hsub : k0 + (m + 1) - k0 = m + 1 := by omega
            have hlam_rel : p2.lam (k0 + (m + 1)) = r_step (m + 1) * p1.lam (k0 + (m + 1)) := by
              simp only [p1, p2, lam₁_fn, lam₂_fn, hne, hgt, ↓reduceIte, hsub]
            rw [hlam_rel]
            have hr_eq : r_step (m + 1) * M₂ (m + 1 + 1) = (M₁ (m + 1 + 1) / M₁ (m + 1)) * M₂ (m + 1) := by
              dsimp only [r_step]
              field_simp [(hM1_pos (m + 1)).ne', (hM2_pos (m + 1)).ne', (hM2_pos (m + 1 + 1)).ne']
            calc (∏ j ∈ Finset.Ico k0 (k0 + (m + 1)), p2.lam j) * (r_step (m + 1) * p1.lam (k0 + (m + 1))) *
                  M₂ (m + 1 + 1)
                = ((∏ j ∈ Finset.Ico k0 (k0 + (m + 1)), p2.lam j) * M₂ (m + 1)) *
                    (p1.lam (k0 + (m + 1)) * (M₁ (m + 1 + 1) / M₁ (m + 1))) := by
                  have h1 : (∏ j ∈ Finset.Ico k0 (k0 + (m + 1)), p2.lam j) *
                      (r_step (m + 1) * p1.lam (k0 + (m + 1))) * M₂ (m + 1 + 1) =
                      (∏ j ∈ Finset.Ico k0 (k0 + (m + 1)), p2.lam j) * p1.lam (k0 + (m + 1)) *
                      (r_step (m + 1) * M₂ (m + 1 + 1)) := by ring
                  rw [h1, hr_eq]; ring
              _ = ((∏ j ∈ Finset.Ico k0 (k0 + (m + 1)), p1.lam j) * M₁ (m + 1)) *
                    (p1.lam (k0 + (m + 1)) * (M₁ (m + 1 + 1) / M₁ (m + 1))) := by rw [ih]
              _ = (∏ j ∈ Finset.Ico k0 (k0 + (m + 1)), p1.lam j) * p1.lam (k0 + (m + 1)) * M₁ (m + 1 + 1) := by
                  field_simp [(hM1_pos (m + 1)).ne']
      have hmatch_n : ∀ n, q p2 k0 (k0 + n) T₁ = q p1 k0 (k0 + n) T₁ := fun n => by
        rw [q_eq_prod_multiExpConv p2 k0 n T₁, q_eq_prod_multiExpConv p1 k0 n T₁,
            multiExpConv_congr n (fun j _ _ => hp2_gam j) T₁,
            multiExpConv_congr n (fun j _ _ => hp1_gam j) T₁]
        exact hprod_match n
      refine ⟨p1, p2, fun k _ _ => ⟨by rw [hp1_gam]; exact hlam1_le k, by rw [hp2_gam]; exact hlam2_le k⟩, ?_, ?_, ?_⟩
      · refine ⟨k0, le_rfl, by omega, Or.inl ⟨by omega, ?_⟩⟩
        simp only [p1, p2, lam₁_fn, lam₂_fn, ↓reduceIte]; norm_num
      · intro k hk1 _
        obtain ⟨n, rfl⟩ : ∃ n, k = k0 + n := ⟨k - k0, by omega⟩
        exact hmatch_n n
      · rw [one_mul, q_self, q_self, hp1_gam, hp2_gam]
        have hne : k1 ≠ k0 + 1 := by omega
        simp [γ₁_fn, γ₂_fn, hne]
    · -- Case (b4)(2): k1 = k0 + 1, 0 < κ < 1
      subst hk1_eq
      let γ₂_1 : ℝ := 1 - Real.log κ / T₂
      have hγ₂_1_gt : 1 < γ₂_1 := by
        have hlog_neg : Real.log κ < 0 := Real.log_neg hκ_pos hκ_lt
        have hdiv_neg : Real.log κ / T₂ < 0 := div_neg_of_neg_of_pos hlog_neg hT₂
        dsimp only [γ₂_1]; linarith
      let Z₁ := Z (expKernel 1) T₁ 1
      let Z₂ := Z (expKernel 1) T₁ γ₂_1
      have hZ1_pos : 0 < Z₁ := Z_pos (expKernel_continuous 1) (fun _ _ => expKernel_pos _ _) (fun _ _ => (expKernel_pos _ _).le) hT₁ 1
      have hZ2_pos : 0 < Z₂ := Z_pos (expKernel_continuous 1) (fun _ _ => expKernel_pos _ _) (fun _ _ => (expKernel_pos _ _).le) hT₁ γ₂_1
      let r₀ : ℝ := Z₁ / Z₂
      have hr₀_pos : 0 < r₀ := div_pos hZ1_pos hZ2_pos
      let lam₁_0 : ℝ := min (1 / 2) (1 / (2 * r₀))
      let lam₂_0 : ℝ := r₀ * lam₁_0
      have hl1_pos : 0 < lam₁_0 := lt_min (by norm_num) (div_pos zero_lt_one (mul_pos zero_lt_two hr₀_pos))
      have hl1_le : lam₁_0 ≤ 1 / 2 := min_le_left _ _
      have hl2_pos : 0 < lam₂_0 := mul_pos hr₀_pos hl1_pos
      have hl2_le : lam₂_0 ≤ 1 / 2 := by
        have h1 : lam₁_0 ≤ 1 / (2 * r₀) := min_le_right _ _
        have h2 : r₀ * (1 / (2 * r₀)) = 1 / 2 := by field_simp [hr₀_pos.ne']
        have h3 := mul_le_mul_of_nonneg_left h1 hr₀_pos.le
        dsimp only [lam₂_0]; linarith
      let p1 : Model := ⟨fun _ => lam₁_0, fun _ => 1 - lam₁_0, fun _ => hl1_pos, fun _ => by linarith⟩
      let p2 : Model :=
        ⟨fun _ => lam₂_0,
         fun k => (if k = k0 + 1 then γ₂_1 else 1) - lam₂_0,
         fun _ => hl2_pos,
         fun k => by split_ifs <;> linarith⟩
      have hp1_gam : ∀ k, p1.gamma k = 1 := fun k => by simp [Model.gamma, p1]
      have hp2_gam : ∀ k, p2.gamma k = if k = k0 + 1 then γ₂_1 else 1 := fun k => by
        simp [Model.gamma, p2]
      refine ⟨p1, p2, fun k _ _ => ⟨by rw [hp1_gam]; linarith, by rw [hp2_gam]; split_ifs <;> linarith⟩, ?_, ?_, ?_⟩
      · refine ⟨k0 + 1, by omega, le_rfl, Or.inr ?_⟩
        rw [hp1_gam, hp2_gam]; simp only [↓reduceIte]; linarith
      · intro k hk1 hk2
        rcases eq_or_lt_of_le hk1 with rfl | hlt
        · rw [q_self, q_self, hp1_gam, hp2_gam]
          have hne0 : ¬ (k0 = k0 + 1) := by omega
          simp only [hne0, ↓reduceIte]
        · have hk_eq : k = k0 + 1 := by omega
          subst hk_eq
          rw [q_succ p2 le_rfl, q_succ p1 le_rfl, ← Z_eq_conv, ← Z_eq_conv]
          have hq1_0 : q p1 k0 k0 = expKernel 1 := by ext s; rw [q_self, hp1_gam]
          have hq2_0 : q p2 k0 k0 = expKernel 1 := by
            ext s; rw [q_self, hp2_gam]
            have hne0 : ¬ (k0 = k0 + 1) := by omega
            simp only [hne0, ↓reduceIte]
          rw [hq1_0, hq2_0, hp1_gam, hp2_gam]
          simp only [↓reduceIte, p1, p2]
          change lam₂_0 * Z₂ = lam₁_0 * Z₁
          dsimp only [lam₂_0, r₀]; field_simp [hZ2_pos.ne']
      · rw [q_self, q_self, hp1_gam, hp2_gam]
        simp only [↓reduceIte, expKernel, γ₂_1]
        have heq : -(1 - Real.log κ / T₂) * T₂ = Real.log κ + -1 * T₂ := by
          field_simp [hT₂.ne']; ring
        rw [heq, Real.exp_add, Real.exp_log hκ_pos]
  obtain ⟨p1, p2, hpre_half, ⟨k_diff, hk_diff1, hk_diff2, hdiff_cond⟩, hpre_match0, hpre_match1⟩ := hprefix
  have hk0_lt_k1 : k0 < k1 := by rcases hcase with ⟨h, _⟩ | ⟨h, _⟩ <;> omega
  -- Construct base WatsonAliasStep at state k1
  have hdiff1_base : qDeriv p1 k1 k1 T₂ / q p1 k1 k1 T₂ < qDeriv p1 k0 k1 T₁ / q p1 k0 k1 T₁ := by
    have h1 : qDeriv p1 k1 k1 T₂ / q p1 k1 k1 T₂ = -p1.gamma k1 := by
      simp only [qDeriv, lt_self_iff_false, ↓reduceIte]
      exact mul_div_cancel_right₀ _ (q_pos p1 le_rfl hT₂).ne'
    have h0 : qDeriv p1 k0 k1 T₁ / q p1 k0 k1 T₁ =
        p1.lam (k1 - 1) * q p1 k0 (k1 - 1) T₁ / q p1 k0 k1 T₁ - p1.gamma k1 := by
      have h1' : ¬ (k1 < k0) := by omega
      have h2' : ¬ (k1 = k0) := by omega
      simp only [qDeriv, h1', h2', ↓reduceIte]
      rw [sub_div, mul_div_cancel_right₀ _ (q_pos p1 hk0_lt_k1.le hT₁).ne']
    rw [h1, h0]
    have hpos : 0 < p1.lam (k1 - 1) * q p1 k0 (k1 - 1) T₁ / q p1 k0 k1 T₁ :=
      div_pos (mul_pos (p1.lam_pos _) (q_pos p1 (by omega) hT₁)) (q_pos p1 hk0_lt_k1.le hT₁)
    linarith
  have hdiff2_base : qDeriv p2 k1 k1 T₂ / q p2 k1 k1 T₂ < qDeriv p2 k0 k1 T₁ / q p2 k0 k1 T₁ := by
    have h1 : qDeriv p2 k1 k1 T₂ / q p2 k1 k1 T₂ = -p2.gamma k1 := by
      simp only [qDeriv, lt_self_iff_false, ↓reduceIte]
      exact mul_div_cancel_right₀ _ (q_pos p2 le_rfl hT₂).ne'
    have h0 : qDeriv p2 k0 k1 T₁ / q p2 k0 k1 T₁ =
        p2.lam (k1 - 1) * q p2 k0 (k1 - 1) T₁ / q p2 k0 k1 T₁ - p2.gamma k1 := by
      have h1' : ¬ (k1 < k0) := by omega
      have h2' : ¬ (k1 = k0) := by omega
      simp only [qDeriv, h1', h2', ↓reduceIte]
      rw [sub_div, mul_div_cancel_right₀ _ (q_pos p2 hk0_lt_k1.le hT₁).ne']
    rw [h1, h0]
    have hpos : 0 < p2.lam (k1 - 1) * q p2 k0 (k1 - 1) T₁ / q p2 k0 k1 T₁ :=
      div_pos (mul_pos (p2.lam_pos _) (q_pos p2 (by omega) hT₁)) (q_pos p2 hk0_lt_k1.le hT₁)
    linarith
  let base : WatsonAliasStep T₁ T₂ κ :=
    ⟨p1.gamma k1, p2.gamma k1,
     q p1 k0 k1, qDeriv p1 k0 k1, q p1 k1 k1, qDeriv p1 k1 k1,
     q p2 k0 k1, qDeriv p2 k0 k1, q p2 k1 k1, qDeriv p2 k1 k1,
     p1.gamma_pos k1, p2.gamma_pos k1,
     q_continuous p1 k0 k1, qDeriv_continuous p1 k0 k1, hasDerivAt_q p1 k0 k1,
     fun _ ht => q_pos p1 hk0_lt_k1.le ht, fun _ ht => q_nonneg p1 k0 k1 ht,
     q_continuous p1 k1 k1, qDeriv_continuous p1 k1 k1, hasDerivAt_q p1 k1 k1,
     fun _ ht => q_pos p1 le_rfl ht, fun _ ht => q_nonneg p1 k1 k1 ht,
     q_continuous p2 k0 k1, qDeriv_continuous p2 k0 k1, hasDerivAt_q p2 k0 k1,
     fun _ ht => q_pos p2 hk0_lt_k1.le ht, fun _ ht => q_nonneg p2 k0 k1 ht,
     q_continuous p2 k1 k1, qDeriv_continuous p2 k1 k1, hasDerivAt_q p2 k1 k1,
     fun _ ht => q_pos p2 le_rfl ht, fun _ ht => q_nonneg p2 k1 k1 ht,
     hpre_match0 k1 hk0_lt_k1.le le_rfl, hpre_match1, hdiff1_base, hdiff2_base⟩
  let seq := watsonAliasSeq hT₁ hT₂ hκ_pos base
  let adv := fun n => watsonAliasAdvance hT₁ hT₂ hκ_pos (seq n)
  -- Stitch prefix [0, k1) with infinite tail [k1, ∞)
  let m₁ : Model :=
    { lam := fun k => if k < k1 then p1.lam k else (adv (k - k1)).1.2.1
      mu := fun k => if k < k1 then p1.mu k else (seq (k - k1)).γ₁ - (adv (k - k1)).1.2.1
      lam_pos := fun k => by
        split_ifs
        · exact p1.lam_pos k
        · exact (adv (k - k1)).2.1
      mu_nonneg := fun k => by
        split_ifs
        · exact p1.mu_nonneg k
        · linarith [(adv (k - k1)).2.2.1, (seq (k - k1)).hγ₁_pos] }
  let m₂ : Model :=
    { lam := fun k => if k < k1 then p2.lam k else (adv (k - k1)).1.2.2
      mu := fun k => if k < k1 then p2.mu k else (seq (k - k1)).γ₂ - (adv (k - k1)).1.2.2
      lam_pos := fun k => by
        split_ifs
        · exact p2.lam_pos k
        · exact (adv (k - k1)).2.2.2.1
      mu_nonneg := fun k => by
        split_ifs
        · exact p2.mu_nonneg k
        · linarith [(adv (k - k1)).2.2.2.2.1, (seq (k - k1)).hγ₂_pos] }
  -- Verify gamma and mu ≥ gamma / 2 on k ≥ k1
  have hm1_gam_ge : ∀ n, m₁.gamma (k1 + n) = (seq n).γ₁ := fun n => by
    have hlt : ¬ (k1 + n < k1) := by omega
    have hsub : k1 + n - k1 = n := by omega
    simp only [Model.gamma, m₁, hlt, ↓reduceIte, hsub]; ring
  have hm2_gam_ge : ∀ n, m₂.gamma (k1 + n) = (seq n).γ₂ := fun n => by
    have hlt : ¬ (k1 + n < k1) := by omega
    have hsub : k1 + n - k1 = n := by omega
    simp only [Model.gamma, m₂, hlt, ↓reduceIte, hsub]; ring
  have hm1_gam_le : ∀ k ≤ k1, m₁.gamma k = p1.gamma k := fun k hk => by
    rcases lt_or_eq_of_le hk with hlt | rfl
    · simp [Model.gamma, m₁, hlt]
    · simpa [seq, watsonAliasSeq, base] using hm1_gam_ge 0
  have hm2_gam_le : ∀ k ≤ k1, m₂.gamma k = p2.gamma k := fun k hk => by
    rcases lt_or_eq_of_le hk with hlt | rfl
    · simp [Model.gamma, m₂, hlt]
    · simpa [seq, watsonAliasSeq, base] using hm2_gam_ge 0
  -- Non-explosiveness: for all k ≥ k1, (1 + mu k) / gamma k ≥ 1/2
  have hne_of_half : ∀ m : Model, (∀ k, k1 ≤ k → m.gamma k / 2 ≤ m.mu k) → m.NonExplosive := by
    intro m hm hsum
    have htend := hsum.tendsto_atTop_zero
    have hev : ∀ᶠ k : ℕ in atTop, (1 : ℝ) / 2 ≤ (1 + m.mu k) / m.gamma k := by
      filter_upwards [eventually_ge_atTop k1] with k hk
      rw [le_div_iff₀ (m.gamma_pos k)]
      linarith [hm k hk]
    have hle := le_of_tendsto_of_tendsto tendsto_const_nhds htend hev
    norm_num at hle
  have hne1 : m₁.NonExplosive := hne_of_half m₁ fun k hk => by
    obtain ⟨n, rfl⟩ : ∃ n, k = k1 + n := ⟨k - k1, by omega⟩
    rw [hm1_gam_ge n]
    have hlt : ¬ (k1 + n < k1) := by omega
    have hsub : k1 + n - k1 = n := by omega
    simp only [m₁, hlt, ↓reduceIte]
    rw [hsub]
    linarith [(adv n).2.2.1]
  have hne2 : m₂.NonExplosive := hne_of_half m₂ fun k hk => by
    obtain ⟨n, rfl⟩ : ∃ n, k = k1 + n := ⟨k - k1, by omega⟩
    rw [hm2_gam_ge n]
    have hlt : ¬ (k1 + n < k1) := by omega
    have hsub : k1 + n - k1 = n := by omega
    simp only [m₂, hlt, ↓reduceIte]
    rw [hsub]
    linarith [(adv n).2.2.2.2.1]
  -- Verify q agrees with p1/p2 on k ≤ k1 and with seq on k = k1 + n
  have hq1_le : ∀ k ≤ k1, ∀ t, q m₁ k0 k t = q p1 k0 k t := fun k hk t =>
    q_congr_rates (fun j _ hj => by simp [m₁, show j < k1 by omega])
      (fun j _ hj => hm1_gam_le j (by omega)) t
  have hq2_le : ∀ k ≤ k1, ∀ t, q m₂ k0 k t = q p2 k0 k t := fun k hk t =>
    q_congr_rates (fun j _ hj => by simp [m₂, show j < k1 by omega])
      (fun j _ hj => hm2_gam_le j (by omega)) t
  have hq_seq : ∀ n,
      (∀ t, q m₁ k0 (k1 + n) t = (seq n).f₀ t) ∧
      (∀ t, q m₁ k1 (k1 + n) t = (seq n).f₁ t) ∧
      (∀ t, q m₂ k0 (k1 + n) t = (seq n).g₀ t) ∧
      (∀ t, q m₂ k1 (k1 + n) t = (seq n).g₁ t) := by
    intro n
    induction n with
    | zero =>
      refine ⟨fun t => by simpa [seq, watsonAliasSeq, base] using hq1_le k1 le_rfl t,
              fun t => by simp [seq, watsonAliasSeq, base, q_self, hm1_gam_le k1 le_rfl],
              fun t => by simpa [seq, watsonAliasSeq, base] using hq2_le k1 le_rfl t,
              fun t => by simp [seq, watsonAliasSeq, base, q_self, hm2_gam_le k1 le_rfl]⟩
    | succ n ih =>
      have hidx : k1 + (n + 1) = (k1 + n) + 1 := by omega
      have hlam1_n : m₁.lam (k1 + n) = (adv n).1.2.1 := by
        have hlt : ¬ (k1 + n < k1) := by omega
        have hsub : k1 + n - k1 = n := by omega
        simp only [m₁, hlt, ↓reduceIte]; rw [hsub]
      have hlam2_n : m₂.lam (k1 + n) = (adv n).1.2.2 := by
        have hlt : ¬ (k1 + n < k1) := by omega
        have hsub : k1 + n - k1 = n := by omega
        simp only [m₂, hlt, ↓reduceIte]; rw [hsub]
      have hgam1_s : m₁.gamma (k1 + n + 1) = (seq (n + 1)).γ₁ := by rw [← hidx]; exact hm1_gam_ge (n + 1)
      have hgam2_s : m₂.gamma (k1 + n + 1) = (seq (n + 1)).γ₂ := by rw [← hidx]; exact hm2_gam_ge (n + 1)
      refine ⟨fun t => ?_, fun t => ?_, fun t => ?_, fun t => ?_⟩
      · rw [hidx, q_succ m₁ (by omega) t, hlam1_n, hgam1_s, funext ih.1]
        exact (congrFun (adv n).2.2.2.2.2.1 t).symm
      · rw [hidx, q_succ m₁ (by omega) t, hlam1_n, hgam1_s, funext ih.2.1]
        exact (congrFun (adv n).2.2.2.2.2.2.1 t).symm
      · rw [hidx, q_succ m₂ (by omega) t, hlam2_n, hgam2_s, funext ih.2.2.1]
        exact (congrFun (adv n).2.2.2.2.2.2.2.1 t).symm
      · rw [hidx, q_succ m₂ (by omega) t, hlam2_n, hgam2_s, funext ih.2.2.2]
        exact (congrFun (adv n).2.2.2.2.2.2.2.2 t).symm
  -- Final matching properties
  have hm_match0 : ∀ k, q m₂ k0 k T₁ = q m₁ k0 k T₁ := fun k => by
    by_cases hlt : k < k0
    · rw [q_of_lt m₂ hlt, q_of_lt m₁ hlt]
    · by_cases hle : k ≤ k1
      · rw [hq2_le k hle T₁, hq1_le k hle T₁]; exact hpre_match0 k (by omega) hle
      · obtain ⟨n, rfl⟩ : ∃ n, k = k1 + n := ⟨k - k1, by omega⟩
        rw [(hq_seq n).2.2.1 T₁, (hq_seq n).1 T₁]; exact (seq n).hmatch₀
  have hm_match1 : ∀ k, q m₂ k1 k T₂ = κ * q m₁ k1 k T₂ := fun k => by
    by_cases hlt : k < k1
    · rw [q_of_lt m₂ hlt, q_of_lt m₁ hlt, mul_zero]
    · obtain ⟨n, rfl⟩ : ∃ n, k = k1 + n := ⟨k - k1, by omega⟩
      rw [(hq_seq n).2.2.2 T₂, (hq_seq n).2.1 T₂]; exact (seq n).hmatch₁
  have hS0 : S m₂ k0 T₁ = S m₁ k0 T₁ := by unfold S; congr 1; exact funext hm_match0
  have hS1 : S m₂ k1 T₂ = κ * S m₁ k1 T₂ := by
    unfold S; rw [← tsum_mul_left]; congr 1; exact funext hm_match1
  refine ⟨m₁, m₂, hne1, hne2, ?_, hm_match0, hm_match1, hS0, ?_, hS1, ?_⟩
  · refine ⟨k_diff, hk_diff1, ?_⟩
    rcases hdiff_cond with ⟨hlt, hlam_ne⟩ | hgam_ne
    · left; simp only [m₁, m₂, hlt, ↓reduceIte]; exact hlam_ne
    · have hgm : m₁.gamma k_diff ≠ m₂.gamma k_diff := by
        rw [hm1_gam_le k_diff hk_diff2, hm2_gam_le k_diff hk_diff2]; exact hgam_ne
      by_contra hboth
      push Not at hboth
      apply hgm
      simp only [Model.gamma, hboth.1, hboth.2]
  · intro k; unfold p; rw [hm_match0 k, hS0]
  · intro k; unfold p; rw [hm_match1 k, hS1, mul_div_mul_left _ _ hκ_pos.ne']

/-- Theorem 3(b2) (Two-Snapshot Allele-Gap Anti-Identifiability):
For ANY `k1 ≥ k0 + 2` and ANY `T₁, T₂ > 0` (even `T₁ ≤ T₂`!), there exist TWO DISTINCT
non-explosive models matching both `(p_{k0, T₁}, S_{k0}(T₁))` and `(p_{k1, T₂}, S_{k1}(T₂))` identically. -/
theorem theorem3b2_allele_gap_aliasing {k0 k1 : ℕ} (hgap : k0 + 2 ≤ k1)
    {T₁ T₂ : ℝ} (hT₁ : 0 < T₁) (hT₂ : 0 < T₂) :
    ∃ m₁ m₂ : Model,
      m₁.NonExplosive ∧ m₂.NonExplosive ∧
      (∃ k, k0 ≤ k ∧ (m₁.lam k ≠ m₂.lam k ∨ m₁.mu k ≠ m₂.mu k)) ∧
      (∀ k, q m₂ k0 k T₁ = q m₁ k0 k T₁) ∧
      (∀ k, q m₂ k1 k T₂ = q m₁ k1 k T₂) := by
  obtain ⟨m₁, m₂, hne1, hne2, hdiff, hq0, hq1, _⟩ :=
    theorem3b2_3b4_unified_aliasing k0 k1 hT₁ hT₂ zero_lt_one le_rfl (Or.inl ⟨hgap, rfl⟩)
  exact ⟨m₁, m₂, hne1, hne2, hdiff, hq0, fun k => by simpa using hq1 k⟩

/-- Theorem 3(b4)(2) (Missing Second Survival Count Across Adjacent Alleles):
For ANY `0 < T₁, T₂` (including `T₁ < T₂`) and ANY `κ ∈ (0, 1)`, omitting `S_{k0+1}(T₂)` from
`(p_{k0, T₁}, p_{k0+1, T₂}, S_{k0}(T₁))` breaks global injectivity on non-explosive models! -/
theorem theorem3b4_missing_S2_aliasing (k0 : ℕ) {T₁ T₂ κ : ℝ}
    (hT₁ : 0 < T₁) (hT₂ : 0 < T₂) (hκ_pos : 0 < κ) (hκ_lt : κ < 1) :
    ∃ m₁ m₂ : Model,
      m₁.NonExplosive ∧ m₂.NonExplosive ∧
      (∃ k, k0 ≤ k ∧ (m₁.lam k ≠ m₂.lam k ∨ m₁.mu k ≠ m₂.mu k)) ∧
      S m₂ k0 T₁ = S m₁ k0 T₁ ∧
      (∀ k, p m₂ k0 T₁ k = p m₁ k0 T₁ k) ∧
      (∀ k, p m₂ (k0 + 1) T₂ k = p m₁ (k0 + 1) T₂ k) ∧
      S m₂ (k0 + 1) T₂ = κ * S m₁ (k0 + 1) T₂ := by
  obtain ⟨m₁, m₂, hne1, hne2, hdiff, _, _, hS0, hp0, hS1, hp1⟩ :=
    theorem3b2_3b4_unified_aliasing k0 (k0 + 1) hT₁ hT₂ hκ_pos hκ_lt.le (Or.inr ⟨rfl, hκ_lt⟩)
  exact ⟨m₁, m₂, hne1, hne2, hdiff, hS0, hp0, hp1, hS1⟩

/-- **Corollary 3.1 (Complete Necessary & Sufficient Classification of ALL 2-Snapshot Designs)**:
For ANY two distinct snapshot points `(k0, T₁) ≠ (k1, T₂)` with `k0 ≤ k1` and `T₁, T₂ > 0`,
full observation `(p, S)` (equivalently `q`) on `{(k0, T₁), (k1, T₂)}` is globally injective
on all non-explosive models `Model.NonExplosive` **if and only if**
`(k1 = k0 ∧ T₁ ≠ T₂) ∨ (k1 = k0 + 1 ∧ T₁ ≤ T₂)`. -/
theorem corollary3_1_two_snapshot_classification (k0 k1 : ℕ) (hk : k0 ≤ k1)
    {T₁ T₂ : ℝ} (hT₁ : 0 < T₁) (hT₂ : 0 < T₂) (hne : (k0, T₁) ≠ (k1, T₂)) :
    (∀ m₁ m₂ : Model, m₁.NonExplosive → m₂.NonExplosive →
      (∀ k, k0 ≤ k → q m₁ k0 k T₁ = q m₂ k0 k T₁) →
      (∀ k, k1 ≤ k → q m₁ k1 k T₂ = q m₂ k1 k T₂) →
      ∀ k, k0 ≤ k → m₁.lam k = m₂.lam k ∧ m₁.mu k = m₂.mu k) ↔
    ((k1 = k0 ∧ T₁ ≠ T₂) ∨ (k1 = k0 + 1 ∧ T₁ ≤ T₂)) := by
  constructor
  · intro hinj
    by_contra hnot
    push Not at hnot
    obtain ⟨h1, h2⟩ := hnot
    rcases eq_or_lt_of_le hk with rfl | hlt
    · have hT_eq : T₁ = T₂ := h1 rfl
      exact hne (by simp [hT_eq])
    · by_cases h_adj : k1 = k0 + 1
      · have hT_gt : T₂ < T₁ := h2 h_adj
        -- Apply Huntington's Cohort Paradox with r = 2!
        let a : Fin 2 → ℕ := ![k0, k0 + 1]
        let T : Fin 2 → ℝ := ![T₁, T₂]
        have ha_st : StrictMono a := by
          intro i j hij; fin_cases i <;> fin_cases j <;> simp_all [a]
        have hT_st : StrictAnti T := by
          intro i j hij; fin_cases i <;> fin_cases j <;> simp_all [T]
        have hT_p : ∀ j, 0 < T j := fun j => by fin_cases j <;> simp [T, hT₁, hT₂]
        obtain ⟨m₁, m₂, hne1, hne2, hgam_ne, hq_m, _, _⟩ :=
          theorem3b1_huntington_cohort_paradox (r := 2) (by omega) a T ha_st hT_st hT_p
        have hall := hinj m₁ m₂ hne1 hne2
          (fun k _ => by simpa [a, T] using hq_m 0 k)
          (fun k _ => by subst h_adj; simpa [a, T] using hq_m 1 k)
        have hsame := hall (k0 + 2) (by omega)
        apply hgam_ne
        have hidx : a ⟨2 - 1, by omega⟩ + 1 = k0 + 2 := by simp [a]
        rw [hidx]; simp only [Model.gamma, hsame.1, hsame.2]
      · have hgap2 : k0 + 2 ≤ k1 := by omega
        obtain ⟨m₁, m₂, hne1, hne2, ⟨k, hk_ge, hdiff⟩, hq0, hq1⟩ :=
          theorem3b2_allele_gap_aliasing hgap2 hT₁ hT₂
        have hsame := hinj m₁ m₂ hne1 hne2 (fun j _ => (hq0 j).symm) (fun j _ => (hq1 j).symm) k hk_ge
        rcases hdiff with hdl | hdm
        · exact hdl hsame.1
        · exact hdm hsame.2
  · rintro (⟨rfl, hTne⟩ | ⟨rfl, hTle⟩) m₁ m₂ _ _ hq₁ hq₂
    · rcases lt_or_gt_of_ne hTne with hlt | hgt
      · exact theorem2_unconditioned_global_uniqueness hT₁ hlt hq₁ hq₂
      · exact theorem2_unconditioned_global_uniqueness hT₂ hgt hq₂ hq₁
    · exact theorem3a_adjacent_nondecreasing hT₁ hTle hq₁ hq₂

/-! ## Section 6: Theorem 4 — Block-Triangular Log-Jacobian & Residence-Time Conditioning -/

/-- Conditional mean backward residence time in state `k` at age `T`:
`m_k(T) = E[T - τ_k | K(T) = k] = M(q_{k0, k-1}, T; γ_k) / Z(q_{k0, k-1}, T; γ_k)`. -/
noncomputable def residenceTime (m : Model) (k0 k : ℕ) (T : ℝ) : ℝ :=
  meanRes (q m k0 (k - 1)) T (m.gamma k)

/-- Theorem 4(1a) (Exact Augmented Identity):
For all `k > k0` and `T : ℝ`, `m_k(T) = (e_{γ_k} ⋆ q_{k0, k})(T) / q_{k0, k}(T)`. -/
theorem theorem4_1_augmented_identity (m : Model) {k0 k : ℕ} (hk : k0 < k) (T : ℝ) :
    residenceTime m k0 k T = conv (expKernel (m.gamma k)) (q m k0 k) T / q m k0 k T := by
  have hk_eq : k = (k - 1) + 1 := by omega
  have hle : k0 ≤ k - 1 := by omega
  unfold residenceTime meanRes
  have hq_eq : q m k0 k = fun t => m.lam (k - 1) * conv (q m k0 (k - 1)) (expKernel (m.gamma k)) t := by
    ext t; conv_lhs => rw [hk_eq]
    rw [q_succ m hle t, ← hk_eq]
  rw [conv_comm, hq_eq, conv_const_mul_left, mul_div_mul_left _ _ (m.lam_pos _).ne']
  rw [conv_expKernel_self_eq (q_continuous m k0 (k - 1)) (m.gamma k) T, ← Z_eq_conv]
  rfl

/-- Theorem 4(1b) (Exact Log-Sensitivities of `q_{k0, k}(T)` with respect to `ln λ_{k-1}` and `γ_k`):
`∂ ln q_k(T) / ∂ (ln λ_{k-1}) = 1` and `∂ ln q_k(T) / ∂ γ_k = -m_k(T)`. -/
theorem theorem4_1_log_derivs (m : Model) {k0 k : ℕ} (hk : k0 < k) {T : ℝ} (hT : 0 < T) :
    HasDerivAt (fun logLam => Real.log (Real.exp logLam * Z (q m k0 (k - 1)) T (m.gamma k))) 1
      (Real.log (m.lam (k - 1))) ∧
    HasDerivAt (fun γ => Real.log (m.lam (k - 1) * Z (q m k0 (k - 1)) T γ))
      (-residenceTime m k0 k T) (m.gamma k) := by
  have hle : k0 ≤ k - 1 := by omega
  have hZ_pos : ∀ γ, 0 < Z (q m k0 (k - 1)) T γ := fun γ =>
    Z_pos (q_continuous m k0 (k - 1)) (fun _ ht => q_pos m hle ht)
      (fun _ ht => q_nonneg m k0 (k - 1) ht) hT γ
  constructor
  · have hfn : (fun logLam => Real.log (Real.exp logLam * Z (q m k0 (k - 1)) T (m.gamma k))) =
        fun logLam => logLam + Real.log (Z (q m k0 (k - 1)) T (m.gamma k)) := by
      ext x
      rw [Real.log_mul (Real.exp_pos x).ne' (hZ_pos (m.gamma k)).ne', Real.log_exp]
    rw [hfn]
    simpa using (hasDerivAt_id (Real.log (m.lam (k - 1)))).add_const (Real.log (Z (q m k0 (k - 1)) T (m.gamma k)))
  · have hd := (hasDerivAt_Z (q_continuous m k0 (k - 1)) hT.le (m.gamma k)).const_mul (m.lam (k - 1))
    have hpos : m.lam (k - 1) * Z (q m k0 (k - 1)) T (m.gamma k) ≠ 0 :=
      (mul_pos (m.lam_pos _) (hZ_pos (m.gamma k))).ne'
    refine (hd.log hpos).congr_deriv ?_
    unfold residenceTime meanRes
    field_simp [(m.lam_pos _).ne', (hZ_pos (m.gamma k)).ne']

/-- Exact `2 × 2` diagonal log-Jacobian block `J_k` for `(ln λ_{k-1}, γ_k) ↦ (ln q_k(T₁), ln q_k(T₂))`. -/
noncomputable def logJacobianBlock (m : Model) (k0 k : ℕ) (T₁ T₂ : ℝ) : Matrix (Fin 2) (Fin 2) ℝ :=
  !![1, -residenceTime m k0 k T₁; 1, -residenceTime m k0 k T₂]

/-- Theorem 4(1c) (Exact Closed-Form Log-Jacobian Determinant & Non-Singularity):
`det(J_k) = -(m_k(T₂) - m_k(T₁)) < 0` for EVERY `k > k0` and EVERY `0 < T₁ < T₂`. -/
theorem theorem4_1_jacobian_det (m : Model) {k0 k : ℕ} (hk : k0 < k)
    {T₁ T₂ : ℝ} (hT₁ : 0 < T₁) (hT₁₂ : T₁ < T₂) :
    (logJacobianBlock m k0 k T₁ T₂).det = -(residenceTime m k0 k T₂ - residenceTime m k0 k T₁) ∧
    (logJacobianBlock m k0 k T₁ T₂).det < 0 := by
  have hdet : (logJacobianBlock m k0 k T₁ T₂).det =
      -(residenceTime m k0 k T₂ - residenceTime m k0 k T₁) := by
    unfold logJacobianBlock
    rw [Matrix.det_fin_two]
    simp only [Matrix.of_apply, Matrix.cons_val', Matrix.cons_val_zero, Matrix.cons_val_one,
      Matrix.cons_val_fin_one]
    ring
  refine ⟨hdet, ?_⟩
  rw [hdet]
  have hlt := (lawA_q m (k0 := k0) (k := k - 1) (by omega) hT₁ hT₁₂).1 (m.gamma k)
  unfold residenceTime
  linarith

/-- Theorem 4(3a) (Constant-Rate Benchmark Exact Closed Form):
Whenever `γ_j = γ` for all `k0 ≤ j ≤ k`, the residence time is exactly `m_k(T) = T / (k - k0 + 1)`
and `Δm_k = (T₂ - T₁) / (k - k0 + 1)`. -/
theorem theorem4_3a_constant_rate_residence_time (m : Model) {k0 k : ℕ} (hk : k0 < k) {γ : ℝ}
    (hconst : ∀ j, k0 ≤ j → j ≤ k → m.gamma j = γ) {T : ℝ} (hT : 0 < T) :
    residenceTime m k0 k T = T / ((k - k0 + 1 : ℕ) : ℝ) := by
  obtain ⟨n, rfl⟩ : ∃ n, k = k0 + (n + 1) := ⟨k - k0 - 1, by omega⟩
  have hsub1 : k0 + (n + 1) - 1 = k0 + n := by omega
  have hsub2 : k0 + (n + 1) - k0 + 1 = n + 2 := by omega
  rw [hsub2]
  -- Evaluate q m k0 (k0 + n) t directly via q_affine_gamma on a matching constant-γ model!
  have hγ_pos : 0 < γ := by rw [← hconst k0 le_rfl (by omega)]; exact m.gamma_pos k0
  let m' : Model :=
    ⟨fun j => if k0 ≤ j ∧ j ≤ k0 + n + 1 then m.lam j else γ / 2,
     fun j => if k0 ≤ j ∧ j ≤ k0 + n + 1 then m.mu j else γ / 2,
     fun j => by split_ifs; exact m.lam_pos j; exact half_pos hγ_pos,
     fun j => by split_ifs; exact m.mu_nonneg j; exact (half_pos hγ_pos).le⟩
  have hm'_gam : ∀ j, k0 ≤ j → m'.gamma j = γ + 0 * ((j - k0 : ℕ) : ℝ) := fun j hj => by
    simp only [Model.gamma, m', zero_mul, add_zero]
    by_cases hle : j ≤ k0 + n + 1
    · simp only [hj, hle, and_self, ↓reduceIte]
      exact hconst j hj hle
    · simp only [hj, hle, and_false, ↓reduceIte]; ring
  have hq_eq : ∀ t, q m k0 (k0 + n) t =
      Real.exp (-γ * t) * (∏ j ∈ Finset.Ico k0 (k0 + n), m.lam j) * t ^ n / (n.factorial : ℝ) := by
    intro t
    have hcongr : q m k0 (k0 + n) t = q m' k0 (k0 + n) t :=
      q_congr_rates (fun j h1 h2 => by simp [m', h1, show j ≤ k0 + n + 1 by omega])
        (fun j h1 h2 => by simp [Model.gamma, m', h1, show j ≤ k0 + n + 1 by omega]) t
    rw [hcongr, q_affine_gamma m' hm'_gam le_rfl (by omega) t]
    have hprod : ∏ j ∈ Finset.Ico k0 (k0 + n), m'.lam j = ∏ j ∈ Finset.Ico k0 (k0 + n), m.lam j :=
      Finset.prod_congr rfl fun j hj => by
        rw [Finset.mem_Ico] at hj
        simp [m', hj.1, show j ≤ k0 + n + 1 by omega]
    simp only [Nat.sub_self, Nat.cast_zero, mul_zero, add_zero, Nat.add_sub_cancel_left,
      affineStep, ↓reduceIte, hprod]
  let C : ℝ := (∏ j ∈ Finset.Ico k0 (k0 + n), m.lam j) / (n.factorial : ℝ) * Real.exp (-γ * T)
  have hC_pos : 0 < C := mul_pos (div_pos (Finset.prod_pos fun j _ => m.lam_pos j)
    (Nat.cast_pos.mpr (Nat.factorial_pos n))) (Real.exp_pos _)
  have hpow_int : ∀ m' : ℕ, ∫ u in (0 : ℝ)..T, (T - u) ^ m' = T ^ (m' + 1) / ((m' + 1 : ℕ) : ℝ) := fun m' => by
    have hsub := intervalIntegral.integral_comp_sub_left (fun x : ℝ => x ^ m') T (a := (0 : ℝ)) (b := T)
    simp only [sub_zero, sub_self] at hsub
    rw [hsub]
    have hftc := intervalIntegral.integral_eq_sub_of_hasDerivAt
      (f := fun x : ℝ => x ^ (m' + 1) / ((m' + 1 : ℕ) : ℝ)) (f' := fun x : ℝ => x ^ m')
      (fun x _ => by
        refine (((hasDerivAt_id x).pow (m' + 1)).div_const ((m' + 1 : ℕ) : ℝ)).congr_deriv ?_
        have hne : ((m' + 1 : ℕ) : ℝ) ≠ 0 := Nat.cast_ne_zero.mpr (Nat.succ_ne_zero m')
        field_simp [hne]; simp)
      ((continuous_id.pow m').intervalIntegrable 0 T)
    rw [hftc, zero_pow (Nat.succ_ne_zero m'), zero_div, sub_zero]
  have hZ_eq : Z (q m k0 (k0 + n)) T γ = C * (T ^ (n + 1) / ((n + 1 : ℕ) : ℝ)) := by
    unfold Z
    have hint : (fun u => Real.exp (-γ * u) * q m k0 (k0 + n) (T - u)) =
        fun u => C * (T - u) ^ n := by
      ext u; rw [hq_eq (T - u)]
      have hexp : Real.exp (-γ * u) * Real.exp (-γ * (T - u)) = Real.exp (-γ * T) := by
        rw [← Real.exp_add]; congr 1; ring
      dsimp only [C]
      calc Real.exp (-γ * u) * (Real.exp (-γ * (T - u)) * (∏ j ∈ Finset.Ico k0 (k0 + n), m.lam j) *
              (T - u) ^ n / (n.factorial : ℝ))
          = (∏ j ∈ Finset.Ico k0 (k0 + n), m.lam j) / (n.factorial : ℝ) *
              (Real.exp (-γ * u) * Real.exp (-γ * (T - u))) * (T - u) ^ n := by ring
        _ = (∏ j ∈ Finset.Ico k0 (k0 + n), m.lam j) / (n.factorial : ℝ) *
              Real.exp (-γ * T) * (T - u) ^ n := by rw [hexp]
    rw [hint, intervalIntegral.integral_const_mul, hpow_int n]
  have hM_eq : M (q m k0 (k0 + n)) T γ = C * (T ^ (n + 2) / (((n + 1 : ℕ) : ℝ) * ((n + 2 : ℕ) : ℝ))) := by
    unfold M
    have hint : (fun u => u * Real.exp (-γ * u) * q m k0 (k0 + n) (T - u)) =
        fun u => C * (T * (T - u) ^ n - (T - u) ^ (n + 1)) := by
      ext u; rw [hq_eq (T - u)]
      have hexp : Real.exp (-γ * u) * Real.exp (-γ * (T - u)) = Real.exp (-γ * T) := by
        rw [← Real.exp_add]; congr 1; ring
      dsimp only [C]
      calc u * Real.exp (-γ * u) * (Real.exp (-γ * (T - u)) * (∏ j ∈ Finset.Ico k0 (k0 + n), m.lam j) *
              (T - u) ^ n / (n.factorial : ℝ))
          = (∏ j ∈ Finset.Ico k0 (k0 + n), m.lam j) / (n.factorial : ℝ) *
              (Real.exp (-γ * u) * Real.exp (-γ * (T - u))) * (u * (T - u) ^ n) := by ring
        _ = (∏ j ∈ Finset.Ico k0 (k0 + n), m.lam j) / (n.factorial : ℝ) *
              Real.exp (-γ * T) * (T * (T - u) ^ n - (T - u) ^ (n + 1)) := by rw [hexp]; ring
    rw [hint, intervalIntegral.integral_const_mul]
    congr 1
    have hi1 : IntervalIntegrable (fun u => T * (T - u) ^ n) volume 0 T :=
      (continuous_const.mul ((continuous_const.sub continuous_id).pow n)).intervalIntegrable 0 T
    have hi2 : IntervalIntegrable (fun u => (T - u) ^ (n + 1)) volume 0 T :=
      ((continuous_const.sub continuous_id).pow (n + 1)).intervalIntegrable 0 T
    have h1 : ∫ u in (0 : ℝ)..T, (T * (T - u) ^ n - (T - u) ^ (n + 1)) =
        T * (∫ u in (0 : ℝ)..T, (T - u) ^ n) - ∫ u in (0 : ℝ)..T, (T - u) ^ (n + 1) := by
      rw [intervalIntegral.integral_sub hi1 hi2, intervalIntegral.integral_const_mul]
    rw [h1, hpow_int n, hpow_int (n + 1)]
    have hn1 : ((n + 1 : ℕ) : ℝ) ≠ 0 := Nat.cast_ne_zero.mpr (Nat.succ_ne_zero n)
    have hn2 : ((n + 2 : ℕ) : ℝ) ≠ 0 := Nat.cast_ne_zero.mpr (Nat.succ_ne_zero (n + 1))
    have hcast : ((n + 2 : ℕ) : ℝ) = ((n + 1 : ℕ) : ℝ) + 1 := by push_cast; ring
    field_simp [hn1, hn2]
    rw [hcast]; ring
  unfold residenceTime meanRes
  rw [hsub1, hconst (k0 + (n + 1)) (by omega) le_rfl, hM_eq, hZ_eq]
  have hn1 : ((n + 1 : ℕ) : ℝ) ≠ 0 := Nat.cast_ne_zero.mpr (Nat.succ_ne_zero n)
  have hn2 : ((n + 2 : ℕ) : ℝ) ≠ 0 := Nat.cast_ne_zero.mpr (Nat.succ_ne_zero (n + 1))
  have hTn : T ^ (n + 1) ≠ 0 := (pow_pos hT (n + 1)).ne'
  field_simp [hC_pos.ne', hn1, hn2, hTn]
  ring

/-- Theorem 4(3b) (Exact High-Exit-Rate `O(γ_k⁻²)` Residence-Time Collapse):
For ANY `m : Model`, ANY `k ≥ k0 + 2`, and ANY `0 < T₁ < T₂`:
1. `γ² * (m(q_{k0, k-1}, T; γ) - 1/γ) → -g'_{k-1}(T)` as `γ → +∞` (for any `T > 0`),
2. `γ² * (m(q_{k0, k-1}, T₂; γ) - m(q_{k0, k-1}, T₁; γ)) → g'_{k-1}(T₁) - g'_{k-1}(T₂)` as `γ → +∞`,
3. AND `g'_{k-1}(T₁) - g'_{k-1}(T₂) > 0` STRICTLY (by Lemma 2 strict log-concavity)! -/
theorem theorem4_3b_high_gamma_collapse (m : Model) {k0 k : ℕ} (hk : k0 + 2 ≤ k)
    {T₁ T₂ : ℝ} (hT₁ : 0 < T₁) (hT₁₂ : T₁ < T₂) :
    (∀ T > 0, Tendsto (fun γ : ℝ => γ ^ 2 * (meanRes (q m k0 (k - 1)) T γ - 1 / γ)) atTop
      (nhds (-(qDeriv m k0 (k - 1) T / q m k0 (k - 1) T)))) ∧
    Tendsto (fun γ : ℝ => γ ^ 2 * (meanRes (q m k0 (k - 1)) T₂ γ - meanRes (q m k0 (k - 1)) T₁ γ)) atTop
      (nhds (qDeriv m k0 (k - 1) T₁ / q m k0 (k - 1) T₁ - qDeriv m k0 (k - 1) T₂ / q m k0 (k - 1) T₂)) ∧
    0 < qDeriv m k0 (k - 1) T₁ / q m k0 (k - 1) T₁ - qDeriv m k0 (k - 1) T₂ / q m k0 (k - 1) T₂ := by
  let f := q m k0 (k - 1)
  let f' := qDeriv m k0 (k - 1)
  have hf_c : Continuous f := q_continuous m k0 (k - 1)
  have hf'_c : Continuous f' := qDeriv_continuous m k0 (k - 1)
  have hf_d : ∀ t, HasDerivAt f (f' t) t := hasDerivAt_q m k0 (k - 1)
  have hf_pos : ∀ t, 0 < t → 0 < f t := fun _ ht => q_pos m (by omega) ht
  have hf_nn : ∀ t, 0 ≤ t → 0 ≤ f t := fun _ ht => q_nonneg m k0 (k - 1) ht
  have hf0 : f 0 = 0 := q_zero_ne m (by omega)
  -- Step 1: Prove γ² * (meanRes f T γ - 1/γ) → -f'(T)/f(T) for any T > 0
  have hsingle : ∀ T > 0, Tendsto (fun γ : ℝ => γ ^ 2 * (meanRes f T γ - 1 / γ)) atTop
      (nhds (-(f' T / f T))) := by
    intro T hT
    -- Exact 1-step FTC identity: γ * M f T γ = Z f T γ - M f' T γ (since f 0 = 0!)
    have hibp_M : ∀ γ, γ * M f T γ = Z f T γ - M f' T γ := fun γ => by
      have hderiv_u : ∀ u ∈ Set.uIcc (0 : ℝ) T,
          HasDerivAt (fun x => x * Real.exp (-γ * x) * f (T - x))
            (Real.exp (-γ * u) * f (T - u) - γ * (u * Real.exp (-γ * u) * f (T - u)) -
              u * Real.exp (-γ * u) * f' (T - u)) u := fun u _ => by
        have h1 : HasDerivAt (fun x => x * Real.exp (-γ * x))
            (1 * Real.exp (-γ * u) + u * (-γ * Real.exp (-γ * u))) u :=
          (hasDerivAt_id u).mul (hasDerivAt_expKernel γ u)
        have h2 : HasDerivAt (fun x => f (T - x)) (-f' (T - u)) u := by
          have hsub : HasDerivAt (fun x : ℝ => T - x) (-1) u :=
            ((hasDerivAt_const u T).sub (hasDerivAt_id u)).congr_deriv (by ring)
          simpa [Function.comp_def] using ((hf_d (T - u)).comp u hsub).congr_deriv (by ring)
        exact (h1.mul h2).congr_deriv (by ring)
      have hc1 : Continuous (fun u => Real.exp (-γ * u) * f (T - u)) :=
        (Real.continuous_exp.comp (continuous_const.mul continuous_id)).mul (hf_c.comp (continuous_const.sub continuous_id))
      have hc2 : Continuous (fun u => γ * (u * Real.exp (-γ * u) * f (T - u))) :=
        continuous_const.mul ((continuous_id.mul (Real.continuous_exp.comp (continuous_const.mul continuous_id))).mul
          (hf_c.comp (continuous_const.sub continuous_id)))
      have hc3 : Continuous (fun u => u * Real.exp (-γ * u) * f' (T - u)) :=
        (continuous_id.mul (Real.continuous_exp.comp (continuous_const.mul continuous_id))).mul
          (hf'_c.comp (continuous_const.sub continuous_id))
      have hftc := intervalIntegral.integral_eq_sub_of_hasDerivAt hderiv_u
        (((hc1.sub hc2).sub hc3).intervalIntegrable 0 T)
      have hi1 : IntervalIntegrable (fun u => Real.exp (-γ * u) * f (T - u)) volume 0 T :=
        hc1.intervalIntegrable 0 T
      have hi2 : IntervalIntegrable (fun u => γ * (u * Real.exp (-γ * u) * f (T - u))) volume 0 T :=
        hc2.intervalIntegrable 0 T
      have hi3 : IntervalIntegrable (fun u => u * Real.exp (-γ * u) * f' (T - u)) volume 0 T :=
        hc3.intervalIntegrable 0 T
      have hsplit : ∫ u in (0 : ℝ)..T,
          (Real.exp (-γ * u) * f (T - u) - γ * (u * Real.exp (-γ * u) * f (T - u)) -
            u * Real.exp (-γ * u) * f' (T - u)) = Z f T γ - γ * M f T γ - M f' T γ := by
        rw [intervalIntegral.integral_sub (hi1.sub hi2) hi3,
            intervalIntegral.integral_sub hi1 hi2,
            intervalIntegral.integral_const_mul]
        rfl
      rw [hsplit, sub_self, hf0, mul_zero, zero_mul, zero_mul, sub_zero] at hftc
      linarith
    -- Show γ² * M f' T γ → f'(T) using watson_ratio_tendsto at d = 1!
    have hM'_lim : Tendsto (fun γ : ℝ => γ ^ 2 * M f' T γ) atTop (nhds (f' T)) := by
      have hw := watson_ratio_tendsto 1 hf'_c hT
      have hden_lim : Tendsto (fun γ : ℝ => 1 - (1 + γ * T) * Real.exp (-γ * T)) atTop (nhds 1) := by
        have h0 := pow_mul_exp_neg_tendsto_zero 0 hT
        have h1 := (pow_mul_exp_neg_tendsto_zero 1 hT).mul_const T
        rw [zero_mul] at h1
        have hsum : Tendsto (fun γ : ℝ => (1 + γ * T) * Real.exp (-γ * T)) atTop (nhds (0 + 0)) := by
          refine (h0.add h1).congr fun γ => by simp; ring
        rw [add_zero] at hsum
        simpa using tendsto_const_nhds.sub hsum
      have hprod := hw.mul hden_lim
      rw [mul_one] at hprod
      refine hprod.congr' ?_
      have hev_pos : ∀ᶠ γ : ℝ in atTop, 0 < 1 - (1 + γ * T) * Real.exp (-γ * T) :=
        (tendsto_order.mp hden_lim).1 0 zero_lt_one
      filter_upwards [eventually_gt_atTop (0 : ℝ), hev_pos] with γ hγ hden_p
      have hden_eq : ∫ s in (0 : ℝ)..T, s ^ 1 * Real.exp (-γ * s) =
          (1 - (1 + γ * T) * Real.exp (-γ * T)) / γ ^ 2 := by
        simp only [pow_one]
        have hftc := intervalIntegral.integral_eq_sub_of_hasDerivAt
          (f := fun s => -((1 + γ * s) * Real.exp (-γ * s)) / γ ^ 2)
          (f' := fun s => s * Real.exp (-γ * s))
          (fun x _ => by
            have h1 : HasDerivAt (fun s : ℝ => 1 + γ * s) γ x :=
              ((hasDerivAt_const x (1 : ℝ)).add ((hasDerivAt_id x).const_mul γ)).congr_deriv (by ring)
            have h2 := ((h1.mul (hasDerivAt_expKernel γ x)).neg).div_const (γ ^ 2)
            refine h2.congr_deriv ?_
            unfold expKernel; field_simp [hγ.ne']; ring)
          ((continuous_id.mul (Real.continuous_exp.comp (continuous_const.mul continuous_id))).intervalIntegrable 0 T)
        rw [hftc]; simp only [mul_zero, add_zero, one_mul, Real.exp_zero]
        field_simp [hγ.ne']; ring
      have hnum_eq : ∫ s in (0 : ℝ)..T, s ^ 1 * Real.exp (-γ * s) * f' (T - s) = M f' T γ := by
        unfold M; simp only [pow_one]
      have hden_p' : 1 - (1 + γ * T) * Real.exp (-(γ * T)) ≠ 0 := by simpa [neg_mul] using hden_p.ne'
      rw [hnum_eq, hden_eq]
      field_simp [hγ.ne', hden_p.ne', hden_p']
    have hZ_lim := Z_mul_gamma_tendsto hf_c hT
    have hdiv := hM'_lim.neg.div hZ_lim (hf_pos T hT).ne'
    rw [neg_div] at hdiv
    refine hdiv.congr' ?_
    filter_upwards [eventually_gt_atTop (0 : ℝ)] with γ hγ
    have hZ_ne : Z f T γ ≠ 0 := (Z_pos hf_c hf_pos hf_nn hT γ).ne'
    dsimp only [Pi.div_apply]
    unfold meanRes
    have h1 := hibp_M γ
    field_simp [hγ.ne', hZ_ne]
    nlinarith
  have hT₂ : 0 < T₂ := lt_trans hT₁ hT₁₂
  refine ⟨hsingle, ?_, ?_⟩
  · have hsub := (hsingle T₂ hT₂).sub (hsingle T₁ hT₁)
    have hlim_eq : -(f' T₂ / f T₂) - -(f' T₁ / f T₁) = f' T₁ / f T₁ - f' T₂ / f T₂ := by ring
    rw [hlim_eq] at hsub
    refine hsub.congr fun γ => by ring
  · have hstrict := q_logDeriv_strictAnti m (k0 := k0) (k := k - 1) (by omega) hT₁ hT₂ hT₁₂
    dsimp only at hstrict
    linarith

end HuntingtonCAG
