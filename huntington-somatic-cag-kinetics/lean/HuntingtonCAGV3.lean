import HuntingtonCAG
import HuntingtonCAG.Contractions
import HuntingtonCAG.OptimalDesign
import HuntingtonCAG.GeneralDimDPI

/-!
# HuntingtonCAGV3: Extended Machine-Checked Formalization Umbrella

Imports the complete v2 baseline (`HuntingtonCAG`, 36 core theorems unchanged) together with
all three v3 formalization extensions:

1. `HuntingtonCAG.Contractions`: Birth-death-killing (BDK) CTMC with contractions (`k -> k - 1`),
   pure-birth support contrast, return-loop curvature, gauge equivalence & aliasing invariants,
   and 2-age edge-flux identifiability (plus algebraic rate extraction from `Q₁ = Q₂`).
2. `HuntingtonCAG.OptimalDesign`: 2×2 and general-`p` Fisher Information Matrices, collapsed-design
   singularity, exact D-, c-, and A-optimal budget allocation & Kiefer–Wolfowitz leverage, exact
   Laguerre & horizon-capped constant-rate optimal ages, and general non-homogeneous `Model`
   optimal-age existence & peak-bracketing Euler–Lagrange theorem.
3. `HuntingtonCAG.GeneralDimDPI`: Full general-dimension (`∀ d : ℕ`, `Fin d`) Extended Complete
   Chebyshev (`ECT`) system & Gap-`d` backward recovery (`Lemma 5`), plus finite-space (`[Fintype Ω]`)
   general-`d` Fisher Information, Loewner Data Processing Inequality (`I_snap ≼ I_path`), Loewner
   inversion monotonicity, multivariate Cramér–Rao, positivity of the postulated diagonal CTMC
   formula (`ctmcPathFisherDiag`, not bridged to CTMC path measures), Chebyshev association, and
   convex `f`-divergence DPI.
-/
