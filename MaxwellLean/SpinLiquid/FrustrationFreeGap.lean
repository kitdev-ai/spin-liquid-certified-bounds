import Mathlib.Data.Matrix.Basic
import Mathlib.Basic.Real.Basic
import Mathlib.Basic.Complex.Basic
import Mathlib.Analysis.RCLike.Basic
import Mathlib.Analysis.Complex.Order
import Mathlib.LinearAlgebra.Matrix.PosDef
import Mathlib.Algebra.BigOperators.Group.Finset.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import MaxwellLean.SpinLiquid.PosDefCert
import MaxwellLean.SpinLiquid.TilingZeroSum

/-!
# Standalone Frustration-Free Spectral-Gap Criterion (Knabe / Gosset–Mozgunov Algebra)

**Domain Boundary Notice (Mathematical Precision):**
The theorems below apply **strictly to frustration-free parent Hamiltonians** `H = ∑_x P_x`
with `P_x ≥ 0` and `H |ψ₀⟩ = 0` (e.g. 1D AKLT, 2D RVB–Klein models). They do **NOT** apply
to strongly frustrated antiferromagnets such as 2D Kagome KHAF or 2D Triangular `J₁–J₂`,
where `⟨ψ₀ | H_u - μ I | ψ₀⟩ > 0` extensively. For frustrated spin liquids, see
`ObservableEnclosure.lean` (dual-tilted thermodynamic observable enclosures).

Proves (`0 sorry`, `0 custom axioms`, `0 native_decide`):
1. `spectral_gap_of_sq_ge_gamma_mul`:
   If `H` is real symmetric and `H * H - γ • H ≥ 0` with `γ > 0`, then for every nonzero
   eigenstate `ψ` orthogonal to `ker(H)` (specifically any eigenstate `H ψ = λ ψ` with `λ > 0`),
   we have `λ ≥ γ`!
2. `knabe_operator_gap_from_local_decomposition`:
   If `H * H - γ • H = ∑ c ∈ C, w c • G_c + ∑ z ∈ Z, R_z` with `w c ≥ 0`, `G_c ≥ 0`, and
   exact zero-sum cancellation `∑ z ∈ Z, R_z = 0`, then `H * H - γ • H ≥ 0`, certifying a
   uniform spectral gap `Δ(H) ≥ γ`!
-/

namespace MaxwellLean.SpinLiquid

open Matrix BigOperators Finset
open scoped ComplexOrder

set_option linter.style.longLine false

/-- **Spectral-Gap Positivity Lemma**:
If `H` is real symmetric and `(H * H - γ • H).PosSemidef`, then every nonzero real eigenstate
`ψ` with `H *ᵥ ψ = λ • ψ` and `λ > 0` satisfies `λ ≥ γ`. -/
theorem spectral_gap_of_sq_ge_gamma_mul {D : ℕ}
    (H : Matrix (Fin D) (Fin D) ℝ) (γ lam : ℝ)
    (hSq : (H * H - γ • H).PosSemidef)
    (ψ : Fin D → ℝ) (hψ : ψ ≠ 0)
    (hEig : H *ᵥ ψ = lam • ψ) (hLamPos : 0 < lam) :
    γ ≤ lam := by
  have hq : 0 ≤ ψ ⬝ᵥ ((H * H - γ • H) *ᵥ ψ) := by
    simpa [star_trivial] using hSq.dotProduct_mulVec_nonneg ψ
  have hmul : (H * H - γ • H) *ᵥ ψ = (lam ^ 2 - γ * lam) • ψ := by
    rw [Matrix.sub_mulVec, ← Matrix.mulVec_mulVec, Matrix.smul_mulVec, hEig,
      Matrix.mulVec_smul, hEig, smul_smul, smul_smul, ← sub_smul]
    congr 1
    ring
  rw [hmul, dotProduct_smul, smul_eq_mul] at hq
  have hnorm : 0 < ψ ⬝ᵥ ψ := by
    have hp : 0 < realNormSq ψ := realNormSq_pos hψ
    have heq : ψ ⬝ᵥ ψ = realNormSq ψ := by
      simp only [dotProduct, realNormSq]
      refine Finset.sum_congr rfl fun i _ => by ring
    linarith
  have hfac : 0 ≤ lam ^ 2 - γ * lam := by
    nlinarith
  nlinarith

/-- **Knabe / Gosset–Mozgunov Operator Positivity Reduction**:
If `H * H - γ • H` decomposes as a nonnegative combination of local PSD patch operators `G_c`
plus exact zero-sum terms `R_z`, then `(H * H - γ • H).PosSemidef`, implying `Δ(H) ≥ γ`
for all strictly positive eigenvalues of `H`. -/
theorem knabe_operator_gap_from_local_decomposition {D : ℕ} {ιC ιZ : Type*}
    (C : Finset ιC) (Z : Finset ιZ)
    (H : Matrix (Fin D) (Fin D) ℝ) (γ : ℝ)
    (w : ιC → ℝ) (G : ιC → Matrix (Fin D) (Fin D) ℝ)
    (R : ιZ → Matrix (Fin D) (Fin D) ℝ)
    (hDecomp : H * H - γ • H = (∑ c ∈ C, w c • G c) + ∑ z ∈ Z, R z)
    (hZero : ∑ z ∈ Z, R z = 0)
    (hw : ∀ c ∈ C, 0 ≤ w c)
    (hG : ∀ c ∈ C, (G c).PosSemidef) :
    (H * H - γ • H).PosSemidef := by
  rw [hDecomp, hZero, add_zero]
  refine Matrix.posSemidef_sum C fun c hc => ?_
  exact (hG c hc).smul (hw c hc)

end MaxwellLean.SpinLiquid
