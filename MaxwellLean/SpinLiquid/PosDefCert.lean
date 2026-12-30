import Mathlib.Data.Matrix.Basic
import Mathlib.Data.Rat.Cast.Defs
import Mathlib.Basic.Real.Basic
import Mathlib.Basic.Complex.Basic
import Mathlib.Analysis.RCLike.Basic
import Mathlib.Analysis.Complex.Order
import Mathlib.LinearAlgebra.Matrix.PosDef
import Mathlib.Algebra.BigOperators.Group.Finset.Basic
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Positivity

/-!
# Exact Positive-Semidefiniteness Certificates in Pure Lean 4

Proves sound, zero-`sorry`, zero-axiom, zero-`native_decide` matrix PSD certification theorems:

1. `posSemidef_of_diagDom_real`: Symmetric diagonally dominant real matrices are `PosSemidef`.
2. `posSemidef_of_ratLDLT`: Exact rational `A = L D Lᵀ` with `D ≥ 0` implies
   `(A.map Rat.cast).PosSemidef`.
3. `posSemidef_of_intCholeskyGershgorin`: If `S > 0` and `E = S • A - L * Lᵀ` is symmetric and
   diagonally dominant over `ℤ`, then `(A.map Int.cast).PosSemidef`.
4. `posSemidef_of_intCholeskyGershgorin_shift`: One-shot Gershgorin margin repair: if
   `S • A - L * Lᵀ` has row-wise off-diagonal deficit at most `δ ≥ 0`, then
   `((S • A + δ • 1).map Int.cast).PosSemidef`.
5. `posSemidef_complex_of_real`: Any real symmetric `PosSemidef` matrix remains `PosSemidef`
   over `ℂ`.
-/

namespace MaxwellLean.SpinLiquid

open Matrix BigOperators Finset
open scoped ComplexOrder

/-- Exact rational `d × d` matrix. -/
abbrev QMat (d : ℕ) := Matrix (Fin d) (Fin d) ℚ

/-- Exact integer `d × d` matrix. -/
abbrev ZMat (d : ℕ) := Matrix (Fin d) (Fin d) ℤ

/-! ### 1. Symmetric Diagonally Dominant Matrices are Positive Semidefinite -/

private lemma abs_mul_two_le_sq_add_sq (a b : ℝ) : 2 * |a| * |b| ≤ a ^ 2 + b ^ 2 := by
  have h : 0 ≤ (|a| - |b|) ^ 2 := sq_nonneg _
  have ha : |a| ^ 2 = a ^ 2 := sq_abs a
  have hb : |b| ^ 2 = b ^ 2 := sq_abs b
  nlinarith

/-- Every real symmetric matrix with `E i i ≥ ∑_{j ≠ i} |E i j|` is positive semidefinite. -/
theorem posSemidef_of_diagDom_real {d : ℕ} (E : Matrix (Fin d) (Fin d) ℝ)
    (hSymm : E.IsSymm)
    (hDom : ∀ i : Fin d, (∑ j ∈ Finset.univ.erase i, |E i j|) ≤ E i i) :
    E.PosSemidef := by
  have hHerm : E.IsHermitian := by
    rw [Matrix.IsHermitian, Matrix.conjTranspose_eq_transpose_of_trivial]
    exact hSymm
  refine Matrix.PosSemidef.of_dotProduct_mulVec_nonneg hHerm fun x => ?_
  simp only [star_trivial, dotProduct, mulVec]
  -- Expand xᵀ E x = ∑_i E_{ii} x_i² + ∑_i ∑_{j ≠ i} E_{ij} x_i x_j
  have hsplit : (∑ i : Fin d, x i * ∑ j : Fin d, E i j * x j) =
      (∑ i : Fin d, E i i * (x i) ^ 2) +
      (∑ i : Fin d, ∑ j ∈ Finset.univ.erase i, E i j * x i * x j) := by
    rw [← Finset.sum_add_distrib]
    refine Finset.sum_congr rfl fun i _ => ?_
    rw [Finset.mul_sum, ← Finset.add_sum_erase _ _ (Finset.mem_univ i)]
    congr 1
    · ring
    · refine Finset.sum_congr rfl fun j _ => ?_; ring
  rw [hsplit]
  -- Bound each off-diagonal term using AM-GM:
  --   -(1/2)|E_ij|(x_i² + x_j²) ≤ E_ij x_i x_j
  have hoff_bound :
      -(∑ i : Fin d, ∑ j ∈ Finset.univ.erase i, (1 / 2 : ℝ) * |E i j| * ((x i) ^ 2 + (x j) ^ 2)) ≤
      ∑ i : Fin d, ∑ j ∈ Finset.univ.erase i, E i j * x i * x j := by
    rw [← Finset.sum_neg_distrib]
    refine Finset.sum_le_sum fun i _ => ?_
    rw [← Finset.sum_neg_distrib]
    refine Finset.sum_le_sum fun j _ => ?_
    have h1 : -(|E i j| * |x i| * |x j|) ≤ E i j * x i * x j := by
      have habs : |E i j * x i * x j| = |E i j| * |x i| * |x j| := by
        rw [abs_mul, abs_mul]
      rw [← habs]
      exact neg_abs_le _
    have h2 : 2 * |x i| * |x j| ≤ (x i) ^ 2 + (x j) ^ 2 := abs_mul_two_le_sq_add_sq (x i) (x j)
    have he : 0 ≤ |E i j| := abs_nonneg _
    nlinarith
  -- By symmetry E i j = E j i:
  --   ∑_i ∑_{j≠i} (1/2)|E_ij|(x_i² + x_j²) = ∑_i (∑_{j≠i} |E_ij|) x_i²
  have hsymm_collapse :
      (∑ i : Fin d, ∑ j ∈ Finset.univ.erase i, (1 / 2 : ℝ) * |E i j| * ((x i) ^ 2 + (x j) ^ 2)) =
      ∑ i : Fin d, (∑ j ∈ Finset.univ.erase i, |E i j|) * (x i) ^ 2 := by
    have h_add :
        (∑ i : Fin d, ∑ j ∈ Finset.univ.erase i, (1 / 2 : ℝ) * |E i j| * ((x i) ^ 2 + (x j) ^ 2)) =
        (∑ i : Fin d, ∑ j ∈ Finset.univ.erase i, (1 / 2 : ℝ) * |E i j| * (x i) ^ 2) +
        (∑ i : Fin d, ∑ j ∈ Finset.univ.erase i, (1 / 2 : ℝ) * |E i j| * (x j) ^ 2) := by
      rw [← Finset.sum_add_distrib]
      refine Finset.sum_congr rfl fun i _ => ?_
      rw [← Finset.sum_add_distrib]
      refine Finset.sum_congr rfl fun j _ => ?_
      ring
    rw [h_add]
    -- Rewrite second double sum by swapping i and j via indicator over univ × univ
    have h_swap :
        (∑ i : Fin d, ∑ j ∈ Finset.univ.erase i, (1 / 2 : ℝ) * |E i j| * (x j) ^ 2) =
        ∑ i : Fin d, ∑ j ∈ Finset.univ.erase i, (1 / 2 : ℝ) * |E i j| * (x i) ^ 2 := by
      have to_ite : ∀ (f : Fin d → Fin d → ℝ),
          (∑ i : Fin d, ∑ j ∈ Finset.univ.erase i, f i j) =
          ∑ i : Fin d, ∑ j : Fin d, if j = i then 0 else f i j := fun f => by
        refine Finset.sum_congr rfl fun i _ => ?_
        rw [← Finset.add_sum_erase _ (fun j => if j = i then 0 else f i j) (Finset.mem_univ i)]
        simp only [ite_true, zero_add]
        refine Finset.sum_congr rfl fun j hj => ?_
        simp [Finset.ne_of_mem_erase hj]
      rw [to_ite, to_ite, Finset.sum_comm]
      refine Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun j _ => ?_
      by_cases hji : j = i
      · subst hji; simp
      · have hij : i ≠ j := Ne.symm hji
        have hEij : E j i = E i j := by
          have := congr_fun (congr_fun hSymm i) j
          simpa [Matrix.transpose_apply] using this
        simp [hji, hij, hEij]
    rw [h_swap, ← Finset.sum_add_distrib]
    refine Finset.sum_congr rfl fun i _ => ?_
    rw [← Finset.sum_add_distrib, Finset.sum_mul]
    refine Finset.sum_congr rfl fun j _ => ?_
    ring
  have hmain : 0 ≤ ∑ i : Fin d, (E i i - ∑ j ∈ Finset.univ.erase i, |E i j|) * (x i) ^ 2 := by
    refine Finset.sum_nonneg fun i _ => mul_nonneg (sub_nonneg.mpr (hDom i)) (sq_nonneg _)
  have hrew : (∑ i : Fin d, (E i i - ∑ j ∈ Finset.univ.erase i, |E i j|) * (x i) ^ 2) =
      (∑ i : Fin d, E i i * (x i) ^ 2) -
      (∑ i : Fin d, (∑ j ∈ Finset.univ.erase i, |E i j|) * (x i) ^ 2) := by
    rw [← Finset.sum_sub_distrib]
    refine Finset.sum_congr rfl fun i _ => ?_
    ring
  linarith

/-! ### 2. Exact Rational `L D Lᵀ` Positivity Certificate -/

/-- Exact rational `L D Lᵀ` certificate: if `A = L D Lᵀ` over `ℚ` with `D k ≥ 0`,
then `A` cast to `ℝ` is positive semidefinite. -/
theorem posSemidef_of_ratLDLT {d : ℕ} (A L : QMat d) (D : Fin d → ℚ)
    (hD : ∀ k : Fin d, 0 ≤ D k)
    (hEq : ∀ i j : Fin d, A i j = ∑ k : Fin d, L i k * D k * L j k) :
    (A.map (Rat.cast : ℚ → ℝ)).PosSemidef := by
  let Lr : Matrix (Fin d) (Fin d) ℝ := L.map (Rat.cast : ℚ → ℝ)
  let Dr : Fin d → ℝ := fun k => (D k : ℝ)
  have hDr : 0 ≤ Dr := fun k => Rat.cast_nonneg.mpr (hD k)
  have hFactor : A.map (Rat.cast : ℚ → ℝ) = (Lrᵀ)ᴴ * Matrix.diagonal Dr * Lrᵀ := by
    ext i j
    simp only [Matrix.map_apply, hEq i j, Matrix.mul_apply, Matrix.diagonal_apply,
      Matrix.conjTranspose_apply, Matrix.transpose_apply, star_trivial, Lr, Dr]
    push_cast
    refine Finset.sum_congr rfl fun k _ => ?_
    simp [Finset.sum_ite_eq', mul_left_comm, mul_comm]
  rw [hFactor]
  exact (Matrix.PosSemidef.diagonal hDr).conjTranspose_mul_mul_same Lrᵀ

/-! ### 3. Exact Integer Cholesky–Gershgorin Positivity Certificate -/

/-- Core exact integer Cholesky–Gershgorin theorem:
if `S > 0`, `A` is symmetric over `ℤ`, and the exact integer residual
`E = S • A - L * Lᵀ` is diagonally dominant, then `A` cast to `ℝ` is `PosSemidef`. -/
theorem posSemidef_of_intCholeskyGershgorin {d : ℕ} (S : ℤ) (hS : 0 < S)
    (A L : ZMat d) (hSymm : A.IsSymm)
    (hDom : ∀ i : Fin d,
      (∑ j ∈ Finset.univ.erase i, |S * A i j - ∑ k : Fin d, L i k * L j k|) ≤
      S * A i i - ∑ k : Fin d, L i k * L i k) :
    (A.map (Int.cast : ℤ → ℝ)).PosSemidef := by
  let Ar : Matrix (Fin d) (Fin d) ℝ := A.map (Int.cast : ℤ → ℝ)
  let Lr : Matrix (Fin d) (Fin d) ℝ := L.map (Int.cast : ℤ → ℝ)
  let Sr : ℝ := (S : ℝ)
  have hSr : 0 < Sr := Int.cast_pos.mpr hS
  let Er : Matrix (Fin d) (Fin d) ℝ := Sr • Ar - (Lrᵀ)ᴴ * Lrᵀ
  -- 1. L Lᵀ is PosSemidef
  have hLL : ((Lrᵀ)ᴴ * Lrᵀ).PosSemidef := by
    have h1 := (Matrix.PosSemidef.one (n := Fin d) (R := ℝ)).conjTranspose_mul_mul_same Lrᵀ
    simpa [Matrix.mul_one] using h1
  -- 2. Er is symmetric
  have hErSymm : Er.IsSymm := by
    ext i j
    have hAij : A j i = A i j := by
      have := congr_fun (congr_fun hSymm i) j
      simpa [Matrix.transpose_apply] using this
    simp only [Er, Ar, Lr, Matrix.transpose_apply, Matrix.sub_apply, Matrix.smul_apply,
      Matrix.map_apply, Matrix.mul_apply, Matrix.conjTranspose_apply, star_trivial, smul_eq_mul]
    rw [hAij]
    congr 1
    refine Finset.sum_congr rfl fun k _ => by ring
  -- 3. Er is diagonally dominant over ℝ
  have hErDom : ∀ i : Fin d, (∑ j ∈ Finset.univ.erase i, |Er i j|) ≤ Er i i := by
    intro i
    have hcast : ∀ i j : Fin d,
        Er i j = ((S * A i j - ∑ k : Fin d, L i k * L j k : ℤ) : ℝ) := fun i j => by
      simp only [Er, Ar, Lr, Sr, Matrix.sub_apply, Matrix.smul_apply, Matrix.map_apply,
        Matrix.mul_apply, Matrix.conjTranspose_apply, Matrix.transpose_apply, star_trivial,
        smul_eq_mul]
      push_cast
      rfl
    rw [hcast i i]
    have hsum : (∑ j ∈ Finset.univ.erase i, |Er i j|) =
        ((∑ j ∈ Finset.univ.erase i, |S * A i j - ∑ k : Fin d, L i k * L j k| : ℤ) : ℝ) := by
      rw [Int.cast_sum]
      refine Finset.sum_congr rfl fun j _ => ?_
      rw [hcast i j, Int.cast_abs]
    rw [hsum]
    exact Int.cast_le.mpr (hDom i)
  -- 4. Er is PosSemidef
  have hEr : Er.PosSemidef := posSemidef_of_diagDom_real Er hErSymm hErDom
  -- 5. Sr • Ar = Lr * Lrᵀ + Er is PosSemidef, divide by Sr > 0
  have hSA : (Sr • Ar).PosSemidef := by
    have hEq : Sr • Ar = (Lrᵀ)ᴴ * Lrᵀ + Er := by simp [Er]
    rw [hEq]
    exact hLL.add hEr
  have hinv : Ar = Sr⁻¹ • (Sr • Ar) := by
    rw [smul_smul, inv_mul_cancel₀ (ne_of_gt hSr), one_smul]
  rw [show A.map (Int.cast : ℤ → ℝ) = Ar from rfl, hinv]
  exact hSA.smul (inv_nonneg.mpr (le_of_lt hSr))

/-- One-shot Gershgorin margin repair version:
if `E = S • A - L * Lᵀ` has row deficit at most `δ ≥ 0`, then `S • A + δ • 1` is `PosSemidef`. -/
theorem posSemidef_of_intCholeskyGershgorin_shift {d : ℕ} (S δ : ℤ)
    (A L : ZMat d) (hSymm : A.IsSymm)
    (hDom : ∀ i : Fin d,
      (∑ j ∈ Finset.univ.erase i, |S * A i j - ∑ k : Fin d, L i k * L j k|) ≤
      S * A i i + δ - ∑ k : Fin d, L i k * L i k) :
    ((S • A + δ • (1 : ZMat d)).map (Int.cast : ℤ → ℝ)).PosSemidef := by
  let B : ZMat d := S • A + δ • (1 : ZMat d)
  have hBSymm : B.IsSymm := by
    ext i j
    have hAij : A j i = A i j := by
      have := congr_fun (congr_fun hSymm i) j
      simpa [Matrix.transpose_apply] using this
    simp only [B, Matrix.transpose_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
      Matrix.one_apply, hAij]
    by_cases hij : i = j
    · subst hij; simp
    · simp [hij, Ne.symm hij]
  have hBDom : ∀ i : Fin d,
      (∑ j ∈ Finset.univ.erase i, |(1 : ℤ) * B i j - ∑ k : Fin d, L i k * L j k|) ≤
      (1 : ℤ) * B i i - ∑ k : Fin d, L i k * L i k := by
    intro i
    have hdiag : (1 : ℤ) * B i i - ∑ k : Fin d, L i k * L i k =
        S * A i i + δ - ∑ k : Fin d, L i k * L i k := by
      simp only [B, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul, Matrix.one_apply,
        ite_true, mul_one, one_mul]
    rw [hdiag]
    have hoff : (∑ j ∈ Finset.univ.erase i, |(1 : ℤ) * B i j - ∑ k : Fin d, L i k * L j k|) =
        ∑ j ∈ Finset.univ.erase i, |S * A i j - ∑ k : Fin d, L i k * L j k| := by
      refine Finset.sum_congr rfl fun j hj => ?_
      have hne : i ≠ j := Ne.symm (Finset.ne_of_mem_erase hj)
      simp only [B, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul, Matrix.one_apply,
        hne, ite_false, mul_zero, add_zero, one_mul]
    rw [hoff]
    exact hDom i
  exact posSemidef_of_intCholeskyGershgorin 1 Int.one_pos B L hBSymm hBDom

/-! ### 4. Lifting Real Symmetric `PosSemidef` to `ℂ` -/

/-- Any real symmetric positive semidefinite matrix is also positive semidefinite over `ℂ`. -/
theorem posSemidef_complex_of_real {d : ℕ} (A : Matrix (Fin d) (Fin d) ℝ)
    (hA : A.PosSemidef) :
    (A.map (Complex.ofReal : ℝ → ℂ)).PosSemidef := by
  have hSymm : A.IsSymm := by
    have hH := hA.isHermitian
    rw [Matrix.IsHermitian, Matrix.conjTranspose_eq_transpose_of_trivial] at hH
    exact hH
  have hHermC : (A.map (Complex.ofReal : ℝ → ℂ)).IsHermitian := by
    ext i j
    have hAji : A j i = A i j := by
      have := congr_fun (congr_fun hSymm i) j
      simpa [Matrix.transpose_apply] using this
    simp [Matrix.conjTranspose_apply, Matrix.map_apply, hAji]
  refine Matrix.PosSemidef.of_dotProduct_mulVec_nonneg hHermC fun z => ?_
  let xr : Fin d → ℝ := fun i => (z i).re
  let xi : Fin d → ℝ := fun i => (z i).im
  have hxr : 0 ≤ xr ⬝ᵥ (A *ᵥ xr) := by
    simpa [star_trivial] using hA.dotProduct_mulVec_nonneg xr
  have hxi : 0 ≤ xi ⬝ᵥ (A *ᵥ xi) := by
    simpa [star_trivial] using hA.dotProduct_mulVec_nonneg xi
  -- Show star z ⬝ᵥ (A_C *ᵥ z) = ((xr ⬝ᵥ A *ᵥ xr + xi ⬝ᵥ A *ᵥ xi : ℝ) : ℂ)
  have hEq : star z ⬝ᵥ ((A.map (Complex.ofReal : ℝ → ℂ)) *ᵥ z) =
      (((xr ⬝ᵥ (A *ᵥ xr) + xi ⬝ᵥ (A *ᵥ xi) : ℝ)) : ℂ) := by
    apply Complex.ext
    · -- Real part
      have hre : ∀ (f : Fin d → ℂ), (∑ i : Fin d, f i).re = ∑ i : Fin d, (f i).re := fun f =>
        map_sum Complex.reAddGroupHom f Finset.univ
      simp only [dotProduct, mulVec, Matrix.map_apply, Pi.star_apply, Complex.star_def,
        Complex.ofReal_re, Finset.mul_sum, xr, xi]
      rw [hre]
      simp_rw [hre, Complex.mul_re, Complex.mul_im, Complex.conj_re, Complex.conj_im,
        Complex.ofReal_re, Complex.ofReal_im]
      rw [← Finset.sum_add_distrib]
      refine Finset.sum_congr rfl fun i _ => ?_
      rw [← Finset.sum_add_distrib]
      refine Finset.sum_congr rfl fun j _ => ?_
      ring
    · -- Imaginary part vanishes by symmetry A i j = A j i
      have him : ∀ (f : Fin d → ℂ), (∑ i : Fin d, f i).im = ∑ i : Fin d, (f i).im := fun f =>
        map_sum Complex.imAddGroupHom f Finset.univ
      simp only [dotProduct, mulVec, Matrix.map_apply, Pi.star_apply, Complex.star_def,
        Complex.ofReal_im, Finset.mul_sum]
      rw [him]
      simp_rw [him, Complex.mul_im, Complex.mul_re, Complex.conj_re, Complex.conj_im,
        Complex.ofReal_re, Complex.ofReal_im]
      have hskew :
          (∑ i : Fin d, ∑ j : Fin d,
            ((z i).re * (A i j * (z j).im + 0 * (z j).re) +
              -(z i).im * (A i j * (z j).re - 0 * (z j).im))) =
          (∑ i : Fin d, ∑ j : Fin d, A i j * (z i).re * (z j).im) -
          (∑ i : Fin d, ∑ j : Fin d, A i j * (z i).im * (z j).re) := by
        rw [← Finset.sum_sub_distrib]
        refine Finset.sum_congr rfl fun i _ => ?_
        rw [← Finset.sum_sub_distrib]
        refine Finset.sum_congr rfl fun j _ => ?_
        ring
      rw [hskew]
      have hswap : (∑ i : Fin d, ∑ j : Fin d, A i j * (z i).im * (z j).re) =
          ∑ i : Fin d, ∑ j : Fin d, A i j * (z i).re * (z j).im := by
        rw [Finset.sum_comm]
        refine Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun j _ => ?_
        have hAji : A j i = A i j := by
          have := congr_fun (congr_fun hSymm i) j
          simpa [Matrix.transpose_apply] using this
        rw [hAji]; ring
      rw [hswap, sub_self]
  rw [hEq]
  exact Complex.zero_le_real.mpr (add_nonneg hxr hxi)

/-! ### 5. Pure-Kernel Decidable List-Based Integer Cholesky–Gershgorin Verifier -/

/-- Build a `ZMat d` from a list of rows (padding out-of-bounds with `0`). -/
def matOfRows (d : ℕ) (rows : List (List ℤ)) : ZMat d :=
  fun i j => (rows.getD i.val []).getD j.val 0

/-- Sequential dot product of two integer lists (O(min len) in the Lean 4 kernel). -/
def dotIntList : List ℤ → List ℤ → ℤ
  | [], _ => 0
  | _, [] => 0
  | a :: as, b :: bs => a * b + dotIntList as bs

private lemma getD_cons_zero {α : Type*} (a : α) (l : List α) (d0 : α) :
    (a :: l).getD 0 d0 = a := rfl

private lemma getD_cons_succ {α : Type*} (a : α) (l : List α) (n : ℕ) (d0 : α) :
    (a :: l).getD (n + 1) d0 = l.getD n d0 := rfl

private lemma getD_nil {α : Type*} (n : ℕ) (d0 : α) : ([] : List α).getD n d0 = d0 := by
  cases n <;> rfl

private lemma dotIntList_eq_sum_range (u v : List ℤ) :
    ∀ n : ℕ, u.length ≤ n → v.length ≤ n →
      dotIntList u v = ∑ k ∈ Finset.range n, u.getD k 0 * v.getD k 0 := by
  induction u generalizing v with
  | nil =>
    intro n _ _
    simp only [dotIntList]
    symm
    refine Finset.sum_eq_zero fun k _ => ?_
    simp
  | cons a as ih =>
    cases v with
    | nil =>
      intro n _ _
      simp only [dotIntList]
      symm
      refine Finset.sum_eq_zero fun k _ => ?_
      simp
    | cons b bs =>
      intro n hu hv
      cases n with
      | zero => simp at hu
      | succ m =>
        simp only [List.length_cons, Nat.add_le_add_iff_right] at hu hv
        rw [dotIntList, Finset.sum_range_succ', getD_cons_zero, getD_cons_zero, add_comm]
        congr 1
        · rw [ih bs m hu hv]
          refine Finset.sum_congr rfl fun k _ => ?_
          rw [getD_cons_succ, getD_cons_succ]

lemma dotIntList_eq_fin_sum {d : ℕ} (u v : List ℤ) (hu : u.length ≤ d) (hv : v.length ≤ d) :
    dotIntList u v = ∑ k : Fin d, u.getD k.val 0 * v.getD k.val 0 := by
  rw [Fin.sum_univ_eq_sum_range (fun k => u.getD k 0 * v.getD k 0) d]
  exact dotIntList_eq_sum_range u v d hu hv

/-- Compute `∑_{j ≠ i} |S * A_{ij} - dot(lRow, L_j)|` by sequentially walking `aRow` and `lAll`. -/
def rowOffDiagSumAux (S : ℤ) (lRow : List ℤ) (i : ℕ) :
    ℕ → List ℤ → List (List ℤ) → ℤ
  | _, [], _ => 0
  | _, _, [] => 0
  | j, a :: as, lj :: ljs =>
    let term := if j == i then 0 else |S * a - dotIntList lRow lj|
    term + rowOffDiagSumAux S lRow i (j + 1) as ljs

private lemma rowOffDiagSumAux_eq (S : ℤ) (lRow : List ℤ) (i : ℕ) :
    ∀ (aRow : List ℤ) (lAll : List (List ℤ)) (j0 : ℕ),
      aRow.length = lAll.length →
      rowOffDiagSumAux S lRow i j0 aRow lAll =
        ∑ k ∈ Finset.range aRow.length,
          if j0 + k = i then 0 else |S * aRow.getD k 0 - dotIntList lRow (lAll.getD k [])| := by
  intro aRow
  induction aRow with
  | nil =>
    intro lAll j0 hlen
    cases lAll with
    | nil => simp [rowOffDiagSumAux]
    | cons _ _ => simp at hlen
  | cons a as ih =>
    intro lAll j0 hlen
    cases lAll with
    | nil => simp at hlen
    | cons lj ljs =>
      simp only [List.length_cons, Nat.add_right_cancel_iff] at hlen
      rw [rowOffDiagSumAux, List.length_cons, Finset.sum_range_succ', add_comm]
      congr 1
      · rw [ih ljs (j0 + 1) hlen]
        refine Finset.sum_congr rfl fun k _ => ?_
        have hidx : j0 + 1 + k = j0 + (k + 1) := by omega
        rw [hidx, getD_cons_succ, getD_cons_succ]
      · simp only [add_zero, getD_cons_zero]
        by_cases hji : j0 = i
        · simp [hji]
        · have hb : (j0 == i) = false := beq_false_of_ne hji
          simp [hji, hb]

/-- Check Gershgorin diagonal dominance for all rows sequentially (pure kernel computable!). -/
def checkGershgorinRowsAux (S : ℤ) (lAll : List (List ℤ)) :
    ℕ → List (List ℤ) → List (List ℤ) → Bool
  | _, [], [] => true
  | i, aRow :: aRest, lRow :: lRest =>
    let diag := S * aRow.getD i 0 - dotIntList lRow lRow
    let off := rowOffDiagSumAux S lRow i 0 aRow lAll
    decide (off ≤ diag) && checkGershgorinRowsAux S lAll (i + 1) aRest lRest
  | _, _, _ => false

private lemma checkGershgorinRowsAux_sound (S : ℤ) (lAll : List (List ℤ)) :
    ∀ (aRest lRest : List (List ℤ)) (i0 : ℕ),
      checkGershgorinRowsAux S lAll i0 aRest lRest = true →
      aRest.length = lRest.length ∧
      ∀ k (_hk : k < aRest.length),
        let aRow := aRest.getD k []
        let lRow := lRest.getD k []
        rowOffDiagSumAux S lRow (i0 + k) 0 aRow lAll ≤
          S * aRow.getD (i0 + k) 0 - dotIntList lRow lRow := by
  intro aRest
  induction aRest with
  | nil =>
    intro lRest i0 h
    cases lRest with
    | nil => exact ⟨rfl, fun k hk => absurd hk (Nat.not_lt_zero k)⟩
    | cons _ _ => simp [checkGershgorinRowsAux] at h
  | cons aRow aRest ih =>
    intro lRest i0 h
    cases lRest with
    | nil => simp [checkGershgorinRowsAux] at h
    | cons lRow lRest =>
      simp only [checkGershgorinRowsAux, Bool.and_eq_true, decide_eq_true_eq] at h
      obtain ⟨hcur, htail⟩ := h
      obtain ⟨hlen, hrec⟩ := ih lRest (i0 + 1) htail
      refine ⟨by simp [hlen], fun k hk => ?_⟩
      cases k with
      | zero => simpa [getD_cons_zero] using hcur
      | succ k' =>
        simp only [List.length_cons, Nat.add_lt_add_iff_right] at hk
        have hidx : i0 + (k' + 1) = i0 + 1 + k' := by omega
        simpa [getD_cons_succ, hidx] using hrec k' hk

/-- Check structural dimensions, symmetry, and Gershgorin dominance for `(S, A_rows, L_rows)`. -/
def checkIntCholeskyRows (d : ℕ) (S : ℤ) (aRows lRows : List (List ℤ)) : Bool :=
  decide (0 < S) &&
  decide (aRows.length = d) &&
  decide (lRows.length = d) &&
  aRows.all (fun r => decide (r.length = d)) &&
  lRows.all (fun r => decide (r.length ≤ d)) &&
  ((List.finRange d).all fun i =>
    (List.finRange d).all fun j =>
      decide ((aRows.getD i.val []).getD j.val 0 = (aRows.getD j.val []).getD i.val 0)) &&
  checkGershgorinRowsAux S lRows 0 aRows lRows

/-- **Pure-Kernel Soundness Theorem**:
If `checkIntCholeskyRows d S aRows lRows = true` (proved by `rfl` or `decide` in the pure Lean 4
kernel with ZERO `native_decide`!), then `matOfRows d aRows` is `PosSemidef` over `ℝ`! -/
theorem posSemidef_of_checkIntCholeskyRows {d : ℕ} {S : ℤ} {aRows lRows : List (List ℤ)}
    (hCheck : checkIntCholeskyRows d S aRows lRows = true) :
    ((matOfRows d aRows).map (Int.cast : ℤ → ℝ)).PosSemidef := by
  simp only [checkIntCholeskyRows, Bool.and_eq_true, decide_eq_true_eq, List.all_eq_true] at hCheck
  obtain ⟨⟨⟨⟨⟨⟨hS, haLen⟩, hlLen⟩, haRowsLen⟩, hlRowsLen⟩, hSymmBool⟩, hGersh⟩ := hCheck
  have hSymm : (matOfRows d aRows).IsSymm := by
    ext i j
    simp only [Matrix.transpose_apply, matOfRows]
    exact (hSymmBool j (List.mem_finRange j) i (List.mem_finRange i))
  have hlRowLen : ∀ k : Fin d, (lRows.getD k.val []).length ≤ d := by
    intro k
    have hlt : k.val < lRows.length := hlLen.symm ▸ k.isLt
    have hmem : lRows[k.val]'hlt ∈ lRows := List.getElem_mem hlt
    have hget : lRows.getD k.val [] = lRows[k.val]'hlt := by simp [List.getD, hlt]
    rw [hget]
    exact hlRowsLen _ hmem
  have haRowLen : ∀ k : Fin d, (aRows.getD k.val []).length = d := by
    intro k
    have hlt : k.val < aRows.length := haLen.symm ▸ k.isLt
    have hmem : aRows[k.val]'hlt ∈ aRows := List.getElem_mem hlt
    have hget : aRows.getD k.val [] = aRows[k.val]'hlt := by simp [List.getD, hlt]
    rw [hget]
    exact haRowsLen _ hmem
  obtain ⟨_, hRowsDom⟩ := checkGershgorinRowsAux_sound S lRows aRows lRows 0 hGersh
  refine posSemidef_of_intCholeskyGershgorin S hS (matOfRows d aRows) (matOfRows d lRows) hSymm ?_
  intro i
  have hdom_i := hRowsDom i.val (haLen.symm ▸ i.isLt)
  simp only [Nat.zero_add] at hdom_i
  have hdot_ii : dotIntList (lRows.getD i.val []) (lRows.getD i.val []) =
      ∑ k : Fin d, (matOfRows d lRows) i k * (matOfRows d lRows) i k :=
    dotIntList_eq_fin_sum _ _ (hlRowLen i) (hlRowLen i)
  have hrow_eq :
      rowOffDiagSumAux S (lRows.getD i.val []) i.val 0 (aRows.getD i.val []) lRows =
      ∑ j ∈ Finset.univ.erase i,
        |S * (matOfRows d aRows) i j -
          ∑ k : Fin d, (matOfRows d lRows) i k * (matOfRows d lRows) j k| := by
    rw [rowOffDiagSumAux_eq S (lRows.getD i.val []) i.val (aRows.getD i.val []) lRows 0
      ((haRowLen i).trans hlLen.symm)]
    rw [haRowLen i]
    rw [← Fin.sum_univ_eq_sum_range (fun j =>
      if 0 + j = i.val then 0
      else |S * (aRows.getD i.val []).getD j 0 -
        dotIntList (lRows.getD i.val []) (lRows.getD j [])|) d]
    rw [← Finset.add_sum_erase _ _ (Finset.mem_univ i)]
    simp only [↓reduceIte, zero_add]
    refine Finset.sum_congr rfl fun j hj => ?_
    have hne : j.val ≠ i.val := fun h => Finset.ne_of_mem_erase hj (Fin.ext h)
    simp only [hne, ↓reduceIte]
    rw [dotIntList_eq_fin_sum _ _ (hlRowLen i) (hlRowLen j)]
    rfl
  rw [← hrow_eq, ← hdot_ii]
  exact hdom_i

end MaxwellLean.SpinLiquid
