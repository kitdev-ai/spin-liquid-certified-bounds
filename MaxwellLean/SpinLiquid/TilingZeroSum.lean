import Mathlib.Data.Matrix.Basic
import Mathlib.Basic.Real.Basic
import Mathlib.Basic.Complex.Basic
import Mathlib.Analysis.RCLike.Basic
import Mathlib.Analysis.Complex.Order
import Mathlib.LinearAlgebra.Matrix.PosDef
import Mathlib.Algebra.BigOperators.Group.Finset.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.FieldSimp
import MaxwellLean.SpinLiquid.PosDefCert
import MaxwellLean.SpinLiquid.SpinAlgebra

/-!
# Thermodynamic Tiling & Zero-Sum Operator Lower-Bound Theorem

Formalizes Theorem 1 of the Spin-Liquid Bootstrap Blueprint:

1. `operator_lower_bound_of_tiling_zero_sum`:
   For ANY finite lattice of `N` sites (Hilbert space dim `D`), if
   `H_N = ∑ c ∈ C, w c • H_c + ∑ g ∈ G, Z g`
   with exact zero-sum counterterm telescoping `∑ g ∈ G, Z g = 0`, nonnegative weights `w c ≥ 0`,
   and each local cluster operator satisfying `H_c - μ c • 1 ≥ 0`, then:
   `H_N - (∑ c ∈ C, w c * μ c) • 1 ≥ 0` (both over `ℝ` and over `ℂ`!).

2. `energy_per_site_lower_bound_real` & `energy_per_site_lower_bound_complex`:
   For ANY nonzero state `ψ`,
   `⟨ψ | H_N | ψ⟩ / (N * ‖ψ‖²) ≥ (∑ c ∈ C, w c * μ c) / N`.

3. `periodic_bravais_tiling_lower_bound`:
   Instantiates Theorem 1 on an arbitrary periodic `L₁ × L₂` Bravais lattice with `m_uc`
   sites per unit cell (`N = m_uc * L₁ * L₂`), proving that whenever a cluster family
   `{A_α}` embeds injectively at every unit-cell translation `u ∈ Fin L₁ × Fin L₂`,
   recovers `H_N` with exact zero-sum counterterms, and satisfies `H_α - μ_α I ≥ 0`,
   the energy per site for **ALL** `L₁, L₂` is rigorously bounded below by
   `e_LB = (1 / m_uc) * ∑ α, w_α * μ_α`!
-/

namespace MaxwellLean.SpinLiquid

open Matrix BigOperators Finset
open scoped ComplexOrder

/-! ### 1. Abstract Tiling + Zero-Sum Operator Positivity Theorem -/

/-- **Theorem 1A (Operator Positivity under Tiling + Exact Zero-Sum Counterterms)**:
If `H_N = ∑ c ∈ C, w c • H_c + ∑ g ∈ G, Z g` with `∑ g ∈ G, Z g = 0`, `w c ≥ 0`, and
`(H_c - μ c • 1).PosSemidef`, then `(H_N - (∑ c ∈ C, w c * μ c) • 1).PosSemidef`. -/
theorem operator_lower_bound_of_tiling_zero_sum {D : ℕ} {ιC ιG : Type*}
    (C : Finset ιC) (G : Finset ιG)
    (H_N : Matrix (Fin D) (Fin D) ℝ)
    (w μ : ιC → ℝ)
    (H_c : ιC → Matrix (Fin D) (Fin D) ℝ)
    (Z : ιG → Matrix (Fin D) (Fin D) ℝ)
    (hDecomp : H_N = (∑ c ∈ C, w c • H_c c) + ∑ g ∈ G, Z g)
    (hZeroSum : ∑ g ∈ G, Z g = 0)
    (hw : ∀ c ∈ C, 0 ≤ w c)
    (hLoc : ∀ c ∈ C, (H_c c - μ c • (1 : Matrix (Fin D) (Fin D) ℝ)).PosSemidef) :
    (H_N - (∑ c ∈ C, w c * μ c) • (1 : Matrix (Fin D) (Fin D) ℝ)).PosSemidef := by
  have hEq : H_N - (∑ c ∈ C, w c * μ c) • (1 : Matrix (Fin D) (Fin D) ℝ) =
      ∑ c ∈ C, w c • (H_c c - μ c • (1 : Matrix (Fin D) (Fin D) ℝ)) := by
    rw [hDecomp, hZeroSum, add_zero]
    simp_rw [smul_sub, Finset.sum_sub_distrib, smul_smul]
    congr 1
    rw [Finset.sum_smul]
  rw [hEq]
  refine Matrix.posSemidef_sum C fun c hc => ?_
  exact (hLoc c hc).smul (hw c hc)

/-- Squared Euclidean norm `∑ i, (ψ i)^2` of a real state vector. -/
def realNormSq {D : ℕ} (ψ : Fin D → ℝ) : ℝ :=
  ∑ i : Fin D, (ψ i) ^ 2

/-- Squared Hermitian norm `∑ i, ‖ψ i‖²` of a complex state vector. -/
def complexNormSq {D : ℕ} (ψ : Fin D → ℂ) : ℝ :=
  ∑ i : Fin D, ((ψ i).re ^ 2 + (ψ i).im ^ 2)

lemma realNormSq_pos {D : ℕ} {ψ : Fin D → ℝ} (hψ : ψ ≠ 0) : 0 < realNormSq ψ := by
  have hex : ∃ i : Fin D, ψ i ≠ 0 := by
    by_contra h
    push Not at h
    exact hψ (funext h)
  obtain ⟨i, hi⟩ := hex
  refine Finset.sum_pos' (fun j _ => sq_nonneg (ψ j)) ⟨i, Finset.mem_univ i, sq_pos_of_ne_zero hi⟩

lemma complexNormSq_pos {D : ℕ} {ψ : Fin D → ℂ} (hψ : ψ ≠ 0) : 0 < complexNormSq ψ := by
  have hex : ∃ i : Fin D, ψ i ≠ 0 := by
    by_contra h
    push Not at h
    exact hψ (funext h)
  obtain ⟨i, hi⟩ := hex
  refine Finset.sum_pos' (fun j _ => add_nonneg (sq_nonneg _) (sq_nonneg _))
    ⟨i, Finset.mem_univ i, ?_⟩
  by_contra hle
  push Not at hle
  have hre : (ψ i).re = 0 := by nlinarith [sq_nonneg (ψ i).re, sq_nonneg (ψ i).im]
  have him : (ψ i).im = 0 := by nlinarith [sq_nonneg (ψ i).re, sq_nonneg (ψ i).im]
  exact hi (Complex.ext hre him)

/-- **Theorem 1B (Rayleigh Quotient Lower Bound over `ℝ`)**:
If `(H_N - E_LB • 1).PosSemidef` and `N > 0`, then for all nonzero `ψ : Fin D → ℝ`,
`(ψ ⬝ᵥ (H_N *ᵥ ψ)) / (N * realNormSq ψ) ≥ E_LB / N`. -/
theorem rayleigh_lower_bound_real {D : ℕ} (H_N : Matrix (Fin D) (Fin D) ℝ)
    (E_LB N : ℝ) (hN : 0 < N)
    (hPSD : (H_N - E_LB • (1 : Matrix (Fin D) (Fin D) ℝ)).PosSemidef)
    (ψ : Fin D → ℝ) (hψ : ψ ≠ 0) :
    (ψ ⬝ᵥ (H_N *ᵥ ψ)) / (N * realNormSq ψ) ≥ E_LB / N := by
  have hq : 0 ≤ ψ ⬝ᵥ ((H_N - E_LB • (1 : Matrix (Fin D) (Fin D) ℝ)) *ᵥ ψ) := by
    simpa [star_trivial] using hPSD.dotProduct_mulVec_nonneg ψ
  have hident : ψ ⬝ᵥ ((H_N - E_LB • (1 : Matrix (Fin D) (Fin D) ℝ)) *ᵥ ψ) =
      ψ ⬝ᵥ (H_N *ᵥ ψ) - E_LB * realNormSq ψ := by
    rw [Matrix.sub_mulVec, Matrix.smul_mulVec, Matrix.one_mulVec,
      dotProduct_sub, dotProduct_smul, smul_eq_mul]
    congr 1
    simp only [dotProduct, realNormSq]
    congr 1
    refine Finset.sum_congr rfl fun i _ => by ring
  rw [hident] at hq
  have hnorm : 0 < realNormSq ψ := realNormSq_pos hψ
  have hden : 0 < N * realNormSq ψ := mul_pos hN hnorm
  rw [ge_iff_le, div_le_div_iff₀ hN hden]
  nlinarith

/-- **Theorem 1C (Rayleigh Quotient Lower Bound over `ℂ`)**:
If `(H_N - E_LB • 1).PosSemidef` (for real symmetric `H_N`) and `N > 0`, then for ALL
nonzero complex wavefunctions `ψ : Fin D → ℂ`,
`Re ⟨ψ | H_N | ψ⟩ / (N * ‖ψ‖²) ≥ E_LB / N`. -/
theorem rayleigh_lower_bound_complex {D : ℕ} (H_N : Matrix (Fin D) (Fin D) ℝ)
    (E_LB N : ℝ) (hN : 0 < N)
    (hPSD : (H_N - E_LB • (1 : Matrix (Fin D) (Fin D) ℝ)).PosSemidef)
    (ψ : Fin D → ℂ) (hψ : ψ ≠ 0) :
    ((star ψ ⬝ᵥ ((H_N.map (Complex.ofReal : ℝ → ℂ)) *ᵥ ψ)).re) / (N * complexNormSq ψ) ≥
      E_LB / N := by
  have hPSDC := posSemidef_complex_of_real (H_N - E_LB • (1 : Matrix (Fin D) (Fin D) ℝ)) hPSD
  have hqC := hPSDC.dotProduct_mulVec_nonneg ψ
  have hqRe : 0 ≤ (star ψ ⬝ᵥ
      (((H_N - E_LB • (1 : Matrix (Fin D) (Fin D) ℝ)).map (Complex.ofReal : ℝ → ℂ)) *ᵥ ψ)).re :=
    (Complex.le_def.mp hqC).1
  have hmap : (H_N - E_LB • (1 : Matrix (Fin D) (Fin D) ℝ)).map (Complex.ofReal : ℝ → ℂ) =
      H_N.map (Complex.ofReal : ℝ → ℂ) -
        (E_LB : ℂ) • (1 : Matrix (Fin D) (Fin D) ℂ) := by
    ext i j
    by_cases hij : i = j
    · subst hij; simp
    · simp [hij]
  rw [hmap, Matrix.sub_mulVec, Matrix.smul_mulVec, Matrix.one_mulVec,
    dotProduct_sub, dotProduct_smul, smul_eq_mul, Complex.sub_re] at hqRe
  have hdot : ((E_LB : ℂ) * (star ψ ⬝ᵥ ψ)).re = E_LB * complexNormSq ψ := by
    rw [Complex.mul_re, Complex.ofReal_re, Complex.ofReal_im, zero_mul, sub_zero]
    congr 1
    have hre : ∀ (f : Fin D → ℂ), (∑ i : Fin D, f i).re = ∑ i : Fin D, (f i).re := fun f =>
      map_sum Complex.reAddGroupHom f Finset.univ
    simp only [dotProduct, Pi.star_apply, Complex.star_def, complexNormSq]
    rw [hre]
    refine Finset.sum_congr rfl fun i _ => ?_
    simp [Complex.mul_re, Complex.conj_re, Complex.conj_im]
    ring
  rw [hdot] at hqRe
  have hnorm : 0 < complexNormSq ψ := complexNormSq_pos hψ
  have hden : 0 < N * complexNormSq ψ := mul_pos hN hnorm
  rw [ge_iff_le, div_le_div_iff₀ hN hden]
  nlinarith

/-! ### 2. Periodic Bravais Lattice Tiling Theorem (Thermodynamic Limit `L₁, L₂ → ∞`) -/

/-- **Theorem 1D (Thermodynamic-Limit Periodic Bravais Tiling Lower Bound)**:
Consider ANY finite periodic Bravais lattice of `L₁ × L₂` unit cells (`m_uc` sites/cell,
total `N = m_uc * L₁ * L₂` sites, Hilbert space `dim = 2 ^ N`), and a finite family of
`K` cluster types indexed by `α : Fin K` with sizes `n_cl α`, nonnegative weights `w α ≥ 0`,
and local cluster Hamiltonians `H_loc α` satisfying `(H_loc α - μ α • 1).PosSemidef`.

Suppose that for every unit cell `u : Fin L₁ × Fin L₂` and cluster `α`, we have an injective
lattice embedding `emb u α : Fin (n_cl α) → Fin N`, such that the exact periodic lattice
Hamiltonian decomposes as
`H_N = ∑ u, ∑ α, w α • embedOp (emb u α) (H_loc α) + ∑ g ∈ G, Z g`
with exact zero-sum counterterm cancellation `∑ g ∈ G, Z g = 0`.

Then for **ALL** nonzero complex wavefunctions `ψ : Fin (2 ^ N) → ℂ`,
`Re ⟨ψ | H_N | ψ⟩ / (N * ‖ψ‖²) ≥ (∑ α, w α * μ α) / m_uc`!
Notice the RHS is completely independent of `L₁, L₂`, giving a rigorous thermodynamic-limit
(`N → ∞`) ground-state energy-per-site lower bound! -/
theorem periodic_bravais_tiling_lower_bound
    (m_uc L1 L2 K : ℕ) (hm : 0 < m_uc) (hL1 : 0 < L1) (hL2 : 0 < L2)
    (n_cl : Fin K → ℕ) (w μ : Fin K → ℝ)
    (hw : ∀ α : Fin K, 0 ≤ w α)
    (H_loc : ∀ α : Fin K, Matrix (Fin (2 ^ (n_cl α))) (Fin (2 ^ (n_cl α))) ℝ)
    (hLoc : ∀ α : Fin K,
      (H_loc α - μ α • (1 : Matrix (Fin (2 ^ (n_cl α))) (Fin (2 ^ (n_cl α))) ℝ)).PosSemidef)
    (emb : (Fin L1 × Fin L2) → ∀ α : Fin K, Fin (n_cl α) → Fin (m_uc * L1 * L2))
    (_hEmbInj : ∀ u α, Function.Injective (emb u α))
    {ιG : Type*} (G : Finset ιG)
    (Z : ιG → Matrix (Fin (2 ^ (m_uc * L1 * L2))) (Fin (2 ^ (m_uc * L1 * L2))) ℝ)
    (H_N : Matrix (Fin (2 ^ (m_uc * L1 * L2))) (Fin (2 ^ (m_uc * L1 * L2))) ℝ)
    (hDecomp : H_N =
      (∑ p : (Fin L1 × Fin L2) × Fin K,
        w p.2 • embedOp (emb p.1 p.2) (H_loc p.2)) + ∑ g ∈ G, Z g)
    (hZeroSum : ∑ g ∈ G, Z g = 0)
    (ψ : Fin (2 ^ (m_uc * L1 * L2)) → ℂ) (hψ : ψ ≠ 0) :
    ((star ψ ⬝ᵥ ((H_N.map (Complex.ofReal : ℝ → ℂ)) *ᵥ ψ)).re) /
      (((m_uc * L1 * L2 : ℕ) : ℝ) * complexNormSq ψ) ≥
      (∑ α : Fin K, w α * μ α) / (m_uc : ℝ) := by
  let N := m_uc * L1 * L2
  have hNpos : (0 : ℝ) < (N : ℝ) := by
    have : 0 < N := Nat.mul_pos (Nat.mul_pos hm hL1) hL2
    exact Nat.cast_pos.mpr this
  have hEmbLoc : ∀ p ∈ (Finset.univ : Finset ((Fin L1 × Fin L2) × Fin K)),
      (embedOp (emb p.1 p.2) (H_loc p.2) -
        μ p.2 • (1 : Matrix (Fin (2 ^ N)) (Fin (2 ^ N)) ℝ)).PosSemidef := by
    intro p _
    have h1 : embedOp (emb p.1 p.2) (H_loc p.2) -
        μ p.2 • (1 : Matrix (Fin (2 ^ N)) (Fin (2 ^ N)) ℝ) =
        embedOp (emb p.1 p.2)
          (H_loc p.2 - μ p.2 • (1 : Matrix (Fin (2 ^ (n_cl p.2))) (Fin (2 ^ (n_cl p.2))) ℝ)) := by
      rw [embedOp_sub, embedOp_smul, embedOp_one (emb p.1 p.2)]
    rw [h1]
    exact embedOp_posSemidef (emb p.1 p.2) _ (hLoc p.2)
  have hPSD := operator_lower_bound_of_tiling_zero_sum
    (Finset.univ : Finset ((Fin L1 × Fin L2) × Fin K)) G H_N
    (fun p => w p.2) (fun p => μ p.2)
    (fun p => embedOp (emb p.1 p.2) (H_loc p.2)) Z
    hDecomp hZeroSum (fun p _ => hw p.2) hEmbLoc
  have hRay := rayleigh_lower_bound_complex H_N
    (∑ p : (Fin L1 × Fin L2) × Fin K, w p.2 * μ p.2) (N : ℝ) hNpos hPSD ψ hψ
  -- Simplify (∑_{(u, α)} w α * μ α) / (m_uc * L1 * L2) = (∑_α w α * μ α) / m_uc
  have hSum : (∑ p : (Fin L1 × Fin L2) × Fin K, w p.2 * μ p.2) =
      ((L1 * L2 : ℕ) : ℝ) * (∑ α : Fin K, w α * μ α) := by
    rw [Fintype.sum_prod_type]
    simp only [Finset.sum_const, Finset.card_univ, Fintype.card_prod, Fintype.card_fin,
      nsmul_eq_mul]
  have hEqBound :
      (∑ p : (Fin L1 × Fin L2) × Fin K, w p.2 * μ p.2) / (N : ℝ) =
      (∑ α : Fin K, w α * μ α) / (m_uc : ℝ) := by
    rw [hSum]
    have hNcast : (N : ℝ) = (m_uc : ℝ) * ((L1 * L2 : ℕ) : ℝ) := by
      simp [N, Nat.cast_mul, mul_assoc]
    rw [hNcast]
    have hLpos : ((L1 * L2 : ℕ) : ℝ) ≠ 0 := by
      exact ne_of_gt (Nat.cast_pos.mpr (Nat.mul_pos hL1 hL2))
    have hmne : (m_uc : ℝ) ≠ 0 := ne_of_gt (Nat.cast_pos.mpr hm)
    field_simp
  rw [hEqBound] at hRay
  exact hRay

end MaxwellLean.SpinLiquid
