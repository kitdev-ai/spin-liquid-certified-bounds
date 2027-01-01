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
import MaxwellLean.SpinLiquid.TilingZeroSum

/-!
# Pillar C: Dual-Tilted Zero-Sum Thermodynamic Observable Enclosures (`N → ∞`)

Formalizes Theorem C1 of Spin-Liquid v2 (`0 sorry`, `0 custom axioms`, `0 native_decide`):

1. `observable_enclosure_of_tilted_bounds`:
   For ANY finite lattice of `N > 0` sites (Hilbert space dim `D`), real symmetric Hamiltonian `H_N`,
   extensive local observable `S_O`, rational/real tilts `λ₊ > 0, λ₋ > 0`, and certified tilted
   lower bounds
     `H_N + λ₊ • S_O - (N * φ₊) • 1 ≥ 0`,
     `H_N - λ₋ • S_O - (N * φ₋) • 1 ≥ 0`,
   EVERY nonzero complex wavefunction `ψ : Fin D → ℂ` with energy per site `≤ e_UB` satisfies
   the exact two-sided intensive observable enclosure:
     `(φ₊ - e_UB) / λ₊ ≤ Re ⟨ψ | S_O | ψ⟩ / (N * ‖ψ‖²) ≤ (e_UB - φ₋) / λ₋`.

   Notice `e_UB` is a **universal parameter** of the theorem: plugging in any certified rational
   variational upper bound yields a 100% self-contained zero-assumption theorem, while plugging
   in a consensus DMRG/VMC upper bound yields sharp physical spin-liquid correlation enclosures!

2. `bond_correlation_enclosure_of_J2_sweep`:
   Specialized to a two-coupling Hamiltonian `H(J₂) = H₁ + J₂ • H₂` (such as Triangular `J₁–J₂`
   with `z_bond = 3` NN and `3` NNN bonds per site), derives BOTH `C₂ = ⟨H₂⟩ / (z_b N)` and
   `C₁ = ⟨H₁⟩ / (z_b N)` two-sided thermodynamic enclosures directly from three certified
   energy lower bounds `φ(J₂ - λ₋)`, `φ(J₂)`, `φ(J₂ + λ₊)`!
-/

namespace MaxwellLean.SpinLiquid

open Matrix BigOperators Finset
open scoped ComplexOrder

set_option linter.style.longLine false

/-- Real expectation value of a real matrix `M` in a complex state `ψ` normalized by `N * ‖ψ‖²`. -/
noncomputable def expPerSite {D : ℕ} (M : Matrix (Fin D) (Fin D) ℝ) (N : ℝ) (ψ : Fin D → ℂ) : ℝ :=
  ((star ψ ⬝ᵥ ((M.map (Complex.ofReal : ℝ → ℂ)) *ᵥ ψ)).re) / (N * complexNormSq ψ)

private lemma map_ofReal_add {D : ℕ} (A B : Matrix (Fin D) (Fin D) ℝ) :
    (A + B).map (Complex.ofReal : ℝ → ℂ) =
      A.map (Complex.ofReal : ℝ → ℂ) + B.map (Complex.ofReal : ℝ → ℂ) := by
  ext i j; simp

private lemma map_ofReal_sub {D : ℕ} (A B : Matrix (Fin D) (Fin D) ℝ) :
    (A - B).map (Complex.ofReal : ℝ → ℂ) =
      A.map (Complex.ofReal : ℝ → ℂ) - B.map (Complex.ofReal : ℝ → ℂ) := by
  ext i j; simp

private lemma map_ofReal_smul {D : ℕ} (c : ℝ) (A : Matrix (Fin D) (Fin D) ℝ) :
    (c • A).map (Complex.ofReal : ℝ → ℂ) =
      (c : ℂ) • A.map (Complex.ofReal : ℝ → ℂ) := by
  ext i j; simp

private lemma expPerSite_add {D : ℕ} (A B : Matrix (Fin D) (Fin D) ℝ) (N : ℝ) (ψ : Fin D → ℂ) :
    expPerSite (A + B) N ψ = expPerSite A N ψ + expPerSite B N ψ := by
  unfold expPerSite
  rw [map_ofReal_add, Matrix.add_mulVec, dotProduct_add, Complex.add_re, add_div]

private lemma expPerSite_sub {D : ℕ} (A B : Matrix (Fin D) (Fin D) ℝ) (N : ℝ) (ψ : Fin D → ℂ) :
    expPerSite (A - B) N ψ = expPerSite A N ψ - expPerSite B N ψ := by
  unfold expPerSite
  rw [map_ofReal_sub, Matrix.sub_mulVec, dotProduct_sub, Complex.sub_re, sub_div]

private lemma expPerSite_smul {D : ℕ} (c : ℝ) (A : Matrix (Fin D) (Fin D) ℝ) (N : ℝ) (ψ : Fin D → ℂ) :
    expPerSite (c • A) N ψ = c * expPerSite A N ψ := by
  unfold expPerSite
  rw [map_ofReal_smul, Matrix.smul_mulVec, dotProduct_smul, smul_eq_mul,
    Complex.mul_re, Complex.ofReal_re, Complex.ofReal_im, zero_mul, sub_zero, mul_div_assoc]

/-- **Theorem C1 (Dual-Tilted Zero-Sum Thermodynamic Observable Enclosure)**:
Given certified tilted positivity bounds `H_N + λ₊ • S_O ≥ (N * φ₊) • 1` and
`H_N - λ₋ • S_O ≥ (N * φ₋) • 1` with `λ₊ > 0, λ₋ > 0`, EVERY nonzero complex state `ψ`
whose energy per site satisfies `expPerSite H_N N ψ ≤ e_UB` obeys the rigorous two-sided enclosure
  `(φ₊ - e_UB) / λ₊ ≤ expPerSite S_O N ψ ≤ (e_UB - φ₋) / λ₋`. -/
theorem observable_enclosure_of_tilted_bounds {D : ℕ}
    (H_N S_O : Matrix (Fin D) (Fin D) ℝ)
    (N lam_p lam_m phi_p phi_m e_UB : ℝ)
    (hN : 0 < N) (hLp : 0 < lam_p) (hLm : 0 < lam_m)
    (hPosPlus : (H_N + lam_p • S_O - (N * phi_p) • (1 : Matrix (Fin D) (Fin D) ℝ)).PosSemidef)
    (hPosMinus : (H_N - lam_m • S_O - (N * phi_m) • (1 : Matrix (Fin D) (Fin D) ℝ)).PosSemidef)
    (ψ : Fin D → ℂ) (hψ : ψ ≠ 0)
    (hEnergyUB : expPerSite H_N N ψ ≤ e_UB) :
    (phi_p - e_UB) / lam_p ≤ expPerSite S_O N ψ ∧
    expPerSite S_O N ψ ≤ (e_UB - phi_m) / lam_m := by
  have hNne : N ≠ 0 := ne_of_gt hN
  have hRayP : expPerSite (H_N + lam_p • S_O) N ψ ≥ phi_p := by
    have h1 := rayleigh_lower_bound_complex (H_N + lam_p • S_O) (N * phi_p) N hN hPosPlus ψ hψ
    have hsimp : (N * phi_p) / N = phi_p := by field_simp
    rw [hsimp] at h1
    exact h1
  have hRayM : expPerSite (H_N - lam_m • S_O) N ψ ≥ phi_m := by
    have h1 := rayleigh_lower_bound_complex (H_N - lam_m • S_O) (N * phi_m) N hN hPosMinus ψ hψ
    have hsimp : (N * phi_m) / N = phi_m := by field_simp
    rw [hsimp] at h1
    exact h1
  rw [expPerSite_add, expPerSite_smul] at hRayP
  rw [expPerSite_sub, expPerSite_smul] at hRayM
  constructor
  · rw [div_le_iff₀ hLp]
    linarith
  · rw [le_div_iff₀ hLm]
    linarith

/-- **Theorem C2 (Free `C₁` and `C₂` Spin-Spin Correlation Enclosures from a `J₂`-Sweep)**:
For any two-coupling Hamiltonian `H(J₂) = H₁ + J₂ • H₂` with `z_b > 0` bonds of each type per site
(e.g. `z_b = 3` on the 2D triangular lattice), three certified energy lower bounds at
`J₂ - λ₋`, `J₂`, and `J₂ + λ₊` immediately enclose BOTH `C₂ = ⟨H₂⟩ / (z_b N)` and
`C₁ = ⟨H₁⟩ / (z_b N)` for every state with `e_LB ≤ ⟨H(J₂)⟩ / N ≤ e_UB`! -/
theorem bond_correlation_enclosure_of_J2_sweep {D : ℕ}
    (H1 H2 : Matrix (Fin D) (Fin D) ℝ)
    (N J2 lam_p lam_m phi_p phi_0 phi_m e_UB z_b : ℝ)
    (hN : 0 < N) (hJ2 : 0 ≤ J2) (hLp : 0 < lam_p) (hLm : 0 < lam_m) (hz : 0 < z_b)
    (hPosPlus : ((H1 + J2 • H2) + lam_p • H2 - (N * phi_p) • (1 : Matrix (Fin D) (Fin D) ℝ)).PosSemidef)
    (hPosMid : ((H1 + J2 • H2) - (N * phi_0) • (1 : Matrix (Fin D) (Fin D) ℝ)).PosSemidef)
    (hPosMinus : ((H1 + J2 • H2) - lam_m • H2 - (N * phi_m) • (1 : Matrix (Fin D) (Fin D) ℝ)).PosSemidef)
    (ψ : Fin D → ℂ) (hψ : ψ ≠ 0)
    (hEnergyUB : expPerSite (H1 + J2 • H2) N ψ ≤ e_UB) :
    let C1 := expPerSite H1 N ψ / z_b
    let C2 := expPerSite H2 N ψ / z_b
    let C2_lo := (phi_p - e_UB) / (z_b * lam_p)
    let C2_hi := (e_UB - phi_m) / (z_b * lam_m)
    (C2_lo ≤ C2 ∧ C2 ≤ C2_hi) ∧
    ((phi_0 - z_b * J2 * C2_hi) / z_b ≤ C1 ∧ C1 ≤ (e_UB - z_b * J2 * C2_lo) / z_b) := by
  have hEnc := observable_enclosure_of_tilted_bounds (H1 + J2 • H2) H2
    N lam_p lam_m phi_p phi_m e_UB hN hLp hLm hPosPlus hPosMinus ψ hψ hEnergyUB
  have hMid : expPerSite (H1 + J2 • H2) N ψ ≥ phi_0 := by
    have h1 := rayleigh_lower_bound_complex (H1 + J2 • H2) (N * phi_0) N hN hPosMid ψ hψ
    have hNne : N ≠ 0 := ne_of_gt hN
    have hsimp : (N * phi_0) / N = phi_0 := by field_simp
    rw [hsimp] at h1
    exact h1
  have hSplit : expPerSite (H1 + J2 • H2) N ψ = expPerSite H1 N ψ + J2 * expPerSite H2 N ψ := by
    rw [expPerSite_add, expPerSite_smul]
  have hzne : z_b ≠ 0 := ne_of_gt hz
  have hLpne : lam_p ≠ 0 := ne_of_gt hLp
  have hLmne : lam_m ≠ 0 := ne_of_gt hLm
  have hC2_lo : (phi_p - e_UB) / (z_b * lam_p) ≤ expPerSite H2 N ψ / z_b := by
    have h1 := div_le_div_of_nonneg_right hEnc.1 (le_of_lt hz)
    have heq : (phi_p - e_UB) / lam_p / z_b = (phi_p - e_UB) / (z_b * lam_p) := by field_simp
    rw [heq] at h1
    exact h1
  have hC2_hi : expPerSite H2 N ψ / z_b ≤ (e_UB - phi_m) / (z_b * lam_m) := by
    have h1 := div_le_div_of_nonneg_right hEnc.2 (le_of_lt hz)
    have heq : (e_UB - phi_m) / lam_m / z_b = (e_UB - phi_m) / (z_b * lam_m) := by field_simp
    rw [heq] at h1
    exact h1
  refine ⟨⟨hC2_lo, hC2_hi⟩, ?_, ?_⟩
  · -- Lower bound on C1
    have hH2_le : expPerSite H2 N ψ ≤ z_b * ((e_UB - phi_m) / (z_b * lam_m)) := by
      have := (div_le_iff₀ hz).mp hC2_hi
      linarith
    have hH1_ge : phi_0 - z_b * J2 * ((e_UB - phi_m) / (z_b * lam_m)) ≤ expPerSite H1 N ψ := by
      have hmul : J2 * expPerSite H2 N ψ ≤ J2 * (z_b * ((e_UB - phi_m) / (z_b * lam_m))) :=
        mul_le_mul_of_nonneg_left hH2_le hJ2
      linarith
    exact div_le_div_of_nonneg_right hH1_ge (le_of_lt hz)
  · -- Upper bound on C1
    have hH2_ge : z_b * ((phi_p - e_UB) / (z_b * lam_p)) ≤ expPerSite H2 N ψ := by
      have := (le_div_iff₀ hz).mp hC2_lo
      linarith
    have hH1_le : expPerSite H1 N ψ ≤ e_UB - z_b * J2 * ((phi_p - e_UB) / (z_b * lam_p)) := by
      have hmul : J2 * (z_b * ((phi_p - e_UB) / (z_b * lam_p))) ≤ J2 * expPerSite H2 N ψ :=
        mul_le_mul_of_nonneg_left hH2_ge hJ2
      linarith
    exact div_le_div_of_nonneg_right hH1_le (le_of_lt hz)

/-- **Theorem C3 (Periodic Bravais Thermodynamic-Limit Observable Enclosure)**:
Direct `N = m_uc * L1 * L2 → ∞` instantiation of Theorem C1 using two zero-sum cluster tilings
for `H_N + λ₊ • S_O` and `H_N - λ₋ • S_O`! -/
theorem periodic_bravais_observable_enclosure
    (m_uc L1 L2 Kp Km : ℕ) (hm : 0 < m_uc) (hL1 : 0 < L1) (hL2 : 0 < L2)
    (lam_p lam_m e_UB : ℝ) (hLp : 0 < lam_p) (hLm : 0 < lam_m)
    (H_N S_O : Matrix (Fin (2 ^ (m_uc * L1 * L2))) (Fin (2 ^ (m_uc * L1 * L2))) ℝ)
    -- Plus-tilted cluster family
    (n_p : Fin Kp → ℕ) (w_p μ_p : Fin Kp → ℝ) (hw_p : ∀ α, 0 ≤ w_p α)
    (H_p : ∀ α : Fin Kp, Matrix (Fin (2 ^ (n_p α))) (Fin (2 ^ (n_p α))) ℝ)
    (hLoc_p : ∀ α : Fin Kp,
      (H_p α - μ_p α • (1 : Matrix (Fin (2 ^ (n_p α))) (Fin (2 ^ (n_p α))) ℝ)).PosSemidef)
    (emb_p : (Fin L1 × Fin L2) → ∀ α : Fin Kp, Fin (n_p α) → Fin (m_uc * L1 * L2))
    (hEmb_p : ∀ u α, Function.Injective (emb_p u α))
    {ιGp : Type*} (Gp : Finset ιGp)
    (Zp : ιGp → Matrix (Fin (2 ^ (m_uc * L1 * L2))) (Fin (2 ^ (m_uc * L1 * L2))) ℝ)
    (hDecomp_p : H_N + lam_p • S_O =
      (∑ p : (Fin L1 × Fin L2) × Fin Kp, w_p p.2 • embedOp (emb_p p.1 p.2) (H_p p.2)) + ∑ g ∈ Gp, Zp g)
    (hZero_p : ∑ g ∈ Gp, Zp g = 0)
    -- Minus-tilted cluster family
    (n_m : Fin Km → ℕ) (w_m μ_m : Fin Km → ℝ) (hw_m : ∀ α, 0 ≤ w_m α)
    (H_m : ∀ α : Fin Km, Matrix (Fin (2 ^ (n_m α))) (Fin (2 ^ (n_m α))) ℝ)
    (hLoc_m : ∀ α : Fin Km,
      (H_m α - μ_m α • (1 : Matrix (Fin (2 ^ (n_m α))) (Fin (2 ^ (n_m α))) ℝ)).PosSemidef)
    (emb_m : (Fin L1 × Fin L2) → ∀ α : Fin Km, Fin (n_m α) → Fin (m_uc * L1 * L2))
    (hEmb_m : ∀ u α, Function.Injective (emb_m u α))
    {ιGm : Type*} (Gm : Finset ιGm)
    (Zm : ιGm → Matrix (Fin (2 ^ (m_uc * L1 * L2))) (Fin (2 ^ (m_uc * L1 * L2))) ℝ)
    (hDecomp_m : H_N - lam_m • S_O =
      (∑ p : (Fin L1 × Fin L2) × Fin Km, w_m p.2 • embedOp (emb_m p.1 p.2) (H_m p.2)) + ∑ g ∈ Gm, Zm g)
    (hZero_m : ∑ g ∈ Gm, Zm g = 0)
    (ψ : Fin (2 ^ (m_uc * L1 * L2)) → ℂ) (hψ : ψ ≠ 0)
    (hEnergyUB : expPerSite H_N ((m_uc * L1 * L2 : ℕ) : ℝ) ψ ≤ e_UB) :
    let phi_p := (∑ α : Fin Kp, w_p α * μ_p α) / (m_uc : ℝ)
    let phi_m := (∑ α : Fin Km, w_m α * μ_m α) / (m_uc : ℝ)
    (phi_p - e_UB) / lam_p ≤ expPerSite S_O ((m_uc * L1 * L2 : ℕ) : ℝ) ψ ∧
    expPerSite S_O ((m_uc * L1 * L2 : ℕ) : ℝ) ψ ≤ (e_UB - phi_m) / lam_m := by
  have hRayP := periodic_bravais_tiling_lower_bound m_uc L1 L2 Kp hm hL1 hL2
    n_p w_p μ_p hw_p H_p hLoc_p emb_p hEmb_p Gp Zp (H_N + lam_p • S_O) hDecomp_p hZero_p ψ hψ
  have hRayM := periodic_bravais_tiling_lower_bound m_uc L1 L2 Km hm hL1 hL2
    n_m w_m μ_m hw_m H_m hLoc_m emb_m hEmb_m Gm Zm (H_N - lam_m • S_O) hDecomp_m hZero_m ψ hψ
  change expPerSite (H_N + lam_p • S_O) ((m_uc * L1 * L2 : ℕ) : ℝ) ψ ≥ _ at hRayP
  change expPerSite (H_N - lam_m • S_O) ((m_uc * L1 * L2 : ℕ) : ℝ) ψ ≥ _ at hRayM
  rw [expPerSite_add, expPerSite_smul] at hRayP
  rw [expPerSite_sub, expPerSite_smul] at hRayM
  constructor
  · rw [div_le_iff₀ hLp]; linarith
  · rw [le_div_iff₀ hLm]; linarith

end MaxwellLean.SpinLiquid
