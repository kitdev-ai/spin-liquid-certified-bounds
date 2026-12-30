import Mathlib.Data.Matrix.Basic
import Mathlib.Basic.Real.Basic
import Mathlib.Basic.Complex.Basic
import Mathlib.Analysis.RCLike.Basic
import Mathlib.Analysis.Complex.Order
import Mathlib.LinearAlgebra.Matrix.PosDef
import Mathlib.Algebra.BigOperators.Group.Finset.Basic
import Mathlib.Data.Fintype.BigOperators
import Mathlib.Data.Nat.Bitwise
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import MaxwellLean.SpinLiquid.PosDefCert

/-!
# Spin-1/2 Quantum Spin Algebra & Local Operator Embedding

Formalizes the exact textbook condensed-matter spin-1/2 convention on `n` sites
(Hilbert space dimension `2 ^ n`):

* `S_i = (1/2) σ_i`, `S_i · S_j = (1/2) P_ij - (1/4) I`, where `P_ij` is the two-qubit
  SWAP operator on computational basis bitstrings `Fin (2 ^ n)`.
* `swapMat n i j`: exact SWAP matrix on `Fin (2 ^ n)`.
* `heisenbergBond n i j`: exact `S_i · S_j = (1/2) P_ij - (1/4) I` matrix.
* `embedOp`: exact lifting of a local `m`-site operator `H_loc` into an `N`-site lattice
  via any injective site embedding `ι : Fin m → Fin N`.
* `embedOp_posSemidef`: **Key Positivity Lifting Theorem** — if `H_loc` is `PosSemidef`
  on `(ℂ²)⊗m` and `ι : Fin m → Fin N` is injective, then `embedOp ι H_loc` is `PosSemidef`
  on `(ℂ²)⊗N`.
* `quadForm_nonneg_of_rumerBlock` & `posSemidef_of_congruence`: Rumer/symmetry-block PSD
  lifting theorems.
-/

namespace MaxwellLean.SpinLiquid

open Matrix BigOperators Finset
open scoped ComplexOrder

/-! ### 1. Computational Basis Bit Operations on `Fin (2 ^ n)` -/

/-- Extract spin bit `i` (`Bool`) of computational basis state `s : Fin (2 ^ n)`. -/
def spinBit {n : ℕ} (s : Fin (2 ^ n)) (i : Fin n) : Bool :=
  Nat.testBit s.val i.val

/-- Swap bits `i` and `j` of a natural number `x`. -/
def swapBitsNat (x i j : ℕ) : ℕ :=
  if Nat.testBit x i == Nat.testBit x j then x
  else x ^^^ ((2 ^ i) ^^^ (2 ^ j))

lemma swapBitsNat_lt {n : ℕ} (s : Fin (2 ^ n)) (i j : Fin n) :
    swapBitsNat s.val i.val j.val < 2 ^ n := by
  unfold swapBitsNat
  by_cases h : (Nat.testBit s.val i.val == Nat.testBit s.val j.val) = true
  · simp [h, s.isLt]
  · simp only [h, Bool.false_eq_true, ↓reduceIte]
    have hi : 2 ^ i.val < 2 ^ n := Nat.pow_lt_pow_right (by omega) i.isLt
    have hj : 2 ^ j.val < 2 ^ n := Nat.pow_lt_pow_right (by omega) j.isLt
    have hij : (2 ^ i.val) ^^^ (2 ^ j.val) < 2 ^ n := Nat.xor_lt_two_pow hi hj
    exact Nat.xor_lt_two_pow s.isLt hij

/-- Swap spins at sites `i` and `j` on `Fin (2 ^ n)`. -/
def swapSpin {n : ℕ} (i j : Fin n) (s : Fin (2 ^ n)) : Fin (2 ^ n) :=
  ⟨swapBitsNat s.val i.val j.val, swapBitsNat_lt s i j⟩

lemma swapBitsNat_involutive (x i j : ℕ) :
    swapBitsNat (swapBitsNat x i j) i j = x := by
  unfold swapBitsNat
  by_cases h : (Nat.testBit x i == Nat.testBit x j) = true
  · simp [h]
  · simp only [h, Bool.false_eq_true, ↓reduceIte]
    have hne : Nat.testBit x i ≠ Nat.testBit x j := by
      intro heq; apply h; simp [heq]
    have hij : i ≠ j := by
      intro heq; subst heq; exact hne rfl
    have hti : Nat.testBit (x ^^^ ((2 ^ i) ^^^ (2 ^ j))) i = !(Nat.testBit x i) := by
      rw [Nat.testBit_xor, Nat.testBit_xor, Nat.testBit_two_pow_self,
        Nat.testBit_two_pow_of_ne hij.symm]
      cases Nat.testBit x i <;> rfl
    have htj : Nat.testBit (x ^^^ ((2 ^ i) ^^^ (2 ^ j))) j = !(Nat.testBit x j) := by
      rw [Nat.testBit_xor, Nat.testBit_xor, Nat.testBit_two_pow_of_ne hij,
        Nat.testBit_two_pow_self]
      cases Nat.testBit x j <;> rfl
    have hne' :
        (Nat.testBit (x ^^^ ((2 ^ i) ^^^ (2 ^ j))) i ==
          Nat.testBit (x ^^^ ((2 ^ i) ^^^ (2 ^ j))) j) = false := by
      rw [hti, htj]
      cases hi : Nat.testBit x i <;> cases hj : Nat.testBit x j
      · exact absurd (hi.trans hj.symm) hne
      · rfl
      · rfl
      · exact absurd (hi.trans hj.symm) hne
    simp only [hne', Bool.false_eq_true, ↓reduceIte]
    rw [Nat.xor_assoc, Nat.xor_self, Nat.xor_zero]

lemma swapSpin_involutive {n : ℕ} (i j : Fin n) (s : Fin (2 ^ n)) :
    swapSpin i j (swapSpin i j s) = s := by
  ext
  exact swapBitsNat_involutive s.val i.val j.val

/-! ### 2. Exact SWAP and Heisenberg `S_i · S_j` Operators -/

/-- Exact two-spin SWAP operator `P_{ij}` on `n` spin-1/2 sites (`dim = 2 ^ n`). -/
def swapMat (n : ℕ) (i j : Fin n) : Matrix (Fin (2 ^ n)) (Fin (2 ^ n)) ℝ :=
  fun r c => if r = swapSpin i j c then 1 else 0

lemma swapMat_isSymm (n : ℕ) (i j : Fin n) : (swapMat n i j).IsSymm := by
  ext r c
  simp only [Matrix.transpose_apply, swapMat]
  have hiff : c = swapSpin i j r ↔ r = swapSpin i j c := by
    constructor <;> intro h <;> rw [h, swapSpin_involutive]
  simp [hiff]

/-- Exact spin-1/2 Heisenberg exchange `S_i · S_j = (1/2) P_{ij} - (1/4) I`. -/
noncomputable def heisenbergBond (n : ℕ) (i j : Fin n) :
    Matrix (Fin (2 ^ n)) (Fin (2 ^ n)) ℝ :=
  (1 / 2 : ℝ) • swapMat n i j - (1 / 4 : ℝ) • (1 : Matrix (Fin (2 ^ n)) (Fin (2 ^ n)) ℝ)

lemma heisenbergBond_isSymm (n : ℕ) (i j : Fin n) : (heisenbergBond n i j).IsSymm := by
  ext r c
  have hs := congr_fun (congr_fun (swapMat_isSymm n i j) r) c
  simp only [Matrix.transpose_apply] at hs
  simp only [heisenbergBond, Matrix.transpose_apply, Matrix.sub_apply, Matrix.smul_apply,
    smul_eq_mul, hs, Matrix.one_apply]
  by_cases hrc : r = c
  · subst hrc; simp
  · simp [hrc, Ne.symm hrc]

/-! ### 3. Local Operator Embedding `embedOp` & Positivity Preservation -/

private lemma sum_two_pow_range (k : ℕ) : (∑ i ∈ Finset.range k, 2 ^ i) = 2 ^ k - 1 := by
  induction k with
  | zero => simp
  | succ d ih =>
    rw [Finset.sum_range_succ, ih]
    have hpos : 1 ≤ 2 ^ d := Nat.one_le_two_pow
    omega

private lemma sum_ite_two_pow_lt {k : ℕ} (p : Fin k → Prop) [DecidablePred p] :
    (∑ i : Fin k, if p i then 2 ^ i.val else 0) < 2 ^ k := by
  have hle : (∑ i : Fin k, if p i then 2 ^ i.val else 0) ≤ ∑ i : Fin k, 2 ^ i.val :=
    Finset.sum_le_sum fun i _ => by by_cases h : p i <;> simp [h]
  have hgeom : (∑ i : Fin k, 2 ^ i.val) = 2 ^ k - 1 := by
    rw [Fin.sum_univ_eq_sum_range (fun i => 2 ^ i) k, sum_two_pow_range]
  have hpos : 1 ≤ 2 ^ k := Nat.one_le_two_pow
  omega

/-- Project an `N`-spin basis configuration onto the `m` sites selected by `ι : Fin m → Fin N`. -/
def restrictState {m N : ℕ} (ι : Fin m → Fin N) (s : Fin (2 ^ N)) : Fin (2 ^ m) :=
  ⟨∑ k : Fin m, if spinBit s (ι k) = true then 2 ^ k.val else 0,
    sum_ite_two_pow_lt (fun k => spinBit s (ι k) = true)⟩

/-- Two `N`-spin configurations agree on all spectator sites outside `range ι`. -/
def agreeOutside {m N : ℕ} (ι : Fin m → Fin N) (r c : Fin (2 ^ N)) : Prop :=
  ∀ u : Fin N, (∀ k : Fin m, ι k ≠ u) → spinBit r u = spinBit c u

instance {m N : ℕ} (ι : Fin m → Fin N) (r c : Fin (2 ^ N)) :
    Decidable (agreeOutside ι r c) := by
  unfold agreeOutside
  infer_instance

/-- Embed a local `m`-site operator `H_loc` into the `N`-site Hilbert space along
`ι : Fin m → Fin N`: acts as `H_loc` on the bits `ι 0, ..., ι (m - 1)` and as the identity
on all other sites. -/
def embedOp {m N : ℕ} (ι : Fin m → Fin N)
    (H_loc : Matrix (Fin (2 ^ m)) (Fin (2 ^ m)) ℝ) :
    Matrix (Fin (2 ^ N)) (Fin (2 ^ N)) ℝ :=
  fun r c => if agreeOutside ι r c then H_loc (restrictState ι r) (restrictState ι c) else 0

lemma agreeOutside_refl {m N : ℕ} (ι : Fin m → Fin N) (s : Fin (2 ^ N)) :
    agreeOutside ι s s := fun _ _ => rfl

lemma agreeOutside_symm {m N : ℕ} (ι : Fin m → Fin N) {r c : Fin (2 ^ N)}
    (h : agreeOutside ι r c) : agreeOutside ι c r := fun u hu => (h u hu).symm

/-- Mask out the sites in `range ι` from `s : Fin (2 ^ N)`, keeping only spectator bits. -/
def spectatorPart {m N : ℕ} (ι : Fin m → Fin N) (s : Fin (2 ^ N)) : Fin (2 ^ N) :=
  ⟨∑ u : Fin N, if (∀ k : Fin m, ι k ≠ u) ∧ spinBit s u = true then 2 ^ u.val else 0,
    sum_ite_two_pow_lt (fun u => (∀ k : Fin m, ι k ≠ u) ∧ spinBit s u = true)⟩

private lemma testBit_two_pow_add_lt {d x t : ℕ} (hx : x < 2 ^ d) :
    Nat.testBit (2 ^ d + x) t = if t = d then true else Nat.testBit x t := by
  by_cases htd : t = d
  · subst htd
    simp only [↓reduceIte, Nat.testBit, Nat.shiftRight_eq_div_pow]
    have hdiv : (2 ^ t + x) / 2 ^ t = 1 := by
      rw [Nat.add_div_left _ (Nat.two_pow_pos t), Nat.div_eq_of_lt hx]
    rw [hdiv]; rfl
  · simp only [htd, ↓reduceIte]
    by_cases hlt : t < d
    · simp only [Nat.testBit, Nat.shiftRight_eq_div_pow]
      have hpow : 2 ^ d = 2 ^ t * 2 ^ (d - t) := by
        rw [← Nat.pow_add, Nat.add_sub_of_le (le_of_lt hlt)]
      have hge1 : 1 ≤ d - t := by omega
      have heven : 2 ∣ 2 ^ (d - t) := by
        rw [← Nat.sub_add_cancel hge1, Nat.pow_succ]; exact dvd_mul_left 2 _
      have hdiv : (2 ^ d + x) / 2 ^ t = 2 ^ (d - t) + x / 2 ^ t := by
        rw [hpow, Nat.mul_add_div (Nat.two_pow_pos t)]
      rw [hdiv]
      obtain ⟨k, hk⟩ := heven
      rw [hk, Nat.one_and_eq_mod_two, Nat.one_and_eq_mod_two]
      have : (2 * k + x / 2 ^ t) % 2 = (x / 2 ^ t) % 2 := by omega
      rw [this]
    · have hgt : d + 1 ≤ t := by omega
      have hlt1 : 2 ^ d + x < 2 ^ t := by
        have h1 : 2 ^ d + x < 2 ^ (d + 1) := by rw [Nat.pow_succ]; omega
        have h2 : 2 ^ (d + 1) ≤ 2 ^ t := Nat.pow_le_pow_right (by omega) hgt
        omega
      have hlt2 : x < 2 ^ t := by omega
      rw [Nat.testBit_eq_false_of_lt hlt1, Nat.testBit_eq_false_of_lt hlt2]

private lemma testBit_sum_pow {n : ℕ} (p : Fin n → Prop) [DecidablePred p] (u : Fin n) :
    Nat.testBit (∑ v : Fin n, if p v then 2 ^ v.val else 0) u.val = decide (p u) := by
  have hsum : ∀ (k : ℕ) (q : ℕ → Prop) [DecidablePred q] (t : ℕ),
      Nat.testBit (∑ v ∈ Finset.range k, if q v then 2 ^ v else 0) t =
        if t < k then decide (q t) else false := by
    intro k
    induction k with
    | zero => intro q _ t; simp
    | succ d ih =>
      intro q _ t
      rw [Finset.sum_range_succ]
      have hlt_sum : (∑ v ∈ Finset.range d, if q v then 2 ^ v else 0) < 2 ^ d := by
        have hle : (∑ v ∈ Finset.range d, if q v then 2 ^ v else 0) ≤
            ∑ v ∈ Finset.range d, 2 ^ v :=
          Finset.sum_le_sum fun v _ => by by_cases h : q v <;> simp [h]
        have hg := sum_two_pow_range d
        have hpos : 1 ≤ 2 ^ d := Nat.one_le_two_pow
        omega
      by_cases hqd : q d
      · simp only [hqd, ↓reduceIte]
        rw [add_comm, testBit_two_pow_add_lt hlt_sum]
        by_cases htd : t = d
        · subst htd; simp [hqd]
        · simp only [htd, ↓reduceIte, ih q t]
          by_cases hlt : t < d
          · have hlt2 : t < d + 1 := by omega
            simp [hlt, hlt2]
          · have hge2 : ¬ (t < d + 1) := by omega
            simp [hlt, hge2]
      · simp only [hqd, ↓reduceIte, add_zero, ih q t]
        by_cases hlt : t < d
        · have hlt2 : t < d + 1 := by omega
          simp [hlt, hlt2]
        · by_cases htd : t = d
          · subst htd; simp [hqd]
          · have hge2 : ¬ (t < d + 1) := by omega
            simp [hlt, hge2]
  let q : ℕ → Prop := fun v => ∃ hv : v < n, p ⟨v, hv⟩
  have heq : (∑ v : Fin n, if p v then 2 ^ v.val else 0) =
      ∑ v ∈ Finset.range n, if q v then 2 ^ v else 0 := by
    rw [← Fin.sum_univ_eq_sum_range (fun v => if q v then 2 ^ v else 0) n]
    refine Finset.sum_congr rfl fun v _ => ?_
    have hiff : p v ↔ q v.val := ⟨fun h => ⟨v.isLt, h⟩, fun ⟨_, h⟩ => h⟩
    by_cases hp : p v
    · simp [hp, hiff.mp hp]
    · have hq : ¬ q v.val := fun h => hp (hiff.mpr h)
      simp [hp, hq]
  rw [heq, hsum n q u.val]
  simp only [u.isLt, ↓reduceIte]
  by_cases hpu : p u
  · have hqu : q u.val := ⟨u.isLt, hpu⟩
    simp [hpu, hqu]
  · have hqu : ¬ q u.val := fun ⟨_, h⟩ => hpu h
    simp [hpu, hqu]

lemma agreeOutside_iff_spectatorPart_eq {m N : ℕ} (ι : Fin m → Fin N) (r c : Fin (2 ^ N)) :
    agreeOutside ι r c ↔ spectatorPart ι r = spectatorPart ι c := by
  constructor
  · intro h
    apply Fin.ext
    change (∑ u : Fin N, if (∀ k : Fin m, ι k ≠ u) ∧ spinBit r u = true then 2 ^ u.val else 0) =
      ∑ u : Fin N, if (∀ k : Fin m, ι k ≠ u) ∧ spinBit c u = true then 2 ^ u.val else 0
    refine Finset.sum_congr rfl fun u _ => ?_
    by_cases hu : ∀ k : Fin m, ι k ≠ u
    · simp [hu, h u hu]
    · simp [hu]
  · intro h u hu
    have hval := congr_arg Fin.val h
    have hbit := congr_arg (fun x => Nat.testBit x u.val) hval
    simp only [spectatorPart] at hbit
    rw [testBit_sum_pow (fun v => (∀ k : Fin m, ι k ≠ v) ∧ spinBit r v = true),
      testBit_sum_pow (fun v => (∀ k : Fin m, ι k ≠ v) ∧ spinBit c v = true)] at hbit
    have hr : decide ((∀ k : Fin m, ι k ≠ u) ∧ spinBit r u = true) = spinBit r u := by
      cases hsr : spinBit r u <;> simp [hu]
    have hc : decide ((∀ k : Fin m, ι k ≠ u) ∧ spinBit c u = true) = spinBit c u := by
      cases hsc : spinBit c u <;> simp [hu]
    rw [hr, hc] at hbit
    exact hbit

/-- **Key Positivity Lifting Theorem**:
Embedding a positive semidefinite `m`-site operator into an `N`-site lattice along any
map `ι : Fin m → Fin N` produces a positive semidefinite `N`-site operator. -/
theorem embedOp_posSemidef {m N : ℕ} (ι : Fin m → Fin N)
    (H_loc : Matrix (Fin (2 ^ m)) (Fin (2 ^ m)) ℝ)
    (hH : H_loc.PosSemidef) :
    (embedOp ι H_loc).PosSemidef := by
  have hSymm : H_loc.IsSymm := by
    have h1 := hH.isHermitian
    rw [Matrix.IsHermitian, Matrix.conjTranspose_eq_transpose_of_trivial] at h1
    exact h1
  have hHerm : (embedOp ι H_loc).IsHermitian := by
    rw [Matrix.IsHermitian, Matrix.conjTranspose_eq_transpose_of_trivial]
    ext r c
    simp only [Matrix.transpose_apply, embedOp]
    by_cases hrc : agreeOutside ι c r
    · simp only [hrc, agreeOutside_symm ι hrc, ↓reduceIte]
      have := congr_fun (congr_fun hSymm (restrictState ι r)) (restrictState ι c)
      simpa [Matrix.transpose_apply] using this
    · have hrc' : ¬ agreeOutside ι r c := fun h => hrc (agreeOutside_symm ι h)
      simp [hrc, hrc']
  refine Matrix.PosSemidef.of_dotProduct_mulVec_nonneg hHerm fun x => ?_
  simp only [star_trivial, dotProduct, mulVec, embedOp]
  let y : Fin (2 ^ N) → Fin (2 ^ m) → ℝ := fun τ a =>
    ∑ r : Fin (2 ^ N), if spectatorPart ι r = τ ∧ restrictState ι r = a then x r else 0
  have hfiber : (∑ r : Fin (2 ^ N), x r * ∑ c : Fin (2 ^ N),
      (if agreeOutside ι r c then H_loc (restrictState ι r) (restrictState ι c) else 0) * x c) =
      ∑ τ : Fin (2 ^ N), (y τ) ⬝ᵥ (H_loc *ᵥ (y τ)) := by
    have hrhs : ∀ τ : Fin (2 ^ N),
        (y τ) ⬝ᵥ (H_loc *ᵥ (y τ)) =
        ∑ r : Fin (2 ^ N), ∑ c : Fin (2 ^ N),
          if spectatorPart ι r = τ ∧ spectatorPart ι c = τ then
            x r * (H_loc (restrictState ι r) (restrictState ι c) * x c)
          else 0 := by
      intro τ
      simp only [dotProduct, mulVec, y, Finset.mul_sum, Finset.sum_mul]
      -- Goal: ∑ a, ∑ b, ∑ c, ∑ r, f a b r c = ∑ r, ∑ c, ...
      have hcomm1 :
          (∑ a : Fin (2 ^ m), ∑ b : Fin (2 ^ m), ∑ c : Fin (2 ^ N), ∑ r : Fin (2 ^ N),
            (if spectatorPart ι r = τ ∧ restrictState ι r = a then x r else 0) *
            (H_loc a b *
              (if spectatorPart ι c = τ ∧ restrictState ι c = b then x c else 0))) =
          ∑ r : Fin (2 ^ N), ∑ c : Fin (2 ^ N), ∑ a : Fin (2 ^ m), ∑ b : Fin (2 ^ m),
            (if spectatorPart ι r = τ ∧ restrictState ι r = a then x r else 0) *
            (H_loc a b *
              (if spectatorPart ι c = τ ∧ restrictState ι c = b then x c else 0)) := by
        -- Swap (a, b) with (c, r), then swap c with r
        conv_lhs =>
          arg 2; ext a
          rw [Finset.sum_comm]
          arg 2; ext c
          rw [Finset.sum_comm]
        rw [Finset.sum_comm]
        conv_lhs =>
          arg 2; ext c
          rw [Finset.sum_comm]
        rw [Finset.sum_comm]
      rw [hcomm1]
      refine Finset.sum_congr rfl fun r _ => Finset.sum_congr rfl fun c _ => ?_
      by_cases hrt : spectatorPart ι r = τ
      · by_cases hct : spectatorPart ι c = τ
        · simp [hrt, hct]
        · simp [hrt, hct]
      · simp [hrt]
    simp_rw [hrhs]
    rw [Finset.sum_comm]
    refine Finset.sum_congr rfl fun r _ => ?_
    rw [Finset.mul_sum, Finset.sum_comm]
    refine Finset.sum_congr rfl fun c _ => ?_
    have hτ : (∑ τ : Fin (2 ^ N),
        if spectatorPart ι r = τ ∧ spectatorPart ι c = τ then
          x r * (H_loc (restrictState ι r) (restrictState ι c) * x c)
        else 0) =
        if spectatorPart ι r = spectatorPart ι c then
          x r * (H_loc (restrictState ι r) (restrictState ι c) * x c)
        else 0 := by
      by_cases heq : spectatorPart ι r = spectatorPart ι c
      · simp only [heq, ↓reduceIte]
        rw [Finset.sum_eq_single (spectatorPart ι c)]
        · simp
        · intro τ _ hne; simp [Ne.symm hne]
        · intro h; exact absurd (Finset.mem_univ _) h
      · simp only [heq, ↓reduceIte]
        refine Finset.sum_eq_zero fun τ _ => ?_
        split
        · rename_i h; exact absurd (h.1.trans h.2.symm) heq
        · rfl
    rw [hτ]
    by_cases h : agreeOutside ι r c
    · have hs : spectatorPart ι r = spectatorPart ι c :=
        (agreeOutside_iff_spectatorPart_eq ι r c).mp h
      simp [h, hs]
    · have hs : spectatorPart ι r ≠ spectatorPart ι c :=
        fun h' => h ((agreeOutside_iff_spectatorPart_eq ι r c).mpr h')
      simp [h, hs]
  rw [hfiber]
  refine Finset.sum_nonneg fun τ _ => ?_
  simpa [star_trivial] using hH.dotProduct_mulVec_nonneg (y τ)

/-- Exact identity: embedding the identity matrix gives the identity matrix (for injective `ι`). -/
lemma embedOp_one {m N : ℕ} (ι : Fin m → Fin N) :
    embedOp ι (1 : Matrix (Fin (2 ^ m)) (Fin (2 ^ m)) ℝ) = 1 := by
  ext r c
  simp only [embedOp, Matrix.one_apply]
  by_cases hrc : r = c
  · subst hrc
    simp [agreeOutside_refl]
  · simp only [hrc, ↓reduceIte]
    by_cases hout : agreeOutside ι r c
    · simp only [hout, ↓reduceIte]
      have hne : restrictState ι r ≠ restrictState ι c := by
        intro hres
        apply hrc
        apply Fin.ext
        apply Nat.eq_of_testBit_eq
        intro b
        by_cases hb : b < N
        · let u : Fin N := ⟨b, hb⟩
          by_cases hin : ∃ k : Fin m, ι k = u
          · obtain ⟨k, hk⟩ := hin
            have hval := congr_arg (fun z => Nat.testBit z.val k.val) hres
            simp only [restrictState] at hval
            rw [testBit_sum_pow (fun j => spinBit r (ι j) = true),
              testBit_sum_pow (fun j => spinBit c (ι j) = true)] at hval
            have hbit : spinBit r (ι k) = spinBit c (ι k) := by
              cases hrk : spinBit r (ι k) <;> cases hck : spinBit c (ι k) <;> simp_all
            simpa [spinBit, hk, u] using hbit
          · have hall : ∀ k : Fin m, ι k ≠ u := fun k hk => hin ⟨k, hk⟩
            simpa [spinBit, u] using hout u hall
        · have hge : 2 ^ N ≤ 2 ^ b := Nat.pow_le_pow_right (by omega) (by omega)
          rw [Nat.testBit_eq_false_of_lt (lt_of_lt_of_le r.isLt hge),
            Nat.testBit_eq_false_of_lt (lt_of_lt_of_le c.isLt hge)]
      simp [hne]
    · simp [hout]

/-- `embedOp` is additive and respects scalar multiplication. -/
lemma embedOp_add {m N : ℕ} (ι : Fin m → Fin N)
    (A B : Matrix (Fin (2 ^ m)) (Fin (2 ^ m)) ℝ) :
    embedOp ι (A + B) = embedOp ι A + embedOp ι B := by
  ext r c
  by_cases h : agreeOutside ι r c <;> simp [embedOp, h]

lemma embedOp_sub {m N : ℕ} (ι : Fin m → Fin N)
    (A B : Matrix (Fin (2 ^ m)) (Fin (2 ^ m)) ℝ) :
    embedOp ι (A - B) = embedOp ι A - embedOp ι B := by
  ext r c
  by_cases h : agreeOutside ι r c <;> simp [embedOp, h]

lemma embedOp_smul {m N : ℕ} (ι : Fin m → Fin N) (a : ℝ)
    (A : Matrix (Fin (2 ^ m)) (Fin (2 ^ m)) ℝ) :
    embedOp ι (a • A) = a • embedOp ι A := by
  ext r c
  by_cases h : agreeOutside ι r c <;> simp [embedOp, h]

/-! ### 4. Rumer / Symmetry-Block PSD Lifting Theorem -/

/-- If `V` has columns spanning a subspace and `H V = V M_H` with `G = Vᵀ V`, then
`G M_H - μ G ≥ 0` implies `xᵀ (H - μ I) x ≥ 0` for every vector `x = V y` in `im(V)`. -/
theorem quadForm_nonneg_of_rumerBlock {D d : ℕ}
    (H : Matrix (Fin D) (Fin D) ℝ) (μ : ℝ)
    (V : Matrix (Fin D) (Fin d) ℝ) (M_H : Matrix (Fin d) (Fin d) ℝ)
    (hInv : H * V = V * M_H)
    (hPSD : (Vᵀ * V * M_H - μ • (Vᵀ * V)).PosSemidef)
    (y : Fin d → ℝ) :
    0 ≤ (V *ᵥ y) ⬝ᵥ ((H - μ • (1 : Matrix (Fin D) (Fin D) ℝ)) *ᵥ (V *ᵥ y)) := by
  have h1 : (V *ᵥ y) ⬝ᵥ ((H - μ • (1 : Matrix (Fin D) (Fin D) ℝ)) *ᵥ (V *ᵥ y)) =
      y ⬝ᵥ ((Vᵀ * V * M_H - μ • (Vᵀ * V)) *ᵥ y) := by
    have hmul : (H - μ • (1 : Matrix (Fin D) (Fin D) ℝ)) * V =
        V * M_H - μ • V := by
      rw [Matrix.sub_mul, hInv, Matrix.smul_mul, Matrix.one_mul]
    calc
      (V *ᵥ y) ⬝ᵥ ((H - μ • (1 : Matrix (Fin D) (Fin D) ℝ)) *ᵥ (V *ᵥ y))
        = (V *ᵥ y) ⬝ᵥ (((H - μ • (1 : Matrix (Fin D) (Fin D) ℝ)) * V) *ᵥ y) := by
          rw [Matrix.mulVec_mulVec]
      _ = y ⬝ᵥ (Vᵀ *ᵥ (((H - μ • (1 : Matrix (Fin D) (Fin D) ℝ)) * V) *ᵥ y)) := by
          rw [dotProduct_comm, Matrix.dotProduct_mulVec, ← Matrix.mulVec_transpose, dotProduct_comm]
      _ = y ⬝ᵥ ((Vᵀ * ((H - μ • (1 : Matrix (Fin D) (Fin D) ℝ)) * V)) *ᵥ y) := by
          rw [Matrix.mulVec_mulVec]
      _ = y ⬝ᵥ ((Vᵀ * V * M_H - μ • (Vᵀ * V)) *ᵥ y) := by
          rw [hmul, Matrix.mul_sub, Matrix.mul_smul, Matrix.mul_assoc]
  rw [h1]
  simpa [star_trivial] using hPSD.dotProduct_mulVec_nonneg y

/-- Direct-sum block completeness: if `P * Pinv = 1` and `Pᵀ B P` is `PosSemidef`,
then `B` itself is `PosSemidef`. -/
theorem posSemidef_of_congruence {D : ℕ}
    (B P Pinv : Matrix (Fin D) (Fin D) ℝ)
    (hInv : P * Pinv = 1)
    (hCong : (Pᵀ * B * P).PosSemidef) :
    B.PosSemidef := by
  have hEq : B = (Pinv)ᴴ * (Pᵀ * B * P) * Pinv := by
    have h1 : (Pinv)ᴴ * Pᵀ = 1 := by
      rw [Matrix.conjTranspose_eq_transpose_of_trivial, ← Matrix.transpose_mul, hInv,
        Matrix.transpose_one]
    calc
      B = 1 * B * 1 := by simp
      _ = ((Pinv)ᴴ * Pᵀ) * B * (P * Pinv) := by rw [h1, hInv]
      _ = (Pinv)ᴴ * (Pᵀ * B * P) * Pinv := by simp [Matrix.mul_assoc]
  rw [hEq]
  exact hCong.conjTranspose_mul_mul_same Pinv

end MaxwellLean.SpinLiquid
