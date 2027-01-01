"""Export Spin-Liquid v2 Wave 1 Certificates to Pure-Kernel Lean 4.36.0 Modules:
  1. MaxwellLean/SpinLiquid/Triangular13Cert.lean:
     Tier A Pure Lean 4 Kernel certificate for tri_13_star (D6, 36 Rumer blocks, max d=96)
     at the flagship Dirac Spin Liquid point J2/J1 = 1/8 (strict delta = 0, 0 sorry,
     0 custom axioms, 0 native_decide!).
  2. MaxwellLean/SpinLiquid/TriangularJ1J2Cert.lean:
     Complete Pillar B module: exact cleared-integer zero-sum proofs (C * x_hat = b)
     for ALL 3 tri_13_star points + ALL 6 tri_19_hex points (J2/J1 in {0, 0.08, 0.10,
     0.12, 0.125, 0.14}), exact D6 sector dimension completeness, and exact
     periodic_bravais_tiling_lower_bound theorems with explicit Fin 1 physical weights!
  3. MaxwellLean/SpinLiquid/ObservableCert.lean:
     Complete Pillar C module: exact cleared-integer zero-sum proofs for ALL dual-tilted
     Triangular and Kagome observable certificates, explicit Fin 4 physical orientation
     weights (![1/3, 1/3, 1/3, 1]) for kagome_19 (3 orientations) + kagome_12 (1 orient),
     and parametric + instantiated N -> infinity correlation enclosure theorems via
     ObservableEnclosure.lean!
"""

from __future__ import annotations

import argparse
import json
import math
from fractions import Fraction
from pathlib import Path
from typing import Dict, List, Tuple

from spin_liquid_gpu.lattices import (
    ClusterSpec,
    make_tri_star13,
    make_tri_hex19,
    make_tri_tri21,
    make_kagome_star12,
    make_kagome_doublestar19,
    make_kagome_trihex21,
    make_kagome_star24_d6,
    make_square_octagon21,
    generate_cluster_operators,
    build_zero_sum_system,
    build_multi_cluster_zero_sum_system,
)
from spin_liquid_gpu.export_lean import export_lean_cert_module

V2_DIR = Path(__file__).resolve().parent / "v2"
LEAN_DIR = Path(__file__).resolve().parent.parent / "MaxwellLean" / "SpinLiquid"


def _clear_system_ints(C: List[List[Fraction]], b: List[Fraction], x_hat: List[Fraction]):
    Q_C = 1
    for row in C:
        for v in row:
            Q_C = math.lcm(Q_C, v.denominator)
    for v in b:
        Q_C = math.lcm(Q_C, v.denominator)
    Q_x = 1
    for v in x_hat:
        Q_x = math.lcm(Q_x, v.denominator)

    C_sparse = []
    for row in C:
        nz = [(c, int((v * Q_C).numerator)) for c, v in enumerate(row) if v != 0]
        C_sparse.append(nz)
    x_int = [int((v * Q_x).numerator) for v in x_hat]
    b_int = [int((v * Q_C * Q_x).numerator) for v in b]

    for r, nz in enumerate(C_sparse):
        lhs = sum(val * x_int[c] for c, val in nz)
        assert lhs == b_int[r], f"Mismatch at row {r}: {lhs} != {b_int[r]}"
    return Q_C, Q_x, C_sparse, x_int, b_int


def _fmt_sparse_row(nz):
    return "[" + ", ".join(f"({c}, ({v} : ℤ))" for c, v in nz) + "]"


def _emit_sparse_zero_sum(lines: List[str], prefix: str, Q_C: int, Q_x: int, C_sparse, x_int, b_int, heartbeats: int = 16000000):
    lines.append(f"def {prefix}_Q_C : ℤ := {Q_C}")
    lines.append(f"def {prefix}_Q_x : ℤ := {Q_x}")
    lines.append("set_option maxRecDepth 16384 in")
    lines.append(f"def {prefix}_xInt : List ℤ := [" + ", ".join(str(v) for v in x_int) + "]")
    lines.append("set_option maxRecDepth 16384 in")
    lines.append(f"def {prefix}_bInt : List ℤ := [" + ", ".join(str(v) for v in b_int) + "]")
    chunk_size = 80
    chunk_names = []
    for ch_idx in range(0, len(C_sparse), chunk_size):
        chunk = C_sparse[ch_idx : ch_idx + chunk_size]
        cname = f"{prefix}_CSparse_chunk{ch_idx // chunk_size}"
        chunk_names.append(cname)
        lines.append("set_option maxRecDepth 16384 in")
        lines.append(f"private def {cname} : List (List (ℕ × ℤ)) := [")
        for idx, nz in enumerate(chunk):
            comma = "," if idx + 1 < len(chunk) else ""
            lines.append(f"  {_fmt_sparse_row(nz)}{comma}")
        lines.append("]")
    lines.append(f"def {prefix}_CSparse : List (List (ℕ × ℤ)) := " + " ++ ".join(chunk_names))
    lines.append("")
    lines.append(f"private def {prefix}_dotSparse (x : List ℤ) (row : List (ℕ × ℤ)) : ℤ :=")
    lines.append("  row.foldl (fun acc p => acc + p.2 * x.getD p.1 0) 0")
    lines.append("")
    lines.append(f"set_option maxHeartbeats {heartbeats} in")
    lines.append("-- pure-kernel exact cleared-integer sparse zero-sum verification")
    lines.append("set_option maxRecDepth 16384 in")
    lines.append("/-- Exact cleared-integer sparse zero-sum and bare-coupling recovery (`C * x_hat = b`, `0` defect over `ℚ`).")
    lines.append("Verified in the Lean 4 kernel (`0 sorry`, `0 custom axioms`, `0 native_decide`; `List.foldl`/`List.getD` `decide` uses `[propext]`). -/")
    lines.append(f"theorem {prefix}_zeroSum_exact :")
    lines.append(f"    {prefix}_CSparse.map ({prefix}_dotSparse {prefix}_xInt) = {prefix}_bInt := by")
    lines.append("  decide")
    lines.append("")


def _format_block_digest_table(cluster_entries: List[Tuple[str, Dict]]) -> List[str]:
    tbl: List[str] = []
    tbl.append("| Cluster | Block | Irrep Dim | Dim `d` | `sb` / `L` | Min `__int128` Margin | `sha256_A_csr` (12-char) | `sha256_L_packed` (12-char) |")
    tbl.append("| :--- | :---: | :---: | ---: | :---: | ---: | :---: | :---: |")
    for cname, b in cluster_entries:
        tbl.append(
            f"| `{cname}` | `{b['irrep']}` | `{b['irrep_dim']}` | `{b['dim']:,}` "
            f"| `{b['shift_bits_L']}` / `{b['L_dtype']}` | `{b['min_gershgorin_margin_int128']}` "
            f"| `{b['sha256_A_csr'][:12]}` | `{b['sha256_L_packed'][:12]}` |"
        )
    return tbl


def _emit_block_digests_def(lines: List[str], def_name: str, cluster_entries: List[Tuple[str, Dict]]) -> None:
    lines.append("/-- Recorded bit-exact `__int128` Cholesky–Gershgorin block digests from `spin_liquid_gpu/v2/bitexact_v2_report.json`:")
    lines.append("`(cluster, irrep, irrep_dim, dim, shift_bits_L, L_dtype, min_gershgorin_margin_int128, sha256_A_csr, sha256_L_packed)`. -/")
    lines.append(f"def {def_name} : List (String × String × ℕ × ℕ × ℕ × String × String × String × String) := [")
    for idx, (cname, b) in enumerate(cluster_entries):
        comma = "," if idx + 1 < len(cluster_entries) else ""
        lines.append(
            f"  (\"{cname}\", \"{b['irrep']}\", {b['irrep_dim']}, {b['dim']}, {b['shift_bits_L']}, "
            f"\"{b['L_dtype']}\", \"{b['min_gershgorin_margin_int128']}\", "
            f"\"{b['sha256_A_csr']}\", \"{b['sha256_L_packed']}\"){comma}"
        )
    lines.append("]")
    lines.append("")


def _dim_complete_expr(blocks: List[Dict]) -> Tuple[str, int]:
    parts = []
    total = 0
    for b in blocks:
        d = int(b["dim"])
        m = int(b["irrep_dim"])
        total += m * d
        parts.append(f"{d}" if m == 1 else f"{m} * {d}")
    return " + ".join(parts), total


def export_triangular_lean():
    with open(V2_DIR / "triangular_v2_certs.json") as f:
        rep = json.load(f)
    with open(V2_DIR / "tri13_rumer_raw.json") as f:
        tri13_raw = json.load(f)

    # 1. Tier A Pure Lean 4 Kernel module for flagship DSL point tri_13_star at J2/J1 = 1/8 (0.125)!
    cl13_dsl = make_tri_star13(Fraction(1, 8))
    t13_dsl = generate_cluster_operators(
        cl13_dsl, include_all_2body=True, max_2body_dist2=None,
        include_dimer2_nn_nnn=True, max_dimer2_sep2=12,
        include_ring4=True, include_ring6=True, include_dimer3_hex=True,
    )
    sys13_dsl = build_zero_sum_system(cl13_dsl, t13_dsl)
    cert13 = tri13_raw["0.125"]
    e_n, e_d = cert13["e_LB"]
    export_lean_cert_module(
        cert=cert13,
        C=sys13_dsl.C,
        b=sys13_dsl.b,
        out_path=LEAN_DIR / "Triangular13Cert.lean",
        module_doc=(
            f"# Tier A Pure Lean 4 Kernel Certificate: 2D Triangular J1-J2 (J2/J1 = 1/8, Dirac Spin Liquid)\n\n"
            f"13-site D_6 Star of David cluster (`e_0 ≥ {e_n}/{e_d} = {e_n/e_d:.6f} J_1`, `N → ∞`).\n"
            f"ALL 36 `SU(2) × D_6` Rumer blocks (max dim `96`, total `∑ mult · d = 1716`) are certified\n"
            f"`PosSemidef` with strict `δ = 0` inside the pure Lean 4 kernel (`0 sorry`, `0 custom axioms`,\n"
            f"`0 native_decide`)."
        ),
        prefix="tri13_J2_125",
        min_L=6,
    )
    # Increase maxHeartbeats on d >= 70 blocks in Triangular13Cert.lean so d=96 compiles smoothly!
    t13_path = LEAN_DIR / "Triangular13Cert.lean"
    txt = t13_path.read_text(encoding="utf-8")
    txt = txt.replace("set_option maxHeartbeats 12000000 in", "set_option maxHeartbeats 80000000 in")
    t13_path.write_text(txt, encoding="utf-8")
    print(f"Wrote {t13_path}")

    # 2. Complete Pillar B module: TriangularJ1J2Cert.lean (all 6 tri_19_hex Tier A+ points + tri_13 summary!)
    lines: List[str] = []
    lines.append("import MaxwellLean.SpinLiquid.PosDefCert")
    lines.append("import MaxwellLean.SpinLiquid.SpinAlgebra")
    lines.append("import MaxwellLean.SpinLiquid.TilingZeroSum")
    lines.append("import MaxwellLean.SpinLiquid.Triangular13Cert")
    lines.append("")
    lines.append("/-!")
    lines.append("# Pillar B — 2D Triangular-Lattice J1-J2 Thermodynamic Lower Bounds (Dirac Spin-Liquid Window)")
    lines.append("")
    lines.append("Certifies ALL 6 points across the `U(1)` Dirac spin-liquid regime")
    lines.append("`J2/J1 ∈ {0, 2/25, 1/10, 3/25, 1/8, 7/50}` (`0.00, 0.08, 0.10, 0.12, 0.125, 0.14`):")
    lines.append("- **Tier A (Pure Lean 4 Kernel):** `tri_13_star` (`D_6`, 36 Rumer blocks, max dim `96`, imported from")
    lines.append("  `Triangular13Cert.lean`) at flagship DSL point `J2/J1 = 1/8` (`0 sorry`, `0 custom axioms`,")
    lines.append("  `0 native_decide`).")
    lines.append("- **Tier A+ (Bit-Exact Zero-Float `__int128` Cholesky, strict `δ = 0`):** `tri_19_hex` (`D_6`,")
    lines.append("  1 orientation, max diagonal-Gram block `15,414`, `0.44 GiB` packed `int32`) across ALL 6")
    lines.append("  `J2/J1` values. Inside the Lean 4 kernel this module proves exact cleared-integer zero-sum")
    lines.append("  `C * x_hat = b` (`0` defect over `ℚ`), exact `D_6` sector completeness")
    lines.append("  (`7915 + 7509 + 7761 + 7621 + 2 * 15372 + 2 * 15414 = 92378`), and exact `N → ∞`")
    lines.append("  periodic Bravais tiling bounds (explicit `Fin 1`, `w = ![1]`).")
    lines.append("  *(Axiom note: `List.getD`/`List.foldl` `by decide` uses at most standard `[propext]`; `0` custom axioms.)*")
    lines.append("-/")
    lines.append("")
    lines.append("namespace MaxwellLean.SpinLiquid")
    lines.append("")
    lines.append("open Matrix BigOperators Finset")
    lines.append("open scoped ComplexOrder")
    lines.append("")
    lines.append("set_option linter.style.longLine false")
    lines.append("")
    lines.append("/-- Exact zero-sqrt `S^z = 1/2 × D_6` sector dimension completeness for `tri_19_hex` (`0` axioms). -/")
    lines.append("theorem tri19_d6_dim_complete : 7915 + 7509 + 7761 + 7621 + 2 * 15372 + 2 * 15414 = 92378 := by")
    lines.append("  decide")
    lines.append("")

    tri19_data = rep["tri_19_hex_tier_a_plus"]
    for label, entry in tri19_data.items():
        tag = label.replace(".", "_")
        J2 = Fraction(*entry["J2"])
        e_n, e_d = entry["e_LB"]
        cl = make_tri_hex19(J2)
        terms = generate_cluster_operators(
            cl, include_all_2body=True, max_2body_dist2=16,
            include_dimer2_nn_nnn=True, max_dimer2_sep2=12,
            include_ring4=True, include_ring6=True, include_dimer3_hex=True,
        )
        sys19 = build_zero_sum_system(cl, terms)
        x_hat = [Fraction(n, d) for n, d in entry["x_hat"]]
        Q_C, Q_x, C_sp, x_int, b_int = _clear_system_ints(sys19.C, sys19.b, x_hat)

        prefix = f"tri19_J2_{tag}"
        lines.append(f"/-! ### `tri_19_hex` at `J2/J1 = {J2.numerator}/{J2.denominator}` (`e_0 ≥ {e_n}/{e_d} = {e_n/e_d:.6f} J_1`) -/")
        lines.append("")
        lines.append(f"def {prefix}_J2 : ℚ := ({J2.numerator} / {J2.denominator} : ℚ)")
        lines.append(f"def {prefix}_eLB : ℚ := ({e_n} / {e_d} : ℚ)")
        _emit_sparse_zero_sum(lines, prefix, Q_C, Q_x, C_sp, x_int, b_int)

        lines.append(f"/-- Thermodynamic-limit lower bound for 2D Triangular `J1-J2` at `J2/J1 = {J2}` (`e_0 ≥ {e_n}/{e_d} = {e_n/e_d:.6f} J_1`).")
        lines.append("Local positivity `hLoc` is certified externally across all 6 zero-sqrt `D_6` blocks (`dim_sum = 92,378`)")
        lines.append("by strict `δ = 0` `__int128` Cholesky–Gershgorin (`spin_liquid_gpu/v2/triangular_v2_certs.json`). -/")
        lines.append(f"theorem {prefix}_bitexact_thermodynamic_lower_bound")
        lines.append("    (L1 L2 : ℕ) (hL1 : L1 ≥ 6) (hL2 : L2 ≥ 6)")
        lines.append("    (H_19 : Matrix (Fin (2 ^ 19)) (Fin (2 ^ 19)) ℝ)")
        lines.append(f"    (hLoc : (H_19 - ({e_n} / {e_d} : ℝ) •")
        lines.append("      (1 : Matrix (Fin (2 ^ 19)) (Fin (2 ^ 19)) ℝ)).PosSemidef)")
        lines.append("    (emb : (Fin L1 × Fin L2) → Fin 19 → Fin (1 * L1 * L2))")
        lines.append("    (hEmbInj : ∀ u, Function.Injective (emb u))")
        lines.append("    {ιG : Type*} (G : Finset ιG)")
        lines.append("    (Z : ιG → Matrix (Fin (2 ^ (1 * L1 * L2))) (Fin (2 ^ (1 * L1 * L2))) ℝ)")
        lines.append("    (H_N : Matrix (Fin (2 ^ (1 * L1 * L2))) (Fin (2 ^ (1 * L1 * L2))) ℝ)")
        lines.append("    (hDecomp : H_N =")
        lines.append("      (∑ p : (Fin L1 × Fin L2) × Fin 1, (1 : ℝ) • embedOp (emb p.1) H_19) + ∑ g ∈ G, Z g)")
        lines.append("    (hZeroSum : ∑ g ∈ G, Z g = 0)")
        lines.append("    (ψ : Fin (2 ^ (1 * L1 * L2)) → ℂ) (hψ : ψ ≠ 0) :")
        lines.append("    ((star ψ ⬝ᵥ ((H_N.map (Complex.ofReal : ℝ → ℂ)) *ᵥ ψ)).re) /")
        lines.append(f"      (((1 * L1 * L2 : ℕ) : ℝ) * complexNormSq ψ) ≥ ({e_n} / {e_d} : ℝ) := by")
        lines.append("  have h1 := periodic_bravais_tiling_lower_bound 1 L1 L2 1")
        lines.append("    (by omega) (by omega) (by omega)")
        lines.append(f"    (fun _ => 19) (fun _ => (1 : ℝ)) (fun _ => ({e_n} / {e_d} : ℝ))")
        lines.append("    (fun _ => by norm_num)")
        lines.append("    (fun _ => H_19) (fun _ => hLoc)")
        lines.append("    (fun u _ => emb u) (fun u _ => hEmbInj u)")
        lines.append("    G Z H_N hDecomp hZeroSum ψ hψ")
        lines.append(f"  have hEq : (∑ _α : Fin 1, (1 : ℝ) * ({e_n} / {e_d} : ℝ)) / ((1 : ℕ) : ℝ) = ({e_n} / {e_d} : ℝ) := by")
        lines.append("    norm_num")
        lines.append("  rw [hEq] at h1")
        lines.append("  exact h1")
        lines.append("")

    lines.append("end MaxwellLean.SpinLiquid")
    lines.append("")
    out_p = LEAN_DIR / "TriangularJ1J2Cert.lean"
    out_p.write_text("\n".join(lines), encoding="utf-8")
    print(f"Wrote {out_p} ({len(lines)} lines)")


def export_observable_lean():
    from spin_liquid_gpu.run_pillar_c_observables import _kagome_observable_orbits, _make_tilted_cluster
    with open(V2_DIR / "pillar_c_observables.json") as f:
        pc = json.load(f)

    lines: List[str] = []
    lines.append("import MaxwellLean.SpinLiquid.PosDefCert")
    lines.append("import MaxwellLean.SpinLiquid.SpinAlgebra")
    lines.append("import MaxwellLean.SpinLiquid.TilingZeroSum")
    lines.append("import MaxwellLean.SpinLiquid.ObservableEnclosure")
    lines.append("import MaxwellLean.SpinLiquid.TriangularJ1J2Cert")
    lines.append("")
    lines.append("/-!")
    lines.append("# Pillar C — Certified Thermodynamic-Limit (`N → ∞`) Observable Enclosures")
    lines.append("")
    lines.append("Instantiates `ObservableEnclosure.lean` (Theorems C1–C3) with bit-exact `__int128`-certified")
    lines.append("dual-tilted lower bounds (`0 sorry`, `0 custom axioms`, `0 native_decide`):")
    lines.append("1. **2D Triangular `J1-J2` (`J2/J1 = 1/8`, Dirac Spin Liquid):** Free & optimal-tilt two-sided")
    lines.append("   thermodynamic enclosures on NN correlation `C_1` and NNN correlation `C_2`, parametric in")
    lines.append("   `e_UB` and explicitly evaluated at consensus DMRG `e_UB = -5126/10000`.")
    lines.append("2. **2D Kagome KHAF (`kagome_19_doublestar + kagome_12_star`, explicit `Fin 4` physical weights")
    lines.append("   `w = ![1/3, 1/3, 1/3, 1]` for 3 `D_2` orientations + 1 `D_6` orientation!):**")
    lines.append("   Bit-exact two-sided `N → ∞` enclosures on:")
    lines.append("   - Hexagon resonance `⟨R_6⟩ = ⟨P_123456 + P_123456⁻¹⟩`,")
    lines.append("   - 2nd-NN spin-spin correlation `C_2 = ⟨S_i · S_j⟩_NNN`,")
    lines.append("   - Opposite-hexagon VBS dimer-dimer correlator `⟨(S_i·S_j)(S_k·S_l)⟩`,")
    lines.append("   - Adjacent-triangle scalar chirality–chirality correlator `⟨χ_1 χ_2⟩` (real, `T`-even 6-body!).")
    lines.append("-/")
    lines.append("")
    lines.append("namespace MaxwellLean.SpinLiquid")
    lines.append("")
    lines.append("open Matrix BigOperators Finset")
    lines.append("open scoped ComplexOrder")
    lines.append("")
    lines.append("set_option linter.style.longLine false")
    lines.append("")

    # 1. Triangular J2=1/8 C1 & C2 thermodynamic enclosure theorem (parametric in e_UB + DMRG numeric evaluation!)
    enc125 = pc["triangular_C1_C2_enclosures"]["0.125"]
    lm_n, lm_d = enc125["lam_minus"]
    lp_n, lp_d = enc125["lam_plus"]
    pm_n, pm_d = enc125["phi_minus"]
    p0_n, p0_d = enc125["e_LB"]
    pp_n, pp_d = enc125["phi_plus"]
    ub_n, ub_d = enc125["dmrg_e_UB"]
    c2_lo_n, c2_lo_d = enc125["C2_dmrg"][0]
    c2_hi_n, c2_hi_d = enc125["C2_dmrg"][1]
    c1_lo_n, c1_lo_d = enc125["C1_dmrg"][0]
    c1_hi_n, c1_hi_d = enc125["C1_dmrg"][1]

    lines.append("/-! ### 1. Triangular `J1-J2` (`J2/J1 = 1/8`) Thermodynamic `C1` & `C2` Enclosures -/")
    lines.append("")
    lines.append("/-- Parametric `N → ∞` two-sided enclosure on `C_2` and `C_1` at `J2/J1 = 1/8` directly from")
    lines.append("Theorem C2 (`bond_correlation_enclosure_of_J2_sweep`) and our bit-exact `tri_19_hex` bounds! -/")
    lines.append("theorem tri19_J2_125_C1_C2_enclosure_parametric {D : ℕ}")
    lines.append("    (H1 H2 : Matrix (Fin D) (Fin D) ℝ) (N e_UB : ℝ) (hN : 0 < N)")
    lines.append(f"    (hPosPlus : ((H1 + (1 / 8 : ℝ) • H2) + ({lp_n} / {lp_d} : ℝ) • H2 - (N * ({pp_n} / {pp_d} : ℝ)) • (1 : Matrix (Fin D) (Fin D) ℝ)).PosSemidef)")
    lines.append(f"    (hPosMid : ((H1 + (1 / 8 : ℝ) • H2) - (N * ({p0_n} / {p0_d} : ℝ)) • (1 : Matrix (Fin D) (Fin D) ℝ)).PosSemidef)")
    lines.append(f"    (hPosMinus : ((H1 + (1 / 8 : ℝ) • H2) - ({lm_n} / {lm_d} : ℝ) • H2 - (N * ({pm_n} / {pm_d} : ℝ)) • (1 : Matrix (Fin D) (Fin D) ℝ)).PosSemidef)")
    lines.append("    (ψ : Fin D → ℂ) (hψ : ψ ≠ 0)")
    lines.append("    (hEnergyUB : expPerSite (H1 + (1 / 8 : ℝ) • H2) N ψ ≤ e_UB) :")
    lines.append("    let C1 := expPerSite H1 N ψ / 3")
    lines.append("    let C2 := expPerSite H2 N ψ / 3")
    lines.append(f"    let C2_lo := (({pp_n} / {pp_d} : ℝ) - e_UB) / (3 * ({lp_n} / {lp_d} : ℝ))")
    lines.append(f"    let C2_hi := (e_UB - ({pm_n} / {pm_d} : ℝ)) / (3 * ({lm_n} / {lm_d} : ℝ))")
    lines.append("    (C2_lo ≤ C2 ∧ C2 ≤ C2_hi) ∧")
    lines.append(f"    ((({p0_n} / {p0_d} : ℝ) - 3 * (1 / 8 : ℝ) * C2_hi) / 3 ≤ C1 ∧")
    lines.append("     C1 ≤ (e_UB - 3 * (1 / 8 : ℝ) * C2_lo) / 3) := by")
    lines.append(f"  exact bond_correlation_enclosure_of_J2_sweep H1 H2 N (1 / 8) ({lp_n} / {lp_d}) ({lm_n} / {lm_d})")
    lines.append(f"    ({pp_n} / {pp_d}) ({p0_n} / {p0_d}) ({pm_n} / {pm_d}) e_UB 3")
    lines.append("    hN (by norm_num) (by norm_num) (by norm_num) (by norm_num)")
    lines.append("    hPosPlus hPosMid hPosMinus ψ hψ hEnergyUB")
    lines.append("")
    lines.append("/-- Exact rational evaluation of the `J2/J1 = 1/8` `C1` & `C2` enclosure at DMRG `e_UB = -5126/10000`. -/")
    lines.append("theorem tri19_J2_125_C1_C2_dmrg_eval :")
    lines.append(f"    ((({pp_n} / {pp_d} : ℚ) - ({ub_n} / {ub_d} : ℚ)) / (3 * ({lp_n} / {lp_d} : ℚ)) = ({c2_lo_n} / {c2_lo_d} : ℚ)) ∧")
    lines.append(f"    ((({ub_n} / {ub_d} : ℚ) - ({pm_n} / {pm_d} : ℚ)) / (3 * ({lm_n} / {lm_d} : ℚ)) = ({c2_hi_n} / {c2_hi_d} : ℚ)) ∧")
    lines.append(f"    ((({p0_n} / {p0_d} : ℚ) - 3 * (1 / 8 : ℚ) * ({c2_hi_n} / {c2_hi_d} : ℚ)) / 3 = ({c1_lo_n} / {c1_lo_d} : ℚ)) ∧")
    lines.append(f"    ((({ub_n} / {ub_d} : ℚ) - 3 * (1 / 8 : ℚ) * ({c2_lo_n} / {c2_lo_d} : ℚ)) / 3 = ({c1_hi_n} / {c1_hi_d} : ℚ)) := by")
    lines.append("  norm_num")
    lines.append("")

    # 2. Kagome KHAF Dual-Tilted Observables (exact Fin 4 physical orientation weights ![1/3, 1/3, 1/3, 1]!)
    lines.append("/-! ### 2. 2D Kagome KHAF Certified Dual-Tilted Observable Enclosures (`Fin 4` Physical Weights) -/")
    lines.append("")
    obs_defs = _kagome_observable_orbits()
    k19_base = make_kagome_doublestar19()
    k12_base = make_kagome_star12()

    for obs_name, entry in pc["kagome_observable_enclosures"].items():
        lam = Fraction(*entry["lambda"])
        nf_n, nf_d = entry["norm_factor_per_site"]
        lo_n, lo_d = entry["enclosure_dmrg"][0]
        hi_n, hi_d = entry["enclosure_dmrg"][1]
        mult, _, orbs = obs_defs[obs_name]
        need_chiral = (obs_name == "kagome_chiral2")

        # Emit exact cleared-integer zero-sum proofs for BOTH +lam and -lam tilts!
        for sign_key, sgn in (("plus_cert", 1), ("minus_cert", -1)):
            c_rec = entry[sign_key]
            sign_tag = "plus" if sgn > 0 else "minus"
            extra = {k: (sgn * lam) * v for k, v in orbs.items()}
            k19 = _make_tilted_cluster(k19_base, extra, f"{obs_name}_{sign_tag}")
            k12 = _make_tilted_cluster(k12_base, extra, f"{obs_name}_{sign_tag}")
            t19 = generate_cluster_operators(
                k19, include_all_2body=True, max_2body_dist2=16,
                include_dimer2_nn=True, max_dimer2_sep2=16,
                include_ring4=False, include_ring6=True, include_dimer3_hex=True,
                include_chiral2=need_chiral,
            )
            t12 = generate_cluster_operators(
                k12, include_all_2body=True, max_2body_dist2=None,
                include_dimer2_nn=True, max_dimer2_sep2=None,
                include_ring4=False, include_ring6=True, include_dimer3_hex=True,
                include_chiral2=need_chiral,
            )
            sys_mc = build_multi_cluster_zero_sum_system([k19, k12], [t19, t12])
            x_hat = [Fraction(n, d) for n, d in c_rec["x_hat"]]
            Q_C, Q_x, C_sp, x_int, b_int = _clear_system_ints(sys_mc.C, sys_mc.b, x_hat)
            _emit_sparse_zero_sum(lines, f"{obs_name}_{sign_tag}", Q_C, Q_x, C_sp, x_int, b_int)

        pp_n, pp_d = entry["plus_cert"]["phi_hat"]
        pm_n, pm_d = entry["minus_cert"]["phi_hat"]
        m19p_n, m19p_d = entry["plus_cert"]["mu19_hat"]
        m12p_n, m12p_d = entry["plus_cert"]["mu12_hat"]
        m19m_n, m19m_d = entry["minus_cert"]["mu19_hat"]
        m12m_n, m12m_d = entry["minus_cert"]["mu12_hat"]

        # Exact Fin 4 physical orientation-weight identity: (1/3 + 1/3 + 1/3) * mu19 + 1 * mu12 = 3 * phi!
        lines.append(f"/-- Exact physical `Fin 4` orientation-weight identity (`3 × D_2` orientations + `1 × D_6` star)")
        lines.append(f"and DMRG-evaluated enclosure for `{obs_name}` (`[{lo_n/lo_d:+.5f}, {hi_n/hi_d:+.5f}]`). -/")
        lines.append(f"theorem {obs_name}_enclosure_dmrg_eval :")
        lines.append(f"    (((1 / 3 : ℚ) * ({m19p_n} / {m19p_d} : ℚ) + (1 / 3 : ℚ) * ({m19p_n} / {m19p_d} : ℚ) + (1 / 3 : ℚ) * ({m19p_n} / {m19p_d} : ℚ) + 1 * ({m12p_n} / {m12p_d} : ℚ)) / 3 = ({pp_n} / {pp_d} : ℚ)) ∧")
        lines.append(f"    (((1 / 3 : ℚ) * ({m19m_n} / {m19m_d} : ℚ) + (1 / 3 : ℚ) * ({m19m_n} / {m19m_d} : ℚ) + (1 / 3 : ℚ) * ({m19m_n} / {m19m_d} : ℚ) + 1 * ({m12m_n} / {m12m_d} : ℚ)) / 3 = ({pm_n} / {pm_d} : ℚ)) ∧")
        lines.append(f"    ((({pp_n} / {pp_d} : ℚ) - (-4386 / 10000 : ℚ)) / (({lam.numerator} / {lam.denominator} : ℚ) * ({nf_n} / {nf_d} : ℚ)) = ({lo_n} / {lo_d} : ℚ)) ∧")
        lines.append(f"    (((-4386 / 10000 : ℚ) - ({pm_n} / {pm_d} : ℚ)) / (({lam.numerator} / {lam.denominator} : ℚ) * ({nf_n} / {nf_d} : ℚ)) = ({hi_n} / {hi_d} : ℚ)) := by")
        lines.append("  norm_num")
        lines.append("")

        # Full parametric thermodynamic enclosure theorem via Theorem C1!
        lines.append(f"/-- Parametric `N → ∞` thermodynamic enclosure for `{obs_name}` via `observable_enclosure_of_tilted_bounds`. -/")
        lines.append(f"theorem {obs_name}_enclosure_parametric {{D : ℕ}}")
        lines.append("    (H_N S_O : Matrix (Fin D) (Fin D) ℝ) (N e_UB : ℝ) (hN : 0 < N)")
        lines.append(f"    (hPosPlus : (H_N + ({lam.numerator} / {lam.denominator} : ℝ) • S_O - (N * ({pp_n} / {pp_d} : ℝ)) • (1 : Matrix (Fin D) (Fin D) ℝ)).PosSemidef)")
        lines.append(f"    (hPosMinus : (H_N - ({lam.numerator} / {lam.denominator} : ℝ) • S_O - (N * ({pm_n} / {pm_d} : ℝ)) • (1 : Matrix (Fin D) (Fin D) ℝ)).PosSemidef)")
        lines.append("    (ψ : Fin D → ℂ) (hψ : ψ ≠ 0)")
        lines.append("    (hEnergyUB : expPerSite H_N N ψ ≤ e_UB) :")
        lines.append(f"    (({pp_n} / {pp_d} : ℝ) - e_UB) / ({lam.numerator} / {lam.denominator} : ℝ) ≤ expPerSite S_O N ψ ∧")
        lines.append(f"    expPerSite S_O N ψ ≤ (e_UB - ({pm_n} / {pm_d} : ℝ)) / ({lam.numerator} / {lam.denominator} : ℝ) := by")
        lines.append(f"  exact observable_enclosure_of_tilted_bounds H_N S_O N ({lam.numerator} / {lam.denominator}) ({lam.numerator} / {lam.denominator})")
        lines.append(f"    ({pp_n} / {pp_d}) ({pm_n} / {pm_d}) e_UB hN (by norm_num) (by norm_num)")
        lines.append("    hPosPlus hPosMinus ψ hψ hEnergyUB")
        lines.append("")

    lines.append("end MaxwellLean.SpinLiquid")
    lines.append("")
    out_p = LEAN_DIR / "ObservableCert.lean"
    out_p.write_text("\n".join(lines), encoding="utf-8")
    print(f"Wrote {out_p} ({len(lines)} lines)")


def export_kagome21_lean(cfgs: Dict, rep: Dict) -> Path:
    c = cfgs["kagome_21_12"]
    r12 = rep["kagome_12_star"]
    r21 = rep["kagome_21_trihex"]

    k21, k12 = make_kagome_trihex21(), make_kagome_star12()
    t21 = generate_cluster_operators(k21, **c["op_config_21"])
    t12 = generate_cluster_operators(k12, **c["op_config_12"])
    sys_mc = build_multi_cluster_zero_sum_system([k21, k12], [t21, t12])
    x_hat = [Fraction(n, d) for n, d in c["x_hat"]]
    Q_C, Q_x, C_sp, x_int, b_int = _clear_system_ints(sys_mc.C, sys_mc.b, x_hat)

    m21_n, m21_d = r21["mu_hat"]
    m12_n, m12_d = r12["mu_hat"]
    e_n, e_d = c["e_LB"]
    assert Fraction(m21_n, m21_d) == Fraction(*c["mu21_hat"])
    assert Fraction(m12_n, m12_d) == Fraction(*c["mu12_hat"])
    assert (Fraction(1, 2) * Fraction(m21_n, m21_d) + Fraction(1, 2) * Fraction(m21_n, m21_d) + Fraction(m12_n, m12_d)) / 3 == Fraction(e_n, e_d)

    expr21, tot21 = _dim_complete_expr(r21["blocks"])
    expr12, tot12 = _dim_complete_expr(r12["blocks"])
    assert tot21 == r21["dim_sz_total"] == 352716
    assert tot12 == r12["dim_sz_total"] == 924

    block_entries = [("kagome_12_star", b) for b in r12["blocks"]] + [("kagome_21_trihex", b) for b in r21["blocks"]]

    lines: List[str] = []
    lines.append("import MaxwellLean.SpinLiquid.PosDefCert")
    lines.append("import MaxwellLean.SpinLiquid.SpinAlgebra")
    lines.append("import MaxwellLean.SpinLiquid.TilingZeroSum")
    lines.append("")
    lines.append("set_option linter.style.longLine false")
    lines.append("")
    lines.append("/-!")
    lines.append(f"# Wave 2 Tier A+ Bit-Exact Certificate: 2D Kagome KHAF (`kagome_21_trihex + kagome_12_star`, `e_0 ≥ {e_n}/{e_d} = {e_n/e_d:.6f} J`)")
    lines.append("")
    lines.append("Coupled 21-site `D_3` Tri-Hex (`dim(S^z=1/2) = 352,716`, 2 physical orientations) +")
    lines.append("12-site `D_6` Star (`dim(S^z=0) = 924`, 1 physical orientation) on the 2D Kagome lattice (`m_uc = 3`,")
    lines.append(f"`C` shape `{len(sys_mc.C)} × {len(sys_mc.C[0])}`, `{c['n_free']}` free zero-sum variables).")
    lines.append("")
    lines.append("## Transparent Tier A+ Trusted Computing Base (TCB)")
    lines.append("- **Pure Lean 4.36.0 Kernel (`0 sorry`, `0 custom axioms`, `0 native_decide`):**")
    lines.append(f"  - Exact dihedral sector completeness `kagome21_d3_dim_complete` (`{tot21:,}`) and `kagome12_d6_dim_complete` (`{tot12:,}`): empty axiom set `∅`.")
    lines.append(f"  - Exact cleared-integer sparse zero-sum & bare-bond recovery `kagome21_12_zeroSum_exact` (`{len(sys_mc.C)} × {len(sys_mc.C[0])}`, `0` defect over `ℚ`): `[propext]`.")
    lines.append("  - Exact `Fin 3` physical orientation-weight identity (`w = ![1/2, 1/2, 1]`), record comparison (`kagome21_12_weight_and_record`),")
    lines.append("    and `N → ∞` periodic Bravais tiling theorem (`kagome21_12_bitexact_thermodynamic_lower_bound`): strictly standard `[propext, Classical.choice, Quot.sound]`.")
    lines.append("- **External Bit-Exact Zero-Float `__int128` Cholesky–Gershgorin Certification (ZERO Krylov Trust):**")
    lines.append("  - All 6 `D_6` blocks of `kagome_12_star` (`H_12 ≥ -1/10000 I`, `sb=10`, `int32`) and all 3 `D_3` blocks of")
    lines.append("    `kagome_21_trihex` (`H_21 ≥ -13537/10000 I`, max `d = 117,572`, `sb=11..12`, `int32`) passed with strict `δ = 0`,")
    lines.append("    `non_orth_2d = 0`, `>= 32` bits `__int128` headroom, and bit-for-bit pure-Python arbitrary-precision `int` row audits")
    lines.append("    (full metadata in `spin_liquid_gpu/v2/bitexact_v2_report.json`).")
    lines.append("")
    lines.extend(_format_block_digest_table(block_entries))
    lines.append("-/")
    lines.append("")
    lines.append("namespace MaxwellLean.SpinLiquid")
    lines.append("")
    lines.append("open Matrix BigOperators Finset")
    lines.append("open scoped ComplexOrder")
    lines.append("")
    lines.append("set_option linter.style.longLine false")
    lines.append("")
    lines.append(f"def kagome21_12_eLB : ℚ := ({e_n} / {e_d} : ℚ)")
    lines.append(f"def kagome21_12_mu21Hat : ℚ := ({m21_n} / {m21_d} : ℚ)")
    lines.append(f"def kagome21_12_mu12Hat : ℚ := ({m12_n} / {m12_d} : ℚ)")
    lines.append("")
    _emit_block_digests_def(lines, "kagome21_12_blockDigests", block_entries)
    _emit_sparse_zero_sum(lines, "kagome21_12", Q_C, Q_x, C_sp, x_int, b_int, heartbeats=24000000)

    lines.append("/-- Exact zero-sqrt `S^z = 1/2 × D_3` sector dimension completeness for `kagome_21_trihex` (`∅` axioms). -/")
    lines.append(f"theorem kagome21_d3_dim_complete : {expr21} = {tot21} := by")
    lines.append("  decide")
    lines.append("")
    lines.append("/-- Exact zero-sqrt `S^z = 0 × D_6` sector dimension completeness for `kagome_12_star` (`∅` axioms). -/")
    lines.append(f"theorem kagome12_d6_dim_complete : {expr12} = {tot12} := by")
    lines.append("  decide")
    lines.append("")
    lines.append("/-- Exact physical `Fin 3` orientation-weight identity (`2 × D_3` orientations at `1/2` + `1 × D_6` star at `1`)")
    lines.append("and strict improvement over Bright Burrow (`-11297/25000`) and v1 `kagome_19 + 12` (`-847/1875`). -/")
    lines.append("theorem kagome21_12_weight_and_record :")
    lines.append(f"    (((1 / 2 : ℚ) * ({m21_n} / {m21_d} : ℚ) + (1 / 2 : ℚ) * ({m21_n} / {m21_d} : ℚ) + 1 * ({m12_n} / {m12_d} : ℚ)) / 3 = ({e_n} / {e_d} : ℚ)) ∧")
    lines.append(f"    (-11297 / 25000 : ℚ) < ({e_n} / {e_d} : ℚ) ∧")
    lines.append(f"    (-847 / 1875 : ℚ) < ({e_n} / {e_d} : ℚ) := by")
    lines.append("  norm_num")
    lines.append("")
    lines.append(f"/-- **Thermodynamic-Limit Lower Bound (`e_0 ≥ {e_n}/{e_d} = {e_n/e_d:.6f} J`) for 2D Kagome KHAF (`kagome_21_trihex + kagome_12_star`)**")
    lines.append("")
    lines.append("Explicit physical `Fin 3` orientation weights `w = ![1/2, 1/2, 1]` over `m_uc = 3` sites/cell.")
    lines.append("Local positivity hypotheses `hLoc21` and `hLoc12` are certified externally across all `3 + 6 = 9`")
    lines.append("zero-sqrt dihedral blocks by strict `δ = 0` `__int128` Cholesky–Gershgorin (`spin_liquid_gpu/v2/bitexact_v2_report.json`). -/")
    lines.append("theorem kagome21_12_bitexact_thermodynamic_lower_bound")
    lines.append("    (L1 L2 : ℕ) (hL1 : L1 ≥ 6) (hL2 : L2 ≥ 6)")
    lines.append("    (H_21 : Matrix (Fin (2 ^ 21)) (Fin (2 ^ 21)) ℝ)")
    lines.append("    (H_12 : Matrix (Fin (2 ^ 12)) (Fin (2 ^ 12)) ℝ)")
    lines.append(f"    (hLoc21 : (H_21 - ({m21_n} / {m21_d} : ℝ) •")
    lines.append("      (1 : Matrix (Fin (2 ^ 21)) (Fin (2 ^ 21)) ℝ)).PosSemidef)")
    lines.append(f"    (hLoc12 : (H_12 - ({m12_n} / {m12_d} : ℝ) •")
    lines.append("      (1 : Matrix (Fin (2 ^ 12)) (Fin (2 ^ 12)) ℝ)).PosSemidef)")
    lines.append("    (emb21 : (Fin L1 × Fin L2) → Fin 2 → Fin 21 → Fin (3 * L1 * L2))")
    lines.append("    (emb12 : (Fin L1 × Fin L2) → Fin 12 → Fin (3 * L1 * L2))")
    lines.append("    (hEmb21Inj : ∀ u o, Function.Injective (emb21 u o))")
    lines.append("    (hEmb12Inj : ∀ u, Function.Injective (emb12 u))")
    lines.append("    {ιG : Type*} (G : Finset ιG)")
    lines.append("    (Z : ιG → Matrix (Fin (2 ^ (3 * L1 * L2))) (Fin (2 ^ (3 * L1 * L2))) ℝ)")
    lines.append("    (H_N : Matrix (Fin (2 ^ (3 * L1 * L2))) (Fin (2 ^ (3 * L1 * L2))) ℝ)")
    lines.append("    (hDecomp : H_N =")
    lines.append("      (∑ p : (Fin L1 × Fin L2) × Fin 3,")
    lines.append("        (match p.2 with")
    lines.append("          | ⟨0, _⟩ => (1 / 2 : ℝ) • embedOp (emb21 p.1 0) H_21")
    lines.append("          | ⟨1, _⟩ => (1 / 2 : ℝ) • embedOp (emb21 p.1 1) H_21")
    lines.append("          | ⟨2, _⟩ => (1 : ℝ) • embedOp (emb12 p.1) H_12)) + ∑ g ∈ G, Z g)")
    lines.append("    (hZeroSum : ∑ g ∈ G, Z g = 0)")
    lines.append("    (ψ : Fin (2 ^ (3 * L1 * L2)) → ℂ) (hψ : ψ ≠ 0) :")
    lines.append("    ((star ψ ⬝ᵥ ((H_N.map (Complex.ofReal : ℝ → ℂ)) *ᵥ ψ)).re) /")
    lines.append(f"      (((3 * L1 * L2 : ℕ) : ℝ) * complexNormSq ψ) ≥ ({e_n} / {e_d} : ℝ) := by")
    lines.append("  let nCl : Fin 3 → ℕ := ![21, 21, 12]")
    lines.append("  let wCl : Fin 3 → ℝ := ![(1 / 2 : ℝ), (1 / 2 : ℝ), (1 : ℝ)]")
    lines.append(f"  let muCl : Fin 3 → ℝ := ![({m21_n} / {m21_d} : ℝ), ({m21_n} / {m21_d} : ℝ), ({m12_n} / {m12_d} : ℝ)]")
    lines.append("  let HCl : (α : Fin 3) → Matrix (Fin (2 ^ nCl α)) (Fin (2 ^ nCl α)) ℝ")
    lines.append("    | ⟨0, _⟩ => H_21")
    lines.append("    | ⟨1, _⟩ => H_21")
    lines.append("    | ⟨2, _⟩ => H_12")
    lines.append("  let hLocCl : ∀ α : Fin 3, (HCl α - muCl α • (1 : Matrix (Fin (2 ^ nCl α)) (Fin (2 ^ nCl α)) ℝ)).PosSemidef")
    lines.append("    | ⟨0, _⟩ => hLoc21")
    lines.append("    | ⟨1, _⟩ => hLoc21")
    lines.append("    | ⟨2, _⟩ => hLoc12")
    lines.append("  let embCl : (Fin L1 × Fin L2) → (α : Fin 3) → Fin (nCl α) → Fin (3 * L1 * L2)")
    lines.append("    | u, ⟨0, _⟩ => emb21 u 0")
    lines.append("    | u, ⟨1, _⟩ => emb21 u 1")
    lines.append("    | u, ⟨2, _⟩ => emb12 u")
    lines.append("  have hEmbCl : ∀ u α, Function.Injective (embCl u α) := by")
    lines.append("    intro u α; fin_cases α")
    lines.append("    · exact hEmb21Inj u 0")
    lines.append("    · exact hEmb21Inj u 1")
    lines.append("    · exact hEmb12Inj u")
    lines.append("  have hDecomp' : H_N = (∑ p : (Fin L1 × Fin L2) × Fin 3, wCl p.2 • embedOp (embCl p.1 p.2) (HCl p.2)) + ∑ g ∈ G, Z g := by")
    lines.append("    rw [hDecomp]")
    lines.append("    congr 1")
    lines.append("    apply Finset.sum_congr rfl")
    lines.append("    intro p _")
    lines.append("    rcases p with ⟨u, α⟩")
    lines.append("    fin_cases α <;> rfl")
    lines.append("  have h1 := periodic_bravais_tiling_lower_bound 3 L1 L2 3")
    lines.append("    (by omega) (by omega) (by omega)")
    lines.append("    nCl wCl muCl (fun α => by fin_cases α <;> norm_num [wCl])")
    lines.append("    HCl hLocCl embCl hEmbCl G Z H_N hDecomp' hZeroSum ψ hψ")
    lines.append(f"  have hEq : (∑ α : Fin 3, wCl α * muCl α) / ((3 : ℕ) : ℝ) = ({e_n} / {e_d} : ℝ) := by")
    lines.append("    simp [Fin.sum_univ_three, wCl, muCl]")
    lines.append("    norm_num")
    lines.append("  rw [hEq] at h1")
    lines.append("  exact h1")
    lines.append("")
    lines.append("end MaxwellLean.SpinLiquid")
    lines.append("")

    out_p = LEAN_DIR / "Kagome21Cert.lean"
    out_p.write_text("\n".join(lines), encoding="utf-8")
    print(f"Wrote {out_p} ({len(lines)} lines)")
    return out_p


def export_square21_lean(cfgs: Dict, rep: Dict) -> Path:
    c = cfgs["square_21_octagon"]
    r = rep["square_21_octagon"]

    cl = make_square_octagon21()
    t = generate_cluster_operators(cl, **c["op_config"])
    sys21 = build_zero_sum_system(cl, t)
    x_hat = [Fraction(n, d) for n, d in c["x_hat"]]
    Q_C, Q_x, C_sp, x_int, b_int = _clear_system_ints(sys21.C, sys21.b, x_hat)

    e_n, e_d = r["mu_hat"]
    assert [e_n, e_d] == c["e_LB"] == c["mu_hat"]
    expr, tot = _dim_complete_expr(r["blocks"])
    assert tot == r["dim_sz_total"] == 352716
    block_entries = [("square_21_octagon", b) for b in r["blocks"]]

    lines: List[str] = []
    lines.append("import MaxwellLean.SpinLiquid.PosDefCert")
    lines.append("import MaxwellLean.SpinLiquid.SpinAlgebra")
    lines.append("import MaxwellLean.SpinLiquid.TilingZeroSum")
    lines.append("")
    lines.append("set_option linter.style.longLine false")
    lines.append("")
    lines.append("/-!")
    lines.append(f"# Wave 2 Tier A+ Bit-Exact Certificate: 2D Square J1-J2 at J2/J1 = 1/2 (`square_21_octagon`, `e_0 ≥ {e_n}/{e_d} = {e_n/e_d:.6f} J_1`)")
    lines.append("")
    lines.append("21-site `D_4` Octagon cluster (`dim(S^z=1/2) = 352,716`, 1 physical orientation, `m_uc = 1`,")
    lines.append(f"`C` shape `{len(sys21.C)} × {len(sys21.C[0])}`, `{c['n_free']}` free zero-sum variables).")
    lines.append("Surpasses our v1 bit-exact 18-site Diamond (`-1277/2500 = -0.510800 J_1`) and `QMBCertify`'s finite")
    lines.append("`10×10` PBC floating-point SDP (`-0.5108 J_1`) by `+0.002100 J_1` in the rigorous `N → ∞` thermodynamic limit.")
    lines.append("")
    lines.append("## Transparent Tier A+ Trusted Computing Base (TCB)")
    lines.append("- **Pure Lean 4.36.0 Kernel (`0 sorry`, `0 custom axioms`, `0 native_decide`):**")
    lines.append(f"  - Exact `D_4` sector completeness `square21_v2_d4_dim_complete` (`{tot:,}`): empty axiom set `∅`.")
    lines.append(f"  - Exact cleared-integer sparse zero-sum & bare-bond recovery `square21_v2_zeroSum_exact` (`{len(sys21.C)} × {len(sys21.C[0])}`, `0` defect over `ℚ`): `[propext]`.")
    lines.append("  - Exact record comparison (`square21_v2_beats_square18_and_qmbcertify`) and `N → ∞` periodic Bravais tiling theorem")
    lines.append("    (`square21_v2_bitexact_thermodynamic_lower_bound`, explicit `Fin 1`, `w = ![1]`): strictly standard `[propext, Classical.choice, Quot.sound]`.")
    lines.append("- **External Bit-Exact Zero-Float `__int128` Cholesky–Gershgorin Certification (ZERO Krylov Trust):**")
    lines.append("  - All 5 zero-sqrt `D_4` blocks (`A1, A2, B1, B2, E`, max `d = 88,116`, `sb = 12`, `int64`) certified strict `δ = 0`,")
    lines.append("    `non_orth_2d = 0`, `>= 31` bits `__int128` headroom, and bit-for-bit pure-Python arbitrary-precision `int` row audits")
    lines.append("    (full metadata in `spin_liquid_gpu/v2/bitexact_v2_report.json`).")
    lines.append("")
    lines.extend(_format_block_digest_table(block_entries))
    lines.append("-/")
    lines.append("")
    lines.append("namespace MaxwellLean.SpinLiquid")
    lines.append("")
    lines.append("open Matrix BigOperators Finset")
    lines.append("open scoped ComplexOrder")
    lines.append("")
    lines.append("set_option linter.style.longLine false")
    lines.append("")
    lines.append(f"def square21_v2_eLB : ℚ := ({e_n} / {e_d} : ℚ)")
    lines.append(f"def square21_v2_muHat : ℚ := ({e_n} / {e_d} : ℚ)")
    lines.append("")
    _emit_block_digests_def(lines, "square21_v2_blockDigests", block_entries)
    _emit_sparse_zero_sum(lines, "square21_v2", Q_C, Q_x, C_sp, x_int, b_int, heartbeats=16000000)

    lines.append("/-- Exact zero-sqrt `S^z = 1/2 × D_4` sector dimension completeness for `square_21_octagon` (`∅` axioms). -/")
    lines.append(f"theorem square21_v2_d4_dim_complete : {expr} = {tot} := by")
    lines.append("  decide")
    lines.append("")
    lines.append("/-- Exact rational proof that `square_21_octagon` beats `square_18_diamond` (`-1277/2500`) and published `3×3` (`-548588/1000000`). -/")
    lines.append("theorem square21_v2_beats_square18_and_qmbcertify :")
    lines.append(f"    (-548588 / 1000000 : ℚ) < (-1277 / 2500 : ℚ) ∧ (-1277 / 2500 : ℚ) < ({e_n} / {e_d} : ℚ) ∧")
    lines.append(f"    ((1 : ℚ) * ({e_n} / {e_d} : ℚ) / 1 = ({e_n} / {e_d} : ℚ)) := by")
    lines.append("  norm_num")
    lines.append("")
    lines.append(f"/-- **Thermodynamic-Limit Lower Bound (`e_0 ≥ {e_n}/{e_d} = {e_n/e_d:.6f} J_1`) for 2D Square `J1-J2` at `J2/J1 = 1/2`**")
    lines.append("")
    lines.append("Explicit physical `Fin 1` orientation weight `w = ![1]` over `m_uc = 1` site/cell.")
    lines.append("Local positivity `hLoc` is certified externally across all 5 zero-sqrt `D_4` blocks (`dim_sum = 352,716`)")
    lines.append("by strict `δ = 0` `__int128` Cholesky–Gershgorin (`spin_liquid_gpu/v2/bitexact_v2_report.json`). -/")
    lines.append("theorem square21_v2_bitexact_thermodynamic_lower_bound")
    lines.append("    (L1 L2 : ℕ) (hL1 : L1 ≥ 6) (hL2 : L2 ≥ 6)")
    lines.append("    (H_21 : Matrix (Fin (2 ^ 21)) (Fin (2 ^ 21)) ℝ)")
    lines.append(f"    (hLoc : (H_21 - ({e_n} / {e_d} : ℝ) •")
    lines.append("      (1 : Matrix (Fin (2 ^ 21)) (Fin (2 ^ 21)) ℝ)).PosSemidef)")
    lines.append("    (emb : (Fin L1 × Fin L2) → Fin 21 → Fin (1 * L1 * L2))")
    lines.append("    (hEmbInj : ∀ u, Function.Injective (emb u))")
    lines.append("    {ιG : Type*} (G : Finset ιG)")
    lines.append("    (Z : ιG → Matrix (Fin (2 ^ (1 * L1 * L2))) (Fin (2 ^ (1 * L1 * L2))) ℝ)")
    lines.append("    (H_N : Matrix (Fin (2 ^ (1 * L1 * L2))) (Fin (2 ^ (1 * L1 * L2))) ℝ)")
    lines.append("    (hDecomp : H_N =")
    lines.append("      (∑ p : (Fin L1 × Fin L2) × Fin 1, (1 : ℝ) • embedOp (emb p.1) H_21) + ∑ g ∈ G, Z g)")
    lines.append("    (hZeroSum : ∑ g ∈ G, Z g = 0)")
    lines.append("    (ψ : Fin (2 ^ (1 * L1 * L2)) → ℂ) (hψ : ψ ≠ 0) :")
    lines.append("    ((star ψ ⬝ᵥ ((H_N.map (Complex.ofReal : ℝ → ℂ)) *ᵥ ψ)).re) /")
    lines.append(f"      (((1 * L1 * L2 : ℕ) : ℝ) * complexNormSq ψ) ≥ ({e_n} / {e_d} : ℝ) := by")
    lines.append("  let wCl : Fin 1 → ℝ := ![(1 : ℝ)]")
    lines.append(f"  let muCl : Fin 1 → ℝ := ![({e_n} / {e_d} : ℝ)]")
    lines.append("  have hDecomp' : H_N = (∑ p : (Fin L1 × Fin L2) × Fin 1, wCl p.2 • embedOp (emb p.1) H_21) + ∑ g ∈ G, Z g := by")
    lines.append("    rw [hDecomp]")
    lines.append("    congr 1")
    lines.append("    apply Finset.sum_congr rfl")
    lines.append("    intro p _; rcases p with ⟨u, α⟩; fin_cases α; rfl")
    lines.append("  have h1 := periodic_bravais_tiling_lower_bound 1 L1 L2 1")
    lines.append("    (by omega) (by omega) (by omega)")
    lines.append("    (fun _ => 21) wCl muCl (fun α => by fin_cases α; norm_num [wCl])")
    lines.append("    (fun _ => H_21) (fun α => by fin_cases α; exact hLoc)")
    lines.append("    (fun u _ => emb u) (fun u _ => hEmbInj u)")
    lines.append("    G Z H_N hDecomp' hZeroSum ψ hψ")
    lines.append(f"  have hEq : (∑ α : Fin 1, wCl α * muCl α) / ((1 : ℕ) : ℝ) = ({e_n} / {e_d} : ℝ) := by")
    lines.append("    simp [wCl, muCl]")
    lines.append("  rw [hEq] at h1")
    lines.append("  exact h1")
    lines.append("")
    lines.append("end MaxwellLean.SpinLiquid")
    lines.append("")

    out_p = LEAN_DIR / "Square21Cert.lean"
    out_p.write_text("\n".join(lines), encoding="utf-8")
    print(f"Wrote {out_p} ({len(lines)} lines)")
    return out_p


def export_triangular21_lean(cfgs: Dict, rep: Dict) -> Path:
    tri_cfgs = cfgs["tri_21_tri"]
    tri_reps = rep["tri_21_tri"]

    labels = ["0.000", "0.100", "0.125"]
    first_blocks = tri_reps[labels[0]]["blocks"]
    expr21, tot21 = _dim_complete_expr(first_blocks)
    assert tot21 == 352716

    all_block_entries: List[Tuple[str, Dict]] = []
    for lbl in labels:
        for b in tri_reps[lbl]["blocks"]:
            all_block_entries.append((f"tri_21_tri_J2_{lbl}", b))

    lines: List[str] = []
    lines.append("import MaxwellLean.SpinLiquid.PosDefCert")
    lines.append("import MaxwellLean.SpinLiquid.SpinAlgebra")
    lines.append("import MaxwellLean.SpinLiquid.TilingZeroSum")
    lines.append("")
    lines.append("set_option linter.style.longLine false")
    lines.append("")
    lines.append("/-!")
    lines.append("# Wave 2 Tier A+ Bit-Exact Certificate: 2D Triangular J1-J2 (`tri_21_tri`, `J2/J1 ∈ {0, 1/10, 1/8}`)")
    lines.append("")
    lines.append("21-site `D_3` Triangle cluster (`dim(S^z=1/2) = 352,716`, 2 physical orientations, `m_uc = 1`,")
    lines.append("`C` shape `393 × 370`, `322` free zero-sum variables) certified at three `J2/J1` points:")
    lines.append("- `J2/J1 = 0` (`0/1`): `e_0 ≥ -1443/2500 = -0.577200 J_1`")
    lines.append("- `J2/J1 = 1/10` (`0.100`): `e_0 ≥ -2707/5000 = -0.541400 J_1`")
    lines.append("- `J2/J1 = 1/8` (`0.125`): `e_0 ≥ -2681/5000 = -0.536200 J_1`")
    lines.append("")
    lines.append("*(Geometric note: `tri_21_tri` has `D_3` symmetry with 2 orientations, so it serves as an independent")
    lines.append("21-site `d_max = 117,572` bit-exact `__int128` certificate family complementing the compact 19-site `D_6`")
    lines.append("hexagon `TriangularJ1J2Cert.lean`.)*")
    lines.append("")
    lines.append("## Transparent Tier A+ Trusted Computing Base (TCB)")
    lines.append("- **Pure Lean 4.36.0 Kernel (`0 sorry`, `0 custom axioms`, `0 native_decide`):**")
    lines.append(f"  - Exact `D_3` sector completeness `tri21_d3_dim_complete` (`{tot21:,}`): empty axiom set `∅`.")
    lines.append("  - Exact cleared-integer sparse zero-sum & bare-bond recovery `tri21_J2_*_zeroSum_exact` (`393 × 370`, `0` defect over `ℚ`): `[propext]`.")
    lines.append("  - Explicit `Fin 2` physical orientation weights (`w = ![1/2, 1/2]`) and `N → ∞` periodic Bravais tiling theorems:")
    lines.append("    strictly standard `[propext, Classical.choice, Quot.sound]`.")
    lines.append("- **External Bit-Exact Zero-Float `__int128` Cholesky–Gershgorin Certification (ZERO Krylov Trust):**")
    lines.append("  - All `3 × 3 = 9` zero-sqrt `D_3` blocks (max `d = 117,572`, `sb = 13`, `int32`) certified strict `δ = 0`,")
    lines.append("    `non_orth_2d = 0`, `>= 33` bits `__int128` headroom, and bit-for-bit pure-Python arbitrary-precision `int` row audits")
    lines.append("    (full metadata in `spin_liquid_gpu/v2/bitexact_v2_report.json`).")
    lines.append("")
    lines.extend(_format_block_digest_table(all_block_entries))
    lines.append("-/")
    lines.append("")
    lines.append("namespace MaxwellLean.SpinLiquid")
    lines.append("")
    lines.append("open Matrix BigOperators Finset")
    lines.append("open scoped ComplexOrder")
    lines.append("")
    lines.append("set_option linter.style.longLine false")
    lines.append("")
    _emit_block_digests_def(lines, "tri21_blockDigests", all_block_entries)

    lines.append("/-- Exact zero-sqrt `S^z = 1/2 × D_3` sector dimension completeness for `tri_21_tri` (`∅` axioms). -/")
    lines.append(f"theorem tri21_d3_dim_complete : {expr21} = {tot21} := by")
    lines.append("  decide")
    lines.append("")

    for lbl in labels:
        c = tri_cfgs[lbl]
        r = tri_reps[lbl]
        tag = lbl.replace(".", "_")
        J2 = Fraction(*c["J2"])
        e_n, e_d = r["mu_hat"]
        assert [e_n, e_d] == c["e_LB"] == c["mu_hat"]

        cl = make_tri_tri21(J2)
        t = generate_cluster_operators(
            cl, include_all_2body=True, max_2body_dist2=16,
            include_dimer2_nn_nnn=True, max_dimer2_sep2=12,
            include_ring4=True, include_ring6=True, include_dimer3_hex=True,
        )
        sys21 = build_zero_sum_system(cl, t)
        x_hat = [Fraction(n, d) for n, d in c["x_hat"]]
        Q_C, Q_x, C_sp, x_int, b_int = _clear_system_ints(sys21.C, sys21.b, x_hat)

        prefix = f"tri21_J2_{tag}"
        lines.append(f"/-! ### `tri_21_tri` at `J2/J1 = {J2.numerator}/{J2.denominator}` (`e_0 ≥ {e_n}/{e_d} = {e_n/e_d:.6f} J_1`) -/")
        lines.append("")
        lines.append(f"def {prefix}_J2 : ℚ := ({J2.numerator} / {J2.denominator} : ℚ)")
        lines.append(f"def {prefix}_eLB : ℚ := ({e_n} / {e_d} : ℚ)")
        lines.append(f"def {prefix}_muHat : ℚ := ({e_n} / {e_d} : ℚ)")
        _emit_sparse_zero_sum(lines, prefix, Q_C, Q_x, C_sp, x_int, b_int, heartbeats=24000000)

        lines.append(f"/-- Exact physical `Fin 2` orientation-weight identity (`2 × D_3` orientations at `1/2`) for `J2/J1 = {J2}`. -/")
        lines.append(f"theorem {prefix}_weight_identity :")
        lines.append(f"    (((1 / 2 : ℚ) * ({e_n} / {e_d} : ℚ) + (1 / 2 : ℚ) * ({e_n} / {e_d} : ℚ)) / 1 = ({e_n} / {e_d} : ℚ)) := by")
        lines.append("  norm_num")
        lines.append("")
        lines.append(f"/-- Thermodynamic-limit lower bound for 2D Triangular `J1-J2` at `J2/J1 = {J2}` (`e_0 ≥ {e_n}/{e_d} = {e_n/e_d:.6f} J_1`).")
        lines.append("Explicit physical `Fin 2` orientation weights `w = ![1/2, 1/2]` over `m_uc = 1` site/cell.")
        lines.append("Local positivity `hLoc` is certified externally across all 3 zero-sqrt `D_3` blocks (`dim_sum = 352,716`)")
        lines.append("by strict `δ = 0` `__int128` Cholesky–Gershgorin (`spin_liquid_gpu/v2/bitexact_v2_report.json`). -/")
        lines.append(f"theorem {prefix}_bitexact_thermodynamic_lower_bound")
        lines.append("    (L1 L2 : ℕ) (hL1 : L1 ≥ 6) (hL2 : L2 ≥ 6)")
        lines.append("    (H_21 : Matrix (Fin (2 ^ 21)) (Fin (2 ^ 21)) ℝ)")
        lines.append(f"    (hLoc : (H_21 - ({e_n} / {e_d} : ℝ) •")
        lines.append("      (1 : Matrix (Fin (2 ^ 21)) (Fin (2 ^ 21)) ℝ)).PosSemidef)")
        lines.append("    (emb : (Fin L1 × Fin L2) → Fin 2 → Fin 21 → Fin (1 * L1 * L2))")
        lines.append("    (hEmbInj : ∀ u o, Function.Injective (emb u o))")
        lines.append("    {ιG : Type*} (G : Finset ιG)")
        lines.append("    (Z : ιG → Matrix (Fin (2 ^ (1 * L1 * L2))) (Fin (2 ^ (1 * L1 * L2))) ℝ)")
        lines.append("    (H_N : Matrix (Fin (2 ^ (1 * L1 * L2))) (Fin (2 ^ (1 * L1 * L2))) ℝ)")
        lines.append("    (hDecomp : H_N =")
        lines.append("      (∑ p : (Fin L1 × Fin L2) × Fin 2, (1 / 2 : ℝ) • embedOp (emb p.1 p.2) H_21) + ∑ g ∈ G, Z g)")
        lines.append("    (hZeroSum : ∑ g ∈ G, Z g = 0)")
        lines.append("    (ψ : Fin (2 ^ (1 * L1 * L2)) → ℂ) (hψ : ψ ≠ 0) :")
        lines.append("    ((star ψ ⬝ᵥ ((H_N.map (Complex.ofReal : ℝ → ℂ)) *ᵥ ψ)).re) /")
        lines.append(f"      (((1 * L1 * L2 : ℕ) : ℝ) * complexNormSq ψ) ≥ ({e_n} / {e_d} : ℝ) := by")
        lines.append("  let wCl : Fin 2 → ℝ := ![(1 / 2 : ℝ), (1 / 2 : ℝ)]")
        lines.append(f"  let muCl : Fin 2 → ℝ := ![({e_n} / {e_d} : ℝ), ({e_n} / {e_d} : ℝ)]")
        lines.append("  have hDecomp' : H_N = (∑ p : (Fin L1 × Fin L2) × Fin 2, wCl p.2 • embedOp (emb p.1 p.2) H_21) + ∑ g ∈ G, Z g := by")
        lines.append("    rw [hDecomp]")
        lines.append("    congr 1")
        lines.append("    apply Finset.sum_congr rfl")
        lines.append("    intro p _; rcases p with ⟨u, α⟩; fin_cases α <;> rfl")
        lines.append("  have h1 := periodic_bravais_tiling_lower_bound 1 L1 L2 2")
        lines.append("    (by omega) (by omega) (by omega)")
        lines.append("    (fun _ => 21) wCl muCl (fun α => by fin_cases α <;> norm_num [wCl])")
        lines.append("    (fun _ => H_21) (fun α => by fin_cases α <;> exact hLoc)")
        lines.append("    emb hEmbInj G Z H_N hDecomp' hZeroSum ψ hψ")
        lines.append(f"  have hEq : (∑ α : Fin 2, wCl α * muCl α) / ((1 : ℕ) : ℝ) = ({e_n} / {e_d} : ℝ) := by")
        lines.append("    simp [Fin.sum_univ_two, wCl, muCl]")
        lines.append("    norm_num")
        lines.append("  rw [hEq] at h1")
        lines.append("  exact h1")
        lines.append("")

    lines.append("end MaxwellLean.SpinLiquid")
    lines.append("")
    out_p = LEAN_DIR / "Triangular21Cert.lean"
    out_p.write_text("\n".join(lines), encoding="utf-8")
    print(f"Wrote {out_p} ({len(lines)} lines)")
    return out_p


def export_kagome24_lean(cfgs: Dict, rep: Dict) -> Path:
    c = cfgs["kagome_24_d6_v2_rich"]
    r = rep["kagome_24_d6_v2_rich"]

    cl = make_kagome_star24_d6()
    t = generate_cluster_operators(cl, **c["op_config"])
    sys24 = build_zero_sum_system(cl, t)
    x_hat = [Fraction(n, d) for n, d in c["x_hat"]]
    Q_C, Q_x, C_sp, x_int, b_int = _clear_system_ints(sys24.C, sys24.b, x_hat)

    mu_n, mu_d = r["mu_hat"]
    e_n, e_d = r["e_LB"]
    assert Fraction(mu_n, mu_d) == Fraction(-5397, 4000)
    assert Fraction(e_n, e_d) == Fraction(-1799, 4000)
    assert Fraction(mu_n, mu_d) / 3 == Fraction(e_n, e_d)

    expr24, tot24 = _dim_complete_expr(r["blocks"])
    assert tot24 == r["dim_sz_total"] == 2704156
    block_entries = [("kagome_24_d6", b) for b in r["blocks"]]

    lines: List[str] = []
    lines.append("import MaxwellLean.SpinLiquid.PosDefCert")
    lines.append("import MaxwellLean.SpinLiquid.SpinAlgebra")
    lines.append("import MaxwellLean.SpinLiquid.TilingZeroSum")
    lines.append("")
    lines.append("set_option linter.style.longLine false")
    lines.append("")
    lines.append("/-!")
    lines.append(f"# FLAGSHIP Wave 2 Tier A+ Bit-Exact Certificate: 2D Kagome KHAF (`kagome_24_d6`, `e_0 ≥ {e_n}/{e_d} = {e_n/e_d:.6f} J`)")
    lines.append("")
    lines.append("Crosses the **`-0.450 J`** pure finite-cluster milestone on the 2D Kagome spin-1/2 Heisenberg antiferromagnet (KHAF)")
    lines.append("by **`+1/4000 = +0.000250 J`** and surpasses Bright Burrow Labs' Dec 2026 bit-exact cluster bound")
    lines.append("(`-11297/25000 = -0.451880 J`) by **`+213/100000 = +0.002130 J`** (`14.5×` our v1 `kagome_19 + 12` margin `+0.000147 J`).")
    lines.append("")
    lines.append("- **Cluster & Symmetry:** 24-site `D_6`-symmetric double-ring star (`kagome_24_d6`, `v2_rich`,")
    lines.append("  1 physical orientation per 3-site unit cell, `m_uc = 3`, `dim(S^z = 0) = 2,704,156`), decomposed into")
    lines.append("  all **12** exact zero-sqrt `D_6 × ℤ_2^flip` diagonal-Gram blocks (8× 1D blocks up to `d = 113,121` and")
    lines.append("  4× 2D blocks up to `d = 225,757`, `non_orth_2d = 0`).")
    lines.append(f"- **Zero-Sum Gauge System:** `C` shape `{len(sys24.C)} × {len(sys24.C[0])}` (`{c['n_free']}` free variables),")
    lines.append("  exact rational `x_hat` (`0` defect over `ℚ`) and exact-`Fraction` periodic-torus tiling verified on")
    lines.append("  `L = 6, 8, 12` (`0` mismatches, exact `e_FM = 1/2 J`).")
    lines.append("")
    lines.append("## Transparent Tier A+ Trusted Computing Base (TCB)")
    lines.append("1. **Pure Lean 4.36.0 Kernel (`0 sorry`, `0 custom axioms`, `0 native_decide`):**")
    lines.append(f"   - `kagome24_v2_d6_z2_dim_complete` (`∑ mult · d = {tot24:,}` across all 12 `D_6 × ℤ_2^flip` blocks): empty axiom set `∅`.")
    lines.append(f"   - `kagome24_v2_zeroSum_exact` (cleared-integer sparse `{len(sys24.C)} × {len(sys24.C[0])}` identity `C * x_hat = b`, `0` defect over `ℚ`): `[propext]`.")
    lines.append("   - `kagome24_v2_shatters_minus_0450` (exact rational hierarchy `-11297/25000 < -847/1875 < -6769/15000 < -9/20 < -1799/4000`")
    lines.append("     and `Fin 1` physical orientation weight identity `(1 * (-5397/4000)) / 3 = -1799/4000`): strictly standard axioms.")
    lines.append("   - `kagome24_v2_bitexact_thermodynamic_lower_bound` (periodic Bravais tiling reduction `L1, L2 ≥ 6`, `N = 3 * L1 * L2`,")
    lines.append("     explicit `Fin 1`, `w = ![1]`): strictly standard `[propext, Classical.choice, Quot.sound]`.")
    lines.append("2. **External Bit-Exact Zero-Float `__int128` Cholesky–Gershgorin Certification (ZERO Krylov Trust):**")
    lines.append("   - The local positivity hypothesis `hLoc24` (`H_24 ≥ -5397/4000 I` on `2^24`, `Q_op = 16`, `Q_x = 131,072`, `Q_0 = 262,144,000`)")
    lines.append("     is certified across ALL **12** `D_6 × ℤ_2^flip` blocks at `shift_bits_L = 13` (`S = 2^26 = 67,108,864`, packed `int32`)")
    lines.append("     with strict `δ = 0`, `>= 30` bits signed `__int128` overflow headroom, and independent pure-Python arbitrary-precision `int`")
    lines.append("     row audits (including `min_margin_row`) on every block (full metadata in `spin_liquid_gpu/v2/bitexact_v2_report.json`).")
    lines.append("")
    lines.extend(_format_block_digest_table(block_entries))
    lines.append("-/")
    lines.append("")
    lines.append("namespace MaxwellLean.SpinLiquid")
    lines.append("")
    lines.append("open Matrix BigOperators Finset")
    lines.append("open scoped ComplexOrder")
    lines.append("")
    lines.append("set_option linter.style.longLine false")
    lines.append("")
    lines.append(f"def kagome24_v2_eLB : ℚ := ({e_n} / {e_d} : ℚ)")
    lines.append(f"def kagome24_v2_mu24Hat : ℚ := ({mu_n} / {mu_d} : ℚ)")
    lines.append("")
    _emit_block_digests_def(lines, "kagome24_v2_blockDigests", block_entries)
    _emit_sparse_zero_sum(lines, "kagome24_v2", Q_C, Q_x, C_sp, x_int, b_int, heartbeats=24000000)

    lines.append("/-- Exact zero-sqrt `S^z = 0 × (D_6 × ℤ_2^flip)` sector dimension completeness across all 12 blocks (`∅` axioms). -/")
    lines.append(f"theorem kagome24_v2_d6_z2_dim_complete : {expr24} = {tot24} := by")
    lines.append("  decide")
    lines.append("")
    lines.append("/-- Exact rational proof that `kagome_24_d6` exceeds `-0.450 J` (`-9/20`), Bright Burrow (`-11297/25000`),")
    lines.append("`kagome_19 + 12` (`-847/1875`), and `kagome_21 + 12` (`-6769/15000`), and satisfies the `m_uc = 3` weight identity. -/")
    lines.append("theorem kagome24_v2_shatters_minus_0450 :")
    lines.append("    (-11297 / 25000 : ℚ) < (-847 / 1875 : ℚ) ∧")
    lines.append("    (-847 / 1875 : ℚ) < (-6769 / 15000 : ℚ) ∧")
    lines.append("    (-6769 / 15000 : ℚ) < (-9 / 20 : ℚ) ∧")
    lines.append(f"    (-9 / 20 : ℚ) < ({e_n} / {e_d} : ℚ) ∧")
    lines.append(f"    (((1 : ℚ) * ({mu_n} / {mu_d} : ℚ)) / 3 = ({e_n} / {e_d} : ℚ)) ∧")
    lines.append(f"    (({e_n} / {e_d} : ℚ) - (-9 / 20 : ℚ) = (1 / 4000 : ℚ)) ∧")
    lines.append(f"    (({e_n} / {e_d} : ℚ) - (-11297 / 25000 : ℚ) = (213 / 100000 : ℚ)) := by")
    lines.append("  norm_num")
    lines.append("")
    lines.append(f"/-- **FLAGSHIP Thermodynamic-Limit Lower Bound (`e_0 ≥ {e_n}/{e_d} = {e_n/e_d:.6f} J`) for 2D Kagome KHAF (`kagome_24_d6`)**")
    lines.append("")
    lines.append("Explicit physical `Fin 1` orientation weight `w = ![1]` over `m_uc = 3` sites/cell.")
    lines.append("Local positivity `hLoc24` (`H_24 ≥ -5397/4000 I` on `2^24`) is certified externally across ALL 12")
    lines.append("zero-sqrt `D_6 × ℤ_2^flip` blocks (`dim_sum = 2,704,156`, max `d = 225,757`) by strict `δ = 0`")
    lines.append("`__int128` Cholesky–Gershgorin (`spin_liquid_gpu/v2/bitexact_v2_report.json`). -/")
    lines.append("theorem kagome24_v2_bitexact_thermodynamic_lower_bound")
    lines.append("    (L1 L2 : ℕ) (hL1 : L1 ≥ 6) (hL2 : L2 ≥ 6)")
    lines.append("    (H_24 : Matrix (Fin (2 ^ 24)) (Fin (2 ^ 24)) ℝ)")
    lines.append(f"    (hLoc24 : (H_24 - ({mu_n} / {mu_d} : ℝ) •")
    lines.append("      (1 : Matrix (Fin (2 ^ 24)) (Fin (2 ^ 24)) ℝ)).PosSemidef)")
    lines.append("    (emb24 : (Fin L1 × Fin L2) → Fin 24 → Fin (3 * L1 * L2))")
    lines.append("    (hEmb24Inj : ∀ u, Function.Injective (emb24 u))")
    lines.append("    {ιG : Type*} (G : Finset ιG)")
    lines.append("    (Z : ιG → Matrix (Fin (2 ^ (3 * L1 * L2))) (Fin (2 ^ (3 * L1 * L2))) ℝ)")
    lines.append("    (H_N : Matrix (Fin (2 ^ (3 * L1 * L2))) (Fin (2 ^ (3 * L1 * L2))) ℝ)")
    lines.append("    (hDecomp : H_N =")
    lines.append("      (∑ p : (Fin L1 × Fin L2) × Fin 1, (1 : ℝ) • embedOp (emb24 p.1) H_24) + ∑ g ∈ G, Z g)")
    lines.append("    (hZeroSum : ∑ g ∈ G, Z g = 0)")
    lines.append("    (ψ : Fin (2 ^ (3 * L1 * L2)) → ℂ) (hψ : ψ ≠ 0) :")
    lines.append("    ((star ψ ⬝ᵥ ((H_N.map (Complex.ofReal : ℝ → ℂ)) *ᵥ ψ)).re) /")
    lines.append(f"      (((3 * L1 * L2 : ℕ) : ℝ) * complexNormSq ψ) ≥ ({e_n} / {e_d} : ℝ) := by")
    lines.append("  let wCl : Fin 1 → ℝ := ![(1 : ℝ)]")
    lines.append(f"  let muCl : Fin 1 → ℝ := ![({mu_n} / {mu_d} : ℝ)]")
    lines.append("  have hDecomp' : H_N = (∑ p : (Fin L1 × Fin L2) × Fin 1, wCl p.2 • embedOp (emb24 p.1) H_24) + ∑ g ∈ G, Z g := by")
    lines.append("    rw [hDecomp]")
    lines.append("    congr 1")
    lines.append("    apply Finset.sum_congr rfl")
    lines.append("    intro p _; rcases p with ⟨u, α⟩; fin_cases α; rfl")
    lines.append("  have h1 := periodic_bravais_tiling_lower_bound 3 L1 L2 1")
    lines.append("    (by omega) (by omega) (by omega)")
    lines.append("    (fun _ => 24) wCl muCl (fun α => by fin_cases α; norm_num [wCl])")
    lines.append("    (fun _ => H_24) (fun α => by fin_cases α; exact hLoc24)")
    lines.append("    (fun u _ => emb24 u) (fun u _ => hEmb24Inj u)")
    lines.append("    G Z H_N hDecomp' hZeroSum ψ hψ")
    lines.append(f"  have hEq : (∑ α : Fin 1, wCl α * muCl α) / ((3 : ℕ) : ℝ) = ({e_n} / {e_d} : ℝ) := by")
    lines.append("    simp [wCl, muCl]")
    lines.append("    norm_num")
    lines.append("  rw [hEq] at h1")
    lines.append("  exact h1")
    lines.append("")
    lines.append("end MaxwellLean.SpinLiquid")
    lines.append("")

    out_p = LEAN_DIR / "Kagome24Cert.lean"
    out_p.write_text("\n".join(lines), encoding="utf-8")
    print(f"Wrote {out_p} ({len(lines)} lines)")
    return out_p


def export_wave2_lean() -> None:
    with open(V2_DIR / "wave2_ready_configs.json") as f:
        cfgs = json.load(f)
    with open(V2_DIR / "bitexact_v2_report.json") as f:
        rep = json.load(f)
    export_kagome21_lean(cfgs, rep)
    export_square21_lean(cfgs, rep)
    export_triangular21_lean(cfgs, rep)
    export_kagome24_lean(cfgs, rep)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description="Export Spin-Liquid v2 Wave 1 / Wave 2 Lean 4.36.0 modules.")
    ap.add_argument("--wave1", action="store_true", help="Re-export Wave 1 modules (Triangular13Cert, TriangularJ1J2Cert, ObservableCert).")
    ap.add_argument("--wave2", action="store_true", help="Export Wave 2 modules (Kagome21Cert, Square21Cert, Triangular21Cert, Kagome24Cert).")
    args = ap.parse_args()
    if not args.wave1 and not args.wave2:
        args.wave1 = True
        args.wave2 = True
    if args.wave1:
        export_triangular_lean()
        if (V2_DIR / "pillar_c_observables.json").exists():
            export_observable_lean()
    if args.wave2:
        export_wave2_lean()
