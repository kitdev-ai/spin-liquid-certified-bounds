"""Independent 100% CPU-Only Verification & Parity Audit for Spin-Liquid v2.0.0 (Wave 1 + Pillar C + Wave 2).

Verifies (with ZERO GPU imports or allocations):
  1. Exact-Fraction zero-sum C * x_hat == b (0 defect in Q) AND exact-Fraction
     periodic-torus tiling on L = 6, 8, 12 (injective embedding, 0 mismatches in Q,
     exact ferromagnetic energy e_FM) for EVERY Wave 1, Pillar C, and Wave 2 target:
       - Wave 1 tri_13_star (J2 = 0, 0.10, 0.125)
       - Wave 1 tri_19_hex (ALL 7 J2 values: 0, 0.08, 0.10, 0.12, 0.125, 0.14, and Pillar C tilt 0.175)
       - Pillar C Kagome dual-tilted observables (all 4 observables x +/- tilts = 8 tilted Hamiltonians:
         kagome_R6, kagome_C2, kagome_dimer2_opp, kagome_chiral2 on kagome_19_doublestar + kagome_12_star)
       - Wave 2 kagome_21_trihex + kagome_12_star
       - Wave 2 square_21_octagon
       - Wave 2 tri_21_tri (J2 = 0, 0.10, 0.125)
       - Wave 2 kagome_24_d6 (v2_rich)
  2. Exact diagonalization on small support confirming operator trivial spectral ranges
     ([-0.75, 0.25], [-0.1875, 0.5625], [-2, 2], [-sqrt(3)/16, +sqrt(3)/16]) and exact
     rational enclosure recomputation at Avon Labs (-4266797/10000000), open PR #414827
     (-43433/100000), and heuristic DMRG (-4386/10000).
  3. Bit-for-bit metadata & SHA-256 parity across JSON reports and Lean 4 modules:
       - Wave 1: triangular_v2_certs.json <-> Triangular13Cert.lean & TriangularJ1J2Cert.lean
       - Pillar C: pillar_c_observables.json <-> ObservableCert.lean
       - Wave 2: bitexact_v2_report.json <-> wave2_ready_configs.json <-> WAVE2_GPU_REPORT.md
         <-> Kagome21Cert.lean, Square21Cert.lean, Triangular21Cert.lean, Kagome24Cert.lean
     checking every rational e_LB, mu_hat, phi_hat, block dim, weighted dim sum, shift_bits_L,
     L_dtype, min_gershgorin_margin_int128, strict_delta_zero, non_orth_2d == 0,
     int128_headroom_bits >= 30, and full + 12-char SHA-256 digests.
  4. Static repository hygiene:
       - 0 `sorry`, 0 `native_decide`, 0 `axiom ` declarations across MaxwellLean/SpinLiquid/*.lean
       - 0 hardcoded local user-home paths across spin_liquid_gpu/*.py and MaxwellLean/**/*.lean

Note on scope: Re-running Tier A+ __int128 Cholesky positivity on large clusters (up to d = 225,757)
requires a GPU because raw multi-hundred-GB packed L factors are not stored in Git.
"""

from __future__ import annotations

import json
import math
import re
from fractions import Fraction
from pathlib import Path
from typing import Dict, List, Tuple

import numpy as np

from spin_liquid_gpu.lattices import (
    ClusterSpec,
    canonical_bond_orbit,
    canonical_chiral2_orbit,
    canonical_dimer2_orbit,
    canonical_ring_orbit,
    kagome_dist2_4x,
    kagome_pos_exact_2x,
    make_kagome_star12,
    make_kagome_doublestar19,
    make_kagome_trihex21,
    make_kagome_star24_d6,
    make_square_octagon21,
    make_tri_star13,
    make_tri_hex19,
    make_tri_tri21,
    generate_cluster_operators,
    build_zero_sum_system,
    build_multi_cluster_zero_sum_system,
)
from spin_liquid_gpu.torus_verify import verify_periodic_torus_tiling_exact

REPO_ROOT = Path(__file__).resolve().parent.parent
GPU_DIR = REPO_ROOT / "spin_liquid_gpu"
V2_DIR = GPU_DIR / "v2"
LEAN_DIR = REPO_ROOT / "MaxwellLean" / "SpinLiquid"


def _check_zero_sum_exact(C: List[List[Fraction]], b: List[Fraction], x_hat: List[Fraction], label: str) -> None:
    assert len(C) == len(b), f"{label}: len(C)={len(C)} != len(b)={len(b)}"
    assert len(C[0]) == len(x_hat), f"{label}: n_cols={len(C[0])} != len(x_hat)={len(x_hat)}"
    for r, row in enumerate(C):
        lhs = sum(c * x for c, x in zip(row, x_hat) if c != 0 and x != 0)
        assert lhs == b[r], f"{label}: row {r} mismatch {lhs} != {b[r]}"


def _extract_lean_block_digests(lean_text: str) -> List[Tuple]:
    pat = re.compile(
        r'\("([^"]+)", "([^"]+)", (\d+), (\d+), (\d+), "([^"]+)", "(\d+)", "([0-9a-f]{64})", "([0-9a-f]{64})"\)'
    )
    out = []
    for m in pat.finditer(lean_text):
        out.append((
            m.group(1),
            m.group(2),
            int(m.group(3)),
            int(m.group(4)),
            int(m.group(5)),
            m.group(6),
            m.group(7),
            m.group(8),
            m.group(9),
        ))
    return out


def _make_tilted_cluster(cl: ClusterSpec, extra_bare: Dict[Tuple, Fraction], tag: str) -> ClusterSpec:
    bare = dict(cl.bare_couplings)
    for k, v in extra_bare.items():
        bare[k] = bare.get(k, Fraction(0)) + v
    return ClusterSpec(
        name=f"{cl.name}_{tag}",
        lattice=cl.lattice,
        m_uc=cl.m_uc,
        sites=list(cl.sites),
        group_name=cl.group_name,
        group_perms=cl.group_perms,
        orientations=cl.orientations,
        bare_couplings=bare,
    )


def _kagome_observable_orbits() -> Dict[str, Tuple[int, Fraction, Dict[Tuple, Fraction]]]:
    k12 = make_kagome_star12()
    sites = k12.sites
    hex_orb = canonical_ring_orbit(sites[:6])
    obs_R6 = {hex_orb: Fraction(1)}

    nnn_orbs = set()
    for i in range(len(sites)):
        for j in range(i + 1, len(sites)):
            if kagome_dist2_4x(sites[i], sites[j]) == 12:
                nnn_orbs.add(canonical_bond_orbit(sites[i], sites[j]))
    assert len(nnn_orbs) == 6
    obs_C2 = {o: Fraction(1) for o in sorted(nnn_orbs)}

    opp_d2 = {}
    for a, b, c, d in [(0, 1, 3, 4), (1, 2, 4, 5), (2, 3, 5, 0)]:
        o = canonical_dimer2_orbit((sites[a], sites[b]), (sites[c], sites[d]))
        opp_d2[o] = Fraction(1)
    assert len(opp_d2) == 3

    adj = {i: set() for i in range(len(sites))}
    for i in range(len(sites)):
        for j in range(i + 1, len(sites)):
            if kagome_dist2_4x(sites[i], sites[j]) == 4:
                adj[i].add(j)
                adj[j].add(i)
    ccw_tris = []
    for i in range(len(sites)):
        for j in adj[i]:
            if j <= i:
                continue
            for k in adj[i] & adj[j]:
                if k <= j:
                    continue
                xi, yi = kagome_pos_exact_2x(sites[i])
                xj, yj = kagome_pos_exact_2x(sites[j])
                xk, yk = kagome_pos_exact_2x(sites[k])
                cross = (xj - xi) * (yk - yi) - (yj - yi) * (xk - xi)
                ccw_tris.append((i, j, k) if cross > 0 else (i, k, j))
    ch_orbs = set()
    for a in range(len(ccw_tris)):
        for b in range(a + 1, len(ccw_tris)):
            if len(set(ccw_tris[a]) & set(ccw_tris[b])) == 1:
                t1 = tuple(sites[q] for q in ccw_tris[a])
                t2 = tuple(sites[q] for q in ccw_tris[b])
                ch_orbs.add(canonical_chiral2_orbit(t1, t2))
    assert len(ch_orbs) == 3
    obs_chiral2 = {o: Fraction(1) for o in sorted(ch_orbs)}

    return {
        "kagome_R6": (1, Fraction(2), obs_R6),
        "kagome_C2": (6, Fraction(1, 4), obs_C2),
        "kagome_dimer2_opp": (3, Fraction(1, 16), opp_d2),
        "kagome_chiral2": (3, Fraction(0), obs_chiral2),
    }


def _check_block_record(name: str, rec: Dict, expected_total_dim: int | None = None) -> int:
    wsum = sum(b["irrep_dim"] * b["dim"] for b in rec["blocks"])
    assert wsum == rec["dim_sz_total"] == rec["dim_blocks_weighted_sum"], f"{name}: dim sum mismatch"
    if expected_total_dim is not None:
        assert wsum == expected_total_dim, f"{name}: weighted dim {wsum} != {expected_total_dim}"
    for b in rec["blocks"]:
        assert b["strict_delta_zero"] is True, f"{name}/{b['irrep']}: strict_delta_zero != True"
        assert b["non_orth_2d"] == 0, f"{name}/{b['irrep']}: non_orth_2d != 0"
        assert int(b["min_gershgorin_margin_int128"]) > 0, f"{name}/{b['irrep']}: non-positive margin"
        assert b["int128_headroom_bits"] >= 30, f"{name}/{b['irrep']}: headroom < 30"
        assert len(b["sha256_A_csr"]) == 64 and len(b["sha256_L_packed"]) == 64
        if "python_int_audit_rows" in b:
            assert b["min_margin_row"] in b["python_int_audit_rows"], f"{name}/{b['irrep']}: min_margin_row not audited"
    return len(rec["blocks"])


def audit_wave1_triangular(tri_data: Dict, pc_data: Dict) -> None:
    print("=== 1. Wave 1 Triangular (tri_13_star + all 7 tri_19_hex points): Exact C*x=b, L=6/8/12 Tori & Lean Parity ===")
    # 1a. tri_13_star (J2 = 0.000, 0.100, 0.125)
    for lbl in ("0.000", "0.100", "0.125"):
        rec = tri_data["tri_13_star_tier_a"][lbl]
        J2 = Fraction(*rec["J2"])
        cl = make_tri_star13(J2)
        terms = generate_cluster_operators(
            cl, include_all_2body=True, max_2body_dist2=None,
            include_dimer2_nn_nnn=True, max_dimer2_sep2=12,
            include_ring4=True, include_ring6=True, include_dimer3_hex=True,
        )
        sys13 = build_zero_sum_system(cl, terms)
        x_hat = [Fraction(n, d) for n, d in rec["x_hat"]]
        _check_zero_sum_exact(sys13.C, sys13.b, x_hat, f"tri_13_star_{lbl}")
        exp_fm = Fraction(3, 4) * (1 + J2)
        tor = verify_periodic_torus_tiling_exact(
            [cl], [sys13.param_orbits], [x_hat], [Fraction(1)],
            cl.bare_couplings, expected_fm_per_site=exp_fm, L_list=(6, 8, 12),
        )
        assert tor == rec["torus_check"], f"tri_13_star {lbl} torus mismatch"
    # Verify Triangular13Cert.lean parity for J2 = 1/8
    t13_lean = (LEAN_DIR / "Triangular13Cert.lean").read_text(encoding="utf-8")
    assert "(-1121 / 2000 : ℚ)" in t13_lean and "tri13_J2_125_all_blocks_posSemidef" in t13_lean
    print("  [PASS] tri_13_star (J2 = 0, 0.10, 0.125): exact C*x=b, L=6/8/12 tori, Triangular13Cert.lean (J2=1/8) parity")

    # 1b. tri_19_hex (ALL 7 J2 values: 6 in triangular_v2_certs.json + 0.175 in pillar_c_observables.json)
    tri19_lean = (LEAN_DIR / "TriangularJ1J2Cert.lean").read_text(encoding="utf-8")
    all_tri19: List[Tuple[str, Dict, bool]] = [
        (lbl, tri_data["tri_19_hex_tier_a_plus"][lbl], True)
        for lbl in ("0.000", "0.080", "0.100", "0.120", "0.125", "0.140")
    ] + [("0.175", pc_data["triangular_extra_tilts"]["0.175"], False)]

    total_tri19_blocks = 0
    for lbl, rec, in_tri_lean in all_tri19:
        J2 = Fraction(*rec["J2"])
        cl = make_tri_hex19(J2)
        terms = generate_cluster_operators(
            cl, include_all_2body=True, max_2body_dist2=16,
            include_dimer2_nn_nnn=True, max_dimer2_sep2=12,
            include_ring4=True, include_ring6=True, include_dimer3_hex=True,
        )
        sys19 = build_zero_sum_system(cl, terms)
        x_hat = [Fraction(n, d) for n, d in rec["x_hat"]]
        _check_zero_sum_exact(sys19.C, sys19.b, x_hat, f"tri_19_hex_{lbl}")
        exp_fm = Fraction(3, 4) * (1 + J2)
        tor = verify_periodic_torus_tiling_exact(
            [cl], [sys19.param_orbits], [x_hat], [Fraction(1)],
            cl.bare_couplings, expected_fm_per_site=exp_fm, L_list=(6, 8, 12),
        )
        assert tor == rec["torus_check"], f"tri_19_hex {lbl} torus mismatch"
        total_tri19_blocks += _check_block_record(f"tri_19_hex_{lbl}", rec["bitexact_cert"], expected_total_dim=92378)
        e_n, e_d = rec["e_LB"]
        if in_tri_lean:
            tok = f"({e_n} / {e_d} : ℚ)"
            assert tok in tri19_lean, f"TriangularJ1J2Cert.lean missing {tok} for J2={lbl}"
        print(f"  [PASS] tri_19_hex (J2={lbl}): C={len(sys19.C)}x{len(sys19.C[0])}, e_LB={e_n}/{e_d}, L=6/8/12 exact 0 mismatches, 6 D6 blocks OK")
    assert total_tri19_blocks == 42
    print(f"  [PASS] Wave 1 tri_19_hex: all 7 J2 values / {total_tri19_blocks} D6 blocks verified (C*x=b, L=6/8/12, JSON<->Lean parity)")


def audit_pillar_c_observables(pc_data: Dict) -> None:
    print("\n=== 2. Pillar C Observables: Exact Small-Support Trivial Spectra, C*x=b, L=6/8/12 Tori & ObservableCert.lean Parity ===")
    # 2a. Exact diagonalization on small support confirming operator trivial spectral ranges
    sx = np.array([[0, 0.5], [0.5, 0]], dtype=complex)
    sy = np.array([[0, -0.5j], [0.5j, 0]], dtype=complex)
    sz = np.array([[0.5, 0], [0, -0.5]], dtype=complex)
    I2 = np.eye(2, dtype=complex)

    def op_at(op: np.ndarray, i: int, n: int) -> np.ndarray:
        res = np.array([[1.0]], dtype=complex)
        for k in range(n):
            res = np.kron(res, op if k == i else I2)
        return res

    def s_dot_s(i: int, j: int, n: int) -> np.ndarray:
        return (
            op_at(sx, i, n) @ op_at(sx, j, n)
            + op_at(sy, i, n) @ op_at(sy, j, n)
            + op_at(sz, i, n) @ op_at(sz, j, n)
        )

    def chi_op(i: int, j: int, k: int, n: int) -> np.ndarray:
        S = [[op_at(sx, q, n), op_at(sy, q, n), op_at(sz, q, n)] for q in (i, j, k)]
        cx = S[1][1] @ S[2][2] - S[1][2] @ S[2][1]
        cy = S[1][2] @ S[2][0] - S[1][0] @ S[2][2]
        cz = S[1][0] @ S[2][1] - S[1][1] @ S[2][0]
        return S[0][0] @ cx + S[0][1] @ cy + S[0][2] @ cz

    ev_ss = np.linalg.eigvalsh(s_dot_s(0, 1, 2))
    assert np.allclose([ev_ss.min(), ev_ss.max()], [-0.75, 0.25], atol=1e-12)

    ev_dd = np.linalg.eigvalsh(s_dot_s(0, 1, 4) @ s_dot_s(2, 3, 4))
    assert np.allclose([ev_dd.min(), ev_dd.max()], [-0.1875, 0.5625], atol=1e-12)

    P6 = np.zeros((64, 64), dtype=float)
    for s in range(64):
        bits = [(s >> (5 - k)) & 1 for k in range(6)]
        rot = bits[1:] + bits[:1]
        P6[sum(rot[k] << (5 - k) for k in range(6)), s] = 1.0
    ev_r6 = np.linalg.eigvalsh(P6 + P6.T)
    assert np.allclose([ev_r6.min(), ev_r6.max()], [-2.0, 2.0], atol=1e-12)

    c1, c2 = chi_op(0, 1, 2, 5), chi_op(2, 3, 4, 5)
    ev_ch = np.linalg.eigvalsh(0.5 * (c1 @ c2 + c2 @ c1))
    chi_lim = math.sqrt(3.0) / 16.0
    assert np.allclose([ev_ch.min(), ev_ch.max()], [-chi_lim, chi_lim], atol=1e-12)
    print(
        f"  [PASS] Exact ED trivial ranges: S.S=[-0.75, 0.25], dimer2=[-0.1875, 0.5625], "
        f"R6=[-2, 2], chi.chi=[-{chi_lim:.6f}, +{chi_lim:.6f}]"
    )

    # 2b. Verify all 8 Kagome tilted Hamiltonians (C*x=b, L=6/8/12 tori, block metadata, rational enclosures, Lean parity)
    obs_defs = _kagome_observable_orbits()
    obs_lean = (LEAN_DIR / "ObservableCert.lean").read_text(encoding="utf-8")
    k19_base = make_kagome_doublestar19()
    k12_base = make_kagome_star12()

    e_dmrg = Fraction(-4386, 10000)
    e_pr414827 = Fraction(-43433, 100000)
    e_avon = Fraction(-4266797, 10000000)

    total_obs_blocks = 0
    for obs_name, rec in pc_data["kagome_observable_enclosures"].items():
        mult, fm_t, orbs = obs_defs[obs_name]
        lam_mag = Fraction(*rec["lambda"])
        nf = Fraction(*rec["norm_factor_per_site"])
        assert nf == Fraction(mult, 3)
        need_chiral = (obs_name == "kagome_chiral2")

        for sign_tag, cert_key, lam in [("plus", "plus_cert", lam_mag), ("minus", "minus_cert", -lam_mag)]:
            c = rec[cert_key]
            assert Fraction(*c["lambda"]) == lam
            extra = {k: lam * v for k, v in orbs.items()}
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
            x_hat = [Fraction(n, d) for n, d in c["x_hat"]]
            _check_zero_sum_exact(sys_mc.C, sys_mc.b, x_hat, f"{obs_name}_{sign_tag}")
            s0, e0 = sys_mc.cluster_param_slices[0]
            s1, e1 = sys_mc.cluster_param_slices[1]
            exp_fm = Fraction(1, 2) + lam * nf * fm_t
            tor = verify_periodic_torus_tiling_exact(
                [k19, k12], sys_mc.cluster_param_orbits, [x_hat[s0:e0], x_hat[s1:e1]],
                [Fraction(1), Fraction(1)], k19.bare_couplings,
                expected_fm_per_site=exp_fm, L_list=(6, 8, 12),
            )
            assert tor == c["torus_check"], f"{obs_name}_{sign_tag}: torus check mismatch"
            total_obs_blocks += _check_block_record(f"{obs_name}_{sign_tag}_k19", c["cert_19"], expected_total_dim=92378)
            total_obs_blocks += _check_block_record(f"{obs_name}_{sign_tag}_k12", c["cert_12"], expected_total_dim=924)

            # Check mu19, mu12, phi_hat weight identity and Lean parity
            mu19 = Fraction(*c["mu19_hat"])
            mu12 = Fraction(*c["mu12_hat"])
            phi = Fraction(*c["phi_hat"])
            assert phi == (mu19 + mu12) / Fraction(3)
            assert f"({phi.numerator} / {phi.denominator} : ℚ)" in obs_lean, f"ObservableCert.lean missing phi_hat {phi} for {obs_name}_{sign_tag}"

        # Check exact rational enclosures (DMRG, PR #414827, Avon Labs -4266797/10000000)
        phi_p = Fraction(*rec["plus_cert"]["phi_hat"])
        phi_m = Fraction(*rec["minus_cert"]["phi_hat"])
        for key, eub in [
            ("enclosure_dmrg", e_dmrg),
            ("enclosure_pr414827", e_pr414827),
            ("enclosure_cert_mps", e_avon),
        ]:
            lo = (phi_p - eub) / (lam_mag * nf)
            hi = (eub - phi_m) / (lam_mag * nf)
            assert rec[key] == [[lo.numerator, lo.denominator], [hi.numerator, hi.denominator]], f"{obs_name}: {key} mismatch"
        assert rec["enclosure_cert_mps_e_UB"] == [-4266797, 10000000]
        print(f"  [PASS] {obs_name}: +/- tilts exact C*x=b, L=6/8/12 tori, 20 blocks OK, Avon/PR414827/DMRG enclosures & ObservableCert.lean parity")

    # Verify Triangular C1/C2 parity with ObservableCert.lean
    assert "(-2981 / 15000 : ℚ)" in obs_lean and "(-4721 / 30000 : ℚ)" in obs_lean
    assert "(-27 / 250 : ℚ)" in obs_lean and "(314 / 1875 : ℚ)" in obs_lean
    assert total_obs_blocks == 80
    print(f"  [PASS] Pillar C: all 8 tilted Kagome Hamiltonians / {total_obs_blocks} blocks + Triangular C1/C2 verified!")


def audit_torus_and_zero_sum(cfgs: Dict) -> Dict[str, object]:
    print("\n=== 3. Wave 2 Targets: Exact-Fraction Zero-Sum (C*x=b) & Torus Tiling (L=6,8,12) ===")
    summary: Dict[str, object] = {}

    # 1. kagome_21_trihex + kagome_12_star
    c = cfgs["kagome_21_12"]
    k21, k12 = make_kagome_trihex21(), make_kagome_star12()
    t21 = generate_cluster_operators(k21, **c["op_config_21"])
    t12 = generate_cluster_operators(k12, **c["op_config_12"])
    sys_mc = build_multi_cluster_zero_sum_system([k21, k12], [t21, t12])
    x_hat = [Fraction(n, d) for n, d in c["x_hat"]]
    _check_zero_sum_exact(sys_mc.C, sys_mc.b, x_hat, "kagome_21_12")
    s0, e0 = c["slices"][0]
    s1, e1 = c["slices"][1]
    tor = verify_periodic_torus_tiling_exact(
        [k21, k12],
        [sys_mc.cluster_param_orbits[0], sys_mc.cluster_param_orbits[1]],
        [x_hat[s0:e0], x_hat[s1:e1]],
        [Fraction(1), Fraction(1)],
        k21.bare_couplings,
        expected_fm_per_site=Fraction(1, 2),
        L_list=(6, 8, 12),
    )
    assert tor == c["torus_check"], f"kagome_21_12 torus mismatch: {tor} != {c['torus_check']}"
    summary["kagome_21_12"] = {"C_shape": [len(sys_mc.C), len(sys_mc.C[0])], "torus": tor}
    print(f"  [PASS] kagome_21_12: C={len(sys_mc.C)}x{len(sys_mc.C[0])}, e_FM={tor['e_FM']}, L=6/8/12 exact 0 mismatches")

    # 2. square_21_octagon
    c = cfgs["square_21_octagon"]
    sq = make_square_octagon21()
    tsq = generate_cluster_operators(sq, **c["op_config"])
    sys_sq = build_zero_sum_system(sq, tsq)
    x_sq = [Fraction(n, d) for n, d in c["x_hat"]]
    _check_zero_sum_exact(sys_sq.C, sys_sq.b, x_sq, "square_21_octagon")
    tor = verify_periodic_torus_tiling_exact(
        [sq], [sys_sq.param_orbits], [x_sq], [Fraction(1)],
        sq.bare_couplings, expected_fm_per_site=Fraction(3, 4), L_list=(6, 8, 12),
    )
    assert tor == c["torus_check"], "square_21_octagon torus mismatch"
    summary["square_21_octagon"] = {"C_shape": [len(sys_sq.C), len(sys_sq.C[0])], "torus": tor}
    print(f"  [PASS] square_21_octagon: C={len(sys_sq.C)}x{len(sys_sq.C[0])}, e_FM={tor['e_FM']}, L=6/8/12 exact 0 mismatches")

    # 3. tri_21_tri (J2 = 0.000, 0.100, 0.125)
    summary["tri_21_tri"] = {}
    for lbl in ("0.000", "0.100", "0.125"):
        c = cfgs["tri_21_tri"][lbl]
        J2 = Fraction(*c["J2"])
        cl = make_tri_tri21(J2)
        t = generate_cluster_operators(
            cl, include_all_2body=True, max_2body_dist2=16,
            include_dimer2_nn_nnn=True, max_dimer2_sep2=12,
            include_ring4=True, include_ring6=True, include_dimer3_hex=True,
        )
        sys_t = build_zero_sum_system(cl, t)
        x_t = [Fraction(n, d) for n, d in c["x_hat"]]
        _check_zero_sum_exact(sys_t.C, sys_t.b, x_t, f"tri_21_tri_{lbl}")
        exp_fm = Fraction(3, 4) * (1 + J2)
        tor = verify_periodic_torus_tiling_exact(
            [cl], [sys_t.param_orbits], [x_t], [Fraction(1)],
            cl.bare_couplings, expected_fm_per_site=exp_fm, L_list=(6, 8, 12),
        )
        assert tor == c["torus_check"], f"tri_21_tri {lbl} torus mismatch"
        summary["tri_21_tri"][lbl] = {"C_shape": [len(sys_t.C), len(sys_t.C[0])], "torus": tor}
        print(f"  [PASS] tri_21_tri (J2={lbl}): C={len(sys_t.C)}x{len(sys_t.C[0])}, e_FM={tor['e_FM']}, L=6/8/12 exact 0 mismatches")

    # 4. kagome_24_d6 (v2_rich)
    c = cfgs["kagome_24_d6_v2_rich"]
    k24 = make_kagome_star24_d6()
    t24 = generate_cluster_operators(k24, **c["op_config"])
    sys24 = build_zero_sum_system(k24, t24)
    x24 = [Fraction(n, d) for n, d in c["x_hat"]]
    _check_zero_sum_exact(sys24.C, sys24.b, x24, "kagome_24_d6_v2_rich")
    tor = verify_periodic_torus_tiling_exact(
        [k24], [sys24.param_orbits], [x24], [Fraction(1)],
        k24.bare_couplings, expected_fm_per_site=Fraction(1, 2), L_list=(6, 8, 12),
    )
    assert tor == c["torus_check"], "kagome_24_d6 torus mismatch"
    summary["kagome_24_d6_v2_rich"] = {"C_shape": [len(sys24.C), len(sys24.C[0])], "torus": tor}
    print(f"  [PASS] kagome_24_d6_v2_rich: C={len(sys24.C)}x{len(sys24.C[0])}, e_FM={tor['e_FM']}, L=6/8/12 exact 0 mismatches")

    return summary


def audit_parity(cfgs: Dict, rep: Dict) -> None:
    print("\n=== 4. Wave 2 Bit-for-Bit Parity Audit (JSON <-> WAVE2_GPU_REPORT.md <-> Lean Modules) ===")
    gpu_md_path = GPU_DIR / "WAVE2_GPU_REPORT.md"
    gpu_md = gpu_md_path.read_text(encoding="utf-8") if gpu_md_path.exists() else None

    all_cluster_recs = [
        ("kagome_12_star", rep["kagome_12_star"]),
        ("kagome_21_trihex", rep["kagome_21_trihex"]),
        ("square_21_octagon", rep["square_21_octagon"]),
        ("tri_21_tri_J2_0.000", rep["tri_21_tri"]["0.000"]),
        ("tri_21_tri_J2_0.100", rep["tri_21_tri"]["0.100"]),
        ("tri_21_tri_J2_0.125", rep["tri_21_tri"]["0.125"]),
        ("kagome_24_d6", rep["kagome_24_d6_v2_rich"]),
    ]
    total_blocks = 0
    for name, rec in all_cluster_recs:
        total_blocks += _check_block_record(name, rec)
    assert total_blocks == 35, f"Expected 35 blocks, got {total_blocks}"
    print(f"  [PASS] All 7 Wave 2 cluster records / {total_blocks} blocks: strict_delta_zero=True, non_orth_2d=0, headroom>=30 bits, min_margin_row audited")

    def check_module(lean_name: str, expected_blocks: List[Tuple[str, Dict]], expected_strings: List[str]):
        txt = (LEAN_DIR / lean_name).read_text(encoding="utf-8")
        digests = _extract_lean_block_digests(txt)
        assert len(digests) == len(expected_blocks), (
            f"{lean_name}: expected {len(expected_blocks)} block digests, found {len(digests)}"
        )
        for (cname, b), got in zip(expected_blocks, digests):
            want = (
                cname,
                b["irrep"],
                int(b["irrep_dim"]),
                int(b["dim"]),
                int(b["shift_bits_L"]),
                b["L_dtype"],
                str(b["min_gershgorin_margin_int128"]),
                b["sha256_A_csr"],
                b["sha256_L_packed"],
            )
            assert got == want, f"{lean_name}: digest mismatch\n  got ={got}\n  want={want}"
            assert f"`{b['sha256_A_csr'][:12]}`" in txt, f"{lean_name}: missing A_csr prefix for {b['irrep']}"
            assert f"`{b['sha256_L_packed'][:12]}`" in txt, f"{lean_name}: missing L_packed prefix for {b['irrep']}"
        for s in expected_strings:
            assert s in txt, f"{lean_name}: missing expected exact token: {s}"
        print(f"  [PASS] {lean_name}: {len(digests)}/{len(expected_blocks)} blocks exact SHA-256 + margin + fraction parity")

    check_module(
        "Kagome21Cert.lean",
        [("kagome_12_star", b) for b in rep["kagome_12_star"]["blocks"]]
        + [("kagome_21_trihex", b) for b in rep["kagome_21_trihex"]["blocks"]],
        ["(-6769 / 15000 : ℚ)", "(-13537 / 10000 : ℚ)", "(-1 / 10000 : ℚ)", "352716", "924"],
    )
    check_module(
        "Square21Cert.lean",
        [("square_21_octagon", b) for b in rep["square_21_octagon"]["blocks"]],
        ["(-5087 / 10000 : ℚ)", "352716"],
    )
    check_module(
        "Triangular21Cert.lean",
        [("tri_21_tri_J2_0.000", b) for b in rep["tri_21_tri"]["0.000"]["blocks"]]
        + [("tri_21_tri_J2_0.100", b) for b in rep["tri_21_tri"]["0.100"]["blocks"]]
        + [("tri_21_tri_J2_0.125", b) for b in rep["tri_21_tri"]["0.125"]["blocks"]],
        ["(-1443 / 2500 : ℚ)", "(-2707 / 5000 : ℚ)", "(-2681 / 5000 : ℚ)", "352716"],
    )
    check_module(
        "Kagome24Cert.lean",
        [("kagome_24_d6", b) for b in rep["kagome_24_d6_v2_rich"]["blocks"]],
        ["(-1799 / 4000 : ℚ)", "(-5397 / 4000 : ℚ)", "2704156"],
    )

    if gpu_md is not None:
        for tok in ["-6769 / 15000", "-5087 / 10000", "-1443 / 2500", "-2707 / 5000", "-2681 / 5000", "-1799 / 4000", "2,704,156"]:
            assert tok in gpu_md, f"WAVE2_GPU_REPORT.md missing token {tok}"
        for b in rep["kagome_24_d6_v2_rich"]["blocks"]:
            pref = b["sha256_L_packed"][:12]
            assert pref in gpu_md, f"WAVE2_GPU_REPORT.md missing kagome_24_d6 sha256_L_packed prefix {pref}"
        print("  [PASS] WAVE2_GPU_REPORT.md: exact parity on all 6 rational bounds and all 12 kagome_24_d6 SHA-256 prefixes")

    assert cfgs["kagome_21_12"]["mu21_hat"] == rep["kagome_21_trihex"]["mu_hat"]
    assert cfgs["kagome_21_12"]["mu12_hat"] == rep["kagome_12_star"]["mu_hat"]
    assert cfgs["square_21_octagon"]["mu_hat"] == rep["square_21_octagon"]["mu_hat"]
    for lbl in ("0.000", "0.100", "0.125"):
        assert cfgs["tri_21_tri"][lbl]["mu_hat"] == rep["tri_21_tri"][lbl]["mu_hat"]
    pre_mu = Fraction(*cfgs["kagome_24_d6_v2_rich"]["mu24_hat"])
    cert_mu = Fraction(*rep["kagome_24_d6_v2_rich"]["mu_hat"])
    assert cert_mu < pre_mu and cert_mu == Fraction(-5397, 4000)
    print(f"  [PASS] wave2_ready_configs.json <-> bitexact_v2_report.json exact parity (kagome24 certified {cert_mu} < pre-target {pre_mu})")


def audit_hygiene() -> None:
    print("\n=== 5. Repository Hygiene & Safety Checks ===")
    lean_files = sorted(LEAN_DIR.glob("*.lean"))
    for lf in lean_files:
        txt = lf.read_text(encoding="utf-8")
        no_block = re.sub(r"/-.*?-/", "", txt, flags=re.S)
        no_comments = re.sub(r"--[^\n]*", "", no_block)
        assert not re.search(r"\bsorry\b", no_comments), f"{lf.name}: found `sorry`"
        assert not re.search(r"\bnative_decide\b", no_comments), f"{lf.name}: found `native_decide`"
        assert not re.search(r"^\s*axiom\b", no_comments, flags=re.M), f"{lf.name}: found `axiom` declaration"
    print(f"  [PASS] {len(lean_files)} Lean files in MaxwellLean/SpinLiquid/: 0 sorry, 0 native_decide, 0 custom axioms")

    forbidden_prefix = "/" + "home/" + "kit"
    bad_paths = []
    for p in list(GPU_DIR.glob("*.py")) + list((REPO_ROOT / "MaxwellLean").rglob("*.lean")):
        if forbidden_prefix in p.read_text(encoding="utf-8"):
            bad_paths.append(str(p.relative_to(REPO_ROOT)))
    assert not bad_paths, f"Found hardcoded user-home paths in: {bad_paths}"
    print("  [PASS] Zero hardcoded user-home paths in spin_liquid_gpu/*.py and MaxwellLean/**/*.lean")


def main() -> None:
    with open(V2_DIR / "triangular_v2_certs.json", encoding="utf-8") as f:
        tri_data = json.load(f)
    with open(V2_DIR / "pillar_c_observables.json", encoding="utf-8") as f:
        pc_data = json.load(f)
    with open(V2_DIR / "wave2_ready_configs.json", encoding="utf-8") as f:
        cfgs = json.load(f)
    with open(V2_DIR / "bitexact_v2_report.json", encoding="utf-8") as f:
        rep = json.load(f)

    audit_wave1_triangular(tri_data, pc_data)
    audit_pillar_c_observables(pc_data)
    audit_torus_and_zero_sum(cfgs)
    audit_parity(cfgs, rep)
    audit_hygiene()
    print("\nALL INDEPENDENT CPU AUDITS (WAVE 1 + PILLAR C + WAVE 2) PASSED 100%!")


if __name__ == "__main__":
    main()
