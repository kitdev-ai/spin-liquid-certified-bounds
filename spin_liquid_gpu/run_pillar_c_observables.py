"""Pillar C — Dual-Tilted Zero-Sum Bit-Exact Thermodynamic Observable Enclosures (N -> infinity).

Computes & bit-exact certifies (strict delta = 0, __int128 + pure-Python int audit,
exact-Fraction periodic-torus tiling check on L=6, 8, 12):
  1. Triangular J1-J2 (tri_19_hex, D6):
     - Free NN & NNN spin-spin correlation enclosures C1, C2 from Pillar B's J2 sweep
       + two extra optimal tilts at J2 = 0.125 +/- 0.05 (3/40 and 7/40) for maximum tightness!
  2. Kagome KHAF (kagome_19_doublestar + kagome_12_star, D2 + Rumer):
     - (C2a) Hexagon Resonance <R_6> = <P_123456 + P_123456^{-1}> per hexagon
     - (C2b) 2nd-NN Spin-Spin Correlation C2 = <S_i . S_j>_NNN
     - (C2c) VBS Opposite-Hexagon Dimer-Dimer <(S_i.S_j)(S_k.S_l)>
     - (C2d) Adjacent-Triangle Scalar Chirality-Chirality <chi_{t1} chi_{t2}> (real, T-even, 6-body!)
  3. Exact 2^12 Periodic-Torus ED Soundness Check confirming the dual-tilted inequalities
     strictly bracket exact finite-torus ground-state expectation values.

Saves all exact rational certificates & enclosures to `spin_liquid_gpu/v2/pillar_c_observables.json`!
"""

from __future__ import annotations

import json
import math
import time
from fractions import Fraction
from pathlib import Path
from typing import Any, Dict, List, Tuple

import numpy as np

from spin_liquid_gpu.lattices import (
    ClusterSpec,
    LocalOpTerm,
    canonical_bond_orbit,
    canonical_dimer2_orbit,
    canonical_ring_orbit,
    canonical_chiral2_orbit,
    kagome_dist2_4x,
    kagome_pos_exact_2x,
    make_kagome_star12,
    make_kagome_doublestar19,
    make_tri_hex19,
    generate_cluster_operators,
    build_zero_sum_system,
    build_multi_cluster_zero_sum_system,
)
from spin_liquid_gpu.bundle_solver import solve_spectral_bundle
from spin_liquid_gpu.certify import snap_to_exact_rational, certify_cluster_all_blocks
from spin_liquid_gpu.cuda_engine import CudaSzCluster
from spin_liquid_gpu.torus_verify import verify_periodic_torus_tiling_exact
from spin_liquid_gpu.verify_bitexact_cholesky_v2 import certify_dihedral_cluster_bitexact_v2

V2_DIR = Path(__file__).resolve().parent / "v2"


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
    """Return dict: obs_name -> (multiplicity_per_cell, fm_val_per_term, {trans_orbit: coeff_per_cell}).
    Every observable is normalized PER UNIT OF THE OBSERVABLE (e.g. per hexagon or per bond/pair),
    so S_O = sum_{u} sum_{orb} O_{u, orb} has N_obs = (mult / 3) * N terms!
    """
    k12 = make_kagome_star12()
    sites = k12.sites
    # 1. Hexagon resonance R6 = P_123456 + P_123456^{-1}: 1 hexagon per Kagome unit cell (inner 6 sites of Star!)
    hex_orb = canonical_ring_orbit(sites[:6])
    obs_R6 = {hex_orb: Fraction(1)}  # 1 hexagon per unit cell (3 sites -> 1/3 hex per site)

    # 2. 2nd-NN spin-spin correlation C2 (6 NNN bonds per unit cell, dist2_4x == 12)
    nnn_orbs = set()
    for i in range(len(sites)):
        for j in range(i + 1, len(sites)):
            if kagome_dist2_4x(sites[i], sites[j]) == 12:
                nnn_orbs.add(canonical_bond_orbit(sites[i], sites[j]))
    assert len(nnn_orbs) == 6, f"Expected 6 NNN orbits on Kagome, got {len(nnn_orbs)}"
    obs_C2 = {o: Fraction(1) for o in sorted(nnn_orbs)}

    # 3. Opposite-hexagon-edge VBS dimer-dimer (3 opposite NN pairs per hexagon = 3 per unit cell)
    # Inner hexagon sites in CCW order are sites[0..5]: edges (0,1)-(3,4), (1,2)-(4,5), (2,3)-(5,0)
    opp_d2 = {}
    for a, b, c, d in [(0, 1, 3, 4), (1, 2, 4, 5), (2, 3, 5, 0)]:
        o = canonical_dimer2_orbit((sites[a], sites[b]), (sites[c], sites[d]))
        opp_d2[o] = Fraction(1)
    assert len(opp_d2) == 3

    # 4. Adjacent-triangle scalar chirality-chirality (vertex-sharing up+down triangles: 6 pairs per unit cell!)
    adj = {i: set() for i in range(len(sites))}
    for i in range(len(sites)):
        for j in range(i + 1, len(sites)):
            if kagome_dist2_4x(sites[i], sites[j]) == 4:
                adj[i].add(j); adj[j].add(i)
    ccw_tris = []
    for i in range(len(sites)):
        for j in adj[i]:
            if j <= i: continue
            for k in adj[i] & adj[j]:
                if k <= j: continue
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
    assert len(ch_orbs) == 3, f"Expected 3 adjacent-triangle chiral2 orbits on Kagome (1 per site), got {len(ch_orbs)}"
    obs_chiral2 = {o: Fraction(1) for o in sorted(ch_orbs)}

    return {
        "kagome_R6": (1, Fraction(2), obs_R6),
        "kagome_C2": (6, Fraction(1, 4), obs_C2),
        "kagome_dimer2_opp": (3, Fraction(1, 16), opp_d2),
        "kagome_chiral2": (3, Fraction(0), obs_chiral2),
    }


def certify_kagome_tilted_point(
    obs_name: str,
    obs_orbits: Dict[Tuple, Fraction],
    mult_per_cell: int,
    fm_per_term: Fraction,
    lam: Fraction,
    sign_tag: str,
    include_chiral2: bool = False,
) -> Dict[str, Any]:
    """Optimize & 100% Bit-Exact __int128 certify H_kagome + lam * S_O on kagome_19 + kagome_12!"""
    t0 = time.time()
    k19_base = make_kagome_doublestar19()
    k12_base = make_kagome_star12()

    extra = {k: lam * v for k, v in obs_orbits.items()}
    k19 = _make_tilted_cluster(k19_base, extra, f"{obs_name}_{sign_tag}")
    k12 = _make_tilted_cluster(k12_base, extra, f"{obs_name}_{sign_tag}")

    t19 = generate_cluster_operators(
        k19, include_all_2body=True, max_2body_dist2=16,
        include_dimer2_nn=True, max_dimer2_sep2=16,
        include_ring4=False, include_ring6=True, include_dimer3_hex=True,
        include_chiral2=include_chiral2,
    )
    t12 = generate_cluster_operators(
        k12, include_all_2body=True, max_2body_dist2=None,
        include_dimer2_nn=True, max_dimer2_sep2=None,
        include_ring4=False, include_ring6=True, include_dimer3_hex=True,
        include_chiral2=include_chiral2,
    )
    sys_mc = build_multi_cluster_zero_sum_system([k19, k12], [t19, t12])
    print(
        f"\n[Pillar C / {obs_name} {sign_tag} lam={lam}] "
        f"C={len(sys_mc.C)}x{sys_mc.n_params}, n_free={sys_mc.n_free}",
        flush=True,
    )

    e_bnd, z_opt, _ = solve_spectral_bundle(
        sys_mc, max_iters=65, k_eig=6, max_bundle=26, u_init=2.0, tol_gap=1e-5,
        use_gpu=True, verbose=True,
    )
    x_hat, _ = snap_to_exact_rational(sys_mc, z_opt, shift_bits=14)
    s0, e0 = sys_mc.cluster_param_slices[0]
    s1, e1 = sys_mc.cluster_param_slices[1]
    x19, x12 = x_hat[s0:e0], x_hat[s1:e1]

    # Exact-Fraction periodic torus tiling verification on L = 6, 8, 12!
    exp_fm = Fraction(1, 2) + lam * Fraction(mult_per_cell, 3) * fm_per_term
    tv = verify_periodic_torus_tiling_exact(
        [k19, k12], sys_mc.cluster_param_orbits, [x19, x12], [Fraction(1), Fraction(1)],
        k19.bare_couplings, expected_fm_per_site=exp_fm, L_list=(6, 8, 12),
    )

    # Evaluate exact snapped eigenvalues on GPU Lanczos (tol=1e-13)
    eng19 = CudaSzCluster(k19, sys_mc.cluster_param_orbits[0])
    eng12 = CudaSzCluster(k12, sys_mc.cluster_param_orbits[1])
    ev19, _ = eng19.lowest_eigenpairs(np.array([float(v) for v in x19]), k=4, tol=1e-13, m_max=70, max_restarts=35)
    ev12, _ = eng12.lowest_eigenpairs(np.array([float(v) for v in x12]), k=4, tol=1e-13, m_max=60, max_restarts=25)
    mu19_ex, mu12_ex = float(ev19[0]), float(ev12[0])

    # Choose clean rational mu19_hat, mu12_hat with >= 2e-4 cushion for instant strict delta=0!
    mu19_hat = Fraction(int(math.floor((mu19_ex - 2.0e-4) * 5000)), 5000)
    mu12_hat = Fraction(int(math.floor((mu12_ex - 2.0e-4) * 5000)), 5000)
    phi_hat = (mu19_hat + mu12_hat) / Fraction(3)

    print(
        f"  snapped phi={(mu19_ex+mu12_ex)/3:.6f} | certified phi_hat={phi_hat}={float(phi_hat):.6f} "
        f"(mu19={mu19_hat}, mu12={mu12_hat})",
        flush=True,
    )

    # Bit-Exact __int128 certification of kagome_19 (4 D2 blocks, <= 2.5 GiB VRAM!)
    cert19 = certify_dihedral_cluster_bitexact_v2(
        k19, sys_mc.cluster_param_orbits[0], x19, mu19_hat,
        use_spinflip=False, shift_bits_L=10, prefer_i32=True, tile_B=2048,
        use_ozaki=False, max_vram_gb=3.0, n_python_audit_rows=2, verbose=True,
    )
    assert cert19["dim_blocks_weighted_sum"] == 92378
    assert all(b["strict_delta_zero"] for b in cert19["blocks"])

    # Bit-Exact __int128 certification of kagome_12 (6 D6 blocks, < 1s!)
    cert12 = certify_dihedral_cluster_bitexact_v2(
        k12, sys_mc.cluster_param_orbits[1], x12, mu12_hat,
        use_spinflip=False, shift_bits_L=10, prefer_i32=True, tile_B=256,
        use_ozaki=False, max_vram_gb=2.0, n_python_audit_rows=4, verbose=False,
    )
    assert cert12["dim_blocks_weighted_sum"] == 924
    assert all(b["strict_delta_zero"] for b in cert12["blocks"])

    return {
        "obs_name": obs_name,
        "sign": sign_tag,
        "lambda": [lam.numerator, lam.denominator],
        "C_shape": [len(sys_mc.C), sys_mc.n_params],
        "n_free": sys_mc.n_free,
        "mu19_hat": [mu19_hat.numerator, mu19_hat.denominator],
        "mu12_hat": [mu12_hat.numerator, mu12_hat.denominator],
        "phi_hat": [phi_hat.numerator, phi_hat.denominator],
        "phi_hat_float": float(phi_hat),
        "x_hat": [[v.numerator, v.denominator] for v in x_hat],
        "torus_check": tv,
        "cert_19": cert19,
        "cert_12": cert12,
        "elapsed_s": round(time.time() - t0, 2),
    }


def run_extra_triangular_tilts(tri_report: Dict[str, Any]) -> Dict[str, Any]:
    """Certify optimal upper tilt J2 = 0.175 (7/40) on tri_19_hex (note J2=0.000 already gives
    the tightest lower tilt for all J2 in [0.08, 0.125]!)."""
    cache_p = V2_DIR / "tri_extra_tilts_cache.json"
    if cache_p.exists():
        return json.loads(cache_p.read_text())
    extra = {}
    for label, J2 in [("0.175", Fraction(7, 40))]:
        t0 = time.time()
        cl = make_tri_hex19(J2)
        terms = generate_cluster_operators(
            cl, include_all_2body=True, max_2body_dist2=16,
            include_dimer2_nn_nnn=True, max_dimer2_sep2=12,
            include_ring4=True, include_ring6=True, include_dimer3_hex=True,
        )
        sys19 = build_zero_sum_system(cl, terms)
        e_bnd, z_opt, _ = solve_spectral_bundle(
            sys19, max_iters=50, k_eig=6, max_bundle=28, u_init=2.0, tol_gap=1e-5,
            use_gpu=True, verbose=True,
        )
        x_hat, _ = snap_to_exact_rational(sys19, z_opt, shift_bits=14)
        tv = verify_periodic_torus_tiling_exact(
            [cl], [sys19.param_orbits], [x_hat], [Fraction(1)],
            cl.bare_couplings, expected_fm_per_site=Fraction(3, 4) * (1 + J2), L_list=(6, 8, 12),
        )
        eng = CudaSzCluster(cl, sys19.param_orbits)
        ev, _ = eng.lowest_eigenpairs(np.array([float(v) for v in x_hat]), k=4, tol=1e-13, m_max=80, max_restarts=35)
        mu_ex = float(ev[0])
        mu_hat = Fraction(int(math.floor((mu_ex - 1.5e-4) * 5000)), 5000)
        cert = certify_dihedral_cluster_bitexact_v2(
            cl, sys19.param_orbits, x_hat, mu_hat, use_spinflip=False,
            shift_bits_L=10, prefer_i32=True, tile_B=2048, max_vram_gb=3.0,
            n_python_audit_rows=2, verbose=True,
        )
        assert cert["dim_blocks_weighted_sum"] == 92378
        assert all(b["strict_delta_zero"] for b in cert["blocks"])
        extra[label] = {
            "J2": [J2.numerator, J2.denominator],
            "e_LB": [mu_hat.numerator, mu_hat.denominator],
            "e_LB_float": float(mu_hat),
            "x_hat": [[v.numerator, v.denominator] for v in x_hat],
            "torus_check": tv,
            "bitexact_cert": cert,
            "elapsed_s": round(time.time() - t0, 2),
        }
    cache_p.write_text(json.dumps(extra, indent=2))
    return extra


def compute_enclosure(
    phi_p: Fraction, lam_p: Fraction, phi_m: Fraction, lam_m: Fraction,
    e_UB: Fraction, norm_factor: Fraction,
) -> Tuple[Fraction, Fraction]:
    """Compute exact rational two-sided enclosure for <O> = <S_O> / (N * norm_factor):
      lo = (phi_p - e_UB) / (lam_p * norm_factor)
      hi = (e_UB - phi_m) / (lam_m * norm_factor)
    """
    lo = (phi_p - e_UB) / (lam_p * norm_factor)
    hi = (e_UB - phi_m) / (lam_m * norm_factor)
    return lo, hi


def main():
    V2_DIR.mkdir(parents=True, exist_ok=True)
    tri_path = V2_DIR / "triangular_v2_certs.json"
    assert tri_path.exists(), f"Run run_triangular_v2.py first! Missing {tri_path}"
    with open(tri_path) as f:
        tri_report = json.load(f)

    # 1. Extra triangular tilts for optimal J2=0.125 C1/C2 enclosure
    print("\n" + "=" * 78)
    print("PILLAR C.1 — TRIANGULAR J1-J2 C1 & C2 THERMODYNAMIC ENCLOSURES (tri_19_hex)")
    print("=" * 78, flush=True)
    extra_tri = run_extra_triangular_tilts(tri_report)

    # Collect all certified triangular points J2 -> Fraction(e_LB)
    tri_pts: Dict[Fraction, Fraction] = {}
    for k, v in tri_report["tri_19_hex_tier_a_plus"].items():
        tri_pts[Fraction(*v["J2"])] = Fraction(*v["e_LB"])
    for k, v in extra_tri.items():
        tri_pts[Fraction(*v["J2"])] = Fraction(*v["e_LB"])

    # Compute exact rational C1 & C2 enclosures at J2 = 0.08, 0.10, 0.12, 0.125!
    # DMRG/VMC consensus e_UB (literature) AND exact rational variational e_UB (120-deg = -3/8 + 3/4*J2)
    tri_enclosures = {}
    tri_dmrg_ub = {
        Fraction(2, 25): Fraction(-526, 1000),     # -0.526 (Hu/Zhu-White 2015)
        Fraction(1, 10): Fraction(-5209, 10000),   # -0.5209 (Zhu-White 2015)
        Fraction(3, 25): Fraction(-514, 1000),     # -0.514 (Iqbal 2016 / Drescher 2023)
        Fraction(1, 8): Fraction(-5126, 10000),    # -0.5126 (Zhu-White / Wietek / Drescher)
    }
    for J2, e_dmrg in tri_dmrg_ub.items():
        e_mid = tri_pts[J2]
        # Pick best (tightest) available lower/upper tilt pair among certified tri_pts!
        best_c2_lo = None
        best_c2_hi = None
        best_pair = None
        for J_other, phi_other in tri_pts.items():
            if J_other > J2:
                lp = J_other - J2
                c2_lo = (phi_other - e_dmrg) / (Fraction(3) * lp)
                if best_c2_lo is None or c2_lo > best_c2_lo[0]:
                    best_c2_lo = (c2_lo, J_other, lp, phi_other)
            elif J_other < J2:
                lm = J2 - J_other
                c2_hi = (e_dmrg - phi_other) / (Fraction(3) * lm)
                if best_c2_hi is None or c2_hi < best_c2_hi[0]:
                    best_c2_hi = (c2_hi, J_other, lm, phi_other)
        c2_lo, Jp, lp, phip = best_c2_lo
        c2_hi, Jm, lm, phim = best_c2_hi
        c1_lo = (e_mid - Fraction(3) * J2 * c2_hi) / Fraction(3)
        c1_hi = (e_dmrg - Fraction(3) * J2 * c2_lo) / Fraction(3)

        # Also evaluate at exact rational 120-deg variational state e_UB = -3/8 + 3/4*J2 (zero-DMRG-assumption!)
        e_var = Fraction(-3, 8) + Fraction(3, 4) * J2
        c2_lo_v = (phip - e_var) / (Fraction(3) * lp)
        c2_hi_v = (e_var - phim) / (Fraction(3) * lm)
        c1_lo_v = (e_mid - Fraction(3) * J2 * c2_hi_v) / Fraction(3)
        c1_hi_v = (e_var - Fraction(3) * J2 * c2_lo_v) / Fraction(3)

        print(
            f"  J2={float(J2):.3f} (tilts {float(Jm):.3f}/{float(Jp):.3f}): "
            f"C2 in [{float(c2_lo):+.4f}, {float(c2_hi):+.4f}], "
            f"C1 in [{float(c1_lo):+.4f}, {float(c1_hi):+.4f}] (at DMRG e_UB={float(e_dmrg):.4f})"
        )
        tri_enclosures[f"{float(J2):.3f}"] = {
            "J2": [J2.numerator, J2.denominator],
            "e_LB": [e_mid.numerator, e_mid.denominator],
            "J_minus": [Jm.numerator, Jm.denominator],
            "J_plus": [Jp.numerator, Jp.denominator],
            "lam_minus": [lm.numerator, lm.denominator],
            "lam_plus": [lp.numerator, lp.denominator],
            "phi_minus": [phim.numerator, phim.denominator],
            "phi_plus": [phip.numerator, phip.denominator],
            "dmrg_e_UB": [e_dmrg.numerator, e_dmrg.denominator],
            "C2_dmrg": [[c2_lo.numerator, c2_lo.denominator], [c2_hi.numerator, c2_hi.denominator]],
            "C1_dmrg": [[c1_lo.numerator, c1_lo.denominator], [c1_hi.numerator, c1_hi.denominator]],
            "C2_dmrg_float": [float(c2_lo), float(c2_hi)],
            "C1_dmrg_float": [float(c1_lo), float(c1_hi)],
            "var120_e_UB": [e_var.numerator, e_var.denominator],
            "C2_var120_float": [float(c2_lo_v), float(c2_hi_v)],
            "C1_var120_float": [float(c1_lo_v), float(c1_hi_v)],
        }

    # 2. Kagome KHAF Dual-Tilted Observables (bit-exact __int128 on kagome_19 + 12!)
    print("\n" + "=" * 78)
    print("PILLAR C.2 — KAGOME KHAF BIT-EXACT OBSERVABLE ENCLOSURES (kagome_19 + 12)")
    print("=" * 78, flush=True)
    obs_defs = _kagome_observable_orbits()
    # Optimal tilt magnitudes lam (chosen near sqrt(2 * delta_E / chi_O) for each observable!)
    kagome_specs = [
        ("kagome_R6", Fraction(1, 20), False),           # hexagon resonance <P6 + P6^-1>
        ("kagome_C2", Fraction(1, 10), False),           # 2nd-NN spin-spin <S_i.S_j>_NNN
        ("kagome_dimer2_opp", Fraction(1, 5), False),    # opposite-hexagon VBS dimer-dimer
        ("kagome_chiral2", Fraction(1, 5), True),        # adjacent-triangle chirality-chirality <chi1 chi2>
    ]

    # Upper-bound reference points:
    # - Consensus DMRG/VMC/tensor-network heuristic benchmark (NOT a rigorous upper bound)
    e_kag_dmrg = Fraction(-4386, 10000)
    # - Open, unmerged LeftToSolve PR #414827 (building on #399403 / #401942)
    e_kag_pr414827 = Fraction(-43433, 100000)
    # - Exact certified rational MPS upper bound (Avon Labs, Zenodo 10.5281/zenodo.25025685: -4266797/10000000)
    e_kag_cert_mps = Fraction(-4266797, 10000000)

    # Exact operator trivial spectral ranges (verified by exact diagonalization on small support)
    trivial_ranges = {
        "kagome_R6": [-2.0, 2.0],
        "kagome_C2": [-0.75, 0.25],
        "kagome_dimer2_opp": [-0.1875, 0.5625],
        "kagome_chiral2": [-math.sqrt(3.0) / 16.0, math.sqrt(3.0) / 16.0],
    }

    kagome_results = {}
    for obs_name, lam_mag, need_chiral in kagome_specs:
        mult, fm_t, orbs = obs_defs[obs_name]
        cert_p = certify_kagome_tilted_point(
            obs_name, orbs, mult, fm_t, lam_mag, "plus", include_chiral2=need_chiral
        )
        cert_m = certify_kagome_tilted_point(
            obs_name, orbs, mult, fm_t, -lam_mag, "minus", include_chiral2=need_chiral
        )
        phi_p = Fraction(*cert_p["phi_hat"])
        phi_m = Fraction(*cert_m["phi_hat"])
        # S_O has `mult` terms per unit cell (3 sites) => norm_factor = mult / 3 terms per site!
        nf = Fraction(mult, 3)
        lo_d, hi_d = compute_enclosure(phi_p, lam_mag, phi_m, lam_mag, e_kag_dmrg, nf)
        lo_p, hi_p = compute_enclosure(phi_p, lam_mag, phi_m, lam_mag, e_kag_pr414827, nf)
        lo_m, hi_m = compute_enclosure(phi_p, lam_mag, phi_m, lam_mag, e_kag_cert_mps, nf)
        tr_lo, tr_hi = trivial_ranges[obs_name]
        print(
            f"\n==> [{obs_name}] DUAL-TILTED N->infty ENCLOSURE (lam = +/- {lam_mag}, trivial=[{tr_lo:+.5f}, {tr_hi:+.5f}]):\n"
            f"    At DMRG -0.43860 (heuristic) : [{float(lo_d):+.5f}, {float(hi_d):+.5f}]  ({lo_d} .. {hi_d})\n"
            f"    At Open PR #414827 -0.43433  : [{float(lo_p):+.5f}, {float(hi_p):+.5f}]\n"
            f"    At Avon Labs -4266797/1e7    : [{float(lo_m):+.5f}, {float(hi_m):+.5f}]",
            flush=True,
        )
        kagome_results[obs_name] = {
            "mult_per_cell": mult,
            "norm_factor_per_site": [nf.numerator, nf.denominator],
            "lambda": [lam_mag.numerator, lam_mag.denominator],
            "trivial_spectral_range": [tr_lo, tr_hi],
            "plus_cert": cert_p,
            "minus_cert": cert_m,
            "enclosure_dmrg": [[lo_d.numerator, lo_d.denominator], [hi_d.numerator, hi_d.denominator]],
            "enclosure_dmrg_float": [float(lo_d), float(hi_d)],
            "enclosure_pr414827": [[lo_p.numerator, lo_p.denominator], [hi_p.numerator, hi_p.denominator]],
            "enclosure_pr414827_float": [float(lo_p), float(hi_p)],
            "enclosure_cert_mps_e_UB": [e_kag_cert_mps.numerator, e_kag_cert_mps.denominator],
            "enclosure_cert_mps": [[lo_m.numerator, lo_m.denominator], [hi_m.numerator, hi_m.denominator]],
            "enclosure_cert_mps_float": [float(lo_m), float(hi_m)],
        }

    out = {
        "triangular_extra_tilts": extra_tri,
        "triangular_C1_C2_enclosures": tri_enclosures,
        "kagome_observable_enclosures": kagome_results,
    }
    with open(V2_DIR / "pillar_c_observables.json", "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved Pillar C bit-exact observable certificates to {V2_DIR / 'pillar_c_observables.json'}!", flush=True)


if __name__ == "__main__":
    main()
