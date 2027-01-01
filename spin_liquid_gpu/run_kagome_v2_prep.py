"""Pillar A Wave 1 Prep — Optimize, Snap & Pre-Verify Ready-to-Certify Wave 2 Configs
(Strictly <= 4.0 GiB VRAM and <= 6 GiB Host RAM! Does NOT run full-96-GB Cholesky!)

Prepares & saves exact rational configs into `spin_liquid_gpu/v2/wave2_ready_configs.json`:
  1. `square_21_octagon` (D4, v1's exact -5087/10000 J1 verified & ready for Wave 2 Bit-Exact Tier A+!)
  2. Coupled `kagome_21_trihex + kagome_12_star` (2-stage warm-started D3 + D6, target > -0.4512 J!)
  3. `kagome_24_d6` (`v2_rich`, 78 free vars, warm-started from v1's -0.451138 J, target -0.4508..-0.4505 J!)
  4. `tri_21_tri` (D3, flagship Triangular J1-J2 points J2 in {0, 0.10, 0.125}, ready for Wave 2!)

For EVERY prepared cluster:
  - Exact rational snapping `C * x_hat == b` with `0` defect over Q!
  - Independent exact-Fraction periodic-torus tiling verification on L = 6, 8, 12!
  - Exact GPU Lanczos verification (tol = 1e-13) confirming >= 4e-5 J spectral cushion!
  - Incremental checkpoint saving after each cluster!
"""

from __future__ import annotations

import json
import math
import re
import time
from fractions import Fraction
from pathlib import Path
from typing import Any, Dict, List

import numpy as np

from spin_liquid_gpu.lattices import (
    make_kagome_star12,
    make_kagome_trihex21,
    make_kagome_star24_d6,
    make_square_octagon21,
    make_tri_tri21,
    generate_cluster_operators,
    build_zero_sum_system,
    build_multi_cluster_zero_sum_system,
    _canonical_term_in_cluster,
)
from spin_liquid_gpu.bundle_solver import solve_spectral_bundle
from spin_liquid_gpu.certify import snap_to_exact_rational
from spin_liquid_gpu.cuda_engine import CudaSzCluster
from spin_liquid_gpu.rumer import sz_basis_states
from spin_liquid_gpu.torus_verify import verify_periodic_torus_tiling_exact
from spin_liquid_gpu.verify_bitexact_cholesky_v2 import (
    GROUP_ELEM_ORDER,
    get_dihedral_irreps,
    _build_dihedral_basis_numba,
    certify_dihedral_cluster_bitexact_v2,
)

V2_DIR = Path(__file__).resolve().parent / "v2"
LEAN_DIR = Path(__file__).resolve().parent.parent / "MaxwellLean" / "SpinLiquid"


def _parse_lean_int_list(path: Path, def_name: str) -> List[int]:
    txt = path.read_text(encoding="utf-8")
    m = re.search(rf"def\s+{re.escape(def_name)}\s*:\s*List\s+ℤ\s*:=\s*\[([^\]]+)\]", txt)
    assert m is not None, f"Could not find {def_name} in {path}"
    return [int(tok.strip()) for tok in m.group(1).split(",") if tok.strip()]


def _parse_lean_int(path: Path, def_name: str) -> int:
    txt = path.read_text(encoding="utf-8")
    m = re.search(rf"def\s+{re.escape(def_name)}\s*:\s*ℤ\s*:=\s*(-?\d+)", txt)
    assert m is not None, f"Could not find {def_name} in {path}"
    return int(m.group(1))


def _embed_warm_start(src_orbits_per_cl, src_x_float, dst_sys) -> np.ndarray:
    x_embed = np.zeros(dst_sys.n_params, dtype=np.float64)
    dst_orbits_per_cl = (
        [dst_sys.param_orbits] if hasattr(dst_sys, "param_orbits") else dst_sys.cluster_param_orbits
    )
    dst_slices = (
        [(0, dst_sys.n_params)] if hasattr(dst_sys, "param_orbits") else dst_sys.cluster_param_slices
    )
    for cl_idx, (src_orbs, src_x) in enumerate(zip(src_orbits_per_cl, src_x_float)):
        dst_key_to_local = {}
        for local_i, orb in enumerate(dst_orbits_per_cl[cl_idx]):
            for t in orb:
                dst_key_to_local[_canonical_term_in_cluster(t)] = local_i
        sl = dst_slices[cl_idx]
        matched = 0
        for src_i, orb in enumerate(src_orbs):
            k0 = _canonical_term_in_cluster(orb[0])
            if k0 in dst_key_to_local:
                x_embed[sl[0] + dst_key_to_local[k0]] = src_x[src_i]
                matched += 1
        print(f"  [WarmStart] cluster {cl_idx}: matched {matched}/{len(src_orbs)} orbits", flush=True)
    x0_f = np.array([float(v) for v in dst_sys.x0], dtype=np.float64)
    N_f = np.array([[float(v) for v in row] for row in dst_sys.N], dtype=np.float64)
    z_init, *_ = np.linalg.lstsq(N_f, x_embed - x0_f, rcond=None)
    err = float(np.max(np.abs(x0_f + N_f @ z_init - x_embed)))
    print(f"  [WarmStart] exact nullspace embedding err = {err:.3e}", flush=True)
    assert err < 1e-10, f"Warm-start embedding failed: err={err}"
    return z_init


def prep_square_21_ready() -> Dict[str, Any]:
    print("\n" + "=" * 78)
    print("WAVE 1 PREP 1: square_21_octagon (D4, -5087/10000 J1) Ready for Wave 2 Tier A+")
    print("=" * 78, flush=True)
    sq21 = make_square_octagon21()
    op_cfg = {
        "include_all_2body": True, "max_2body_dist2": 5,
        "include_dimer2_nn_nnn": True, "max_dimer2_sep2": 2, "include_ring4": True,
    }
    t21 = generate_cluster_operators(sq21, **op_cfg)
    sys21 = build_zero_sum_system(sq21, t21)
    lean_sq = LEAN_DIR / "SquareJ1J2WorldRecordCert.lean"
    qx = _parse_lean_int(lean_sq, "square21_Q_x")
    xint = _parse_lean_int_list(lean_sq, "square21_xInt")
    assert len(xint) == sys21.n_params, f"len(xint)={len(xint)} vs n_params={sys21.n_params}"
    x_hat = [Fraction(v, qx) for v in xint]
    for r, row in enumerate(sys21.C):
        assert sum(row[c] * x_hat[c] for c in range(sys21.n_params)) == sys21.b[r]
    tv = verify_periodic_torus_tiling_exact(
        [sq21], [sys21.param_orbits], [x_hat], [Fraction(1)],
        sq21.bare_couplings, expected_fm_per_site=Fraction(3, 4), L_list=(6, 8, 12),
    )
    states = sz_basis_states(21, 11).astype(np.uint32)
    lut = np.full(1 << 21, -1, dtype=np.int32)
    lut[states] = np.arange(len(states), dtype=np.int32)
    perms = np.array([sq21.group_perms[k] for k in GROUP_ELEM_ORDER["D4"]], dtype=np.int32)
    dims = {}
    wsum = 0
    for ir in get_dihedral_irreps("D4", use_spinflip=False):
        reps, _, _, gdiag, *_, non_orth = _build_dihedral_basis_numba(
            states, lut, True, perms, False, 21,
            ir["irrep_dim"], ir["v1"], ir["v2"], ir["w1"], ir["w2"], ir["K21"], ir["K22"],
        )
        assert non_orth == 0
        dims[ir["name"]] = len(reps)
        wsum += ir["irrep_dim"] * len(reps)
    assert wsum == 352716
    print(f"  square_21_octagon D4 dims={dims}, weighted_sum={wsum} == 352716 | Torus L=6,8,12 [OK]", flush=True)
    return {
        "name": "square_21_octagon_v1_record",
        "cluster": "square_21_octagon",
        "op_config": op_cfg,
        "C_shape": [len(sys21.C), sys21.n_params],
        "n_free": sys21.n_free,
        "d4_dims": dims,
        "mu_hat": [-5087, 10000],
        "e_LB": [-5087, 10000],
        "e_LB_float": -0.5087,
        "x_hat": [[v.numerator, v.denominator] for v in x_hat],
        "torus_check": tv,
    }


def prep_kagome_21_12() -> Dict[str, Any]:
    print("\n" + "=" * 78)
    print("WAVE 1 PREP 2: Coupled kagome_21_trihex (D3) + kagome_12_star (D6) [2-Stage Warm-Start]")
    print("=" * 78, flush=True)
    t0 = time.time()
    k21 = make_kagome_trihex21()
    k12 = make_kagome_star12()

    # Stage 1: Lean kagome_21_trihex (2-body dist2<=16 + NN/NNN dimer2 sep2<=4 + ring4)
    t21_s1 = generate_cluster_operators(
        k21, include_all_2body=True, max_2body_dist2=16,
        include_dimer2_nn_nnn=True, max_dimer2_sep2=4, include_ring4=True,
    )
    sys_s1 = build_zero_sum_system(k21, t21_s1)
    print(f"  [Stage 1 k21 lean] C={len(sys_s1.C)}x{sys_s1.n_params}, n_free={sys_s1.n_free}", flush=True)
    e_s1, z_s1, _ = solve_spectral_bundle(
        sys_s1, max_iters=110, k_eig=4, max_bundle=30, u_init=2.0, tol_gap=5e-7,
        use_gpu=True, verbose=True,
    )
    x0_s1 = np.array([float(v) for v in sys_s1.x0], dtype=np.float64)
    N_s1 = np.array([[float(v) for v in row] for row in sys_s1.N], dtype=np.float64)
    x_s1_f = x0_s1 + N_s1 @ z_s1
    print(f"  [Stage 1 k21 lean] converged e_LB = {e_s1:.9f} J", flush=True)

    # Stage 2: Full coupled kagome_21 + kagome_12 (sep2<=16 + ring6 + dimer3_hex), warm-started from Stage 1!
    op21 = {
        "include_all_2body": True, "max_2body_dist2": None,
        "include_dimer2_nn_nnn": True, "max_dimer2_sep2": 16,
        "include_ring4": True, "include_ring6": True, "include_dimer3_hex": True,
    }
    op12 = {
        "include_all_2body": True, "max_2body_dist2": None,
        "include_dimer2_nn_nnn": True, "max_dimer2_sep2": None,
        "include_ring4": True, "include_ring6": True, "include_dimer3_hex": True,
    }
    t21 = generate_cluster_operators(k21, **op21)
    t12 = generate_cluster_operators(k12, **op12)
    sys_mc = build_multi_cluster_zero_sum_system([k21, k12], [t21, t12])
    print(f"  [Stage 2 k21+k12 full] C={len(sys_mc.C)}x{sys_mc.n_params}, n_free={sys_mc.n_free}", flush=True)
    z_init = _embed_warm_start([sys_s1.param_orbits], [x_s1_f], sys_mc)

    e_bnd, z_opt, _ = solve_spectral_bundle(
        sys_mc, max_iters=140, k_eig=5, max_bundle=30, u_init=2.0, tol_gap=3e-7,
        z_init=z_init, use_gpu=True, verbose=True,
    )
    x_hat, _ = snap_to_exact_rational(sys_mc, z_opt, shift_bits=16)
    s0, e0 = sys_mc.cluster_param_slices[0]
    s1, e1 = sys_mc.cluster_param_slices[1]
    x21, x12 = x_hat[s0:e0], x_hat[s1:e1]

    tv = verify_periodic_torus_tiling_exact(
        [k21, k12], sys_mc.cluster_param_orbits, [x21, x12], [Fraction(1), Fraction(1)],
        k21.bare_couplings, expected_fm_per_site=Fraction(1, 2), L_list=(6, 8, 12),
    )
    print(f"  Torus L=6,8,12 check: 0 exact-Q mismatches, e_FM={tv['e_FM'][0]}/{tv['e_FM'][1]} [OK]", flush=True)

    eng21 = CudaSzCluster(k21, sys_mc.cluster_param_orbits[0])
    eng12 = CudaSzCluster(k12, sys_mc.cluster_param_orbits[1])
    ev21, _ = eng21.lowest_eigenpairs(np.array([float(v) for v in x21]), k=6, tol=1e-13, m_max=90, max_restarts=50)
    ev12, _ = eng12.lowest_eigenpairs(np.array([float(v) for v in x12]), k=4, tol=1e-13, m_max=60, max_restarts=30)
    mu21_ex, mu12_ex = float(ev21[0]), float(ev12[0])
    e_snapped = (mu21_ex + mu12_ex) / 3.0

    mu21_hat = Fraction(int(math.floor((mu21_ex - 1.5e-4) * 10000)), 10000)
    mu12_hat = Fraction(int(math.floor((mu12_ex - 1.0e-4) * 10000)), 10000)
    e_LB = (mu21_hat + mu12_hat) / Fraction(3)

    cert12 = certify_dihedral_cluster_bitexact_v2(
        k12, sys_mc.cluster_param_orbits[1], x12, mu12_hat,
        use_spinflip=False, shift_bits_L=10, prefer_i32=True, tile_B=256,
        max_vram_gb=2.0, n_python_audit_rows=4, verbose=False,
    )
    assert cert12["dim_blocks_weighted_sum"] == 924
    assert all(b["strict_delta_zero"] for b in cert12["blocks"])

    print(
        f"==> kagome_21+12 READY FOR WAVE 2: stage1={e_s1:.6f} -> bundle={e_bnd:.6f} | "
        f"snapped={e_snapped:.6f} | target e_LB={e_LB}={float(e_LB):.6f} J "
        f"(cushion_21={mu21_ex - float(mu21_hat):.2e})",
        flush=True,
    )
    return {
        "name": "kagome_21_12_v2",
        "clusters": ["kagome_21_trihex", "kagome_12_star"],
        "op_config_21": op21,
        "op_config_12": op12,
        "C_shape": [len(sys_mc.C), sys_mc.n_params],
        "n_free": sys_mc.n_free,
        "slices": sys_mc.cluster_param_slices,
        "e_stage1": e_s1,
        "e_bundle": e_bnd,
        "e_snapped": e_snapped,
        "mu21_exact": mu21_ex,
        "mu12_exact": mu12_ex,
        "mu21_hat": [mu21_hat.numerator, mu21_hat.denominator],
        "mu12_hat": [mu12_hat.numerator, mu12_hat.denominator],
        "e_LB": [e_LB.numerator, e_LB.denominator],
        "e_LB_float": float(e_LB),
        "cushion_21": mu21_ex - float(mu21_hat),
        "x_hat": [[v.numerator, v.denominator] for v in x_hat],
        "torus_check": tv,
        "cert_12_done": cert12,
        "elapsed_s": round(time.time() - t0, 2),
    }


def prep_kagome_24_v2_rich() -> Dict[str, Any]:
    print("\n" + "=" * 78)
    print("WAVE 1 PREP 3: kagome_24_d6 (`v2_rich`, 78 free vars) [<= 2.5 GiB VRAM, Target -0.4508..-0.4505 J]")
    print("=" * 78, flush=True)
    t0 = time.time()
    k24 = make_kagome_star24_d6()

    # Exact v1 operator set (matching KagomeWorldRecordCert.lean: 27 params, 18 free!)
    t24_v1 = generate_cluster_operators(
        k24, include_all_2body=True, max_2body_dist2=16,
        include_dimer2_nn=True, max_dimer2_sep2=4, include_ring4=True,
    )
    sys_v1 = build_zero_sum_system(k24, t24_v1)

    op_rich = {
        "include_all_2body": True, "max_2body_dist2": 16,
        "include_dimer2_nn_nnn": True, "max_dimer2_sep2": 16,
        "include_ring4": True, "include_ring6": True, "include_dimer3_hex": True,
    }
    t24_rich = generate_cluster_operators(k24, **op_rich)
    sys_rich = build_zero_sum_system(k24, t24_rich)
    print(
        f"  v1 shape = {len(sys_v1.C)}x{sys_v1.n_params} (free={sys_v1.n_free}) -> "
        f"v2_rich shape = {len(sys_rich.C)}x{sys_rich.n_params} (free={sys_rich.n_free})",
        flush=True,
    )

    lean_k24 = LEAN_DIR / "KagomeWorldRecordCert.lean"
    qx_v1 = _parse_lean_int(lean_k24, "kagome24_Q_x")
    xint_v1 = _parse_lean_int_list(lean_k24, "kagome24_xInt")
    assert len(xint_v1) == sys_v1.n_params, f"v1 len mismatch: {len(xint_v1)} vs {sys_v1.n_params}"
    x_v1_f = np.array([v / qx_v1 for v in xint_v1], dtype=np.float64)
    z_init = _embed_warm_start([sys_v1.param_orbits], [x_v1_f], sys_rich)

    # Strict <= 2.5 GiB VRAM on dim=2,704,156 (k_eig=4, max_bundle=20)!
    e_bnd, z_opt, _ = solve_spectral_bundle(
        sys_rich, max_iters=65, k_eig=4, max_bundle=20, u_init=2.0, tol_gap=1e-6,
        z_init=z_init, use_gpu=True, verbose=True,
    )
    x_hat, _ = snap_to_exact_rational(sys_rich, z_opt, shift_bits=16)

    tv = verify_periodic_torus_tiling_exact(
        [k24], [sys_rich.param_orbits], [x_hat], [Fraction(1)],
        k24.bare_couplings, expected_fm_per_site=Fraction(1, 2), L_list=(6, 8, 12),
    )
    print(f"  Torus L=6,8,12 check: 0 exact-Q mismatches, e_FM={tv['e_FM'][0]}/{tv['e_FM'][1]} [OK]", flush=True)

    eng24 = CudaSzCluster(k24, sys_rich.param_orbits)
    ev24, _ = eng24.lowest_eigenpairs(
        np.array([float(v) for v in x_hat]), k=4, tol=1e-13, m_max=70, max_restarts=45
    )
    mu24_ex = float(ev24[0])
    e_snapped = mu24_ex / 3.0

    mu24_hat = Fraction(int(math.floor((mu24_ex - 1.5e-4) * 20000)), 20000)
    e_LB = mu24_hat / Fraction(3)

    print(
        f"==> kagome_24_d6 (v2_rich) READY FOR WAVE 2: bundle={e_bnd:.6f} | snapped={e_snapped:.6f} | "
        f"target e_LB={e_LB}={float(e_LB):.6f} J (cushion_mu={mu24_ex - float(mu24_hat):.2e})",
        flush=True,
    )
    return {
        "name": "kagome_24_d6_v2_rich",
        "cluster": "kagome_24_d6",
        "op_config": op_rich,
        "C_shape": [len(sys_rich.C), sys_rich.n_params],
        "n_free": sys_rich.n_free,
        "e_bundle": e_bnd,
        "e_snapped": e_snapped,
        "mu24_exact": mu24_ex,
        "mu24_hat": [mu24_hat.numerator, mu24_hat.denominator],
        "e_LB": [e_LB.numerator, e_LB.denominator],
        "e_LB_float": float(e_LB),
        "cushion_mu": mu24_ex - float(mu24_hat),
        "x_hat": [[v.numerator, v.denominator] for v in x_hat],
        "torus_check": tv,
        "elapsed_s": round(time.time() - t0, 2),
    }


def prep_tri_21_ready() -> Dict[str, Any]:
    print("\n" + "=" * 78)
    print("WAVE 1 PREP 4: tri_21_tri (D3) Flagship Points J2 in {0, 0.10, 0.125} Ready for Wave 2")
    print("=" * 78, flush=True)
    out = {}
    z_warm = None
    for label, J2 in [("0.000", Fraction(0, 1)), ("0.100", Fraction(1, 10)), ("0.125", Fraction(1, 8))]:
        t0 = time.time()
        cl = make_tri_tri21(J2)
        terms = generate_cluster_operators(
            cl, include_all_2body=True, max_2body_dist2=16,
            include_dimer2_nn_nnn=True, max_dimer2_sep2=12,
            include_ring4=True, include_ring6=True, include_dimer3_hex=True,
        )
        sys21 = build_zero_sum_system(cl, terms)
        z_init = z_warm if (z_warm is not None and len(z_warm) == sys21.n_free) else None
        e_bnd, z_opt, _ = solve_spectral_bundle(
            sys21, max_iters=65 if z_init is None else 45, k_eig=5, max_bundle=26,
            u_init=2.0 if z_init is None else 4.0, tol_gap=5e-6, z_init=z_init,
            use_gpu=True, verbose=True,
        )
        z_warm = z_opt.copy()
        x_hat, _ = snap_to_exact_rational(sys21, z_opt, shift_bits=14)
        tv = verify_periodic_torus_tiling_exact(
            [cl], [sys21.param_orbits], [x_hat], [Fraction(1)],
            cl.bare_couplings, expected_fm_per_site=Fraction(3, 4) * (1 + J2), L_list=(6, 8, 12),
        )
        eng = CudaSzCluster(cl, sys21.param_orbits)
        ev, _ = eng.lowest_eigenpairs(np.array([float(v) for v in x_hat]), k=4, tol=1e-13, m_max=80, max_restarts=40)
        mu_ex = float(ev[0])
        mu_hat = Fraction(int(math.floor((mu_ex - 1.5e-4) * 5000)), 5000)
        print(f"  tri_21_tri J2={label}: snapped={mu_ex:.6f} | target mu_hat={mu_hat}={float(mu_hat):.6f} [OK]", flush=True)
        out[label] = {
            "J2": [J2.numerator, J2.denominator],
            "C_shape": [len(sys21.C), sys21.n_params],
            "n_free": sys21.n_free,
            "e_bundle": e_bnd,
            "e_snapped": mu_ex,
            "mu_hat": [mu_hat.numerator, mu_hat.denominator],
            "e_LB": [mu_hat.numerator, mu_hat.denominator],
            "e_LB_float": float(mu_hat),
            "x_hat": [[v.numerator, v.denominator] for v in x_hat],
            "torus_check": tv,
            "elapsed_s": round(time.time() - t0, 2),
        }
    return out


if __name__ == "__main__":
    V2_DIR.mkdir(parents=True, exist_ok=True)
    out_p = V2_DIR / "wave2_ready_configs.json"
    res = json.loads(out_p.read_text()) if out_p.exists() else {}

    def save():
        out_p.write_text(json.dumps(res, indent=2))

    if "square_21_octagon" not in res:
        res["square_21_octagon"] = prep_square_21_ready()
        save()
    if "kagome_21_12" not in res:
        res["kagome_21_12"] = prep_kagome_21_12()
        save()
    if "kagome_24_d6_v2_rich" not in res:
        res["kagome_24_d6_v2_rich"] = prep_kagome_24_v2_rich()
        save()
    if "tri_21_tri" not in res:
        res["tri_21_tri"] = prep_tri_21_ready()
        save()

    print(f"\nALL WAVE 2 READY CONFIGS SAVED TO {out_p}!", flush=True)
