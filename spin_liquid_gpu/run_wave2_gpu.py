"""Wave 2A Full-96GB-Blackwell World-Record Smash Driver (CUDA sm_120).

Optimizes and exact-Q-snaps thermodynamic-limit (N -> inf) lower bounds for:
  1. 2D Spin-1/2 Kagome Heisenberg Antiferromagnet (KHAF, J = 1):
     - Target to smash: Bright Burrow Labs (Dec 2026) = -11297/25000 = -0.451880000 J
     - Clusters: 19-site Double-Star (D2), Coupled 19+12, 21-site Tri-Hexagon (D3),
       Coupled 21+19+12, and 24-site Tri-Star (D3) + 12-site Star (D6)!
  2. 2D Spin-1/2 Square J1-J2 Heisenberg (J2/J1 = 0.5):
     - Target to smash: -0.509 J1 (targeting -0.506 to -0.502 J1!)
     - Clusters: 18-site Diamond (expanded 2+4-body), 21-site D4 Octagon (5x5 minus 4 corners)!

All evaluations run on full S^z = (n mod 2)/2 via GPU Thick-Restart Lanczos (monitoring EVERY
total-spin sector S simultaneously!), followed by exact rational nullspace projection
(C * x_hat == b identically in Q) and tight tol=1e-11 verification on the snapped Q vector!
"""

from __future__ import annotations

import json
import os
import time
from pathlib import Path
from fractions import Fraction
import numpy as np

from spin_liquid_gpu.lattices import (
    make_kagome_star12,
    make_kagome_doublestar19,
    make_kagome_trihex21,
    make_kagome_tristar24,
    make_kagome_star24_d6,
    make_square_diamond18,
    make_square_octagon21,
    generate_cluster_operators,
    build_zero_sum_system,
    build_multi_cluster_zero_sum_system,
)
from spin_liquid_gpu.bundle_solver import solve_spectral_bundle
from spin_liquid_gpu.cuda_engine import CudaSzCluster
from spin_liquid_gpu.certify import snap_to_exact_rational


OUT_DIR = Path(os.environ.get("SPINLIQUID_WAVE2_DIR", Path(__file__).resolve().parent / "wave2"))


def verify_snapped_exact_gpu(sys_obj, z_opt: np.ndarray, shift_bits: int = 20, k_eig: int = 4):
    """Snap z_opt -> exact Q via x_hat = x0 + N z_hat (verifies C x_hat == b in exact Fraction!)
    and re-evaluate true minimum eigenvalue across ALL spin sectors on GPU at tol=1e-11!
    """
    x_hat, z_hat = snap_to_exact_rational(sys_obj, z_opt, shift_bits=shift_bits)
    x_f = np.array([float(v) for v in x_hat], dtype=np.float64)

    if hasattr(sys_obj, "clusters"):
        clusters = sys_obj.clusters
        weights = [float(w) for w in sys_obj.weights]
        slices = sys_obj.cluster_param_slices
        orbits = sys_obj.cluster_param_orbits
        m_uc = float(sys_obj.m_uc)
    else:
        clusters = [sys_obj.cluster]
        weights = [1.0]
        slices = [(0, sys_obj.n_params)]
        orbits = [sys_obj.param_orbits]
        m_uc = float(sys_obj.cluster.m_uc)

    mus = []
    gaps = []
    tot = 0.0
    for cl, w, (s, e), orbs in zip(clusters, weights, slices, orbits):
        eng = CudaSzCluster(cl, orbs)
        ev, _ = eng.lowest_eigenpairs(x_f[s:e], k=k_eig, tol=1e-11, m_max=70, max_restarts=30)
        mus.append(float(ev[0]))
        gaps.append([float(v) for v in ev[:4]])
        tot += w * float(ev[0])
        del eng
    e_exact = tot / m_uc
    return e_exact, mus, gaps, x_hat, z_hat


def save_run(name: str, sys_obj, e_bundle: float, z_opt: np.ndarray, shift_bits: int = 20):
    e_exact, mus, gaps, x_hat, z_hat = verify_snapped_exact_gpu(sys_obj, z_opt, shift_bits=shift_bits)
    rec = {
        "name": name,
        "e_bundle": float(e_bundle),
        "e_snapped_exact_q": float(e_exact),
        "mus": mus,
        "lowest_4_evals": gaps,
        "n_params": sys_obj.n_params,
        "n_free": sys_obj.n_free,
        "shift_bits": shift_bits,
        "x_hat": [(x.numerator, x.denominator) for x in x_hat],
        "z_hat": [(z.numerator, z.denominator) for z in z_hat],
    }
    with open(OUT_DIR / f"{name}.json", "w") as f:
        json.dump(rec, f)
    print(
        f">>> [{name}] BUNDLE={e_bundle:.9f} | EXACT-Q SNAPPED (C*x==b, tol=1e-11) = {e_exact:.9f} | mus={mus} <<<\n",
        flush=True,
    )
    return rec


def main():
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    summary = {}
    t_all = time.time()

    # ==========================================================================
    # PART 1: KAGOME KHAF WORLD-RECORD SMASH (BEAT -0.451880000 J!)
    # ==========================================================================
    kag12 = make_kagome_star12()
    kag19 = make_kagome_doublestar19()
    kag21 = make_kagome_trihex21()
    kag24 = make_kagome_tristar24()

    t12 = generate_cluster_operators(
        kag12, include_all_2body=True, max_2body_dist2=16,
        include_dimer2_nn=True, max_dimer2_sep2=12,
        include_ring4=True, include_ring6=True, include_dimer3_hex=True,
    )
    t19 = generate_cluster_operators(
        kag19, include_all_2body=True, max_2body_dist2=16,
        include_dimer2_nn=True, max_dimer2_sep2=12,
        include_ring4=True, include_ring6=True, include_dimer3_hex=True,
    )
    t21 = generate_cluster_operators(
        kag21, include_all_2body=True, max_2body_dist2=16,
        include_dimer2_nn=True, max_dimer2_sep2=12,
        include_ring4=True, include_ring6=True, include_dimer3_hex=True,
    )
    t24 = generate_cluster_operators(
        kag24, include_all_2body=True, max_2body_dist2=16,
        include_dimer2_nn=True, max_dimer2_sep2=4,
        include_ring4=True, include_ring6=True, include_dimer3_hex=True,
    )

    # 1A. Kagome 19-site Double-Star (D2)
    print("=" * 72, flush=True)
    print("1A. KAGOME 19-SITE DOUBLE-STAR (D2) ON BLACKWELL GPU", flush=True)
    print("=" * 72, flush=True)
    sys19 = build_zero_sum_system(kag19, t19)
    e19, z19, _ = solve_spectral_bundle(
        sys19, max_iters=80, k_eig=4, max_bundle=30, u_init=3.0, tol_gap=2e-6, use_gpu=True
    )
    summary["kagome_19"] = save_run("kagome_19", sys19, e19, z19)

    # 1B. Coupled Kagome 19 + 12 (unlocks 6-body hexagon ring & Kekule counterterms!)
    print("=" * 72, flush=True)
    print("1B. COUPLED KAGOME 19 + 12 (2+4+6-BODY) ON BLACKWELL GPU", flush=True)
    print("=" * 72, flush=True)
    sys19_12 = build_multi_cluster_zero_sum_system([kag19, kag12], [t19, t12])
    e19_12, z19_12, _ = solve_spectral_bundle(
        sys19_12, max_iters=80, k_eig=4, max_bundle=30, u_init=3.0, tol_gap=2e-6, use_gpu=True
    )
    summary["kagome_19_12"] = save_run("kagome_19_12", sys19_12, e19_12, z19_12)

    # 1C. Kagome 21-site Tri-Hexagon (D3)
    print("=" * 72, flush=True)
    print("1C. KAGOME 21-SITE TRI-HEXAGON (D3) ON BLACKWELL GPU", flush=True)
    print("=" * 72, flush=True)
    sys21 = build_zero_sum_system(kag21, t21)
    e21, z21, _ = solve_spectral_bundle(
        sys21, max_iters=80, k_eig=4, max_bundle=30, u_init=3.0, tol_gap=2e-6, use_gpu=True
    )
    summary["kagome_21"] = save_run("kagome_21", sys21, e21, z21)

    # 1D. Coupled Kagome 21 + 19 + 12 (3-cluster zero-sum!)
    print("=" * 72, flush=True)
    print("1D. COUPLED KAGOME 21 + 19 + 12 (3-CLUSTER) ON BLACKWELL GPU", flush=True)
    print("=" * 72, flush=True)
    sys21_19_12 = build_multi_cluster_zero_sum_system([kag21, kag19, kag12], [t21, t19, t12])
    e21_19_12, z21_19_12, _ = solve_spectral_bundle(
        sys21_19_12, max_iters=80, k_eig=4, max_bundle=28, u_init=4.0, tol_gap=3e-6, use_gpu=True
    )
    summary["kagome_21_19_12"] = save_run("kagome_21_19_12", sys21_19_12, e21_19_12, z21_19_12)

    # 1E. Kagome 24-site Tri-Star (D3, dim = 2,704,156!) + 12-site Star (D6)
    print("=" * 72, flush=True)
    print("1E. KAGOME 24-SITE TRI-STAR + 12-SITE STAR (dim=2.70M!) ON 96GB BLACKWELL", flush=True)
    print("=" * 72, flush=True)
    sys24_12 = build_multi_cluster_zero_sum_system([kag24, kag12], [t24, t12])
    e24_12, z24_12, _ = solve_spectral_bundle(
        sys24_12, max_iters=55, k_eig=3, max_bundle=22, u_init=4.0, tol_gap=1e-5, use_gpu=True
    )
    summary["kagome_24_12"] = save_run("kagome_24_12", sys24_12, e24_12, z24_12, shift_bits=20)

    # ==========================================================================
    # PART 2: SQUARE J1-J2 (J2/J1 = 0.5, N -> inf) WORLD-RECORD SMASH (< -0.509!)
    # ==========================================================================
    print("=" * 72, flush=True)
    print("2A. SQUARE J1-J2 18-SITE DIAMOND (EXPANDED 2+4-BODY) ON BLACKWELL GPU", flush=True)
    print("=" * 72, flush=True)
    sq18 = make_square_diamond18()
    sys_sq18 = build_zero_sum_system(
        sq18,
        generate_cluster_operators(
            sq18, include_all_2body=True, max_2body_dist2=5,
            include_dimer2_nn_nnn=True, max_dimer2_sep2=2, include_ring4=True,
        ),
    )
    e_sq18, z_sq18, _ = solve_spectral_bundle(
        sys_sq18, max_iters=80, k_eig=4, max_bundle=30, u_init=4.0, tol_gap=2e-6, use_gpu=True
    )
    summary["square_18_diamond"] = save_run("square_18_diamond", sys_sq18, e_sq18, z_sq18)

    print("=" * 72, flush=True)
    print("2B. SQUARE J1-J2 21-SITE D4 OCTAGON (5x5 MINUS CORNERS) ON BLACKWELL GPU", flush=True)
    print("=" * 72, flush=True)
    sq21 = make_square_octagon21()
    sys_sq21 = build_zero_sum_system(
        sq21,
        generate_cluster_operators(
            sq21, include_all_2body=True, max_2body_dist2=5,
            include_dimer2_nn_nnn=True, max_dimer2_sep2=2, include_ring4=True,
        ),
    )
    e_sq21, z_sq21, _ = solve_spectral_bundle(
        sys_sq21, max_iters=80, k_eig=4, max_bundle=30, u_init=4.0, tol_gap=2e-6, use_gpu=True
    )
    summary["square_21_octagon"] = save_run("square_21_octagon", sys_sq21, e_sq21, z_sq21)

    with open(OUT_DIR / "wave2_summary.json", "w") as f:
        json.dump(
            {k: {kk: vv for kk, vv in v.items() if kk not in ("x_hat", "z_hat")} for k, v in summary.items()},
            f,
            indent=2,
        )
    print("=" * 72, flush=True)
    print(f"WAVE 2A GPU SUITE COMPLETE in {time.time()-t_all:.1f}s!", flush=True)
    for k, v in summary.items():
        print(f"  {k:20s}: e_snapped = {v['e_snapped_exact_q']:.9f} (bundle = {v['e_bundle']:.9f})", flush=True)
    print("=" * 72, flush=True)


if __name__ == "__main__":
    main()
