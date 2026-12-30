"""Wave 2A Full-96GB-Blackwell Focused World-Record Smash Driver (CUDA sm_120).

Targets:
  1. Kagome KHAF (Beat Bright Burrow Dec 2026 WORLD RECORD = -11297/25000 = -0.451880000 J!):
     - 1A. Kagome 19-site Double-Star (D2) with rich 2-body + NN&NNN dimer2 + ring4
     - 1B. Kagome 21-site Tri-Hexagon (D3) with rich 2-body + NN&NNN dimer2 + ring4
     - 1C. Kagome 24-site Tri-Star (D3, dim=2,704,156!) SINGLE CLUSTER (100% weight on 24-site!)
     - 1D. Kagome 24-site Extended Star (D6, dim=2,704,156!) SINGLE CLUSTER
  2. Square J1-J2 (J2/J1 = 0.5, Beat -0.509 J1 -> target -0.506 to -0.502 J1!):
     - 2A. Square 18-site Diamond (NN&NNN dimer2 + ring4)
     - 2B. Square 21-site D4 Octagon (5x5 minus 4 corners, NN&NNN dimer2 + ring4)
"""

from __future__ import annotations

import json
import time
from pathlib import Path
import numpy as np

from spin_liquid_gpu.lattices import (
    make_kagome_doublestar19,
    make_kagome_trihex21,
    make_kagome_tristar24,
    make_kagome_star24_d6,
    make_square_diamond18,
    make_square_octagon21,
    generate_cluster_operators,
    build_zero_sum_system,
)
from spin_liquid_gpu.bundle_solver import solve_spectral_bundle
from spin_liquid_gpu.run_wave2_gpu import save_run, OUT_DIR


def main():
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    summary = {}
    t_all = time.time()

    # 1A. Kagome 19-site Double-Star (D2) with NN&NNN dimer2!
    print("=" * 72, flush=True)
    print("1A. KAGOME 19-SITE DOUBLE-STAR (D2, 2body + NN&NNN dimer2 + ring4)", flush=True)
    print("=" * 72, flush=True)
    kag19 = make_kagome_doublestar19()
    sys19 = build_zero_sum_system(
        kag19,
        generate_cluster_operators(
            kag19, include_all_2body=True, max_2body_dist2=16,
            include_dimer2_nn_nnn=True, max_dimer2_sep2=4, include_ring4=True,
        ),
    )
    e19, z19, _ = solve_spectral_bundle(
        sys19, max_iters=120, k_eig=4, max_bundle=32, u_init=2.0, tol_gap=1e-6, use_gpu=True
    )
    summary["kagome_19_rich"] = save_run("kagome_19_rich", sys19, e19, z19, shift_bits=20)

    # 1B. Kagome 21-site Tri-Hexagon (D3) with NN&NNN dimer2!
    print("=" * 72, flush=True)
    print("1B. KAGOME 21-SITE TRI-HEXAGON (D3, 2body + NN&NNN dimer2 + ring4)", flush=True)
    print("=" * 72, flush=True)
    kag21 = make_kagome_trihex21()
    sys21 = build_zero_sum_system(
        kag21,
        generate_cluster_operators(
            kag21, include_all_2body=True, max_2body_dist2=16,
            include_dimer2_nn_nnn=True, max_dimer2_sep2=4, include_ring4=True,
        ),
    )
    e21, z21, _ = solve_spectral_bundle(
        sys21, max_iters=120, k_eig=4, max_bundle=32, u_init=2.0, tol_gap=1e-6, use_gpu=True
    )
    summary["kagome_21_rich"] = save_run("kagome_21_rich", sys21, e21, z21, shift_bits=20)

    # 1C. Kagome 24-site Tri-Star (D3, dim = 2,704,156!) SINGLE CLUSTER!
    print("=" * 72, flush=True)
    print("1C. KAGOME 24-SITE TRI-STAR (D3, dim=2,704,156!) SINGLE CLUSTER ON 96GB BLACKWELL", flush=True)
    print("=" * 72, flush=True)
    kag24 = make_kagome_tristar24()
    sys24 = build_zero_sum_system(
        kag24,
        generate_cluster_operators(
            kag24, include_all_2body=True, max_2body_dist2=16,
            include_dimer2_nn=True, max_dimer2_sep2=4, include_ring4=True,
        ),
    )
    e24, z24, _ = solve_spectral_bundle(
        sys24, max_iters=70, k_eig=3, max_bundle=24, u_init=3.0, tol_gap=2e-6, use_gpu=True
    )
    summary["kagome_24_tristar"] = save_run("kagome_24_tristar", sys24, e24, z24, shift_bits=20)

    # 1D. Kagome 24-site Extended Star (D6, dim = 2,704,156!) SINGLE CLUSTER!
    print("=" * 72, flush=True)
    print("1D. KAGOME 24-SITE EXTENDED STAR (D6, dim=2,704,156!) SINGLE CLUSTER ON 96GB BLACKWELL", flush=True)
    print("=" * 72, flush=True)
    kag24d6 = make_kagome_star24_d6()
    sys24d6 = build_zero_sum_system(
        kag24d6,
        generate_cluster_operators(
            kag24d6, include_all_2body=True, max_2body_dist2=16,
            include_dimer2_nn=True, max_dimer2_sep2=4, include_ring4=True,
        ),
    )
    e24d6, z24d6, _ = solve_spectral_bundle(
        sys24d6, max_iters=70, k_eig=3, max_bundle=24, u_init=3.0, tol_gap=2e-6, use_gpu=True
    )
    summary["kagome_24_d6"] = save_run("kagome_24_d6", sys24d6, e24d6, z24d6, shift_bits=20)

    # 2A. Square J1-J2 18-site Diamond (expanded 2+4-body NN&NNN!)
    print("=" * 72, flush=True)
    print("2A. SQUARE J1-J2 18-SITE DIAMOND (2body + NN&NNN dimer2 + ring4)", flush=True)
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
        sys_sq18, max_iters=120, k_eig=4, max_bundle=32, u_init=2.0, tol_gap=1e-6, use_gpu=True
    )
    summary["square_18_rich"] = save_run("square_18_rich", sys_sq18, e_sq18, z_sq18, shift_bits=20)

    # 2B. Square J1-J2 21-site D4 Octagon (5x5 minus corners!)
    print("=" * 72, flush=True)
    print("2B. SQUARE J1-J2 21-SITE D4 OCTAGON (5x5 minus corners, dim=352,716!)", flush=True)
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
        sys_sq21, max_iters=120, k_eig=4, max_bundle=32, u_init=2.0, tol_gap=1e-6, use_gpu=True
    )
    summary["square_21_octagon"] = save_run("square_21_octagon", sys_sq21, e_sq21, z_sq21, shift_bits=20)

    with open(OUT_DIR / "wave2_smash_summary.json", "w") as f:
        json.dump(
            {k: {kk: vv for kk, vv in v.items() if kk not in ("x_hat", "z_hat")} for k, v in summary.items()},
            f,
            indent=2,
        )
    print("=" * 72, flush=True)
    print(f"WAVE 2A SMASH COMPLETE in {time.time()-t_all:.1f}s!", flush=True)
    for k, v in summary.items():
        print(f"  {k:20s}: e_snapped = {v['e_snapped_exact_q']:.9f} (bundle = {v['e_bundle']:.9f})", flush=True)
    print("=" * 72, flush=True)


if __name__ == "__main__":
    main()
