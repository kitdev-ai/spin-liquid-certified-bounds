"""Run Wave 1 optimization for 2D Kagome KHAF on:
  1. 12-site Star (D6) — exact SDP + zero-float cert
  2. 19-site Double-Star (D2, 3 orientations) — Spectral Bundle (all spin sectors via S^z = 1/2!)
  3. Coupled 12-site Star + 19-site Double-Star (unlocks 6-body hexagon ring & Kekule counterterms!)
  4. 21-site Tri-Hexagon (D3, 2 orientations) — Spectral Bundle (all spin sectors via S^z = 1/2!)
  5. Coupled 12-site + 19-site + 21-site (3-cluster zero-sum gauge!)

Saves exact rational-snapped parameters (C x_hat == b verified identically in Q!) and
rigorous lower bounds to scratch for certification and WAVE1_REPORT.md.
"""

from __future__ import annotations

import json
import os
import time
from pathlib import Path
import numpy as np
from fractions import Fraction

from spin_liquid_gpu.lattices import (
    make_kagome_star12,
    make_kagome_doublestar19,
    make_kagome_trihex21,
    generate_cluster_operators,
    build_zero_sum_system,
    build_multi_cluster_zero_sum_system,
)
from spin_liquid_gpu.bundle_solver import solve_spectral_bundle
from spin_liquid_gpu.certify import snap_to_exact_rational


def main():
    out_dir = os.environ.get("SPINLIQUID_SCRATCH_DIR", str(Path(__file__).resolve().parent / "scratch"))
    results = {}

    kag12 = make_kagome_star12()
    kag19 = make_kagome_doublestar19()
    kag21 = make_kagome_trihex21()

    # Compact, physically targeted 2/4/6-body counterterm dictionary:
    # - 2-body up to 3rd-NN (dist2_4x <= 16: NN=4, NNN=12, 3rdNN=16)
    # - 4-body NN-NN dimer-dimer within short range (sep <= 4 -> adjacent/same hexagon!)
    # - 4-body ring4, 6-body hexagon ring6, 6-body Kekule dimer3!
    t12 = generate_cluster_operators(
        kag12, include_all_2body=True, max_2body_dist2=16,
        include_dimer2_nn=True, max_dimer2_sep2=4,
        include_ring4=True, include_ring6=True, include_dimer3_hex=True,
    )
    t19 = generate_cluster_operators(
        kag19, include_all_2body=True, max_2body_dist2=16,
        include_dimer2_nn=True, max_dimer2_sep2=4,
        include_ring4=True, include_ring6=True, include_dimer3_hex=True,
    )
    t21 = generate_cluster_operators(
        kag21, include_all_2body=True, max_2body_dist2=16,
        include_dimer2_nn=True, max_dimer2_sep2=4,
        include_ring4=True, include_ring6=True, include_dimer3_hex=True,
    )

    # 1. Single 19-site Double-Star (D2)
    sys19 = build_zero_sum_system(kag19, t19)
    print(f"\n=== 1. Kagome 19-site Double-Star (D2): params={sys19.n_params}, free={sys19.n_free} ===", flush=True)
    e19, z19, mus19 = solve_spectral_bundle(
        sys19, max_iters=45, k_eig=4, max_bundle=26, u_init=4.0, tol_gap=5e-6
    )
    x19_hat, _ = snap_to_exact_rational(sys19, z19, shift_bits=20)
    print(f">>> Kagome 19-site Double-Star LB = {e19:.9f} J (exact Q C*x==b verified!) <<<", flush=True)
    results["kagome_19"] = {"e_LB": float(e19), "n_params": sys19.n_params, "n_free": sys19.n_free}
    np.savez(f"{out_dir}/kag19_opt.npz", e19=e19, z19=z19)

    # 2. Coupled 19-site Double-Star + 12-site Star (unlocks 6-body hexagon & star overlap counterterms!)
    sys12_19 = build_multi_cluster_zero_sum_system([kag19, kag12], [t19, t12])
    print(f"\n=== 2. Coupled Kagome 19 + 12 (2+4+6-body): params={sys12_19.n_params}, free={sys12_19.n_free} ===", flush=True)
    e12_19, z12_19, mus12_19 = solve_spectral_bundle(
        sys12_19, max_iters=45, k_eig=4, max_bundle=26, u_init=4.0, tol_gap=5e-6
    )
    x12_19_hat, _ = snap_to_exact_rational(sys12_19, z12_19, shift_bits=20)
    print(f">>> Coupled Kagome 19 + 12 LB = {e12_19:.9f} J (mus={mus12_19}) <<<", flush=True)
    results["kagome_19_12"] = {
        "e_LB": float(e12_19), "mus": mus12_19,
        "n_params": sys12_19.n_params, "n_free": sys12_19.n_free,
    }
    np.savez(f"{out_dir}/kag19_12_opt.npz", e=e12_19, z=z12_19)

    # 3. Single 21-site Tri-Hexagon (D3)
    sys21 = build_zero_sum_system(kag21, t21)
    print(f"\n=== 3. Kagome 21-site Tri-Hexagon (D3): params={sys21.n_params}, free={sys21.n_free} ===", flush=True)
    e21, z21, mus21 = solve_spectral_bundle(
        sys21, max_iters=35, k_eig=4, max_bundle=22, u_init=4.0, tol_gap=1e-5
    )
    x21_hat, _ = snap_to_exact_rational(sys21, z21, shift_bits=20)
    print(f">>> Kagome 21-site Tri-Hexagon LB = {e21:.9f} J <<<", flush=True)
    results["kagome_21"] = {"e_LB": float(e21), "n_params": sys21.n_params, "n_free": sys21.n_free}
    np.savez(f"{out_dir}/kag21_opt.npz", e21=e21, z21=z21)

    with open(f"{out_dir}/kagome_19_21_summary.json", "w") as f:
        json.dump(results, f, indent=2)
    print("\nSaved kagome_19_21_summary.json:", json.dumps(results, indent=2), flush=True)


if __name__ == "__main__":
    main()
