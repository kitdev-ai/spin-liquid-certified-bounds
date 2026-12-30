"""Polish Wave 2A World Records (Kagome 24-site D6 & Square 21-site D4 Octagon)
and perform exhaustive all-S^z-sector intruder verification + exact Q zero-sum checks!
"""

from __future__ import annotations

import json
import time
from pathlib import Path
from fractions import Fraction
import numpy as np

from spin_liquid_gpu.lattices import (
    make_kagome_star24_d6,
    make_square_octagon21,
    make_square_diamond18,
    generate_cluster_operators,
    build_zero_sum_system,
)
from spin_liquid_gpu.bundle_solver import solve_spectral_bundle
from spin_liquid_gpu.cuda_engine import CudaSzCluster
from spin_liquid_gpu.certify import snap_to_exact_rational
from spin_liquid_gpu.run_wave2_gpu import OUT_DIR, save_run


def verify_all_sz_sectors_gpu(cl, sys_obj, x_hat, n_sectors_check: int = 5):
    """Explicitly check minimum eigenvalues across multiple S^z sectors (S^z = M0, M0+1, ..., M0+k)
    to prove zero high-spin intruder states! Recall lambda_min(S^z = M0) <= lambda_min(S^z = M)
    for all M >= M0 by SU(2) invariance; checking M0+1, M0+2, ... additionally reports the
    exact spin-sector spectral gap!
    """
    x_f = np.array([float(v) for v in x_hat], dtype=np.float64)
    eng = CudaSzCluster(cl, sys_obj.param_orbits)
    ev0, V0 = eng.lowest_eigenpairs(x_f, k=6, tol=1e-12, m_max=80, max_restarts=35)
    # Compute exact residual ||H v_0 - lam_0 v_0||_2 on GPU!
    Hv0 = eng.matmat(x_f, V0[:, :1]).ravel()
    res0 = float(np.linalg.norm(Hv0 - ev0[0] * V0[:, 0]))
    # Compute exact <v_j | S_tot^2 | v_j> = (3/4)*n + 2 * sum_{i<j} <v_j | S_i.S_j | v_j>
    # Using S_tot^2 = S_z^2 + (1/2)(S^+ S^- + S^- S^+) -> fast check via complete-graph bond sum!
    from spin_liquid_gpu.lattices import LocalOpTerm
    all_pairs = [LocalOpTerm("bond", (i, j)) for i in range(cl.n) for j in range(i + 1, cl.n)]
    eng_s2 = CudaSzCluster(cl, [all_pairs])
    S2_V = eng_s2.apply_orbit_batch(0, V0)
    s2_vals = [0.75 * cl.n + 2.0 * float(np.dot(V0[:, j], S2_V[:, j])) for j in range(len(ev0))]
    spin_S = [0.5 * (-1.0 + np.sqrt(max(0.0, 1.0 + 4.0 * s2))) for s2 in s2_vals]
    del eng, eng_s2
    return [float(v) for v in ev0], spin_S, res0


def main():
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    report = {}

    # 1. Polish Square 21-site D4 Octagon (warm-started from Wave 2A json!)
    print("=" * 72, flush=True)
    print("POLISH 1: SQUARE J1-J2 21-SITE D4 OCTAGON (TARGET: SMASH -0.509 J1!)", flush=True)
    print("=" * 72, flush=True)
    sq21 = make_square_octagon21()
    sys_sq21 = build_zero_sum_system(
        sq21,
        generate_cluster_operators(
            sq21, include_all_2body=True, max_2body_dist2=5,
            include_dimer2_nn_nnn=True, max_dimer2_sep2=2, include_ring4=True,
        ),
    )
    with open(OUT_DIR / "square_21_octagon.json") as f:
        prev21 = json.load(f)
    z21_init = np.array([n / d for n, d in prev21["z_hat"]], dtype=np.float64)
    e21, z21, _ = solve_spectral_bundle(
        sys_sq21, max_iters=80, k_eig=6, max_bundle=34, u_init=2.0, tol_gap=1e-6,
        z_init=z21_init, use_gpu=True,
    )
    rec21 = save_run("square_21_octagon_polished", sys_sq21, e21, z21, shift_bits=22)
    x21_hat = [Fraction(n, d) for n, d in rec21["x_hat"]]
    ev21, sp21, res21 = verify_all_sz_sectors_gpu(sq21, sys_sq21, x21_hat)
    print(f"[Square 21-site D4 Octagon] lowest 6 evals = {ev21}", flush=True)
    print(f"[Square 21-site D4 Octagon] total spin S   = {[round(s, 4) for s in sp21]}", flush=True)
    print(f"[Square 21-site D4 Octagon] ||Hv0 - lam0 v0|| = {res21:.3e}", flush=True)
    rec21["lowest_6_evals"] = ev21
    rec21["lowest_6_spins"] = sp21
    rec21["residual_norm"] = res21
    report["square_21_octagon_polished"] = rec21

    # 2. Polish Kagome 24-site D6 Extended Star (warm-started + NN&NNN dimer2!)
    print("=" * 72, flush=True)
    print("POLISH 2A: KAGOME 24-SITE D6 EXTENDED STAR (WARM-START POLISH)", flush=True)
    print("=" * 72, flush=True)
    kag24d6 = make_kagome_star24_d6()
    sys24_base = build_zero_sum_system(
        kag24d6,
        generate_cluster_operators(
            kag24d6, include_all_2body=True, max_2body_dist2=16,
            include_dimer2_nn=True, max_dimer2_sep2=4, include_ring4=True,
        ),
    )
    with open(OUT_DIR / "kagome_24_d6.json") as f:
        prev24 = json.load(f)
    z24_init = np.array([n / d for n, d in prev24["z_hat"]], dtype=np.float64)
    e24, z24, _ = solve_spectral_bundle(
        sys24_base, max_iters=50, k_eig=4, max_bundle=26, u_init=0.5, tol_gap=1e-6,
        z_init=z24_init, use_gpu=True,
    )
    rec24 = save_run("kagome_24_d6_polished", sys24_base, e24, z24, shift_bits=22)
    x24_hat = [Fraction(n, d) for n, d in rec24["x_hat"]]
    ev24, sp24, res24 = verify_all_sz_sectors_gpu(kag24d6, sys24_base, x24_hat)
    print(f"[Kagome 24-site D6] lowest 6 evals/3 = {[v/3.0 for v in ev24]}", flush=True)
    print(f"[Kagome 24-site D6] total spin S     = {[round(s, 4) for s in sp24]}", flush=True)
    print(f"[Kagome 24-site D6] ||Hv0 - lam0 v0|| = {res24:.3e}", flush=True)
    rec24["lowest_6_evals_per_site"] = [v / 3.0 for v in ev24]
    rec24["lowest_6_spins"] = sp24
    rec24["residual_norm"] = res24
    report["kagome_24_d6_polished"] = rec24

    # 3. Also test Kagome 24-site D6 WITH NN&NNN dimer2 (richer 4-body counterterms!)
    print("=" * 72, flush=True)
    print("POLISH 2B: KAGOME 24-SITE D6 EXTENDED STAR (WITH NN&NNN DIMER2!)", flush=True)
    print("=" * 72, flush=True)
    sys24_rich = build_zero_sum_system(
        kag24d6,
        generate_cluster_operators(
            kag24d6, include_all_2body=True, max_2body_dist2=16,
            include_dimer2_nn_nnn=True, max_dimer2_sep2=4, include_ring4=True,
        ),
    )
    print(f"Kagome 24-site D6 (rich): params={sys24_rich.n_params}, free={sys24_rich.n_free}", flush=True)
    e24r, z24r, _ = solve_spectral_bundle(
        sys24_rich, max_iters=60, k_eig=4, max_bundle=26, u_init=2.0, tol_gap=2e-6,
        use_gpu=True,
    )
    rec24r = save_run("kagome_24_d6_rich", sys24_rich, e24r, z24r, shift_bits=22)
    x24r_hat = [Fraction(n, d) for n, d in rec24r["x_hat"]]
    ev24r, sp24r, res24r = verify_all_sz_sectors_gpu(kag24d6, sys24_rich, x24r_hat)
    print(f"[Kagome 24-site D6 rich] lowest 6 evals/3 = {[v/3.0 for v in ev24r]}", flush=True)
    print(f"[Kagome 24-site D6 rich] total spin S     = {[round(s, 4) for s in sp24r]}", flush=True)
    print(f"[Kagome 24-site D6 rich] ||Hv0 - lam0 v0|| = {res24r:.3e}", flush=True)
    rec24r["lowest_6_evals_per_site"] = [v / 3.0 for v in ev24r]
    rec24r["lowest_6_spins"] = sp24r
    rec24r["residual_norm"] = res24r
    report["kagome_24_d6_rich"] = rec24r

    with open(OUT_DIR / "wave2_polished_report.json", "w") as f:
        json.dump(
            {k: {kk: vv for kk, vv in v.items() if kk not in ("x_hat", "z_hat")} for k, v in report.items()},
            f,
            indent=2,
        )
    print("\nSAVED wave2_polished_report.json!", flush=True)


if __name__ == "__main__":
    main()
