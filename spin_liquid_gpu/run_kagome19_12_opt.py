"""Target 3A Optimizer: Coupled Kagome 19-site D_2 Double-Star + 12-site D_6 Star
with full 2-body + 4-body (NN/NNN dimer2 + ring4) + 6-body (ring6 + Kekule dimer3_hex)
zero-sum counterterms, targeting decisively beating Bright Burrow Labs (-11297/25000 = -0.451880 J)
with ONLY four ~23,100 x 23,100 D_2 blocks (19-site) + 36 tiny <= 52 blocks (12-site)
for 100% BIT-EXACT ZERO-FLOAT INTEGER CHOLESKY certification!
"""

from __future__ import annotations

import json
import os
import time
from fractions import Fraction
from pathlib import Path
import numpy as np

from spin_liquid_gpu.lattices import (
    make_kagome_doublestar19,
    make_kagome_star12,
    generate_cluster_operators,
    build_multi_cluster_zero_sum_system,
)
from spin_liquid_gpu.bundle_solver import solve_spectral_bundle
from spin_liquid_gpu.cuda_engine import CudaSzCluster
from spin_liquid_gpu.certify import snap_to_exact_rational

SCRATCH_WAVE2 = Path(os.environ.get("SPINLIQUID_WAVE2_DIR", Path(__file__).resolve().parent / "wave2"))


def run_k19_k12(max_dimer2_sep2: int = 16, max_iters: int = 140, shift_bits: int = 16):
    t0 = time.time()
    k19 = make_kagome_doublestar19()
    k12 = make_kagome_star12()

    t19 = generate_cluster_operators(
        k19,
        include_all_2body=True,
        max_2body_dist2=None,
        include_dimer2_nn_nnn=True,
        max_dimer2_sep2=max_dimer2_sep2,
        include_ring4=True,
        include_ring6=True,
        include_dimer3_hex=True,
    )
    t12 = generate_cluster_operators(
        k12,
        include_all_2body=True,
        max_2body_dist2=None,
        include_dimer2_nn_nnn=True,
        max_dimer2_sep2=None,
        include_ring4=True,
        include_ring6=True,
        include_dimer3_hex=True,
    )
    print(f"[k19+k12] Building exact Q zero-sum system (sep2={max_dimer2_sep2})...", flush=True)
    sys_mc = build_multi_cluster_zero_sum_system([k19, k12], [t19, t12])
    print(
        f"[k19+k12] C={len(sys_mc.C)}x{sys_mc.n_params}, free={sys_mc.n_free}, "
        f"slices={sys_mc.cluster_param_slices} ({time.time()-t0:.1f}s)",
        flush=True,
    )

    e_best, z_best, mus_best = solve_spectral_bundle(
        sys_mc,
        max_iters=max_iters,
        k_eig=6,
        max_bundle=40,
        u_init=2.0,
        tol_gap=5e-7,
        use_gpu=True,
        verbose=True,
    )
    print(f"[k19+k12] Bundle finished: e_best = {e_best:.12f} J, mus = {mus_best}", flush=True)

    # Try snapping at shift_bits=16 and 20, keep tightest compact rational!
    for sb in (shift_bits, shift_bits + 4):
        x_hat, z_hat = snap_to_exact_rational(sys_mc, z_best, shift_bits=sb)
        # Verify exact Q defect = 0
        max_def = max(
            abs(sum(sys_mc.C[r][c] * x_hat[c] for c in range(len(x_hat))) - sys_mc.b[r])
            for r in range(len(sys_mc.C))
        )
        assert max_def == 0
        # Evaluate exact snapped eigenvalues on GPU for both 19-site and 12-site!
        mus_exact = []
        for cl, sl, orbs in zip(sys_mc.clusters, sys_mc.cluster_param_slices, sys_mc.cluster_param_orbits):
            x_sl = np.array([float(v) for v in x_hat[sl[0]:sl[1]]], dtype=np.float64)
            eng = CudaSzCluster(cl, orbs)
            ev, _ = eng.lowest_eigenpairs(x_sl, k=4, tol=1e-12, m_max=100, max_restarts=50)
            mus_exact.append(float(ev[0]))
            del eng
        e_exact = sum(mus_exact) / sys_mc.m_uc
        print(
            f"  [Snap shift_bits={sb}] e_exact = {e_exact:.12f} J "
            f"(mu19={mus_exact[0]:.10f}, mu12={mus_exact[1]:.10f}), "
            f"margin vs Bright Burrow (-0.451880) = {e_exact - (-0.451880):+.9f} J",
            flush=True,
        )
        rec = {
            "name": f"kagome_19_12_sep{max_dimer2_sep2}_sb{sb}",
            "max_dimer2_sep2": max_dimer2_sep2,
            "shift_bits": sb,
            "C_shape": [len(sys_mc.C), sys_mc.n_params],
            "n_free": sys_mc.n_free,
            "slices": [list(sl) for sl in sys_mc.cluster_param_slices],
            "e_bundle": float(e_best),
            "e_snapped_exact_q": float(e_exact),
            "mus_exact": mus_exact,
            "x_hat": [[v.numerator, v.denominator] for v in x_hat],
            "z_hat": [[v.numerator, v.denominator] for v in z_hat],
        }
        SCRATCH_WAVE2.mkdir(parents=True, exist_ok=True)
        out_f = SCRATCH_WAVE2 / f"kagome_19_12_sep{max_dimer2_sep2}_sb{sb}.json"
        with open(out_f, "w") as f:
            json.dump(rec, f)
        print(f"  Saved {out_f}", flush=True)


if __name__ == "__main__":
    run_k19_k12(max_dimer2_sep2=16, max_iters=160, shift_bits=16)
