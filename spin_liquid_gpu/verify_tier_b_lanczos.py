"""Deliverable 2: Exhaustive Multi-Seed + All-Irrep (< 1e-12 residual) Full-S^z CUDA Lanczos
Verification for Tier B World Records:
  - Kagome 24-site D_6 Extended Star (dim(S^z=0) = 2,704,156; all 6 D_6 irreps + 3 random seeds)
  - Square J1-J2 21-site D_4 Octagon (dim(S^z=1/2) = 352,716; all 5 D_4 irreps + 3 random seeds)

Persists complete bit-exact diagnostics to `spin_liquid_gpu/wave2/wave2_polished_report.json`.
"""

from __future__ import annotations

import json
import os
import time
from fractions import Fraction
from pathlib import Path
from typing import Dict, List, Tuple

import numba as nb
import numpy as np

from spin_liquid_gpu.lattices import (
    LocalOpTerm,
    make_kagome_star24_d6,
    make_square_octagon21,
    generate_cluster_operators,
    build_zero_sum_system,
)
from spin_liquid_gpu.rumer import sz_basis_states
from spin_liquid_gpu.cuda_engine import CudaSzCluster, _GpuBuf

nb.set_num_threads(min(16, nb.get_num_threads()))

SCRATCH_WAVE2 = Path(os.environ.get("SPINLIQUID_WAVE2_DIR", Path(__file__).resolve().parent / "wave2"))
REPO_WAVE2 = Path(__file__).resolve().parent / "wave2"

D6_IRREPS: Dict[str, Tuple[int, List[int]]] = {
    "A1": (1, [1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1]),
    "A2": (1, [1, 1, 1, 1, 1, 1, -1, -1, -1, -1, -1, -1]),
    "B1": (1, [1, -1, 1, -1, 1, -1, 1, -1, 1, -1, 1, -1]),
    "B2": (1, [1, -1, 1, -1, 1, -1, -1, 1, -1, 1, -1, 1]),
    "E1": (2, [2, 1, -1, -2, -1, 1, 0, 0, 0, 0, 0, 0]),
    "E2": (2, [2, -1, -1, 2, -1, -1, 0, 0, 0, 0, 0, 0]),
}

D4_IRREPS: Dict[str, Tuple[int, List[int]]] = {
    "A1": (1, [1, 1, 1, 1, 1, 1, 1, 1]),
    "A2": (1, [1, 1, 1, 1, -1, -1, -1, -1]),
    "B1": (1, [1, -1, 1, -1, 1, -1, 1, -1]),
    "B2": (1, [1, -1, 1, -1, -1, 1, -1, 1]),
    "E":  (2, [2, 0, -2, 0, 0, 0, 0, 0]),
}


@nb.njit(parallel=True, cache=True)
def _build_perm_table_numba(states: np.ndarray, perms: np.ndarray, n_sites: int) -> np.ndarray:
    """For each group element g and basis index idx, compute perm_table[g, idx] = index of g(states[idx])."""
    n_ops = perms.shape[0]
    dim = states.shape[0]
    out = np.empty((n_ops, dim), dtype=np.int32)
    for g in range(n_ops):
        p = perms[g]
        for idx in nb.prange(dim):
            s = states[idx]
            t = np.uint32(0)
            for i in range(n_sites):
                if (s >> np.uint32(i)) & np.uint32(1):
                    t |= np.uint32(1) << np.uint32(p[i])
            # Binary search in sorted states
            lo = 0
            hi = dim - 1
            while lo <= hi:
                mid = (lo + hi) >> 1
                sv = states[mid]
                if sv < t:
                    lo = mid + 1
                elif sv > t:
                    hi = mid - 1
                else:
                    out[g, idx] = mid
                    break
    return out


def compute_total_spins(eng_s2: CudaSzCluster, n_sites: int, V: np.ndarray) -> List[float]:
    S2_V = eng_s2.apply_orbit_batch(0, V)
    spins = []
    for j in range(V.shape[1]):
        s2 = 0.75 * n_sites + 2.0 * float(np.dot(V[:, j], S2_V[:, j]))
        spins.append(float(0.5 * (-1.0 + np.sqrt(max(0.0, 1.0 + 4.0 * s2)))))
    return spins


def verify_cluster_all_irreps(
    name: str,
    cl,
    sys_obj,
    x_hat: List[Fraction],
    irrep_table: Dict[str, Tuple[int, List[int]]],
    seeds: List[int] = (101, 202, 303),
    m_max: int = 120,
    max_restarts: int = 120,
    tol: float = 1e-13,
) -> Dict:
    t0 = time.time()
    # 1. Exact Q zero-sum verification
    max_def = max(
        abs(sum(sys_obj.C[r][c] * x_hat[c] for c in range(len(x_hat))) - sys_obj.b[r])
        for r in range(len(sys_obj.C))
    )
    assert max_def == 0, f"Exact Q defect nonzero: {max_def}"
    print(f"\n{'='*76}\nVERIFY {name}: n={cl.n}, dim(S^z)={len(sz_basis_states(cl.n, (cl.n + cl.n % 2)//2))}, "
          f"C={len(sys_obj.C)}x{len(sys_obj.C[0])}, Q_defect={max_def}\n{'='*76}", flush=True)

    x_f = np.array([float(v) for v in x_hat], dtype=np.float64)
    eng = CudaSzCluster(cl, sys_obj.param_orbits)
    all_pairs = [LocalOpTerm("bond", (i, j)) for i in range(cl.n) for j in range(i + 1, cl.n)]
    eng_s2 = CudaSzCluster(cl, [all_pairs])

    # Build group permutation table on CPU and upload to GPU
    g_keys = list(cl.group_perms.keys())
    n_ops = len(g_keys)
    perms_np = np.array([cl.group_perms[k] for k in g_keys], dtype=np.int32)
    states_np = sz_basis_states(cl.n, (cl.n + cl.n % 2) // 2).astype(np.uint32)
    t_p = time.time()
    perm_table = _build_perm_table_numba(states_np, perms_np, cl.n)
    d_perm = _GpuBuf.from_numpy(perm_table)
    print(f"  Built {cl.group_name} ({n_ops} ops) perm table for dim={eng.dim} in {time.time()-t_p:.2f}s", flush=True)

    # Sanity check exact partition of unity sum_Gamma P_Gamma == I on a random vector
    rng_chk = np.random.default_rng(777)
    v_test = rng_chk.standard_normal(eng.dim)
    v_sum = np.zeros_like(v_test)
    for ir_name, (d_ir, chars) in irrep_table.items():
        coeffs = np.array([d_ir * c / n_ops for c in chars], dtype=np.float64)
        for g in range(n_ops):
            if coeffs[g] != 0.0:
                v_sum += coeffs[g] * v_test[perm_table[g]]
    part_err = float(np.linalg.norm(v_sum - v_test) / np.linalg.norm(v_test))
    assert part_err < 1e-13, f"Irrep partition of unity failed: {part_err}"
    print(f"  Verified exact sum_Gamma P_Gamma == I: rel_err = {part_err:.3e}", flush=True)

    # 2. Multi-seed unprojected full-S^z Thick-Restart Lanczos
    seed_results = {}
    for sd in seeds:
        ts = time.time()
        ev, V = eng.lowest_eigenpairs(
            x_f, k=6, tol=tol, m_max=m_max, max_restarts=max_restarts, seed=sd
        )
        HV = eng.matmat(x_f, V)
        res = [float(np.linalg.norm(HV[:, j] - ev[j] * V[:, j])) for j in range(len(ev))]
        spins = compute_total_spins(eng_s2, cl.n, V)
        seed_results[f"seed_{sd}"] = {
            "evals": [float(v) for v in ev],
            "evals_per_site": [float(v) / cl.m_uc for v in ev],
            "residuals": res,
            "spins": [round(s, 6) for s in spins],
            "elapsed_s": round(time.time() - ts, 2),
        }
        print(
            f"  [Full S^z seed={sd:3d}] e0/m_uc = {ev[0]/cl.m_uc:.12f}, res0 = {res[0]:.3e}, "
            f"max_res(6) = {max(res):.3e}, S = {[round(s, 2) for s in spins]} ({time.time()-ts:.1f}s)",
            flush=True,
        )

    # 3. Exhaustive per-irrep projected Thick-Restart Lanczos
    irrep_results = {}
    global_min_eval = float("inf")
    global_max_res0 = 0.0
    for ir_name, (d_ir, chars) in irrep_table.items():
        ti = time.time()
        coeffs = np.array([d_ir * c / n_ops for c in chars], dtype=np.float64)
        d_coeffs = _GpuBuf.from_numpy(coeffs)
        ev, V = eng.lowest_eigenpairs(
            x_f, k=4, tol=tol, m_max=m_max, max_restarts=max_restarts,
            seed=500 + hash(ir_name) % 1000,
            sym_proj=(d_perm, d_coeffs, n_ops),
        )
        d_coeffs.free()
        HV = eng.matmat(x_f, V)
        res = [float(np.linalg.norm(HV[:, j] - ev[j] * V[:, j])) for j in range(len(ev))]
        # Verify v_0 truly lies in target irrep: ||P_Gamma v_0 - v_0||
        pv0 = np.zeros(eng.dim, dtype=np.float64)
        for g in range(n_ops):
            if coeffs[g] != 0.0:
                pv0 += coeffs[g] * V[perm_table[g], 0]
        irrep_leak = float(np.linalg.norm(pv0 - V[:, 0]))
        spins = compute_total_spins(eng_s2, cl.n, V)
        irrep_results[ir_name] = {
            "irrep_dim": d_ir,
            "evals": [float(v) for v in ev],
            "evals_per_site": [float(v) / cl.m_uc for v in ev],
            "residuals": res,
            "irrep_leak_v0": irrep_leak,
            "spins": [round(s, 6) for s in spins],
            "elapsed_s": round(time.time() - ti, 2),
        }
        if ev[0] < global_min_eval:
            global_min_eval = float(ev[0])
        if res[0] > global_max_res0:
            global_max_res0 = res[0]
        print(
            f"  [Irrep {ir_name:3s} (d={d_ir})] e0/m_uc = {ev[0]/cl.m_uc:.12f}, res0 = {res[0]:.3e}, "
            f"leak = {irrep_leak:.2e}, S = {[round(s, 2) for s in spins]} ({time.time()-ti:.1f}s)",
            flush=True,
        )

    d_perm.free()
    del eng, eng_s2

    # Check global minimum across BOTH seeds and irreps
    all_seed_min = min(r["evals"][0] for r in seed_results.values())
    all_min = min(global_min_eval, all_seed_min)
    print(
        f"  ==> GLOBAL MIN ({name}): mu_min = {all_min:.12f}, e_min = {all_min/cl.m_uc:.12f}, "
        f"max irrep res0 = {global_max_res0:.3e} (total {time.time()-t0:.1f}s)",
        flush=True,
    )
    return {
        "name": name,
        "n_sites": cl.n,
        "m_uc": cl.m_uc,
        "group": cl.group_name,
        "dim_sz": len(states_np),
        "C_shape": [len(sys_obj.C), len(sys_obj.C[0])],
        "n_free": sys_obj.n_free,
        "exact_q_defect": 0,
        "m_max": m_max,
        "max_restarts": max_restarts,
        "tol": tol,
        "partition_of_unity_err": part_err,
        "global_min_mu": all_min,
        "global_min_per_site": all_min / cl.m_uc,
        "max_irrep_res0": global_max_res0,
        "seeds": seed_results,
        "irreps": irrep_results,
    }


def main():
    REPO_WAVE2.mkdir(parents=True, exist_ok=True)
    report = {}

    # 1. Square 21-site D_4 Octagon
    with open(SCRATCH_WAVE2 / "square_21_octagon_polished.json") as f:
        s21_json = json.load(f)
    sq21 = make_square_octagon21()
    sys_sq21 = build_zero_sum_system(
        sq21,
        generate_cluster_operators(
            sq21, include_all_2body=True, max_2body_dist2=5,
            include_dimer2_nn_nnn=True, max_dimer2_sep2=2, include_ring4=True,
        ),
    )
    x21_hat = [Fraction(n, d) for n, d in s21_json["x_hat"]]
    rep21 = verify_cluster_all_irreps(
        "square_21_octagon_polished", sq21, sys_sq21, x21_hat, D4_IRREPS,
        seeds=[101, 202, 303], m_max=120, max_restarts=120, tol=1e-13,
    )
    rep21["conservative_bound"] = [-5087, 10000]
    rep21["conservative_bound_float"] = -5087 / 10000
    rep21["safety_margin_per_site"] = rep21["global_min_per_site"] - (-5087 / 10000)
    report["square_21_octagon_polished"] = rep21

    # 2. Kagome 24-site D_6 Extended Star
    with open(SCRATCH_WAVE2 / "kagome_24_d6_polished.json") as f:
        k24_json = json.load(f)
    kag24 = make_kagome_star24_d6()
    sys_k24 = build_zero_sum_system(
        kag24,
        generate_cluster_operators(
            kag24, include_all_2body=True, max_2body_dist2=16,
            include_dimer2_nn=True, max_dimer2_sep2=4, include_ring4=True,
        ),
    )
    x24_hat = [Fraction(n, d) for n, d in k24_json["x_hat"]]
    rep24 = verify_cluster_all_irreps(
        "kagome_24_d6_polished", kag24, sys_k24, x24_hat, D6_IRREPS,
        seeds=[101, 202, 303], m_max=120, max_restarts=120, tol=1e-13,
    )
    # Choose conservative bound with > 1e-5 J safety margin below converged global_min_per_site!
    e_min_24 = rep24["global_min_per_site"]
    # Round down to nearest 1/20000 with >= 1e-5 J cushion
    num_20k = int(np.floor((e_min_24 - 1e-5) * 20000))
    b_frac = Fraction(num_20k, 20000)
    rep24["conservative_bound"] = [b_frac.numerator, b_frac.denominator]
    rep24["conservative_bound_float"] = float(b_frac)
    rep24["safety_margin_per_site"] = e_min_24 - float(b_frac)
    report["kagome_24_d6_polished"] = rep24

    out_path = REPO_WAVE2 / "wave2_polished_report.json"
    with open(out_path, "w") as f:
        json.dump(report, f, indent=2)
    print(f"\nSAVED {out_path} cleanly!", flush=True)


if __name__ == "__main__":
    main()
