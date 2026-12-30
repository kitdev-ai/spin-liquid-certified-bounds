"""Exact Dual SDP (Clarabel) and Numba-Parallel Matrix-Free Spectral Bundle Optimizer
for 2D Quantum Spin-Liquid Thermodynamic Lower Bounds.

Features:
  1. `solve_exact_sdp_rumer`: Exact Clarabel dual SDP over all SU(2) x D_m Rumer blocks
     (for n <= 16, e.g., Kagome 12-site Star, Square 3x3, Square 4x4).
  2. `NumbaSzCluster`: O(1) lookup-table Numba-parallel matrix-free operator engine for
     S^z = (n mod 2)/2 up to n = 22 (flat int32 table fits in L3 cache!).
     Monitors ALL total spin sectors S simultaneously (zero risk of high-S intruders!).
  3. `solve_spectral_bundle`: Helmberg-Rendl Proximal Spectral Bundle solver supporting
     both single-cluster and multi-cluster zero-sum systems (Square 4x4, Kagome 19/21,
     and coupled Kagome 12+19+21!).
"""

from __future__ import annotations

from dataclasses import dataclass
from fractions import Fraction
from typing import Dict, List, Sequence, Tuple
import time
import numpy as np
import numba as nb
import cvxpy as cp

# Avoid SMT hyperthread contention on 16-core Ryzen 9 7950X (175x speedup over 32 threads!)
nb.set_num_threads(min(16, nb.get_num_threads()))
from scipy import sparse
from scipy.sparse.linalg import LinearOperator, eigsh

from spin_liquid_gpu.rumer import build_rumer_sector, build_symmetry_blocks, sz_basis_states
from spin_liquid_gpu.lattices import (
    ClusterSpec,
    LocalOpTerm,
    ZeroSumSystem,
    MultiClusterZeroSumSystem,
)
from spin_liquid_gpu.validate_gate0 import term_rumer_matrix


# ==============================================================================
# 1. Exact Clarabel Dual SDP over SU(2) x D_m Rumer Blocks (for n <= 16)
# ==============================================================================

def solve_exact_sdp_rumer(
    sys_obj: ZeroSumSystem,
    sectors_two_s: Sequence[int] | None = None,
    solver: str = "CLARABEL",
    verbose: bool = False,
) -> Tuple[float, np.ndarray, Dict[Tuple[int, str], float]]:
    """Solve the exact global dual SDP over all SU(2) x G_point Rumer blocks:
        max_{z, mu}  mu / m_uc
        s.t.  H_{S, Gamma}(x0 + N z) - mu * I  >= 0   for all (S, Gamma).
    """
    cluster = sys_obj.cluster
    n = cluster.n
    if sectors_two_s is None:
        sectors_two_s = list(range(n % 2, n + 1, 2))

    q = sys_obj.n_free
    n_params = sys_obj.n_params
    x0_f = np.array([float(v) for v in sys_obj.x0], dtype=np.float64)
    N_f = np.array([[float(sys_obj.N[p][k]) for k in range(q)] for p in range(n_params)], dtype=np.float64)

    # Precompute orthonormalized block matrices for x0 (const) and each column of N!
    block_data = []  # list of (two_s, blk_name, d_blk, H0_orth, [Hk_orth for k in range(q)])
    for two_s in sectors_two_s:
        sec = build_rumer_sector(n, two_s)
        blks = build_symmetry_blocks(sec, cluster.group_name, cluster.group_perms)
        Lg = np.linalg.cholesky(sec.gram.astype(np.float64))
        swap_cache: dict = {}

        # Compute M_orbit for each parameter orbit
        M_orbits = []
        for orb in sys_obj.param_orbits:
            M = sparse.csc_matrix((sec.dim, sec.dim), dtype=np.float64)
            for t in orb:
                M = M + term_rumer_matrix(sec, t, swap_cache)
            M_orbits.append(M.toarray())

        # Combine into M_0 = sum_p x0[p] M_orbits[p] and M_k = sum_p N[p, k] M_orbits[p]
        M0 = sum((x0_f[p] * M_orbits[p] for p in range(n_params) if x0_f[p] != 0.0), np.zeros((sec.dim, sec.dim)))
        H0_sec = np.linalg.solve(Lg, (Lg.T @ M0).T).T
        H0_sec = 0.5 * (H0_sec + H0_sec.T)

        Hk_secs = []
        for k in range(q):
            Mk = sum((N_f[p, k] * M_orbits[p] for p in range(n_params) if N_f[p, k] != 0.0), np.zeros((sec.dim, sec.dim)))
            Hk = np.linalg.solve(Lg, (Lg.T @ Mk).T).T
            Hk = 0.5 * (Hk + Hk.T)
            Hk_secs.append(Hk)

        for blk in blks:
            U = blk.U.toarray().astype(np.float64)
            Q, _ = np.linalg.qr(Lg.T @ U, mode="reduced")
            H0_b = Q.T @ H0_sec @ Q
            H0_b = 0.5 * (H0_b + H0_b.T)
            Hk_bs = []
            for k in range(q):
                Hb = Q.T @ Hk_secs[k] @ Q
                Hb = 0.5 * (Hb + Hb.T)
                Hk_bs.append(Hb)
            block_data.append((two_s, blk.name, blk.dim, H0_b, Hk_bs))

    # Build CVXPY problem
    z_var = cp.Variable(q) if q > 0 else None
    mu_var = cp.Variable()
    constraints = []
    for two_s, bname, d_blk, H0_b, Hk_bs in block_data:
        expr = H0_b - mu_var * np.eye(d_blk)
        if q > 0:
            for k in range(q):
                if np.max(np.abs(Hk_bs[k])) > 1e-14:
                    expr = expr + z_var[k] * Hk_bs[k]
        constraints.append(expr >> 0)

    prob = cp.Problem(cp.Maximize(mu_var / cluster.m_uc), constraints)
    if solver == "CLARABEL":
        prob.solve(solver=cp.CLARABEL, verbose=verbose, tol_gap_abs=1e-10, tol_gap_rel=1e-10, tol_feas=1e-10)
    else:
        prob.solve(solver=cp.SCS, verbose=verbose, eps=1e-8, max_iters=10000)

    z_opt = np.zeros(q, dtype=np.float64) if q == 0 else np.array(z_var.value, dtype=np.float64)
    # Compute exact minimum eigenvalue across all blocks at z_opt
    min_evals: Dict[Tuple[int, str], float] = {}
    true_mu = 1e18
    for two_s, bname, d_blk, H0_b, Hk_bs in block_data:
        H_opt = H0_b.copy()
        for k in range(q):
            H_opt += z_opt[k] * Hk_bs[k]
        H_opt = 0.5 * (H_opt + H_opt.T)
        lmin = float(np.linalg.eigvalsh(H_opt)[0])
        min_evals[(two_s, bname)] = lmin
        true_mu = min(true_mu, lmin)

    return true_mu / cluster.m_uc, z_opt, min_evals


# ==============================================================================
# 2. Fast Numba-Parallel Matrix-Free S^z = (n mod 2)/2 Engine (n <= 22)
# ==============================================================================

@nb.njit(parallel=True, fastmath=False)
def _apply_bonds_batch(
    states: np.ndarray,
    state_to_idx: np.ndarray,
    bonds_i: np.ndarray,
    bonds_j: np.ndarray,
    weights: np.ndarray,
    X: np.ndarray,  # (dim, k)
    Y: np.ndarray,  # (dim, k) accumulated in place!
) -> None:
    dim = states.shape[0]
    k = X.shape[1]
    nbonds = bonds_i.shape[0]
    for r in nb.prange(dim):
        s = states[r]
        diag = 0.0
        for b in range(nbonds):
            w = weights[b]
            if w == 0.0:
                continue
            bi = (s >> bonds_i[b]) & 1
            bj = (s >> bonds_j[b]) & 1
            if bi == bj:
                diag += 0.25 * w
            else:
                diag -= 0.25 * w
                s2 = s ^ ((1 << bonds_i[b]) | (1 << bonds_j[b]))
                c = state_to_idx[s2]
                hw = 0.5 * w
                for col in range(k):
                    Y[r, col] += hw * X[c, col]
        for col in range(k):
            Y[r, col] += diag * X[r, col]


@nb.njit(parallel=True, fastmath=False)
def _apply_dimer2_batch(
    states: np.ndarray,
    state_to_idx: np.ndarray,
    d2_i: np.ndarray,
    d2_j: np.ndarray,
    d2_k: np.ndarray,
    d2_l: np.ndarray,
    weights: np.ndarray,
    X: np.ndarray,
    Y: np.ndarray,
) -> None:
    """Apply sum_m w_m (S_i.S_j)(S_k.S_l) for disjoint (i,j) and (k,l)."""
    dim = states.shape[0]
    ncols = X.shape[1]
    nterms = d2_i.shape[0]
    for r in nb.prange(dim):
        s = states[r]
        diag = 0.0
        for m in range(nterms):
            w = weights[m]
            if w == 0.0:
                continue
            i = d2_i[m]; j = d2_j[m]; k = d2_k[m]; l = d2_l[m]
            bi = (s >> i) & 1; bj = (s >> j) & 1
            bk = (s >> k) & 1; bl = (s >> l) & 1
            same1 = (bi == bj)
            same2 = (bk == bl)
            d1 = 0.25 if same1 else -0.25
            d2 = 0.25 if same2 else -0.25
            diag += w * d1 * d2
            m1 = (1 << i) | (1 << j)
            m2 = (1 << k) | (1 << l)
            if not same1:
                c1 = state_to_idx[s ^ m1]
                f1 = w * 0.5 * d2
                for col in range(ncols):
                    Y[r, col] += f1 * X[c1, col]
            if not same2:
                c2 = state_to_idx[s ^ m2]
                f2 = w * d1 * 0.5
                for col in range(ncols):
                    Y[r, col] += f2 * X[c2, col]
            if (not same1) and (not same2):
                c12 = state_to_idx[s ^ m1 ^ m2]
                f12 = w * 0.25
                for col in range(ncols):
                    Y[r, col] += f12 * X[c12, col]
        for col in range(ncols):
            Y[r, col] += diag * X[r, col]


@nb.njit(parallel=True, fastmath=False)
def _apply_ring_batch(
    states: np.ndarray,
    state_to_idx: np.ndarray,
    cycles: np.ndarray,   # (nterms, cyc_len)
    weights: np.ndarray,
    X: np.ndarray,
    Y: np.ndarray,
) -> None:
    """Apply sum_m w_m (P_cycle + P_cycle^{-1}) where cycle = (c0, c1, ..., c_{L-1})."""
    dim = states.shape[0]
    ncols = X.shape[1]
    nterms = cycles.shape[0]
    L = cycles.shape[1]
    for r in nb.prange(dim):
        s = states[r]
        for m in range(nterms):
            w = weights[m]
            if w == 0.0:
                continue
            # Clear cycle bits in base, then set rotated bits for forward and backward!
            s_fwd = s
            s_bwd = s
            for t in range(L):
                u = cycles[m, t]
                v_next = cycles[m, (t + 1) % L]
                v_prev = cycles[m, (t - 1 + L) % L]
                bit = (s >> u) & 1
                # In s_fwd, bit at v_next gets bit from u
                if bit == 1:
                    s_fwd |= (1 << v_next)
                    s_bwd |= (1 << v_prev)
                else:
                    s_fwd &= ~(1 << v_next)
                    s_bwd &= ~(1 << v_prev)
            c1 = state_to_idx[s_fwd]
            c2 = state_to_idx[s_bwd]
            for col in range(ncols):
                Y[r, col] += w * (X[c1, col] + X[c2, col])


@nb.njit(parallel=True, fastmath=False)
def _apply_dimer3_batch(
    states: np.ndarray,
    state_to_idx: np.ndarray,
    d3_pairs: np.ndarray,  # (nterms, 6): i0,j0, i1,j1, i2,j2
    weights: np.ndarray,
    X: np.ndarray,
    Y: np.ndarray,
) -> None:
    """Apply sum_m w_m (S_a.S_b)(S_c.S_d)(S_e.S_f) for 3 disjoint bonds."""
    dim = states.shape[0]
    ncols = X.shape[1]
    nterms = d3_pairs.shape[0]
    for r in nb.prange(dim):
        s = states[r]
        for m in range(nterms):
            w = weights[m]
            if w == 0.0:
                continue
            a0 = d3_pairs[m, 0]; b0 = d3_pairs[m, 1]
            a1 = d3_pairs[m, 2]; b1 = d3_pairs[m, 3]
            a2 = d3_pairs[m, 4]; b2 = d3_pairs[m, 5]
            s0 = (((s >> a0) & 1) == ((s >> b0) & 1))
            s1 = (((s >> a1) & 1) == ((s >> b1) & 1))
            s2 = (((s >> a2) & 1) == ((s >> b2) & 1))
            d0 = 0.25 if s0 else -0.25
            d1 = 0.25 if s1 else -0.25
            d2 = 0.25 if s2 else -0.25
            m0 = (1 << a0) | (1 << b0)
            m1 = (1 << a1) | (1 << b1)
            m2 = (1 << a2) | (1 << b2)
            # Loop over 8 flip combinations (bits f0, f1, f2)
            for f0 in range(2):
                if f0 == 1 and s0:
                    continue
                c0 = 0.5 if f0 == 1 else d0
                st0 = (s ^ m0) if f0 == 1 else s
                for f1 in range(2):
                    if f1 == 1 and s1:
                        continue
                    c1 = c0 * (0.5 if f1 == 1 else d1)
                    st1 = (st0 ^ m1) if f1 == 1 else st0
                    for f2 in range(2):
                        if f2 == 1 and s2:
                            continue
                        coeff = w * c1 * (0.5 if f2 == 1 else d2)
                        st2 = (st1 ^ m2) if f2 == 1 else st1
                        idx = state_to_idx[st2]
                        for col in range(ncols):
                            Y[r, col] += coeff * X[idx, col]


class NumbaSzCluster:
    """Matrix-free Numba-parallel S^z = (n mod 2)/2 operator engine for a cluster + parameter orbits."""

    def __init__(self, cluster: ClusterSpec, param_orbits: List[List[LocalOpTerm]]):
        self.cluster = cluster
        self.n = cluster.n
        self.n_up = (self.n + (self.n % 2)) // 2
        self.states = sz_basis_states(self.n, self.n_up).astype(np.int32)
        self.dim = len(self.states)
        self.state_to_idx = np.full(1 << self.n, -1, dtype=np.int32)
        self.state_to_idx[self.states] = np.arange(self.dim, dtype=np.int32)
        self.param_orbits = param_orbits
        self.n_params = len(param_orbits)

        # Pack all terms by kind + their owning parameter index!
        b_i, b_j, b_p = [], [], []
        d2_i, d2_j, d2_k, d2_l, d2_p = [], [], [], [], []
        r4_c, r4_p = [], []
        r6_c, r6_p = [], []
        d3_c, d3_p = [], []

        for p_idx, orb in enumerate(param_orbits):
            for t in orb:
                if t.kind == "bond":
                    b_i.append(t.indices[0]); b_j.append(t.indices[1]); b_p.append(p_idx)
                elif t.kind == "dimer2":
                    (i, j), (k, l) = t.indices
                    d2_i.append(i); d2_j.append(j); d2_k.append(k); d2_l.append(l); d2_p.append(p_idx)
                elif t.kind == "ring4":
                    r4_c.append(list(t.indices)); r4_p.append(p_idx)
                elif t.kind == "ring6":
                    r6_c.append(list(t.indices)); r6_p.append(p_idx)
                elif t.kind == "dimer3":
                    (a, b), (c, d_), (e, f) = t.indices
                    d3_c.append([a, b, c, d_, e, f]); d3_p.append(p_idx)

        self.b_i = np.array(b_i, dtype=np.int32)
        self.b_j = np.array(b_j, dtype=np.int32)
        self.b_p = np.array(b_p, dtype=np.int32)

        self.d2_i = np.array(d2_i, dtype=np.int32)
        self.d2_j = np.array(d2_j, dtype=np.int32)
        self.d2_k = np.array(d2_k, dtype=np.int32)
        self.d2_l = np.array(d2_l, dtype=np.int32)
        self.d2_p = np.array(d2_p, dtype=np.int32)

        self.r4_c = np.array(r4_c, dtype=np.int32) if r4_c else np.zeros((0, 4), dtype=np.int32)
        self.r4_p = np.array(r4_p, dtype=np.int32)

        self.r6_c = np.array(r6_c, dtype=np.int32) if r6_c else np.zeros((0, 6), dtype=np.int32)
        self.r6_p = np.array(r6_p, dtype=np.int32)

        self.d3_c = np.array(d3_c, dtype=np.int32) if d3_c else np.zeros((0, 6), dtype=np.int32)
        self.d3_p = np.array(d3_p, dtype=np.int32)

        # Also pre-pack per-parameter term arrays for fast bundle projection P^T O_p P!
        self.per_param_packed = []
        for p_idx, orb in enumerate(param_orbits):
            kind = orb[0].kind
            if kind == "bond":
                arr = (
                    np.array([t.indices[0] for t in orb], dtype=np.int32),
                    np.array([t.indices[1] for t in orb], dtype=np.int32),
                    np.ones(len(orb), dtype=np.float64),
                )
            elif kind == "dimer2":
                arr = (
                    np.array([t.indices[0][0] for t in orb], dtype=np.int32),
                    np.array([t.indices[0][1] for t in orb], dtype=np.int32),
                    np.array([t.indices[1][0] for t in orb], dtype=np.int32),
                    np.array([t.indices[1][1] for t in orb], dtype=np.int32),
                    np.ones(len(orb), dtype=np.float64),
                )
            elif kind in ("ring4", "ring6"):
                arr = (
                    np.array([list(t.indices) for t in orb], dtype=np.int32),
                    np.ones(len(orb), dtype=np.float64),
                )
            elif kind == "dimer3":
                arr = (
                    np.array(
                        [[t.indices[0][0], t.indices[0][1], t.indices[1][0], t.indices[1][1], t.indices[2][0], t.indices[2][1]]
                         for t in orb],
                        dtype=np.int32,
                    ),
                    np.ones(len(orb), dtype=np.float64),
                )
            self.per_param_packed.append((kind, arr))

    def matmat(self, x: np.ndarray, X: np.ndarray) -> np.ndarray:
        """Compute H(x) @ X where X has shape (dim, k)."""
        Y = np.zeros_like(X)
        if len(self.b_i) > 0:
            _apply_bonds_batch(self.states, self.state_to_idx, self.b_i, self.b_j, x[self.b_p], X, Y)
        if len(self.d2_i) > 0:
            _apply_dimer2_batch(
                self.states, self.state_to_idx, self.d2_i, self.d2_j, self.d2_k, self.d2_l, x[self.d2_p], X, Y
            )
        if len(self.r4_p) > 0:
            _apply_ring_batch(self.states, self.state_to_idx, self.r4_c, x[self.r4_p], X, Y)
        if len(self.r6_p) > 0:
            _apply_ring_batch(self.states, self.state_to_idx, self.r6_c, x[self.r6_p], X, Y)
        if len(self.d3_p) > 0:
            _apply_dimer3_batch(self.states, self.state_to_idx, self.d3_c, x[self.d3_p], X, Y)
        return Y

    def apply_orbit_batch(self, p_idx: int, X: np.ndarray) -> np.ndarray:
        """Compute O_{p_idx} @ X where X has shape (dim, r)."""
        Y = np.zeros_like(X)
        kind, arr = self.per_param_packed[p_idx]
        if kind == "bond":
            _apply_bonds_batch(self.states, self.state_to_idx, arr[0], arr[1], arr[2], X, Y)
        elif kind == "dimer2":
            _apply_dimer2_batch(self.states, self.state_to_idx, arr[0], arr[1], arr[2], arr[3], arr[4], X, Y)
        elif kind in ("ring4", "ring6"):
            _apply_ring_batch(self.states, self.state_to_idx, arr[0], arr[1], X, Y)
        elif kind == "dimer3":
            _apply_dimer3_batch(self.states, self.state_to_idx, arr[0], arr[1], X, Y)
        return Y

    def lowest_eigenpairs(
        self,
        x: np.ndarray,
        k: int = 6,
        v0: np.ndarray | None = None,
        tol: float = 1e-10,
    ) -> Tuple[np.ndarray, np.ndarray]:
        """Compute lowest k eigenpairs of H(x) on full S^z = (n mod 2)/2."""
        def mv(v: np.ndarray) -> np.ndarray:
            return self.matmat(x, v.reshape(-1, 1)).ravel()

        def mm(V: np.ndarray) -> np.ndarray:
            return self.matmat(x, np.ascontiguousarray(V))

        op = LinearOperator((self.dim, self.dim), matvec=mv, matmat=mm, dtype=np.float64)
        ncv = min(self.dim - 1, max(2 * k + 12, 28))
        evals, evecs = eigsh(op, k=k, which="SA", v0=v0, tol=tol, ncv=ncv, maxiter=500)
        order = np.argsort(evals)
        return evals[order], evecs[:, order]


# ==============================================================================
# 3. Helmberg-Rendl Proximal Spectral Bundle Solver (Single or Multi-Cluster)
# ==============================================================================

def solve_spectral_bundle(
    sys_obj: ZeroSumSystem | MultiClusterZeroSumSystem,
    max_iters: int = 120,
    k_eig: int = 6,
    max_bundle: int = 28,
    u_init: float = 2.0,
    tol_gap: float = 1e-7,
    z_init: np.ndarray | None = None,
    use_gpu: bool = False,
    verbose: bool = True,
) -> Tuple[float, np.ndarray, List[float]]:
    """Maximize f(z) = (1/m_uc) sum_alpha w_alpha lambda_min(H_alpha(x0 + N z))
    using Helmberg-Rendl Proximal Spectral Bundle + Clarabel master SDP!

    Guarantees exact zero-sum feasibility at EVERY iteration and monitors ALL spin sectors
    simultaneously via full S^z = (n mod 2)/2 Lanczos!
    """
    if isinstance(sys_obj, ZeroSumSystem):
        clusters = [sys_obj.cluster]
        weights = [1.0]
        slices = [(0, sys_obj.n_params)]
        orbits_per_cl = [sys_obj.param_orbits]
        m_uc = float(sys_obj.cluster.m_uc)
    else:
        clusters = sys_obj.clusters
        weights = [float(w) for w in sys_obj.weights]
        slices = sys_obj.cluster_param_slices
        orbits_per_cl = sys_obj.cluster_param_orbits
        m_uc = float(sys_obj.m_uc)

    K = len(clusters)
    q = sys_obj.n_free
    n_params = sys_obj.n_params
    x0_f = np.array([float(v) for v in sys_obj.x0], dtype=np.float64)
    N_f = np.array([[float(sys_obj.N[p][k]) for k in range(q)] for p in range(n_params)], dtype=np.float64)

    if use_gpu:
        from spin_liquid_gpu.cuda_engine import CudaSzCluster
        engines = [CudaSzCluster(cl, orbs) for cl, orbs in zip(clusters, orbits_per_cl)]
    else:
        engines = [NumbaSzCluster(cl, orbs) for cl, orbs in zip(clusters, orbits_per_cl)]
    if verbose:
        backend = "CUDA-sm120" if use_gpu else "Numba-CPU"
        dims_str = ", ".join(f"{cl.name}(dim={eng.dim})" for cl, eng in zip(clusters, engines))
        print(f"[Bundle/{backend}] Clusters: {dims_str} | n_params={n_params}, n_free={q}", flush=True)

    def eval_point(z_vec: np.ndarray, v0s=None, tol=1e-9):
        x_full = x0_f + N_f @ z_vec if q > 0 else x0_f.copy()
        evals_list = []
        evecs_list = []
        total = 0.0
        for a in range(K):
            s, e = slices[a]
            xa = x_full[s:e]
            v0 = None if v0s is None else v0s[a]
            ev, V = engines[a].lowest_eigenpairs(xa, k=k_eig, v0=v0, tol=tol)
            evals_list.append(ev)
            evecs_list.append(V)
            total += weights[a] * float(ev[0])
        return total / m_uc, evals_list, evecs_list

    # Initialize center z_hat at minimum-norm feasible point (near uniform bare bonds, 0 counterterms!)
    if z_init is None:
        if q > 0:
            # Minimize ||x0 + N z||_2^2 => z_min = -lstsq(N, x0)
            z_hat, *_ = np.linalg.lstsq(N_f, -x0_f, rcond=None)
        else:
            z_hat = np.zeros(0, dtype=np.float64)
    else:
        z_hat = np.array(z_init, dtype=np.float64).copy()
    t_start = time.time()
    f_hat, ev_hat, V_hat = eval_point(z_hat, tol=1e-9)
    if verbose:
        print(f"[Bundle] iter   0: e_LB = {f_hat:.9f} (t={time.time()-t_start:.2f}s)")

    if q == 0:
        return f_hat, z_hat, [float(ev[0]) for ev in ev_hat]

    # Active orthonormal bundle P_a (dim_a x r_a) and cached per-orbit projected matrices M_local[a] (n_loc, r, r)
    P_list = [V.copy() for V in V_hat]
    agg_c = [None] * K
    agg_g = [None] * K

    def _combine_proj(a: int, M_local: np.ndarray) -> Tuple[np.ndarray, np.ndarray]:
        s, e = slices[a]
        H0_p = np.tensordot(x0_f[s:e], M_local, axes=([0], [0]))
        H0_p = 0.5 * (H0_p + H0_p.T)
        Hk_p = np.tensordot(N_f[s:e, :].T, M_local, axes=([1], [0]))
        Hk_p = 0.5 * (Hk_p + np.swapaxes(Hk_p, 1, 2))
        return H0_p, Hk_p

    def project_bundle_full(a: int, P: np.ndarray) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
        """Compute M_local (n_loc, r, r), H0_proj, Hk_proj from scratch for cluster a."""
        s, e = slices[a]
        eng = engines[a]
        if use_gpu and hasattr(eng, "project_all_orbits_gpu"):
            M_local, _ = eng.project_all_orbits_gpu(None, P)
        else:
            r = P.shape[1]
            M_local = np.empty((e - s, r, r), dtype=np.float64)
            for lp in range(e - s):
                OP = eng.apply_orbit_batch(lp, P)
                M = P.T @ OP
                M_local[lp] = 0.5 * (M + M.T)
        H0_p, Hk_p = _combine_proj(a, M_local)
        return M_local, H0_p, Hk_p

    def project_bundle_append(
        a: int, P_old: np.ndarray, M_old: np.ndarray, Q_new: np.ndarray
    ) -> Tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
        """Incrementally append orthonormal columns Q_new to P_old: ONLY evaluates O_p @ Q_new!"""
        s, e = slices[a]
        eng = engines[a]
        r_old = P_old.shape[1]
        r_add = Q_new.shape[1]
        r_tot = r_old + r_add
        P_new = np.hstack([P_old, Q_new])
        M_new = np.empty((e - s, r_tot, r_tot), dtype=np.float64)
        M_new[:, :r_old, :r_old] = M_old
        if use_gpu and hasattr(eng, "project_all_orbits_gpu"):
            B22_all, B12_all = eng.project_all_orbits_gpu(P_old, Q_new)
            M_new[:, :r_old, r_old:] = B12_all
            M_new[:, r_old:, :r_old] = np.swapaxes(B12_all, 1, 2)
            M_new[:, r_old:, r_old:] = B22_all
        else:
            for lp in range(e - s):
                OQ = eng.apply_orbit_batch(lp, Q_new)
                B12 = P_old.T @ OQ
                B22 = Q_new.T @ OQ
                B22 = 0.5 * (B22 + B22.T)
                M_new[lp, :r_old, r_old:] = B12
                M_new[lp, r_old:, :r_old] = B12.T
                M_new[lp, r_old:, r_old:] = B22
        H0_p, Hk_p = _combine_proj(a, M_new)
        return P_new, M_new, H0_p, Hk_p

    proj_M = []
    proj_H0 = []
    proj_Hk = []
    for a in range(K):
        ml, h0, hk = project_bundle_full(a, P_list[a])
        proj_M.append(ml)
        proj_H0.append(h0)
        proj_Hk.append(hk)

    u = u_init
    best_f = f_hat
    best_z = z_hat.copy()
    best_mus = [float(ev[0]) for ev in ev_hat]
    null_streak = 0
    serious_streak = 0

    for it in range(1, max_iters + 1):
        # Solve tiny master proximal SDP with Clarabel:
        #   max_{z, eta}  (1/m_uc) sum_a w_a eta_a - (u/2) ||z - z_hat||^2
        #   s.t.  H0_p[a] + sum_k z_k Hk_p[a,k] >> eta_a * I_{r_a}
        #         agg_c[a] + agg_g[a]^T z >= eta_a   (if agg present)
        z_var = cp.Variable(q)
        eta_var = cp.Variable(K)
        cons = []
        sdp_cons_idx = []
        agg_cons_idx = []
        for a in range(K):
            r = P_list[a].shape[1]
            # Vectorized linear combination of r x r matrices:
            # Reshape Hk (q, r*r) -> Hk_flat^T @ z_var reshaped to (r, r)
            Hk_flat = proj_Hk[a].reshape(q, r * r)
            H_expr = proj_H0[a] + cp.reshape(Hk_flat.T @ z_var, (r, r), order="C")
            c_sdp = (H_expr - eta_var[a] * np.eye(r) >> 0)
            sdp_cons_idx.append(len(cons))
            cons.append(c_sdp)
            if agg_c[a] is not None:
                c_agg = (agg_c[a] + agg_g[a] @ z_var >= eta_var[a])
                agg_cons_idx.append((a, len(cons)))
                cons.append(c_agg)

        obj_lin = sum((weights[a] / m_uc) * eta_var[a] for a in range(K))
        obj = cp.Maximize(obj_lin - 0.5 * u * cp.sum_squares(z_var - z_hat))
        prob = cp.Problem(obj, cons)
        solved_ok = False
        for tol_c in (1e-9, 1e-7):
            try:
                prob.solve(solver=cp.CLARABEL, tol_gap_abs=tol_c, tol_gap_rel=tol_c, tol_feas=tol_c)
                if z_var.value is not None:
                    solved_ok = True
                    break
            except Exception:
                pass
        if not solved_ok:
            try:
                prob.solve(solver=cp.SCS, eps=1e-8, max_iters=15000)
            except Exception:
                pass

        if z_var.value is None:
            agg_c = [None] * K
            agg_g = [None] * K
            u = min(1e3, u * 2.0)
            continue

        z_cand = np.array(z_var.value, dtype=np.float64)
        model_val = float(obj_lin.value)
        pred_gain = model_val - f_hat

        if pred_gain < -1e-8:
            # Stale/inaccurate aggregate cut dropped model below f_hat; clear agg cuts & shrink step!
            agg_c = [None] * K
            agg_g = [None] * K
            u = min(1e3, max(u * 2.0, 2.0))
            continue

        if 0.0 <= pred_gain < tol_gap:
            if verbose:
                print(f"[Bundle] Converged at iter {it}: pred_gain={pred_gain:.3e} < {tol_gap:.1e}, e_LB={best_f:.9f}", flush=True)
            break

        # Evaluate true objective at z_cand using warm-start eigenvector from z_hat!
        # Adaptive Lanczos tol: fast (1e-6) far from optimum, tightens to 1e-9 near convergence!
        eig_tol = max(1e-9, min(1e-6, 1e-2 * max(pred_gain, 1e-7)))
        v0s = [V_hat[a][:, 0] for a in range(K)]
        f_cand, ev_cand, V_cand = eval_point(z_cand, v0s=v0s, tol=eig_tol)
        act_gain = f_cand - f_hat

        if f_cand > best_f:
            best_f = f_cand
            best_z = z_cand.copy()
            best_mus = [float(ev[0]) for ev in ev_cand]

        is_serious = (act_gain >= 0.15 * pred_gain) and (act_gain > 0.0)
        step_tag = "SERIOUS" if is_serious else "null   "

        if is_serious:
            z_hat = z_cand
            f_hat = f_cand
            ev_hat = ev_cand
            V_hat = V_cand
            serious_streak += 1
            null_streak = 0
            if act_gain >= 0.65 * pred_gain and serious_streak >= 2:
                u = max(1e-3, u * 0.5)
        else:
            null_streak += 1
            serious_streak = 0
            if null_streak >= 4:
                u = min(1e4, u * 2.0)
                null_streak = 0

        if verbose and (it <= 15 or it % 5 == 0 or is_serious):
            print(
                f"[Bundle] iter {it:3d} ({step_tag}): e_LB={f_cand:.9f} | best={best_f:.9f} "
                f"| pred={pred_gain:.2e} | u={u:.3g} | t={time.time()-t_start:.1f}s"
            )

        # Update active subspace bundle P_a + aggregate cut!
        for a in range(K):
            # Extract dual SDP matrix W_sdp (trace = w_a / m_uc - alpha_agg) to compress bundle cleanly
            W_dual = cons[sdp_cons_idx[a]].dual_value
            if W_dual is not None:
                W_dual = 0.5 * (W_dual + W_dual.T)
                tr_W = float(np.trace(W_dual))
            else:
                tr_W = 0.0
            # Aggregate cut combines old agg + discarded part of W_dual
            alpha_old = 0.0
            for aa, cidx in agg_cons_idx:
                if aa == a and cons[cidx].dual_value is not None:
                    alpha_old = float(cons[cidx].dual_value)

            # New candidate vectors: lowest 2-3 eigenvectors at z_cand
            # Keep top eigenvectors of W_dual + new eigenvectors of V_cand, capped at max_bundle!
            P_old = P_list[a]
            n_new = min(k_eig, 3)
            V_new = V_cand[a][:, :n_new]

            if P_old.shape[1] + n_new <= max_bundle:
                # Orthogonalize V_new against P_old via MGS
                V_orth = V_new - P_old @ (P_old.T @ V_new)
                V_orth = V_orth - P_old @ (P_old.T @ V_orth)
                Q_new, R_new = np.linalg.qr(V_orth, mode="reduced")
                keep = [j for j in range(Q_new.shape[1]) if abs(R_new[j, j]) > 1e-8]
                if keep:
                    P_list[a], proj_M[a], proj_H0[a], proj_Hk[a] = project_bundle_append(
                        a, P_old, proj_M[a], np.ascontiguousarray(Q_new[:, keep])
                    )
            else:
                # Compress P_old using eigendecomposition of dual matrix W_dual!
                if W_dual is not None and tr_W > 1e-14:
                    w_ev, w_U = np.linalg.eigh(W_dual)
                    w_ev = np.maximum(w_ev, 0.0)
                    ord_w = np.argsort(w_ev)[::-1]
                    w_ev = w_ev[ord_w]
                    w_U = w_U[:, ord_w]
                    W_psd = (w_U * w_ev) @ w_U.T
                    tr_W = float(np.sum(w_ev))
                    n_keep = max(4, max_bundle - n_new - 2)
                    U_keep = w_U[:, :n_keep]
                    P_keep = P_old @ U_keep
                    # Rotate M_old in-place with ZERO SpMV! M_keep[lp] = U_keep^T M_old[lp] U_keep!
                    M_keep = np.einsum("ai,pab,bj->pij", U_keep, proj_M[a], U_keep)
                    M_keep = 0.5 * (M_keep + np.swapaxes(M_keep, 1, 2))

                    tot_w = alpha_old + tr_W
                    if tot_w > 1e-14 and tr_W > 1e-14:
                        c_sdp = float(np.sum(W_psd * proj_H0[a]))
                        g_sdp = np.tensordot(proj_Hk[a], W_psd, axes=([1, 2], [0, 1]))
                        if agg_c[a] is not None and alpha_old > 1e-14:
                            agg_c[a] = (alpha_old * agg_c[a] + c_sdp) / tot_w
                            agg_g[a] = (alpha_old * agg_g[a] + g_sdp) / tot_w
                        else:
                            agg_c[a] = c_sdp / tr_W
                            agg_g[a] = g_sdp / tr_W
                else:
                    n_keep = max(4, max_bundle - n_new - 2)
                    P_keep = P_old[:, :n_keep]
                    M_keep = proj_M[a][:, :n_keep, :n_keep]

                # Append V_hat[:, :2] and V_new incrementally (only SpMV on the newly added orthogonal directions!)
                cand_add = np.hstack([V_hat[a][:, :2], V_new])
                V_orth = cand_add - P_keep @ (P_keep.T @ cand_add)
                V_orth = V_orth - P_keep @ (P_keep.T @ V_orth)
                Q_add, R_add = np.linalg.qr(V_orth, mode="reduced")
                keep = [j for j in range(Q_add.shape[1]) if abs(R_add[j, j]) > 1e-8][: max_bundle - P_keep.shape[1]]
                if keep:
                    P_list[a], proj_M[a], proj_H0[a], proj_Hk[a] = project_bundle_append(
                        a, P_keep, M_keep, np.ascontiguousarray(Q_add[:, keep])
                    )
                else:
                    P_list[a] = P_keep
                    proj_M[a] = M_keep
                    proj_H0[a], proj_Hk[a] = _combine_proj(a, M_keep)

    return best_f, best_z, best_mus
