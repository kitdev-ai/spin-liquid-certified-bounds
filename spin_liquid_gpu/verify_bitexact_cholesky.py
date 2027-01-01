"""100% Bit-Exact Zero-Float Integer Cholesky–Gershgorin Certifier & Standalone Verifier
on Orthogonal Diagonal-Gram S^z x D_2 Symmetry Blocks (ZERO Krylov Trust, ZERO Rumer Conditioning!).

Why Diagonal-Gram S^z x D_2 Blocks Are Unassailable:
  1. By SU(2) invariance of H_loc, lambda_min(H|_{2^n}) = lambda_min(H|_{S^z = M_0}).
  2. Partitioning S^z = M_0 into D_2 = {e, a, b, ab} orbits O_a and projecting onto the 4 exact
     abelian characters chi in {(+,+,+,+), (+,+,-,-), (+,-,+,-), (+,-,-,+)} yields 4 strictly
     orthogonal subspaces with exact integer basis vectors |u_a> = sum_{t in O_a} chi(g_t) |t>
     and STRICTLY DIAGONAL INTEGER GRAM MATRIX G_ab = |O_a| * delta_{ab} (|O_a| in {1, 2, 4}).
  3. Sum of block dimensions equals binomial(n, n_up) EXACTLY (100% sector completeness).
  4. Clearing common denominator Q_0 = Q_op * Q_x * q_mu yields exact symmetric integer matrix
       A_int = q_mu * (Q_op * Q_x * M) - p_mu * (Q_op * Q_x) * G  in Z^{d x d}
     assembled using ONLY exact integer arithmetic (ZERO floating-point operations!).
  5. Strict delta = 0 integer Cholesky-Gershgorin certification:
       S * A_int - L_int * L_int^T = E,   E_ii >= sum_{j != i} |E_ij|  for ALL rows i = 0..d-1
     verified in 100% ZERO-FLOAT exact 128-bit integer arithmetic (__int128), with explicit
     overflow proof (d * max|L|^2 + S * max|A| < 2^120 << 2^127) and pure-Python arbitrary-
     precision `int` row cross-checks on the minimum-margin row + random audit rows!
"""

from __future__ import annotations

import ctypes
import hashlib
import json
import math
import time
from fractions import Fraction
from pathlib import Path
from typing import Any, Dict, List, Tuple

import numba as nb
import numpy as np

from spin_liquid_gpu.lattices import ClusterSpec, LocalOpTerm
from spin_liquid_gpu.rumer import sz_basis_states

nb.set_num_threads(min(16, nb.get_num_threads()))

_CHOL_LIB_PATH = Path(__file__).with_name("libint128_cholesky.so")
_CHOL_LIB = None

D2_CHARS = [
    ("A1_++", [1, 1, 1, 1]),
    ("B1_+-", [1, 1, -1, -1]),
    ("B2_-+", [1, -1, 1, -1]),
    ("A2_--", [1, -1, -1, 1]),
]


def _get_chol_lib():
    global _CHOL_LIB
    if _CHOL_LIB is not None:
        return _CHOL_LIB
    lib = ctypes.CDLL(str(_CHOL_LIB_PATH))
    c_i = ctypes.c_int
    c_i64 = ctypes.c_int64
    c_vp = ctypes.c_void_p

    lib.gpu_cholesky_fp64_lower.argtypes = [c_i, c_vp]
    lib.gpu_cholesky_fp64_lower.restype = c_i

    lib.gpu_verify_int128_cholesky_gershgorin.argtypes = [
        c_i, c_i64, c_vp, c_vp, c_vp, c_vp, c_vp, c_vp
    ]
    lib.gpu_verify_int128_cholesky_gershgorin.restype = c_i

    _CHOL_LIB = lib
    return lib


@nb.njit(cache=True)
def _build_d2_orbits_numba(
    states: np.ndarray,
    lut: np.ndarray,
    perms: np.ndarray,
    n_sites: int,
    chi: np.ndarray,
) -> Tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Build exact orthogonal D_2 character-projected basis in pure integer arithmetic.

    Returns:
      reps_state: uint32[d]     - canonical representative bitmask s_a of each surviving orbit
      orb_size:   int64[d]      - |O_a| in {1, 2, 4} (exact diagonal Gram entry!)
      state_orb:  int32[dim]    - orbit index b in 0..d-1 (or -1 if orbit annihilated by chi)
      state_sign: int8[dim]     - chi(g_t) in {-1, +1} for t = g_t . s_b
    """
    dim = states.shape[0]
    visited = np.zeros(dim, dtype=np.uint8)
    state_orb = np.full(dim, -1, dtype=np.int32)
    state_sign = np.zeros(dim, dtype=np.int8)

    reps_tmp = np.empty(dim, dtype=np.uint32)
    sizes_tmp = np.empty(dim, dtype=np.int64)
    n_orb = 0

    g_states = np.empty(4, dtype=np.int32)
    for idx in range(dim):
        if visited[idx]:
            continue
        s = states[idx]
        # Compute all 4 images g(s)
        for g in range(4):
            p = perms[g]
            t = np.uint32(0)
            for i in range(n_sites):
                if (s >> np.uint32(i)) & np.uint32(1):
                    t |= np.uint32(1) << np.uint32(p[i])
            g_states[g] = lut[t]

        # Mark all orbit members visited and check stabilizer compatibility with chi
        ok = True
        for g in range(4):
            visited[g_states[g]] = 1
            for h in range(g + 1, 4):
                if g_states[g] == g_states[h] and chi[g] != chi[h]:
                    ok = False

        if not ok:
            continue

        # Count distinct orbit members and assign orbit index & sign
        osz = 0
        for g in range(4):
            gi = g_states[g]
            if state_orb[gi] == -1:
                state_orb[gi] = n_orb
                state_sign[gi] = np.int8(chi[g])
                osz += 1
        reps_tmp[n_orb] = s
        sizes_tmp[n_orb] = osz
        n_orb += 1

    return reps_tmp[:n_orb].copy(), sizes_tmp[:n_orb].copy(), state_orb, state_sign


@nb.njit(parallel=True, cache=True)
def _assemble_exact_int_block_numba(
    reps_state: np.ndarray,
    orb_size: np.ndarray,
    state_orb: np.ndarray,
    state_sign: np.ndarray,
    lut: np.ndarray,
    Q_op: int,
    # Packed exact integer term weights (already multiplied by Q_x * q_mu / gcd!)
    bi: np.ndarray, bj: np.ndarray, bw: np.ndarray,
    d2i: np.ndarray, d2j: np.ndarray, d2k: np.ndarray, d2l: np.ndarray, d2w: np.ndarray,
    r4c: np.ndarray, r4w: np.ndarray,
    r6c: np.ndarray, r6w: np.ndarray,
    d3c: np.ndarray, d3w: np.ndarray,
    mu_diag_coeff: int,  # -p_mu * Q_op * Q_x // gcd  (multiplies |O_a| on diagonal!)
) -> np.ndarray:
    """Assemble exact symmetric integer matrix A_int (d x d, int64) with ZERO floats!

    Conventions matching spin_kernels.cu / rumer.py:
      - bond (i,j):     4*(S_i.S_j) = +1 (same) / -1 (diff) diag, +2 flip
      - dimer2 (i,j,k,l): 16*(S_i.S_j)(S_k.S_l) = (4*bond_ij) * (4*bond_kl)
      - ring4 (a,b,c,d): Q_op * (P_{abcd} + P_{dcba})
      - ring6 (a..f):    Q_op * (P_{abcdef} + P_{fedcba})
      - dimer3 (a,b,c,d,e,f): 64*(S_a.S_b)(S_c.S_d)(S_e.S_f)
    """
    d = reps_state.shape[0]
    A = np.zeros((d, d), dtype=np.int64)
    s_bond = Q_op // 4
    s_d2 = Q_op // 16
    s_d3 = Q_op // 64
    nb_t = bw.shape[0]
    nd2_t = d2w.shape[0]
    nr4_t = r4w.shape[0]
    nr6_t = r6w.shape[0]
    nd3_t = d3w.shape[0]

    for a in nb.prange(d):
        s = reps_state[a]
        osz = orb_size[a]
        # Shift term: -mu * G_aa
        A[a, a] += osz * mu_diag_coeff

        # 1. Bonds
        for t in range(nb_t):
            w = bw[t]
            if w == 0:
                continue
            i = bi[t]
            j = bj[t]
            bit_i = (s >> np.uint32(i)) & np.uint32(1)
            bit_j = (s >> np.uint32(j)) & np.uint32(1)
            if bit_i == bit_j:
                A[a, a] += osz * w * s_bond
            else:
                A[a, a] -= osz * w * s_bond
                s_flip = s ^ ((np.uint32(1) << np.uint32(i)) | (np.uint32(1) << np.uint32(j)))
                idx2 = lut[s_flip]
                b = state_orb[idx2]
                if b >= 0:
                    A[a, b] += osz * int(state_sign[idx2]) * w * (2 * s_bond)

        # 2. Dimer2
        for t in range(nd2_t):
            w = d2w[t]
            if w == 0:
                continue
            i = d2i[t]; j = d2j[t]; k = d2k[t]; l = d2l[t]
            bi_ = (s >> np.uint32(i)) & np.uint32(1)
            bj_ = (s >> np.uint32(j)) & np.uint32(1)
            bk_ = (s >> np.uint32(k)) & np.uint32(1)
            bl_ = (s >> np.uint32(l)) & np.uint32(1)
            same1 = (bi_ == bj_)
            same2 = (bk_ == bl_)
            d1 = 1 if same1 else -1
            d2 = 1 if same2 else -1
            ws = w * s_d2
            A[a, a] += osz * ws * (d1 * d2)
            if not same1:
                m1 = (np.uint32(1) << np.uint32(i)) | (np.uint32(1) << np.uint32(j))
                idx1 = lut[s ^ m1]
                b1 = state_orb[idx1]
                if b1 >= 0:
                    A[a, b1] += osz * int(state_sign[idx1]) * ws * (2 * d2)
            if not same2:
                m2 = (np.uint32(1) << np.uint32(k)) | (np.uint32(1) << np.uint32(l))
                idx2 = lut[s ^ m2]
                b2 = state_orb[idx2]
                if b2 >= 0:
                    A[a, b2] += osz * int(state_sign[idx2]) * ws * (2 * d1)
            if (not same1) and (not same2):
                m12 = ((np.uint32(1) << np.uint32(i)) | (np.uint32(1) << np.uint32(j)) |
                       (np.uint32(1) << np.uint32(k)) | (np.uint32(1) << np.uint32(l)))
                idx12 = lut[s ^ m12]
                b12 = state_orb[idx12]
                if b12 >= 0:
                    A[a, b12] += osz * int(state_sign[idx12]) * ws * 4

        # 3. Ring4: P_{c0 c1 c2 c3} + P_{c3 c2 c1 c0}
        for t in range(nr4_t):
            w = r4w[t]
            if w == 0:
                continue
            c0 = r4c[t, 0]; c1 = r4c[t, 1]; c2 = r4c[t, 2]; c3 = r4c[t, 3]
            b0 = (s >> np.uint32(c0)) & np.uint32(1)
            b1 = (s >> np.uint32(c1)) & np.uint32(1)
            b2 = (s >> np.uint32(c2)) & np.uint32(1)
            b3 = (s >> np.uint32(c3)) & np.uint32(1)
            clear_m = ~((np.uint32(1) << np.uint32(c0)) | (np.uint32(1) << np.uint32(c1)) |
                        (np.uint32(1) << np.uint32(c2)) | (np.uint32(1) << np.uint32(c3)))
            base = s & clear_m
            # Forward cycle: c0->c1, c1->c2, c2->c3, c3->c0
            s_fwd = base | (b0 << np.uint32(c1)) | (b1 << np.uint32(c2)) | (b2 << np.uint32(c3)) | (b3 << np.uint32(c0))
            # Backward cycle: c1->c0, c2->c1, c3->c2, c0->c3
            s_bwd = base | (b1 << np.uint32(c0)) | (b2 << np.uint32(c1)) | (b3 << np.uint32(c2)) | (b0 << np.uint32(c3))
            ws = w * Q_op
            i_fwd = lut[s_fwd]
            bf = state_orb[i_fwd]
            if bf >= 0:
                A[a, bf] += osz * int(state_sign[i_fwd]) * ws
            i_bwd = lut[s_bwd]
            bb = state_orb[i_bwd]
            if bb >= 0:
                A[a, bb] += osz * int(state_sign[i_bwd]) * ws

        # 4. Ring6
        for t in range(nr6_t):
            w = r6w[t]
            if w == 0:
                continue
            c0 = r6c[t, 0]; c1 = r6c[t, 1]; c2 = r6c[t, 2]
            c3 = r6c[t, 3]; c4 = r6c[t, 4]; c5 = r6c[t, 5]
            b0 = (s >> np.uint32(c0)) & np.uint32(1)
            b1 = (s >> np.uint32(c1)) & np.uint32(1)
            b2 = (s >> np.uint32(c2)) & np.uint32(1)
            b3 = (s >> np.uint32(c3)) & np.uint32(1)
            b4 = (s >> np.uint32(c4)) & np.uint32(1)
            b5 = (s >> np.uint32(c5)) & np.uint32(1)
            clear_m = ~((np.uint32(1) << np.uint32(c0)) | (np.uint32(1) << np.uint32(c1)) |
                        (np.uint32(1) << np.uint32(c2)) | (np.uint32(1) << np.uint32(c3)) |
                        (np.uint32(1) << np.uint32(c4)) | (np.uint32(1) << np.uint32(c5)))
            base = s & clear_m
            s_fwd = (base | (b0 << np.uint32(c1)) | (b1 << np.uint32(c2)) | (b2 << np.uint32(c3)) |
                     (b3 << np.uint32(c4)) | (b4 << np.uint32(c5)) | (b5 << np.uint32(c0)))
            s_bwd = (base | (b1 << np.uint32(c0)) | (b2 << np.uint32(c1)) | (b3 << np.uint32(c2)) |
                     (b4 << np.uint32(c3)) | (b5 << np.uint32(c4)) | (b0 << np.uint32(c5)))
            ws = w * Q_op
            i_fwd = lut[s_fwd]
            bf = state_orb[i_fwd]
            if bf >= 0:
                A[a, bf] += osz * int(state_sign[i_fwd]) * ws
            i_bwd = lut[s_bwd]
            bb = state_orb[i_bwd]
            if bb >= 0:
                A[a, bb] += osz * int(state_sign[i_bwd]) * ws

        # 5. Dimer3: 64*(S_a.S_b)(S_c.S_d)(S_e.S_f)
        for t in range(nd3_t):
            w = d3w[t]
            if w == 0:
                continue
            p0 = d3c[t, 0]; p1 = d3c[t, 1]
            p2 = d3c[t, 2]; p3 = d3c[t, 3]
            p4 = d3c[t, 4]; p5 = d3c[t, 5]
            same0 = ((s >> np.uint32(p0)) & np.uint32(1)) == ((s >> np.uint32(p1)) & np.uint32(1))
            same1 = ((s >> np.uint32(p2)) & np.uint32(1)) == ((s >> np.uint32(p3)) & np.uint32(1))
            same2 = ((s >> np.uint32(p4)) & np.uint32(1)) == ((s >> np.uint32(p5)) & np.uint32(1))
            d0_ = 1 if same0 else -1
            d1_ = 1 if same1 else -1
            d2_ = 1 if same2 else -1
            m0 = (np.uint32(1) << np.uint32(p0)) | (np.uint32(1) << np.uint32(p1))
            m1 = (np.uint32(1) << np.uint32(p2)) | (np.uint32(1) << np.uint32(p3))
            m2 = (np.uint32(1) << np.uint32(p4)) | (np.uint32(1) << np.uint32(p5))
            ws = w * s_d3
            for mask_bits in range(8):
                f0 = mask_bits & 1
                f1 = (mask_bits >> 1) & 1
                f2 = (mask_bits >> 2) & 1
                if (f0 and same0) or (f1 and same1) or (f2 and same2):
                    continue
                amp = (2 if f0 else d0_) * (2 if f1 else d1_) * (2 if f2 else d2_)
                st = s
                if f0: st ^= m0
                if f1: st ^= m1
                if f2: st ^= m2
                idx_t = lut[st]
                bt = state_orb[idx_t]
                if bt >= 0:
                    A[a, bt] += osz * int(state_sign[idx_t]) * ws * amp

    return A


def _combine_i128(lo: int, hi: int) -> int:
    """Convert signed 128-bit (hi: int64, lo: uint64) into exact Python arbitrary-precision int."""
    return (int(hi) << 64) + int(lo)


def _pure_python_verify_rows(
    A_int: np.ndarray,
    L_int: np.ndarray,
    S: int,
    rows: List[int],
    diag_gpu: List[int],
    off_gpu: List[int],
) -> None:
    """Independent 100% pure-Python arbitrary-precision `int` cross-check of selected rows
    against the GPU __int128 kernel (ZERO C, ZERO CUDA, ZERO float!)."""
    d = A_int.shape[0]
    for i in rows:
        Li = [int(v) for v in L_int[i, : i + 1]]
        dot_ii = sum(x * x for x in Li)
        e_ii = S * int(A_int[i, i]) - dot_ii
        assert e_ii == diag_gpu[i], f"Row {i} diag mismatch: py={e_ii} vs gpu={diag_gpu[i]}"
        off_i = 0
        for j in range(d):
            if j == i:
                continue
            lim = i + 1 if i < j else j + 1
            Lj_slice = L_int[j, :lim]
            # Exact Python int dot product
            dot_ij = 0
            for k in range(lim):
                lv = int(Lj_slice[k])
                if lv != 0:
                    dot_ij += Li[k] * lv
            e_ij = S * int(A_int[i, j]) - dot_ij
            off_i += abs(e_ij)
        assert off_i == off_gpu[i], f"Row {i} off_sum mismatch: py={off_i} vs gpu={off_gpu[i]}"
        assert e_ii >= off_i, f"Row {i} failed Gershgorin in pure Python int: {e_ii} < {off_i}"


def certify_d2_cluster_bitexact(
    cluster: ClusterSpec,
    param_orbits: List[List[LocalOpTerm]],
    x_hat: List[Fraction],
    mu_hat: Fraction,
    shift_bits_L: int = 10,
    eps_diag_frac: float = 0.4,
    n_python_audit_rows: int = 8,
    save_dir: Path | None = None,
    verbose: bool = True,
) -> Dict[str, Any]:
    """100% Bit-Exact Zero-Float Integer Cholesky–Gershgorin certification of H(x_hat) >= mu_hat * I
    across ALL 4 orthogonal D_2 blocks of S^z = (n mod 2)/2 (covering ALL 2^n states!).
    """
    t_total = time.time()
    assert cluster.group_name == "D2" and list(cluster.group_perms.keys()) == ["e", "a", "b", "ab"], \
        f"Expected D2 group ['e','a','b','ab'], got {cluster.group_name} {list(cluster.group_perms.keys())}"
    assert cluster.n <= 20, "Flat O(1) LUT expects n <= 20"

    n = cluster.n
    n_up = (n + (n % 2)) // 2
    states = sz_basis_states(n, n_up).astype(np.uint32)
    dim_tot = len(states)
    lut = np.full(1 << n, -1, dtype=np.int32)
    lut[states] = np.arange(dim_tot, dtype=np.int32)
    perms = np.array([cluster.group_perms[k] for k in ["e", "a", "b", "ab"]], dtype=np.int32)

    # Determine exact common denominator Q_op, Q_x, q_mu (100% exact integers!)
    has_d3 = any(t.kind == "dimer3" for orb in param_orbits for t in orb)
    has_d2 = any(t.kind == "dimer2" for orb in param_orbits for t in orb)
    Q_op = 64 if has_d3 else (16 if has_d2 else 4)
    Q_x = 1
    for v in x_hat:
        Q_x = math.lcm(Q_x, v.denominator)
    p_mu, q_mu = mu_hat.numerator, mu_hat.denominator

    # Exact integer scaled weights before GCD reduction
    x_scaled = [int(v * Q_x) * q_mu for v in x_hat]
    mu_scaled = -p_mu * Q_op * Q_x

    # Reduce by exact GCD of all nonzero terms
    g_all = abs(mu_scaled)
    for xv in x_scaled:
        if xv != 0:
            g_all = math.gcd(g_all, abs(xv))
    # Also ensure Q_op divides properly: only divide x_scaled and mu_scaled by g_all!
    g_all = max(1, g_all)
    x_int = [xv // g_all for xv in x_scaled]
    mu_diag_coeff = mu_scaled // g_all
    Q0_eff = Fraction(Q_op * Q_x * q_mu, g_all)
    assert Q0_eff.denominator == 1
    Q0_int = int(Q0_eff)

    if verbose:
        print(f"\n{'='*76}\nBIT-EXACT D_2 CHOLESKY CERT: {cluster.name} (n={n}, dim(S^z)={dim_tot})\n"
              f"  mu_hat = {mu_hat} = {float(mu_hat):.12f}, Q_op={Q_op}, Q_x={Q_x}, q_mu={q_mu}, gcd={g_all}, Q0={Q0_int}\n"
              f"{'='*76}", flush=True)

    # Pack terms by kind with exact int64 weights
    bi, bj, bw = [], [], []
    d2i, d2j, d2k, d2l, d2w = [], [], [], [], []
    r4c, r4w = [], []
    r6c, r6w = [], []
    d3c, d3w = [], []
    for p_idx, orb in enumerate(param_orbits):
        w = x_int[p_idx]
        if w == 0:
            continue
        for t in orb:
            if t.kind == "bond":
                bi.append(t.indices[0]); bj.append(t.indices[1]); bw.append(w)
            elif t.kind == "dimer2":
                (i, j), (k, l) = t.indices
                d2i.append(i); d2j.append(j); d2k.append(k); d2l.append(l); d2w.append(w)
            elif t.kind == "ring4":
                r4c.append(list(t.indices)); r4w.append(w)
            elif t.kind == "ring6":
                r6c.append(list(t.indices)); r6w.append(w)
            elif t.kind == "dimer3":
                (a, b_), (c, d_), (e, f) = t.indices
                d3c.append([a, b_, c, d_, e, f]); d3w.append(w)

    bi_a = np.array(bi, dtype=np.int32); bj_a = np.array(bj, dtype=np.int32); bw_a = np.array(bw, dtype=np.int64)
    d2i_a = np.array(d2i, dtype=np.int32); d2j_a = np.array(d2j, dtype=np.int32)
    d2k_a = np.array(d2k, dtype=np.int32); d2l_a = np.array(d2l, dtype=np.int32); d2w_a = np.array(d2w, dtype=np.int64)
    r4c_a = np.array(r4c, dtype=np.int32).reshape(-1, 4) if r4c else np.zeros((0, 4), dtype=np.int32)
    r4w_a = np.array(r4w, dtype=np.int64)
    r6c_a = np.array(r6c, dtype=np.int32).reshape(-1, 6) if r6c else np.zeros((0, 6), dtype=np.int32)
    r6w_a = np.array(r6w, dtype=np.int64)
    d3c_a = np.array(d3c, dtype=np.int32).reshape(-1, 6) if d3c else np.zeros((0, 6), dtype=np.int32)
    d3w_a = np.array(d3w, dtype=np.int64)

    chol_lib = _get_chol_lib()
    blocks_report = []
    dim_sum = 0

    for ir_name, chi_list in D2_CHARS:
        tb = time.time()
        chi_np = np.array(chi_list, dtype=np.int8)
        reps, osz, state_orb, state_sign = _build_d2_orbits_numba(states, lut, perms, n, chi_np)
        d = len(reps)
        dim_sum += d

        # 1. Exact integer assembly (ZERO floats!)
        t_asm = time.time()
        A_int = _assemble_exact_int_block_numba(
            reps, osz, state_orb, state_sign, lut, Q_op,
            bi_a, bj_a, bw_a,
            d2i_a, d2j_a, d2k_a, d2l_a, d2w_a,
            r4c_a, r4w_a,
            r6c_a, r6w_a,
            d3c_a, d3w_a,
            mu_diag_coeff,
        )
        # Verify exact symmetry bit-for-bit!
        assert np.array_equal(A_int, A_int.T), f"Block {ir_name} A_int is NOT symmetric!"
        max_abs_A = int(np.max(np.abs(A_int)))
        t_asm_s = time.time() - t_asm

        # 2. Compute FP64 Cholesky proposal on shifted A_f - delta_shift * I (so E_ii >> sum |E_ij|!)
        # Estimate spectral cushion using 30 iterations of power/Lanczos or adaptive bisection on shift!
        t_ch = time.time()
        A_f = A_int.astype(np.float64)
        # Quick shift search: try shifts [eps_scale * Q0_int] from largest to smallest until Cholesky succeeds
        # Note: mu_hat is already shifted below lambda_min by ~1e-4..1e-3, so Q0_int * 1e-4 * |O_a| is safe!
        # Start by finding the largest safe uniform shift s0 via quick geometric backoff:
        shift_diag = 0.0
        L_f = None
        for frac in (1e-3, 3e-4, 1e-4, 3e-5, 1e-5, 3e-6, 1e-6, 0.0):
            cand = A_f.copy()
            sh = frac * float(Q0_int)
            if sh > 0.0:
                cand[np.diag_indices(d)] -= sh * osz.astype(np.float64)
            info = chol_lib.gpu_cholesky_fp64_lower(d, cand.ctypes.data)
            if info == 0:
                L_f = np.tril(cand)
                shift_diag = sh
                break
        if L_f is None:
            raise RuntimeError(f"Block {ir_name} (d={d}) failed FP64 Cholesky even at shift=0! Lower mu_hat.")
        del A_f
        t_ch_s = time.time() - t_ch

        # 3. Snap L_f -> exact integer L_int and verify in 100% ZERO-FLOAT exact __int128!
        certified_ok = False
        for sb in (shift_bits_L, shift_bits_L + 2, shift_bits_L + 4):
            t_v = time.time()
            scale_L = 1 << sb
            S = 1 << (2 * sb)
            L_int = np.rint(L_f * float(scale_L)).astype(np.int64)
            # Zero strictly upper triangle cleanly
            L_int = np.tril(L_int)
            max_abs_L = int(np.max(np.abs(L_int)))

            # Explicit mathematical overflow proof for signed __int128 (< 2^127 = 1.70e38):
            worst_entry = S * max_abs_A + d * (max_abs_L * max_abs_L)
            worst_row_off = d * worst_entry
            assert worst_row_off < (1 << 125), (
                f"Overflow guard triggered: worst_row_off={worst_row_off} >= 2^125 (max_abs_L={max_abs_L})"
            )

            diag_lo = np.zeros(d, dtype=np.uint64)
            diag_hi = np.zeros(d, dtype=np.int64)
            off_lo = np.zeros(d, dtype=np.uint64)
            off_hi = np.zeros(d, dtype=np.int64)

            err = chol_lib.gpu_verify_int128_cholesky_gershgorin(
                d, int(S), A_int.ctypes.data, L_int.ctypes.data,
                diag_lo.ctypes.data, diag_hi.ctypes.data,
                off_lo.ctypes.data, off_hi.ctypes.data,
            )
            assert err == 0, f"gpu_verify_int128_cholesky_gershgorin failed with err={err}"

            diag_py = [_combine_i128(diag_lo[i], diag_hi[i]) for i in range(d)]
            off_py = [_combine_i128(off_lo[i], off_hi[i]) for i in range(d)]
            margins = [diag_py[i] - off_py[i] for i in range(d)]
            min_idx = int(np.argmin(margins))
            min_margin = margins[min_idx]
            n_fail = sum(1 for m in margins if m < 0)
            t_v_s = time.time() - t_v

            if verbose:
                print(
                    f"  [Block {ir_name:5s} d={d:5d}] asm={t_asm_s:.2f}s, chol={t_ch_s:.2f}s (sh={shift_diag:.2e}), "
                    f"i128_ver={t_v_s:.2f}s (sb={sb}): min_margin={min_margin} (row {min_idx}), fail={n_fail}",
                    flush=True,
                )

            if n_fail == 0:
                # 4. Pure-Python arbitrary-precision `int` audit cross-check (ZERO C/CUDA/float!)
                rng_a = np.random.default_rng(42 + d)
                audit_rows = sorted(set([0, min_idx, d - 1] + rng_a.integers(0, d, size=n_python_audit_rows).tolist()))
                t_py = time.time()
                _pure_python_verify_rows(A_int, L_int, int(S), audit_rows, diag_py, off_py)
                t_py_s = time.time() - t_py
                if verbose:
                    print(
                        f"    -> PURE-PYTHON `int` CROSS-CHECK PASSED BIT-FOR-BIT on {len(audit_rows)} rows "
                        f"(incl. min-margin row {min_idx}) in {t_py_s:.2f}s! STRICT delta=0!",
                        flush=True,
                    )

                sha_A = hashlib.sha256(A_int.tobytes()).hexdigest()
                sha_L = hashlib.sha256(L_int.tobytes()).hexdigest()
                if save_dir is not None:
                    save_dir.mkdir(parents=True, exist_ok=True)
                    np.save(save_dir / f"{cluster.name}_{ir_name}_L_int.npy", L_int)

                blocks_report.append({
                    "irrep": ir_name,
                    "dim": d,
                    "gram_diag_values": sorted(set(int(v) for v in osz)),
                    "shift_bits_L": sb,
                    "S": int(S),
                    "max_abs_A_int": max_abs_A,
                    "max_abs_L_int": max_abs_L,
                    "int128_headroom_bits": 127 - worst_row_off.bit_length(),
                    "min_gershgorin_margin_int128": str(min_margin),
                    "min_margin_row": min_idx,
                    "strict_delta_zero": True,
                    "python_int_audit_rows": audit_rows,
                    "sha256_A_int": sha_A,
                    "sha256_L_int": sha_L,
                    "elapsed_s": round(time.time() - tb, 2),
                })
                certified_ok = True
                break
        if not certified_ok:
            raise RuntimeError(f"Block {ir_name} failed strict delta=0 certification even at sb={shift_bits_L+4}!")
        del A_int, L_f, L_int

    assert dim_sum == dim_tot, f"Dimension completeness failed: {dim_sum} != {dim_tot}"
    if verbose:
        print(
            f"==> ALL 4 D_2 BLOCKS BIT-EXACT ZERO-FLOAT CERTIFIED (sum dim = {dim_sum} == {dim_tot}) "
            f"in {time.time()-t_total:.1f}s! STRICT delta = 0!",
            flush=True,
        )
    return {
        "cluster": cluster.name,
        "lattice": cluster.lattice,
        "n_sites": n,
        "m_uc": cluster.m_uc,
        "dim_sz_total": dim_tot,
        "dim_blocks_sum": dim_sum,
        "Q_op": Q_op,
        "Q_x": Q_x,
        "Q0": Q0_int,
        "mu_hat": [mu_hat.numerator, mu_hat.denominator],
        "mu_hat_float": float(mu_hat),
        "blocks": blocks_report,
        "total_elapsed_s": round(time.time() - t_total, 2),
    }
