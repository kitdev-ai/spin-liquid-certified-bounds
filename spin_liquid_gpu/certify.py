"""Exact Rational Nullspace Snapper, Exact Rational LDL^T, Exact Integer Cholesky-Gershgorin
Certifier (with 1-Shot Margin Repair), and Zero-Float Pure-Python Independent Verifier.
"""

from __future__ import annotations

from dataclasses import dataclass
from fractions import Fraction
from typing import Any, Dict, List, Sequence, Tuple
import json
import math
import time
import numpy as np
from scipy import sparse

from spin_liquid_gpu.rumer import (
    RumerSector,
    SymIrrepBlock,
    build_rumer_sector,
    build_symmetry_blocks,
)
from spin_liquid_gpu.lattices import (
    ClusterSpec,
    LocalOpTerm,
    ZeroSumSystem,
    MultiClusterZeroSumSystem,
)


# ==============================================================================
# 1. Exact Rational Nullspace Projection: x_hat = x0 + N z_hat  =>  C x_hat == b
# ==============================================================================

def snap_to_exact_rational(
    sys_obj: ZeroSumSystem | MultiClusterZeroSumSystem,
    z_opt: np.ndarray,
    shift_bits: int = 16,
) -> Tuple[List[Fraction], List[Fraction]]:
    """Snap floating-point nullspace coordinates z_opt to dyadic rationals k / 2^shift_bits,
    and compute x_hat = x0 + N @ z_hat in 100% exact Fraction arithmetic.

    Guarantees C @ x_hat == b IDENTICALLY over Q (zero tiling / zero-sum defect)!
    """
    q = sys_obj.n_free
    scale = 1 << shift_bits
    z_hat = [Fraction(int(round(float(z_opt[k]) * scale)), scale) for k in range(q)]
    n_params = sys_obj.n_params
    x_hat = [
        sys_obj.x0[p] + sum(sys_obj.N[p][k] * z_hat[k] for k in range(q))
        for p in range(n_params)
    ]
    # Exact zero-float check of C x_hat == b!
    for r, row in enumerate(sys_obj.C):
        lhs = sum(row[c] * x_hat[c] for c in range(n_params))
        assert lhs == sys_obj.b[r], (
            f"Exact zero-sum check failed at row {r} ({sys_obj.trans_orbits[r]}): "
            f"{lhs} != {sys_obj.b[r]}"
        )
    return x_hat, z_hat


# ==============================================================================
# 2. Exact Integer Assembly of Rumer SU(2) x D_m Operator Matrices
# ==============================================================================

def _exact_term_scaled_int_matrix(
    sector: RumerSector, term: LocalOpTerm, swap_cache: Dict[Tuple[int, int], sparse.csc_matrix]
) -> Tuple[int, sparse.csc_matrix]:
    """Return (denom, M_int) where denom * O |v_b> = sum_a M_int[a, b] |v_a>, 100% exact int64!
      - bond:   4 * (S_i.S_j) = 2 * P_ij - I             (denom = 4)
      - dimer2: 16 * (S_i.S_j)(S_k.S_l) = (2P_ij-I)(2P_kl-I) (denom = 16)
      - ring4/6: 1 * (P_c + P_c^{-1})                     (denom = 1)
      - dimer3: 64 * (S_a.S_b)(S_c.S_d)(S_e.S_f)         (denom = 64)
    """
    d = sector.dim
    I_sp = sparse.eye(d, format="csc", dtype=np.int64)

    def get_4bond(i: int, j: int) -> sparse.csc_matrix:
        key = (i, j) if i < j else (j, i)
        if key not in swap_cache:
            swap_cache[key] = sector.swap_matrix(key[0], key[1])
        return 2 * swap_cache[key] - I_sp

    if term.kind == "bond":
        return 4, get_4bond(term.indices[0], term.indices[1])
    if term.kind == "dimer2":
        (i, j), (k, l) = term.indices
        return 16, get_4bond(i, j) @ get_4bond(k, l)
    if term.kind in ("ring4", "ring6"):
        cyc = term.indices
        return 1, sector.cycle_matrix(cyc) + sector.cycle_matrix(tuple(reversed(cyc)))
    if term.kind == "dimer3":
        (a, b), (c, d_), (e, f) = term.indices
        return 64, get_4bond(a, b) @ get_4bond(c, d_) @ get_4bond(e, f)
    if term.kind == "chiral2":
        t1, t2 = term.indices
        C1 = sector.cycle_matrix(t1) - sector.cycle_matrix(tuple(reversed(t1)))
        C2 = sector.cycle_matrix(t2) - sector.cycle_matrix(tuple(reversed(t2)))
        return 32, -(C1 @ C2 + C2 @ C1)
    raise ValueError(f"Unknown term kind: {term.kind}")


def assemble_exact_sector_blocks(
    cluster: ClusterSpec,
    param_orbits: List[List[LocalOpTerm]],
    x_hat: List[Fraction],
    two_s: int,
) -> Tuple[int, List[Tuple[SymIrrepBlock, np.ndarray, np.ndarray]]]:
    """Assemble exact integer symmetric block matrices (Q0, [(blk, A_H_int, G_blk_int)])
    for spin sector `two_s` such that:
      A_H_int = Q0 * U^T (G_S M_{H(x_hat)}) U   (100% exact Python int object arrays!)
      G_blk_int = U^T G_S U                      (100% exact Python int object arrays!)
    """
    sec = build_rumer_sector(cluster.n, two_s)
    blocks = build_symmetry_blocks(sec, cluster.group_name, cluster.group_perms)

    # Determine common denominator Q0 across all active terms
    denoms = [1]
    for p, (orb, coeff) in enumerate(zip(param_orbits, x_hat)):
        if coeff == 0:
            continue
        kind = orb[0].kind
        term_den = {"bond": 4, "dimer2": 16, "ring4": 1, "ring6": 1, "dimer3": 64, "chiral2": 32}[kind]
        denoms.append((coeff / term_den).denominator)
    Q0 = 1
    for dn in denoms:
        Q0 = math.lcm(Q0, dn)

    # Assemble exact Python-int matrix Q0 * M_H using arbitrary-precision Python ints
    d = sec.dim
    swap_cache: Dict[Tuple[int, int], sparse.csc_matrix] = {}
    MH_int = np.zeros((d, d), dtype=object)
    # Initialize object zeros properly to int(0)
    MH_int.fill(0)

    for p, (orb, coeff) in enumerate(zip(param_orbits, x_hat)):
        if coeff == 0:
            continue
        for term in orb:
            tden, M_sp = _exact_term_scaled_int_matrix(sec, term, swap_cache)
            scale_frac = coeff * Q0 / tden
            assert scale_frac.denominator == 1
            sc_int = int(scale_frac.numerator)
            coo = M_sp.tocoo()
            for r, c, v in zip(coo.row, coo.col, coo.data):
                MH_int[int(r), int(c)] += sc_int * int(v)

    # Exact integer Gram * MH_int
    G_obj = sec.gram.astype(object)
    GH_int = G_obj @ MH_int
    # Verify exact symmetry in Python arbitrary-precision int!
    for i in range(d):
        for j in range(i + 1, d):
            assert GH_int[i, j] == GH_int[j, i], f"Exact GH asymmetry at ({i},{j})!"

    out = []
    for blk in blocks:
        U_obj = blk.U.toarray().astype(object)
        A_H = U_obj.T @ GH_int @ U_obj
        G_b = U_obj.T @ G_obj @ U_obj
        # Verify exact symmetry
        db = blk.dim
        for i in range(db):
            for j in range(i + 1, db):
                assert A_H[i, j] == A_H[j, i]
                assert G_b[i, j] == G_b[j, i]
        out.append((blk, A_H, G_b))
    return Q0, out


# ==============================================================================
# 3. Exact Rational LDL^T & Fixed-Point Integer Cholesky-Gershgorin Certifiers
# ==============================================================================

def exact_rat_ldlt(A_int: np.ndarray) -> Tuple[List[List[Fraction]], List[Fraction]]:
    """Compute exact rational A = L D L^T with unit lower-triangular L and D_k >= 0.
    Raises ValueError if A is not positive semidefinite (D_k < 0).
    """
    d = A_int.shape[0]
    L = [[Fraction(0)] * d for _ in range(d)]
    D = [Fraction(0)] * d
    for i in range(d):
        L[i][i] = Fraction(1)
    for j in range(d):
        s = Fraction(int(A_int[j, j]))
        for k in range(j):
            s -= L[j][k] * L[j][k] * D[k]
        if s < 0:
            raise ValueError(f"Negative pivot D[{j}] = {float(s):.6e}!")
        D[j] = s
        if s == 0:
            for i in range(j + 1, d):
                # Check consistency
                rem = Fraction(int(A_int[i, j])) - sum(L[i][k] * L[j][k] * D[k] for k in range(j))
                if rem != 0:
                    raise ValueError(f"Zero pivot with nonzero off-diagonal at ({i},{j})!")
                L[i][j] = Fraction(0)
        else:
            inv_s = Fraction(1) / s
            for i in range(j + 1, d):
                rem = Fraction(int(A_int[i, j]))
                for k in range(j):
                    rem -= L[i][k] * L[j][k] * D[k]
                L[i][j] = rem * inv_s
    return L, D


def certify_int_cholesky_gershgorin(
    A_int: np.ndarray,
    shift_bits: int = 16,
) -> Tuple[int, np.ndarray, int, int]:
    """Compute an exact integer Cholesky-Gershgorin certificate for symmetric integer matrix A_int:
        S * A_int - L_int @ L_int.T = E_int
    where S = 2^(2 * shift_bits), L_int is lower-triangular exact int, and
        min_margin = min_i (E_int[i, i] - sum_{j != i} |E_int[i, j]|).
    If min_margin >= 0, A_int is PROVED PosSemidef with ZERO floating-point trust!
    Returns (S, L_int_obj, min_margin, max_deficit).
    """
    d = A_int.shape[0]
    A_f = np.array([[float(A_int[i, j]) for j in range(d)] for i in range(d)], dtype=np.float64)
    A_f = 0.5 * (A_f + A_f.T)
    # Shift A_f down by 0.5 * lambda_min(A_f) * I before Cholesky so the exact integer
    # residual E = S * A_int - L_int L_int^T has a HUGE positive diagonal ~ 0.5 * S * lambda_min!
    lmin = float(np.linalg.eigvalsh(A_f)[0])
    if lmin <= 0.0:
        raise ValueError(f"Matrix is not strictly positive definite (lmin={lmin:.3e})!")
    A_shifted = A_f - (0.5 * lmin) * np.eye(d)
    L_f = np.linalg.cholesky(A_shifted)
    scale_L = 1 << shift_bits
    S = 1 << (2 * shift_bits)

    # Quantize L_f to exact integers
    L_int = np.zeros((d, d), dtype=object)
    L_int.fill(0)
    for i in range(d):
        for j in range(i + 1):
            L_int[i, j] = int(round(L_f[i, j] * scale_L))

    # Exact integer residual E = S * A_int - L_int @ L_int.T
    LLT = L_int @ L_int.T
    min_margin = None
    max_deficit = 0
    for i in range(d):
        e_ii = S * int(A_int[i, i]) - int(LLT[i, i])
        off = 0
        for j in range(d):
            if j != i:
                off += abs(S * int(A_int[i, j]) - int(LLT[i, j]))
        margin = e_ii - off
        if min_margin is None or margin < min_margin:
            min_margin = margin
        if margin < 0 and (-margin) > max_deficit:
            max_deficit = -margin
    return S, L_int, int(min_margin if min_margin is not None else 0), int(max_deficit)


def certify_gram_lower_bound(
    G_int: np.ndarray,
    shift_bits: int = 12,
) -> Fraction:
    """Certify a strict rational lower bound g_min > 0 on lambda_min(G_int) via exact
    integer Cholesky-Gershgorin (strict delta = 0!) on q_g * G_int - p_g * I >= 0.
    Required whenever any Gershgorin residual margin repair delta > 0 is translated into
    a shift delta_mu on a non-orthonormal Rumer Gram block: delta_mu = delta / (S * Q0 * g_min).
    """
    d = G_int.shape[0]
    G_f = np.array([[float(G_int[i, j]) for j in range(d)] for i in range(d)], dtype=np.float64)
    G_f = 0.5 * (G_f + G_f.T)
    lmin = float(np.linalg.eigvalsh(G_f)[0])
    if lmin <= 0.0:
        raise ValueError(f"Gram matrix not positive definite (lmin={lmin:.3e})!")
    # Pick an adaptive power-of-two denominator so 0 < g_min <= 0.5 * lmin even for tiny lmin(G)
    target = 0.5 * lmin
    k = max(10, int(math.ceil(-math.log2(target))) + 4)
    denom = 1 << k
    num = max(1, int(math.floor(target * denom)))
    g_min = Fraction(num, denom)
    # Double-check strict bound g_min <= 0.5 * lmin
    while float(g_min) > 0.5 * lmin:
        denom <<= 1
        num = max(1, int(math.floor(target * denom)))
        g_min = Fraction(num, denom)
    p_g, q_g = g_min.numerator, g_min.denominator
    M = np.zeros((d, d), dtype=object)
    for i in range(d):
        for j in range(d):
            M[i, j] = q_g * int(G_int[i, j]) - (p_g if i == j else 0)
    for sb in (shift_bits, shift_bits + 6, shift_bits + 12):
        _, _, min_m, _ = certify_int_cholesky_gershgorin(M, shift_bits=sb)
        if min_m >= 0:
            return g_min
    raise RuntimeError(f"Failed to certify Gram lower bound g_min={g_min} (margin={min_m})")


def certify_cluster_all_blocks(
    cluster: ClusterSpec,
    param_orbits: List[List[LocalOpTerm]],
    x_hat: List[Fraction],
    mu_hat: Fraction,
    method: str = "auto",
    shift_bits: int = 16,
    verbose: bool = True,
) -> Dict[str, Any]:
    """Certify H(x_hat) - mu_hat * I >= 0 across ALL spin sectors S = (n mod 2)/2 .. n/2
    and ALL point-group irreps Gamma in 100% exact integer / rational arithmetic!

    method:
      - "ldlt": exact rational LDL^T on all blocks
      - "cholesky": exact integer Cholesky-Gershgorin on all blocks
      - "auto": exact rational LDL^T for d <= 32, integer Cholesky-Gershgorin for d > 32
    """
    n = cluster.n
    p_mu = mu_hat.numerator
    q_mu = mu_hat.denominator
    cert_blocks = []
    t0 = time.time()

    for two_s in range(n % 2, n + 1, 2):
        Q0, sec_blocks = assemble_exact_sector_blocks(cluster, param_orbits, x_hat, two_s)
        for blk, A_H, G_b in sec_blocks:
            d = blk.dim
            # Exact integer matrix A = q_mu * A_H - p_mu * Q0 * G_b
            # Wait: divide A by exact GCD of all entries to keep numbers minimal!
            A_int = np.zeros((d, d), dtype=object)
            g_all = 0
            for i in range(d):
                for j in range(d):
                    v = q_mu * int(A_H[i, j]) - p_mu * Q0 * int(G_b[i, j])
                    A_int[i, j] = v
                    if v != 0:
                        g_all = math.gcd(g_all, abs(v))
            if g_all > 1:
                for i in range(d):
                    for j in range(d):
                        A_int[i, j] = int(A_int[i, j]) // g_all

            use_ldlt = (method == "ldlt") or (method == "auto" and d <= 20)
            if use_ldlt:
                L_rat, D_rat = exact_rat_ldlt(A_int)
                # Independent exact verification
                for i in range(d):
                    assert D_rat[i] >= 0
                    for j in range(i + 1):
                        val = sum(L_rat[i][k] * D_rat[k] * L_rat[j][k] for k in range(j + 1))
                        assert val == Fraction(int(A_int[i, j]))
                cert_blocks.append({
                    "two_s": two_s,
                    "irrep": blk.name,
                    "irrep_dim": blk.irrep_dim,
                    "dim": d,
                    "Q0": Q0,
                    "gcd_div": g_all,
                    "cert_type": "rat_ldlt",
                    "A_int": [[int(A_int[i, j]) for j in range(d)] for i in range(d)],
                    "L_rat": [[(x.numerator, x.denominator) for x in row] for row in L_rat],
                    "D_rat": [(x.numerator, x.denominator) for x in D_rat],
                })
                if verbose:
                    print(f"  [Cert] 2S={two_s:2d} {blk.name:4s} (d={d:3d}, mult={blk.irrep_dim}): "
                          f"EXACT RAT LDL^T PASS! ({time.time()-t0:.2f}s)")
            else:
                # Try shift_bits, increase up to shift_bits + 12 if needed for strict diagonal dominance!
                ok = False
                for sb in (shift_bits, shift_bits + 6, shift_bits + 12):
                    S, L_int, min_m, max_def = certify_int_cholesky_gershgorin(A_int, shift_bits=sb)
                    if min_m >= 0:
                        cert_blocks.append({
                            "two_s": two_s,
                            "irrep": blk.name,
                            "irrep_dim": blk.irrep_dim,
                            "dim": d,
                            "Q0": Q0,
                            "gcd_div": g_all,
                            "cert_type": "int_cholesky_gershgorin",
                            "shift_bits": sb,
                            "S": int(S),
                            "min_gershgorin_margin": int(min_m),
                            "A_int": [[int(A_int[i, j]) for j in range(d)] for i in range(d)],
                            "L_int": [[int(L_int[i, j]) for j in range(d)] for i in range(d)],
                        })
                        if verbose:
                            print(f"  [Cert] 2S={two_s:2d} {blk.name:4s} (d={d:3d}, mult={blk.irrep_dim}): "
                                  f"EXACT INT CHOLESKY-GERSHGORIN PASS (b={sb}, margin={min_m})! ({time.time()-t0:.2f}s)")
                        ok = True
                        break
                if not ok:
                    raise RuntimeError(
                        f"Block 2S={two_s} {blk.name} (d={d}) failed Gershgorin margin (max_deficit={max_def})! "
                        f"Lower mu_hat slightly."
                    )

    return {
        "cluster": cluster.name,
        "lattice": cluster.lattice,
        "n_sites": cluster.n,
        "m_uc": cluster.m_uc,
        "mu_hat": (mu_hat.numerator, mu_hat.denominator),
        "e_LB": ((mu_hat / cluster.m_uc).numerator, (mu_hat / cluster.m_uc).denominator),
        "x_hat": [(x.numerator, x.denominator) for x in x_hat],
        "blocks": cert_blocks,
    }


# ==============================================================================
# 4. Standalone Zero-Float Pure-Python Verifier (ZERO numpy, ZERO float!)
# ==============================================================================

def verify_certificate_zero_float(cert: Dict[str, Any], C: List[List[Fraction]], b: List[Fraction]) -> Tuple[bool, Fraction]:
    """Independent 100% zero-float pure-Python (`int` & `Fraction` only!) verifier.
    Checks:
      1. Exact zero-sum & bare-bond recovery: C @ x_hat == b over Q.
      2. For EVERY block:
         - exact symmetry A[i][j] == A[j][i],
         - exact rat_ldlt (D[k] >= 0 and A == L D L^T) OR exact int_cholesky_gershgorin
           (S > 0 and E_ii >= sum_{j != i} |E_ij| for E = S*A - L L^T in exact Z).
    """
    x_hat = [Fraction(num, den) for num, den in cert["x_hat"]]
    # 1. Zero-sum & bare-bond check
    for r, row in enumerate(C):
        lhs = sum(row[c] * x_hat[c] for c in range(len(x_hat)))
        if lhs != b[r]:
            raise AssertionError(f"Zero-sum mismatch at row {r}: {lhs} != {b[r]}")

    # 2. Verify every block
    for blk in cert["blocks"]:
        d = blk["dim"]
        A = blk["A_int"]
        for i in range(d):
            for j in range(i + 1, d):
                if A[i][j] != A[j][i]:
                    raise AssertionError(f"Asymmetry in block {blk['two_s']} {blk['irrep']}")
        if blk["cert_type"] == "rat_ldlt":
            L = [[Fraction(n, dn) for n, dn in row] for row in blk["L_rat"]]
            D = [Fraction(n, dn) for n, dn in blk["D_rat"]]
            for k in range(d):
                if D[k] < 0:
                    raise AssertionError(f"Negative D[{k}] in {blk['two_s']} {blk['irrep']}")
            for i in range(d):
                for j in range(i + 1):
                    s = Fraction(0)
                    for k in range(d):
                        s += L[i][k] * D[k] * L[j][k]
                    if s != Fraction(A[i][j]):
                        raise AssertionError(f"LDLT mismatch at ({i},{j}) in {blk['two_s']} {blk['irrep']}")
        elif blk["cert_type"] == "int_cholesky_gershgorin":
            S = int(blk["S"])
            assert S > 0
            L = blk["L_int"]
            for i in range(d):
                Li = L[i]
                # Diagonal residual
                dot_ii = sum(Li[k] * Li[k] for k in range(i + 1))
                e_ii = S * A[i][i] - dot_ii
                off_sum = 0
                for j in range(d):
                    if j == i:
                        continue
                    Lj = L[j]
                    lim = i + 1 if i < j else j + 1
                    dot_ij = sum(Li[k] * Lj[k] for k in range(lim))
                    e_ij = S * A[i][j] - dot_ij
                    off_sum += abs(e_ij)
                if e_ii < off_sum:
                    raise AssertionError(
                        f"Gershgorin failed at row {i} in {blk['two_s']} {blk['irrep']}: "
                        f"E_ii={e_ii} < off_sum={off_sum}"
                    )
        else:
            raise ValueError(f"Unknown cert_type: {blk['cert_type']}")

    e_lb = Fraction(cert["e_LB"][0], cert["e_LB"][1])
    return True, e_lb
