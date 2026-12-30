"""Exact zero-square-root integer non-crossing Rumer basis for SU(2) spin-1/2 systems.

Conventions:
  - Spin-1/2 operators: S_i = (1/2) sigma_i, S_i . S_j = (1/2) P_ij - (1/4) I.
  - Rumer singlet arc (i, j) with i < j represents |up_i down_j> - |down_i up_j>.
  - Unpaired (defect) sites u represent |up_u>.
  - Every basis state |v_a> lies in ker(S^+) cap ker(S^z - S) with integer entries in {-1, 0, +1}.
  - Gram matrix G_S[a, b] = <v_a | v_b> is 100% exact integers (strictly positive definite).
  - Every site permutation P_pi acts via an exact integer matrix M_pi (P_pi |v_b> = sum_a M_pi[a, b] |v_a>).
"""

from __future__ import annotations

from collections import defaultdict
from dataclasses import dataclass
from fractions import Fraction
from typing import Dict, List, Sequence, Tuple
import math
import numpy as np
from scipy import sparse


# A canonical Rumer state:
#   arcs: tuple of (i, j) with i < j, sorted by i
#   defects: tuple of unpaired sites u, sorted ascending
RumerState = Tuple[Tuple[Tuple[int, int], ...], Tuple[int, ...]]


def ballot_number(n: int, two_s: int) -> int:
    """Exact dimension d(n, S) where two_s = 2*S."""
    if two_s < 0 or two_s > n or (n - two_s) % 2 != 0:
        return 0
    p = (n - two_s) // 2
    if p == 0:
        return 1
    return math.comb(n, p) - math.comb(n, p - 1)


def generate_rumer_basis(n: int, two_s: int) -> List[RumerState]:
    """Generate all non-crossing generalized Rumer states for n spins, total spin S = two_s / 2.

    Uses ballot paths from (0, 0) to (n, two_s) staying >= 0:
      +1 pushes site onto stack; -1 pops top of stack to form arc (top, site).
    Remaining items on stack at end are the unpaired defect sites.
    """
    if two_s < 0 or two_s > n or (n - two_s) % 2 != 0:
        return []
    n_arcs = (n - two_s) // 2
    n_pushes = n - n_arcs  # = n_arcs + two_s

    states: List[RumerState] = []
    stack: List[int] = []
    arcs: List[Tuple[int, int]] = []

    def dfs(pos: int, pushes_used: int, pops_used: int) -> None:
        if pos == n:
            states.append((tuple(sorted(arcs)), tuple(stack)))
            return
        # Can push (+1) if pushes_used < n_pushes
        if pushes_used < n_pushes:
            stack.append(pos)
            dfs(pos + 1, pushes_used + 1, pops_used)
            stack.pop()
        # Can pop (-1) if stack is non-empty and pops_used < n_arcs
        if stack and pops_used < n_arcs:
            i = stack.pop()
            arcs.append((i, pos))
            dfs(pos + 1, pushes_used, pops_used + 1)
            arcs.pop()
            stack.append(i)

    dfs(0, 0, 0)
    assert len(states) == ballot_number(n, two_s), (
        f"Expected {ballot_number(n, two_s)} states, got {len(states)}"
    )
    return states


def rumer_gram_entry(n: int, s1: RumerState, s2: RumerState) -> int:
    """Exact integer inner product <v_{s1} | v_{s2}> in O(n) via signed transition-graph loop counting."""
    arcs1, def1 = s1
    arcs2, def2 = s2

    # Build adjacency: for each vertex, partner and orientation (+1 if vertex is start i<j, -1 if end)
    partner1 = [-1] * n
    dir1 = [0] * n
    for i, j in arcs1:
        partner1[i] = j
        dir1[i] = 1   # i -> j
        partner1[j] = i
        dir1[j] = -1  # j <- i

    partner2 = [-1] * n
    dir2 = [0] * n
    for i, j in arcs2:
        partner2[i] = j
        dir2[i] = 1
        partner2[j] = i
        dir2[j] = -1

    visited = [False] * n
    val = 1

    # 1. Handle open paths starting at defects of s1 (not also defects of s2)
    # Wait: every defect of s1 has partner1[u] == -1.
    for u in def1:
        if visited[u]:
            continue
        if partner2[u] == -1:
            # Isolated defect in both s1 and s2: <up|up> = 1
            visited[u] = True
            continue
        # Start path at u with spin = +1 (up). First edge must be in s2.
        curr = u
        spin = 1  # +1 = up, -1 = down
        use_2 = True
        path_sign = 1
        while True:
            visited[curr] = True
            if use_2:
                nxt = partner2[curr]
                if nxt == -1:
                    # Ended at a defect of s2! Must have spin == +1.
                    if spin != 1:
                        return 0
                    break
                # Edge in s2 between curr and nxt:
                # If dir2[curr] == +1 (edge is curr -> nxt), sign is +1 if spin(curr)=+1, -1 if spin(curr)=-1.
                # If dir2[curr] == -1 (edge is nxt -> curr), sign is +1 if spin(nxt)=+1 i.e. spin(curr)=-1.
                # In both cases, sign = dir2[curr] * spin!
                path_sign *= dir2[curr] * spin
                curr = nxt
                spin = -spin
                use_2 = False
            else:
                nxt = partner1[curr]
                if nxt == -1:
                    # Ended at a defect of s1! Must have spin == +1, which is impossible
                    # since an odd number of edges flipped spin to -1.
                    if spin != 1:
                        return 0
                    break
                path_sign *= dir1[curr] * spin
                curr = nxt
                spin = -spin
                use_2 = True
        val *= path_sign

    # 2. Check any unvisited defects of s2: if a path starts at def2 and wasn't visited from def1,
    #    it must end at another defect of s2 (odd length) -> inner product is 0!
    for u in def2:
        if not visited[u]:
            return 0

    # 3. Remaining unvisited vertices belong to closed even cycles alternating s1 and s2 arcs.
    for start in range(n):
        if visited[start]:
            continue
        curr = start
        spin = 1
        use_1 = True
        cycle_sign = 1
        while True:
            visited[curr] = True
            if use_1:
                nxt = partner1[curr]
                cycle_sign *= dir1[curr] * spin
                curr = nxt
                spin = -spin
                use_1 = False
            else:
                nxt = partner2[curr]
                cycle_sign *= dir2[curr] * spin
                curr = nxt
                spin = -spin
                use_1 = True
            if curr == start:
                break
        val *= 2 * cycle_sign

    return val


def compute_gram_matrix(n: int, basis: Sequence[RumerState]) -> np.ndarray:
    """Compute exact symmetric integer Gram matrix G[a, b] = <v_a | v_b> (dtype=object or int64)."""
    d = len(basis)
    # Max entry magnitude is 2^(n/2); for n <= 30, 2^15 = 32768 fits easily in int64!
    G = np.zeros((d, d), dtype=np.int64)
    for a in range(d):
        G[a, a] = rumer_gram_entry(n, basis[a], basis[a])
        for b in range(a + 1, d):
            v = rumer_gram_entry(n, basis[a], basis[b])
            G[a, b] = v
            G[b, a] = v
    return G


def straighten_state(
    arcs: Sequence[Tuple[int, int]],
    defects: Sequence[int],
    memo: Dict[RumerState, Dict[RumerState, int]] | None = None,
) -> Dict[RumerState, int]:
    """Straighten an arbitrary (possibly crossing or defect-enclosing) pairing state
    into an exact integer linear combination of canonical non-crossing Rumer states.

    Input arcs may have arbitrary orientation (i, j); if i > j, flips sign and swaps to (j, i).
    Exact integer identities (verified directly in computational basis):
      1. Crossing (a < b < c < d):  [a,c][b,d] = [a,b][c,d] + [a,d][b,c]
      2. Enclosed defect (a < u < b): [a,b] |up_u> = [a,u] |up_b> + [u,b] |up_a>
    """
    sign = 1
    norm_arcs = []
    for i, j in arcs:
        if i > j:
            sign = -sign
            norm_arcs.append((j, i))
        else:
            norm_arcs.append((i, j))
    key: RumerState = (tuple(sorted(norm_arcs)), tuple(sorted(defects)))

    if memo is not None and key in memo:
        if sign == 1:
            return memo[key]
        return {k: -v for k, v in memo[key].items()}

    arc_list = key[0]
    def_list = key[1]
    n_arcs = len(arc_list)

    # Rule 2 first: find any enclosed defect a < u < b
    for idx, (a, b) in enumerate(arc_list):
        for d_idx, u in enumerate(def_list):
            if a < u < b:
                rest_arcs = arc_list[:idx] + arc_list[idx + 1:]
                rest_defs = def_list[:d_idx] + def_list[d_idx + 1:]
                res1 = straighten_state(rest_arcs + ((a, u),), rest_defs + (b,), memo)
                res2 = straighten_state(rest_arcs + ((u, b),), rest_defs + (a,), memo)
                out: Dict[RumerState, int] = dict(res1)
                for k, v in res2.items():
                    nv = out.get(k, 0) + v
                    if nv == 0:
                        out.pop(k, None)
                    else:
                        out[k] = nv
                if memo is not None:
                    memo[key] = out
                if sign == 1:
                    return out
                return {k: -v for k, v in out.items()}

    # Rule 1: find any crossing a < b < c < d with arcs (a, c) and (b, d)
    for idx1 in range(n_arcs):
        a, c = arc_list[idx1]
        for idx2 in range(idx1 + 1, n_arcs):
            b, d = arc_list[idx2]
            if b > c:
                break  # arcs are sorted by first element
            if a < b < c < d:
                rest_arcs = arc_list[:idx1] + arc_list[idx1 + 1:idx2] + arc_list[idx2 + 1:]
                res1 = straighten_state(rest_arcs + ((a, b), (c, d)), def_list, memo)
                res2 = straighten_state(rest_arcs + ((a, d), (b, c)), def_list, memo)
                out = dict(res1)
                for k, v in res2.items():
                    nv = out.get(k, 0) + v
                    if nv == 0:
                        out.pop(k, None)
                    else:
                        out[k] = nv
                if memo is not None:
                    memo[key] = out
                if sign == 1:
                    return out
                return {k: -v for k, v in out.items()}

    # Already canonical!
    out = {key: 1}
    if memo is not None:
        memo[key] = out
    if sign == 1:
        return out
    return {key: -1}


@dataclass
class RumerSector:
    """Exact integer Rumer representation for a fixed (n, S = two_s / 2) sector."""
    n: int
    two_s: int
    basis: List[RumerState]
    index: Dict[RumerState, int]
    gram: np.ndarray  # int64 (d, d)

    @property
    def dim(self) -> int:
        return len(self.basis)

    def perm_matrix(self, perm: Sequence[int]) -> sparse.csc_matrix:
        """Exact integer sparse matrix M_perm such that P_perm |v_b> = sum_a M_perm[a, b] |v_a>.

        Convention: P_perm moves the spin at site i to site perm[i]
        (equivalently, (P_perm |s_0 ... s_{n-1}>) has spin s_i at position perm[i]).
        Note: for any two permutations p1, p2: P_{p1} P_{p2} = P_{p1 o p2}, so M_{p1 o p2} = M_{p1} @ M_{p2}.
        """
        rows: List[int] = []
        cols: List[int] = []
        data: List[int] = []
        memo: Dict[RumerState, Dict[RumerState, int]] = {}
        idx_map = self.index
        for b, (arcs, defs) in enumerate(self.basis):
            new_arcs = [(perm[i], perm[j]) for (i, j) in arcs]
            new_defs = [perm[u] for u in defs]
            comb = straighten_state(new_arcs, new_defs, memo)
            for st, coeff in comb.items():
                if coeff != 0:
                    rows.append(idx_map[st])
                    cols.append(b)
                    data.append(coeff)
        d = self.dim
        return sparse.csc_matrix((np.array(data, dtype=np.int64), (rows, cols)), shape=(d, d))

    def swap_matrix(self, i: int, j: int) -> sparse.csc_matrix:
        """Exact integer sparse matrix for transposition P_{ij}."""
        perm = list(range(self.n))
        perm[i], perm[j] = perm[j], perm[i]
        return self.perm_matrix(perm)

    def cycle_matrix(self, cycle: Sequence[int]) -> sparse.csc_matrix:
        """Exact integer sparse matrix for cyclic permutation (c0 -> c1 -> ... -> c_{k-1} -> c0)."""
        perm = list(range(self.n))
        k = len(cycle)
        for t in range(k):
            perm[cycle[t]] = cycle[(t + 1) % k]
        return self.perm_matrix(perm)

    def state_to_comp_vector(self, state_idx: int) -> np.ndarray:
        """Expand Rumer basis state |v_{state_idx}> into computational basis (length 2^n, int64).
        Bit i of integer ket corresponds to site i: 0 = down, 1 = up.
        Only for validation on small n <= 16.
        """
        arcs, defs = self.basis[state_idx]
        base_ket = 0
        for u in defs:
            base_ket |= (1 << u)
        kets = [(base_ket, 1)]
        for i, j in arcs:
            new_kets = []
            bit_i = 1 << i
            bit_j = 1 << j
            for ket, coeff in kets:
                # |up_i down_j> - |down_i up_j>
                new_kets.append((ket | bit_i, coeff))
                new_kets.append((ket | bit_j, -coeff))
            kets = new_kets
        vec = np.zeros(1 << self.n, dtype=np.int64)
        for ket, coeff in kets:
            vec[ket] += coeff
        return vec


def build_rumer_sector(n: int, two_s: int, compute_gram: bool = True) -> RumerSector:
    """Build exact RumerSector for n spins and total spin S = two_s / 2."""
    basis = generate_rumer_basis(n, two_s)
    index = {st: i for i, st in enumerate(basis)}
    gram = compute_gram_matrix(n, basis) if compute_gram else np.zeros((0, 0), dtype=np.int64)
    return RumerSector(n=n, two_s=two_s, basis=basis, index=index, gram=gram)


# ==============================================================================
# Exact Rational Point-Group Block-Diagonalization (D2, D3, D4, D6)
# ==============================================================================

@dataclass
class SymIrrepBlock:
    """Exact integer basis U (d x d_blk) for a point-group irrep (or 1 partner of a 2D irrep)."""
    name: str
    irrep_dim: int  # 1 for 1D irrep, 2 for 2D irrep (stored as 1 partner of half size!)
    U: sparse.csc_matrix  # exact int64 matrix of shape (d_sector, d_block)
    G_blk: np.ndarray     # exact int64 matrix U^T G U of shape (d_block, d_block)

    @property
    def dim(self) -> int:
        return self.U.shape[1]


def _independent_columns_exact(mat: np.ndarray) -> List[int]:
    """Select a maximal linearly independent subset of columns of an exact integer/float matrix.
    Uses incremental QR / pivoting in float64 with exact rational fallback check if near singular,
    or exact modular rank over a large prime p = 2^61 - 1 (wait: 2^31 - 1 = 2147483647 fits int64!).
    """
    # Modular Gaussian elimination over prime p = 2147483647 (exact, fast, zero rounding error!)
    # Works directly on integer matrix mat (rows x cols).
    p = 2147483647
    nrows, ncols = mat.shape
    if ncols == 0:
        return []
    # Find nonzero columns first
    pivots: Dict[int, np.ndarray] = {}  # pivot_row -> normalized row/col vector? Use column-basis!
    # Store reduced basis columns indexed by their pivot row
    selected: List[int] = []
    # Sort columns by nnz ascending for maximum sparsity of U!
    col_nnz = np.count_nonzero(mat, axis=0)
    col_order = np.argsort(col_nnz, kind="stable")

    for c in col_order:
        if col_nnz[c] == 0:
            continue
        v = (mat[:, c].astype(np.int64)) % p
        # Reduce against existing pivot vectors
        nz = np.nonzero(v)[0]
        for r in list(pivots.keys()):
            if v[r] != 0:
                v = (v - v[r] * pivots[r]) % p
        nz = np.nonzero(v)[0]
        if len(nz) > 0:
            pr = int(nz[0])
            inv = pow(int(v[pr]), p - 2, p)
            pivots[pr] = (v * inv) % p
            selected.append(int(c))
    selected.sort()
    return selected


def _projectors_for_dihedral(
    group_name: str,
    group_perms: Dict[str, List[int]],
    sector: RumerSector,
) -> List[Tuple[str, int, np.ndarray]]:
    """Build exact integer scaled projectors (scale * P_Gamma) for dihedral group D2, D3, D4, or D6.

    For 2D irreps, projects onto the single sigma_v = +1 partner (half dimension!) since
    an exact unitary intertwiner maps E_+ <-> E_- and commutes with all G-invariant Hamiltonians.
    Returns list of (irrep_name, irrep_dim, scaled_projector_int64).
    """
    d = sector.dim
    if d == 0:
        return []
    I = np.eye(d, dtype=np.int64)
    mats = {k: sector.perm_matrix(perm).toarray() for k, perm in group_perms.items()}

    if group_name == "trivial":
        return [("A", 1, I)]

    if group_name == "D2":
        # Keys: 'e', 'a', 'b', 'ab' (all order 2, abelian)
        Me, Ma, Mb, Mab = mats["e"], mats["a"], mats["b"], mats["ab"]
        return [
            ("Ag", 1, Me + Ma + Mb + Mab),
            ("B1", 1, Me + Ma - Mb - Mab),
            ("B2", 1, Me - Ma + Mb - Mab),
            ("B3", 1, Me - Ma - Mb + Mab),
        ]

    if group_name == "D3":
        # Keys: 'e', 'r', 'r2', 's', 'sr', 'sr2'
        # r^3 = 1, s^2 = 1, s r s = r^2
        Me, Mr, Mr2 = mats["e"], mats["r"], mats["r2"]
        Ms, Msr, Msr2 = mats["s"], mats["sr"], mats["sr2"]
        rot_sum = Me + Mr + Mr2
        ref_sum = Ms + Msr + Msr2
        # 1D irreps (scaled by 6):
        P_A1 = rot_sum + ref_sum
        P_A2 = rot_sum - ref_sum
        # 2D irrep E (P_E = (2*e - r - r2)/3), partner s = +1:
        # 6 * P_{E,+} = (I + s) (2*e - r - r2)
        P_E_full = 2 * Me - Mr - Mr2
        P_Ep = (Me + Ms) @ P_E_full
        return [("A1", 1, P_A1), ("A2", 1, P_A2), ("E+", 2, P_Ep)]

    if group_name == "D4":
        # Keys: 'e', 'r', 'r2', 'r3', 's', 'sr', 'sr2', 'sr3'
        # r^4 = 1, s^2 = 1, s r s = r^3
        Me, Mr, Mr2, Mr3 = mats["e"], mats["r"], mats["r2"], mats["r3"]
        Ms, Msr, Msr2, Msr3 = mats["s"], mats["sr"], mats["sr2"], mats["sr3"]
        P_A1 = Me + Mr + Mr2 + Mr3 + Ms + Msr + Msr2 + Msr3
        P_A2 = Me + Mr + Mr2 + Mr3 - Ms - Msr - Msr2 - Msr3
        P_B1 = Me - Mr + Mr2 - Mr3 + Ms - Msr + Msr2 - Msr3
        P_B2 = Me - Mr + Mr2 - Mr3 - Ms + Msr - Msr2 + Msr3
        # 2D irrep E: P_E = (I - r2)/2; partner s = +1: 4 * P_{E,+} = (I + s)(I - r2)
        P_Ep = (Me + Ms) @ (Me - Mr2)
        return [
            ("A1", 1, P_A1),
            ("A2", 1, P_A2),
            ("B1", 1, P_B1),
            ("B2", 1, P_B2),
            ("E+", 2, P_Ep),
        ]

    if group_name == "D6":
        # Keys: 'e', 'r', 'r2', 'r3', 'r4', 'r5', 's', 'sr', 'sr2', 'sr3', 'sr4', 'sr5'
        # r^6 = 1, s^2 = 1, s r s = r^5
        R = [mats[k] for k in ["e", "r", "r2", "r3", "r4", "r5"]]
        S = [mats[k] for k in ["s", "sr", "sr2", "sr3", "sr4", "sr5"]]
        P_A1 = sum(R) + sum(S)
        P_A2 = sum(R) - sum(S)
        R_alt = R[0] - R[1] + R[2] - R[3] + R[4] - R[5]
        S_alt = S[0] - S[1] + S[2] - S[3] + S[4] - S[5]
        P_B1 = R_alt + S_alt
        P_B2 = R_alt - S_alt
        # E1: chi = [2, 1, -1, -2, -1, 1] on rotations, 0 on reflections
        P_E1_full = 2 * R[0] + R[1] - R[2] - 2 * R[3] - R[4] + R[5]
        P_E1p = (R[0] + S[0]) @ P_E1_full
        # E2: chi = [2, -1, -1, 2, -1, -1] on rotations, 0 on reflections
        P_E2_full = 2 * R[0] - R[1] - R[2] + 2 * R[3] - R[4] - R[5]
        P_E2p = (R[0] + S[0]) @ P_E2_full
        return [
            ("A1", 1, P_A1),
            ("A2", 1, P_A2),
            ("B1", 1, P_B1),
            ("B2", 1, P_B2),
            ("E1+", 2, P_E1p),
            ("E2+", 2, P_E2p),
        ]

    raise ValueError(f"Unsupported dihedral group: {group_name}")


def build_symmetry_blocks(
    sector: RumerSector,
    group_name: str,
    group_perms: Dict[str, List[int]],
) -> List[SymIrrepBlock]:
    """Decompose a RumerSector into exact integer point-group irrep blocks.

    Verifies exact completeness: sum(irrep_dim * block.dim) == sector.dim!
    Also reduces each basis column by its GCD so integer entries stay tiny.
    """
    projs = _projectors_for_dihedral(group_name, group_perms, sector)
    blocks: List[SymIrrepBlock] = []
    total_counted = 0

    for name, irrep_dim, P_int in projs:
        cols = _independent_columns_exact(P_int)
        total_counted += irrep_dim * len(cols)
        if not cols:
            continue
        U_dense = P_int[:, cols].copy()
        # Divide each column by its exact integer GCD to keep entries minimal!
        for j in range(U_dense.shape[1]):
            g = int(np.gcd.reduce(np.abs(U_dense[:, j])))
            if g > 1:
                U_dense[:, j] //= g
        U_sp = sparse.csc_matrix(U_dense, dtype=np.int64)
        G_blk = (U_dense.T @ sector.gram @ U_dense).astype(np.int64)
        blocks.append(SymIrrepBlock(name=name, irrep_dim=irrep_dim, U=U_sp, G_blk=G_blk))

    assert total_counted == sector.dim, (
        f"Symmetry block dimension mismatch for {group_name} (n={sector.n}, 2S={sector.two_s}): "
        f"got {total_counted}, expected {sector.dim}"
    )
    return blocks


# ==============================================================================
# Brute-force S^z exact diagonalization (for Gate 0 validation on n <= 16)
# ==============================================================================

def sz_basis_states(n: int, n_up: int) -> np.ndarray:
    """Return sorted array of integer bitmasks with popcount == n_up."""
    from itertools import combinations
    states = []
    for comb in combinations(range(n), n_up):
        mask = 0
        for b in comb:
            mask |= (1 << b)
        states.append(mask)
    return np.array(sorted(states), dtype=np.int64)


def sz_apply_perm(states: np.ndarray, perm: Sequence[int]) -> sparse.csc_matrix:
    """Exact permutation operator P_perm in an S^z sector (float64 sparse)."""
    dim = len(states)
    n = len(perm)
    idx_map = {int(s): i for i, s in enumerate(states)}
    rows = np.empty(dim, dtype=np.int64)
    cols = np.arange(dim, dtype=np.int64)
    for col, s in enumerate(states):
        ns = 0
        sv = int(s)
        for i in range(n):
            if (sv >> i) & 1:
                ns |= (1 << perm[i])
        rows[col] = idx_map[ns]
    return sparse.csc_matrix((np.ones(dim, dtype=np.float64), (rows, cols)), shape=(dim, dim))


def sz_heisenberg_bond(states: np.ndarray, i: int, j: int) -> sparse.csc_matrix:
    """Exact S_i . S_j = (1/2) P_ij - (1/4) I in an S^z sector."""
    dim = len(states)
    idx_map = {int(s): k for k, s in enumerate(states)}
    bit_i = 1 << i
    bit_j = 1 << j
    mask = bit_i | bit_j
    rows = []
    cols = []
    data = []
    for col, s in enumerate(states):
        sv = int(s)
        bi = (sv >> i) & 1
        bj = (sv >> j) & 1
        if bi == bj:
            rows.append(col)
            cols.append(col)
            data.append(0.25)
        else:
            rows.append(col)
            cols.append(col)
            data.append(-0.25)
            rows.append(idx_map[sv ^ mask])
            cols.append(col)
            data.append(0.5)
    return sparse.csc_matrix((data, (rows, cols)), shape=(dim, dim))
