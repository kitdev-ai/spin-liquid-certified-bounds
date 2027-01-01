"""Exact lattice geometries, point groups, operator dictionaries, and rational zero-sum nullspaces.

Supports:
  - 2D Square J1-J2 (J2/J1 = 1/2): 2x2, 3x3, 3x4, 4x4
  - 2D Kagome KHAF (J = 1): 3-site triangle, 12-site Star (D6), 19-site Double-Star (D2),
    21-site Tri-Hexagon (D3), 24-site Tri-Star (D3/D6)

All coordinates, translation orbits, and zero-sum constraint matrices C x = b are 100% exact
over integers / fractions.Fraction (zero floating-point error in tiling or counterterm cancellation).
"""

from __future__ import annotations

from dataclasses import dataclass
from fractions import Fraction
from itertools import combinations
from typing import Dict, Iterable, List, Sequence, Set, Tuple
import math
import numpy as np


# Site coordinate on a Bravais lattice: (u1, u2, sublattice)
Site = Tuple[int, int, int]


# ==============================================================================
# Lattice Definitions (Square & Kagome)
# ==============================================================================

def square_pos(site: Site) -> Tuple[float, float]:
    return (float(site[0]), float(site[1]))


def kagome_pos(site: Site) -> Tuple[float, float]:
    """2D Euclidean position of Kagome site (u1, u2, tau).
    a1 = (2, 0), a2 = (1, sqrt(3)), NN bond length = 1.
    tau=0: (0, 0), tau=1: a1/2 = (1, 0), tau=2: a2/2 = (0.5, sqrt(3)/2).
    """
    u1, u2, tau = site
    x = 2.0 * u1 + 1.0 * u2
    y = math.sqrt(3.0) * u2
    if tau == 1:
        x += 1.0
    elif tau == 2:
        x += 0.5
        y += 0.5 * math.sqrt(3.0)
    return (x, y)


def kagome_pos_exact_2x(site: Site) -> Tuple[int, int]:
    """Exact integer coordinates (2*x, 2*y/sqrt(3)) for exact Euclidean symmetry matching!
    Since x = X/2 and y = Y*sqrt(3)/2, squared distance is (dX^2 + 3*dY^2) / 4.
    """
    u1, u2, tau = site
    X = 4 * u1 + 2 * u2
    Y = 2 * u2
    if tau == 1:
        X += 2
    elif tau == 2:
        X += 1
        Y += 1
    return (X, Y)


def kagome_dist2_4x(s1: Site, s2: Site) -> int:
    """4 * ||pos(s1) - pos(s2)||^2 as an exact integer. NN bond has dist2_4x == 4."""
    x1, y1 = kagome_pos_exact_2x(s1)
    x2, y2 = kagome_pos_exact_2x(s2)
    dx = x1 - x2
    dy = y1 - y2
    return dx * dx + 3 * dy * dy


def square_dist2(s1: Site, s2: Site) -> int:
    dx = s1[0] - s2[0]
    dy = s1[1] - s2[1]
    return dx * dx + dy * dy


def kagome_rotate60(site: Site) -> Site:
    """Exact 60-degree CCW rotation about the hexagon center (X0, Y0) = (3, 1) on the Kagome lattice."""
    X, Y = kagome_pos_exact_2x(site)
    dX = X - 3
    dY = Y - 1
    Xp = 3 + (dX - 3 * dY) // 2
    Yp = 1 + (dX + dY) // 2
    return _kagome_from_exact_2x(Xp, Yp)


def kagome_reflect_x(site: Site) -> Site:
    """Exact horizontal reflection across the hexagon-center line Y = 1 on the Kagome lattice."""
    X, Y = kagome_pos_exact_2x(site)
    return _kagome_from_exact_2x(X, 2 - Y)


def _kagome_from_exact_2x(X: int, Y: int) -> Site:
    if Y % 2 == 0:
        u2 = Y // 2
        rem = X - 2 * u2
        if rem % 4 == 0:
            return (rem // 4, u2, 0)
        elif (rem - 2) % 4 == 0:
            return ((rem - 2) // 4, u2, 1)
        raise ValueError(f"Not a valid Kagome coordinate: ({X}, {Y})")
    else:
        u2 = (Y - 1) // 2
        rem = X - 2 * u2 - 1
        assert rem % 4 == 0, f"Not a valid Kagome coordinate: ({X}, {Y})"
        return (rem // 4, u2, 2)


def square_rotate90(site: Site) -> Site:
    return (-site[1], site[0], 0)


def square_reflect_x(site: Site) -> Site:
    return (site[0], -site[1], 0)


# ==============================================================================
# Triangular Bravais Lattice (m_uc = 1, D6 point group, zero-float 2x coords)
# ==============================================================================

def tri_pos_exact_2x(site: Site) -> Tuple[int, int]:
    """Exact 2x integer Euclidean coordinates (X, Y) for triangular site (u1, u2, 0).
    a1 = (1, 0), a2 = (1/2, sqrt(3)/2) => 2*x = 2*u1 + u2, 2*y/sqrt(3) = u2.
    4 * ||r_i - r_j||^2 = (X_i - X_j)^2 + 3 * (Y_i - Y_j)^2.
      - NN bonds:     dist2_4x == 4
      - NNN bonds:    dist2_4x == 12
      - 3rd-NN bonds: dist2_4x == 16
    """
    u1, u2, _ = site
    return (2 * u1 + u2, u2)


def tri_dist2_4x(s1: Site, s2: Site) -> int:
    x1, y1 = tri_pos_exact_2x(s1)
    x2, y2 = tri_pos_exact_2x(s2)
    dx = x1 - x2
    dy = y1 - y2
    return dx * dx + 3 * dy * dy


def tri_rotate60(site: Site) -> Site:
    """Exact 60-degree CCW rotation on the triangular lattice: (u1, u2) -> (-u2, u1 + u2)."""
    u1, u2, _ = site
    return (-u2, u1 + u2, 0)


def tri_reflect_x(site: Site) -> Site:
    """Exact reflection across the horizontal axis (Y -> -Y): (u1, u2) -> (u1 + u2, -u2)."""
    u1, u2, _ = site
    return (u1 + u2, -u2, 0)


def _tri_d6_elements():
    def apply_r(k: int):
        def fn(s: Site) -> Site:
            cur = s
            for _ in range(k):
                cur = tri_rotate60(cur)
            return cur
        return fn

    def apply_sr(k: int):
        rfn = apply_r(k)
        def fn(s: Site) -> Site:
            return tri_reflect_x(rfn(s))
        return fn

    elems = {}
    for k in range(6):
        elems[f"r{k}"] = apply_r(k)
        elems[f"sr{k}"] = apply_sr(k)
    return elems


def _build_tri_point_group(sites: List[Site]) -> Tuple[str, Dict[str, List[int]], List[List[Site]]]:
    """Automatically detect maximal dihedral point group (D6, D3, D2) of a triangular cluster
    and construct its exact coset orientations under D6."""
    d6 = _tri_d6_elements()
    n = len(sites)
    e = list(range(n))

    stabilizer: Dict[str, List[int]] = {}
    for name, fn in d6.items():
        perm = _match_perm(sites, [fn(s) for s in sites])
        if perm is not None:
            stabilizer[name] = perm

    order = len(stabilizer)
    orientations: List[List[Site]] = []
    seen_canonical: Set[Tuple[Site, ...]] = set()
    for name in ["r0", "r1", "r2", "r3", "r4", "r5", "sr0", "sr1", "sr2", "sr3", "sr4", "sr5"]:
        img = [d6[name](s) for s in sites]
        min_u1 = min(s[0] for s in img)
        min_u2 = min(s[1] for s in img)
        canon = tuple(sorted((s[0] - min_u1, s[1] - min_u2, s[2]) for s in img))
        if canon not in seen_canonical:
            seen_canonical.add(canon)
            orientations.append(img)

    if order == 12:
        r = stabilizer["r1"]
        s = stabilizer["sr0"]
        r2 = _compose_perm(r, r)
        r3 = _compose_perm(r2, r)
        r4 = _compose_perm(r3, r)
        r5 = _compose_perm(r4, r)
        perms = {
            "e": e, "r": r, "r2": r2, "r3": r3, "r4": r4, "r5": r5,
            "s": s,
            "sr": _compose_perm(s, r),
            "sr2": _compose_perm(s, r2),
            "sr3": _compose_perm(s, r3),
            "sr4": _compose_perm(s, r4),
            "sr5": _compose_perm(s, r5),
        }
        assert _compose_perm(s, _compose_perm(r, s)) == r5
        assert len(orientations) == 1
        return ("D6", perms, orientations)

    if order == 6 and "r2" in stabilizer:
        r = stabilizer["r2"]
        ref_key = next(k for k in stabilizer if k.startswith("sr"))
        s = stabilizer[ref_key]
        r2 = _compose_perm(r, r)
        perms = {
            "e": e, "r": r, "r2": r2,
            "s": s,
            "sr": _compose_perm(s, r),
            "sr2": _compose_perm(s, r2),
        }
        assert _compose_perm(s, _compose_perm(r, s)) == r2
        assert len(orientations) == 2
        return ("D3", perms, orientations)

    if order == 4 and "r3" in stabilizer:
        ab = stabilizer["r3"]
        refs = [k for k in stabilizer if k.startswith("sr")]
        assert len(refs) == 2
        a = stabilizer[refs[0]]
        b = stabilizer[refs[1]]
        assert _compose_perm(a, b) == ab and _compose_perm(b, a) == ab
        perms = {"e": e, "a": a, "b": b, "ab": ab}
        assert len(orientations) == 3
        return ("D2", perms, orientations)

    return ("trivial", {"e": e}, orientations)


def _tri_bare_couplings(J2: Fraction = Fraction(0)) -> Dict[Tuple, Fraction]:
    """The 3 NN (J1=1) and 3 NNN (J2) undirected bond translation orbits per triangular site."""
    nn = [((0, 0, 0), (1, 0, 0)), ((0, 0, 0), (0, 1, 0)), ((0, 0, 0), (1, -1, 0))]
    nnn = [((0, 0, 0), (1, 1, 0)), ((0, 0, 0), (2, -1, 0)), ((0, 0, 0), (1, -2, 0))]
    out: Dict[Tuple, Fraction] = {}
    for a, b in nn:
        assert tri_dist2_4x(a, b) == 4
        out[canonical_bond_orbit(a, b)] = Fraction(1)
    if J2 != 0:
        for a, b in nnn:
            assert tri_dist2_4x(a, b) == 12
            out[canonical_bond_orbit(a, b)] = Fraction(J2)
    return out


# ==============================================================================
# Cluster Definitions
# ==============================================================================

@dataclass
class ClusterSpec:
    name: str
    lattice: str          # "square" or "kagome"
    m_uc: int             # sites per unit cell (1 for square, 3 for kagome)
    sites: List[Site]     # ordered list of n lattice sites
    group_name: str       # "trivial", "D2", "D3", "D4", "D6"
    group_perms: Dict[str, List[int]]  # point group permutations on 0..n-1
    orientations: List[List[Site]]     # R lattice-rotated copies of `sites` (preserving site index!)
    bare_couplings: Dict[Tuple, Fraction]  # canonical translation-orbit of bare bonds -> J_b

    @property
    def n(self) -> int:
        return len(self.sites)


def _match_perm(sites_a: List[Site], sites_b: List[Site]) -> List[int] | None:
    """Return perm such that sites_b[i] == sites_a[perm[i]] up to a uniform Bravais shift, or None."""
    # Check if there exists a translation (du1, du2) mapping sites_b to sites_a
    # Compute centroid difference via exact sum of u1, u2? Better: try matching sites_b[0] to each s in sites_a with same sublattice!
    site_to_idx = {s: idx for idx, s in enumerate(sites_a)}
    n = len(sites_a)
    s0 = sites_b[0]
    for cand in sites_a:
        if cand[2] != s0[2]:
            continue
        du1 = cand[0] - s0[0]
        du2 = cand[1] - s0[1]
        perm = [0] * n
        ok = True
        for i, sb in enumerate(sites_b):
            shifted = (sb[0] + du1, sb[1] + du2, sb[2])
            idx = site_to_idx.get(shifted)
            if idx is None:
                ok = False
                break
            perm[i] = idx
        if ok:
            return perm
    return None


def _compose_perm(p1: List[int], p2: List[int]) -> List[int]:
    """Composition p1 o p2: (p1 o p2)[i] = p1[p2[i]]."""
    return [p1[p2[i]] for i in range(len(p1))]


def _invert_perm(p: List[int]) -> List[int]:
    inv = [0] * len(p)
    for i, v in enumerate(p):
        inv[v] = i
    return inv


def _build_square_d4_group(sites: List[Site]) -> Tuple[str, Dict[str, List[int]], List[List[Site]]]:
    """Detect D4 (or D2) symmetry of a square-lattice cluster and build coset orientations."""
    r1 = _match_perm(sites, [square_rotate90(s) for s in sites])
    s0 = _match_perm(sites, [square_reflect_x(s) for s in sites])
    n = len(sites)
    e = list(range(n))
    if r1 is not None and s0 is not None:
        r2 = _compose_perm(r1, r1)
        r3 = _compose_perm(r2, r1)
        sr = _compose_perm(s0, r1)
        sr2 = _compose_perm(s0, r2)
        sr3 = _compose_perm(s0, r3)
        perms = {"e": e, "r": r1, "r2": r2, "r3": r3, "s": s0, "sr": sr, "sr2": sr2, "sr3": sr3}
        # Verify dihedral relations: s r s = r3
        assert _compose_perm(s0, _compose_perm(r1, s0)) == r3
        return ("D4", perms, [list(sites)])
    # Otherwise check D2 (rot180 + reflect_x)
    r2 = _match_perm(sites, [square_rotate90(square_rotate90(s)) for s in sites])
    if r2 is not None and s0 is not None:
        b = _compose_perm(r2, s0)
        perms = {"e": e, "a": s0, "b": b, "ab": r2}
        # Two orientations: original and rotated 90 deg
        rot90 = [square_rotate90(s) for s in sites]
        return ("D2", perms, [list(sites), rot90])
    return ("trivial", {"e": e}, [list(sites)])


def _kagome_d6_elements():
    """Return the 12 D6 lattice transformations as functions Site -> Site."""
    def apply_r(k: int):
        def fn(s: Site) -> Site:
            cur = s
            for _ in range(k):
                cur = kagome_rotate60(cur)
            return cur
        return fn

    def apply_sr(k: int):
        rfn = apply_r(k)
        def fn(s: Site) -> Site:
            return kagome_reflect_x(rfn(s))
        return fn

    elems = {}
    for k in range(6):
        elems[f"r{k}"] = apply_r(k)
        elems[f"sr{k}"] = apply_sr(k)
    return elems


def _build_kagome_point_group(sites: List[Site]) -> Tuple[str, Dict[str, List[int]], List[List[Site]]]:
    """Automatically detect maximal dihedral point group (D6, D3, or D2) of a Kagome cluster
    and construct its exact coset orientations under D6."""
    d6 = _kagome_d6_elements()
    n = len(sites)
    e = list(range(n))

    # Find which D6 elements preserve the cluster (up to translation)
    stabilizer: Dict[str, List[int]] = {}
    for name, fn in d6.items():
        perm = _match_perm(sites, [fn(s) for s in sites])
        if perm is not None:
            stabilizer[name] = perm

    order = len(stabilizer)
    # Build orientations = distinct sets of translated clusters under D6
    orientations: List[List[Site]] = []
    seen_canonical: Set[Tuple[Site, ...]] = set()
    for name in ["r0", "r1", "r2", "r3", "r4", "r5", "sr0", "sr1", "sr2", "sr3", "sr4", "sr5"]:
        img = [d6[name](s) for s in sites]
        # Canonicalize by translating min site to (0, 0, tau)
        min_u1 = min(s[0] for s in img)
        min_u2 = min(s[1] for s in img)
        canon = tuple(sorted((s[0] - min_u1, s[1] - min_u2, s[2]) for s in img))
        if canon not in seen_canonical:
            seen_canonical.add(canon)
            orientations.append(img)

    if order == 12:
        r = stabilizer["r1"]
        s = stabilizer["sr0"]
        r2 = _compose_perm(r, r)
        r3 = _compose_perm(r2, r)
        r4 = _compose_perm(r3, r)
        r5 = _compose_perm(r4, r)
        perms = {
            "e": e, "r": r, "r2": r2, "r3": r3, "r4": r4, "r5": r5,
            "s": s,
            "sr": _compose_perm(s, r),
            "sr2": _compose_perm(s, r2),
            "sr3": _compose_perm(s, r3),
            "sr4": _compose_perm(s, r4),
            "sr5": _compose_perm(s, r5),
        }
        assert _compose_perm(s, _compose_perm(r, s)) == r5
        assert len(orientations) == 1
        return ("D6", perms, orientations)

    if order == 6 and "r2" in stabilizer:
        r = stabilizer["r2"]
        # Pick any reflection in stabilizer
        ref_key = next(k for k in stabilizer if k.startswith("sr"))
        s = stabilizer[ref_key]
        r2 = _compose_perm(r, r)
        perms = {
            "e": e, "r": r, "r2": r2,
            "s": s,
            "sr": _compose_perm(s, r),
            "sr2": _compose_perm(s, r2),
        }
        assert _compose_perm(s, _compose_perm(r, s)) == r2
        assert len(orientations) == 2
        return ("D3", perms, orientations)

    if order == 4 and "r3" in stabilizer:
        ab = stabilizer["r3"]
        refs = [k for k in stabilizer if k.startswith("sr")]
        assert len(refs) == 2
        a = stabilizer[refs[0]]
        b = stabilizer[refs[1]]
        assert _compose_perm(a, b) == ab
        assert _compose_perm(b, a) == ab
        perms = {"e": e, "a": a, "b": b, "ab": ab}
        assert len(orientations) == 3
        return ("D2", perms, orientations)

    return ("trivial", {"e": e}, orientations)


# ==============================================================================
# Operator Canonicalization (Translation Orbits)
# ==============================================================================

def _shift_sites(sites: Sequence[Site], du1: int, du2: int) -> Tuple[Site, ...]:
    return tuple((s[0] + du1, s[1] + du2, s[2]) for s in sites)


def canonical_bond_orbit(s1: Site, s2: Site) -> Tuple:
    """Canonical translation orbit of undirected bond {s1, s2}."""
    a, b = (s1, s2) if s1 <= s2 else (s2, s1)
    return ("bond", (0, 0, a[2]), (b[0] - a[0], b[1] - a[1], b[2]))


def canonical_dimer2_orbit(e1: Tuple[Site, Site], e2: Tuple[Site, Site]) -> Tuple:
    """Canonical translation orbit of 4-body dimer-dimer (S_i.S_j)(S_k.S_l)."""
    a1, b1 = (e1[0], e1[1]) if e1[0] <= e1[1] else (e1[1], e1[0])
    a2, b2 = (e2[0], e2[1]) if e2[0] <= e2[1] else (e2[1], e2[0])
    p1, p2 = ((a1, b1), (a2, b2)) if (a1, b1) <= (a2, b2) else ((a2, b2), (a1, b1))
    u1, u2 = p1[0][0], p1[0][1]
    return (
        "dimer2",
        ((0, 0, p1[0][2]), (p1[1][0] - u1, p1[1][1] - u2, p1[1][2])),
        ((p2[0][0] - u1, p2[0][1] - u2, p2[0][2]), (p2[1][0] - u1, p2[1][1] - u2, p2[1][2])),
    )


def canonical_ring_orbit(cycle: Sequence[Site]) -> Tuple:
    """Canonical translation orbit of Hermitian ring exchange P_{c0 c1 ... c_{k-1}} + P^{-1}.
    Invariant under cyclic shifts and reversal of the cycle!
    """
    k = len(cycle)
    cands = []
    for seq in (tuple(cycle), tuple(reversed(cycle))):
        for shift in range(k):
            rot = seq[shift:] + seq[:shift]
            u1, u2 = rot[0][0], rot[0][1]
            shifted = tuple((s[0] - u1, s[1] - u2, s[2]) for s in rot)
            cands.append(shifted)
    return (f"ring{k}", min(cands))


def canonical_dimer3_orbit(
    e1: Tuple[Site, Site], e2: Tuple[Site, Site], e3: Tuple[Site, Site]
) -> Tuple:
    """Canonical translation orbit of 6-body 3-dimer (S_a.S_b)(S_c.S_d)(S_e.S_f)."""
    pairs = []
    for x, y in (e1, e2, e3):
        pairs.append((x, y) if x <= y else (y, x))
    pairs.sort()
    u1, u2 = pairs[0][0][0], pairs[0][0][1]
    return (
        "dimer3",
        tuple(
            ((a[0] - u1, a[1] - u2, a[2]), (b[0] - u1, b[1] - u2, b[2]))
            for a, b in pairs
        ),
    )


def _canon_3cyc_tuple(t: Tuple) -> Tuple:
    """Smallest cyclic rotation of a 3-tuple (preserves orientation!)."""
    a, b, c = t
    return min((a, b, c), (b, c, a), (c, a, b))


def canonical_chiral2_orbit(
    t1: Tuple[Site, Site, Site], t2: Tuple[Site, Site, Site]
) -> Tuple:
    """Canonical translation orbit of Hermitian chiral-chiral operator
    1/2 * (chi_{t1} chi_{t2} + chi_{t2} chi_{t1}).
    Invariant under: cyclic shifts of t1 or t2, swapping t1 <-> t2,
    AND simultaneous orientation reversal of BOTH t1 and t2!
    """
    r1 = (t1[0], t1[2], t1[1])
    r2 = (t2[0], t2[2], t2[1])
    cands = []
    for a, b in ((t1, t2), (t2, t1), (r1, r2), (r2, r1)):
        ca = _canon_3cyc_tuple(a)
        cb = _canon_3cyc_tuple(b)
        u1, u2 = ca[0][0], ca[0][1]
        sa = tuple((s[0] - u1, s[1] - u2, s[2]) for s in ca)
        sb = tuple((s[0] - u1, s[1] - u2, s[2]) for s in cb)
        cands.append((sa, sb))
    return ("chiral2", min(cands))


# ==============================================================================
# Standard Cluster Constructors
# ==============================================================================

def make_square_cluster(Lx: int, Ly: int, J2: Fraction = Fraction(1, 2)) -> ClusterSpec:
    """Build Lx x Ly rectangular cluster on 2D Square J1-J2 lattice (J1=1, J2=1/2)."""
    sites = [(x, y, 0) for y in range(Ly) for x in range(Lx)]
    gname, gperms, orients = _build_square_d4_group(sites)
    bare: Dict[Tuple, Fraction] = {
        canonical_bond_orbit((0, 0, 0), (1, 0, 0)): Fraction(1),
        canonical_bond_orbit((0, 0, 0), (0, 1, 0)): Fraction(1),
        canonical_bond_orbit((0, 0, 0), (1, 1, 0)): J2,
        canonical_bond_orbit((0, 0, 0), (1, -1, 0)): J2,
    }
    return ClusterSpec(
        name=f"square_{Lx}x{Ly}",
        lattice="square",
        m_uc=1,
        sites=sites,
        group_name=gname,
        group_perms=gperms,
        orientations=orients,
        bare_couplings=bare,
    )


def make_square_diamond18(J2: Fraction = Fraction(1, 2)) -> ClusterSpec:
    """18-site tilted diamond cluster (fundamental domain of (3,3)/(-3,3) torus, D2, 2 orientations).
    Breaks past the 4x4 PBC ceiling (-0.528620 J1) into the -0.515..-0.510 J1 regime!
    """
    sites = sorted(
        ((u + v) // 2, (u - v) // 2, 0)
        for u in range(6) for v in range(6)
        if (u + v) % 2 == 0
    )
    assert len(sites) == 18
    gname, gperms, orients = _build_square_d4_group(sites)
    bare: Dict[Tuple, Fraction] = {
        canonical_bond_orbit((0, 0, 0), (1, 0, 0)): Fraction(1),
        canonical_bond_orbit((0, 0, 0), (0, 1, 0)): Fraction(1),
        canonical_bond_orbit((0, 0, 0), (1, 1, 0)): J2,
        canonical_bond_orbit((0, 0, 0), (1, -1, 0)): J2,
    }
    return ClusterSpec(
        name="square_18_diamond",
        lattice="square",
        m_uc=1,
        sites=sites,
        group_name=gname,
        group_perms=gperms,
        orientations=orients,
        bare_couplings=bare,
    )


def make_square_tilted20(J2: Fraction = Fraction(1, 2)) -> ClusterSpec:
    """20-site tilted square cluster (fundamental domain of (4,2)/(-2,4) torus, PBC ceiling = -0.500616 J1)."""
    # Exact 20 lattice sites inside the (4,2), (-2,4) tilted square centered cleanly:
    # Condition: 0 <= 4x + 2y < 20 and 0 <= -2x + 4y < 20  => 20 sites!
    sites = []
    for x in range(-4, 8):
        for y in range(-4, 8):
            u = 4 * x + 2 * y
            v = -2 * x + 4 * y
            if 0 <= u < 20 and 0 <= v < 20:
                sites.append((x, y, 0))
    sites.sort()
    assert len(sites) == 20, f"Expected 20 sites, got {len(sites)}"
    # Note: (4,2)/(-2,4) has C4 rotational symmetry (no reflection); build all D4 coset orientations!
    # Check if D4/D2 detected, else use 2 chiral orientations (original + reflected)!
    gname, gperms, orients = _build_square_d4_group(sites)
    # Check C4 (90-deg rotation) explicitly for chiral tilted squares:
    r1 = _match_perm(sites, [square_rotate90(s) for s in sites])
    if gname == "trivial" and r1 is not None:
        # 2 orientations (original and reflected across x-axis) restore full D4 symmetry!
        ref = [square_reflect_x(s) for s in sites]
        orients = [list(sites), ref]
    bare: Dict[Tuple, Fraction] = {
        canonical_bond_orbit((0, 0, 0), (1, 0, 0)): Fraction(1),
        canonical_bond_orbit((0, 0, 0), (0, 1, 0)): Fraction(1),
        canonical_bond_orbit((0, 0, 0), (1, 1, 0)): J2,
        canonical_bond_orbit((0, 0, 0), (1, -1, 0)): J2,
    }
    return ClusterSpec(
        name="square_20_tilted",
        lattice="square",
        m_uc=1,
        sites=sites,
        group_name=gname,
        group_perms=gperms,
        orientations=orients,
        bare_couplings=bare,
    )


def make_square_octagon21(J2: Fraction = Fraction(1, 2)) -> ClusterSpec:
    """21-site D4-symmetric Octagon (5x5 square minus the 4 corners, exact D4 symmetry, 1 orientation!)."""
    corners = {(0, 0), (0, 4), (4, 0), (4, 4)}
    sites = sorted((x, y, 0) for y in range(5) for x in range(5) if (x, y) not in corners)
    assert len(sites) == 21
    gname, gperms, orients = _build_square_d4_group(sites)
    assert gname == "D4" and len(orients) == 1
    bare: Dict[Tuple, Fraction] = {
        canonical_bond_orbit((0, 0, 0), (1, 0, 0)): Fraction(1),
        canonical_bond_orbit((0, 0, 0), (0, 1, 0)): Fraction(1),
        canonical_bond_orbit((0, 0, 0), (1, 1, 0)): J2,
        canonical_bond_orbit((0, 0, 0), (1, -1, 0)): J2,
    }
    return ClusterSpec(
        name="square_21_octagon",
        lattice="square",
        m_uc=1,
        sites=sites,
        group_name=gname,
        group_perms=gperms,
        orientations=orients,
        bare_couplings=bare,
    )


def make_kagome_tristar24() -> ClusterSpec:
    """24-site D3-symmetric Tri-Star cluster (exact union of 3 adjacent 12-site Stars of David
    around a central up-triangle; contains 3 complete hexagons, 3 stars, and 3 19-site double-stars!).
    """
    sA = set(_kagome_star_sites(0, 0))
    sB = set(_kagome_star_sites(1, 0))
    sC = set(_kagome_star_sites(1, -1))
    sites = sorted(sA | sB | sC)
    assert len(sites) == 24, f"Expected 24 sites, got {len(sites)}"
    gname, gperms, orients = _build_kagome_point_group(sites)
    assert gname == "D3" and len(orients) == 2
    return ClusterSpec(
        name="kagome_24_tristar",
        lattice="kagome",
        m_uc=3,
        sites=sites,
        group_name=gname,
        group_perms=gperms,
        orientations=orients,
        bare_couplings=_kagome_bare_couplings(),
    )


def make_kagome_star24_d6() -> ClusterSpec:
    """24-site D6-symmetric Extended Star (12-site Star of David + 12 outer bridge sites, exact D6, 1 orientation!)."""
    star12 = set(_kagome_star_sites(0, 0))
    # Add all NN neighbors of the 12-site Star (each of the 6 outer tips has 2 external NN neighbors -> 12 new sites!)
    extra: Set[Site] = set()
    for u1 in range(-3, 4):
        for u2 in range(-3, 4):
            for tau in range(3):
                cand = (u1, u2, tau)
                if cand in star12:
                    continue
                if any(kagome_dist2_4x(cand, s) == 4 for s in star12):
                    extra.add(cand)
    sites = sorted(star12 | extra)
    assert len(sites) == 24, f"Expected 24 sites, got {len(sites)}"
    gname, gperms, orients = _build_kagome_point_group(sites)
    assert gname == "D6" and len(orients) == 1
    return ClusterSpec(
        name="kagome_24_d6",
        lattice="kagome",
        m_uc=3,
        sites=sites,
        group_name=gname,
        group_perms=gperms,
        orientations=orients,
        bare_couplings=_kagome_bare_couplings(),
    )


def _kagome_bare_couplings() -> Dict[Tuple, Fraction]:
    """The 6 undirected NN bond translation orbits per Kagome unit cell (J = 1)."""
    bonds = [
        # Up-triangle in cell (0, 0)
        ((0, 0, 0), (0, 0, 1)),
        ((0, 0, 0), (0, 0, 2)),
        ((0, 0, 1), (0, 0, 2)),
        # Down-triangle: (0,0,1), (1,0,0), (1,-1,2)
        ((0, 0, 1), (1, 0, 0)),
        ((0, 0, 1), (1, -1, 2)),
        ((1, 0, 0), (1, -1, 2)),
    ]
    out: Dict[Tuple, Fraction] = {}
    for a, b in bonds:
        assert kagome_dist2_4x(a, b) == 4
        out[canonical_bond_orbit(a, b)] = Fraction(1)
    assert len(out) == 6
    return out


def _kagome_star_sites(u1: int = 0, u2: int = 0) -> List[Site]:
    """The 12 sites of the Star of David centered on hexagon (u1, u2)."""
    base = [
        # Inner hexagon (6 sites, CCW)
        (0, 0, 1), (1, 0, 0), (1, 0, 2), (0, 1, 1), (0, 1, 0), (0, 0, 2),
        # Outer tips (6 sites, CCW)
        (1, -1, 2), (1, 0, 1), (1, 1, 0), (0, 1, 2), (-1, 1, 1), (0, 0, 0),
    ]
    return [(s[0] + u1, s[1] + u2, s[2]) for s in base]


def make_kagome_triangle() -> ClusterSpec:
    sites = [(0, 0, 0), (0, 0, 1), (0, 0, 2)]
    gname, gperms, orients = _build_kagome_point_group(sites)
    return ClusterSpec(
        name="kagome_3_tri",
        lattice="kagome",
        m_uc=3,
        sites=sites,
        group_name=gname,
        group_perms=gperms,
        orientations=orients,
        bare_couplings=_kagome_bare_couplings(),
    )


def make_kagome_star12() -> ClusterSpec:
    sites = _kagome_star_sites(0, 0)
    gname, gperms, orients = _build_kagome_point_group(sites)
    assert gname == "D6" and len(sites) == 12
    return ClusterSpec(
        name="kagome_12_star",
        lattice="kagome",
        m_uc=3,
        sites=sites,
        group_name=gname,
        group_perms=gperms,
        orientations=orients,
        bare_couplings=_kagome_bare_couplings(),
    )


def make_kagome_doublestar19() -> ClusterSpec:
    """19-site Double-Star (union of two adjacent 12-site Stars sharing a 5-site bowtie, D2)."""
    s1 = _kagome_star_sites(0, 0)
    s2 = _kagome_star_sites(1, 0)
    sites = sorted(set(s1) | set(s2))
    assert len(sites) == 19
    gname, gperms, orients = _build_kagome_point_group(sites)
    assert gname == "D2" and len(orients) == 3
    return ClusterSpec(
        name="kagome_19_doublestar",
        lattice="kagome",
        m_uc=3,
        sites=sites,
        group_name=gname,
        group_perms=gperms,
        orientations=orients,
        bare_couplings=_kagome_bare_couplings(),
    )


def make_kagome_trihex21() -> ClusterSpec:
    """21-site D3-symmetric Three-Hexagon cluster (3 hexagons surrounding a central up-triangle + 6 outer tips).
    Equivalent to Marchesi's 21-site D3 cluster (3 stars minus the 3 outermost tips? Wait: let's check!).
    Actually: union of 3 stars around up-triangle (1,0) has 24 sites; dropping the 3 single-bond outer tips
    leaves 21 sites with exact D3 symmetry and EVERY site having degree >= 2!
    """
    sA = set(_kagome_star_sites(0, 0))
    sB = set(_kagome_star_sites(1, 0))
    sC = set(_kagome_star_sites(1, -1))
    tri24 = sorted(sA | sB | sC)
    # Wait: let's check degree of each site in tri24 and identify the 3 outermost tips!
    # The 3 hexagons around up-triangle (1,0) = {(1,0,0), (1,0,1), (1,0,2)}:
    # Their centers are at (0,0), (1,0), (1,-1). Wait: check if (1,-1) touches (1,0,0) and (1,0,1)!
    # Hex(1,-1) inner sites = [(1,-1,1), (2,-1,0), (2,-1,2), (1,0,1), (1,0,0), (1,-1,2)]. YES!
    # Let's compute center of up-triangle (1,0) in exact 2x coords:
    # (1,0,0)->(4,0), (1,0,1)->(6,0), (1,0,2)->(5,1) => 3*center = (15, 1)
    # Compute distance^2 from center for all 24 sites; drop the 3 farthest sites!
    def dist2_from_tri_center(site: Site) -> int:
        X, Y = kagome_pos_exact_2x(site)
        dx = 3 * X - 15
        dy = 3 * Y - 1
        return dx * dx + 3 * dy * dy

    by_dist = sorted(tri24, key=dist2_from_tri_center)
    # Verify the last 3 have strictly larger distance than the 21st
    d21 = dist2_from_tri_center(by_dist[20])
    d22 = dist2_from_tri_center(by_dist[21])
    assert d22 > d21, f"Expected clean 3-site shell cutoff, got {d21} vs {d22}"
    sites = sorted(by_dist[:21])
    assert len(sites) == 21
    gname, gperms, orients = _build_kagome_point_group(sites)
    assert gname == "D3" and len(orients) == 2
    return ClusterSpec(
        name="kagome_21_trihex",
        lattice="kagome",
        m_uc=3,
        sites=sites,
        group_name=gname,
        group_perms=gperms,
        orientations=orients,
        bare_couplings=_kagome_bare_couplings(),
    )


def _tri_site_centered_shell(max_dist2_4x: int) -> List[Site]:
    sites: List[Site] = []
    for u1 in range(-5, 6):
        for u2 in range(-5, 6):
            s = (u1, u2, 0)
            if tri_dist2_4x(s, (0, 0, 0)) <= max_dist2_4x:
                sites.append(s)
    return sorted(sites)


def _tri_triangle_centered_shell(target_n: int) -> List[Site]:
    """Closed D3-symmetric shell of `target_n` sites around up-triangle {(0,0),(1,0),(0,1)}.
    3 * centroid in exact 2x coords is (3, 1); 36*||r - c||^2 = (3X - 3)^2 + 3*(3Y - 1)^2.
    """
    cands: List[Tuple[int, Site]] = []
    for u1 in range(-5, 6):
        for u2 in range(-5, 6):
            s = (u1, u2, 0)
            X, Y = tri_pos_exact_2x(s)
            dx = 3 * X - 3
            dy = 3 * Y - 1
            d2 = dx * dx + 3 * dy * dy
            cands.append((d2, s))
    cands.sort(key=lambda x: (x[0], x[1]))
    assert cands[target_n][0] > cands[target_n - 1][0], (
        f"Non-closed shell at n={target_n}: {cands[target_n-1][0]} vs {cands[target_n][0]}"
    )
    return sorted(s for _, s in cands[:target_n])


def make_tri_hex7(J2: Fraction = Fraction(0)) -> ClusterSpec:
    """7-site D6-symmetric elementary hexagon (1 + 6, 1 orientation, 12 NN / 6 NNN)."""
    sites = _tri_site_centered_shell(4)
    assert len(sites) == 7
    gname, gperms, orients = _build_tri_point_group(sites)
    assert gname == "D6" and len(orients) == 1
    return ClusterSpec(
        name="tri_7_hex", lattice="triangular", m_uc=1, sites=sites,
        group_name=gname, group_perms=gperms, orientations=orients,
        bare_couplings=_tri_bare_couplings(J2),
    )


def make_tri_tri12(J2: Fraction = Fraction(0)) -> ClusterSpec:
    """12-site D3-symmetric closed shell around triangle center (2 orientations, 24 NN / 15 NNN)."""
    sites = _tri_triangle_centered_shell(12)
    gname, gperms, orients = _build_tri_point_group(sites)
    assert gname == "D3" and len(orients) == 2
    return ClusterSpec(
        name="tri_12_tri", lattice="triangular", m_uc=1, sites=sites,
        group_name=gname, group_perms=gperms, orientations=orients,
        bare_couplings=_tri_bare_couplings(J2),
    )


def make_tri_star13(J2: Fraction = Fraction(0)) -> ClusterSpec:
    """13-site D6-symmetric Star of David (1 + 6 + 6, 1 orientation, 24 NN / 18 NNN)."""
    sites = _tri_site_centered_shell(12)
    assert len(sites) == 13
    gname, gperms, orients = _build_tri_point_group(sites)
    assert gname == "D6" and len(orients) == 1
    return ClusterSpec(
        name="tri_13_star", lattice="triangular", m_uc=1, sites=sites,
        group_name=gname, group_perms=gperms, orientations=orients,
        bare_couplings=_tri_bare_couplings(J2),
    )


def make_tri_tri18(J2: Fraction = Fraction(0)) -> ClusterSpec:
    """18-site D3-symmetric closed shell around triangle center (2 orientations, 39 NN / 27 NNN)."""
    sites = _tri_triangle_centered_shell(18)
    gname, gperms, orients = _build_tri_point_group(sites)
    assert gname == "D3" and len(orients) == 2
    return ClusterSpec(
        name="tri_18_tri", lattice="triangular", m_uc=1, sites=sites,
        group_name=gname, group_perms=gperms, orientations=orients,
        bare_couplings=_tri_bare_couplings(J2),
    )


def make_tri_hex19(J2: Fraction = Fraction(0)) -> ClusterSpec:
    """19-site D6-symmetric 3-shell regular hexagon (1 + 6 + 6 + 6, 1 orientation, 42 NN / 30 NNN)."""
    sites = _tri_site_centered_shell(16)
    assert len(sites) == 19
    gname, gperms, orients = _build_tri_point_group(sites)
    assert gname == "D6" and len(orients) == 1
    return ClusterSpec(
        name="tri_19_hex", lattice="triangular", m_uc=1, sites=sites,
        group_name=gname, group_perms=gperms, orientations=orients,
        bare_couplings=_tri_bare_couplings(J2),
    )


def make_tri_tri21(J2: Fraction = Fraction(0)) -> ClusterSpec:
    """21-site D3-symmetric closed shell around triangle center (2 orientations, 45 NN / 36 NNN)."""
    sites = _tri_triangle_centered_shell(21)
    gname, gperms, orients = _build_tri_point_group(sites)
    assert gname == "D3" and len(orients) == 2
    return ClusterSpec(
        name="tri_21_tri", lattice="triangular", m_uc=1, sites=sites,
        group_name=gname, group_perms=gperms, orientations=orients,
        bare_couplings=_tri_bare_couplings(J2),
    )


# ==============================================================================
# Local Operator Dictionary & Exact Rational Zero-Sum Nullspace (C x = b)
# ==============================================================================

@dataclass
class LocalOpTerm:
    """An SU(2)-invariant local operator on cluster indices 0..n-1."""
    kind: str       # "bond", "dimer2", "ring4", "dimer3", "ring6"
    indices: Tuple  # (i, j) or ((i,j),(k,l)) or (i,j,k,l) etc.


@dataclass
class ZeroSumSystem:
    """Exact rational zero-sum parameterization for a cluster (or single cluster family).

    Every parameter vector x = x0 + N @ z (for ANY rational z in Q^q) satisfies:
      C @ x == b   EXACTLY in Q!
    where rows of C are all distinct translation orbits of operators appearing in the dictionary,
    b[row] = J_b for bare Hamiltonian bond orbits and 0 for all counterterm orbits!
    """
    cluster: ClusterSpec
    param_orbits: List[List[LocalOpTerm]]   # G_cluster-orbits of local operators (length n_params)
    param_labels: List[str]
    trans_orbits: List[Tuple]               # row labels of C (length n_rows)
    C: List[List[Fraction]]                 # n_rows x n_params exact rational matrix
    b: List[Fraction]                       # n_rows exact rational RHS
    x0: List[Fraction]                      # exact rational particular solution (C x0 == b)
    N: List[List[Fraction]]                 # n_params x q exact rational nullspace basis (C N == 0)

    @property
    def n_params(self) -> int:
        return len(self.param_orbits)

    @property
    def n_free(self) -> int:
        return len(self.N[0]) if self.N else 0

    def verify_exact(self) -> None:
        """Verify C x0 == b and C N == 0 with 100% exact Fraction arithmetic."""
        n_rows = len(self.C)
        n_params = self.n_params
        q = self.n_free
        for r in range(n_rows):
            val = sum(self.C[r][c] * self.x0[c] for c in range(n_params))
            assert val == self.b[r], f"C x0 != b at row {r} ({self.trans_orbits[r]}): {val} != {self.b[r]}"
            for k in range(q):
                nv = sum(self.C[r][c] * self.N[c][k] for c in range(n_params))
                assert nv == 0, f"C N != 0 at row {r}, col {k}: {nv}"


def _canonical_term_in_cluster(term: LocalOpTerm) -> Tuple:
    """Canonicalize a LocalOpTerm by index symmetries inside the cluster."""
    kind, idx = term.kind, term.indices
    if kind == "bond":
        i, j = idx
        return ("bond", (i, j) if i < j else (j, i))
    if kind == "dimer2":
        (i, j), (k, l) = idx
        p1 = (i, j) if i < j else (j, i)
        p2 = (k, l) if k < l else (l, k)
        return ("dimer2", (p1, p2) if p1 < p2 else (p2, p1))
    if kind == "ring4" or kind == "ring6":
        k = len(idx)
        cands = []
        for seq in (tuple(idx), tuple(reversed(idx))):
            for s in range(k):
                cands.append(seq[s:] + seq[:s])
        return (kind, min(cands))
    if kind == "dimer3":
        pairs = sorted((a, b) if a < b else (b, a) for a, b in idx)
        return ("dimer3", tuple(pairs))
    if kind == "chiral2":
        t1, t2 = idx
        r1 = (t1[0], t1[2], t1[1])
        r2 = (t2[0], t2[2], t2[1])
        c1 = tuple(sorted((_canon_3cyc_tuple(t1), _canon_3cyc_tuple(t2))))
        c2 = tuple(sorted((_canon_3cyc_tuple(r1), _canon_3cyc_tuple(r2))))
        return ("chiral2", min(c1, c2))
    raise ValueError(f"Unknown kind: {kind}")


def _apply_perm_to_term(term: LocalOpTerm, perm: List[int]) -> LocalOpTerm:
    kind, idx = term.kind, term.indices
    if kind == "bond":
        c = _canonical_term_in_cluster(LocalOpTerm("bond", (perm[idx[0]], perm[idx[1]])))
        return LocalOpTerm(c[0], c[1])
    if kind == "dimer2":
        (i, j), (k, l) = idx
        c = _canonical_term_in_cluster(
            LocalOpTerm("dimer2", ((perm[i], perm[j]), (perm[k], perm[l])))
        )
        return LocalOpTerm(c[0], c[1])
    if kind in ("ring4", "ring6"):
        c = _canonical_term_in_cluster(LocalOpTerm(kind, tuple(perm[x] for x in idx)))
        return LocalOpTerm(c[0], c[1])
    if kind == "dimer3":
        c = _canonical_term_in_cluster(
            LocalOpTerm("dimer3", tuple((perm[a], perm[b]) for a, b in idx))
        )
        return LocalOpTerm(c[0], c[1])
    if kind == "chiral2":
        t1, t2 = idx
        c = _canonical_term_in_cluster(
            LocalOpTerm("chiral2", (tuple(perm[x] for x in t1), tuple(perm[x] for x in t2)))
        )
        return LocalOpTerm(c[0], c[1])
    raise ValueError(f"Unknown kind: {kind}")


def _term_trans_orbit(term: LocalOpTerm, site_coords: List[Site]) -> Tuple:
    kind, idx = term.kind, term.indices
    if kind == "bond":
        return canonical_bond_orbit(site_coords[idx[0]], site_coords[idx[1]])
    if kind == "dimer2":
        (i, j), (k, l) = idx
        return canonical_dimer2_orbit(
            (site_coords[i], site_coords[j]),
            (site_coords[k], site_coords[l]),
        )
    if kind in ("ring4", "ring6"):
        return canonical_ring_orbit([site_coords[x] for x in idx])
    if kind == "dimer3":
        return canonical_dimer3_orbit(
            (site_coords[idx[0][0]], site_coords[idx[0][1]]),
            (site_coords[idx[1][0]], site_coords[idx[1][1]]),
            (site_coords[idx[2][0]], site_coords[idx[2][1]]),
        )
    if kind == "chiral2":
        t1, t2 = idx
        return canonical_chiral2_orbit(
            (site_coords[t1[0]], site_coords[t1[1]], site_coords[t1[2]]),
            (site_coords[t2[0]], site_coords[t2[1]], site_coords[t2[2]]),
        )
    raise ValueError(f"Unknown kind: {kind}")


def _rref_and_nullspace_exact(
    C: List[List[Fraction]], b: List[Fraction]
) -> Tuple[List[Fraction], List[List[Fraction]]]:
    """Exact Gauss-Jordan elimination over fractions.Fraction for C x = b.
    Returns (x0, N) where C x0 = b and columns of N form an exact basis of ker(C).
    """
    m = len(C)
    n = len(C[0]) if m > 0 else 0
    # Augmented matrix [C | b]
    A = [list(C[r]) + [b[r]] for r in range(m)]
    pivot_cols: List[int] = []
    row = 0
    for col in range(n):
        if row >= m:
            break
        piv = None
        for r in range(row, m):
            if A[r][col] != 0:
                piv = r
                break
        if piv is None:
            continue
        A[row], A[piv] = A[piv], A[row]
        inv = Fraction(1, 1) / A[row][col]
        A[row] = [v * inv for v in A[row]]
        for r in range(m):
            if r != row and A[r][col] != 0:
                factor = A[r][col]
                A[r] = [A[r][j] - factor * A[row][j] for j in range(n + 1)]
        pivot_cols.append(col)
        row += 1

    # Check consistency
    for r in range(row, m):
        if A[r][n] != 0:
            raise ValueError(f"Inconsistent zero-sum system at row {r}: rhs={A[r][n]}")

    piv_set = set(pivot_cols)
    free_cols = [c for c in range(n) if c not in piv_set]

    # Particular solution x0 (free variables = 0)
    x0 = [Fraction(0)] * n
    for r, pc in enumerate(pivot_cols):
        x0[pc] = A[r][n]

    # Nullspace basis N (n x len(free_cols))
    q = len(free_cols)
    N = [[Fraction(0)] * q for _ in range(n)]
    for k, fc in enumerate(free_cols):
        N[fc][k] = Fraction(1)
        for r, pc in enumerate(pivot_cols):
            N[pc][k] = -A[r][fc]

    return x0, N


def generate_cluster_operators(
    cluster: ClusterSpec,
    include_all_2body: bool = True,
    max_2body_dist2: int | None = None,
    include_dimer2_nn: bool = False,
    include_dimer2_nn_nnn: bool = False,
    max_dimer2_sep2: int | None = None,
    include_ring4: bool = False,
    include_ring6: bool = False,
    include_dimer3_hex: bool = False,
    include_chiral2: bool = False,
    bare_only: bool = False,
) -> List[LocalOpTerm]:
    """Generate a rich dictionary of SU(2)-invariant local operators inside `cluster`."""
    sites = cluster.sites
    n = cluster.n
    terms_set: Set[Tuple] = set()

    def dist2(i: int, j: int) -> int:
        if cluster.lattice == "square":
            return square_dist2(sites[i], sites[j])
        if cluster.lattice == "triangular":
            return tri_dist2_4x(sites[i], sites[j])
        return kagome_dist2_4x(sites[i], sites[j])

    def pos_2x(s: Site) -> Tuple[int, int]:
        if cluster.lattice == "triangular":
            return tri_pos_exact_2x(s)
        return kagome_pos_exact_2x(s)

    nn_d2 = 1 if cluster.lattice == "square" else 4
    nnn_d2 = 2 if cluster.lattice == "square" else 12

    # 1. 2-body pairs
    nn_edges: List[Tuple[int, int]] = []
    short_edges: List[Tuple[int, int]] = []
    for i in range(n):
        for j in range(i + 1, n):
            d2 = dist2(i, j)
            if d2 == nn_d2:
                nn_edges.append((i, j))
            if d2 in (nn_d2, nnn_d2):
                short_edges.append((i, j))
            orb = canonical_bond_orbit(sites[i], sites[j])
            if bare_only:
                if orb in cluster.bare_couplings:
                    terms_set.add(("bond", (i, j)))
            elif include_all_2body:
                if max_2body_dist2 is None or d2 <= max_2body_dist2:
                    terms_set.add(("bond", (i, j)))
            elif orb in cluster.bare_couplings:
                terms_set.add(("bond", (i, j)))

    if bare_only:
        return [LocalOpTerm(k, idx) for k, idx in sorted(terms_set)]

    # 2. 4-body dimer-dimer (S_i.S_j)(S_k.S_l) on disjoint edges
    if include_dimer2_nn or include_dimer2_nn_nnn:
        edge_pool = short_edges if include_dimer2_nn_nnn else nn_edges
        for a in range(len(edge_pool)):
            i, j = edge_pool[a]
            for b in range(a + 1, len(edge_pool)):
                k, l = edge_pool[b]
                if i == k or i == l or j == k or j == l:
                    continue
                if max_dimer2_sep2 is not None:
                    # Check minimum distance between the two bonds
                    md = min(dist2(i, k), dist2(i, l), dist2(j, k), dist2(j, l))
                    if md > max_dimer2_sep2:
                        continue
                t = _canonical_term_in_cluster(LocalOpTerm("dimer2", ((i, j), (k, l))))
                terms_set.add(t)

    # 3. 4-body ring exchange P_{ijkl} + P_{ijkl}^{-1}
    if include_ring4:
        adj: Dict[int, Set[int]] = {i: set() for i in range(n)}
        for i, j in nn_edges:
            adj[i].add(j)
            adj[j].add(i)
        # Find all 4-cycles in the NN graph (plaquettes on square, bowties? No: on Kagome,
        # bowties are 2 triangles sharing a vertex, NOT 4-cycles! On Kagome, 4-site rhombi
        # have NN edges along a 4-path or 4-cycles in NN+NNN graph. Let's include NN 4-cycles
        # on Square AND 4-site diamond/plaquette cycles!)
        if cluster.lattice == "square":
            # All 1x1 plaquettes (4-cycles in NN graph)
            for i in range(n):
                for j in adj[i]:
                    for k in adj[j]:
                        if k == i:
                            continue
                        for l in adj[k]:
                            if l in (i, j):
                                continue
                            if i in adj[l]:
                                t = _canonical_term_in_cluster(LocalOpTerm("ring4", (i, j, k, l)))
                                terms_set.add(t)
        elif cluster.lattice == "triangular":
            # Elementary 4-site diamond/rhombus plaquettes (two edge-sharing NN triangles):
            # 4-cycle (a, b, c, d) in NN graph with one diagonal NN (dist2=4) and other diagonal NNN (dist2=12)!
            for a in range(n):
                for b in adj[a]:
                    for c in adj[b]:
                        if c == a:
                            continue
                        for d in adj[c]:
                            if d in (a, b) or a not in adj[d]:
                                continue
                            da = dist2(a, c)
                            db = dist2(b, d)
                            if (da == 4 and db == 12) or (da == 12 and db == 4):
                                t = _canonical_term_in_cluster(LocalOpTerm("ring4", (a, b, c, d)))
                                terms_set.add(t)
        else:
            # On Kagome: 4-site paths along NN bonds around a shared triangle/hexagon corner
            # Check all 4-paths a-b-c-d in NN graph where dist2(a,d) <= 12 (NNN)
            for a in range(n):
                for b in adj[a]:
                    for c in adj[b]:
                        if c == a:
                            continue
                        for d in adj[c]:
                            if d in (a, b):
                                continue
                            if dist2(a, d) <= 12:
                                t = _canonical_term_in_cluster(LocalOpTerm("ring4", (a, b, c, d)))
                                terms_set.add(t)

    # 4. 6-body hexagon ring exchange & 3-dimer (for Kagome & Triangular hexagons)
    if include_ring6 or include_dimer3_hex:
        adj = {i: set() for i in range(n)}
        for i, j in nn_edges:
            adj[i].add(j)
            adj[j].add(i)
        hexagons: Set[Tuple[int, ...]] = set()
        if cluster.lattice == "triangular":
            # Elementary 6-site hexagons = 6 NN neighbors in cyclic order around any center site c!
            site_to_idx = {s: idx for idx, s in enumerate(sites)}
            ccw_deltas = [(1, 0), (0, 1), (-1, 1), (-1, 0), (0, -1), (1, -1)]
            for c_idx, cs in enumerate(sites):
                ring = [site_to_idx.get((cs[0] + d1, cs[1] + d2, 0)) for d1, d2 in ccw_deltas]
                if all(r is not None for r in ring):
                    c = _canonical_term_in_cluster(LocalOpTerm("ring6", tuple(ring)))
                    hexagons.add(c[1])
        else:
            # Kagome hexagons: opposite vertices have dist2_4x == 16
            for v0 in range(n):
                for v1 in adj[v0]:
                    for v2 in adj[v1]:
                        if v2 == v0 or v2 in adj[v0]:
                            continue
                        for v3 in adj[v2]:
                            if v3 in (v0, v1) or v3 in adj[v1]:
                                continue
                            if cluster.lattice == "kagome" and dist2(v0, v3) != 16:
                                continue
                            for v4 in adj[v3]:
                                if v4 in (v0, v1, v2) or v4 in adj[v2]:
                                    continue
                                for v5 in adj[v4]:
                                    if v5 in (v0, v1, v2, v3) or v5 in adj[v3]:
                                        continue
                                    if v0 in adj[v5] and v1 not in adj[v5] and v4 not in adj[v0]:
                                        c = _canonical_term_in_cluster(
                                            LocalOpTerm("ring6", (v0, v1, v2, v3, v4, v5))
                                        )
                                        hexagons.add(c[1])
        for hx in sorted(hexagons):
            if include_ring6:
                terms_set.add(("ring6", hx))
            if include_dimer3_hex:
                t1 = _canonical_term_in_cluster(
                    LocalOpTerm("dimer3", ((hx[0], hx[1]), (hx[2], hx[3]), (hx[4], hx[5])))
                )
                t2 = _canonical_term_in_cluster(
                    LocalOpTerm("dimer3", ((hx[1], hx[2]), (hx[3], hx[4]), (hx[5], hx[0])))
                )
                terms_set.add(t1)
                terms_set.add(t2)

    # 5. Adjacent-triangle scalar chirality-chirality correlator chi_{t1} chi_{t2} (oriented CCW!)
    if include_chiral2 and cluster.lattice in ("kagome", "triangular"):
        adj = {i: set() for i in range(n)}
        for i, j in nn_edges:
            adj[i].add(j)
            adj[j].add(i)
        # Enumerate all elementary NN triangles oriented strictly CCW in 2D exact coords!
        ccw_tris: List[Tuple[int, int, int]] = []
        for i in range(n):
            for j in adj[i]:
                if j <= i:
                    continue
                for k in adj[i] & adj[j]:
                    if k <= j:
                        continue
                    xi, yi = pos_2x(sites[i])
                    xj, yj = pos_2x(sites[j])
                    xk, yk = pos_2x(sites[k])
                    # Signed area proportional to (xj - xi)*(yk - yi) - (yj - yi)*(xk - xi)
                    cross = (xj - xi) * (yk - yi) - (yj - yi) * (xk - xi)
                    assert cross != 0
                    tri = (i, j, k) if cross > 0 else (i, k, j)
                    ccw_tris.append(tri)
        for a_i in range(len(ccw_tris)):
            t1 = ccw_tris[a_i]
            s1 = set(t1)
            for b_i in range(a_i + 1, len(ccw_tris)):
                t2 = ccw_tris[b_i]
                s2 = set(t2)
                shared = len(s1 & s2)
                # Adjacent triangles: share 1 vertex on Kagome, or share 1 edge (2 vertices) on Triangular!
                if (cluster.lattice == "kagome" and shared == 1) or (
                    cluster.lattice == "triangular" and shared == 2
                ):
                    c = _canonical_term_in_cluster(LocalOpTerm("chiral2", (t1, t2)))
                    terms_set.add(c)

    return [LocalOpTerm(k, idx) for k, idx in sorted(terms_set)]


def build_zero_sum_system(
    cluster: ClusterSpec,
    terms: Sequence[LocalOpTerm],
) -> ZeroSumSystem:
    """Group `terms` into G_cluster-orbits (parameters) and build the exact rational
    zero-sum linear system C x = b and its exact nullspace x = x0 + N z.

    Automatically drops any parameter orbit whose translation orbits appear ONLY in that
    parameter orbit with b=0 (which would be forced to x_k = 0 anyway, keeping N clean).
    """
    perms = list(cluster.group_perms.values())
    # 1. Partition terms into G_cluster orbits
    visited: Set[Tuple] = set()
    param_orbits: List[List[LocalOpTerm]] = []
    param_labels: List[str] = []

    for term in terms:
        ct = _canonical_term_in_cluster(term)
        if ct in visited:
            continue
        orbit_set: Set[Tuple] = set()
        for p in perms:
            pt = _apply_perm_to_term(LocalOpTerm(ct[0], ct[1]), p)
            orbit_set.add(_canonical_term_in_cluster(pt))
        visited |= orbit_set
        orbit_list = [LocalOpTerm(k, idx) for k, idx in sorted(orbit_set)]
        param_orbits.append(orbit_list)
        param_labels.append(f"{ct[0]}_{len(param_orbits)-1}(sz={len(orbit_list)})")

    # 2. Build exact rational constraint matrix C over all orientations (weight 1/R each)
    R = len(cluster.orientations)
    w_r = Fraction(1, R)

    # Collect all distinct translation orbits (including all bare bond orbits!)
    orbit_to_row: Dict[Tuple, int] = {}
    trans_orbits: List[Tuple] = []

    def get_row(torb: Tuple) -> int:
        idx = orbit_to_row.get(torb)
        if idx is None:
            idx = len(trans_orbits)
            orbit_to_row[torb] = idx
            trans_orbits.append(torb)
        return idx

    for borb in cluster.bare_couplings:
        get_row(borb)

    # Accumulate entries
    entries: Dict[Tuple[int, int], Fraction] = {}
    for col, orbit_list in enumerate(param_orbits):
        for orient_sites in cluster.orientations:
            for term in orbit_list:
                torb = _term_trans_orbit(term, orient_sites)
                r = get_row(torb)
                entries[(r, col)] = entries.get((r, col), Fraction(0)) + w_r

    n_rows = len(trans_orbits)
    n_params = len(param_orbits)
    C = [[Fraction(0)] * n_params for _ in range(n_rows)]
    for (r, c), val in entries.items():
        C[r][c] = val
    b = [cluster.bare_couplings.get(torb, Fraction(0)) for torb in trans_orbits]

    x0, N = _rref_and_nullspace_exact(C, b)

    # Prune dead parameters that are identically 0 in x0 and all columns of N!
    active_cols = [
        c for c in range(n_params)
        if x0[c] != 0 or any(N[c][k] != 0 for k in range(len(N[0]) if N else 0))
    ]
    if len(active_cols) < n_params:
        param_orbits = [param_orbits[c] for c in active_cols]
        param_labels = [param_labels[c] for c in active_cols]
        C = [[C[r][c] for c in active_cols] for r in range(n_rows)]
        x0 = [x0[c] for c in active_cols]
        N = [N[c] for c in active_cols]
        # Also prune all-zero rows of C (where b[r] == 0)
        active_rows = [r for r in range(n_rows) if b[r] != 0 or any(C[r][c] != 0 for c in range(len(active_cols)))]
        trans_orbits = [trans_orbits[r] for r in active_rows]
        C = [C[r] for r in active_rows]
        b = [b[r] for r in active_rows]

    sys_obj = ZeroSumSystem(
        cluster=cluster,
        param_orbits=param_orbits,
        param_labels=param_labels,
        trans_orbits=trans_orbits,
        C=C,
        b=b,
        x0=x0,
        N=N,
    )
    sys_obj.verify_exact()
    return sys_obj


@dataclass
class MultiClusterZeroSumSystem:
    """Exact rational zero-sum parameterization for K coupled clusters with positive rational weights w_alpha.

    For any z in Q^q, x = x0 + N @ z splits into per-cluster parameter slices x^(alpha) such that:
      sum_{alpha} w_alpha * (1/R_alpha) * sum_{r, u} T_u( H_{g_r(A_alpha)}(x^(alpha)) ) == H_bare(Lambda)
    holds IDENTICALLY in Q (exact bare bond recovery + exact zero-sum counterterm telescoping)!
    Thermodynamic lower bound:
      e_LB = (1 / m_uc) * sum_{alpha} w_alpha * lambda_min(H_{A_alpha}(x^(alpha))).
    """
    clusters: List[ClusterSpec]
    weights: List[Fraction]                 # w_alpha > 0 per cluster (typically 1)
    cluster_param_slices: List[Tuple[int, int]]  # (start, end) slice in x for each cluster
    cluster_param_orbits: List[List[List[LocalOpTerm]]]
    trans_orbits: List[Tuple]
    C: List[List[Fraction]]
    b: List[Fraction]
    x0: List[Fraction]
    N: List[List[Fraction]]

    @property
    def m_uc(self) -> int:
        return self.clusters[0].m_uc

    @property
    def n_params(self) -> int:
        return len(self.x0)

    @property
    def n_free(self) -> int:
        return len(self.N[0]) if self.N else 0

    def verify_exact(self) -> None:
        n_rows = len(self.C)
        n_params = self.n_params
        q = self.n_free
        for r in range(n_rows):
            val = sum(self.C[r][c] * self.x0[c] for c in range(n_params))
            assert val == self.b[r], f"MultiCluster C x0 != b at row {r}: {val} != {self.b[r]}"
            for k in range(q):
                nv = sum(self.C[r][c] * self.N[c][k] for c in range(n_params))
                assert nv == 0, f"MultiCluster C N != 0 at row {r}, col {k}: {nv}"


def build_multi_cluster_zero_sum_system(
    clusters: Sequence[ClusterSpec],
    terms_per_cluster: Sequence[Sequence[LocalOpTerm]],
    weights: Sequence[Fraction] | None = None,
) -> MultiClusterZeroSumSystem:
    """Build exact rational zero-sum system coupling multiple clusters (e.g. Kagome 12+19+21)."""
    K = len(clusters)
    if weights is None:
        w_list = [Fraction(1)] * K
    else:
        w_list = [Fraction(w) for w in weights]

    # Partition each cluster's terms into G_cluster orbits
    all_orbits_per_cluster: List[List[List[LocalOpTerm]]] = []
    for cl, terms in zip(clusters, terms_per_cluster):
        perms = list(cl.group_perms.values())
        visited: Set[Tuple] = set()
        orbits: List[List[LocalOpTerm]] = []
        for term in terms:
            ct = _canonical_term_in_cluster(term)
            if ct in visited:
                continue
            orbit_set: Set[Tuple] = set()
            for p in perms:
                pt = _apply_perm_to_term(LocalOpTerm(ct[0], ct[1]), p)
                orbit_set.add(_canonical_term_in_cluster(pt))
            visited |= orbit_set
            orbits.append([LocalOpTerm(k, idx) for k, idx in sorted(orbit_set)])
        all_orbits_per_cluster.append(orbits)

    # Build global constraint matrix C
    orbit_to_row: Dict[Tuple, int] = {}
    trans_orbits: List[Tuple] = []

    def get_row(torb: Tuple) -> int:
        idx = orbit_to_row.get(torb)
        if idx is None:
            idx = len(trans_orbits)
            orbit_to_row[torb] = idx
            trans_orbits.append(torb)
        return idx

    bare = clusters[0].bare_couplings
    for borb in bare:
        get_row(borb)

    entries: Dict[Tuple[int, int], Fraction] = {}
    col_offset = 0
    raw_slices: List[Tuple[int, int]] = []
    for alpha, (cl, orbits, w_a) in enumerate(zip(clusters, all_orbits_per_cluster, w_list)):
        R = len(cl.orientations)
        w_eff = w_a * Fraction(1, R)
        start = col_offset
        for local_c, orbit_list in enumerate(orbits):
            col = col_offset + local_c
            for orient_sites in cl.orientations:
                for term in orbit_list:
                    torb = _term_trans_orbit(term, orient_sites)
                    r = get_row(torb)
                    entries[(r, col)] = entries.get((r, col), Fraction(0)) + w_eff
        col_offset += len(orbits)
        raw_slices.append((start, col_offset))

    n_rows = len(trans_orbits)
    n_params = col_offset
    C = [[Fraction(0)] * n_params for _ in range(n_rows)]
    for (r, c), val in entries.items():
        C[r][c] = val
    b = [bare.get(torb, Fraction(0)) for torb in trans_orbits]

    x0, N = _rref_and_nullspace_exact(C, b)

    # Prune dead parameters per cluster
    q = len(N[0]) if N else 0
    new_orbits_per_cluster: List[List[List[LocalOpTerm]]] = []
    new_slices: List[Tuple[int, int]] = []
    active_cols: List[int] = []
    cur = 0
    for alpha, (start, end) in enumerate(raw_slices):
        kept_orbits = []
        for local_c, col in enumerate(range(start, end)):
            if x0[col] != 0 or any(N[col][k] != 0 for k in range(q)):
                active_cols.append(col)
                kept_orbits.append(all_orbits_per_cluster[alpha][local_c])
        new_orbits_per_cluster.append(kept_orbits)
        new_slices.append((cur, cur + len(kept_orbits)))
        cur += len(kept_orbits)

    C = [[C[r][c] for c in active_cols] for r in range(n_rows)]
    x0 = [x0[c] for c in active_cols]
    N = [N[c] for c in active_cols]
    active_rows = [r for r in range(n_rows) if b[r] != 0 or any(C[r][c] != 0 for c in range(len(active_cols)))]
    trans_orbits = [trans_orbits[r] for r in active_rows]
    C = [C[r] for r in active_rows]
    b = [b[r] for r in active_rows]

    sys_obj = MultiClusterZeroSumSystem(
        clusters=list(clusters),
        weights=w_list,
        cluster_param_slices=new_slices,
        cluster_param_orbits=new_orbits_per_cluster,
        trans_orbits=trans_orbits,
        C=C,
        b=b,
        x0=x0,
        N=N,
    )
    sys_obj.verify_exact()
    return sys_obj
