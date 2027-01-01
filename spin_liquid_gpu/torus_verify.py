"""Independent Exact-Fraction Periodic-Torus Tiling Verifier (L = 6, 8, 12).

Directly instantiates every translated & oriented cluster copy on a finite periodic
L x L Bravais torus, verifies:
  1. Injective site embedding for every cluster orientation & translation u in (Z/LZ)^2.
  2. Exact bare coupling recovery on every bare Hamiltonian bond/observable orbit (0 defect in Q!).
  3. Exact zero-sum telescoping cancellation (== 0 in Q!) on EVERY non-bare counterterm orbit.
  4. Exact ferromagnetic energy per site e_FM in Q (e.g. +1/2 J for Kagome, +3/4*(1+J2) for Triangular).
"""

from __future__ import annotations

from collections import defaultdict
from fractions import Fraction
from typing import Dict, List, Sequence, Tuple

from spin_liquid_gpu.lattices import (
    ClusterSpec,
    LocalOpTerm,
    Site,
    _canon_3cyc_tuple,
)


def _torus_site(s: Site, u1: int, u2: int, L: int) -> Site:
    return ((s[0] + u1) % L, (s[1] + u2) % L, s[2])


def _canonical_torus_term(term: LocalOpTerm, mapped: List[Site]) -> Tuple:
    kind, idx = term.kind, term.indices
    if kind == "bond":
        a, b = mapped[idx[0]], mapped[idx[1]]
        return ("bond", (a, b) if a <= b else (b, a))
    if kind == "dimer2":
        (i, j), (k, l) = idx
        e1 = (mapped[i], mapped[j]) if mapped[i] <= mapped[j] else (mapped[j], mapped[i])
        e2 = (mapped[k], mapped[l]) if mapped[k] <= mapped[l] else (mapped[l], mapped[k])
        return ("dimer2", (e1, e2) if e1 <= e2 else (e2, e1))
    if kind in ("ring4", "ring6"):
        cyc = tuple(mapped[x] for x in idx)
        k = len(cyc)
        cands = []
        for seq in (cyc, tuple(reversed(cyc))):
            for s in range(k):
                cands.append(seq[s:] + seq[:s])
        return (kind, min(cands))
    if kind == "dimer3":
        pairs = sorted(
            (mapped[a], mapped[b]) if mapped[a] <= mapped[b] else (mapped[b], mapped[a])
            for a, b in idx
        )
        return ("dimer3", tuple(pairs))
    if kind == "chiral2":
        t1, t2 = idx
        s1 = (mapped[t1[0]], mapped[t1[1]], mapped[t1[2]])
        s2 = (mapped[t2[0]], mapped[t2[1]], mapped[t2[2]])
        r1 = (s1[0], s1[2], s1[1])
        r2 = (s2[0], s2[2], s2[1])
        c1 = tuple(sorted((_canon_3cyc_tuple(s1), _canon_3cyc_tuple(s2))))
        c2 = tuple(sorted((_canon_3cyc_tuple(r1), _canon_3cyc_tuple(r2))))
        return ("chiral2", min(c1, c2))
    raise ValueError(f"Unknown term kind: {kind}")


def _fm_term_value(kind: str) -> Fraction:
    """Exact expectation value <all-up | O | all-up> in Q!
      - bond:    S_i.S_j -> +1/4
      - dimer2:  (S_i.S_j)(S_k.S_l) -> +1/16
      - ring4/6: P + P^-1 -> +2
      - dimer3:  (S.S)^3 -> +1/64
      - chiral2: (P - P^-1)(P - P^-1) -> 0 on ferromagnetic state!
    """
    return {
        "bond": Fraction(1, 4),
        "dimer2": Fraction(1, 16),
        "ring4": Fraction(2, 1),
        "ring6": Fraction(2, 1),
        "dimer3": Fraction(1, 64),
        "chiral2": Fraction(0, 1),
    }[kind]


def verify_periodic_torus_tiling_exact(
    clusters: Sequence[ClusterSpec],
    orbits_per_cluster: Sequence[List[List[LocalOpTerm]]],
    x_per_cluster: Sequence[List[Fraction]],
    weights: Sequence[Fraction],
    expected_bare_per_cell: Dict[Tuple, Fraction],
    expected_fm_per_site: Fraction | None = None,
    L_list: Sequence[int] = (6, 8, 12),
) -> Dict[str, object]:
    """Verify exact-Fraction periodic-torus tiling across all L in L_list!

    `expected_bare_per_cell`: dict mapping canonical translation orbit -> exact target Fraction
      (allows bare Hamiltonian OR tilted H +/- lambda * N * O!).
    """
    m_uc = clusters[0].m_uc
    results = {}

    # Check exact FM energy directly from local cluster parameters:
    fm_sum = Fraction(0)
    for cl, orbs, xs, w_a in zip(clusters, orbits_per_cluster, x_per_cluster, weights):
        fm_cl = Fraction(0)
        for orb, coeff in zip(orbs, xs):
            if coeff != 0:
                fm_cl += coeff * len(orb) * _fm_term_value(orb[0].kind)
        fm_sum += w_a * fm_cl
    e_fm = fm_sum / Fraction(m_uc)
    if expected_fm_per_site is not None:
        assert e_fm == expected_fm_per_site, (
            f"FM energy mismatch: got {e_fm} != expected {expected_fm_per_site}"
        )

    for L in L_list:
        accum: Dict[Tuple, Fraction] = defaultdict(Fraction)
        for cl, orbs, xs, w_a in zip(clusters, orbits_per_cluster, x_per_cluster, weights):
            R = len(cl.orientations)
            w_eff = w_a * Fraction(1, R)
            for orient in cl.orientations:
                # Check injective embedding for u = (0, 0) (hence all u by translation!)
                mapped0 = [_torus_site(s, 0, 0, L) for s in orient]
                if len(set(mapped0)) != len(orient):
                    raise AssertionError(
                        f"Cluster {cl.name} does NOT embed injectively on L={L} torus!"
                    )
                for u1 in range(L):
                    for u2 in range(L):
                        mapped = [_torus_site(s, u1, u2, L) for s in orient]
                        for orb, coeff in zip(orbs, xs):
                            if coeff == 0:
                                continue
                            wc = w_eff * coeff
                            for term in orb:
                                key = _canonical_torus_term(term, mapped)
                                accum[key] += wc

        # Build exact expected torus terms by translating every bare orbit across L x L cells!
        # Wait: even cleaner — compare every nonzero accumulated term against expected_bare_per_cell
        # instantiated on the L x L torus!
        # Instead of re-parsing canonical translation orbit tuples, let's check via the first cluster's
        # lattice bare/tilted terms directly:
        expected_torus: Dict[Tuple, Fraction] = defaultdict(Fraction)
        for torb, val in expected_bare_per_cell.items():
            if val == 0:
                continue
            kind = torb[0]
            for u1 in range(L):
                for u2 in range(L):
                    if kind == "bond":
                        s1 = _torus_site(torb[1], u1, u2, L)
                        s2 = _torus_site(torb[2], u1, u2, L)
                        key = ("bond", (s1, s2) if s1 <= s2 else (s2, s1))
                    elif kind == "dimer2":
                        (a1, b1), (a2, b2) = torb[1], torb[2]
                        e1 = (_torus_site(a1, u1, u2, L), _torus_site(b1, u1, u2, L))
                        e2 = (_torus_site(a2, u1, u2, L), _torus_site(b2, u1, u2, L))
                        e1 = e1 if e1[0] <= e1[1] else (e1[1], e1[0])
                        e2 = e2 if e2[0] <= e2[1] else (e2[1], e2[0])
                        key = ("dimer2", (e1, e2) if e1 <= e2 else (e2, e1))
                    elif kind in ("ring4", "ring6"):
                        cyc = tuple(_torus_site(s, u1, u2, L) for s in torb[1])
                        k = len(cyc)
                        cands = []
                        for seq in (cyc, tuple(reversed(cyc))):
                            for sh in range(k):
                                cands.append(seq[sh:] + seq[:sh])
                        key = (kind, min(cands))
                    elif kind == "dimer3":
                        pairs = sorted(
                            (
                                (_torus_site(a, u1, u2, L), _torus_site(b, u1, u2, L))
                                if _torus_site(a, u1, u2, L) <= _torus_site(b, u1, u2, L)
                                else (_torus_site(b, u1, u2, L), _torus_site(a, u1, u2, L))
                            )
                            for a, b in torb[1]
                        )
                        key = ("dimer3", tuple(pairs))
                    elif kind == "chiral2":
                        t1, t2 = torb[1]
                        s1 = tuple(_torus_site(s, u1, u2, L) for s in t1)
                        s2 = tuple(_torus_site(s, u1, u2, L) for s in t2)
                        r1 = (s1[0], s1[2], s1[1])
                        r2 = (s2[0], s2[2], s2[1])
                        c1 = tuple(sorted((_canon_3cyc_tuple(s1), _canon_3cyc_tuple(s2))))
                        c2 = tuple(sorted((_canon_3cyc_tuple(r1), _canon_3cyc_tuple(r2))))
                        key = ("chiral2", min(c1, c2))
                    else:
                        raise ValueError(f"Unsupported bare orbit kind: {kind}")
                    expected_torus[key] += val

        all_keys = set(accum.keys()) | set(expected_torus.keys())
        mismatches = 0
        for k in all_keys:
            if accum.get(k, Fraction(0)) != expected_torus.get(k, Fraction(0)):
                mismatches += 1
        assert mismatches == 0, f"Periodic torus L={L} tiling had {mismatches} exact-Fraction mismatches!"
        results[f"L={L}"] = {
            "injective": True,
            "n_terms_checked": len(all_keys),
            "n_nonzero_bare_terms": len(expected_torus),
            "exact_q_mismatches": 0,
        }

    return {
        "e_FM": [e_fm.numerator, e_fm.denominator],
        "e_FM_float": float(e_fm),
        "tori": results,
    }
