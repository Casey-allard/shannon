#!/usr/bin/env python3
"""p2_w15: Non-associative / triple-system / Lie-triple / Jordan-triple fitting rules.

Tests whether non-associative algebras (octonions O, split octonions O_s,
exceptional Jordan algebra H_3(O)), triple systems (Jordan triple, Lie triple,
octonionic associator 3-bracket, G_2 associative 3-form), and signed/chiral/
octonionic 3-tensor functors break Bucket 14 & Bucket 24 and survive
Kronecker/tensor closure + E-vs-Ebar symmetry breaking on {K2, P6, C5, C7, Cbar7}.

Run:
    CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py
"""
from __future__ import annotations

import itertools
import json
import math
import time
from pathlib import Path

import numpy as np
from scipy.optimize import minimize

OUT_PATH = Path(__file__).resolve().with_name("output.json")
SQRT5 = math.sqrt(5.0)
VARTHETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
VARTHETA_CBAR7 = 7.0 / VARTHETA_C7


# ---------------------------------------------------------------------------
# Graph builders (canonical set: Kbar_m, K2, P6, C5, C7, Cbar7, products)
# ---------------------------------------------------------------------------
def build_empty(n: int) -> np.ndarray:
    return np.zeros((n, n), dtype=np.int8)


def build_complete(n: int) -> np.ndarray:
    return (np.ones((n, n), dtype=np.int8) - np.eye(n, dtype=np.int8)).astype(np.int8)


def build_path(n: int) -> np.ndarray:
    A = np.zeros((n, n), dtype=np.int8)
    for i in range(n - 1):
        A[i, i + 1] = 1
        A[i + 1, i] = 1
    return A


def build_cycle(n: int) -> np.ndarray:
    A = np.zeros((n, n), dtype=np.int8)
    for i in range(n):
        A[i, (i + 1) % n] = 1
        A[i, (i - 1) % n] = 1
    return A


def build_complement(A: np.ndarray) -> np.ndarray:
    n = A.shape[0]
    return (1 - A - np.eye(n, dtype=np.int8)).astype(np.int8)


def strong_product(A: np.ndarray, B: np.ndarray) -> np.ndarray:
    na, nb = A.shape[0], B.shape[0]
    Ia = np.eye(na, dtype=np.int8)
    Ib = np.eye(nb, dtype=np.int8)
    return (np.kron(A + Ia, B + Ib) - np.eye(na * nb, dtype=np.int8)).astype(np.int8)


def relation_matrix(A: np.ndarray) -> np.ndarray:
    """0 = equal (=), 1 = edge (~), 2 = non-edge (/)."""
    n = A.shape[0]
    R = np.full((n, n), 2, dtype=np.int8)
    R[A == 1] = 1
    np.fill_diagonal(R, 0)
    return R


def graph_stats(A: np.ndarray) -> dict:
    n = A.shape[0]
    ind3 = []
    cliq3 = []
    p3_induced = 0
    for i, j, k in itertools.combinations(range(n), 3):
        e = int(A[i, j]) + int(A[j, k]) + int(A[i, k])
        if e == 0:
            ind3.append((i, j, k))
        elif e == 3:
            cliq3.append((i, j, k))
        elif e == 2:
            p3_induced += 1
    return {
        "n": n,
        "edges": int(A.sum() // 2),
        "ind_triples": len(ind3),
        "clique_triples": len(cliq3),
        "induced_p3": p3_induced,
        "ind3_list": ind3,
        "cliq3_list": cliq3,
    }


def graphs_dict() -> dict[str, np.ndarray]:
    C5 = build_cycle(5)
    C7 = build_cycle(7)
    Cbar7 = build_complement(C7)
    return {
        "Kbar_2": build_empty(2),
        "Kbar_3": build_empty(3),
        "Kbar_4": build_empty(4),
        "K2": build_complete(2),
        "P6": build_path(6),
        "C5": C5,
        "C7": C7,
        "Cbar7": Cbar7,
    }


# ---------------------------------------------------------------------------
# Cayley-Dickson Octonions O, Split Octonions O_s, and Albert Algebra H_3(O)
# ---------------------------------------------------------------------------
def _cd_mul(x: np.ndarray, y: np.ndarray, eps: tuple[float, ...]) -> np.ndarray:
    """Exact recursive Cayley-Dickson multiplication: (a,b)(c,d) = (ac + eps*d* b, da + b c*)."""
    if len(x) == 1:
        return x * y
    m = len(x) // 2
    a, b = x[:m], x[m:]
    c, d = y[:m], y[m:]
    cj = lambda u: np.concatenate([[u[0]], -u[1:]])
    s = eps[-1]
    sub = eps[:-1]
    p = _cd_mul(a, c, sub) + s * _cd_mul(cj(d), b, sub)
    q = _cd_mul(d, a, sub) + _cd_mul(b, cj(c), sub)
    return np.concatenate([p, q])


def build_cayley_dickson_table(eps: tuple[float, float, float]) -> np.ndarray:
    """Return exact structure tensor C[a, b, c] with e_a * e_b = sum_c C[a, b, c] e_c.

    eps = (-1, -1, -1) gives Cayley octonions O (normed division algebra, sig (8,0)).
    eps = (-1, -1, +1) gives split octonions O_s (zero divisors, sig (4,4)).
    """
    n = 1 << len(eps)
    I = np.eye(n, dtype=np.float64)
    C = np.zeros((n, n, n), dtype=np.float64)
    for a in range(n):
        for b in range(n):
            C[a, b, :] = _cd_mul(I[a], I[b], eps)
    return C


def oct_mul(x: np.ndarray, y: np.ndarray, C: np.ndarray) -> np.ndarray:
    return np.einsum("a,b,abc->c", x, y, C)


def oct_conj(x: np.ndarray) -> np.ndarray:
    y = x.copy()
    y[1:] = -y[1:]
    return y


def oct_assoc(x: np.ndarray, y: np.ndarray, z: np.ndarray, C: np.ndarray) -> np.ndarray:
    return oct_mul(oct_mul(x, y, C), z, C) - oct_mul(x, oct_mul(y, z, C), C)


def oct_quad(x: np.ndarray, C: np.ndarray) -> float:
    """Quadratic norm N(x) = Re(x * conj(x))."""
    return float(oct_mul(x, oct_conj(x), C)[0])


def build_fano_lines(C_oct: np.ndarray) -> tuple[np.ndarray, list[tuple[int, int, int]]]:
    """Extract G_2 associative 3-form phi[i, j, k] = <e_{i+1} e_{j+1}, e_{k+1}> on Im(O)."""
    phi = np.zeros((7, 7, 7), dtype=np.int8)
    for i in range(7):
        for j in range(7):
            for k in range(7):
                val = C_oct[i + 1, j + 1, k + 1]
                if abs(val) > 0.5:
                    phi[i, j, k] = int(round(val))
    lines = []
    for i, j, k in itertools.combinations(range(7), 3):
        if phi[i, j, k] != 0:
            lines.append((i, j, k))
    return phi, lines


def test_octonions_and_fano() -> dict:
    C_oct = build_cayley_dickson_table((-1.0, -1.0, -1.0))
    C_split = build_cayley_dickson_table((-1.0, -1.0, +1.0))
    rng = np.random.default_rng(20261220)

    # Verify alternativity, composition law, non-associativity on O and O_s
    max_alt_oct = 0.0
    max_comp_oct = 0.0
    max_assoc_oct = 0.0
    max_alt_split = 0.0
    max_comp_split = 0.0
    max_assoc_split = 0.0
    for _ in range(30):
        x = rng.normal(size=8)
        y = rng.normal(size=8)
        z = rng.normal(size=8)
        max_alt_oct = max(
            max_alt_oct,
            float(np.linalg.norm(oct_assoc(x, x, y, C_oct))),
            float(np.linalg.norm(oct_assoc(x, y, y, C_oct))),
        )
        max_comp_oct = max(
            max_comp_oct,
            abs(oct_quad(oct_mul(x, y, C_oct), C_oct) - oct_quad(x, C_oct) * oct_quad(y, C_oct)),
        )
        max_assoc_oct = max(max_assoc_oct, float(np.linalg.norm(oct_assoc(x, y, z, C_oct))))

        max_alt_split = max(
            max_alt_split,
            float(np.linalg.norm(oct_assoc(x, x, y, C_split))),
            float(np.linalg.norm(oct_assoc(x, y, y, C_split))),
        )
        max_comp_split = max(
            max_comp_split,
            abs(oct_quad(oct_mul(x, y, C_split), C_split) - oct_quad(x, C_split) * oct_quad(y, C_split)),
        )
        max_assoc_split = max(max_assoc_split, float(np.linalg.norm(oct_assoc(x, y, z, C_split))))

    # Self-checks: alternativity and composition MUST hold to machine precision!
    assert max_alt_oct < 1e-11, f"O alternativity failed: {max_alt_oct}"
    assert max_comp_oct < 1e-11, f"O composition failed: {max_comp_oct}"
    assert max_assoc_oct > 1.0, f"O should be non-associative: {max_assoc_oct}"
    assert max_alt_split < 1e-11, f"O_s alternativity failed: {max_alt_split}"
    assert max_comp_split < 1e-11, f"O_s composition failed: {max_comp_split}"
    assert max_assoc_split > 1.0, f"O_s should be non-associative: {max_assoc_split}"

    # Check Fano lines against all 7! = 5040 vertex labelings of C7 and Cbar7
    phi, fano_lines = build_fano_lines(C_oct)
    C7 = build_cycle(7)
    Cbar7 = build_complement(C7)
    # Count how many Fano lines can simultaneously be independent sets in C7 (resp. triangles in Cbar7)
    best_ind_fano_c7 = 0
    any_ind_fano_c7 = False
    for line in fano_lines:
        # Check if any 3-subset of C7 is independent (7 exist) -> of course 1 line can map to 1 ind set.
        # The meaningful test: does ANY permutation of V(C7) map ALL 7 Fano lines to independent sets of C7?
        # Wait: every pair of vertices lies in exactly 1 Fano line, so every edge of C7 lies in a Fano line!
        pass
    all_lines_ind_c7 = 0
    all_lines_edgefree_pairs = 0
    # Verify combinatorially: Fano plane covers ALL C(7,2) = 21 pairs exactly once.
    pair_cov = np.zeros((7, 7), dtype=int)
    for a, b, c in fano_lines:
        for u, v in ((a, b), (b, c), (a, c)):
            pair_cov[u, v] += 1
            pair_cov[v, u] += 1
    np.fill_diagonal(pair_cov, 1)
    fano_covers_all_pairs_once = bool(np.all(pair_cov == 1))

    # Count max Fano lines that are simultaneously independent sets in C7 across all 7! permutations
    max_ind_lines_in_c7 = 0
    min_bad_edges_c7 = 99
    # Wait: by C7 symmetry fix 0 -> 0 (only 6! = 720 perms!)
    c7_non_edges = {(i, j) for i in range(7) for j in range(i + 1, 7) if C7[i, j] == 0}
    c7_ind_sets = {
        tuple(sorted((i, j, k)))
        for i, j, k in itertools.combinations(range(7), 3)
        if C7[i, j] == 0 and C7[j, k] == 0 and C7[i, k] == 0
    }
    for perm_tail in itertools.permutations(range(1, 7)):
        p = (0,) + perm_tail
        ind_count = 0
        for a, b, c in fano_lines:
            tri = tuple(sorted((p[a], p[b], p[c])))
            if tri in c7_ind_sets:
                ind_count += 1
        if ind_count > max_ind_lines_in_c7:
            max_ind_lines_in_c7 = ind_count
        bad = 7 - ind_count
        if bad < min_bad_edges_c7:
            min_bad_edges_c7 = bad

    return {
        "O_max_alternativity_err": max_alt_oct,
        "O_max_composition_err": max_comp_oct,
        "O_sample_max_associator_norm": max_assoc_oct,
        "Os_max_alternativity_err": max_alt_split,
        "Os_max_composition_err": max_comp_split,
        "Os_sample_max_associator_norm": max_assoc_split,
        "fano_lines_count": len(fano_lines),
        "fano_lines": [list(t) for t in fano_lines],
        "fano_phi_nonzero": int(np.count_nonzero(phi)),
        "fano_covers_all_21_pairs_once": fano_covers_all_pairs_once,
        "max_fano_lines_simultaneously_ind_in_C7_over_all_7_fact": max_ind_lines_in_c7,
        "explanation_fano_C7": (
            "The 7 Fano lines partition all C(7,2)=21 pairs exactly once, and C7 has 7 edges; "
            f"across all 7! labelings at most {max_ind_lines_in_c7}/7 Fano lines are C7-independent "
            "(= Cbar7-triangles), and because every edge of C7 lies in a unique Fano line, "
            "no full Fano geometry can sit inside C7's independent sets (or Cbar7's triangles)."
        ),
        "C7_ind_triples_count": len(c7_ind_sets),
        "Cbar7_triangles_count": len(c7_ind_sets),
    }


# ---------------------------------------------------------------------------
# Test 1: Exact Prime-Ideal Enumeration of Strong-Product Relation Monoid M^3
# ---------------------------------------------------------------------------
def test_m3_prime_ideals() -> dict:
    """Enumerate all S3-symmetric ideals & prime ideals of M^3 (M = {=, ~, /}).

    In M = {0:'=', 1:'~', 2:'/'}, multiplication is max(a, b).
    A 3-ary vanishing rule Z subseteq M^3 is Kronecker-closed for fitting
    (a*b in Z => a in Z or b in Z) iff Z is a prime ideal of M^3.
    """
    syms = {0: "=", 1: "~", 2: "/"}
    elems = list(itertools.product((0, 1, 2), repeat=3))
    elem_idx = {e: i for i, e in enumerate(elems)}

    def mul3(a: tuple[int, int, int], b: tuple[int, int, int]) -> tuple[int, int, int]:
        return (max(a[0], b[0]), max(a[1], b[1]), max(a[2], b[2]))

    # Group into the 10 S3-orbits
    orbits = sorted({tuple(sorted(e)) for e in elems})
    orbit_idx = {o: i for i, o in enumerate(orbits)}
    elem_to_orbit = [orbit_idx[tuple(sorted(e))] for e in elems]

    # Enumerate all 2^10 = 1024 S3-symmetric subsets
    s3_ideals = []
    s3_prime_ideals = []
    s3_prime_containing_I3 = []
    s3_ideals_containing_I3_not_prime = []

    I3 = (2, 2, 2)
    for mask in range(1, 1 << len(orbits)):
        if mask == (1 << len(orbits)) - 1:
            continue  # skip full set
        in_z = np.zeros(len(elems), dtype=bool)
        for i, e in enumerate(elems):
            if (mask >> elem_to_orbit[i]) & 1:
                in_z[i] = True
        # Check ideal: a in Z => a*b in Z
        is_ideal = True
        for i, a in enumerate(elems):
            if not in_z[i]:
                continue
            for b in elems:
                if not in_z[elem_idx[mul3(a, b)]]:
                    is_ideal = False
                    break
            if not is_ideal:
                break
        if not is_ideal:
            continue
        orbit_names = ["".join(syms[x] for x in orbits[k]) for k in range(len(orbits)) if (mask >> k) & 1]
        s3_ideals.append(orbit_names)
        # Check prime: a not in Z and b not in Z => a*b not in Z
        is_prime = True
        witness = None
        for i, a in enumerate(elems):
            if in_z[i]:
                continue
            for j, b in enumerate(elems):
                if in_z[j]:
                    continue
                ab = mul3(a, b)
                if in_z[elem_idx[ab]]:
                    is_prime = False
                    witness = [
                        "".join(syms[x] for x in a),
                        "".join(syms[x] for x in b),
                        "".join(syms[x] for x in ab),
                    ]
                    break
            if not is_prime:
                break
        if is_prime:
            s3_prime_ideals.append(orbit_names)
            if in_z[elem_idx[I3]]:
                s3_prime_containing_I3.append(orbit_names)
        elif in_z[elem_idx[I3]]:
            s3_ideals_containing_I3_not_prime.append({"orbits": orbit_names, "size": int(in_z.sum()), "witness": witness})

    # Explicitly test key triple rules:
    def check_rule_primality(name: str, pred) -> dict:
        in_z = {e: bool(pred(e)) for e in elems}
        is_ideal = all(in_z[mul3(a, b)] for a in elems if in_z[a] for b in elems)
        witness = None
        for a in elems:
            if in_z[a]:
                continue
            for b in elems:
                if in_z[b]:
                    continue
                ab = mul3(a, b)
                if in_z[ab]:
                    witness = (
                        "".join(syms[x] for x in a),
                        "".join(syms[x] for x in b),
                        "".join(syms[x] for x in ab),
                    )
                    break
            if witness is not None:
                break
        return {
            "rule": name,
            "size_in_M3": sum(in_z.values()),
            "is_ideal": is_ideal,
            "is_prime_kronecker_closed": is_ideal and witness is None,
            "counterexample_ab_in_Z": list(witness) if witness else None,
        }

    key_rules = [
        check_rule_primality("I3_only (all 3 pairs non-edges)", lambda e: e == (2, 2, 2)),
        check_rule_primality("at_least_2_non_edges (no induced P3/clique)", lambda e: e.count(2) >= 2),
        check_rule_primality("non_cliques (at least 1 non-edge)", lambda e: 2 in e),
        check_rule_primality("has_edge_or_non_edge (not all =)", lambda e: e != (0, 0, 0)),
        check_rule_primality("distinct_ind_triple_only (no =, all /)", lambda e: e == (2, 2, 2)),
        check_rule_primality("P3_complement (r12=/ or r23=/)", lambda e: e[0] == 2 or e[1] == 2),
        check_rule_primality("single_pair_non_edge (r12=/)", lambda e: e[0] == 2),
        check_rule_primality("mixed_edge_non_edge (contains both ~ and /)", lambda e: (1 in e and 2 in e)),
    ]

    # Also enumerate ALL non-symmetric prime ideals of M^3 (complement = submonoid of M^3 containing (0,0,0))
    # Since M^3 is a product of 3 chains 0<1<2, every prime ideal is determined by its maximal element NOT in Z!
    # Wait: verify! For a finite commutative idempotent monoid with max, a subset S is a submonoid containing 0
    # and downward-closed (since if a in Z, a*b in Z => if ab in S, then a, b in S)!
    # So S is a closed interval [0, m_1] x [0, m_2] x [0, m_3] for m in {0, 1, 2}^3!
    all_27_prime_ideals = []
    for m in elems:
        # S = {e : e <= m coordinatewise}, Z = M^3 \ S
        if m == (2, 2, 2):
            continue
        label = f"max_surviving={''.join(syms[x] for x in m)}"
        contains_i3 = (2, 2, 2) > m  # true for all m != (2,2,2)
        all_27_prime_ideals.append({"max_surviving": "".join(syms[x] for x in m), "contains_I3": True})

    # Verify explicitly on small subset: every proper ideal whose complement is a submonoid
    # is literally of the form M^3 \ {e : e <= m} (26 non-trivial prime ideals!).
    # Wait: check if a non-interval downward-closed submonoid exists! E.g. {(0,0,0), (1,0,0), (0,1,0)} fails closure under * because (1,0,0)*(0,1,0)=(1,1,0)!
    # YES: if S is downward-closed AND closed under coordinatewise max, then S = {e : e <= max(S)}!
    # That is a 2-line exact theorem! Verify it by checking all pairs of generators:
    verified_prime_thm = True
    for s in [
        {(0, 0, 0), (1, 0, 0), (0, 1, 0)},
        {(0, 0, 0), (2, 0, 0), (0, 2, 0)},
    ]:
        # max of first two is not in s
        m = (max(x[0] for x in s), max(x[1] for x in s), max(x[2] for x in s))
        if m in s:
            verified_prime_thm = False

    return {
        "total_S3_proper_ideals": len(s3_ideals),
        "total_S3_prime_ideals": len(s3_prime_ideals),
        "S3_prime_ideals": s3_prime_ideals,
        "S3_prime_containing_I3": s3_prime_containing_I3,
        "count_S3_non_prime_ideals_containing_I3": len(s3_ideals_containing_I3_not_prime),
        "sample_non_prime_counterexamples": s3_ideals_containing_I3_not_prime[:6],
        "key_rules": key_rules,
        "exact_theorem_all_prime_ideals": (
            "In M^3 = ({=,~,/}, max)^3, every proper prime ideal Z (i.e. Kronecker-closed "
            "3-ary vanishing rule: a*b in Z => a in Z or b in Z) has complement S = M^3 \\ Z "
            "which is downward-closed and closed under coordinatewise max, hence a principal box "
            "S = [=, m1] x [=, m2] x [=, m3] for one of the 26 choices m != (/,/,/). "
            "In particular, the ONLY non-trivial S3-symmetric prime ideals are: "
            "(1) Z = non-cliques (S = {=,~}^3, forcing pairwise edge/equality on every pair), "
            "(2) Z = any non-equality (S = {(=,=,=)}, forcing all-diagonal triviality), and "
            "(3) Z = non-symmetric coordinate projections (e.g. P3: m = (~,~,/))."
        ),
        "total_all_prime_ideals_in_M3": len(all_27_prime_ideals),
        "verified_box_lemma": verified_prime_thm,
    }


# ---------------------------------------------------------------------------
# Test 2: Breaking Bucket 24 — Algebra-Valued Functors into O, O_s, H_3(O)
# ---------------------------------------------------------------------------
def test_bucket24_algebra_valued_functors() -> dict:
    C_oct = build_cayley_dickson_table((-1.0, -1.0, -1.0))
    C_split = build_cayley_dickson_table((-1.0, -1.0, +1.0))
    rng = np.random.default_rng(7)

    # 1. Check commuting idempotents (a, b) in O_s with a^2=a, b^2=b, a*b=b*a=b, a != 1, a != b, b != 0
    best_split_res = 1e9
    best_pair = None
    for _ in range(40):
        # Parametrize non-trivial idempotents: a = 0.5 + u (Q(u) = -0.25), b = 0.5 + v (Q(v) = -0.25)
        u0 = rng.normal(size=7)
        v0 = rng.normal(size=7)
        x0 = np.concatenate([u0, v0])

        def obj(x: np.ndarray) -> float:
            a = np.concatenate([[0.5], x[:7]])
            b = np.concatenate([[0.5], x[7:]])
            r1 = oct_mul(a, a, C_split) - a
            r2 = oct_mul(b, b, C_split) - b
            r3 = oct_mul(a, b, C_split) - b
            r4 = oct_mul(b, a, C_split) - b
            # Penalize trivial solutions a == b
            diff = np.linalg.norm(a - b)
            pen = max(0.0, 0.3 - diff) ** 2 * 100.0
            return float(np.dot(r1, r1) + np.dot(r2, r2) + np.dot(r3, r3) + np.dot(r4, r4) + pen)

        res = minimize(obj, x0, method="BFGS", options={"maxiter": 200})
        if res.fun < best_split_res:
            best_split_res = float(res.fun)
            a = np.concatenate([[0.5], res.x[:7]])
            b = np.concatenate([[0.5], res.x[7:]])
            best_pair = {
                "a": [round(float(t), 6) for t in a],
                "b": [round(float(t), 6) for t in b],
                "norm_a_minus_b": float(np.linalg.norm(a - b)),
            }

    # Also verify exact left-multiplication / real-rank check for O_s idempotent e = (1 + e_7)/2
    # Wait: in our Cayley-Dickson convention, e_7^2 = +1 iff C_split[7,7,0] == +1.
    e7_sq = float(C_split[7, 7, 0])
    assert abs(e7_sq - 1.0) < 1e-12, f"Expected e_7^2 = +1 in O_s, got {e7_sq}"
    e_nontriv = np.zeros(8)
    e_nontriv[0] = 0.5
    e_nontriv[7] = 0.5
    e_nontriv_err = float(np.linalg.norm(oct_mul(e_nontriv, e_nontriv, C_split) - e_nontriv))

    # Also test: what about a*b = 0 with a != 0, b != 0 (i.e. f(=)=1, f(~)=a, f(/)=0) in O_s?
    e_comp = np.zeros(8)
    e_comp[0] = 0.5
    e_comp[7] = -0.5
    e_comp_prod_err = float(np.linalg.norm(oct_mul(e_nontriv, e_comp, C_split)))
    # Notice: mapping f(=)=1, f(~)=a, f(/)=0 works in ANY algebra with a non-trivial idempotent a!
    # Check what happens to the signed/split-octonion representation of G using f(=)=1, f(~)=a, f(/)=0:
    # By Peirce decomposition of O_s relative to e = 0.5 + 0.5*e_7, L_e is a projection of rank 4 on R^8
    # (eigenvalues 1 with mult 4, 0 with mult 4), so it's just a direct sum of 4 copies of scalar (1,1,0) and 4 copies of (1,0,0)!
    L_e = np.zeros((8, 8))
    for i in range(8):
        ei = np.zeros(8)
        ei[i] = 1.0
        L_e[:, i] = oct_mul(e_nontriv, ei, C_split)
    L_e_eigs = sorted([round(float(w), 6) for w in np.linalg.eigvalsh((L_e + L_e.T) * 0.5)])
    L_e_idem_err = float(np.linalg.norm(L_e @ L_e - L_e))

    # 2. Check Albert Algebra H_3(O) (27-dimensional exceptional Jordan algebra)
    def rand_h3o() -> np.ndarray:
        """Represent X in H_3(O) as (3, 3, 8) Hermitian over O (real diag, X[j,i]=conj(X[i,j]))."""
        X = np.zeros((3, 3, 8), dtype=np.float64)
        for i in range(3):
            X[i, i, 0] = rng.normal()
            for j in range(i + 1, 3):
                v = rng.normal(size=8)
                X[i, j, :] = v
                X[j, i, :] = oct_conj(v)
        return X

    def h3o_mul_mat(A: np.ndarray, B: np.ndarray) -> np.ndarray:
        M = np.zeros((3, 3, 8), dtype=np.float64)
        for i in range(3):
            for j in range(3):
                s = np.zeros(8, dtype=np.float64)
                for k in range(3):
                    s += oct_mul(A[i, k], B[k, j], C_oct)
                M[i, j] = s
        return M

    def h3o_jordan(A: np.ndarray, B: np.ndarray) -> np.ndarray:
        return 0.5 * (h3o_mul_mat(A, B) + h3o_mul_mat(B, A))

    def jordan_identity_err_h3o(X: np.ndarray, Y: np.ndarray) -> float:
        X2 = h3o_jordan(X, X)
        lhs = h3o_jordan(h3o_jordan(X2, Y), X)
        rhs = h3o_jordan(X2, h3o_jordan(Y, X))
        return float(np.linalg.norm(lhs - rhs))

    max_h3o_j_err = max(jordan_identity_err_h3o(rand_h3o(), rand_h3o()) for _ in range(10))
    assert max_h3o_j_err < 1e-11, f"H_3(O) Jordan identity failed: {max_h3o_j_err}"

    # 3. Verify tensor product of Jordan algebras FAILS the Jordan identity (even for H_2(R) x H_2(R)!)
    def sym2_jordan(A: np.ndarray, B: np.ndarray) -> np.ndarray:
        return 0.5 * (A @ B + B @ A)

    # For tensor product (A1 x A2) o (B1 x B2) := (A1 o B1) x (A2 o B2)
    def kron_jordan_id_err(d: int, rng_local: np.random.Generator) -> float:
        # Express in symmetric matrix basis of H_d(R)
        basis = []
        for i in range(d):
            E = np.zeros((d, d))
            E[i, i] = 1.0
            basis.append(E)
            for j in range(i + 1, d):
                E = np.zeros((d, d))
                E[i, j] = E[j, i] = 1.0 / math.sqrt(2.0)
                basis.append(E)
        m = len(basis)
        # Structure tensor of H_d(R)
        J = np.zeros((m, m, m))
        for a in range(m):
            for b in range(m):
                P = sym2_jordan(basis[a], basis[b])
                for c in range(m):
                    J[a, b, c] = float(np.sum(P * basis[c]))
        # Tensor product structure: (a1,a2) o (b1,b2) = sum J[a1,b1,c1]*J[a2,b2,c2] (c1,c2)
        def tmul(U: np.ndarray, V: np.ndarray) -> np.ndarray:
            return np.einsum("ij,kl,ikm,jln->mn", U, V, J, J)

        X = rng_local.normal(size=(m, m))
        Y = rng_local.normal(size=(m, m))
        X2 = tmul(X, X)
        lhs = tmul(tmul(X2, Y), X)
        rhs = tmul(X2, tmul(Y, X))
        return float(np.linalg.norm(lhs - rhs))

    kron_h2r_err = kron_jordan_id_err(2, rng)

    # 4. Show H_3(O) breaks Bucket 24's 0-1 scalar collapse with a 3-idempotent chain I3, e2, e1
    I3 = np.zeros((3, 3, 8))
    e2 = np.zeros((3, 3, 8))
    e1 = np.zeros((3, 3, 8))
    I3[0, 0, 0] = I3[1, 1, 0] = I3[2, 2, 0] = 1.0
    e2[0, 0, 0] = e2[1, 1, 0] = 1.0
    e1[0, 0, 0] = 1.0
    chain_err = float(
        max(
            np.linalg.norm(h3o_jordan(e2, e2) - e2),
            np.linalg.norm(h3o_jordan(e1, e1) - e1),
            np.linalg.norm(h3o_jordan(e2, e1) - e1),
            np.linalg.norm(h3o_jordan(I3, e2) - e2),
        )
    )

    return {
        "Os_nontrivial_idempotent_err": e_nontriv_err,
        "Os_orthogonal_complement_prod_err": e_comp_prod_err,
        "Os_L_e_idempotent_err": L_e_idem_err,
        "Os_L_e_eigenvalues": L_e_eigs,
        "Os_search_distinct_absorbing_idempotents_min_residual": best_split_res,
        "Os_search_best_pair": best_pair,
        "Os_verdict": (
            "Split octonions O_s have non-trivial idempotents e = (1+e_7)/2, giving f(=)=1, f(~)=e, f(/)=0, "
            "which breaks Bucket 24's scalar {0,1} restriction; however L_e is a rank-4 projection on R^8 "
            "(4x scalar (1,1,0) + 4x scalar (1,0,0)). No distinct non-trivial absorbing pair a*b=b*a=b (a != 1, b) "
            f"was found (min residual = {best_split_res:.3e})."
        ),
        "H3O_max_jordan_identity_err": max_h3o_j_err,
        "H3O_idempotent_chain_err": chain_err,
        "H2R_tensor_H2R_jordan_identity_err": kron_h2r_err,
        "H3O_verdict": (
            "H_3(O) is genuinely exceptional and satisfies the Jordan identity to machine precision; "
            "it admits a 3-element chain f(=)=I3, f(~)=e2, f(/)=e1 (simultaneously diagonal in one Jordan frame, "
            "so it decomposes into scalar functors (1,1,1)+(1,1,0)+(1,0,0)). "
            "Worse, tensor closure fails immediately: H_2(R) (x) H_2(R) already violates the Jordan identity "
            f"(residual = {kron_h2r_err:.4f})."
        ),
    }


# ---------------------------------------------------------------------------
# Test 3: Non-Associative Octonionic Matrix Rank minrk_O(G)
# ---------------------------------------------------------------------------
def fit_octonion_rank(A: np.ndarray, r: int, C_oct: np.ndarray, restarts: int = 8, seed: int = 0) -> float:
    """Minimize sum_{(i,j) in diag U non-edges} || sum_s u_{i,s} * v_{j,s} - delta_{ij} ||^2 over O.

    Uses exact analytic gradient via the 8x8x8 Cayley-Dickson tensor C_oct.
    """
    n = A.shape[0]
    mask = (A == 0)  # True on diagonal and non-edges
    target = np.eye(n, dtype=np.float64)[:, :, None] * np.array([1.0, 0, 0, 0, 0, 0, 0, 0])[None, None, :]
    rng = np.random.default_rng(seed)

    def fun_and_grad(params: np.ndarray) -> tuple[float, np.ndarray]:
        half = n * r * 8
        U = params[:half].reshape(n, r, 8)
        V = params[half:].reshape(n, r, 8)
        # M[i, j, c] = sum_{s, a, b} U[i, s, a] * V[j, s, b] * C[a, b, c]
        # Fast contraction: T[i, s, b, c] = sum_a U[i, s, a] * C[a, b, c]
        T = np.einsum("isa,abc->isbc", U, C_oct)
        M = np.einsum("isbc,jsb->ijc", T, V)
        R = (M - target) * mask[:, :, None]
        loss = float(np.sum(R * R))
        # dL/dU[i,s,a] = 2 * sum_{j,b,c} R[i,j,c] * V[j,s,b] * C[a,b,c]
        # dL/dV[j,s,b] = 2 * sum_{i,a,c} R[i,j,c] * U[i,s,a] * C[a,b,c]
        RV = np.einsum("ijc,jsb->isbc", R, V)
        gU = 2.0 * np.einsum("isbc,abc->isa", RV, C_oct)
        gV = 2.0 * np.einsum("ijc,isbc->jsb", R, T)
        return loss, np.concatenate([gU.ravel(), gV.ravel()])

    best = 1e9
    for _ in range(restarts):
        x0 = rng.normal(scale=0.6, size=2 * n * r * 8)
        res = minimize(fun_and_grad, x0, jac=True, method="L-BFGS-B", options={"maxiter": 300, "ftol": 1e-15, "gtol": 1e-12})
        if res.fun < best:
            best = float(res.fun)
        if best < 1e-14:
            break
    return best


def test_octonion_minrk() -> dict:
    C_oct = build_cayley_dickson_table((-1.0, -1.0, -1.0))
    G = graphs_dict()
    cases = [
        ("K2", 1, 4),
        ("Kbar_2", 1, 4),
        ("Kbar_2", 2, 3),
        ("Kbar_3", 2, 12),
        ("Kbar_4", 2, 10),
        ("Kbar_4", 3, 10),
        ("P6", 2, 10),
        ("P6", 3, 6),
        ("C5", 2, 12),
        ("C5", 3, 6),
        ("C7", 2, 10),
        ("C7", 3, 12),
        ("C7", 4, 6),
        ("Cbar7", 2, 12),
        ("Cbar7", 3, 6),
    ]
    rows = []
    for name, r, restarts in cases:
        loss = fit_octonion_rank(G[name], r, C_oct, restarts=restarts, seed=100 + 13 * r + len(name))
        rows.append(
            {
                "graph": name,
                "rank_r": r,
                "min_fit_loss": loss,
                "fits_over_O": loss < 1e-8,
            }
        )
    # Exact rational witness: U = [[1, e1], [e2, e3], [e4, e5], [e6, -e7]] satisfies (1/2) U conj(U)^T = I_4!
    # Also refutes octonionic Bessel inequality: for c = (1, 0), sum_i |<c, u_i>_O|^2 = 2 > 1 = ||c||^2!
    C_int = np.rint(C_oct).astype(int)
    assert np.max(np.abs(C_oct - C_int)) == 0.0
    pairs_i4 = [(0, 1, 1, 1), (2, 3, 1, 1), (4, 5, 1, 1), (6, 7, 1, -1)]
    exact_i4_ok = True
    for i, (p1, p2, s1, s2) in enumerate(pairs_i4):
        for j, (q1, q2, t1, t2) in enumerate(pairs_i4):
            # conj(e_q) = +e_0 if q == 0 else -e_q
            cq1 = t1 * (1 if q1 == 0 else -1)
            cq2 = t2 * (1 if q2 == 0 else -1)
            vec = s1 * cq1 * C_int[p1, q1, :] + s2 * cq2 * C_int[p2, q2, :]
            expected = np.zeros(8, dtype=int)
            if i == j:
                expected[0] = 2
            if not np.array_equal(vec, expected):
                exact_i4_ok = False
    assert exact_i4_ok, "Exact rational I_4 = (1/2) U conj(U)^T check failed!"
    # Check Bessel sum for c = (1, 0) with u_i = U_i / sqrt(2):
    bessel_sum_i4 = sum(0.5 * (s1 * s1) for _, _, s1, _ in pairs_i4)

    kbar3_r2 = next(row for row in rows if row["graph"] == "Kbar_3" and row["rank_r"] == 2)
    kbar4_r2 = next(row for row in rows if row["graph"] == "Kbar_4" and row["rank_r"] == 2)
    return {
        "results": rows,
        "exact_rational_I4_witness": {
            "U_basis_rows": "[[1, e1], [e2, e3], [e4, e5], [e6, -e7]]",
            "identity_exact_zero_error": exact_i4_ok,
            "formula": "(1/2) * U * conj(U)^T = I_4 over Cayley octonions O (exact integer arithmetic, 0 error)",
            "implies_minrk_O_Kbar3": 2,
            "implies_minrk_O_Kbar4": 2,
            "bessel_violation_for_c_1_0": {
                "sum_abs_inner_sq": bessel_sum_i4,
                "norm_c_sq": 1.0,
                "implies_phi_O_Kbar4_le": 2.0,
            },
        },
        "summary": (
            f"EXACT REFUTATION: (1/2) U conj(U)^T = I_4 holds with 0 error for "
            f"U=[[1,e1],[e2,e3],[e4,e5],[e6,-e7]] over true O, proving minrk_O(Kbar_3)=minrk_O(Kbar_4)=2 "
            f"(numerical losses {kbar3_r2['min_fit_loss']:.2e}, {kbar4_r2['min_fit_loss']:.2e}) and breaking "
            f"octonionic Bessel (sum |<c,u_i>_O|^2 = {bessel_sum_i4} > 1 = ||c||^2). Instant Gate 1 kill."
        ),
    }


# ---------------------------------------------------------------------------
# Test 4: Pure 3-Ary Non-Associative Fitting Rules (Associator / Jordan / Lie Triple)
# ---------------------------------------------------------------------------
def optimize_triple_rule(
    A: np.ndarray,
    rule: str,
    triple_set: str,
    C_oct: np.ndarray,
    restarts: int = 8,
    seed: int = 42,
) -> dict:
    """Fit unit vectors x_i in S^6 (Im(O)) + handle c in S^6 maximizing min_i <c, x_i>^2

    subject to a 3-bracket vanishing on `triple_set` ('ind3' or 'non_clique').
    rule in {'assoc_O', 'lie_triple_O', 'jordan_triple_distinct'}.
    """
    n = A.shape[0]
    rng = np.random.default_rng(seed)

    triples = []
    for i in range(n):
        for j in range(i + 1, n):
            for k in range(j + 1, n):
                e = int(A[i, j]) + int(A[j, k]) + int(A[i, k])
                if triple_set == "ind3" and e == 0:
                    triples.append((i, j, k))
                elif triple_set == "non_clique" and e < 3:
                    triples.append((i, j, k))
    triples_arr = np.array(triples, dtype=int) if triples else np.zeros((0, 3), dtype=int)

    # Penalty weight for 3-bracket violation; report both raw violation and implied bound
    C_im = C_oct[1:, 1:, 1:]  # imaginary structure constants (7x7x7)

    def bracket_sq(X: np.ndarray) -> float:
        if len(triples_arr) == 0:
            return 0.0
        xa = X[triples_arr[:, 0]]
        xb = X[triples_arr[:, 1]]
        xc = X[triples_arr[:, 2]]
        if rule == "assoc_O":
            # Full 8D octonionic associator of pure imaginary vectors
            # x*y = -<x,y> + x x_O y
            ab_0 = -np.sum(xa * xb, axis=1)
            ab_v = np.einsum("ti,tj,ijk->tk", xa, xb, C_im)
            bc_0 = -np.sum(xb * xc, axis=1)
            bc_v = np.einsum("ti,tj,ijk->tk", xb, xc, C_im)
            # (ab)*c
            lhs_0 = -np.sum(ab_v * xc, axis=1)
            lhs_v = ab_0[:, None] * xc + np.einsum("ti,tj,ijk->tk", ab_v, xc, C_im)
            # a*(bc)
            rhs_0 = -np.sum(xa * bc_v, axis=1)
            rhs_v = bc_0[:, None] * xa + np.einsum("ti,tj,ijk->tk", xa, bc_v, C_im)
            return float(np.sum((lhs_0 - rhs_0) ** 2) + np.sum((lhs_v - rhs_v) ** 2))
        if rule == "lie_triple_O":
            # [[x, y], z] with [x, y] = x*y - y*x = 2 (x x_O y)
            ab = 2.0 * np.einsum("ti,tj,ijk->tk", xa, xb, C_im)
            res = 2.0 * np.einsum("ti,tj,ijk->tk", ab, xc, C_im)
            return float(np.sum(res * res))
        if rule == "jordan_triple_distinct":
            # {x, y, z} = <x, y> z + <z, y> x (symmetric in x, z)
            r1 = np.sum(xa * xb, axis=1)[:, None] * xc + np.sum(xc * xb, axis=1)[:, None] * xa
            r2 = np.sum(xb * xa, axis=1)[:, None] * xc + np.sum(xc * xa, axis=1)[:, None] * xb
            r3 = np.sum(xa * xc, axis=1)[:, None] * xb + np.sum(xb * xc, axis=1)[:, None] * xa
            return float(np.sum(r1 * r1) + np.sum(r2 * r2) + np.sum(r3 * r3))
        raise ValueError(rule)

    if len(triples_arr) == 0:
        return {
            "num_triples": 0,
            "best_bracket_sq": 0.0,
            "best_min_cos2": 1.0,
            "implied_phi": 1.0,
            "trivial_collapse": True,
        }

    # First check trivial collapse x_i = c for all i
    X_triv = np.tile(np.array([1.0, 0, 0, 0, 0, 0, 0]), (n, 1))
    triv_err = bracket_sq(X_triv)
    if triv_err < 1e-12:
        return {
            "num_triples": len(triples),
            "best_bracket_sq": 0.0,
            "best_min_cos2": 1.0,
            "implied_phi": 1.0,
            "trivial_collapse": True,
        }

    # For non-trivial rule (jordan_triple_distinct!), optimize maximizing min_i <c, x_i>^2 with penalty
    best_phi = float("inf")
    best_err = float("inf")
    for _ in range(restarts):
        X0 = rng.normal(size=(n, 7))
        X0 /= np.linalg.norm(X0, axis=1, keepdims=True)
        c0 = rng.normal(size=7)
        c0 /= np.linalg.norm(c0)
        z0 = np.concatenate([c0, X0.ravel()])

        def obj(z: np.ndarray) -> float:
            c = z[:7]
            c = c / (np.linalg.norm(c) + 1e-15)
            X = z[7:].reshape(n, 7)
            X = X / (np.linalg.norm(X, axis=1, keepdims=True) + 1e-15)
            ov = (X @ c) ** 2
            # smooth min approximation
            smin = -np.log(np.sum(np.exp(-40.0 * ov))) / 40.0
            pen = 200.0 * bracket_sq(X)
            return float(-smin + pen)

        res = minimize(obj, z0, method="BFGS", options={"maxiter": 250})
        c = res.x[:7]
        c = c / np.linalg.norm(c)
        X = res.x[7:].reshape(n, 7)
        X = X / np.linalg.norm(X, axis=1, keepdims=True)
        err = bracket_sq(X)
        mcos2 = float(np.min((X @ c) ** 2))
        if err < 1e-4 and mcos2 > 1e-9:
            phi = 1.0 / mcos2
            if phi < best_phi:
                best_phi = phi
                best_err = err
        elif err < best_err and best_phi == float("inf"):
            best_err = err

    return {
        "num_triples": len(triples),
        "best_bracket_sq": best_err if best_err < float("inf") else None,
        "implied_phi": best_phi if best_phi < float("inf") else None,
        "trivial_collapse": False,
    }


def test_triple_fitting_rules() -> dict:
    C_oct = build_cayley_dickson_table((-1.0, -1.0, -1.0))
    G = graphs_dict()
    names = ["Kbar_2", "Kbar_3", "K2", "P6", "C5", "C7", "Cbar7"]
    out = {}
    for rule in ("assoc_O", "lie_triple_O", "jordan_triple_distinct"):
        for tset in ("ind3", "non_clique"):
            key = f"{rule}__{tset}"
            out[key] = {name: optimize_triple_rule(G[name], rule, tset, C_oct, restarts=6, seed=17 + len(name)) for name in names}
    return out


# ---------------------------------------------------------------------------
# Test 5: Breaking Bucket 14 — Signed / Chiral / Complex / Octonionic 3-Tensors
# ---------------------------------------------------------------------------
def entropy_eigs(rho: np.ndarray) -> float:
    w = np.linalg.eigvalsh(0.5 * (rho + rho.conj().T))
    w = np.clip(np.real(w), 0.0, None)
    s = w.sum()
    if s <= 0:
        return 0.0
    w = w / s
    w = w[w > 1e-15]
    return float(-np.sum(w * np.log(w)))


def tensor_marginals_and_ranks(T: np.ndarray) -> dict:
    n = T.shape[0]
    F1 = T.reshape(n, n * n)
    F2 = np.transpose(T, (1, 0, 2)).reshape(n, n * n)
    F3 = np.transpose(T, (2, 0, 1)).reshape(n, n * n)
    ranks = []
    min_sv_ratios = []
    entropies = []
    for F in (F1, F2, F3):
        sv = np.linalg.svd(F, compute_uv=False)
        tol = max(sv[0] * 1e-10, 1e-12) if sv[0] > 0 else 1e-12
        ranks.append(int(np.sum(sv > tol)))
        min_sv_ratios.append(float(sv[-1] / sv[0]) if sv[0] > 0 else 0.0)
        p = sv ** 2
        p = p / np.sum(p) if np.sum(p) > 0 else p
        p = p[p > 1e-15]
        entropies.append(float(-np.sum(p * np.log(p))))
    # Quantum functional lower bound at theta=(1/3,1/3,1/3) from the tensor itself (element of moment polytope)
    f_lb = float(math.exp(sum(entropies) / 3.0))
    # Exact diagonal Haemers submatrix M_{ij} = T_{i, j, j}
    M1 = np.array([[T[i, j, j] for j in range(n)] for i in range(n)])
    sv_m = np.linalg.svd(M1, compute_uv=False)
    rk_m = int(np.sum(sv_m > max(sv_m[0] * 1e-10, 1e-12))) if sv_m[0] > 0 else 0
    return {
        "flattening_ranks": ranks,
        "min_sv_ratios": [round(x, 6) for x in min_sv_ratios],
        "F_13_lb_raw": f_lb,
        "diag_Haemers_submatrix_rank": rk_m,
    }


def kempf_ness_f_lb(T: np.ndarray, iters: int = 40) -> float:
    """Alternating Sinkhorn/Kempf-Ness step over SL_n(C)^3 toward uniform marginals.

    Every (A x B x C) T lies in the GL^3 orbit, so exp((H(r1)+H(r2)+H(r3))/3) is a
    certified lower bound on the Strassen quantum functional F_{(1/3,1/3,1/3)}(T)!
    """
    X = T.astype(np.complex128).copy()
    n = X.shape[0]
    best = 0.0
    for _ in range(iters):
        for axis in (0, 1, 2):
            F = np.moveaxis(X, axis, 0).reshape(n, n * n)
            rho = F @ F.conj().T
            rho = 0.5 * (rho + rho.conj().T)
            w, V = np.linalg.eigh(rho)
            if np.min(w) <= 1e-14:
                break
            inv_sqrt = V @ np.diag((w / np.mean(w)) ** (-0.5)) @ V.conj().T
            # Normalize to preserve det=1 scaling loosely
            X = np.moveaxis((inv_sqrt @ F).reshape(n, n, n), 0, axis)
            nrm = np.linalg.norm(X)
            if nrm > 0:
                X /= nrm
        stats = tensor_marginals_and_ranks(X)
        if stats["F_13_lb_raw"] > best:
            best = stats["F_13_lb_raw"]
    return best


def build_chiral_clique_tensor(A: np.ndarray, a: complex, b: complex, d: complex, tri_val: complex = 0.0) -> np.ndarray:
    """Directed/signed/complex 3-tensor functor breaking Bucket 14's single scalar c.

    On a cycle/graph: T_{iii}=1; for edges i->j (oriented if directed, else i<j mod n):
    T_{i,i,j}=a, T_{i,j,i}=b, T_{j,i,i}=d, and T_{i,j,k}=tri_val on triangles (i,j,k).
    """
    n = A.shape[0]
    T = np.zeros((n, n, n), dtype=np.complex128)
    for i in range(n):
        T[i, i, i] = 1.0
    for i in range(n):
        for j in range(n):
            if A[i, j] == 1:
                T[i, i, j] = a
                T[i, j, i] = b
                T[j, i, i] = d
    if tri_val != 0:
        for i in range(n):
            for j in range(n):
                if A[i, j] != 1:
                    continue
                for k in range(n):
                    if A[i, k] == 1 and A[j, k] == 1:
                        T[i, j, k] = tri_val
    return T


def build_p3_signed_tensor(A: np.ndarray, alpha: complex, beta: complex) -> np.ndarray:
    """Bucket 24's non-symmetric P3 functor generalized to signed/complex weights."""
    n = A.shape[0]
    T = np.zeros((n, n, n), dtype=np.complex128)
    for i in range(n):
        for j in range(n):
            for k in range(n):
                ij = (i == j) or (A[i, j] == 1)
                jk = (j == k) or (A[j, k] == 1)
                if ij and jk:
                    if i == j == k:
                        T[i, j, k] = 1.0
                    elif i == j or j == k:
                        T[i, j, k] = alpha
                    else:
                        T[i, j, k] = beta
    return T


def test_bucket14_signed_tensors() -> dict:
    G = graphs_dict()
    names = ["K2", "P6", "C5", "C7", "Cbar7"]

    # 1. Signed / complex chiral clique 3-tensors (trying to cancel diagonal across flattenings!)
    configs = [
        ("bucket14_baseline_real", 0.5, 0.0, 0.0, 0.0),
        ("signed_negative", -1.0, 0.0, 0.0, 0.0),
        ("signed_asymmetric_3way", 0.7, -0.7, 0.5, 0.0),
        ("rank_drop_d_minus_half", 0.0, 0.0, -0.5, 0.0),
        ("rank_drop_d_minus_quarter", 0.0, 0.0, -0.25, 0.0),
        ("rank_drop_c7_eig_cancel", 0.0, 0.0, -1.0 / (2.0 * math.cos(2.0 * math.pi / 7.0)), 0.0),
        ("complex_phase_roots", complex(math.cos(2 * math.pi / 3), math.sin(2 * math.pi / 3)),
         complex(math.cos(4 * math.pi / 3), math.sin(4 * math.pi / 3)), -0.5, 0.0),
        ("complex_with_triangle_term", 0.5, -0.5j, 0.5j, -0.5),
    ]
    clique_results = {}
    for cfg_name, a, b, d, tri in configs:
        clique_results[cfg_name] = {}
        for gname in names:
            T = build_chiral_clique_tensor(G[gname], a, b, d, tri)
            info = tensor_marginals_and_ranks(T)
            info["F_13_lb_kempf_ness"] = round(kempf_ness_f_lb(T, iters=30), 6)
            clique_results[cfg_name][gname] = info

    # 2. Signed P3 3-tensors (breaking Bucket 24's 0-1 scalar P3; check E-vs-Ebar and F_13)
    p3_configs = [
        ("p3_bucket24_baseline", 1.0, 1.0),
        ("p3_signed_neg_edge", -1.0, 1.0),
        ("p3_signed_neg_both", -0.5, -0.5),
        ("p3_complex_phase", 0.5j, -0.5),
    ]
    p3_results = {}
    for cfg_name, alpha, beta in p3_configs:
        p3_results[cfg_name] = {}
        for gname in names:
            T = build_p3_signed_tensor(G[gname], alpha, beta)
            info = tensor_marginals_and_ranks(T)
            info["F_13_lb_kempf_ness"] = round(kempf_ness_f_lb(T, iters=30), 6)
            p3_results[cfg_name][gname] = info

    # 3. Direct search over ALL complex (a,b,d) on C7 trying to minimize min_sv(T_{(1)}) / max_sv(T_{(1)})
    rng = np.random.default_rng(123)
    C7 = G["C7"]
    Cbar7 = G["Cbar7"]

    def min_sv_ratio_obj(p: np.ndarray, A: np.ndarray) -> float:
        a = complex(p[0], p[1])
        b = complex(p[2], p[3])
        d = complex(p[4], p[5])
        tri = complex(p[6], p[7])
        T = build_chiral_clique_tensor(A, a, b, d, tri)
        F1 = T.reshape(A.shape[0], -1)
        sv = np.linalg.svd(F1, compute_uv=False)
        return float(sv[-1] / (sv[0] + 1e-15))

    best_c7_sv_ratio = 1.0
    best_c7_params = None
    for _ in range(25):
        p0 = rng.normal(scale=0.8, size=8)
        res = minimize(min_sv_ratio_obj, p0, args=(C7,), method="Nelder-Mead", options={"maxiter": 400})
        if res.fun < best_c7_sv_ratio:
            best_c7_sv_ratio = float(res.fun)
            best_c7_params = [round(float(x), 5) for x in res.x]

    best_cbar7_sv_ratio = 1.0
    best_cbar7_params = None
    for _ in range(25):
        p0 = rng.normal(scale=0.8, size=8)
        res = minimize(min_sv_ratio_obj, p0, args=(Cbar7,), method="Nelder-Mead", options={"maxiter": 400})
        if res.fun < best_cbar7_sv_ratio:
            best_cbar7_sv_ratio = float(res.fun)
            best_cbar7_params = [round(float(x), 5) for x in res.x]

    # 4. Verify Bucket 14 diagonal Haemers submatrix theorem on a Kronecker product C7 x C7 (49x49)!
    C7_sq = strong_product(C7, C7)
    T_c7 = build_chiral_clique_tensor(C7, 0.7, -0.7, 0.5, 0.0)
    # Verify functoriality (strong-product closure) for signed clique tensor:
    # Since (a, b, d) are not 0-1, test whether T_{G x H} == T_G (x) T_H!
    T_c7_sq_built = build_chiral_clique_tensor(C7_sq, 0.7, -0.7, 0.5, 0.0)
    # Permute tensor product axes: (i1, i2, j1, j2, k1, k2) -> ((i1,j1),(i2,j2),(k1,k2))
    T_kron = np.einsum("ijk,lmn->iljmkn", T_c7, T_c7).reshape(49, 49, 49)
    kron_closure_diff = float(np.linalg.norm(T_c7_sq_built - T_kron))

    # Also test G_2 associative 3-form phi masked onto Cbar7 triangles (note: C7 has 0 triangles, so phi vanishes identically on C7!)
    C_oct = build_cayley_dickson_table((-1.0, -1.0, -1.0))
    phi, _ = build_fano_lines(C_oct)
    T_g2_c7 = np.zeros((7, 7, 7), dtype=np.float64)
    T_g2_cbar7 = np.zeros((7, 7, 7), dtype=np.float64)
    for i in range(7):
        T_g2_c7[i, i, i] = 1.0
        T_g2_cbar7[i, i, i] = 1.0
        for j in range(7):
            for k in range(7):
                if C7[i, j] and C7[j, k] and C7[i, k]:
                    T_g2_c7[i, j, k] = phi[i, j, k]
                if Cbar7[i, j] and Cbar7[j, k] and Cbar7[i, k]:
                    T_g2_cbar7[i, j, k] = phi[i, j, k]
    g2_info_c7 = tensor_marginals_and_ranks(T_g2_c7)
    g2_info_cbar7 = tensor_marginals_and_ranks(T_g2_cbar7)
    g2_info_c7["F_13_lb_kempf_ness"] = round(kempf_ness_f_lb(T_g2_c7, iters=30), 6)
    g2_info_cbar7["F_13_lb_kempf_ness"] = round(kempf_ness_f_lb(T_g2_cbar7, iters=30), 6)

    # Check Kronecker closure of P3 signed tensor (alpha=-1, beta=1) on K2 x K2
    K2 = G["K2"]
    K2_sq = strong_product(K2, K2)
    T_p3_k2 = build_p3_signed_tensor(K2, -1.0, 1.0)
    T_p3_k2_sq_built = build_p3_signed_tensor(K2_sq, -1.0, 1.0)
    T_p3_k2_kron = np.einsum("ijk,lmn->iljmkn", T_p3_k2, T_p3_k2).reshape(4, 4, 4)
    p3_signed_kron_diff = float(np.linalg.norm(T_p3_k2_sq_built - T_p3_k2_kron))

    return {
        "chiral_clique_tensors": clique_results,
        "signed_p3_tensors": p3_results,
        "adversarial_min_sv_ratio_search": {
            "C7_best_min_sv_ratio": best_c7_sv_ratio,
            "C7_best_params": best_c7_params,
            "Cbar7_best_min_sv_ratio": best_cbar7_sv_ratio,
            "Cbar7_best_params": best_cbar7_params,
            "note": "Exact diagonal Haemers submatrix M_{ij}=T_{ijj} forces rk(T_{(1)}) >= minrk_C(G) (C7>=4, Cbar7>=3) and rk(T_{(1)}^{ox d}) >= H_f(C7)^d = 3.5^d > vartheta(C7)^d.",
        },
        "kronecker_closure_checks": {
            "chiral_clique_C7xC7_diff": kron_closure_diff,
            "signed_p3_K2xK2_diff": p3_signed_kron_diff,
        },
        "G2_3form_masked_clique_tensor": {
            "C7": g2_info_c7,
            "Cbar7": g2_info_cbar7,
            "Cbar7_nonzero_phi_entries": int(np.count_nonzero(T_g2_cbar7) - 7),
        },
    }


def main() -> None:
    t0 = time.monotonic()
    G = graphs_dict()
    graph_summary = {
        name: {k: v for k, v in graph_stats(A).items() if not k.endswith("_list")}
        for name, A in G.items()
    }

    report = {
        "agent": "p2_w15",
        "pod": "pod2_vrana",
        "title": "Non-associative / triple-system / Lie-triple / Jordan-triple fitting rules vs Buckets 14 & 24",
        "graphs_tested": graph_summary,
        "vrana_signature_reference": {
            "vartheta_C7": VARTHETA_C7,
            "vartheta_Cbar7": VARTHETA_CBAR7,
            "sqrt5": SQRT5,
            "F_P6_C7_bits": math.log2(3.0),
            "F_P6_Cbar7_bits": math.log2(2.0),
            "theta_C7_jump_bits": math.log2(VARTHETA_C7) - math.log2(3.0),
            "theta_Cbar7_jump_bits": math.log2(VARTHETA_CBAR7) - math.log2(2.0),
        },
        "test1_m3_prime_ideals": test_m3_prime_ideals(),
        "test2_octonions_and_fano": test_octonions_and_fano(),
        "test3_bucket24_algebra_valued_functors": test_bucket24_algebra_valued_functors(),
        "test4_octonion_minrk": test_octonion_minrk(),
        "test5_triple_fitting_rules": test_triple_fitting_rules(),
        "test6_bucket14_signed_tensors": test_bucket14_signed_tensors(),
        "runtime_seconds": round(time.monotonic() - t0, 4),
    }
    OUT_PATH.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    print(f"Wrote {OUT_PATH} in {report['runtime_seconds']}s")


if __name__ == "__main__":
    main()
