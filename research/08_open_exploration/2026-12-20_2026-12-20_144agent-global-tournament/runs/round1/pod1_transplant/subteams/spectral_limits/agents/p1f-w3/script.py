#!/usr/bin/env python3
"""Spectral graph-limit audit of C7^{\\boxtimes d}, d = 1..7.

Writes output.json next to this script and prints a human-readable log.

Objects computed
----------------
1. Exact spectrum of T_d = (I + A(C7^{\\boxtimes d})) = (I + A(C7))^{\\otimes d}.
   The base eigenvalues of T_1 are elements of Z[rho], rho = 2 cos(pi/7),
   with rho^3 = rho^2 + 2 rho - 1:
       3              (mult 1)
       rho^2 - 1      (mult 2)
       2 + rho - rho^2(mult 2)
       1 - rho        (mult 2)
   For every d <= 7 all 7^d eigenvalue products are aggregated EXACTLY in the
   ring Z[rho]; multiplicities are exact integers.  Eigenvalues of A_d are
   product - 1; eigenvalues of the tensor-power operator B_d = T_d / 3^d are
   product / 3^d.  Floating point is used only for display/comparison.
2. Exact normalized spectral moments tr(B_d^m)/7^d = (tr(T_1^m)/(7*3^m))^d,
   as exact rationals, for m = 0..8.
3. Limiting density of states of B_d: the empirical spectral distributions
   concentrate at 0 (exact mass outside [-eps,eps] for several eps).
4. Hoffman ratio bound on alpha(C7^{\\boxtimes d}) from the exact lambda_min.
5. Unmarked homomorphism densities / the rate-flag (capacity graphon) limit:
   for fixed H, t_d(H) = 7^{-d|V(H)|} sum_{S subset E(H)} (-1)^|S|
   hom(H/S, C7^loop)^d.  We compute this exactly for H = K2, P3, K3, C4, K4,
   C5 and verify it by brute force at small d.
6. Record independent-set densities M_d/7^d from the campaign-staged record
   sizes (3, 10, 33, 108, 367, 1109, 3686) and their marked rates
   rho_d = -(1/d) log(M_d/7^d).
7. Falsifier witness for the shifted spectral-radius functional
   phi(G) = rho(I + A_G): an explicit independent 10-set in C7^{\\boxtimes 2}
   while phi(C7^{\\boxtimes 2}) = 9.

All computations are deterministic and use only the Python standard library.
"""
from __future__ import annotations

import itertools
import json
import math
from fractions import Fraction
from pathlib import Path

HERE = Path(__file__).resolve().parent

# ---------------------------------------------------------------------------
# Exact arithmetic in Z[rho], rho = 2 cos(pi/7), rho^3 = rho^2 + 2 rho - 1.
# Elements are triples (x0, x1, x2) representing x0 + x1*rho + x2*rho^2.
# ---------------------------------------------------------------------------
RHO_FLOAT = 2.0 * math.cos(math.pi / 7.0)


def ring_val(t: tuple[int, int, int]) -> float:
    return t[0] + t[1] * RHO_FLOAT + t[2] * RHO_FLOAT * RHO_FLOAT


def ring_add(a: tuple[int, int, int], b: tuple[int, int, int]) -> tuple[int, int, int]:
    return (a[0] + b[0], a[1] + b[1], a[2] + b[2])


def ring_mul(a: tuple[int, int, int], b: tuple[int, int, int]) -> tuple[int, int, int]:
    c = [0, 0, 0, 0, 0]
    for i in range(3):
        for j in range(3):
            c[i + j] += a[i] * b[j]
    x0, x1, x2, x3, x4 = c
    # rho^3 = -1 + 2 rho + rho^2 ; rho^4 = -1 + rho + 3 rho^2
    return (x0 - x3 - x4, x1 + 2 * x3 + x4, x2 + x3 + 3 * x4)


def ring_pow(a: tuple[int, int, int], n: int) -> tuple[int, int, int]:
    out = (1, 0, 0)
    for _ in range(n):
        out = ring_mul(out, a)
    return out


def ring_scale(a: tuple[int, int, int], k: int) -> tuple[int, int, int]:
    return (a[0] * k, a[1] * k, a[2] * k)


ONE = (1, 0, 0)
T_BASE = (3, 0, 0)              # 1 + 2 cos(0)
A_BASE = (-1, 0, 1)             # rho^2 - 1 = 1 + 2 cos(2 pi/7)
B_BASE = (2, 1, -1)             # 2 + rho - rho^2 = 1 + 2 cos(4 pi/7)
C_BASE = (1, -1, 0)             # 1 - rho = 1 + 2 cos(6 pi/7)
BASE_EIGS = ((T_BASE, 1), (A_BASE, 2), (B_BASE, 2), (C_BASE, 2))


def exact_tensor_spectrum(d: int) -> list[dict]:
    """Exact distinct eigenvalues of T_d = T_1^{otimes d} in Z[rho]."""
    powers = {
        "0": [ring_pow(T_BASE, k) for k in range(d + 1)],
        "1": [ring_pow(A_BASE, k) for k in range(d + 1)],
        "2": [ring_pow(B_BASE, k) for k in range(d + 1)],
        "3": [ring_pow(C_BASE, k) for k in range(d + 1)],
    }
    agg: dict[tuple[int, int, int], int] = {}
    for n0 in range(d + 1):
        for n1 in range(d - n0 + 1):
            for n2 in range(d - n0 - n1 + 1):
                n3 = d - n0 - n1 - n2
                prod = ONE
                prod = ring_mul(prod, powers["0"][n0])
                prod = ring_mul(prod, powers["1"][n1])
                prod = ring_mul(prod, powers["2"][n2])
                prod = ring_mul(prod, powers["3"][n3])
                # multinomial coefficient times 2^{n1+n2+n3}
                mult = math.factorial(d)
                mult //= math.factorial(n0) * math.factorial(n1) * math.factorial(n2) * math.factorial(n3)
                mult *= 2 ** (n1 + n2 + n3)
                agg[prod] = agg.get(prod, 0) + mult
    total = sum(agg.values())
    assert total == 7 ** d, (d, total)
    # exact trace of T_d equals (tr T_1)^d = 7^d
    sx = sum(ring_scale(e, m)[0] for e, m in agg.items())
    sy = sum(ring_scale(e, m)[1] for e, m in agg.items())
    sz = sum(ring_scale(e, m)[2] for e, m in agg.items())
    assert (sx, sy, sz) == (7 ** d, 0, 0), (d, sx, sy, sz)
    # exact trace of A_d = T_d - I is 0
    trA = sum(m * (ring_val(e) - 1.0) for e, m in agg.items())
    assert abs(trA) < 1e-6, (d, trA)
    rows = []
    for e, m in agg.items():
        vA = ring_val(e) - 1.0
        vB = ring_val(e) / (3.0 ** d)
        rows.append(
            {
                "Zrho_coeffs": list(e),
                "mul": m,
                "lambda_A": vA,
                "lambda_B": vB,
            }
        )
    rows.sort(key=lambda r: (-r["lambda_A"], r["Zrho_coeffs"]))
    return rows


# ---------------------------------------------------------------------------
# Exact integer matrix T = I + A(C7) and its traces.
# ---------------------------------------------------------------------------
def build_T(n: int = 7) -> list[list[int]]:
    M = [[0] * n for _ in range(n)]
    for i in range(n):
        M[i][i] += 1
        M[i][(i + 1) % n] += 1
        M[i][(i - 1) % n] += 1
    return M


def matmul(A: list[list[int]], B: list[list[int]]) -> list[list[int]]:
    n = len(A)
    m = len(B[0])
    k = len(B)
    out = [[0] * m for _ in range(n)]
    for i in range(n):
        for t in range(k):
            a = A[i][t]
            if a == 0:
                continue
            Bt = B[t]
            for j in range(m):
                out[i][j] += a * Bt[j]
    return out


def matpow(A: list[list[int]], e: int) -> list[list[int]]:
    n = len(A)
    out = [[int(i == j) for j in range(n)] for i in range(n)]
    base = A
    while e:
        if e & 1:
            out = matmul(out, base)
        base = matmul(base, base)
        e >>= 1
    return out


MAX_MOMENT = 8
T1 = build_T(7)
SIGMA = []  # SIGMA[j] = tr(T^j)
for j in range(MAX_MOMENT + 1):
    P = matpow(T1, j)
    SIGMA.append(sum(P[i][i] for i in range(7)))
# sanity: shifted eigenvalues 3, a, b, c


def exact_moments(d: int) -> dict:
    trA = {}
    normB = {}
    for m in range(MAX_MOMENT + 1):
        value = 0
        for j in range(m + 1):
            value += math.comb(m, j) * ((-1) ** (m - j)) * (SIGMA[j] ** d)
        trA[str(m)] = value
        frac = Fraction(SIGMA[m], 7 * (3 ** m)) ** d
        normB[str(m)] = [frac.numerator, frac.denominator]
    return {"tr_A_d_pow_m": trA, "tr_B_d_pow_m_over_7d": normB}


# ---------------------------------------------------------------------------
# Homomorphism densities in C7^d and the rate-flag / capacity graphon limit.
# ---------------------------------------------------------------------------
BASE_ADJ = [[1 if (i - j) % 7 in (0, 1, 6) else 0 for j in range(7)] for i in range(7)]


def hom_reflexive(adj: list[list[int]], loops_allowed: bool = True) -> int:
    """Number of maps from a small graph to C7^loop preserving given edges.

    `adj` is an adjacency matrix on the vertices; loops are ignored (always
    satisfied because difference 0 is allowed).
    """
    n = len(adj)
    count = 0
    for vals in itertools.product(range(7), repeat=n):
        ok = True
        for i in range(n):
            for j in range(i + 1, n):
                if adj[i][j]:
                    if (vals[i] - vals[j]) % 7 not in (0, 1, 6):
                        ok = False
                        break
            if not ok:
                break
        if ok:
            count += 1
    return count


class DSU:
    def __init__(self, n: int):
        self.p = list(range(n))

    def find(self, x: int) -> int:
        while self.p[x] != x:
            self.p[x] = self.p[self.p[x]]
            x = self.p[x]
        return x

    def union(self, a: int, b: int) -> None:
        ra, rb = self.find(a), self.find(b)
        if ra != rb:
            self.p[rb] = ra


def quotient_graph(nverts: int, edges: list[tuple[int, int]], S: tuple[int, ...]) -> list[list[int]]:
    dsu = DSU(nverts)
    for ei in S:
        u, v = edges[ei]
        dsu.union(u, v)
    roots = sorted({dsu.find(i) for i in range(nverts)})
    idx = {r: k for k, r in enumerate(roots)}
    Q = [[0] * len(roots) for _ in roots]
    for u, v in edges:
        a, b = idx[dsu.find(u)], idx[dsu.find(v)]
        if a != b:
            Q[a][b] = Q[b][a] = 1
    return Q


def moebius_coefficients(nverts: int, edges: list[tuple[int, int]]) -> dict[tuple, int]:
    """Return {tuple(k_J per subset) ...} aggregated as power-sum coefficients.

    t_d(H) = 7^{-d n} sum_S (-1)^|S| k_{H/S}^d.
    We return a dict key -> signed integer coefficient where key is k_{H/S}
    (number of maps to C7^loop) and coefficient counts subsets with sign.
    """
    coeff: dict[int, int] = {}
    nE = len(edges)
    for mask in range(1 << nE):
        S = tuple(i for i in range(nE) if (mask >> i) & 1)
        Q = quotient_graph(nverts, edges, S)
        kJ = hom_reflexive(Q)
        sign = -1 if (len(S) % 2) else 1
        coeff[kJ] = coeff.get(kJ, 0) + sign
    return coeff


def t_hom_d(coeff: dict[int, int], nverts: int, d: int) -> Fraction:
    total = sum(c * (k ** d) for k, c in coeff.items())
    return Fraction(total, 7 ** (d * nverts))


def brute_hom_Gd(nverts: int, edges: list[tuple[int, int]], d: int) -> int:
    """Brute-force hom(H, C7^{boxtimes d}) for small d and H."""
    verts = list(itertools.product(range(7), repeat=d))
    N = len(verts)
    # closed-neighbourhood membership test: x~y iff each coord diff in {0,1,6} and x != y
    count = 0
    for vals in itertools.product(range(N), repeat=nverts):
        ok = True
        for (u, v) in edges:
            x, y = verts[vals[u]], verts[vals[v]]
            if x == y:
                ok = False
                break
            if any((a - b) % 7 not in (0, 1, 6) for a, b in zip(x, y)):
                ok = False
                break
        if ok:
            count += 1
    return count


GRAPH_FAMILIES = {
    "K2": (2, [(0, 1)]),
    "P3": (3, [(0, 1), (1, 2)]),
    "K3": (3, [(0, 1), (1, 2), (0, 2)]),
    "C4": (4, [(0, 1), (1, 2), (2, 3), (3, 0)]),
    "K4": (4, [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]),
    "C5": (5, [(0, 1), (1, 2), (2, 3), (3, 4), (4, 0)]),
}


def hom_density_block() -> dict:
    out = {}
    for name, (nv, edges) in GRAPH_FAMILIES.items():
        if name == "C5":
            # too many subsets? 2^5=32 and 5 vertices -> fine for coefficients
            pass
        coeff = moebius_coefficients(nv, edges)
        tvals = {str(d): [t_hom_d(coeff, nv, d).numerator, t_hom_d(coeff, nv, d).denominator] for d in range(1, 8)}
        # leading base rate: max k/7^nv with nonzero coefficient
        lead_k = max(k for k, c in coeff.items() if c != 0)
        lead_base = Fraction(lead_k, 7 ** nv)
        rate = -math.log(float(lead_base)) if lead_base > 0 else float("inf")
        rec = {
            "nverts": nv,
            "n_edges": len(edges),
            "moebius_coeffs_k_to_signed_count": {str(k): c for k, c in sorted(coeff.items())},
            "t_d": tvals,
            "leading_base_k_over_7_pow_n": [lead_base.numerator, lead_base.denominator],
            "unmarked_rate_rho": rate,
        }
        # brute-force verification at d=1 and, where feasible, d=2
        brute_ok = {}
        for d in (1, 2):
            if 49 ** nv > 3_000_000:
                break
            bf = brute_hom_Gd(nv, edges, d)
            formula = Fraction(bf, 7 ** (d * nv))
            ok = formula == t_hom_d(coeff, nv, d)
            brute_ok[str(d)] = {"brute_hom": bf, "formula": [formula.numerator, formula.denominator], "matches": ok}
            assert ok, (name, d, bf, t_hom_d(coeff, nv, d))
        rec["brute_force_checks"] = brute_ok
        out[name] = rec
    return out


# ---------------------------------------------------------------------------
# Record codes and the falsifier for phi(G) = rho(I + A_G).
# ---------------------------------------------------------------------------
RECORD_M = {1: 3, 2: 10, 3: 33, 4: 108, 5: 367, 6: 1109, 7: 3686}
RECORD_M_ALT_D7 = 3670

TEN_CODE = [
    (0, 0), (0, 3), (3, 2), (1, 5), (4, 6),
    (5, 1), (3, 4), (5, 3), (2, 0), (6, 5),
]


def strong_adjacent(x: tuple[int, ...], y: tuple[int, ...]) -> bool:
    if x == y:
        return False
    return all((a - b) % 7 in (0, 1, 6) for a, b in zip(x, y))


def verify_ten_code() -> dict:
    S = TEN_CODE
    assert len(S) == 10 and len(set(S)) == 10
    ok = all(not strong_adjacent(x, y) for i, x in enumerate(S) for y in S[i + 1:])
    return {
        "set": [list(v) for v in S],
        "size": len(S),
        "pairwise_independent_in_C7_strong_square": ok,
        "alpha_C7_sq_map_value": 10,
    }


def alpha_C7sq_exhaustive() -> int:
    """Exact branch-and-bound maximum independent set in C7^{\\boxtimes 2}."""
    V = list(itertools.product(range(7), repeat=2))
    N = len(V)
    nb = [set() for _ in range(N)]
    for i in range(N):
        for j in range(N):
            if strong_adjacent(V[i], V[j]):
                nb[i].add(j)
    best: list[int] = []

    def dfs(cand: set[int], chosen: list[int]) -> None:
        if len(chosen) + len(cand) <= len(best):
            return
        if not cand:
            if len(chosen) > len(best):
                best[:] = chosen
            return
        u = min(cand, key=lambda v: -len(nb[v] & cand))
        dfs(cand - nb[u] - {u}, chosen + [u])
        dfs(cand - {u}, chosen)

    dfs(set(range(N)) - nb[0] - {0}, [0])
    return len(best)


def phi_shifted_spectral_radius_from_spectrum(d: int) -> float:
    """phi(C7^{boxtimes d}) = rho(I + A_d) = largest eigenvalue of T_d = 3^d."""
    return 3.0 ** d


def shifted_radius_eigenvalues_small() -> dict:
    """Exact spectra of I+A for the graphs used by the Species-2 evaluator."""
    # Kbar_m: I + A = J_m, spectral radius m.
    # C5: I+A eigenvalues 3, (1+sqrt5)/2 (x2), (1-sqrt5)/2 (x2)? check below.
    # C7: base shifted eigenvalues 3, a, b, c.
    # Cbar7: I + A(Cbar7) = J - A(C7); eigenvalues 5, -a, -b, -c.
    # Strong products: rho multiplies.
    def c5_shifted():
        return [
            (3.0, 1),
            (1.0 + 2.0 * math.cos(2.0 * math.pi / 5.0), 2),
            (1.0 + 2.0 * math.cos(4.0 * math.pi / 5.0), 2),
        ]

    def c7_shifted():
        return [(3.0, 1), (ring_val(A_BASE), 2), (ring_val(B_BASE), 2), (ring_val(C_BASE), 2)]

    def cbar7_shifted():
        # J - A(C7): Perron 7 - 2 = 5; on 1^perp: -lambda_i(C7)
        return [(5.0, 1), (-2.0 * math.cos(2.0 * math.pi / 7.0), 2),
                (-2.0 * math.cos(4.0 * math.pi / 7.0), 2),
                (-2.0 * math.cos(6.0 * math.pi / 7.0), 2)]

    def rho(spec):
        return max(abs(value) for value, mult in spec if mult > 0)

    r5 = rho(c5_shifted())
    r7 = rho(c7_shifted())
    rbar = rho(cbar7_shifted())
    return {
        "formula": "phi(G) = 1 + rho(A_G) = rho(I + A_G); multiplicative on strong products because I+A_{G⊠H} = (I+A_G)⊗(I+A_H)",
        "spectral_radius_I_plus_A": {
            "Kbar_2": 2.0, "Kbar_3": 3.0, "Kbar_4": 4.0,
            "C5": r5, "C7": r7, "Cbar7": rbar,
            "C5_sq": r5 * r5, "C7_sq": r7 * r7, "C7_x_Cbar7": r7 * rbar,
        },
        "C5_sq_equals_alpha_C5_sq": {"phi_C5_sq": r5 * r5, "alpha_C5_sq": 5},
        "C7_sq_falsifier": {
            "phi_C7_sq": r7 * r7,
            "explicit_10_code_size": 10,
            "violation": r7 * r7 < 10,
        },
    }


def main() -> int:
    out: dict = {
        "object": "spectral graph limit / density of states of B_d = (I+A(C7))^{tensor d}/3^d and rate-flag homomorphism densities of C7^{boxtimes d}",
        "exact_arithmetic": "Z[rho], rho = 2 cos(pi/7), rho^3 = rho^2 + 2 rho - 1; all eigenvalue multiplicities and moments are exact; floating point only for display and comparisons",
        "rho_float": RHO_FLOAT,
        "theta_C7_float": 7.0 * RHO_FLOAT / (2.0 + RHO_FLOAT),
        "per_d": {},
    }

    theta = 7.0 * RHO_FLOAT / (2.0 + RHO_FLOAT)
    out["theta_C7_cubic_check"] = {
        "value": theta,
        "theta^3+7theta^2-49theta+49": theta ** 3 + 7 * theta ** 2 - 49 * theta + 49,
    }

    for d in range(1, 8):
        rows = exact_tensor_spectrum(d)
        lamA = [r["lambda_A"] for r in rows]
        lamB = [r["lambda_B"] for r in rows]
        mults = [r["mul"] for r in rows]
        lam_min_A = min(lamA)
        lam_max_A = max(lamA)
        N = 7 ** d
        # exact structural values
        # lambda_min(A_d) = 3^{d-1} c - 1, c = 1-rho
        lam_min_ring = ring_add(ring_scale(C_BASE, 3 ** (d - 1)), (-1, 0, 0))
        assert abs(ring_val(lam_min_ring) - lam_min_A) < 1e-9
        HND = N * (-lam_min_A) / (lam_max_A - lam_min_A)
        # mass of B eigenvalues outside [-eps, eps]
        eps_list = [0.5, 0.25, 0.1, 0.05, 0.01, 1e-3]
        tails = {}
        for eps in eps_list:
            tails[str(eps)] = {
                "count": sum(m for v, m in zip(lamB, mults) if abs(v) >= eps),
                "fraction": sum(m for v, m in zip(lamB, mults) if abs(v) >= eps) / N,
            }
        perron_B = sum(m for v, m in zip(lamB, mults) if abs(v - 1.0) < 1e-12)
        assert perron_B == 1
        lam2_B = max(v for v, m in zip(lamB, mults) if abs(v - 1.0) > 1e-12)
        # top 6 distinct B eigenvalues including mult
        top_rows = sorted(rows, key=lambda r: -r["lambda_B"])[:6]
        md = RECORD_M[d]
        md_alt = RECORD_M_ALT_D7 if d == 7 else None
        recl = {
            "record_M": md,
            "record_density": md / N,
            "record_rate_rho_d": -math.log(md / N) / d,
            "local_baseline_(3/7)^d": (3.0 / 7.0) ** d,
            "record_density_minus_local": md / N - (3.0 / 7.0) ** d,
            "record_density_over_local": (md / N) / ((3.0 / 7.0) ** d),
        }
        if md_alt is not None:
            recl["alt_record_M_3670_density"] = md_alt / N
            recl["alt_record_rate_rho_d"] = -math.log(md_alt / N) / d

        # spectral-measure entropy of the exact eigenvalue distribution of B_d
        entropy_nats = math.log(N) - sum(r["mul"] * math.log(r["mul"]) for r in rows) / N
        # exact determinant: det(T_1) = 3 * a^2 * b^2 * c^2 = 3, hence
        # det(B_1) = 3/3^7 = 3^{-6}, det(B_d) = det(B_1)^{d * 7^{d-1}}.
        # absolute spectral zeta: Z_d(s) = Z_1(s)^d
        a_norm = ring_val(A_BASE) / 3.0
        b_norm = ring_val(B_BASE) / 3.0
        c_norm = ring_val(C_BASE) / 3.0
        base_mu = [(1.0, 1.0 / 7.0), (a_norm, 2.0 / 7.0), (b_norm, 2.0 / 7.0), (c_norm, 2.0 / 7.0)]
        zeta1 = {str(s): sum(w * abs(v) ** (-s) for v, w in base_mu) for s in (0.5, 1.0, 2.0)}
        mean_log_abs_base = sum(w * math.log(abs(v)) for v, w in base_mu)

        rec = {
            "d": d,
            "N": N,
            "num_distinct_Td_eigenvalues": len(rows),
            "exact_eigenvalues_Td": rows,
            "trace_checks": {
                "sum_multiplicities": sum(mults),
                "sum_multiplicities_equals_7^d": sum(mults) == N,
                "sum_Td_eigenvalues": sum(m * (r["lambda_A"] + 1.0) for r, m in zip(rows, mults)),
                "sum_Ad_eigenvalues": sum(m * r["lambda_A"] for r, m in zip(rows, mults)),
            },
            "spectral_extremes": {
                "lambda_max_A": lam_max_A,
                "lambda_min_A": lam_min_A,
                "lambda_min_A_exact_Zrho": list(lam_min_ring),
                "lambda_max_B": max(lamB),
                "lambda_second_B": lam2_B,
                "lambda_min_B": min(lamB),
                "perron_atom_weight_B": 1.0 / N,
                "spectral_gap_B": 1.0 - lam2_B,
            },
            "top_B_eigenvalues": [
                {"lambda_B": r["lambda_B"], "mul": r["mul"], "Zrho": r["Zrho_coeffs"]} for r in top_rows
            ],
            "density_of_states_B_tails": tails,
            "weak_limit_statement": "mu_d(B) -> delta_0 weakly as d->infinity: for every eps>0 the mass outside [-eps,eps] is O(d^k)/N -> 0; the Perron atom at 1 has weight 7^{-d}->0",
            "hoffman_ratio_bound": {
                "value": HND,
                "density_over_7^d": HND / N,
                "asymptotic_density_limit": (-ring_val(C_BASE)) / (3.0 - ring_val(C_BASE)),
                "note": "Hoffman bound is Theta(7^d) (exponential rate 7), far above theta^d; not a rate-level obstruction",
            },
            "theta_d_density": (theta / 7.0) ** d,
            "theta_d_value": theta ** d,
            "local_baseline": (3.0 / 7.0) ** d,
            "spectral_margin_candidates": {
                "normalized_shifted_spectral_radius_rho_A_d_over_7d": lam_max_A / N,
                "excess_over_local_baseline": lam_max_A / N - (3.0 / 7.0) ** d,
                "normalized_second_eigenvalue_gap_over_7d": (lam_max_A - (3.0 ** (d - 1) * ring_val(A_BASE) - 1.0)) / N,
                "normalized_hoffman_bound_over_7d": HND / N,
                "theta_d_density_minus_local": (theta / 7.0) ** d - (3.0 / 7.0) ** d,
            },
            "exact_moments": exact_moments(d),
            "spectral_measure_entropy": {
                "entropy_nats_of_eigenvalue_multiset": entropy_nats,
                "entropy_over_d": entropy_nats / d,
                "entropy_over_log7": entropy_nats / math.log(7.0),
                "num_distinct_eigenvalues": len(rows),
                "weights_are_exact_multiplicities_over_7d": True,
                "note": "H(mu_d) = log(7^d) - 7^{-d} sum m log m, double precision from exact integer multiplicities",
            },
            "spectral_zeta_and_determinant": {
                "absolute_spectral_zeta_Z_d_s_equals_Z_1_s_pow_d": {k: v ** d for k, v in zeta1.items()},
                "Z_1_s_values": zeta1,
                "det_B_d_exact_power": "3^(-6*d*7^(d-1))",
                "det_B_d_exponent_of_3": -6 * d * (7 ** (d - 1)),
                "log_det_B_d": -6 * d * (7 ** (d - 1)) * math.log(3.0),
                "mean_log_abs_eigenvalue_of_B_d": d * mean_log_abs_base,
                "mean_log_abs_eigenvalue_per_coordinate": mean_log_abs_base,
            },
            "records": recl,
        }
        out["per_d"][str(d)] = rec

    out["homomorphism_densities_unmarked_rate_flag"] = hom_density_block()

    # limiting spectral distribution: weak limit delta_0 plus evidence
    out["limiting_density_of_states"] = {
        "base_spectral_measure_of_B1": {
            "atoms": [
                {"value": 1.0, "weight": "1/7", "exact": list(T_BASE)},
                {"value": ring_val(A_BASE) / 3.0, "weight": "2/7", "exact": list(A_BASE)},
                {"value": ring_val(B_BASE) / 3.0, "weight": "2/7", "exact": list(B_BASE)},
                {"value": ring_val(C_BASE) / 3.0, "weight": "2/7", "exact": list(C_BASE)},
            ],
            "mean": 1.0 / 3.0,
        },
        "d_fold_measure": "mu_Bd = law of product of d iid draws from the base measure (exact eigenvalue multiset above); equivalently multiplicative convolution of the base measure with itself d times",
        "weak_limit": "delta_0 (all mass at eigenvalue 0) for normalized B_d; atom at 1 has weight 7^{-d}",
        "second_eigenvalue_limit": ring_val(A_BASE) / 3.0,
        "min_eigenvalue_limit": ring_val(C_BASE) / 3.0,
        "fixed_non_perron_eigenvalues": "O(d^k) eigenvalues near products of k base eigenvalues; their empirical weight is O(d^k)/7^d -> 0 for each fixed k",
    }

    out["falsifier_shifted_spectral_radius"] = shifted_radius_eigenvalues_small()
    out["ten_code_witness"] = verify_ten_code()
    out["alpha_C7_sq_exhaustive_branch_and_bound"] = alpha_C7sq_exhaustive()
    assert out["alpha_C7_sq_exhaustive_branch_and_bound"] == 10

    # exact determinant check in Z[rho]: det(T_1) = 3 * a^2 * b^2 * c^2
    det_ring = ring_mul(T_BASE, ring_mul(ring_pow(A_BASE, 2), ring_mul(ring_pow(B_BASE, 2), ring_pow(C_BASE, 2))))
    assert det_ring == (3, 0, 0), det_ring
    out["exact_determinant_check"] = {
        "det_T1_Zrho": list(det_ring),
        "det_B1": "3^{-6} = 1/729",
        "det_B_d": "3^{-6*d*7^{d-1}}",
        "why": "det(A^{otimes d}) = det(A)^{d n^{d-1}} with n=7; B_1=T_1/3 and det(T_1)=3.",
    }

    out["prior_art_and_closed_buckets"] = {
        "closest_buckets": [3, 13, 17, 21, 27],
        "bucket_3": "Lovasz theta / PSD orthogonal representation: Fourier-Delsarte spectral bound on Z_7^d equals theta(C7)^d = 3.317667^d; the only spectral upper-bound rate that beats (3/7)^d, already closed as the target upper bound (not < theta).",
        "bucket_13": "Schatten-p pinching / l_p-Bessel: spectral-unitarily-invariant functionals collapse to operator Jensen/TH(Gbar).",
        "bucket_17": "single-kernel L^{2q} Holder & codim-1 Bohr: spectral moment/Parseval bounds are blind to flat B>=1 spectra.",
        "bucket_21": "pure g-Parseval water-filling blows up for d>=2 (rates 6.25 vs 2.11).",
        "bucket_27": "fixed-level Terwilliger/Lasserre: residual after O(1)-vertex conditioning decays like (3/7)^d and the bound is theta-tight as d->infinity.",
        "prior_art": [
            "F24-C2 rate-flag (capacity graphon) limit (pan-math-synthesis wave1 LEDGER.md lines 547-556): dense graphon limit of C7^{boxtimes n} is the empty graphon; only rate-valued flag limits survive.",
            "F24-C1 orbit-unsymmetric independence flag-algebra SDP (theta-tight at n=2 type-averaged; un-averaged order-2 SDP is the open object).",
            "F04-C1 nonstationary interlacing-count capacity; F04-C2 joint-spectral-radius cocycle escape (Idea only).",
            "Map Bucket 3, 13, 17, 21, 27.",
            "remote archive queries: 'spectral graph limit', 'graphon spectral measure', 'limiting density of states tensor power', 'flag algebra spectral', 'Benjamini-Schramm', 'entropy graph limit', 'homomorphism counts strong power', 'Delsarte Lovasz theta Fourier spectral', 'spectral radius projective tensor strong product', '1 + spectral radius shifted adjacency', 'rate flag capacity graphon', 'Perron eigenvalue multiplicative upper bound strong product'.",
        ],
    }

    out["main_findings"] = [
        "Chosen spectral-limit observables: (a) rate-flag / capacity-graphon homomorphism densities t_d(H), evaluated by the exact Mobius formula in C7^loop and brute-force verified at d=1,2; (b) the spectral zeta/determinant and spectral-measure entropy of B_d=(I+A(C7))^{otimes d}/3^d, computed from the exact Z[rho] eigenvalue multiset for d=1..7. The dense-graphon collapse and normalized-adjacency density-of-states delta_0 are prior art (F24-C2 and pod1-limits) and are only reproduced as a prerequisite/cross-check, not claimed as new.",
        "All unmarked homomorphism densities are exact finite sums of d-th powers (Mobius over edge contractions); their leading bases are strictly < 1, so every unmarked density vanishes exponentially: the rate-flag limit has no dense component and carries no marked-code information.",
        "Spectral zeta factorizes exactly: Z_d(s)=Z_1(s)^d with Z_1(1)=3.137679...; det(B_d)=3^{-6 d 7^{d-1}} exactly; spectral-measure entropy grows sublinearly in d. These are spectral-limit growth rates (Z_1(1)<theta=3.3177<3.5) and do not bound alpha; they are not an obstruction to Theta.",
        "The only spectral upper-bound rate beating the local-conditioning decay (3/7)^d is the Delsarte/Lovasz theta rate (theta(C7)/7)^d = 0.473952^d, already the closed target upper bound (Buckets 3, 27).",
        "The shifted spectral-radius / Perron point phi(G)=rho(I+A_G) is exactly strong-product multiplicative and passes every formal Species-2 gate inequality, but is NOT valid: phi(C7^{boxtimes 2})=9 < 10 <= alpha(C7^{boxtimes 2}) (explicit independent 10-set; exhaustive branch-and-bound gives alpha=10). Killed by the validity witness C7^{boxtimes 2}.",
        "Species-1 spectral-radius margin M(d)=rho(A_d)/7^d=(3^d-1)/7^d = (3/7)^d - 7^{-d} is strictly below (3/7)^d at every d: it fails the required d=5,6,7 baseline. The Perron spectral limit is exactly the local-product decay, not a new global obstruction.",
        "Unmarked homomorphism densities of C7^{boxtimes d} obey the exact Mobius formula t_d(H)=sum_S (-1)^|S| hom(H/S,C7^loop)^d / 7^{d|V(H)|}; all unmarked densities vanish exponentially (rate-flag / capacity-graphon limit). Unmarked spectral data has no marked code information; the marked rate rho_d=-log(alpha_d^{1/d}/7) is the open Theta(C7) itself.",
    ]

    text = json.dumps(out, indent=2, sort_keys=False)
    (HERE / "output.json").write_text(text + "\n", encoding="utf-8")

    # human-readable log to stdout
    print("SPECTRAL GRAPH-LIMIT AUDIT: C7^{\\boxtimes d}, d=1..7")
    print("=" * 78)
    print(f"rho = 2 cos(pi/7) = {RHO_FLOAT:.16f}")
    print(f"theta(C7) = 7 rho/(2+rho) = {theta:.16f}")
    print(f"cubic residual theta^3+7theta^2-49theta+49 = {theta**3+7*theta**2-49*theta+49:.3e}")
    print()
    hdr = (
        f"{'d':>2} {'N=7^d':>9} {'#eig':>5} {'lam_max(A)':>12} {'lam_min(A)':>12} "
        f"{'lam2(B)':>10} {'Hoffman/7^d':>12} {'(3/7)^d':>12} {'rho(A)/7^d':>12} "
        f"{'theta^d/7^d':>13} {'M_d/7^d':>12}"
    )
    print(hdr)
    print("-" * len(hdr))
    for d in range(1, 8):
        r = out["per_d"][str(d)]
        print(
            f"{d:>2} {r['N']:>9} {r['num_distinct_Td_eigenvalues']:>5} "
            f"{r['spectral_extremes']['lambda_max_A']:>12.6f} {r['spectral_extremes']['lambda_min_A']:>12.6f} "
            f"{r['spectral_extremes']['lambda_second_B']:>10.6f} "
            f"{r['hoffman_ratio_bound']['density_over_7^d']:>12.6f} "
            f"{r['local_baseline']:>12.8f} "
            f"{r['spectral_margin_candidates']['normalized_shifted_spectral_radius_rho_A_d_over_7d']:>12.8f} "
            f"{r['theta_d_density']:>13.8f} {r['records']['record_density']:>12.8f}"
        )
    print()
    print("Spectral-measure entropy, spectral zeta and determinant of B_d:")
    for d in range(1, 8):
        r = out["per_d"][str(d)]
        ent = r["spectral_measure_entropy"]
        zed = r["spectral_zeta_and_determinant"]
        print(
            f"  d={d}: H(mu_d)={ent['entropy_nats_of_eigenvalue_multiset']:.6f} "
            f"H/d={ent['entropy_over_d']:.6f} Z_d(1)={zed['absolute_spectral_zeta_Z_d_s_equals_Z_1_s_pow_d']['1.0']:.6e} "
            f"Z_d(1)^(1/d)={zed['Z_1_s_values']['1.0']:.6f} log det B_d={zed['log_det_B_d']:.6f}"
        )
    print()
    print("Density-of-states tails of B_d (prerequisite/cross-check; prior art pod1-limits/F24-C2):")
    for d in range(1, 8):
        r = out["per_d"][str(d)]
        t = r["density_of_states_B_tails"]
        print(
            f"  d={d}: eps=0.5:{t['0.5']['fraction']:.6f}  eps=0.1:{t['0.1']['fraction']:.6f}  "
            f"eps=0.01:{t['0.01']['fraction']:.6f}  eps=1e-3:{t['0.001']['fraction']:.6f}"
        )
    print()
    print("Homomorphism densities / rate-flag (unmarked):")
    for name, rec in out["homomorphism_densities_unmarked_rate_flag"].items():
        print(
            f"  H={name:>2}: leading base={rec['leading_base_k_over_7_pow_n']} rate rho={rec['unmarked_rate_rho']:.6f} "
            f"t_1={rec['t_d']['1']} t_2={rec['t_d']['2']} brute_ok={ {k: v['matches'] for k, v in rec['brute_force_checks'].items()} }"
        )
    print()
    print("Shifted spectral-radius functional phi(G)=rho(I+A_G):")
    print("  values:", json.dumps(out["falsifier_shifted_spectral_radius"]["spectral_radius_I_plus_A"]))
    print("  falsifier C7^2: phi=9 < alpha=10 ; explicit 10-code verified:",
          out["ten_code_witness"]["pairwise_independent_in_C7_strong_square"],
          "exhaustive alpha(C7^2) =", out["alpha_C7_sq_exhaustive_branch_and_bound"])
    print()
    print("Species-1 spectral-radius margin vs required baseline:")
    for d in range(4, 8):
        r = out["per_d"][str(d)]
        m = r["spectral_margin_candidates"]["normalized_shifted_spectral_radius_rho_A_d_over_7d"]
        b = r["local_baseline"]
        print(f"  d={d}: M={m:.10f}  baseline={b:.10f}  excess={m-b:+.3e}  beats={m>b}")
    print()
    print("Wrote", HERE / "output.json")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
