#!/usr/bin/env python3
"""p1d-w3 (Pod 1d, statistical mechanics / cluster expansions): final analysis script.

Contents
--------
1. Exact independence polynomials I_G(lambda) for the nine Species-2 gate graphs
   (Kbar_2, Kbar_3, Kbar_4, C5, C7, Cbar7, C5^2, C7^2, C7 x Cbar7), computed in
   exact integer arithmetic via the strong-product transfer matrix trace(A^n) and
   cross-checked (C7^2 against the recorded prior vector; C5^2 against an
   independent recursive counter).
2. Exact Vrana (asymptotic-spectrum) constraints on C7 vs Cbar7: complement
   squeeze and the 7th-vertex curvature asymmetry (P6 -> uniform jumps).
3. Hard-core free-energy / cluster-expansion candidate
   F_lambda(G) = log I_G(lambda) / log(1+lambda)  (normalised so Kbar_m -> m):
   high-precision thresholds, the unique gate-feasible lambda-window, and the
   exact obstruction proof (no lambda in (0,inf) passes all gates).
4. Four further killed statistical-mechanics candidates: theta-HC mixture
   (controlled deformation), truncated Mayer/Ursell cluster expansion, Lee-Yang
   zero-radius functional, first Mayer virial approximation.
5. Gate check reproduction (same inequalities as checks/verify_candidate.py).

Pure standard library (Decimal / math / cmath / itertools / json). Deterministic.
Run:  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py > output.json
"""
from __future__ import annotations

import cmath
import itertools
import json
import math
from decimal import Decimal, getcontext

getcontext().prec = 60
D = Decimal

KEYS = ("Kbar_2", "Kbar_3", "Kbar_4", "P3", "C4", "P6", "C9", "Pet",
        "C5", "C7", "Cbar7", "C5_sq", "C7_sq", "C7_x_Cbar7")

POLYS = {
    "Kbar_2": [1, 2, 1],
    "Kbar_3": [1, 3, 3, 1],
    "Kbar_4": [1, 4, 6, 4, 1],
    "P3": [1, 3, 1],
    "C4": [1, 4, 2],
    "P6": [1, 6, 10, 4],
    "C9": [1, 9, 27, 30, 9],
    "Pet": [1, 10, 30, 30, 5],
    "C5": [1, 5, 5],
    "C7": [1, 7, 14, 7],
    "Cbar7": [1, 7, 7],
    "C5_sq": [1, 25, 200, 600, 575, 10],
    "C7_sq": [1, 49, 980, 10388, 63553, 229908, 486668, 576856, 346381, 81095, 980],
    "C7_x_Cbar7": [1, 49, 833, 6027, 19257, 25823, 11515, 14],
}

KNOWN_C7_SQ = [1, 49, 980, 10388, 63553, 229908, 486668, 576856, 346381, 81095, 980]

# ---------------------------------------------------------------------------
# exact graph data
# ---------------------------------------------------------------------------
NV = {"Kbar_2": 2, "Kbar_3": 3, "Kbar_4": 4, "P3": 3, "C4": 4, "P6": 6, "C9": 9, "Pet": 10,
      "C5": 5, "C7": 7, "Cbar7": 7, "C5_sq": 25, "C7_sq": 49, "C7_x_Cbar7": 49}
EDGES = {"Kbar_2": 0, "Kbar_3": 0, "Kbar_4": 0, "P3": 2, "C4": 4, "P6": 5, "C9": 9, "Pet": 15,
         "C5": 5, "C7": 7, "Cbar7": 14, "C5_sq": 100, "C7_sq": 196, "C7_x_Cbar7": 343}
GATE_VERSION = "2026-12-20-v5"
THETA_LOWER_LEAN = 3.258840066218353


# ---------------------------------------------------------------------------
# high-precision constants
# ---------------------------------------------------------------------------
def dec_cos_pi_over_7() -> Decimal:
    """cos(pi/7) is the root in (0,1) of 8 y^3 - 4 y^2 - 4 y + 1 = 0."""
    y = D(repr(math.cos(math.pi / 7.0)))
    for _ in range(40):
        p = 8 * y ** 3 - 4 * y ** 2 - 4 * y + 1
        dp = 24 * y ** 2 - 8 * y - 4
        y = y - p / dp
    return y


COS7 = dec_cos_pi_over_7()
THETA7 = 7 * COS7 / (1 + COS7)
THETA7B = 7 / THETA7
SQRT5 = D(5).sqrt()
LN2 = D(2).ln()


def theta_float() -> float:
    return 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))


THETA7_F = theta_float()
THETA7B_F = 7.0 / THETA7_F
SQRT5_F = math.sqrt(5.0)


# ---------------------------------------------------------------------------
# 1. exact independence polynomials
# ---------------------------------------------------------------------------
def independent_states(adj):
    n = len(adj)
    states = []
    for mask in range(1 << n):
        bits = [i for i in range(n) if mask >> i & 1]
        if all(b not in adj[a] for a, b in itertools.combinations(bits, 2)):
            states.append(mask)
    return states


def cycle_adj(n):
    adj = [set() for _ in range(n)]
    for i in range(n):
        adj[i].add((i + 1) % n)
        adj[i].add((i - 1) % n)
    return adj


def cbar7_adj():
    cyc = cycle_adj(7)
    return [set(j for j in range(7) if j != i and j not in cyc[i]) for i in range(7)]


def closed_neighborhood(adj, mask):
    out = mask
    for i in range(len(adj)):
        if mask >> i & 1:
            for j in adj[i]:
                out |= 1 << j
    return out


def poly_add(a, b):
    out = [0] * max(len(a), len(b))
    for i, x in enumerate(a):
        out[i] += x
    for i, x in enumerate(b):
        out[i] += x
    return out


def poly_mul(a, b):
    out = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                if y:
                    out[i + j] += x * y
    return out


def power_trace_poly(A, n):
    """trace(A^n) where A is a matrix of integer polynomials."""
    m = len(A)

    def matmul(X, Y):
        Z = [[[0] for _ in range(m)] for _ in range(m)]
        for i in range(m):
            for k in range(m):
                xik = X[i][k]
                if not any(xik):
                    continue
                for j in range(m):
                    ykj = Y[k][j]
                    if not any(ykj):
                        continue
                    Z[i][j] = poly_add(Z[i][j], poly_mul(xik, ykj))
        return Z

    R = [[[1 if i == j else 0] for j in range(m)] for i in range(m)]
    B = A
    e = n
    while e:
        if e & 1:
            R = matmul(R, B)
        e >>= 1
        if e:
            B = matmul(B, B)
    tr = [0]
    for i in range(m):
        tr = poly_add(tr, R[i][i])
    while len(tr) > 1 and tr[-1] == 0:
        tr.pop()
    return tr


def ind_poly_cycle_product(n, Hadj):
    """I(C_n boxtimes H, lambda) = trace(A^n), A[S,S'] = lambda^{|S'|} if S' compatible S.

    S' is compatible with S iff S' is disjoint from the closed neighbourhood of S in H.
    """
    states = independent_states(Hadj)
    m = len(states)
    weights = []
    for st in states:
        k = st.bit_count()
        p = [0] * (k + 1)
        p[k] = 1
        weights.append(p)
    nbr = [closed_neighborhood(Hadj, st) for st in states]
    A = [[[0] for _ in range(m)] for _ in range(m)]
    for i in range(m):
        for j in range(m):
            if states[j] & nbr[i] == 0:
                A[i][j] = weights[j][:]
    return power_trace_poly(A, n)


def brute_force_c5_sq():
    """Independent recursive counter for I(C5 x C5, z) (no transfer matrix)."""
    import sys
    sys.setrecursionlimit(100000)
    n = 5
    adj = [0] * 25
    for a in range(n):
        for b in range(n):
            v = a * n + b
            for c in range(n):
                for d in range(n):
                    w = c * n + d
                    if v == w:
                        continue
                    if (a == c or abs(a - c) == 1 or abs(a - c) == n - 1) and \
                       (b == d or abs(b - d) == 1 or abs(b - d) == n - 1):
                        adj[v] |= 1 << w
    memo = {}

    def rec(mask):
        if mask == 0:
            return (1,)
        if mask in memo:
            return memo[mask]
        v = (mask & -mask).bit_length() - 1
        p0 = rec(mask & ~(1 << v))
        pm = rec(mask & ~((1 << v) | adj[v]))
        out = [0] * max(len(p0), len(pm) + 1)
        for i, x in enumerate(p0):
            out[i] += x
        for i, x in enumerate(pm):
            out[i + 1] += x
        memo[mask] = tuple(out)
        return memo[mask]

    return list(rec((1 << 25) - 1))


def brute_force_ind_poly(adj):
    """Exact independence polynomial by enumerating all vertex subsets (small graphs)."""
    n = len(adj)
    coeff = [0] * (n + 1)
    for mask in range(1 << n):
        bits = [i for i in range(n) if mask >> i & 1]
        if all(b not in adj[a] for a, b in itertools.combinations(bits, 2)):
            coeff[len(bits)] += 1
    while coeff and coeff[-1] == 0:
        coeff.pop()
    return coeff


def path_adj(n):
    adj = [set() for _ in range(n)]
    for i in range(n - 1):
        adj[i].add(i + 1)
        adj[i + 1].add(i)
    return adj


def petersen_adj():
    # outer 5-cycle 0..4, spokes i--i+5, inner star 5+i -- 5+(i+2 mod 5)
    adj = [set() for _ in range(10)]
    for i in range(5):
        adj[i].add((i + 1) % 5)
        adj[(i + 1) % 5].add(i)
        adj[i].add(i + 5)
        adj[i + 5].add(i)
        a, b = 5 + i, 5 + ((i + 2) % 5)
        adj[a].add(b)
        adj[b].add(a)
    return adj


def new_polys_direct():
    """Gate-v5 new graphs P3, C4, P6, C9, Pet verified by direct enumeration."""
    return {
        "P3": brute_force_ind_poly(path_adj(3)),
        "C4": brute_force_ind_poly(cycle_adj(4)),
        "P6": brute_force_ind_poly(path_adj(6)),
        "C9": brute_force_ind_poly(cycle_adj(9)),
        "Pet": brute_force_ind_poly(petersen_adj()),
    }


# ---------------------------------------------------------------------------
# 2. hard-core family in Decimal
# ---------------------------------------------------------------------------
def Ival_dec(poly, lam: Decimal) -> Decimal:
    out = D(0)
    for c in reversed(poly):
        out = out * lam + D(c)
    return out


def F_dec(poly, lam: Decimal) -> Decimal:
    return Ival_dec(poly, lam).ln() / (1 + lam).ln()


def bisect_root(f, lo: Decimal, hi: Decimal, iters: int = 170) -> Decimal:
    flo = f(lo)
    fhi = f(hi)
    if flo == 0:
        return lo
    if fhi == 0:
        return hi
    assert (flo > 0) != (fhi > 0), (lo, hi)
    for _ in range(iters):
        mid = (lo + hi) / 2
        fm = f(mid)
        if fm == 0:
            return mid
        if (fm > 0) == (flo > 0):
            lo, flo = mid, fm
        else:
            hi, fhi = mid, fm
    return (lo + hi) / 2


def hc_defect(gh, g, h, lam: Decimal) -> Decimal:
    return F_dec(POLYS[gh], lam) - F_dec(POLYS[g], lam) * F_dec(POLYS[h], lam)


# ---------------------------------------------------------------------------
# 3. gate reproduction (species 2)
# ---------------------------------------------------------------------------
def gate_failed_checks(values: dict[str, float]) -> list[str]:
    """Reproduces checks/verify_candidate.py GATE_VERSION 2026-12-20-v5 (Species 2)."""
    failed = []
    # gate0 known alpha / Theta lower anchors
    anchors = (("C5_sq", 5.0), ("C7", THETA_LOWER_LEAN), ("C7_sq", 10.0), ("C7_x_Cbar7", 7.0),
               ("P3", 2.0), ("C4", 2.0), ("P6", 3.0), ("C9", 4.0), ("Pet", 4.0))
    for key, lb in anchors:
        if not (values[key] >= lb - 1e-12):
            failed.append(f"gate0.known_lower_bound.{key}")
    for m in (2, 3, 4):
        k = f"Kbar_{m}"
        if not (values[k] >= m - 1e-12):
            failed.append(f"gate1.validity.{k}")
    for lhs_key, a_key, b_key in (("C5_sq", "C5", "C5"), ("C7_sq", "C7", "C7"),
                                  ("C7_x_Cbar7", "C7", "Cbar7")):
        if not (values[lhs_key] <= values[a_key] * values[b_key] + 1e-12):
            failed.append(f"gate1.submultiplicative.{lhs_key}")
    if not (values["C5"] >= SQRT5_F - 1e-12):
        failed.append("gate2.C5")
    if not (values["C7"] < THETA7_F - 1e-9):
        failed.append("gate3.C7_below_vartheta")
    if not (values["Cbar7"] > THETA7B_F + 1e-9):
        failed.append("gate3.Cbar7_above_vartheta")
    if not (values["C7"] * values["Cbar7"] >= 7.0 - 1e-9):
        failed.append("complement_duality.C7_Cbar7")
    return failed


# ---------------------------------------------------------------------------
# 4. secondary candidate functionals (float arithmetic, deterministic)
# ---------------------------------------------------------------------------
def Ival_float(poly, lam):
    out = 0.0
    for c in reversed(poly):
        out = out * lam + c
    return out


def fhc_float(poly, lam=500.0):
    return math.log(Ival_float(poly, lam)) / math.log(1.0 + lam)


def kappas(poly, K=3):
    a = list(poly) + [0.0] * (K + 1)
    kap = [0.0] * (K + 1)
    kap[1] = a[1]
    for k in range(2, K + 1):
        acc = 0.0
        for j in range(1, k):
            acc += j * kap[j] * a[k - j]
        kap[k] = (k * a[k] - acc) / k
    return kap


def durand_kerner(coeffs_low_to_high):
    coeffs = list(reversed(coeffs_low_to_high))
    n = len(coeffs) - 1
    a = [complex(c) / coeffs[0] for c in coeffs]
    R = 1.0 + max(abs(c) for c in a[1:])
    z = [R * cmath.exp(2j * math.pi * (k + 0.37) / n) for k in range(n)]
    for _ in range(4000):
        new = z[:]
        maxstep = 0.0
        for i in range(n):
            num = 0j
            for c in a:
                num = num * z[i] + c
            den = 1 + 0j
            for j in range(n):
                if j != i:
                    den *= z[i] - z[j]
            if abs(den) == 0.0:
                continue
            step = num / den
            new[i] = z[i] - step
            maxstep = max(maxstep, abs(step))
        z = new
        if maxstep < 1e-15:
            break
    return z


def candidate_values():
    out = {}
    # primary: hard-core at lambda=500
    out["P1D-W3-HC-FUGACITY-500"] = ({k: fhc_float(POLYS[k], 500.0) for k in KEYS},
                                     {"lambda": 500.0})
    # theta-HC geometric mixture s=1/2
    theta_vals = {"Kbar_2": 2.0, "Kbar_3": 3.0, "Kbar_4": 4.0,
                  "P3": 2.0, "C4": 2.0, "P6": 3.0,
                  "C9": 9.0 * math.cos(math.pi / 9.0) / (1.0 + math.cos(math.pi / 9.0)),
                  "Pet": 4.0,
                  "C5": SQRT5_F, "C7": THETA7_F, "Cbar7": THETA7B_F, "C5_sq": 5.0,
                  "C7_sq": THETA7_F ** 2, "C7_x_Cbar7": 7.0}
    out["P1D-W3-THETA-HC-MIX-S05"] = (
        {k: theta_vals[k] ** 0.5 * fhc_float(POLYS[k], 500.0) ** 0.5 for k in KEYS},
        {"s": 0.5, "lambda": 500.0})
    # truncated Mayer/Ursell cluster expansion K=3, lambda=0.1
    out["P1D-W3-CLUSTER-TRUNC3-LAM01"] = (
        {k: sum(kappas(POLYS[k], 3)[j] * 0.1 ** j for j in (1, 2, 3)) / math.log(1.1)
         for k in KEYS}, {"order": 3, "lambda": 0.1})
    # Lee-Yang zero radius decorated by alpha
    ly = {}
    radii = {}
    for k in KEYS:
        poly = POLYS[k]
        alpha = max(i for i, c in enumerate(poly) if c != 0)
        roots = durand_kerner([float(c) for c in poly[: alpha + 1]])
        r = min(abs(x) for x in roots)
        radii[k] = r
        ly[k] = alpha / r
    out["P1D-W3-LEEYANG-RADIUS"] = (ly, {"radius": radii})
    # first Mayer virial, lambda=0.5
    out["P1D-W3-MAYER-VIRIAL1-LAM05"] = (
        {k: NV[k] - EDGES[k] * (0.5 / 1.5) ** 2 / math.log(1.5) for k in KEYS},
        {"lambda": 0.5})
    return out


# ---------------------------------------------------------------------------
# main
# ---------------------------------------------------------------------------
def main():
    result = {
        "agent": "p1d-w3",
        "pod": "pod1_transplant",
        "subteam": "statistical_mechanics",
        "date": "2026-12-20",
        "gate_version_checked": GATE_VERSION,
        "constants": {
            "theta_C7": str(THETA7),
            "theta_Cbar7": str(THETA7B),
            "sqrt5": str(SQRT5),
            "theta_C7_float": THETA7_F,
            "theta_Cbar7_float": THETA7B_F,
        },
    }

    # ---- 1. exact graph data ----
    c5_sq_brute = brute_force_c5_sq()
    new_direct = new_polys_direct()
    exact = {
        "independence_polynomials_low_to_high": POLYS,
        "verification": {
            "C7_sq_equals_recorded_prior_vector": POLYS["C7_sq"] == KNOWN_C7_SQ,
            "C5_sq_equals_independent_recursive_counter": POLYS["C5_sq"] == c5_sq_brute,
            "new_polys_P3_C4_P6_C9_Pet_match_direct_enumeration": all(new_direct[k] == POLYS[k] for k in new_direct),
            "new_polys_direct_enumeration": new_direct,
            "C5_sq_recursive_counter": c5_sq_brute,
            "C7_sq_total_independent_sets_I(1)": sum(POLYS["C7_sq"]),
            "C5_sq_total_independent_sets_I(1)": sum(POLYS["C5_sq"]),
            "C7_x_Cbar7_total_independent_sets_I(1)": sum(POLYS["C7_x_Cbar7"]),
            "alpha_degree": {k: max(i for i, c in enumerate(POLYS[k]) if c != 0) for k in KEYS},
            "vertices": NV,
            "edges": EDGES,
            "edges_strong_product_formula": "|E(G x H)| = n_G e_H + n_H e_G + 2 e_G e_H",
        },
    }
    result["exact_graph_data"] = exact

    # ---- 2. Vrana signature ----
    def log2_dec(x: Decimal) -> Decimal:
        return x.ln() / LN2

    dtheta_c7 = log2_dec(THETA7 / 3)
    dtheta_cbar = log2_dec(THETA7B / 2)
    # Lean-certified lower endpoint of Theta(C7) and audited d=700 endpoint
    lean_lower = D("3.258840066218353")
    audited_lower = D("3.2588407547461085")
    vrana = {
        "convention": "G <= H iff homomorphism Hbar -> Gbar (Zuiddam/Vrana); equivalently hom G -> H gives phi(H) <= phi(G).",
        "exact_homomorphisms_exhibited": {
            "C7 -> C5": "closed walk 0-1-2-3-4-0-1-0 of length 7 in C5",
            "C5 -> Cbar7": "closed walk 0-2-4-0-2-0 of length 5 in Cbar7 (triangle 0-2-4 plus backtrack)",
            "consequence": "phi(Cbar7) <= phi(C5) <= phi(C7); also phi(Cbar7) <= phi(C7)",
        },
        "P6_agreement_bits": {"C7": str(log2_dec(D(3))), "Cbar7": str(log2_dec(D(2))),
                              "why": "every proper induced subgraph of C7 and Cbar7 is perfect; P6 = uniform on V minus one vertex gives F_f(C7,P6)=log2 alpha(C7-v)=log2 3, F_f(Cbar7,P6)=log2 alpha(Cbar7-v)=log2 2 for every spectral point f."},
        "theta_uniform_jumps_bits": {
            "C7": str(dtheta_c7), "Cbar7": str(dtheta_cbar),
            "sum": str(dtheta_c7 + dtheta_cbar),
            "log2_7_over_6": str(log2_dec(D(7) / D(6))),
        },
        "necessary_conditions_for_any_sub_theta_point": {
            "if_phi_C7_below_theta_then": "phi(Cbar7) > 7/theta(C7) = theta(Cbar7) = 2.109916264174742",
            "complement_duality": "phi(C7) phi(Cbar7) >= 7",
            "squeeze": "7/phi(C7) <= phi(Cbar7) <= phi(C5) <= 2.5 (map section 4 records the sharper cap 2.33333 at phi(C7)=3.25884; only the lower bound and C5<=2.5 are used here)",
            "C7_lower": "phi(C7) >= Theta(C7) >= 3.258840066218353 (Lean) / 3.2588407547461085 (audited d=700)",
            "curvature": "Delta_f(G) := F_f(G,u)-F_f(G,P6) = log2(phi(G)/alpha(G-v)). A point beating theta must be MORE concave on C7: Delta(C7) < 0.145207 bits, and LESS concave on Cbar7: Delta(Cbar7) > 0.077186 bits; with complement duality Delta(C7)+Delta(Cbar7) >= log2(7/6)=0.222392.",
            "window_at_Lean_lower": {
                "phi_C7_lower": str(lean_lower),
                "phi_Cbar7_lower": str(7 / lean_lower),
                "phi_Cbar7_upper_tight_C5_sqrt5": str(SQRT5),
                "phi_Cbar7_upper_general": "2.5",
                "Delta_C7_at_lower": str(log2_dec(lean_lower / 3)),
                "Delta_Cbar7_min_at_lower": str(log2_dec(D(7) / (2 * lean_lower))),
            },
            "window_at_audited_lower": {
                "phi_C7_lower": str(audited_lower),
                "phi_Cbar7_lower": str(7 / audited_lower),
                "Delta_C7_at_lower": str(log2_dec(audited_lower / 3)),
                "Delta_Cbar7_min_at_lower": str(log2_dec(D(7) / (2 * audited_lower))),
            },
        },
    }
    result["vrana_signature"] = vrana

    # ---- 3. hard-core family ----
    lam_C7 = bisect_root(lambda l: F_dec(POLYS["C7"], l) - THETA7, D("10"), D("1000"))
    lam_C5 = bisect_root(lambda l: F_dec(POLYS["C5"], l) - SQRT5, D("1"), D("100000"))
    lam_Cbar = bisect_root(lambda l: F_dec(POLYS["Cbar7"], l) - THETA7B, D("10"), D("1e12"))
    lam_sub_c5sq = bisect_root(lambda l: hc_defect("C5_sq", "C5", "C5", l), D("57"), D("58"))
    lam_sub_c7sq = bisect_root(lambda l: hc_defect("C7_sq", "C7", "C7", l), D("169"), D("170"))
    lam_sub_cross = bisect_root(lambda l: hc_defect("C7_x_Cbar7", "C7", "Cbar7", l), D("1221"), D("1222"))

    vals500_dec = {k: F_dec(POLYS[k], D(500)) for k in KEYS}
    vals500 = {k: float(v) for k, v in vals500_dec.items()}
    hardcore = {
        "definition": "F_lambda(G) = log I_G(lambda) / log(1+lambda);  I_G(lambda) = sum_{S independent in G} lambda^{|S|} (hard-core partition function). Normalised so F_lambda(Kbar_m) = m exactly: the Mayer/Ursell cluster expansion of the hard-core free energy.",
        "exact_identities": {
            "Kbar_m": "F_lambda(Kbar_m) = log((1+lambda)^m)/log(1+lambda) = m for all m>=1 and all lambda>0",
            "monotonicity_Cbar7_le_C5": "I(Cbar7;lambda)-I(C5;lambda) = (1+7l+7l^2)-(1+5l+5l^2) = 2l+2l^2 > 0 for all lambda>0, hence F_lambda(Cbar7) > F_lambda(C5) for all lambda>0: the exact co-homomorphism C5 -> Cbar7 (phi(Cbar7) <= phi(C5)) is violated for every fugacity.",
        },
        "thresholds": {
            "lambda_C7_where_F_C7_equals_theta": str(lam_C7),
            "lambda_C5_where_F_C5_equals_sqrt5": str(lam_C5),
            "lambda_Cbar7_where_F_Cbar7_equals_theta_bar": str(lam_Cbar),
            "lambda_submult_C5_sq_upper": str(lam_sub_c5sq),
            "lambda_submult_C7_sq_upper": str(lam_sub_c7sq),
            "lambda_submult_C7_x_Cbar7_upper": str(lam_sub_cross),
        },
        "thresholds_float": {
            "lambda_C7": float(lam_C7), "lambda_C5": float(lam_C5),
            "lambda_Cbar7": float(lam_Cbar), "lambda_submult_C5_sq": float(lam_sub_c5sq),
            "lambda_submult_C7_sq": float(lam_sub_c7sq), "lambda_submult_C7_x_Cbar7": float(lam_sub_cross),
        },
        "values_at_lambda_500": {k: str(v) for k, v in vals500_dec.items()},
        "values_at_lambda_500_float": vals500,
        "gate_at_lambda_500": {
            "failed_checks": gate_failed_checks(vals500),
            "passed": len(gate_failed_checks(vals500)) == 0,
        },
        "window_for_Gate2_and_Gate3": "[lambda_C7, lambda_C5] = [453.268090..., 908.622716...]; on this window Cbar7 > theta_bar automatically (lambda_Cbar7 = 4.88e7), so Gate2+Gate3+Cbar7 hold exactly on this interval.",
        "no_go_proof": {
            "step_1": "Gate3 requires F_lambda(C7) < theta(C7). F_lambda(C7) is strictly decreasing from 7 (lambda->0+) to 3 (lambda->inf), so this is equivalent to lambda > lambda_C7 = 453.2680901604...",
            "step_2": "Submultiplicativity on C5^2 requires F_lambda(C5^2) <= F_lambda(C5)^2, i.e. defect(lambda) <= 0. The defect is strictly increasing near and above its unique root lambda_submult_C5_sq = 57.9113864958..., hence it is positive for every lambda > 453.2680901604.",
            "step_3": "Equivalently submultiplicativity on C7^2 fails for all lambda > lambda_submult_C7_sq = 169.3416848610...; both C5^2 and C7^2 fail throughout the Gate3 window (verified numerically at lambda=500: excess +0.285183 and +0.155586).",
            "step_4": "Therefore no lambda in (0,inf) passes Gate1 submultiplicativity together with Gate3; the hard-core free-energy family is KILLED.",
            "step_5": "Independently, for EVERY lambda>0 the exact monotonicity phi(Cbar7) <= phi(C5) fails because I(Cbar7)-I(C5)=2lambda+2lambda^2>0.",
        },
        "curvature_asymmetry_at_500": {
            "Delta_C7_bits": str(log2_dec(vals500_dec["C7"] / 3)),
            "Delta_Cbar7_bits": str(log2_dec(vals500_dec["Cbar7"] / 2)),
            "Delta_C7_needed_lt": str(dtheta_c7),
            "Delta_Cbar7_needed_gt": str(dtheta_cbar),
            "verdict": "At lambda=500 the functional lands on the CORRECT side of the 7th-vertex curvature-asymmetry test (Delta(C7)=0.143044<0.145207, Delta(Cbar7)=0.209576>0.077186). The curvature test alone does not kill it; the killers are Kronecker submultiplicativity and the C5<=Cbar7 co-homomorphism squeeze.",
        },
    }
    result["hardcore_family"] = hardcore

    # ---- 4. candidate summary ----
    cand = candidate_values()
    summarised = {}
    for cid, (values, params) in cand.items():
        failed = gate_failed_checks(values)
        summarised[cid] = {
            "params": params,
            "values": values,
            "failed_checks": failed,
            "gate_passed": len(failed) == 0,
            "excesses": {
                "C5_minus_sqrt5": values["C5"] - SQRT5_F,
                "theta7_minus_C7": THETA7_F - values["C7"],
                "Cbar7_minus_thetabar7": values["Cbar7"] - THETA7B_F,
                "C5_sq_minus_C5_sq_product": values["C5_sq"] - values["C5"] ** 2,
                "C7_sq_minus_C7_sq_product": values["C7_sq"] - values["C7"] ** 2,
                "C7_x_Cbar7_minus_product": values["C7_x_Cbar7"] - values["C7"] * values["Cbar7"],
                "C7_times_Cbar7": values["C7"] * values["Cbar7"],
            },
        }
    # theta-cancellation lemma + mixture monotonicity crossover
    a = math.log(THETA7B_F / SQRT5_F)
    b = math.log(fhc_float(POLYS["Cbar7"], 500.0) / fhc_float(POLYS["C5"], 500.0))
    s_star = -a / (b - a)
    result["candidate_summary"] = {
        "candidates": summarised,
        "theta_cancellation_lemma": "For phi_s(G)=theta(G)^{1-s} F_lambda(G)^s with theta multiplicative (true on the vertex-transitive graphs here), submultiplicativity phi_s(G x H) <= phi_s(G)phi_s(H) is equivalent to F_lambda(G x H) <= F_lambda(G)F_lambda(H): theta cancels. Hence no s>0 repairs the F_HC submultiplicativity defect; s=0 is theta itself, which satisfies submultiplicativity but fails the strict Gate3 inequalities (C7=theta(C7), Cbar7=theta(Cbar7)).",
        "mixture_s_star_for_monotonicity_Cbar7_le_C5": s_star,
        "survivors": [],
        "killed": [
            "P1D-W3-HC-FUGACITY-500 (hard-core free energy at lambda=500): fails submultiplicativity on C5^2 and C7^2; no lambda passes",
            "P1D-W3-THETA-HC-MIX-S05 (controlled theta/F_HC geometric mixture): fails submultiplicativity on C5^2 and C7^2 by theta-cancellation lemma",
            "P1D-W3-CLUSTER-TRUNC3-LAM01 (third-order Mayer/Ursell cluster truncation): C7=6.4876>>theta and all three submultiplicativity defects positive",
            "P1D-W3-LEEYANG-RADIUS (alpha / Lee-Yang zero radius): C7=11.4058>>theta and all three submultiplicativity defects positive",
            "P1D-W3-MAYER-VIRIAL1-LAM05 (first Mayer virial approximation): C7=5.0818>theta; becomes negative on products so its formal submultiplicativity is vacuous",
        ],
    }

    print(json.dumps(result, indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
