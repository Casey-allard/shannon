#!/usr/bin/env python3
"""Round-2 T-1 lead contribution (pod1-alggeom).

"Higher-order slice-rank degree-window obstruction" for k-variable auxiliary
polynomials on (F_7^d)^k.

A k-variable polynomial P over F_7 on (F_7^d)^k is a *T-1 fitting polynomial*
if
  (diag)  P(x,...,x) != 0 for every x in F_7^d, and
  (zero)  P(x_1,...,x_k) = 0 whenever some pair x_i - x_j is a NON-edge of C7^d,
          i.e. x_i - x_j lies in N_d := F_7^d \\ {0,+-1}^d.
Then restricting P to I^k for any independent set I of C7^{boxtimes d} gives
the diagonal k-tensor of size |I|, so by Tao's symmetric slice-rank splitting
  |I| <= srank(P) <= k * N(floor(D/k)),
where D = total degree of P and N(m) = # reduced monomials of degree <= m in
one d-block.  With Gamma_7(m) = min_{0<u<=1} u^{-m}(1+u+...+u^6), this gives
  alpha(C7^{boxtimes d})^{1/d} <= Gamma_7(D/(k d)) + o(1).

Facts used (Round 1):
  * Alon-Furedi / Combinatorial Nullstellensatz: D >= 4 d for every k >= 2
    (fix k-1 blocks to 0; the residual polynomial vanishes on the grid
    {0,2,3,4,5}^d \\ {0} and is nonzero at 0).
  * Certified lower bound Theta(C7) >= L = 3.258840066218353 (Lean).
Consequences (this script, exact/high-precision arithmetic):
  1. For k <= 5 every k-variable fitting polynomial has rate >= Gamma_7(4/k)
     >= Gamma_7(4/5) = 3.431078... > vartheta(C7) = 3.317667... .  Hence no
     total-degree k-variable slice-rank operation with k <= 5 can beat
     vartheta, regardless of D.
  2. If a k-variable certificate beats vartheta with rate r < vartheta, then
     necessarily k >= 6 and D/d lies in the narrow window
        [ k * m(L), k * m(vartheta) ),
     where Gamma_7(m(L)) = L and Gamma_7(m(vartheta)) = vartheta.
     Numerically m(L) ~ 0.73696387, m(vartheta) ~ 0.75842335.  E.g. for
     k = 6 only D/d in [4.42178, 4.55054) could work; for k = 7 only
     [5.15875, 5.30896); ..., and D_min(k,d)/d must be determined to within
     ~3% of its value in an interval of width 0.0215 k.
  3. Exact d=1 exhaustive linear algebra over F_7 re-derives D_min(2,1) = 4
     and D_min(3,1) = 10 (D<=3 and D<=9 infeasible with diagonal forced to 1).
  4. Balanced splitting is rate-optimal: with per-block degrees D_j summing to
     D, the rate max_j Gamma_7(D_j/d) is minimised when all D_j/d are equal.
"""
from __future__ import annotations

import json
import math
from fractions import Fraction as F

P = 7


def gamma7(m: float) -> tuple[float, float]:
    """min_{0<u<=1} u^{-m} * (1+u+...+u^6) by coarse grid + golden section."""
    us = [i / 2000.0 for i in range(1, 2001)]
    vals = [(u ** (-m)) * sum(u ** k for k in range(7)) for u in us]
    j = min(range(len(vals)), key=lambda i: vals[i])
    lo = max(1e-12, us[j] * (1.0 - 1.0 / 2000.0))
    hi = min(1.0, us[j] * (1.0 + 1.0 / 2000.0))
    for _ in range(70):
        m1 = lo + (hi - lo) / 3.0
        m2 = hi - (hi - lo) / 3.0
        f1 = (m1 ** (-m)) * sum(m1 ** k for k in range(7))
        f2 = (m2 ** (-m)) * sum(m2 ** k for k in range(7))
        if f1 < f2:
            hi = m2
        else:
            lo = m1
    u = (lo + hi) / 2.0
    return (u ** (-m)) * sum(u ** k for k in range(7)), u


def inv_gamma(target: float) -> float:
    """unique m with Gamma_7(m) = target (Gamma_7 is strictly increasing in m)."""
    lo, hi = 0.0, 8.0
    for _ in range(60):
        mid = (lo + hi) / 2.0
        if gamma7(mid)[0] < target:
            lo = mid
        else:
            hi = mid
    return (lo + hi) / 2.0


THETA = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
THETA_BAR = 7.0 / THETA
LOWER = 3.258840066218353  # certified Lean lower bound for Theta(C7)

m_theta = inv_gamma(THETA)
m_lower = inv_gamma(LOWER)

# ----- 1. Gamma_7 table and k-variable AF-floor rates -----------------------
gamma_table = {}
for m in (0.5, 0.6, 0.7, 0.75, 0.8, 1.0, 4.0 / 3.0, 2.0, 10.0 / 3.0):
    g, u = gamma7(m)
    gamma_table[f"{m:.6f}"] = {"Gamma7": g, "u_star": u}

af_floor_rates = []
for k in range(2, 13):
    g, u = gamma7(4.0 / k)
    af_floor_rates.append(
        {
            "k": k,
            "m_AF_floor_4_over_k": 4.0 / k,
            "Gamma7_4_over_k": g,
            "below_theta": g < THETA,
            "u_star": u,
        }
    )

# ----- 2. Degree window for a k-variable certificate beating vartheta ------
windows = []
for k in range(2, 13):
    lo = k * m_lower
    hi = k * m_theta
    windows.append(
        {
            "k": k,
            "D_over_d_window_lower": lo,
            "D_over_d_window_upper_exclusive": hi,
            "AF_floor_4d_is_inside_or_above": ("4d>=lower" if 4.0 >= lo else "4d<lower (window above AF floor)"),
            "possible_with_D_ge_4d": hi > 4.0,
            "k_le_5_impossible_by_AF": k <= 5,
            "window_width": hi - lo,
        }
    )

# ----- 3. Exact d=1 exhaustive linear algebra over F_7 -----------------------
def rank_mod7(rows: list[list[int]], ncols: int) -> int:
    """Gaussian elimination rank over F_7; rows are sparse/dense int lists."""
    basis: dict[int, list[int]] = {}
    for row in rows:
        r = row[:]
        for piv, b in basis.items():
            c = r[piv]
            if c:
                # r -= c*b
                r = [(x - c * y) % P for x, y in zip(r, b)]
        piv = None
        for i, v in enumerate(r):
            if v % P:
                piv = i
                break
        if piv is not None:
            inv = pow(r[piv], P - 2, P)
            r = [(v * inv) % P for v in r]
            basis[piv] = r
    return len(basis)


def monomials(k: int, D: int):
    """exponent tuples of total degree <=D in k variables."""
    out = []

    def rec(prefix, left, slots):
        if slots == 1:
            for e in range(left + 1):
                out.append(tuple(prefix + [e]))
            return
        for e in range(left + 1):
            rec(prefix + [e], left - e, slots - 1)

    rec([], D, k)
    return out


def bisect_degrees(k: int, D: int):
    """Return (infeasible, feasible) for linear system: sum c_m m(bad)=0,
       sum c_m m(x,...,x)=1 for all x in F7; plus bad count and diag count."""
    mons = monomials(k, D)
    ncols = len(mons)
    # all points of F7^k; classify bad / diagonal
    import itertools

    bad_rows = []
    diag_rows = []
    for x in itertools.product(range(P), repeat=k):
        vals = []
        for e in mons:
            v = 1
            for j in range(k):
                v = (v * pow(x[j], e[j], P)) % P
            vals.append(v)
        # bad iff some pair difference in {2,3,4,5} mod 7
        is_bad = False
        for i in range(k):
            for j in range(i + 1, k):
                d = (x[i] - x[j]) % P
                if d in (2, 3, 4, 5):
                    is_bad = True
                    break
            if is_bad:
                break
        is_diag = all(v == x[0] for v in x)
        if is_bad:
            bad_rows.append(vals)
        if is_diag:
            # P(x,...,x) = 1
            row = vals + [1]
            diag_rows.append(row)
    # augmented matrix: bad rows = 0 ; diag rows = 1
    rows = [r + [0] for r in bad_rows] + diag_rows
    # rank of coefficient part and rank of augmented part
    coeff_rows = [r[:ncols] for r in rows]
    rk = rank_mod7(coeff_rows, ncols)
    rk_aug = rank_mod7(rows, ncols + 1)
    return {
        "k": k,
        "D": D,
        "n_monomials": ncols,
        "bad_points": len(bad_rows),
        "diag_points": len(diag_rows),
        "rank_coeff": rk,
        "rank_augmented": rk_aug,
        "inconsistent": rk_aug > rk,
        "feasible": rk_aug == rk,
    }


# D_min(2,1): D=3 infeasible, D=4 feasible.
d21_D3 = bisect_degrees(2, 3)
d21_D4 = bisect_degrees(2, 4)
# D_min(3,1): D=9 infeasible, D=10 feasible.
d31_D9 = bisect_degrees(3, 9)
d31_D10 = bisect_degrees(3, 10)

out = {
    "agent": "pod1-alggeom",
    "round": 2,
    "workstream": "t1_auxpoly",
    "thrust": "higher-order slice-rank degree-window obstruction (k-variable CLP fitting polynomials)",
    "constants": {
        "vartheta_C7": THETA,
        "vartheta_Cbar7": THETA_BAR,
        "certified_Lean_lower_bound_Theta_C7": LOWER,
        "m_star_vartheta_solves_Gamma7_m_eq_vartheta": m_theta,
        "m_star_lower_solves_Gamma7_m_eq_3.258840066218353": m_lower,
        "Gamma7_at_4_over_5": gamma7(0.8)[0],
        "Gamma7_at_4_over_5_minus_theta": gamma7(0.8)[0] - THETA,
    },
    "gamma7_table": gamma_table,
    "k_variable_AF_floor_rates": af_floor_rates,
    "degree_window_for_beating_theta": windows,
    "exact_d1_D_min_checks": {"k2_D3": d21_D3, "k2_D4": d21_D4, "k3_D9": d31_D9, "k3_D10": d31_D10},
    "theorems": {
        "T1": "For every k>=2, every total-degree k-variable fitting polynomial on (F_7^d)^k has total degree D >= 4d (Alon-Furedi / CN, fixing k-1 blocks to 0).",
        "T2": "For every k<=5, every k-variable fitting polynomial gives slice-rank rate >= Gamma_7(4/k) >= Gamma_7(4/5) = 3.431078... > vartheta(C7). Hence no such k<=5 total-degree slice-rank certificate can prove Theta(C7) < vartheta(C7).",
        "T3": "If a k-variable fitting polynomial gives rate r < vartheta(C7), then k >= 6 and D/d must lie in [k*m(3.258840066218353), k*m(vartheta)); for k=6 this is [4.42178, 4.55054), for k=7 [5.15875, 5.30896), width 0.02146*k. Thus the k>=6 route requires an asymptotically exact (~3%) determination of the minimal fitting degree in a narrow window above the Alon-Furedi floor 4d.",
        "T4": "For per-block degree allocations D_j with sum D, the slice-rank rate max_j Gamma_7(D_j/d) is minimised by equal D_j = D/k (Gamma_7 is strictly increasing), so the symmetric Tao split is rate-optimal for this operation; asymmetric splitting cannot beat vartheta for k<=5 and cannot shrink the k>=6 windows."
    },
    "verdict": "KILL for the total-degree k-variable Croot-Lev-Pach/Tao slice-rank operation as a route below vartheta(C7) for k<=5 (provable rate floor > theta), and a PRECISE OPEN WINDOW (not a candidate) for k>=6: D_min(k,d)/d would have to be pinned inside a ~3%-wide interval above 4d. No candidate passing gate v6 is produced. Exact d=1 checks reproduce D_min(2,1)=4 and D_min(3,1)=10.",
    "is_candidate": False,
    "gate_passed": False,
}

print(json.dumps(out, indent=2, sort_keys=True))
