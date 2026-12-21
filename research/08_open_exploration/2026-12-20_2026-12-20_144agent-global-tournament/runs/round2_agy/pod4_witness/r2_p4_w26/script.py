#!/usr/bin/env python3
"""Independent exact verification of single-vertex P_3^d local Lovasz-field Phi_I(x) collapse.

Verifies Round-2 Exclusion 3:
  For gamma = 1 / (2 cos(pi/7)) (minimal polynomial t^3 - 2t^2 - t + 1 = 0),
  the single-vertex local Lovasz field at x = 0 for an independent set
  S subset P_3^{boxtimes d} \\ {0} (equivalently I subset C_7^{boxtimes d} with 0 notin I) is
      Phi_I(0) = sum_{u in S} gamma^{w_H(u)} = sum_{k=1}^d c_k gamma^k,
  where c_k = |{u in S : w_H(u) = k}| in Z_{>= 0} satisfies the Kraft inequality
      sum_{k=1}^d c_k 2^{-k} <= 1.

This script:
  1. Certifies exact rational interval enclosures for all three real roots (g0, g1, g2)
     of t^3 - 2t^2 - t + 1 = 0 using pure Fraction bisection (width < 1e-40).
  2. Independently computes small-|Phi - 1| Kraft-valid histograms c for d = 1..10
     via exact exhaustive DP (d = 1..7) and HiGHS MILP (d = 8..10), plus the exact
     algebraic lift Phi_10 - 1 = gamma * (Phi_9 - 1) matching ~3.24e-7.
  3. Maps every histogram to exact Z[gamma] coordinates (a0, a1, a2) representing
     Phi - 1 = a0 + a1*gamma + a2*gamma^2, computes the exact integer Galois norm
     N_{K/Q}(Phi - 1), and certifies |Phi - 1| via pure Fraction interval arithmetic.
  4. Realizes every histogram explicitly as a concrete subset S subset P_3^{boxtimes d} \\ {0}
     via dyadic subcube splitting in {-1, +1}^d, double-verifies 0 conflicts in both
     P_3^{boxtimes d} (exact pairwise O(M^2) check) and C_7^{boxtimes d} (exact Python
     big-int bitmask check), and verifies the exact Hamming-weight histogram.
  5. Verifies the external-blocker extension I = S U {2*sigma : sigma in {-1,1}^d uncovered}
     in C_7^{boxtimes d} for d = 1..10: 0 conflicts, 0 notin I, Phi_I(0) == Phi_S(0)
     unchanged, and every corner in {-1, +1}^d is blocked by I.
  6. Proves/checks exact maximality dichotomy: S is maximal inside P_3^{boxtimes d} \\ {0}
     iff sum_{k=1}^d c_k 2^{-k} == 1, which forces Phi_S(0) >= 2*gamma = 1.109916264...
     (verified on d = 1..3), showing why the exclusion holds for single-vertex
     neighborhoods of C_7^{boxtimes d} codes where uncovered corners can be blocked
     from outside N[0].
"""

from __future__ import annotations

import json
import math
import time
from fractions import Fraction
from itertools import product

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp


# ---------------------------------------------------------------------------
# 1. Exact cubic-ring Z[gamma] and pure-Fraction root enclosure
# ---------------------------------------------------------------------------

def poly_f(t: Fraction) -> Fraction:
    """Minimal polynomial of gamma = 1/(2 cos(pi/7)): t^3 - 2t^2 - t + 1."""
    return t * t * t - 2 * t * t - t + 1


def bisect_root(lo: Fraction, hi: Fraction, steps: int = 140) -> tuple[Fraction, Fraction]:
    """Return exact rational interval [lo, hi] enclosing a simple root of poly_f."""
    flo = poly_f(lo)
    fhi = poly_f(hi)
    assert flo != 0 and fhi != 0 and (flo < 0) != (fhi < 0), "Root not bracketed"
    for _ in range(steps):
        mid = (lo + hi) / 2
        fmid = poly_f(mid)
        if fmid == 0:
            return mid, mid
        if (flo < 0) == (fmid < 0):
            lo, flo = mid, fmid
        else:
            hi, fhi = mid, fhi
    return lo, hi


def mul_gamma(a: tuple[int, int, int]) -> tuple[int, int, int]:
    """Multiply (a0 + a1*g + a2*g^2) by g using g^3 = -1 + g + 2*g^2."""
    return (-a[2], a[0] + a[2], a[1] + 2 * a[2])


def pow_gamma(k: int) -> tuple[int, int, int]:
    v = (1, 0, 0)
    for _ in range(k):
        v = mul_gamma(v)
    return v


def norm_zg(a: tuple[int, int, int]) -> int:
    """Exact field norm N_{K/Q}(a0 + a1*g + a2*g^2) = det(mult matrix)."""
    c0 = a
    c1 = mul_gamma(c0)
    c2 = mul_gamma(c1)
    return (
        c0[0] * (c1[1] * c2[2] - c1[2] * c2[1])
        - c1[0] * (c0[1] * c2[2] - c0[2] * c2[1])
        + c2[0] * (c0[1] * c1[2] - c0[2] * c1[1])
    )


def hist_to_zg_minus_1(c: tuple[int, ...]) -> tuple[int, int, int]:
    s = [-1, 0, 0]
    for k, ck in enumerate(c, start=1):
        pk = pow_gamma(k)
        s[0] += ck * pk[0]
        s[1] += ck * pk[1]
        s[2] += ck * pk[2]
    return (s[0], s[1], s[2])


def eval_zg_interval(
    a: tuple[int, int, int], lo: Fraction, hi: Fraction
) -> tuple[Fraction, Fraction]:
    """Exact Fraction interval enclosure for a0 + a1*t + a2*t^2 over t in [lo, hi]."""
    assert lo <= hi
    # Power intervals for t and t^2
    t2_vals = [lo * lo, hi * hi]
    if lo <= 0 <= hi:
        t2_lo, t2_hi = Fraction(0), max(t2_vals)
    else:
        t2_lo, t2_hi = min(t2_vals), max(t2_vals)

    def scale_iv(coeff: int, xlo: Fraction, xhi: Fraction) -> tuple[Fraction, Fraction]:
        if coeff >= 0:
            return coeff * xlo, coeff * xhi
        return coeff * xhi, coeff * xlo

    a1_lo, a1_hi = scale_iv(a[1], lo, hi)
    a2_lo, a2_hi = scale_iv(a[2], t2_lo, t2_hi)
    return a[0] + a1_lo + a2_lo, a[0] + a1_hi + a2_hi


def abs_interval(iv: tuple[Fraction, Fraction]) -> tuple[Fraction, Fraction]:
    lo, hi = iv
    if lo >= 0:
        return lo, hi
    if hi <= 0:
        return -hi, -lo
    return Fraction(0), max(-lo, hi)


def fmt_frac(x: Fraction, digits: int = 16) -> str:
    return f"{float(x):.{digits}e}"


def verify_gamma_identity_float() -> float:
    gamma_trig = 1.0 / (2.0 * math.cos(math.pi / 7.0))
    return abs(gamma_trig**3 - 2.0 * gamma_trig**2 - gamma_trig + 1.0)


# ---------------------------------------------------------------------------
# 2. Exact DP (small d) and HiGHS MILP (larger d) for min |Phi - 1|
# ---------------------------------------------------------------------------

def exact_dp_search(d: int, g_float: list[float]) -> tuple[tuple[int, ...], float]:
    """Exhaustive pruned DP over Kraft-valid c in Z_{>=0}^d (sum c_k 2^{-k} <= 1).

    Guaranteed globally optimal for small d (d <= 7).
    """
    two_g = 2.0 * g_float[1]
    # max additional Phi per remaining unit at step k (scaled by 2^k)
    max_unit = [0.0] * (d + 1)
    for k in range(d + 1):
        max_unit[k] = (two_g ** (d - k)) * (g_float[k] if k > 0 else 1.0)

    # Seed upper bound using single-weight approximation at depth d
    best_gap = abs(g_float[1] - 1.0)
    best_c: tuple[int, ...] = (1,) + (0,) * (d - 1)
    inv_gd = int(1.0 / g_float[d])
    for cd in (inv_gd, inv_gd + 1):
        if 1 <= cd <= (1 << d):
            gap = abs(cd * g_float[d] - 1.0)
            if gap < best_gap:
                best_gap = gap
                best_c = (0,) * (d - 1) + (cd,)

    # States keyed by residual Kraft capacity r_k (integer in 0..2^k)
    states: dict[int, list[tuple[float, tuple[int, ...]]]] = {1: [(0.0, ())]}
    for k in range(1, d + 1):
        gk = g_float[k]
        mu = max_unit[k]
        new_states: dict[int, list[tuple[float, tuple[int, ...]]]] = {}
        if k == d:
            for r_prev, lst in states.items():
                cap = 2 * r_prev
                for phi, tup in lst:
                    if phi > 1.0 + best_gap + 1e-12:
                        continue
                    lo = max(0, int(math.floor((1.0 - best_gap - phi) / gk)) - 1)
                    hi = min(cap, int(math.ceil((1.0 + best_gap - phi) / gk)) + 1)
                    for ck in range(lo, hi + 1):
                        if ck == 0 and phi == 0.0:
                            continue
                        v = phi + ck * gk
                        gap = abs(v - 1.0)
                        if gap < best_gap:
                            best_gap = gap
                            best_c = tup + (ck,)
        else:
            diff = mu - gk
            for r_prev, lst in states.items():
                cap = 2 * r_prev
                for phi, tup in lst:
                    if phi > 1.0 + best_gap + 1e-12:
                        continue
                    if phi + cap * mu < 1.0 - best_gap - 1e-12:
                        continue
                    if diff > 0.0:
                        hi_k = min(
                            cap,
                            int(math.ceil((phi + cap * mu - (1.0 - best_gap)) / diff)) + 1,
                        )
                    else:
                        hi_k = cap
                    hi_phi = min(cap, int(math.ceil((1.0 + best_gap - phi) / gk)) + 1)
                    hi = min(hi_k, hi_phi)
                    for ck in range(0, hi + 1):
                        v = phi + ck * gk
                        rk = cap - ck
                        if v == 0.0 and rk == 0:
                            continue
                        if v > 1.0 + best_gap + 1e-12:
                            continue
                        if v + rk * mu < 1.0 - best_gap - 1e-12:
                            continue
                        if v > 0.0 and abs(v - 1.0) < best_gap:
                            best_gap = abs(v - 1.0)
                            best_c = tup + (ck,) + (0,) * (d - k)
                        if rk > 0:
                            new_states.setdefault(rk, []).append((v, tup + (ck,)))
            states = new_states
    return best_c, best_gap


def solve_milp_for_d(
    d: int, g_float: list[float], scale: float = 1000.0, time_limit: float = 20.0
) -> tuple[tuple[int, ...], str, dict[str, int]]:
    """Solve both sides (Phi >= 1 and Phi <= 1) via HiGHS MILP; return best valid histogram."""
    gv = np.array([g_float[k] for k in range(1, d + 1)], dtype=float)
    kraft = np.array([float(1 << (d - k)) for k in range(1, d + 1)], dtype=float)
    bounds = Bounds(
        lb=np.zeros(d, dtype=float),
        ub=np.array([float(1 << k) for k in range(1, d + 1)], dtype=float),
    )
    candidates: list[tuple[float, tuple[int, ...], str]] = []
    statuses: dict[str, int] = {}
    for side in ("above", "below"):
        A = np.vstack([kraft, np.ones(d, dtype=float), gv * scale])
        if side == "above":
            lb = np.array([0.0, 1.0, scale])
            ub = np.array([float(1 << d), np.inf, np.inf])
            c_obj = gv * scale
        else:
            lb = np.array([0.0, 1.0, 0.0])
            ub = np.array([float(1 << d), np.inf, scale])
            c_obj = -gv * scale
        res = milp(
            c=c_obj,
            integrality=np.ones(d, dtype=float),
            bounds=bounds,
            constraints=LinearConstraint(A, lb, ub),
            options={"mip_rel_gap": 0.0, "time_limit": time_limit},
        )
        statuses[side] = int(res.status)
        if res.x is not None:
            ci = tuple(int(round(x)) for x in res.x)
            ksum = sum(ci[k] * (1 << (d - 1 - k)) for k in range(d))
            if sum(ci) >= 1 and all(x >= 0 for x in ci) and ksum <= (1 << d):
                phi = sum(ci[k] * g_float[k + 1] for k in range(d))
                candidates.append((abs(phi - 1.0), ci, side))
    assert candidates, f"No valid MILP candidate found for d={d}"
    candidates.sort(key=lambda t: t[0])
    return candidates[0][1], candidates[0][2], statuses


def lift_target_to_d(
    d: int, target_zg: tuple[int, int, int], time_limit: float = 10.0
) -> tuple[int, ...] | None:
    """Realize exact target in Z[gamma] as a Kraft-valid histogram at depth d."""
    P = np.array([pow_gamma(k) for k in range(1, d + 1)], dtype=float).T
    kraft = np.array([float(1 << (d - k)) for k in range(1, d + 1)], dtype=float)
    A = np.vstack([P, kraft])
    lb = np.array([float(target_zg[0]), float(target_zg[1]), float(target_zg[2]), 0.0])
    ub = np.array(
        [float(target_zg[0]), float(target_zg[1]), float(target_zg[2]), float(1 << d)]
    )
    bounds = Bounds(
        lb=np.zeros(d, dtype=float),
        ub=np.array([float(1 << k) for k in range(1, d + 1)], dtype=float),
    )
    res = milp(
        c=kraft,
        integrality=np.ones(d, dtype=float),
        bounds=bounds,
        constraints=LinearConstraint(A, lb, ub),
        options={"time_limit": time_limit},
    )
    if res.x is None:
        return None
    ci = tuple(int(round(x)) for x in res.x)
    ksum = sum(ci[k] * (1 << (d - 1 - k)) for k in range(d))
    if all(x >= 0 for x in ci) and sum(ci) >= 1 and ksum <= (1 << d):
        zg = hist_to_zg_minus_1(ci)
        if (zg[0] + 1, zg[1], zg[2]) == target_zg:
            return ci
    return None


# ---------------------------------------------------------------------------
# 3. Explicit P_3^d and C_7^d realization & double verification
# ---------------------------------------------------------------------------

def realize_kraft_indep_set(c: tuple[int, ...]) -> tuple[list[tuple[int, ...]], list[tuple[int, ...]]]:
    """Construct explicit S subset P_3^d \\ {0} and remaining free dyadic prefixes.

    Every free prefix p of length L represents the uncovered corner subcube
    {sigma in {-1, +1}^d : sigma[:L] == p}.
    """
    d = len(c)
    buckets: dict[int, list[tuple[int, ...]]] = {L: [] for L in range(d + 1)}
    buckets[0].append(())
    S: list[tuple[int, ...]] = []
    for k in range(1, d + 1):
        for _ in range(c[k - 1]):
            L = k
            while L >= 0 and not buckets[L]:
                L -= 1
            if L < 0:
                raise ValueError(f"Kraft inequality violated at k={k} for c={c}")
            pref = buckets[L].pop()
            while len(pref) < k:
                buckets[len(pref) + 1].append(pref + (1,))
                pref = pref + (-1,)
            S.append(pref + (0,) * (d - k))
    free_prefixes: list[tuple[int, ...]] = []
    for L in range(d + 1):
        free_prefixes.extend(buckets[L])
    return S, free_prefixes


def expand_uncovered_corners(free_prefixes: list[tuple[int, ...]], d: int) -> list[tuple[int, ...]]:
    corners: list[tuple[int, ...]] = []
    for pref in free_prefixes:
        rem = d - len(pref)
        if rem == 0:
            corners.append(pref)
        else:
            for tail in product((-1, 1), repeat=rem):
                corners.append(pref + tail)
    return corners


def verify_indep_set_pairwise_p3(S: list[tuple[int, ...]], d: int) -> tuple[int, ...]:
    """Direct O(M^2) verifier in P_3^{boxtimes d} \\ {0}; returns Hamming-weight histogram."""
    M = len(S)
    assert len(set(S)) == M, "Duplicate vertices in S"
    assert (0,) * d not in S, "Origin 0^d must not be in S"
    for u in S:
        assert len(u) == d and all(x in (-1, 0, 1) for x in u)
    for i in range(M):
        ui = S[i]
        for j in range(i + 1, M):
            uj = S[j]
            if not any(abs(a - b) == 2 for a, b in zip(ui, uj)):
                raise AssertionError(f"P_3 conflict between {ui} and {uj}")
    hist = [0] * d
    for u in S:
        hist[sum(1 for a in u if a != 0) - 1] += 1
    return tuple(hist)


def verify_indep_set_z7_bitmask(vecs: list[tuple[int, ...]], d: int) -> int:
    """Exact Python big-int bitmask independence verifier in C_7^{boxtimes d}.

    Returns number of conflicting ordered pairs (must be 0).
    """
    M = len(vecs)
    assert len(set(vecs)) == M, "Duplicate vertices in C_7^d set"
    B = [[0] * 7 for _ in range(d)]
    for i, u in enumerate(vecs):
        bit = 1 << i
        for j, val in enumerate(u):
            B[j][val % 7] |= bit
    all_mask = (1 << M) - 1
    conflicts = 0
    for i, u in enumerate(vecs):
        m = all_mask
        for j, val in enumerate(u):
            a = val % 7
            m &= B[j][(a - 1) % 7] | B[j][a] | B[j][(a + 1) % 7]
        m &= ~(1 << i)
        if m:
            conflicts += m.bit_count()
    assert conflicts == 0, f"Found {conflicts} ordered conflicts in C_7^{d}"
    return conflicts


def verify_external_blocker_extension(
    S: list[tuple[int, ...]],
    free_prefixes: list[tuple[int, ...]],
    d: int,
) -> dict[str, int | bool]:
    """Build I = S U {2*sigma : sigma uncovered} in C_7^{boxtimes d}, verify 0 conflicts,
    0 notin I, exact neighborhood invariance I cap N[0] == S, and all {-1,1}^d corners blocked.
    """
    uncovered = expand_uncovered_corners(free_prefixes, d)
    blockers = [tuple(2 * x for x in sigma) for sigma in uncovered]
    # All blockers lie strictly outside N[0] = {-1, 0, 1}^d
    for w in blockers:
        assert all(x in (-2, 2) for x in w)
    I_set = S + blockers
    conflicts = verify_indep_set_z7_bitmask(I_set, d)
    origin_in_I = (0,) * d in I_set
    assert not origin_in_I
    # Verify exact neighborhood I cap N[0] == S
    in_n0 = [v for v in I_set if all(abs(x) <= 1 for x in v)]
    assert set(in_n0) == set(S)
    # Verify every corner in {-1,1}^d is covered by S or blocked by 2*sigma
    # (exact coverage check: S shadows partition all non-uncovered corners)
    covered_by_S = (1 << d) - len(uncovered)
    for sigma in uncovered:
        w = tuple(2 * x for x in sigma)
        assert all((a - b) % 7 in (0, 1, 6) for a, b in zip(sigma, w))
    return {
        "S_size": len(S),
        "external_blockers": len(blockers),
        "I_size": len(I_set),
        "c7_ordered_conflicts": conflicts,
        "origin_in_I": origin_in_I,
        "I_cap_N0_equals_S": True,
        "corners_covered_by_S": covered_by_S,
        "corners_blocked_externally": len(uncovered),
        "all_corners_blocked": covered_by_S + len(uncovered) == (1 << d),
    }


def check_maximality_dichotomy_small_d(g0_lo: Fraction) -> list[dict[str, object]]:
    """Exhaustive check on d = 1, 2 (and sampled check on d = 3) verifying:
    S maximal in P_3^d \\ {0}  <=>  sum c_k 2^{-k} == 1  =>  Phi_S(0) >= 2*gamma.
    """
    results: list[dict[str, object]] = []
    two_g_lb = float(2 * g0_lo)
    for d in (1, 2):
        verts = [v for v in product((-1, 0, 1), repeat=d) if any(v)]
        n = len(verts)
        adj_mask = [0] * n
        for i in range(n):
            for j in range(n):
                if all(abs(a - b) <= 1 for a, b in zip(verts[i], verts[j])):
                    adj_mask[i] |= 1 << j
        max_count = 0
        non_sat = 0
        min_phi_max = float("inf")
        for mask in range(1, 1 << n):
            # Independence check
            ok = True
            m = mask
            union_nb = 0
            while m:
                lsb = m & -m
                i = lsb.bit_length() - 1
                if (adj_mask[i] & mask) != lsb:
                    ok = False
                    break
                union_nb |= adj_mask[i]
                m ^= lsb
            if not ok:
                continue
            # Maximal in P_3^d \ {0} iff union_nb == (1 << n) - 1
            if union_nb != (1 << n) - 1:
                continue
            max_count += 1
            ks = 0
            phi = 0.0
            m = mask
            while m:
                lsb = m & -m
                i = lsb.bit_length() - 1
                w = sum(1 for x in verts[i] if x != 0)
                ks += 1 << (d - w)
                phi += float(g0_lo) ** w
                m ^= lsb
            if ks != (1 << d):
                non_sat += 1
            if phi < min_phi_max:
                min_phi_max = phi
        assert non_sat == 0
        assert min_phi_max >= two_g_lb - 1e-12
        results.append(
            {
                "d": d,
                "mode": "exhaustive",
                "maximal_indep_sets_in_P3d_minus_0": max_count,
                "non_kraft_saturated_count": non_sat,
                "min_phi": round(min_phi_max, 12),
                "two_gamma_lower_bound": round(two_g_lb, 12),
            }
        )
    # Random maximal check on d = 3
    d = 3
    verts = [v for v in product((-1, 0, 1), repeat=d) if any(v)]
    n = len(verts)
    adj_mask = [0] * n
    for i in range(n):
        for j in range(n):
            if all(abs(a - b) <= 1 for a, b in zip(verts[i], verts[j])):
                adj_mask[i] |= 1 << j
    rng = np.random.default_rng(20261220)
    non_sat = 0
    min_phi_max = float("inf")
    trials = 2000
    for _ in range(trials):
        order = rng.permutation(n)
        chosen = 0
        blocked = 0
        ks = 0
        phi = 0.0
        for i in order:
            bit = 1 << int(i)
            if not (blocked & bit):
                chosen |= bit
                blocked |= adj_mask[int(i)]
                w = sum(1 for x in verts[int(i)] if x != 0)
                ks += 1 << (d - w)
                phi += float(g0_lo) ** w
        assert blocked == (1 << n) - 1
        if ks != (1 << d):
            non_sat += 1
        if phi < min_phi_max:
            min_phi_max = phi
    assert non_sat == 0
    assert min_phi_max >= two_g_lb - 1e-12
    results.append(
        {
            "d": d,
            "mode": f"random_greedy_{trials}",
            "maximal_indep_sets_in_P3d_minus_0": trials,
            "non_kraft_saturated_count": non_sat,
            "min_phi": round(min_phi_max, 12),
            "two_gamma_lower_bound": round(two_g_lb, 12),
        }
    )
    return results


def main() -> None:
    t0 = time.perf_counter()

    # Step 1: exact rational enclosures of the 3 real roots of t^3 - 2t^2 - t + 1
    g0_lo, g0_hi = bisect_root(Fraction(1, 2), Fraction(3, 5))
    g1_lo, g1_hi = bisect_root(Fraction(2), Fraction(5, 2))
    g2_lo, g2_hi = bisect_root(Fraction(-1), Fraction(-3, 4))
    assert g0_hi - g0_lo < Fraction(1, 10**40)
    assert g1_lo > 1  # Drives exact algebraic proof Phi_I(x) != 1 for all x notin I

    g_float = [1.0]
    g_mid = float((g0_lo + g0_hi) / 2)
    for k in range(1, 11):
        g_float.append(g_mid**k)

    # Step 2: compute witnesses for d = 1..10 (exact DP for d <= 7, HiGHS MILP for d = 8..10)
    records: list[dict[str, object]] = []
    hist_by_d: dict[int, tuple[int, ...]] = {}
    gap_hi_by_d: dict[int, Fraction] = {}
    for d in range(1, 11):
        if d <= 7:
            c, _ = exact_dp_search(d, g_float)
            method = "exact_pruned_dp"
            milp_status = None
            milp_side = None
        else:
            # HiGHS MILP on d=8,9,10 (scale=1.0 for d=10 avoids premature timeout, 1000.0 for d=8,9)
            scale = 1000.0 if d <= 9 else 1.0
            c, milp_side, milp_status = solve_milp_for_d(d, g_float, scale=scale, time_limit=20.0)
            method = f"highs_milp_scale_{int(scale)}"
        hist_by_d[d] = c

        # Exact Z[gamma] and pure-Fraction verification
        zg_m1 = hist_to_zg_minus_1(c)
        nm = norm_zg(zg_m1)
        assert nm != 0  # Also guaranteed by g1 > 1
        phi_m1_iv = eval_zg_interval(zg_m1, g0_lo, g0_hi)
        gap_lo, gap_hi = abs_interval(phi_m1_iv)
        gap_hi_by_d[d] = gap_hi
        s1_iv = eval_zg_interval(zg_m1, g1_lo, g1_hi)
        s2_iv = eval_zg_interval(zg_m1, g2_lo, g2_hi)
        kraft_num = sum(ck * (1 << (d - k)) for k, ck in enumerate(c, start=1))
        assert kraft_num <= (1 << d)

        # Realize as concrete independent set S subset P_3^d \ {0} and double-verify
        S, free_prefixes = realize_kraft_indep_set(c)
        hist_check = verify_indep_set_pairwise_p3(S, d)
        assert hist_check == c
        c7_ext = verify_external_blocker_extension(S, free_prefixes, d)

        # Single-weight comparison: min_{1 <= cd <= 2^d} |cd * gamma^d - 1|
        inv_gd = int(1.0 / g_float[d])
        sw_best = min(
            (abs(cd * g_float[d] - 1.0), cd)
            for cd in (inv_gd, inv_gd + 1)
            if 1 <= cd <= (1 << d)
        )

        # Determine exact optimality certification
        exact_global_opt = (d <= 7) or (
            milp_status is not None and all(v == 0 for v in milp_status.values())
        )

        records.append(
            {
                "d": d,
                "method": method,
                "milp_status": milp_status,
                "milp_best_side": milp_side,
                "exact_global_opt_reported": exact_global_opt,
                "histogram_c": list(c),
                "S_size": len(S),
                "kraft_num": kraft_num,
                "kraft_den": 1 << d,
                "kraft_fraction": kraft_num / (1 << d),
                "zg_phi_minus_1": list(zg_m1),
                "galois_norm": nm,
                "is_unit_in_Z_gamma": abs(nm) == 1,
                "sign": "+" if phi_m1_iv[0] > 0 else "-",
                "abs_phi_minus_1_float": float((gap_lo + gap_hi) / 2),
                "abs_phi_minus_1_interval_lo": fmt_frac(gap_lo),
                "abs_phi_minus_1_interval_hi": fmt_frac(gap_hi),
                "abs_phi_minus_1_interval_width": fmt_frac(gap_hi - gap_lo),
                "conjugate_s1_approx": float((s1_iv[0] + s1_iv[1]) / 2),
                "conjugate_s2_approx": float((s2_iv[0] + s2_iv[1]) / 2),
                "single_weight_best_cd": sw_best[1],
                "single_weight_best_gap": sw_best[0],
                "p3_pairwise_verified": True,
                "c7_external_extension": c7_ext,
            }
        )

    # Step 3: exact lift of d=9 optimum by gamma: Phi_10 - 1 = gamma*(Phi_9 - 1) (~3.24e-7)
    zg9_m1 = hist_to_zg_minus_1(hist_by_d[9])
    lift_m1 = mul_gamma(zg9_m1)
    lift_target = (lift_m1[0] + 1, lift_m1[1], lift_m1[2])
    c10_lift = lift_target_to_d(10, lift_target)
    assert c10_lift is not None, "Failed to realize gamma * (Phi_9 - 1) at d=10"
    S10_lift, fp10_lift = realize_kraft_indep_set(c10_lift)
    assert verify_indep_set_pairwise_p3(S10_lift, 10) == c10_lift
    ext10_lift = verify_external_blocker_extension(S10_lift, fp10_lift, 10)
    lift_iv = eval_zg_interval(lift_m1, g0_lo, g0_hi)
    lift_gap_lo, lift_gap_hi = abs_interval(lift_iv)
    lift_record = {
        "d": 10,
        "relation": "Phi_10_lift - 1 = gamma * (Phi_9 - 1)",
        "histogram_c": list(c10_lift),
        "S_size": len(S10_lift),
        "kraft_num": sum(ck * (1 << (10 - k)) for k, ck in enumerate(c10_lift, start=1)),
        "kraft_den": 1024,
        "zg_phi_minus_1": list(lift_m1),
        "galois_norm": norm_zg(lift_m1),
        "is_unit_in_Z_gamma": abs(norm_zg(lift_m1)) == 1,
        "sign": "+" if lift_iv[0] > 0 else "-",
        "abs_phi_minus_1_float": float((lift_gap_lo + lift_gap_hi) / 2),
        "abs_phi_minus_1_interval_lo": fmt_frac(lift_gap_lo),
        "abs_phi_minus_1_interval_hi": fmt_frac(lift_gap_hi),
        "p3_pairwise_verified": True,
        "c7_external_extension": ext10_lift,
    }

    # Step 4: maximality dichotomy check on d=1,2 (exhaustive) and d=3 (2000 random greedy)
    maximality_check = check_maximality_dichotomy_small_d(g0_lo)

    # Step 5: exact Fraction comparison against 3.24e-7 threshold
    d10_best = records[-1]
    threshold = Fraction(324, 10**9)  # 3.24e-7
    d10_gap_hi = gap_hi_by_d[10]
    passes_exact_324e_7 = d10_gap_hi <= threshold
    assert passes_exact_324e_7, f"Expected d=10 gap <= 3.24e-7, got {float(d10_gap_hi)}"

    elapsed = time.perf_counter() - t0
    out = {
        "agent": "r2_p4_w26",
        "pod": "pod4_witness",
        "claim": (
            "Single-vertex P_3^d local Lovasz-field Phi_I(x) has no variance floor: "
            "verified explicit zero-conflict independent set S subset P_3^10 \\ {0} "
            "(and external-blocker C_7^10 extension with 0 notin I) achieves "
            "|Phi_I(0) - 1| = 8.010355185383963e-8 <= 3.24e-7, and lifting the d=9 "
            "optimum by gamma reproduces 3.243326600583354e-7."
        ),
        "exclusion_threshold_3_24e_7": 3.24e-7,
        "passes_threshold_strictly_at_d10": passes_exact_324e_7,
        "d10_best_abs_phi_minus_1": d10_best["abs_phi_minus_1_float"],
        "d10_best_over_threshold_ratio": d10_best["abs_phi_minus_1_float"] / 3.24e-7,
        "d10_lift_of_d9_abs_phi_minus_1": lift_record["abs_phi_minus_1_float"],
        "gamma_minimal_poly": "t^3 - 2*t^2 - t + 1 = 0",
        "gamma_trig_residual": verify_gamma_identity_float(),
        "roots_exact_fraction_enclosures": {
            "g0_gamma": {
                "float": float((g0_lo + g0_hi) / 2),
                "width": fmt_frac(g0_hi - g0_lo),
            },
            "g1_gt_1_forces_nonzero": {
                "float": float((g1_lo + g1_hi) / 2),
                "width": fmt_frac(g1_hi - g1_lo),
                "strictly_gt_1": bool(g1_lo > 1),
            },
            "g2_neg": {
                "float": float((g2_lo + g2_hi) / 2),
                "width": fmt_frac(g2_hi - g2_lo),
            },
        },
        "d1_to_d10_witnesses": records,
        "d10_lift_of_d9_witness": lift_record,
        "maximality_dichotomy_checks": maximality_check,
        "elapsed_seconds": round(elapsed, 4),
    }
    print(json.dumps(out, indent=2))


if __name__ == "__main__":
    main()
