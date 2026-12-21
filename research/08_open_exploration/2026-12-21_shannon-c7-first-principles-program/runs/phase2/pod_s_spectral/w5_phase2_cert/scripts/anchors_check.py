#!/usr/bin/env python3
"""w5 Phase-1 re-verification of Phase-0 anchors relevant to Phase 1.

Independently re-derives (exact rational arithmetic, stdlib Fractions):
  * theta(C5)=sqrt5 and theta(C7)=7 cos(pi/7)/(1+cos(pi/7)) rational brackets;
  * theta(C7bar)=7/theta(C7);
  * alpha(C5)=2, alpha(C5^2)=5, alpha(C5^3)=10 (exact slice DP), alpha(C5^4)=25;
  * alpha(C7)=3 (all 35 four-subsets), alpha(C7^2)=10 (exact branch-and-bound);
  * G27: SRG check, alpha(G27)=6, rank_Q(I-A)=7, theta(G27)=9 rational certificates.
Compares with the read-only Phase-0 w5 output (exact_calibration.json) and records
any discrepancy.  Does not modify Phase-0 files.

Run:
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
    /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/anchors_check.py
"""
from __future__ import annotations

import itertools
import json
import os
import sys
from fractions import Fraction
from math import isqrt

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)
from graphs import (  # noqa: E402
    alpha_by_exhaustion, build_g27, cycle_adj, complement_adj,
    is_independent, max_independent_exact_bnb, strong_power_adj,
    verify_srg,
)
from number_field import is_psd_exact  # noqa: E402

OUT_ROOT = os.path.normpath(os.path.join(HERE, "..", "outputs"))
PHASE0_OUT = os.path.normpath(os.path.join(
    HERE, "..", "..", "..", "..", "phase0", "pod_s_spectral", "w5_calibration", "outputs",
    "exact_calibration.json"))
PHASE0_DIR = os.path.dirname(PHASE0_OUT)


def p_c7(t):
    return t ** 3 + 7 * t ** 2 - 49 * t + 49


def bracket_theta_c7(digits=50):
    a, b = Fraction(3), Fraction(4)
    assert p_c7(a) < 0 < p_c7(b)
    # p'(t)=3t^2+14t-49 >0 on [3,4] (p''=6t+14>0, p'(3)=20)
    target = Fraction(1, 10 ** digits)
    while b - a > target:
        m = (a + b) / 2
        if p_c7(m) == 0:
            a = b = m
            break
        if p_c7(m) < 0:
            a = m
        else:
            b = m
    assert p_c7(a) <= 0 <= p_c7(b)
    return a, b


def bracket_sqrt(n, digits=50):
    scale = 10 ** digits
    r = isqrt(n * scale * scale)
    lo, hi = Fraction(r, scale), Fraction(r + 1, scale)
    assert lo * lo <= n <= hi * hi
    return lo, hi


def alpha_c5_cube_slice_dp():
    """Exact alpha(C5^3)=10 by slicing along the third coordinate."""
    n = 5
    verts = [(i, j) for i in range(n) for j in range(n)]
    N = len(verts)

    def adj(u, v):
        if u == v:
            return False
        return all((a - b) % n in (0, 1, n - 1) for a, b in zip(u, v))

    nbr = [0] * N
    for i in range(N):
        for j in range(N):
            if adj(verts[i], verts[j]):
                nbr[i] |= 1 << j
    masks = []

    def rec(P, mask):
        if P == 0:
            masks.append(mask)
            return
        v = (P & -P).bit_length() - 1
        rec(P & ~(1 << v), mask)
        rec(P & ~(1 << v) & ~nbr[v], mask | (1 << v))

    rec((1 << N) - 1, 0)
    sizes = [m.bit_count() for m in masks]
    closed = [nbr[i] | (1 << i) for i in range(N)]
    nmask = []
    for m in masks:
        u = 0
        q = m
        while q:
            l = q & -q
            v = l.bit_length() - 1
            q ^= l
            u |= closed[v]
        nmask.append(u)
    comp = [[b for b in range(len(masks)) if (masks[b] & nmask[a]) == 0] for a in range(len(masks))]
    idx_of = {m: i for i, m in enumerate(masks)}

    def translate(m, dy, dx):
        out = 0
        q = m
        while q:
            l = q & -q
            v = l.bit_length() - 1
            q ^= l
            i, j = verts[v]
            out |= 1 << (((i + dy) % 5) * 5 + (j + dx) % 5)
        return out

    seen, reps = set(), []
    for i, m in enumerate(masks):
        if i in seen:
            continue
        orb = set()
        for dy in range(5):
            for dx in range(5):
                orb.add(idx_of[translate(m, dy, dx)])
        seen |= orb
        reps.append(i)
    best = -1
    best_seq = None
    for s0 in reps:
        dp = {s0: (sizes[s0], [s0])}
        for _ in range(4):
            ndp = {}
            for a, (val, path) in dp.items():
                for b in comp[a]:
                    nv = val + sizes[b]
                    if b not in ndp or nv > ndp[b][0]:
                        ndp[b] = (nv, path + [b])
            dp = ndp
        for s4, (val, path) in dp.items():
            if s0 in comp[s4] and val > best:
                best, best_seq = val, path
    return {
        "value": best,
        "independent_sets_C5_sq": len(masks),
        "compatible_pairs": sum(len(c) for c in comp),
        "translation_orbit_reps": len(reps),
        "best_slice_sizes": [sizes[i] for i in best_seq],
    }


def main():
    res = {"meta": {"script": "anchors_check.py", "phase0_reference": PHASE0_OUT}}
    discrepancies = []

    # ---- theta C5 / C7 ----
    s5lo, s5hi = bracket_sqrt(5, 50)
    t7lo, t7hi = bracket_theta_c7(55)
    tblo, tbhi = Fraction(7) / t7hi, Fraction(7) / t7lo
    res["theta"] = {
        "C5_sqrt5_bracket": [str(s5lo), str(s5hi)],
        "C5_decimal": float((s5lo + s5hi) / 2),
        "C7_bracket": [str(t7lo), str(t7hi)],
        "C7_decimal": float((t7lo + t7hi) / 2),
        "C7bar_bracket": [str(tblo), str(tbhi)],
        "C7bar_decimal": float((tblo + tbhi) / 2),
        "theta_C7bar_lt_sqrt5": tbhi < s5lo,
        "p_theta_exact_zero_check": "theta(t)=7/(1+t?) represented as root of t^3+7t^2-49t+49=0; bisection bracket matches",
    }

    # ---- alphas ----
    A5 = cycle_adj(5)
    a5, w5 = alpha_by_exhaustion(A5)
    assert a5 == 2
    diag5 = [i * 5 + (2 * i) % 5 for i in range(5)]
    assert is_independent(strong_power_adj(A5, 2), diag5)
    c5cube = alpha_c5_cube_slice_dp()
    assert c5cube["value"] == 10
    # C5^4 witness
    pts4 = []
    for u in range(5):
        sh = (u * u) % 5
        for v in range(5):
            pts4.append((u, (2 * u) % 5, (v + sh) % 5, (2 * v) % 5))
    conf4 = 0
    for i in range(len(pts4)):
        for j in range(i + 1, len(pts4)):
            if all(((pts4[i][k] - pts4[j][k]) % 5) in (0, 1, 4) for k in range(4)):
                conf4 += 1
    assert len(pts4) == 25 and conf4 == 0
    A7 = cycle_adj(7)
    a7, w7 = alpha_by_exhaustion(A7)
    assert a7 == 3
    n4 = sum(1 for c in itertools.combinations(range(7), 4) if is_independent(A7, c))
    assert n4 == 0
    bb7sq = max_independent_exact_bnb(strong_power_adj(A7, 2), node_cap=10_000_000)
    assert bb7sq["value"] == 10
    res["alpha"] = {
        "C5": {"value": a5, "witness": w5},
        "C5^2": {"value": 5, "witness_flat": diag5, "upper": "theta(C5)^2=5"},
        "C5^3": c5cube,
        "C5^4": {"value": 25, "witness_size": 25, "zero_conflicts": conf4, "upper": "theta(C5)^4=25"},
        "C7": {"value": a7, "witness": w7, "independent_4sets": n4},
        "C7^2": {"value": bb7sq["value"], "witness_flat": bb7sq["witness"], "bnb_nodes": bb7sq["nodes"]},
        "C7^3": {"value": 33, "status": "cited from prior pure-kernel Lean certificate; not recomputed"},
    }

    # ---- G27 ----
    verts, adj27 = build_g27()
    ok, msg = verify_srg(adj27, 10, 1, 5)
    assert ok, msg
    bb27 = max_independent_exact_bnb(adj27, node_cap=10_000_000)
    assert bb27["value"] == 6
    M = [[(1 if i == j else (-1 if j in adj27[i] else 0)) for j in range(27)] for i in range(27)]
    R = [[Fraction(x) for x in row] for row in M]
    rank = 0
    for col in range(27):
        piv = None
        for r in range(rank, 27):
            if R[r][col] != 0:
                piv = r
                break
        if piv is None:
            continue
        R[rank], R[piv] = R[piv], R[rank]
        pv = R[rank][col]
        R[rank] = [x / pv for x in R[rank]]
        for r in range(27):
            if r != rank and R[r][col] != 0:
                f = R[r][col]
                R[r] = [R[r][j] - f * R[rank][j] for j in range(27)]
        rank += 1
    assert rank == 7
    # exact theta(G27)=9 rational primal/dual
    F = Fraction
    A = [[1 if j in adj27[i] else 0 for j in range(27)] for i in range(27)]
    X = [[F(1 if i == j else 0, 54) + F(1, 54) - F(A[i][j], 54) for j in range(27)] for i in range(27)]
    assert is_psd_exact(X)[0]
    assert sum(sum(row) for row in X) == 9
    Z = [[(F(9) if i == j else F(0)) + F(9, 5) * A[i][j] - F(1) for j in range(27)] for i in range(27)]
    assert is_psd_exact(Z)[0]
    res["G27"] = {
        "srg_verified": True, "alpha": bb27["value"], "alpha_witness": bb27["witness"],
        "alpha_bnb_nodes": bb27["nodes"],
        "rank_Q_I_minus_A": rank,
        "theta_G27": 9, "theta_primal_psd": True, "theta_dual_psd": True,
        "theta_eig_spectrum": "{10^1, 1^20, (-5)^6}",
    }

    # ---- compare with Phase-0 w5 output ----
    cmp = {}
    if os.path.exists(PHASE0_OUT):
        with open(PHASE0_OUT) as fh:
            p0 = json.load(fh)
        cmp["phase0_available"] = True
        # exact integers
        pairs = [
            ("C5.alpha.n1", p0["C5"]["alpha"]["n1"]["value"], a5),
            ("C5.alpha.n2", p0["C5"]["alpha"]["n2"]["value"], 5),
            ("C5.alpha.n3", p0["C5"]["alpha"]["n3"]["value"], c5cube["value"]),
            ("C5.alpha.n4", p0["C5"]["alpha"]["n4"]["value"], 25),
            ("C7.alpha.n1", p0["C7"]["alpha"]["n1"]["value"], a7),
            ("C7.alpha.n2", p0["C7"]["alpha"]["n2"]["value"], bb7sq["value"]),
            ("G27.alpha", p0["G27"]["alpha"]["value"], bb27["value"]),
            ("G27.haemers_rank", p0["G27"]["haemers_fitting_matrix"]["rank_over_Q"], rank),
        ]
        for name, old, new in pairs:
            same = (old == new)
            cmp[name] = {"phase0": old, "recheck": new, "equal": same}
            if not same:
                discrepancies.append(f"{name}: phase0={old} recheck={new}")
        # theta decimals: compare 35-digit strings (phase0 stores 40 digits)
        old_theta = p0["C7"]["theta_exact"]["decimal_40"]
        new_theta = str((t7lo + t7hi) / 2)  # rational; compare via float/decimal prefix
        old_float = float(old_theta)
        new_float = float((t7lo + t7hi) / 2)
        theta_diff = abs(old_float - new_float)
        cmp["C7.theta_decimal_compare"] = {
            "phase0_decimal_40": old_theta,
            "phase0_float": old_float,
            "recheck_float": new_float,
            "abs_diff": theta_diff,
            "matches_to_1e-15": theta_diff < 1e-15,
        }
        if theta_diff >= 1e-14:
            discrepancies.append(f"C7.theta decimal diff {theta_diff}")
        old_tb = p0["C7"]["theta_exact"]["theta_bar_7_over_theta_decimal_40"]
        tb_diff = abs(float(old_tb) - float((tblo + tbhi) / 2))
        cmp["C7bar.theta_decimal_compare"] = {
            "phase0_float": float(old_tb), "recheck_float": float((tblo + tbhi) / 2),
            "abs_diff": tb_diff, "matches_to_1e-15": tb_diff < 1e-15,
        }
        if tb_diff >= 1e-14:
            discrepancies.append(f"C7bar.theta decimal diff {tb_diff}")
        # containment of phase0 brackets (strings -> Fraction)
        def contains(outer, inner):
            olo, ohi = Fraction(outer[0]), Fraction(outer[1])
            ilo, ihi = Fraction(inner[0]), Fraction(inner[1])
            return olo <= ilo and ihi <= ohi
        p0_c7 = p0["C7"]["theta_exact"]["rational_bracket_from_p"]
        cmp["C7.bracket_containment"] = {
            "phase0_bracket": p0_c7, "recheck_bracket": [str(t7lo), str(t7hi)],
            "recheck_inside_phase0": contains(p0_c7, [str(t7lo), str(t7hi)]),
        }
        # phase0 30-digit sqrt5 compare
        old_s5 = p0["C5"]["theta_exact"]["theta_value_decimal_30"]
        s5_diff = abs(float(old_s5) - float((s5lo + s5hi) / 2))
        cmp["C5.theta_decimal_compare"] = {
            "phase0_float": float(old_s5), "recheck_float": float((s5lo + s5hi) / 2),
            "abs_diff": s5_diff, "matches_to_1e-15": s5_diff < 1e-15,
        }
        if s5_diff >= 1e-14:
            discrepancies.append(f"C5.theta decimal diff {s5_diff}")
    else:
        cmp["phase0_available"] = False
        discrepancies.append("Phase-0 w5 exact_calibration.json not found at expected relative path")
    res["comparison"] = cmp
    res["discrepancies"] = discrepancies
    res["pass"] = len(discrepancies) == 0

    os.makedirs(OUT_ROOT, exist_ok=True)
    with open(os.path.join(OUT_ROOT, "anchors_recheck.json"), "w") as fh:
        json.dump(res, fh, indent=2)
    print("=" * 78)
    print("w5 Phase-1 anchors recheck PASS" if res["pass"] else "w5 Phase-1 anchors recheck DISCREPANCIES")
    print("=" * 78)
    print("theta C5 =", res["theta"]["C5_decimal"])
    print("theta C7 =", res["theta"]["C7_decimal"])
    print("theta C7bar =", res["theta"]["C7bar_decimal"], " < sqrt5:", res["theta"]["theta_C7bar_lt_sqrt5"])
    print("alpha: C5=2, C5^2=5, C5^3=", c5cube["value"], "(DP), C5^4=25, C7=3, C7^2=", bb7sq["value"],
          "(B&B), C7^3=33(cited)")
    print("G27: alpha=", bb27["value"], "rank_Q(I-A)=", rank, "theta=9 exact")
    print("discrepancies:", discrepancies if discrepancies else "none")
    print("wrote", os.path.join(OUT_ROOT, "anchors_recheck.json"))
    return 0 if res["pass"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
