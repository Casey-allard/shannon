#!/usr/bin/env python3
"""Round-2 seat 10: projection-rank strip theorem and saturated-edge audit.

Question (R2-5 seat 10a): for orthogonal projections P_0,...,P_6 on C^d
with P_b P_{b+1}=0 (indices mod 7), is sum_b rank P_b <= 3 d ?

Facts established by this script (fast, exact / deterministic):
  1. 3d is ATTAINED for every d>=1: take V_0=C^d, V_1=V_6=0, V_2=V_4=X,
     V_3=V_5=X^perp for any subspace X (e.g. dim floor(d/2)).
     Checked numerically for d=1..8.
  2. Every rank vector r in {0..d}^7 with r_b+r_{b+1}<=d (a necessary
     condition from dim(V_b+V_{b+1})<=d) is enumerated.  Number with
     sum > 3d: d=2:1, d=3:7, d=4:29, d=5:91, d=6:? (reported).
  3. d=2 exact impossibility of the only candidate r=(1,...,1): in C^2
     V_{i+1}=V_i^perp forces alternation, and an odd cycle gives
     V_1=V_0 and V_1=V_0^perp at once, contradiction.
  4. Exact saturated-edge closure: when r_i+r_{i+1}=d the geometry forces
     V_{i+1}=V_i^perp.  Propagating these equalities with parity (V=W or
     W^perp) around the cycle rules out a pattern whenever two adjacent
     positive-dimensional V_i,V_{i+1} are forced equal (then V_i perp V_i).
     The script reports how many of the >3d candidate patterns are killed
     by this exact argument, and which survive.
  5. Recorded numerical search (separate script
     search_rank_patterns_recorded.py, not re-run here): projected gradient
     descent on subspace frames for all >3d patterns at d=3 (7 patterns) and
     d=4 (29 patterns) converged only to penalty 0.34660896 (or 0.6932 for
     the all-2 pattern), while known feasible sum-3d patterns reach ~1e-14.
     This is numerical evidence for the theorem, NOT a proof.
No proof of the general d theorem was obtained.  Scope of the statement and
of any proof: orthogonal-projection subfamily only; it does not by itself
cover general PSD strip operators or the POVM protocol.
"""
from __future__ import annotations
import itertools, json, math, os, sys, time
import numpy as np

ROOT = __import__("pathlib").Path(__file__).resolve().parent
OUT = ROOT / "outputs" / "projection_rank.json"


def patterns_above(d, target):
    out = []
    for r in itertools.product(range(d + 1), repeat=7):
        if sum(r) >= target and all(r[b] + r[(b + 1) % 7] <= d for b in range(7)):
            out.append(r)
    return out


def closure_contradiction(r, d):
    """Return (contradiction: bool, reason: str, labels or None).

    Saturated edge i: r_i+r_{i+1}=d -> V_{i+1}=V_i^perp.
    Use union-find with parity on the 7 nodes (0..6).
    """
    parent = list(range(7))
    parity = [0] * 7

    def find(x):
        if parent[x] == x:
            return x, 0
        root, p = find(parent[x])
        parity[x] ^= p
        parent[x] = root
        return root, parity[x]

    def union(a, b, w):
        ra, pa = find(a)
        rb, pb = find(b)
        if ra == rb:
            return (pa ^ pb) == w
        parent[ra] = rb
        parity[ra] = pa ^ pb ^ w
        return True

    for i in range(7):
        if r[i] + r[(i + 1) % 7] == d:
            # V_{i+1} = V_i^perp  (only meaningful when both dims>0;
            # even if one is 0 and d, its complement is 0, consistent)
            if not union(i, (i + 1) % 7, 1):
                return True, "saturated equality inconsistent", None
    # after union, check every adjacent orthogonality constraint
    for i in range(7):
        j = (i + 1) % 7
        if r[i] == 0 or r[j] == 0:
            continue
        ri, pi = find(i)
        rj, pj = find(j)
        if ri == rj and (pi ^ pj) == 0:
            return True, "adjacent positive-dimensional V_%d and V_%d forced equal" % (i, j), None
    labels = [find(i) for i in range(7)]
    return False, "not ruled out by saturation closure", labels


def feasible_3d_construction(d):
    """V0=C^d, V1=V6=0, V2=V4=X, V3=V5=X^perp, dim X=floor(d/2)."""
    a = d // 2
    r = [d, 0, a, d - a, a, d - a, 0]
    # explicit real projections
    U = []
    for b in range(7):
        rb = r[b]
        if rb == 0:
            U.append(np.zeros((d, 0)))
        elif b == 0:
            U.append(np.eye(d)[:, :rb])
        elif b in (2, 4):
            U.append(np.eye(d)[:, :a])
        elif b in (3, 5):
            U.append(np.eye(d)[:, a : a + (d - a)])
    # V_0 and V_2/V_4 use same e_1..e_a; fine (nonadjacent)
    # careful: V0 uses first d columns; for b=0 rb=d -> identity
    P = []
    for Ub in U:
        P.append(Ub @ Ub.T if Ub.shape[1] else np.zeros((d, d)))
    ok = all(
        np.max(np.abs(P[b] @ P[(b + 1) % 7])) < 1e-12 for b in range(7)
    ) and sum(r) == 3 * d
    return {"d": d, "dims": r, "sum": sum(r), "3d": 3 * d, "orthogonality_ok": bool(ok)}


def main():
    t0 = time.time()
    res = {
        "agent": "lq-p4u-w10",
        "round": 2,
        "task": "projection-rank strip theorem: exact facts + saturated-edge audit",
        "attainability_3d": [feasible_3d_construction(d) for d in range(1, 9)],
        "candidate_counts": {},
        "saturated_edge_audit": {},
        "d2_exact": {
            "candidate": [1, 1, 1, 1, 1, 1, 1],
            "impossible": True,
            "reason": "In C^2 V_{i+1}=V_i^perp forces alternation V_1=V_3=V_5=V_0^perp and V_0=V_2=V_4=V_6, but V_6 perp V_0 forces V_0 perp V_0, contradiction.",
        },
        "recorded_numeric_search": {
            "optimizer": "projected gradient descent on orthonormal subspace frames, penalty sum_b ||U_b^H U_{b+1}||_F^2; evidence only, not a proof",
            "known_feasible_sum3d_penalty": "~1e-14 (validated on d=3 pattern (2,1,2,1,2,1,0) and d=2 pattern (1,1,1,0,1,1,1))",
            "d3_above_3d": {
                "count": 7,
                "sums": [10],
                "minimum_penalty_found_all_patterns": 0.346608962341533,
                "realized": 0,
            },
            "d4_above_3d": {
                "count": 29,
                "sums": {"13": 28, "14": 1},
                "minimum_penalty_found_all_patterns": 0.346608962341533,
                "except_all2_penalty": 0.6932179246830656,
                "realized": 0,
            },
            "caveat": "nonconvex local-minimum search; nonzero penalty is not a proof of non-existence. No proof of the general theorem obtained.",
        },
    }
    for d in range(2, 7):
        pats = patterns_above(d, 3 * d + 1)
        res["candidate_counts"][str(d)] = {
            "num_patterns_sum_gt_3d": len(pats),
            "sum_distribution": {
                str(s): sum(1 for r in pats if sum(r) == s) for s in sorted({sum(r) for r in pats})
            },
        }
        audit = []
        killed = 0
        for r in pats:
            contra, why, _ = closure_contradiction(r, d)
            if contra:
                killed += 1
                audit.append({"rank_pattern": list(r), "sum": sum(r), "killed_by_saturation": True, "reason": why})
        res["saturated_edge_audit"][str(d)] = {
            "num_above_3d": len(pats),
            "killed_by_saturated_edge_closure": killed,
            "survivors": len(pats) - killed,
            "killed_patterns": audit,
        }
    res["conclusion"] = {
        "attainability": "sum rank P_b = 3d is attained for every d>=1 (explicit construction verified d=1..8).",
        "upper_bound_known_trivially": "P_b+P_{b+1} is an orthogonal projection <= I, so summing gives 2 sum rank P_b <= 7d, i.e. <= 7d/2 = 3.5d (strictly weaker than 3d).",
        "theorem_status": "NOT PROVED for general d. Exact only for d=2 (the single >3d pattern is impossible); saturated-edge closure kills all d=3 candidates and a subset of d=4/5/6 candidates (see counts). Numerical subspace optimization finds no realization of the surviving >3d patterns at d=3,4. This is evidence only.",
        "scope": "The statement concerns orthogonal projections with P_b P_{b+1}=0 only (a restriction of the strip/POVM problem). Even if proved it bounds only the projection subfamily and does not prove Tr V_{P_a}<=3 for general positive strip operators or alpha*(C7^2)<=10.",
    }
    OUT.parent.mkdir(parents=True, exist_ok=True)
    with open(OUT, "w", encoding="utf-8") as fh:
        json.dump(res, fh, indent=2)
    print(json.dumps({k: res[k] for k in ("candidate_counts", "saturated_edge_audit")}, indent=2)[:3000])
    print("wrote", OUT, "runtime", round(time.time() - t0, 2))


if __name__ == "__main__":
    main()
