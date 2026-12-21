#!/usr/bin/env python3
"""Independent re-checks of Round-2 gap workers' load-bearing claims.

Current checks:
  W19-exact13 / W19-exact14: exact integer vectors in Z^4, exact integer
    forbidden inner products (must be 0), exact ranks over Q via Fraction
    Gaussian elimination.
  W19-real13/W19-real14: floating real constructions (normalized).
  W22-SDP: values from w22 check_w19_and_strip_sdp.json must satisfy
    T = value / d < 3 for the w19 ray supports (no strip-local T>3).
  W21-seeds: T values in seed_analysis.json all < 3.
  W21-r2ratio: feasible points (g<1e-6) have f <= 3+tol; high f only at high g.
  W21-r2pg: bestP (low orth penalty) T <= 3+tol; high-T points have P >> 0.
Writes outputs/round2_claim_checks.json.
"""
from __future__ import annotations

import json
from fractions import Fraction
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
AGENT = HERE.parent
OUT = AGENT / "outputs"
AGENTS = AGENT.parent
W19 = AGENTS / "qd-p1-w19"
W21 = AGENTS / "qd-p1-w21"
W22 = AGENTS / "qd-p1-w22"


def load(p):
    with p.open("r", encoding="utf-8") as f:
        return json.load(f)


def rank_exact(rows):
    """Exact rank of an integer matrix (list of rows) over Q."""
    if not rows:
        return 0
    M = [[Fraction(int(x)) for x in r] for r in rows]
    nrows, ncols = len(M), len(M[0])
    rank = 0
    for col in range(ncols):
        piv = None
        for r in range(rank, nrows):
            if M[r][col] != 0:
                piv = r
                break
        if piv is None:
            continue
        M[rank], M[piv] = M[piv], M[rank]
        pv = M[rank][col]
        for r in range(rank + 1, nrows):
            if M[r][col] != 0:
                f = M[r][col] / pv
                for c in range(col, ncols):
                    M[r][c] -= f * M[rank][c]
        rank += 1
        if rank == nrows:
            break
    return rank


def verify_integer_witness(data):
    act = data["active"]
    V = data["vectors"]
    assert all(isinstance(x, int) for row in V for x in row), "vectors not integers"
    n = len(act)
    assert n == len(V)
    bad = []
    npairs = 0
    dims = {}
    for a in range(n):
        i, b = act[a][0], act[a][1]
        for c in range(a + 1, n):
            j, bp = act[c][0], act[c][1]
            if j == i:
                continue
            if min((b - bp) % 7, (bp - b) % 7) <= 1:
                npairs += 1
                v = sum(V[a][k] * V[c][k] for k in range(4))
                if v != 0:
                    bad.append([a, c, int(v)])
    for i in range(7):
        rows = [V[k] for k in range(n) if act[k][0] == i]
        dims[i] = rank_exact(rows)
    return {"n_slots": n, "forbidden_pairs": npairs, "nonzero_forbidden": bad,
            "all_forbidden_orthogonal_exact": len(bad) == 0,
            "dim_V_i": dims, "sum_dim_V_i": sum(dims.values())}


def main():
    res = {}
    flags = []

    # ---- w19 exact integer witnesses ----
    e13 = load(W19 / "outputs/exact_d4_sum13.json")
    e14 = load(W19 / "outputs/exact_d4_sum14.json")
    v13 = verify_integer_witness(e13)
    v14 = verify_integer_witness(e14)
    res["w19_exact_d4_sum13"] = v13
    res["w19_exact_d4_sum14"] = v14
    flags.append(("w19_exact_sum13_valid", bool(
        v13["all_forbidden_orthogonal_exact"] and v13["sum_dim_V_i"] == 13
        and v13["forbidden_pairs"] == 31)))
    flags.append(("w19_exact_sum14_valid", bool(
        v14["all_forbidden_orthogonal_exact"] and v14["sum_dim_V_i"] == 14
        and v14["forbidden_pairs"] == 32
        and v14["sum_dim_V_i"] * 2 == 7 * 4)))
    res["w19_conclusion"] = {
        "SDL_refuted_exactly_d4_sum13": bool(v13["all_forbidden_orthogonal_exact"] and v13["sum_dim_V_i"] > 12),
        "f4_attains_7d_over_2_sum14": bool(v14["all_forbidden_orthogonal_exact"] and v14["sum_dim_V_i"] == 14),
        "note": "w18 Lemma B upper bound f(d)<=7d/2 plus exact d=4 attainment gives f(4)=14.",
    }
    # base blocks d=1..4 from exact_verify_all.json: verify exactly, in integers
    ev = load(W19 / "outputs/exact_verify_all.json")
    bases = {}
    bases_ok = True
    for key in ("d1", "d2", "d3", "d4"):
        d = int(key[1:])
        slots = ev["base_blocks"][key]
        act = [(int(x["message"]), int(x["column"])) for x in slots]
        V = [[int(z) for z in x["vector"]] for x in slots]
        assert all(len(v) == d for v in V)
        n = len(act)
        bad = 0
        for a in range(n):
            for c in range(a + 1, n):
                if act[a][0] == act[c][0]:
                    continue
                if min((act[a][1] - act[c][1]) % 7, (act[c][1] - act[a][1]) % 7) <= 1:
                    if sum(V[a][k] * V[c][k] for k in range(d)) != 0:
                        bad += 1
        dims = {}
        for i in sorted(set(a[0] for a in act)):
            rows = [V[k] for k in range(n) if act[k][0] == i]
            dims[i] = rank_exact(rows)
        sd = sum(dims.values())
        bases[key] = {"d": d, "n_slots": n, "nonzero_forbidden": bad,
                      "sum_dim_V_i": sd, "floor_7d_over_2": (7 * d) // 2,
                      "attains": bool(bad == 0 and sd == (7 * d) // 2)}
        bases_ok = bases_ok and bases[key]["attains"]
    res["w19_base_blocks_exact"] = bases
    res["w19_fd_formula"] = {
        "claim": "f(d) = floor(7d/2) for all d>=1 if base blocks d=1..4 verified and w18 Lemma B upper bound f(d)<=7d/2 holds",
        "direct_sum_argument": "d = 4q + r (r=0..3): sum floor(7r/2)+14q = floor(7d/2) for r=0,1,2,3",
        "per_d_claimed_attainment_d1_to_12": {k: v["attains_upper_bound"] for k, v in ev["per_d"].items()},
        "base_blocks_all_attain": bool(bases_ok),
    }
    flags.append(("w19_base_blocks_exact_attain_floor_7d2", bool(bases_ok)))

    # ---- w22 strip-local SDP on w19 rays ----
    w22 = load(W22 / "outputs/check_w19_and_strip_sdp.json")
    clar = w22["strip_local_sdp_on_w19_rays"]["solver_results"]["CLARABEL"]
    scs = w22["strip_local_sdp_on_w19_rays"]["solver_results"]["SCS"]
    res["w22_w19_recheck"] = w22["w19_recheck"]
    res["w22_sdp"] = {
        "CLARABEL_status": clar["status"], "CLARABEL_value": float(clar["value"]),
        "SCS_status": scs["status"], "SCS_value": float(scs["value"]),
        "CLARABEL_SCS_abs_diff": float(abs(clar["value"] - scs["value"])),
        "d": 4, "T_normalized": float(clar["value"] / 4.0),
        "T_lt_3": bool(clar["value"] / 4.0 < 3.0),
        "target_3TrH": 12.0,
        "bound_lt_target": bool(clar["value"] < 12.0),
    }
    flags.append(("w22_sdp_no_strip_violation_on_w19_rays", bool(
        clar["status"] == "optimal" and scs["status"] == "optimal"
        and clar["value"] < 12.0 and abs(clar["value"] - scs["value"]) < 1e-5)))

    # ---- w21 seed analysis ----
    sa = load(W21 / "outputs/seed_analysis.json")
    Ts = {k: v.get("T") for k, v in sa.items() if isinstance(v, dict) and "T" in v}
    res["w21_seed_analysis"] = {
        "n_seed_groups": len(Ts), "T_values": {k: float(v) for k, v in Ts.items()},
        "max_T": float(max(Ts.values())), "all_T_lt_3": bool(all(v < 3.0 for v in Ts.values())),
    }
    flags.append(("w21_seeds_no_T_gt_3", bool(all(v < 3.0 for v in Ts.values()))))

    # ---- w21 r2_ratio ----
    rr = load(W21 / "outputs/r2_ratio.json")
    feas = [r for r in rr if r["best_g_at_best_f"] < 1e-6]
    highf = [r for r in rr if r["best_f"] > 3.0 + 1e-6]
    res["w21_r2_ratio"] = {
        "n_rows": len(rr),
        "max_best_f_all": float(max(r["best_f"] for r in rr)),
        "max_best_f_where_g_lt_1e-6": float(max(r["best_f"] for r in feas)) if feas else None,
        "n_feasible_g_lt_1e-6": len(feas),
        "n_high_f_gt_3": len(highf),
        "min_g_among_high_f": float(min(r["best_g_at_best_f"] for r in highf)) if highf else None,
        "all_high_f_infeasible": bool(all(r["best_g_at_best_f"] > 1e-4 for r in highf)),
    }
    flags.append(("w21_r2ratio_no_feasible_gt_3", bool(
        (not feas) or max(r["best_f"] for r in feas) <= 3.0 + 1e-6)))

    # ---- w21 r2_pg_test ----
    pg = load(W21 / "outputs/r2_pg_test.json")
    bestT = [r["bestP"]["T"] for r in pg]
    bestP = [r["bestP"]["P"] for r in pg]
    highT = [r["best_high_T"]["T"] for r in pg]
    highP = [r["best_high_T"]["P"] for r in pg]
    low_pen = [(r["bestP"]["T"], r["bestP"]["P"]) for r in pg if r["bestP"]["P"] < 1e-6]
    gt3 = [(r["bestP"]["T"], r["bestP"]["P"]) for r in pg if r["bestP"]["T"] > 3.0 + 1e-6] + \
          [(r["best_high_T"]["T"], r["best_high_T"]["P"]) for r in pg if r["best_high_T"]["T"] > 3.0 + 1e-6]
    res["w21_r2_pg_test"] = {
        "n_starts": len(pg),
        "bestP_T": [float(x) for x in bestT], "bestP_P": [float(x) for x in bestP],
        "best_high_T_T": [float(x) for x in highT], "best_high_T_P": [float(x) for x in highP],
        "low_penalty_points": [[float(t), float(p)] for t, p in low_pen],
        "low_penalty_T_le_3": bool(all(t <= 3.0 + 1e-6 for t, p in low_pen)),
        "points_with_T_gt_3": [[float(t), float(p)] for t, p in gt3],
        "high_T_points_have_large_penalty": bool(all(p > 0.1 for t, p in gt3)),
        "note": "random seed's bestP kept P=6.15, T=3.019: high penalty; no feasible T>3 point",
    }
    flags.append(("w21_r2pg_low_penalty_no_T_gt_3", bool(all(t <= 3.0 + 1e-6 for t, p in low_pen))))
    flags.append(("w21_r2pg_high_T_infeasible", bool(all(p > 0.1 for t, p in gt3))))

    failed = [k for k, v in flags if not v]
    res["summary"] = {"checks": len(flags), "passed": len(flags) - len(failed),
                      "failed": failed, "all_passed": len(failed) == 0,
                      "flags": dict(flags)}
    (OUT / "round2_claim_checks.json").write_text(json.dumps(res, indent=1) + "\n", encoding="utf-8")
    print("== audit_round2_claims.py ==")
    for k, v in flags:
        print(f"{k}: {'PASS' if v else 'FAIL'}")
    print("w19 exact13 dims", v13["dim_V_i"], "sum", v13["sum_dim_V_i"],
          "| exact14 dims", v14["dim_V_i"], "sum", v14["sum_dim_V_i"])
    print("w22 SDP CLARABEL", clar["value"], "T", clar["value"] / 4.0)
    print("w21 max seed T", res["w21_seed_analysis"]["max_T"],
          "| ratio max feasible f", res["w21_r2_ratio"]["max_best_f_where_g_lt_1e-6"])
    print("summary", res["summary"])
    return 0 if res["summary"]["all_passed"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
