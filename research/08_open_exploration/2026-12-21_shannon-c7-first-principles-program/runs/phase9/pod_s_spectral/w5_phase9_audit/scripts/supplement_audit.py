#!/usr/bin/env python3
"""w5 Phase-9 supplement: verify late w2 outputs and lead n3 npy candidate (fast)."""
from __future__ import annotations
import itertools, json, math, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
OUT_ROOT = os.path.normpath(os.path.join(HERE, "..", "outputs"))
POD = os.path.normpath(os.path.join(HERE, "..", ".."))
CAMPAIGN = os.path.normpath(os.path.join(HERE, "..", "..", "..", "..", ".."))
P = 7; B = [0, 1, 2, 5, 6]
THETA = 7 * math.cos(math.pi / 7) / (1 + math.cos(math.pi / 7))
W1 = np.eye(7) + (1 / (2 * math.cos(math.pi / 7))) * np.array(
    [[1 if (i - j) % 7 in (1, 6) else 0 for j in range(7)] for i in range(7)])
def fre(p, n):
    st = list(itertools.product(range(P), repeat=n)); mx = 0.0
    for f in itertools.product(B, repeat=n):
        if all(v == 0 for v in f): continue
        val = sum(p[i] * np.exp(-2j * math.pi * sum(f[j] * st[i][j] for j in range(n)) / P) for i in range(len(st)))
        mx = max(mx, abs(val))
    return mx
def wres(p, n):
    arr = p.reshape([7] * n)
    for ax in range(n):
        arr = np.moveaxis(np.tensordot(W1, arr, axes=([0], [ax])), 0, ax)
    return float(np.max(np.abs(arr - THETA ** (-n))))
def H(p):
    return -sum(float(x) * math.log(float(x)) for x in p if x > 1e-15)
def main():
    out = {"checks": {}, "discrepancies": []}
    auditp = os.path.join(OUT_ROOT, "verify_phase9_audit.json")
    with open(auditp) as fh: base = json.load(fh)
    # lead n3 sparse candidate
    lp = os.path.join(POD, "lead", "outputs", "n3_best_sparse.npy")
    if os.path.exists(lp):
        p = np.load(lp); q2 = float(np.sum(p * p)); h = H(p); target = 7 ** (-2.0)
        rec = {"shape": list(p.shape), "sum": float(p.sum()), "min": float(p.min()), "max_p": float(p.max()),
               "theta_inv3": THETA ** -3, "p_max_le_theta_inv3": bool(p.max() <= THETA ** -3 + 1e-10),
               "collision": q2, "target_collision": target, "collision_below_target": q2 < target,
               "H": h, "target_H": 2 * math.log(7), "H_above_target": h > 2 * math.log(7) - 1e-10,
               "fourier_res": fre(p, 3), "W3p_res": wres(p, 3),
               "support": int(np.sum(p > 1e-9))}
        rec["in_face_numeric"] = bool(p.min() >= -1e-10 and abs(p.sum() - 1) < 1e-9 and rec["fourier_res"] < 1e-8 and rec["W3p_res"] < 1e-8)
        out["checks"]["lead_n3_best_sparse"] = rec
        if not rec["collision_below_target"] or not rec["in_face_numeric"]:
            out["discrepancies"].append("lead n3 sparse candidate fails collision/face check")
    # w2 structured/outputs consistency
    w2d = os.path.join(POD, "w2_counterexample_search", "outputs")
    if os.path.exists(os.path.join(w2d, "02_structured.json")):
        s = json.load(open(os.path.join(w2d, "02_structured.json")))
        checks = {}
        for k in ("p2_maxcollision_x_p1", "p2_maxcollision_x_p2_maxcollision", "p2_minentropy_x_p1", "p2_minentropy_x_p2_minentropy", "p1_tensor4"):
            if k in s:
                checks[k] = {kk: s[k].get(kk) for kk in ("n", "H", "collision", "passes_H_floor", "passes_collision_target")}
        out["checks"]["w2_structured"] = {
            "factor_values": {k: s.get(k) for k in ("p1", "p2_maxcollision", "p2_minentropy")},
            "products": checks,
            "hyperplane_n3": s.get("hyperplane_n3"),
            "targets_check": s.get("targets_check"),
            "all_products_pass": all(v.get("passes_H_floor") and v.get("passes_collision_target") for v in checks.values()),
        }
    if os.path.exists(os.path.join(w2d, "03_collision_ascent_n3.json")):
        a = json.load(open(os.path.join(w2d, "03_collision_ascent_n3.json")))
        out["checks"]["w2_collision_ascent_n3"] = {
            "n": a["n"], "starts": a["starts"], "best_collision": a["best_collision"],
            "best_H": a["best_H"], "best_is_hyperplane_p_H": a["best_is_hyperplane_p_H"],
            "counterexample_found": a["counterexample_found"], "note": a.get("note"),
            "matches_target": abs(a["best_collision"] - 1 / 49) < 1e-12,
        }
        if a["counterexample_found"]:
            out["discrepancies"].append("w2 reports n3 counterexample (requires manual audit)")
    if os.path.exists(os.path.join(w2d, "01_sparse_support_search.json")):
        ss = json.load(open(os.path.join(w2d, "01_sparse_support_search.json")))
        out["checks"]["w2_sparse_support_search"] = {
            "n2_sizes_tested": sorted(ss.get("2", {}).keys(), key=int),
            "n3_sizes_tested": sorted(ss.get("3", {}).keys(), key=int),
            "any_feasible_nonneg_n2": any(v.get("feasible_nonneg", 0) > 0 for v in ss.get("2", {}).values()),
            "any_feasible_nonneg_n3": any(v.get("feasible_nonneg", 0) > 0 for v in ss.get("3", {}).values()),
            "best_residual_n2": min((v.get("best_residual", 1) for v in ss.get("2", {}).values()), default=None),
            "note": "Random support trials; no nonnegative face point found except residual-0 nullspace at n2 size25 but feasible_nonneg=0; not exhaustive.",
        }
    base.setdefault("checks", {}).update(out["checks"])
    base.setdefault("discrepancies", []).extend(out["discrepancies"])
    with open(auditp, "w") as fh: json.dump(base, fh, indent=2)
    print("supplement pass" if not out["discrepancies"] else "supplement FAIL")
    if "lead_n3_best_sparse" in out["checks"]: print("lead n3:", out["checks"]["lead_n3_best_sparse"])
    if "w2_structured" in out["checks"]: print("w2 structured all pass:", out["checks"]["w2_structured"]["all_products_pass"])
    if "w2_collision_ascent_n3" in out["checks"]: print("w2 n3 ascent:", out["checks"]["w2_collision_ascent_n3"])
    if "w2_sparse_support_search" in out["checks"]: print("w2 sparse:", out["checks"]["w2_sparse_support_search"])
    return 0 if not out["discrepancies"] else 1
if __name__ == "__main__":
    raise SystemExit(main())
