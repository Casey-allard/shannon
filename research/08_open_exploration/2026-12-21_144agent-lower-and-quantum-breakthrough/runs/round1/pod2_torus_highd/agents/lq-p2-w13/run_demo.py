#!/usr/bin/env python3
"""Toolkit demonstration on jittered valid configurations and small MILPs.

  * random jittered valid packings: base grid {0, 1.2, 2.4}^d wrapped on the
    torus plus independent jitter in [-0.02, 0.02]^d; exact dyadic margin,
    certified float margin, snap_round_to_exact (doubling Q from 2), and
    independent verification with tools/pod2_exact.py verify_torus.
  * direct MILP demos: d=2 M=9 Q=2 feasible; d=1 M=3 Q=6 target 7; d=1 M=3
    Q=12 maximize margin; d=2 M=10 Q=2 (alpha(C7 x C7)=10) with bounded time.
  * scaling table for the integer MILP binary/row counts.
"""
import json
import sys
import time
from fractions import Fraction
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parents[1] / "tools"))

import numpy as np  # noqa: E402
import pod2_exact  # noqa: E402
import snap  # noqa: E402


def jitter_demo():
    out = []
    for d, seed in ((3, 101), (4, 202), (5, 303)):
        rng = np.random.default_rng(seed)
        grid = [0.0, 1.2, 2.4]
        import itertools
        base = np.array(list(itertools.product(grid, repeat=d)),
                        dtype=np.float64)
        pts = np.mod(base + rng.uniform(-0.02, 0.02, size=base.shape), 3.5)
        t0 = time.time()
        ex = snap.exact_margin(pts)
        cf = snap.certified_float_margin(pts)
        sn = snap.snap_round_to_exact(pts, Q0=2, auto_start=False)
        elapsed = time.time() - t0
        rec = {"d": d, "M": len(pts), "seed": seed, "jitter": 0.02,
               "exact_input_min_sep": str(ex["min_sep"]),
               "exact_input_min_margin": str(ex["min_margin"]),
               "input_ok": bool(ex["ok"]),
               "eps_certified_lower":
                   round(cf["eps_certified_lower"], 16),
               "float_err_bound": cf["err_bound"],
               "guaranteed_Q": sn["guaranteed_Q"],
               "attempts": [{"Q": a["Q"], "ok": a["ok"],
                             "min_sep": str(a["min_sep"])}
                            for a in sn["attempts"]],
               "snap_ok": sn["ok"], "Q": sn.get("Q"),
               "exact_grid_min_sep": str(sn["verify"]["min_sep"]),
               "elapsed_s": round(elapsed, 3)}
        if sn["ok"]:
            w = snap.grid_witness(sn["Y"], sn["Q"], d,
                                  f"demo-jitter-d{d}-M{len(pts)}",
                                  "jittered valid grid + snap_round_to_exact")
            v = pod2_exact.verify_torus(w["points"], d)
            rec["independent_verify_tool"] = {
                "ok": v["ok"], "min_sep": v.get("min_sep"),
                "reason": v.get("reason")}
            rec["bound"] = pod2_exact.check_bound(len(pts), d)
        out.append(rec)
        print("jitter d=", d, "M=", len(pts), "eps=", float(ex["min_margin"]),
              "Q=", sn.get("Q"), "attempts=",
              [(a["Q"], a["ok"]) for a in sn["attempts"]],
              "time=", rec["elapsed_s"], flush=True)
    return out


def milp_demo():
    out = []
    cases = [
        {"label": "feasible_d2_M9_Q2", "args": dict(d=2, M=9, Q=2),
         "time_limit": 30.0},
        {"label": "margin_d1_M3_Q6_target7",
         "args": dict(d=1, M=3, Q=6, target_sep=7), "time_limit": 10.0},
        {"label": "maxmargin_d1_M3_Q12",
         "args": dict(d=1, M=3, Q=12, maximize_margin=True),
         "time_limit": 15.0},
        {"label": "d2_M10_Q2_bounded", "args": dict(d=2, M=10, Q=2),
         "time_limit": 20.0},
    ]
    for c in cases:
        t0 = time.time()
        m = snap.milp_pack(**c["args"], time_limit=c["time_limit"])
        dt = round(time.time() - t0, 3)
        rec = {k: m.get(k) for k in
               ("Q", "P", "d", "M", "target_sep", "maximize_margin",
                "n_variables", "n_binary", "n_rows", "status", "message",
                "ok", "infeasible_certified", "integrality_residual",
                "grid_margin_int", "verify")}
        rec["label"] = c["label"]
        rec["time_limit"] = c["time_limit"]
        rec["elapsed_s"] = dt
        if m.get("ok"):
            rec["Y"] = m["Y"]
            # independent re-verification on the witness grid
            v = pod2_exact.verify_torus(
                [[str(Fraction(int(y), m["Q"])) for y in row]
                 for row in m["Y"]], m["d"])
            rec["independent_verify_tool"] = {
                "ok": v["ok"], "min_sep": v.get("min_sep")}
        rec["grid_margin"] = (str(m["grid_margin"])
                              if m.get("grid_margin") is not None else None)
        out.append(rec)
        print("MILP", c["label"], "ok=", m.get("ok"), "status=", m.get("status"),
              "bins=", m.get("n_binary"), "rows=", m.get("n_rows"),
              "time=", dt, "minsep=", (m.get("verify") or {}).get("min_sep"),
              flush=True)
    return out


def scaling_table():
    rows = []
    for d in (2, 5):
        for M in (10, 20, 40, 100, 367, 1198):
            npairs = M * (M - 1) // 2
            rows.append({"d": d, "M": M, "pairs": npairs,
                         "binary_vars": 4 * d * npairs,
                         "integer_vars": M * d,
                         "rows": 6 * d * npairs + npairs,
                         "Q_denominator_independent": True})
    return rows


def main():
    t0 = time.time()
    res = {"jitter": jitter_demo(), "milp": milp_demo(),
           "scaling": scaling_table(),
           "elapsed_s": None}
    res["elapsed_s"] = round(time.time() - t0, 2)
    path = HERE / "demo_results.json"
    path.write_text(json.dumps(snap.to_jsonable(res), indent=1,
                               sort_keys=True) + "\n")
    print("wrote", path.name, "elapsed", res["elapsed_s"], "s")
    return 0


if __name__ == "__main__":
    sys.exit(main())
