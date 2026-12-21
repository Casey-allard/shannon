#!/usr/bin/env python3
"""qd-p4-w08: Vrana/W32.3 window arithmetic, abstract spectral-point value LP,
and finite-family parametric mixture search (theta, chi_bar_f).

Numeric only; outputs outputs/window_and_family_search.json.
"""
from __future__ import annotations

import json
import math
import time
from pathlib import Path

import numpy as np
from scipy.optimize import linprog

HERE = Path(__file__).resolve().parent
OUT = HERE / "outputs"
OUT.mkdir(exist_ok=True)

THETA_LO = 3.2588407547461085
TH_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
TH_C7C = 7.0 / TH_C7
SQRT5 = math.sqrt(5.0)

# certified lower bounds on alpha(C7^{boxtimes d}) (record independent sets;
# these are lower bounds only, so the LP lower bound derived from them is sound)
LOWER = {1: 3, 2: 10, 3: 33, 4: 108, 5: 367, 6: 1118, 7: 3686,
         8: 12143, 9: 39636, 10: 134705}


def main() -> int:
    t0 = time.time()
    # ---- W32.3 window table
    xs = [THETA_LO, 3.26, 3.265544, 3.27, 3.28, 3.30, 3.31, TH_C7 - 1e-12]
    window = []
    for x in xs:
        ymin = 7.0 / x
        ymax = min(SQRT5, 7.0 / 3.0)
        window.append({"x": x, "y_min": ymin, "y_max": ymax,
                       "nonempty": bool(ymin < ymax),
                       "width": ymax - ymin})
    # theta point sits at the lower-left corner: x=theta, y=7/theta=theta(C7bar)
    theta_corner = {"x": TH_C7, "y": TH_C7C, "x*y": TH_C7 * TH_C7C,
                    "gap_to_sqrt5": SQRT5 - TH_C7C}

    # ---- abstract spectral-point value LP in log space
    # Variables (natural log of phi):
    #   0: w(C7), 1: w(C7bar), 2: w(C5), 3: w(P3), 4: w(P6)
    # forced values on empty graphs: w(Kbar_2)=log2, w(Kbar_3)=log3
    # constraints: validity phi>=alpha on every graph; co-hom monotonicity
    #   Cbar7<=C5<=C7, P3<=Kbar2, P6<=Kbar3, P6<=C7, C5<=C7;
    #   multiplicativity: w(C7^d)=d*w(C7) and phi(C7^d)>=M_d.
    # (w(C7^d) eliminated -> d*w0 >= log M_d.)
    c = np.array([1.0, 0, 0, 0, 0])
    A = []
    b = []
    # lower bounds from alpha
    for i, val in [(0, 3.0), (1, 2.0), (2, 2.0), (3, 2.0), (4, 3.0)]:
        row = np.zeros(5); row[i] = -1.0
        A.append(row); b.append(-math.log(val))
    # monotonicity: w_lo <= w_hi, with Kbar_2=log2, Kbar_3=log3 fixed
    for lo, hi in [(1, 2), (2, 0), (4, 0)]:
        row = np.zeros(5); row[lo] += 1.0; row[hi] -= 1.0
        A.append(row); b.append(0.0)
    # P3 <= Kbar_2 and P6 <= Kbar_3 -> w(P3)<=log2, w(P6)<=log3
    row = np.zeros(5); row[3] = 1.0; A.append(row); b.append(math.log(2.0))
    row = np.zeros(5); row[4] = 1.0; A.append(row); b.append(math.log(3.0))
    # multiplicativity / alpha ladder on self-powers
    roots = {}
    for d, M in LOWER.items():
        row = np.zeros(5); row[0] = -float(d)
        A.append(row); b.append(-math.log(M))
        roots[d] = M ** (1.0 / d)
    # audited d=700 floor 3.2588407547461085
    row = np.zeros(5); row[0] = -1.0
    A.append(row); b.append(-math.log(THETA_LO))
    res = linprog(c, A_ub=np.array(A), b_ub=np.array(b),
                  bounds=[(None, None)] * 5, method="highs")
    lp_min_x = math.exp(res.fun)
    # theta feasibility point in the same variables
    theta_vals = [TH_C7, TH_C7C, SQRT5, 2.0, 3.0]
    theta_viol = float(np.max(np.array(A) @ np.array([math.log(v) for v in theta_vals]) - np.array(b)))
    # check theta satisfies equalities/normalization at Kbar_m exactly: yes by log m
    corridor_gap_log = math.log(TH_C7) - math.log(THETA_LO)
    lp = {
        "optimum_phi_C7": lp_min_x,
        "theoretical_lower_bound": THETA_LO,
        "abs_diff": abs(lp_min_x - THETA_LO),
        "status": str(res.message),
        "alpha_roots": roots,
        "max_alpha_root_d_le_10": max(roots.values()),
        "theta_is_feasible": bool(theta_viol < 1e-10),
        "theta_max_constraint_violation": theta_viol,
        "log_corridor_width": corridor_gap_log,
        "theta_to_lower_ratio": TH_C7 / THETA_LO,
        "note": "theta is a feasible point of every necessary axiom constraint, "
                "so the LP minimum cannot exceed theta; the LP minimum equals the "
                "certified lower ladder, i.e. the whole corridor [Theta_lo, theta] "
                "is consistent with the finite axiom system. No linear dual of "
                "these axioms can prove phi(C7) < theta.",
    }

    # ---- finite-family parametric search: power means of theta and chi_bar_f
    # Use the values from axiom calibration (recomputed here from the JSON).
    cal = json.loads((OUT / "axiom_calibration.json").read_text())
    th = cal["theta_values"]
    ch = cal["chi_bar_f_values"]
    pairs = [("C5_sq", "C5", "C5"), ("C7_sq", "C7", "C7"),
             ("C7_x_Cbar7", "C7", "Cbar7"), ("P3_sq", "P3", "P3"),
             ("P3_x_C5", "P3", "C5")]
    grid = []
    for p in [0.25, 0.5, 1.0, 2.0]:
        for ti in range(21):
            t = ti / 20.0
            def f(g):
                return ((1 - t) * th[g] ** p + t * ch[g] ** p) ** (1.0 / p)
            # mixed additivity violation on C5 + C7
            mix_lhs = ((1 - t) * (th["C5"] + th["C7"]) ** p
                       + t * (ch["C5"] + ch["C7"]) ** p) ** (1.0 / p)
            mix_rhs = f("C5") + f("C7")
            max_multiplicativity_err = 0.0
            for lhs, a, b in pairs:
                if lhs in th and a in th and b in th and lhs in ch:
                    rhs = f(a) * f(b)
                    max_multiplicativity_err = max(
                        max_multiplicativity_err,
                        abs(f(lhs) - rhs) / max(1.0, abs(rhs)))
            grid.append({
                "p": p, "t": t,
                "phi_C7": f("C7"),
                "beats_theta": bool(f("C7") < TH_C7 - 1e-12),
                "max_mult_rel_err": max_multiplicativity_err,
                "additivity_violation_C5_plus_C7": mix_lhs - mix_rhs,
                "mult_ok": bool(max_multiplicativity_err < 1e-6),
                "additivity_ok": bool(abs(mix_lhs - mix_rhs) < 1e-6),
            })
    best = min(grid, key=lambda r: r["phi_C7"])
    multi_ok = [r for r in grid if r["mult_ok"] and r["additivity_ok"]]
    # only t=0 can pass both; verify
    both_ok_min = min((r["phi_C7"] for r in multi_ok), default=None)
    family = {
        "definition": "phi_{p,t}(G) = ((1-t)*theta(G)^p + t*chi_bar_f(G)^p)^(1/p)",
        "grid": "p in {0.25,0.5,1,2}, t=0,0.05,...,1",
        "n_points": len(grid),
        "min_phi_C7_over_grid": best["phi_C7"],
        "min_point": {"p": best["p"], "t": best["t"]},
        "any_beats_theta": any(r["beats_theta"] for r in grid),
        "points_passing_all_multiplicativity_and_additivity_tests": len(multi_ok),
        "min_phi_C7_among_all_axiom_passing": both_ok_min,
        "full_grid": grid,
        "note": "theta and chi_bar_f agree on alpha/Theta and give 3.5>theta on C7; "
                "convex/Renyi mixtures of two upper spectral points remain >=theta "
                "at C7. The only axiom-passing endpoints are t=0 (theta) and t=1 "
                "(chi_bar_f): arithmetic (p=1) is additive but not multiplicative, "
                "geometric (p->0) is multiplicative but not additive; finite p "
                "fails both.",
    }

    out = {
        "script": "run_window_and_family_search.py",
        "constants": {"Theta_lo": THETA_LO, "vartheta_C7": TH_C7,
                      "vartheta_C7bar": TH_C7C, "sqrt5": SQRT5},
        "w32_3_window": window,
        "theta_corner": theta_corner,
        "abstract_axiom_LP": lp,
        "family_search": family,
        "elapsed_s": time.time() - t0,
    }
    (OUT / "window_and_family_search.json").write_text(json.dumps(out, indent=2))
    print("W32.3 window nonempty at all sampled x:",
          all(w["nonempty"] for w in window))
    print("theta corner: x*y =", theta_corner["x*y"],
          " gap to sqrt5:", theta_corner["gap_to_sqrt5"])
    print("abstract LP min phi(C7) =", lp_min_x,
          " diff from Theta_lo =", abs(lp_min_x - THETA_LO),
          " theta feasible:", lp["theta_is_feasible"])
    print("max alpha root d<=10 =", max(roots.values()))
    print("family grid: min C7 =", best["phi_C7"],
          " any beats theta:", family["any_beats_theta"],
          " axis-all-pass points:", len(multi_ok),
          " min among them:", both_ok_min)
    print("elapsed_s =", out["elapsed_s"])
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
