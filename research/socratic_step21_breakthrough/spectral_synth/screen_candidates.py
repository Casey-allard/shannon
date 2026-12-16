#!/usr/bin/env python3
"""
spectral_synth/screen_candidates.py  --  Step 21, task-11 (Face I spectral-point synthesis)

Purpose
-------
1. Re-derive, from the certified corridor and from W32.3, the exact necessary conditions
   that ANY candidate spectral point f in Delta(G) with f(C7) < vartheta(C7) must satisfy.
2. Screen the candidate mechanisms of this seat against those conditions with the numbers
   that are on record (no new solver claims).
3. Record the exploratory Tracial-NC extrapolation and the weighted-pentagon arithmetic.

CPU only, single thread, no writes outside this seat directory.
Running this file is the 'tests' part of the deliverable: every assertion below is a
necessary condition; a failure means the synthesis text is wrong.

Usage:  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 .venv/bin/python -B screen_candidates.py
"""
from __future__ import annotations

import json
import math
import os

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "results_screen.json")

# --------------------------------------------------------------------------------------
# 0. Certified constants (2026-12-16 origin/main, Step 20/21 brief)
# --------------------------------------------------------------------------------------
C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))   # vartheta(C7)
C7C = 7.0 / C7                                                           # vartheta(C7^c)
SQRT5 = math.sqrt(5.0)
THETA5 = SQRT5
CHI_BAR_C7 = 3.5           # fractional clique cover number of C7 (max point)
CHI_BAR_C7C = 7.0 / 3.0
THETA_LOWER = 3.258840754746108517194270523056   # audited C23 lower bound on Theta(C7)
THETA_LOWER_LEAN = 3.258840066218353               # pure-kernel Lean floor
WINDOW_X_LO = THETA_LOWER

# W32.3 circular benchmarks (quoted from gen24_wild_report.md Thm W32.3(b); used as checks)
GTHETA = {
    "7/3": 2.1099162642,          # = theta(C7^c)
    "12/5": 2.143594,
    "8/3": 4.0 * (2.0 - math.sqrt(2.0)),
    "5/2": SQRT5,                  # = theta(C5)
    "3": 3.0,
    "59/20": 2.6612,
    "61/20": 3.0079,
    "7/2": C7,                     # = theta(C7)
}

TOL = 2e-7


def close(a: float, b: float, tol: float = TOL) -> bool:
    return abs(a - b) <= tol * max(1.0, abs(a), abs(b))


def window(x: float, f5: float = SQRT5):
    """Allowed y = f(C7^c) for a spectral point with f(C7)=x and f(C5)=f5.
    Derived in Step 20 R2.0:  xy >= 7, y <= min(f(C5), 7/3)."""
    return 7.0 / x, min(f5, CHI_BAR_C7C)


def main() -> dict:
    out = {}

    # ------------------------------------------------------------------------------
    # 1. Universal necessary-condition calculus
    # ------------------------------------------------------------------------------
    assert close(C7 * C7C, 7.0), "theta(C7)*theta(C7^c) must equal 7 (vertex-transitive)"
    assert C7 < CHI_BAR_C7
    assert C7C < CHI_BAR_C7C
    assert math.isclose(SQRT5, 2.23606797749979, rel_tol=1e-14)

    xs = [THETA_LOWER, 3.259, 3.26, 3.265544, 3.27, 3.28, 3.30, 3.31, C7 - 1e-6, C7]
    rows = []
    for x in xs:
        ymin, ymax = window(x, SQRT5)                 # G1-tight candidate (f(C5)=sqrt5)
        ymin_gen, ymax_gen = window(x, CHI_BAR_C7C)   # maximal possible f(C5)
        rows.append(dict(x=x, y_min_G1tight=ymin, y_max_G1tight=ymax,
                         y_min_any=ymin_gen, y_max_any=ymax_gen,
                         nonempty=bool(ymin < ymax)))
    out["window_G1_tight"] = rows

    # Basic window inequalities (the 'three-number' filter)
    assert close(window(C7, SQRT5)[0], C7C)       # at x = theta7, y_min = theta(C7^c)
    assert close(window(THETA_LOWER, SQRT5)[0], 2.148011, 1e-5)   # 7/3.25884...
    for row in rows[:-1]:
        assert row["y_min_G1tight"] < row["y_max_G1tight"], row
        assert row["x"] < C7 and row["y_min_G1tight"] > C7C
    # A window point has a *strict* complement surplus xy > 7 unless x = theta7.
    # Its lower end exceeds theta(C7^c) whenever x < theta7:
    #     y > 7/x > 7/theta7 = theta(C7^c).
    out["complement_surplus"] = {
        "statement": "f(C7)<vartheta => f(C7)*f(C7^c)>7 and f(C7^c)>theta(C7^c); "
                     "this is the W32.3 triple crossing Delta(7/3)>0.",
        "value_at_theta": C7 * C7C,
    }

    # W32.3 circular benchmarks: monotonicity plus exact pinning.
    order = ["7/3", "12/5", "5/2", "8/3", "59/20", "3", "61/20", "7/2"]
    vals = [GTHETA[k] for k in order]
    assert all(vals[i] < vals[i + 1] for i in range(len(vals) - 1)), vals
    assert close(GTHETA["7/3"], C7C) and close(GTHETA["5/2"], SQRT5) and close(GTHETA["7/2"], C7)
    # g_theta(12/5) = 2.143594  (W32.3 consequence for x < 3.265545)
    out["w323"] = {
        "g_theta": GTHETA,
        "triple_crossing_for_G1tight_window_point": {
            "Delta_7/3": ">0 (y > theta(C7^c))",
            "Delta_5/2": "=0 (f(C5)=sqrt5)",
            "Delta_3": "=0 (f(K3)=3)",
            "Delta_7/2": "<0 (x < vartheta(C7))",
        },
        "g_theta_12_5": GTHETA["12/5"],
    }

    # ------------------------------------------------------------------------------
    # 2. Known points: all sit in x >= vartheta; none enters the window
    # ------------------------------------------------------------------------------
    known = [
        # name, x = f(C7), y = f(C7^c), f(C5), comment
        ("vartheta", C7, C7C, SQRT5, "only known point with xy=7; boundary of the window"),
        ("fractional clique cover", CHI_BAR_C7, CHI_BAR_C7C, 2.5, "maximum of the spectrum; xy=8.1667"),
        ("fractional Haemers (all char)", CHI_BAR_C7, None, 2.5, "x=3.5; y in [2,7/3] (Bukh-Cox odd-cycle)"),
        ("projective rank", CHI_BAR_C7, None, 2.5, "x=3.5"),
        ("Vrana family", "in [theta7, 3.5]", "in [theta(C7^c), 7/3]", "in [sqrt5, 2.5]", "x >= theta7"),
    ]
    out["known_points"] = []
    for name, x, y, f5, com in known:
        rec = dict(name=name, x=str(x), y=str(y), f5=str(f5), comment=com)
        if isinstance(x, float):
            assert x >= C7 - 1e-12, (name, x)
            if y is not None:
                assert x * y >= 7.0 - 1e-12
                assert y <= min(f5, CHI_BAR_C7C) + 1e-12
            rec["xy"] = x * y if y is not None else None
            rec["in_window"] = bool(x < C7)
        out["known_points"].append(rec)
    assert all(not r.get("in_window", False) for r in out["known_points"]), "known point in window!"

    # ------------------------------------------------------------------------------
    # 3. Candidate screen: entanglement-assisted Petz-Renyi continuum (2610.20775)
    #    alpha in [0,2], theta_alpha nondecreasing, theta_0 = theta, upper <= alpha*.
    # ------------------------------------------------------------------------------
    # alpha*(C7) = Shannon fractional packing number = max sum v_i s.t. v_i+v_{i+1}<=1
    # (vertex-transitive: alpha*(C7) = |V|/alpha? no -- for the clique packing LP:
    #   primal v_i=1/2 -> 7/2 = 3.5; dual: edge cover weights 1/2 each -> 3.5. optimal.)
    alpha_star_C7 = 3.5
    alpha_star_C5 = 2.5

    out["renyi_continuum"] = dict(
        source="Mghirbi & Douglas, arXiv:2610.20775 (14 Oct 2026), Thm A / Prop 3.3",
        statement="theta_alpha(G), alpha in [0,2], is a family in the entanglement-assisted "
                  "spectrum X(G, <=*); theta_0=theta, theta_1=2Cmin, theta_2=Sigma; "
                  "alpha -> theta_alpha(G) is NONDECREASING; theta(G)<=theta_alpha(G)<=alpha*(G).",
        C5_interval=[SQRT5, alpha_star_C5],
        C7_interval=[C7, alpha_star_C7],
        C7_lower=C7,
        C7_upper=alpha_star_C7,
        verdict="all members >= theta(C7): cannot enter the window; screened out.",
    )
    assert alpha_star_C7 > C7

    # ------------------------------------------------------------------------------
    # 4. Candidate screen: Tracial-NC root sequence (Stage 29 exact, B3-Wedderburn)
    # ------------------------------------------------------------------------------
    # Tracial_NC(C7^n), n=1,2,3 (Stage 29 Thm S29-A1.3 and table): degree-3 tracial
    # non-commutative bound, an upper bound on alpha_tr(C7^n) (hence on alpha(C7^n)).
    traci_nc = {1: 3.00000000, 2: 10.30141420, 3: 35.24365683}
    alpha_known = {1: 3, 2: 10, 3: 33}
    roots = {n: traci_nc[n] ** (1.0 / n) for n in (1, 2, 3)}
    ratios = {n: traci_nc[n] / (C7 ** n) for n in (1, 2, 3)}
    # Aitken Delta^2 extrapolation from the three roots (purely exploratory!)
    a, b, c = roots[1], roots[2], roots[3]
    aitken = c - (c - b) ** 2 / (c - 2.0 * b + a)
    # A geometric-in-ratio ("deficit") model from n=2->3 is inconsistent with Theta>=3.2588
    ratio23 = (1.0 - ratios[3]) / (1.0 - ratios[2])
    geo_limit = C7 * (1.0 - (1.0 - ratios[3]) * ratio23 / (1.0 - ratio23))
    out["tracial_nc"] = dict(
        values=traci_nc,
        roots=roots,
        roots_over_theta=ratios,
        alpha_roots={n: alpha_known[n] ** (1.0 / n) for n in alpha_known},
        aitken_estimate=aitken,
        theta7=C7,
        theta_lower=THETA_LOWER,
        geometric_ratio_model_limit=geo_limit,
        comments=[
            "roots 3.0000 -> 3.2096 -> 3.2786 are STILL BELOW theta7=3.31767.",
            "Aitken Delta^2 of the 3 roots = %.6f  (in [Theta, theta7))." % aitken,
            "A naive geometric-deficit extrapolation would give %.4f < Theta lower bound, "
            "so that model is rejected; the data are compatible with the limit being anywhere "
            "in [3.25884, 3.31767], including theta7." % geo_limit,
            "Tracial_NC is a fixed-degree-3 tracial moment bound; its root sequence is "
            "supermultiplicative at fixed level (Thm S29-A1.5), so NO finite level decides "
            "the limit. n=4 is the first missing datum.",
        ],
    )
    # necessary inequalities: alpha_n <= Tracial_NC(C7^n) <= theta^n
    for n in (1, 2, 3):
        assert alpha_known[n] <= traci_nc[n] + 1e-8
        assert traci_nc[n] <= C7 ** n + 1e-6
    # a limit >= Theta is required for any sound upper bound sequence
    assert aitken >= THETA_LOWER, "Aitken estimate below Theta -> inconsistent extrapolation"
    out["tracial_nc"]["aitken_consistent_with_lower_bound"] = bool(aitken >= THETA_LOWER)

    # ------------------------------------------------------------------------------
    # 5. Candidate screen: weighted pentagon P* = C5[359,19,8,8,348]
    # ------------------------------------------------------------------------------
    vw = 367.58856
    vw_root = vw ** 0.2                                  # 5th root == embedding in C7
    aw = {1: 367, 2: 134753, 3: 49475407}
    aw_roots = {m: aw[m] ** (1.0 / m) for m in aw}       # raw alpha_w root
    aw_rates = {m: aw[m] ** (1.0 / (5 * m)) for m in aw} # over d=5
    c23_5 = THETA_LOWER ** 5
    out["weighted_pentagon"] = dict(
        P_star="C5[359,19,8,8,348]",
        theta_w=vw,
        theta_w_fifth_root=vw_root,
        alpha_w=aw,
        alpha_w_roots=aw_roots,
        alpha_w_rates_d5=aw_rates,
        alpha_w_over_theta_w={m: aw_roots[m] / vw for m in aw},
        alpha_w_rate_over_theta_w_rate={m: aw_rates[m] / vw_root for m in aw},
        theta_lower_fifth_power=c23_5,
        c23_over_theta_w=THETA_LOWER ** 5 / vw,
        note=("need C(C5,p*) < lambda(C5,p*) = log(367.58856 ...); currently alpha_w stays at "
              "367 (m=1), 134753 (m=2), 49475407 (m=3); raw ratios to theta_w: "
              "%.6f, %.6f, %.6f; to beat C23 at d=5 needs 99.9893%%." %
              tuple(aw_roots[m] / vw for m in (1, 2, 3))),
    )
    assert vw_root > THETA_LOWER
    assert all(aw_rates[m] < vw_root for m in aw)
    assert 0.9986 < aw_roots[3] / vw < 0.999
    out["weighted_pentagon"]["available_gap"] = vw_root - THETA_LOWER

    # ------------------------------------------------------------------------------
    # 6. Candidate screen: Theta_COP(alpha), Theta_mix(theta): consistency only
    # ------------------------------------------------------------------------------
    # Cycle 21: Theta(C7) <= Theta_COP(alpha_theta) <= Theta_mix(theta) <= vartheta,
    #   and Theta_mix(theta) >= vartheta^{1-theta} Theta^theta.
    # So any theta with Theta_mix(theta) < vartheta proves Theta < vartheta.
    # Known finite values: Psi_{2,1}(C7) <= 10.434196 < theta7^2 = 11.006916,
    #   Psi_{2,1}^infty(C7) = 7+theta7 = 10.317667, Theta_fiber(2,1)=10=alpha(C7^2).
    out["theta_mix"] = dict(
        Psi_2_1_upper=10.4341959791,
        Psi_2_1_fiber=7.0 + C7,
        Theta_fiber_2_1=10.0,
        theta7_sq=C7 * C7,
        note="finite-d upper bounds Psi_{d,k} are below theta^d but do not by themselves "
             "decide Theta; the limit Theta_mix(theta) is open.",
    )
    assert 10.4341959791 < C7 * C7
    assert 7.0 + C7 < C7 * C7

    # ------------------------------------------------------------------------------
    # 7. Write results
    # ------------------------------------------------------------------------------
    with open(OUT, "w") as fh:
        json.dump(out, fh, indent=2, sort_keys=True, default=str)
    print("wrote", OUT)
    print("theta7 = %.15f  theta7c = %.15f  sqrt5 = %.15f" % (C7, C7C, SQRT5))
    print("window at x=Theta_lo: y in (%.9f, %.9f]  (G1-tight)" %
          window(THETA_LOWER, SQRT5))
    print("Tracial-NC roots:", {k: round(v, 6) for k, v in roots.items()},
          " Aitken:", round(aitken, 6))
    print("weighted-pentagon alpha rates d5:", {k: round(v, 6) for k, v in aw_rates.items()})
    return out


if __name__ == "__main__":
    main()
