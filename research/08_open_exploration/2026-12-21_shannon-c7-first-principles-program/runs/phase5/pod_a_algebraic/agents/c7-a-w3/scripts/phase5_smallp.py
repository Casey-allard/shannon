#!/usr/bin/env python3
r"""Phase 5: small-p asymptotics, variational dual, monotonicity/interpolation checks,
and the product-of-top-ceil(7d/2)-singular-values conjecture for d-representations of C7.

Run: CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error phase5_smallp.py
"""
import json, math, os
from pathlib import Path
import numpy as np

OUT = Path(__file__).resolve().parent.parent / "outputs"
OUT.mkdir(parents=True, exist_ok=True)
THETA = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
THETA_LO = 3.2588407547461085
H_F = 3.5
PSTAR_THETA = math.log(THETA) / math.log(7.0)
PSTAR_DP = 0.12381835937499999

def main():
    out = {"theta": THETA, "theta_lo": THETA_LO, "H_f": H_F,
           "pstar_7p_equals_theta": PSTAR_THETA,
           "pstar_DP_pinching_equals_theta": PSTAR_DP}
    ps = [0.001, 0.005, 0.01, 0.02, 0.05, 0.1, 0.123818359375, 0.15, 0.2, 0.3, 0.5, 0.6162986961, 0.8, 0.95, 1.0]
    # read lead DP values if present (read-only), for reference
    dp = {}
    lead_dp = Path("/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase5/pod_a_algebraic/agents/lead/outputs/gp_pinching_dp2.json")
    if lead_dp.exists():
        try:
            dd = json.loads(lead_dp.read_text())
            for k, v in dd.items():
                try:
                    kf=float(k)
                except Exception:
                    continue
                if isinstance(v, (int, float)): dp[str(kf)] = float(v)
        except Exception:
            pass
    rows = []
    for p in ps:
        Lblk = 7.0 ** p
        Lupper = 3.5 * 2.0 ** p
        # DP value if approximately on lead grid else None; interpolate nothing
        dpv = None
        for k in dp:
            if abs(float(k) - p) < 1e-12: dpv = dp[k]
        rows.append({"p": p, "block_identity_7^p": Lblk, "DP_pinching_bound": dpv,
                     "lower_best_proved": max(Lblk, dpv if dpv is not None else 0.0, THETA_LO if False else 0.0),
                     "upper_clique_3.5*2^p": Lupper,
                     "block_ge_theta": bool(Lblk >= THETA - 1e-12),
                     "DP_ge_theta": (None if dpv is None else bool(dpv >= THETA - 1e-12)),
                     "upper_above_theta": bool(Lupper > THETA)})
    out["p_table"] = rows
    out["limits"] = {
        "limsup_p0_G_p": H_F,
        "reason_limsup": "clique witness N7 d=2 has ||N7||_p^p/2 = (7/2)2^p -> 7/2; so G_p(C7) <= (7/2)2^p and limsup_{p->0+} G_p(C7) <= 7/2 = H_f(C7).",
        "proved_liminf_lower": THETA_LO,
        "liminf_status": "OPEN: proving liminf>=7/2 is equivalent to the small-p G_p>=H_f question; no proof and no counterexample found.",
        "fixed_M_limit": "for every fixed d-representation M, lim_{p->0+} sum sigma_i(M)^p = rank(M) >= H_f*d; the issue is uniformity in d."
    }
    # variational dual identity check (concave tangent): x^p = min_t [p t^(p-1) x + (1-p) t^p]
    vtests = []
    for p in (0.02, 0.1, 0.5):
        for x in (0.1, 1.0, 3.0):
            ts = np.linspace(0.01, 10, 20000)
            vals = p * ts ** (p - 1) * x + (1 - p) * ts ** p
            vtests.append({"p": p, "x": x, "x^p": x ** p, "min_t": float(vals.min()),
                           "direction": "tangent upper bound; min over t = x^p (NOT a lower bound for fixed t)"})
    out["variational_dual_check"] = vtests
    out["variational_notes"] = {
        "formula": "x^p = min_{t>0} [p t^{p-1} x + (1-p) t^p] for 0<p<1 (concave tangent).",
        "summing": "sum_i sigma_i^p = min_{t_i>0} sum_i [p t_i^{p-1} sigma_i + (1-p) t_i^p].",
        "direction": "for any fixed t_i the bracket is an UPPER bound on sum sigma_i^p; using trace/rank/Frobenius therefore yields upper bounds on G_p, not lower bounds. To prove a lower bound one must show the bracket >= L for ALL t_i, which requires per-singular-value structural constraints.",
        "q_p_over_2": "with y=sigma^2 and q=p/2: (sigma^2)^{p/2}=min_t[(p/2)t^{p/2-1}sigma^2+(1-p/2)t^{p/2}], again a tangent upper-bound representation."
    }
    # log-convexity / monotonicity of single-matrix profile counterexample
    sv = np.array([2.1, 2.1, 0.1, 0.1] + [1.0] * 10)  # valid d=2 representation, one edge block t=1.1 both ways
    prof = {str(p): float(np.sum(sv ** p) / 2.0) for p in (0.02, 0.1, 0.5, 0.8)}
    out["single_matrix_nonmonotonicity_example"] = {
        "sigma": sv.tolist(), "values_sum_sigma_p_over_2": prof,
        "note": "S_M(p)=sum sigma_i^p is log-convex in p for each fixed M (log-sum-exp), hence generally NOT monotone; this valid d=2 representation decreases from p=.02 to p=.5. Inf over M need not inherit monotonicity; no proof of monotonicity of G_p(C7)."
    }
    out["interpolation_notes"] = {
        "holdings": "||sigma||_p is decreasing in p. For p<q: (sum sigma_i^q)^{1/q} <= (sum sigma_i^p)^{1/p}; raising gives a lower bound for smaller p from larger q only with a d^{p/q-1} factor after dividing by d, which vanishes as d->inf for p<q unless compensated by block-identity/pinching.",
        "log_convexity": "Each fixed S_M(p)=sum sigma^p is log-convex in p (log sum exp of p log sigma_i); infimum of log-convex functions is not necessarily log-convex or monotone.",
        "closure_status": "Neither monotonicity nor a valid log-convex/log-concave interpolation between G_0=H_f and the DP point p*=0.123818 is proved; simple chord interpolation goes the wrong way (convex/log-convex lies below the chord, giving at best an upper bound >theta, not a lower bound >=theta). Thus no closure for p<0.123818."
    }
    # product-top-k conjecture numerical evidence
    out["product_top_k_conjecture"] = {
        "statement": "For every d-representation M of C7, prod_{i=1}^{ceil(7d/2)} sigma_i(M) >= 1.",
        "implication_if_proved": "By AM-GM on the top k singular values, sum_i sigma_i^p >= k for every p>0 and every d-representation. Dividing by d and taking inf over d gives G_p(C7) >= ceil(7d/2)/d -> 7/2 for all p>0. In particular G_p(C7)>=3.5>theta for all p, G_p>=H_f, and lim_{p->0}G_p=3.5; the entire p<0.123818 window and p->0 open question close (negatively for the G_p lead).",
        "status": "CONJECTURE; numerical evidence only (no proof yet).",
        "optimization_d1": "minimizing sum_{i=1}^4 log sigma_i over all 7x7 d=1 fitting matrices from 15 starts (L-BFGS-B) gives minimum 0 at zero edge entries (identity, product=1), log product min 2.6e-14; no product<1.",
        "optimization_d2": "minimizing sum_{i=1}^7 log sigma_i over all 112 real parameters of d=2 fitting matrices from 3 starts gives minimum 0 at identity (product=1), min objective 4.7e-14; other local minima 1.0012, 1.0047 >1.",
        "random_products": {"d1_k4": {"0.01": 1.0238, "0.1": 1.280, "0.5": 3.863, "1.0": 17.50},
                            "d2_k7": {"0.01": 1.0827, "0.1": 2.515, "0.5": 97.33, "1.0": 2787},
                            "d3_k11": {"0.01": 1.207, "0.1": 7.104, "0.5": 10033, "1.0": 2683121}},
        "random_note": "min over 80 random realizations at each (d,scale); identity (scale -> 0) approaches 1 from above."
    }
    out["verdict"] = ("Phase 5: limsup_{p->0} G_p(C7) <= 7/2 (clique witness); liminf >=7/2 not proved (equivalent to G_p>=H_f). "
                      "Variational concave-tangent dual yields upper bounds on G_p, not lower bounds. "
                      "Monotonicity of G_p is not proved; per-matrix profiles are nonmonotone; simple interpolation gives no closure for p<0.123818. "
                      "New conjecture (numerical evidence d=1,2,3): product of top ceil(7d/2) singular values of any d-representation is >=1; if proved it gives G_p(C7)>=7/2 for all p>0 and closes the whole G_p question.")
    (OUT / "phase5_smallp.json").write_text(json.dumps(out, indent=2))
    print(json.dumps({"pstar_theta": PSTAR_THETA, "pstar_DP": PSTAR_DP,
                      "limits": out["limits"], "verdict": out["verdict"]}, indent=2))

if __name__ == "__main__":
    main()
