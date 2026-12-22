#!/usr/bin/env python3
"""Phase-65 c7-e-w3: high-precision independent evaluation of all sequential
entropy metrics of K15_0 = D153 (+) line, plus phi(C) validation, additivity
check against exact factor values, and comparison with recorded values.

Pinned interpreter, decimal precision 70 digits.
Outputs: outputs/02_metrics_precision.json, outputs/02_run.log
"""
import json
import math
import sys
import time
from decimal import Decimal, getcontext
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from w3_lib import (  # noqa: E402
    P, U1, THETA, LN1U, mitm_D, trie_metrics, trie_metrics_dec,
    dec_u, dec_u_trig, phi_dec, phi_vec,
)

OUT = HERE.parent / "outputs"
OUT.mkdir(exist_ok=True)
PREC = 70
getcontext().prec = PREC

K12 = [
    [1, 0, 0, 0, 2, 2, 0, 0, 0, 3, 0, 0],
    [0, 1, 0, 0, 0, 0, 2, 5, 4, 0, 0, 4],
    [0, 0, 1, 0, 0, 0, 4, 0, 5, 0, 0, 0],
    [0, 0, 0, 1, 0, 4, 6, 5, 6, 0, 2, 0],
]
L3 = [1, 2, 3]
K15 = [r + [0, 0, 0] for r in K12] + [[0] * 12 + L3]
LOG = []


def log(*a):
    s = " ".join(str(x) for x in a)
    print(s, flush=True)
    LOG.append(s)


def dstr(x, n=50):
    return format(x, ".%dg" % n)


def main():
    t0 = time.time()
    out = {"member": "c7-e-w3", "phase": 65, "purpose": "high-precision verification of K15_0 metrics (Decimal 70 digits)"}

    # ---------------- u algebraic verification
    u = dec_u(PREC)
    poly = u ** 3 - 2 * u ** 2 - u + 1
    ut = dec_u_trig(80)
    out["u"] = {
        "value_50digits": dstr(u, 50),
        "float": float(u),
        "U1_float": U1,
        "poly_u3_minus_2u2_minus_u_plus_1": dstr(poly, 10),
        "u_from_trig_minus_u": dstr(ut - u, 10),
        "minimal_polynomial": "u^3 - 2u^2 - u + 1 = 0 (u = 1/(2 cos(pi/7)))",
        "theta_from_u": dstr(Decimal(7) / (1 + 2 * u), 30),
        "theta_float_math": THETA,
    }
    log("u =", dstr(u, 40), "poly", dstr(poly, 5), "trig diff", dstr(ut - u, 5))

    # ---------------- D
    D = mitm_D(K15)
    assert len(D) == 459
    assert np.all((D @ np.array(K15, dtype=np.int64).T) % P == 0)

    # ---------------- Decimal metrics K15
    t1 = time.time()
    md = trie_metrics_dec(D, prec=PREC, u_dec=u)
    wall_dec = round(time.time() - t1, 3)
    mf = trie_metrics(D)

    keys = ["Z", "Ea", "target", "C_full", "R2", "R_phi", "R_J", "R_full", "HminusL"]
    metrics = {}
    for k in keys:
        metrics[k] = {
            "decimal_50digits": dstr(md[k], 50),
            "float_from_decimal": float(md[k]),
            "float_double_trie": mf[k],
            "double_minus_decimal": float(md[k]) - mf[k],
        }
    out["metrics_K15_0"] = metrics
    out["wall_decimal_eval"] = wall_dec
    out["EC_decimal"] = [dstr(x, 40) for x in md["EC"]]
    out["EL_levels"] = [dstr(x, 30) for x in md["EL_levels"]]
    out["Ephi_levels"] = [dstr(x, 30) for x in md["Ephi_levels"]]
    out["EH_levels"] = [dstr(x, 30) for x in md["EH_levels"]]
    log("K15 Rphi", dstr(md["R_phi"], 35))
    log("K15 R2  ", dstr(md["R2"], 35))
    log("K15 RJ  ", dstr(md["R_J"], 35))
    log("K15 Rfull", dstr(md["R_full"], 35))
    log("K15 H-L ", dstr(md["HminusL"], 35))
    for k in keys:
        log("  ", k, "dec", dstr(md[k], 30), "double", repr(mf[k]), "diff", float(md[k]) - mf[k])

    # evidence that deterministic levels have EC exactly 1
    det = []
    for i, x in enumerate(md["EC"]):
        if abs(x - 1) < Decimal("1e-40"):
            det.append(i)
    out["EC_exactly_one_levels"] = det
    log("EC==1 levels", det)

    # ---------------- recorded comparisons
    recorded = {
        "brief_phase65": {
            "R_phi_range": [0.7115789432432664, 0.7115789432695],
            "R2": 0.4153175780676195, "R_J": 0.3330457785412735,
            "R_full": -0.0631534692015512, "HminusL": 1.4701731768522617,
            "D": 459, "rank": 5,
        },
        "phase63_w1_direct_trie": {
            "R_phi": 0.7115789432432669, "R2": 0.4153175780676186,
            "R_J": 0.3330457785412735, "R_full": -0.06315346920155118,
            "HminusL": 1.4701731768522617,
        },
    }
    true_f = {k: float(md[k]) for k in keys}
    comp = {"true_float_from_decimal": true_f}
    for name, rec in recorded.items():
        dd = {}
        for k, v in rec.items():
            if k == "D" or k == "rank":
                continue
            if isinstance(v, list):
                kk = "R_phi" if k == "R_phi_range" else k
                dd[k] = {"recorded_range": v,
                         "diff_lower_recorded_minus_true": v[0] - true_f[kk],
                         "diff_upper_recorded_minus_true": v[1] - true_f[kk]}
            else:
                dd[k] = {"recorded": v, "recorded_minus_true": v - true_f[k]}
        comp[name] = dd
    out["recorded_comparison"] = comp
    log("recorded diffs Rphi range:", comp["brief_phase65"]["R_phi_range"])
    for k in ["R2", "R_J", "R_full", "HminusL"]:
        log("  brief diff", k, comp["brief_phase65"][k]["recorded_minus_true"])

    # ---------------- exact factor decomposition / additivity
    D12 = mitm_D(K12)
    D3 = mitm_D([L3])
    assert len(D12) == 153 and len(D3) == 3
    md12 = trie_metrics_dec(D12, prec=PREC, u_dec=u)
    md3 = trie_metrics_dec(D3, prec=PREC, u_dec=u)
    fac = {}
    for nm, mm in [("D153_K12", md12), ("line_L123", md3)]:
        fac[nm] = {k: {"decimal_40digits": dstr(mm[k], 40), "float": float(mm[k])}
                   for k in keys}
        fac[nm]["EC_decimal"] = [dstr(x, 35) for x in mm["EC"]]
    out["factors"] = fac
    log("factor D153 Rphi", dstr(md12["R_phi"], 32), "R2", dstr(md12["R2"], 32),
        "RJ", dstr(md12["R_J"], 32), "Rfull", dstr(md12["R_full"], 32))
    log("factor line Rphi", dstr(md3["R_phi"], 32), "R2", dstr(md3["R2"], 32),
        "RJ", dstr(md3["R_J"], 32), "Rfull", dstr(md3["R_full"], 32))

    add = {}
    expect = {
        "R2": md12["R2"] + md3["R2"],
        "R_phi": md12["R_phi"] + md3["R_phi"],
        "R_J": md12["R_J"] + md3["R_J"],
        "R_full": md12["R_full"] + md3["R_full"],
        "HminusL": md12["HminusL"] + md3["HminusL"],
        "target": md12["target"] + md3["target"],
        "Ea": md12["Ea"] + md3["Ea"],
    }
    for k, v in expect.items():
        add[k] = {"direct_decimal": dstr(md[k], 45),
                  "sum_of_factors_decimal": dstr(v, 45),
                  "delta_direct_minus_sum": dstr(md[k] - v, 8)}
    add["Z"] = {"direct": dstr(md["Z"], 40), "product_of_factors": dstr(md12["Z"] * md3["Z"], 40),
                "delta": dstr(md["Z"] - md12["Z"] * md3["Z"], 8)}
    add["C_full"] = {"direct": dstr(md["C_full"], 40), "product_of_factors": dstr(md12["C_full"] * md3["C_full"], 40),
                     "delta": dstr(md["C_full"] - md12["C_full"] * md3["C_full"], 8)}
    out["additivity_decimal"] = add
    log("additivity deltas:")
    for k in ["R2", "R_phi", "R_J", "R_full", "HminusL", "target", "Ea"]:
        log("  ", k, add[k]["delta_direct_minus_sum"])
    log("  Z delta", add["Z"]["delta"], "C_full delta", add["C_full"]["delta"])

    # compare exact D153 factor values against recorded phase62/63 values
    rec12 = {"R_phi": 0.5590882802896195, "R2": 0.3340663669789712,
             "R_J": 0.25179456745263584, "R_full": -0.14440468029020392}
    out["factor_D153_recorded_diff"] = {k: {"recorded": v, "recorded_minus_exact_decimal": v - float(md12[k])}
                                        for k, v in rec12.items()}
    log("D153 recorded minus exact:", {k: v for k, v in out["factor_D153_recorded_diff"].items()})

    # ---------------- phi(C) validation
    allC = [c for lev in md["C_values_by_level"] for c in lev]
    distinct = sorted(set(allC))
    out["phi_validation"] = {"distinct_C_count": len(distinct),
                             "min_C": dstr(min(allC), 25), "max_C": dstr(max(allC), 25),
                             "levels_with_nontrivial_C": [i for i, lev in enumerate(md["C_values_by_level"])
                                                          if any(c < 1 - Decimal("1e-50") for c in lev)]}
    # Decimal phi at all distinct C, compare to float phi_vec(C)
    maxdiff = 0.0
    recs = []
    for C in distinct:
        pd = phi_dec(C)
        pf = float(phi_vec(np.array([float(C)]))[0])
        maxdiff = max(maxdiff, abs(float(pd) - pf))
        recs.append({"C": dstr(C, 25), "phi": dstr(pd, 35), "phi_float": pf})
    out["phi_validation"]["max_abs_phi_dec_minus_phi_float"] = maxdiff
    out["phi_validation"]["binding_inequality_min_phi_plus_lnC"] = min(
        float(phi_dec(C)) + float(C.ln()) for C in distinct)
    out["phi_validation"]["phi_le_ln7_max_slack"] = max(
        math.log(7) - float(phi_dec(C)) for C in distinct)
    out["phi_validation"]["sample"] = recs[:: max(1, len(recs) // 12)][:12]
    log("phi distinct C:", len(distinct), "max |phi_dec-phi_float|", maxdiff,
        "min(phi+lnC)", out["phi_validation"]["binding_inequality_min_phi_plus_lnC"])

    # random-distribution upper-bound check: phi(C) <= H(r) for all sampled r
    rng = np.random.default_rng(20261221)
    nsamp = 300000
    alpha = np.exp(rng.uniform(math.log(0.03), math.log(20.0), size=nsamp))
    G = rng.gamma(shape=alpha[:, None], scale=1.0, size=(nsamp, 7))
    Rr = G / G.sum(axis=1, keepdims=True)
    Cr = (Rr * Rr).sum(axis=1)
    Hr = -(Rr * np.log(np.clip(Rr, 1e-300, None))).sum(axis=1)
    # sparse random supports 2..7
    support = rng.integers(2, 8, size=nsamp)
    Rs = np.zeros((nsamp, 7))
    for i in range(nsamp):
        s = support[i]
        g = rng.gamma(0.3, 1.0, size=s)
        Rs[i, rng.choice(7, size=s, replace=False)] = g / g.sum()
    Cs = (Rs * Rs).sum(axis=1)
    Hs = -(Rs * np.log(np.clip(Rs, 1e-300, None))).sum(axis=1)
    Cs = np.concatenate([Cr, Cs])
    Hs = np.concatenate([Hr, Hs])
    # dedupe C grid for phi comparison
    C_round = np.round(Cs, 12)
    uq, idx = np.unique(C_round, return_index=True)
    phiu = phi_vec(Cs[idx])
    # compare each sample to its grid phi; phi is Lipschitz in C, grid error small
    phi_all = np.interp(Cs, uq, phiu)
    slack = Hs - phi_all
    j = int(np.argmin(slack))
    out["phi_validation"]["random_upper_bound_check"] = {
        "samples": int(len(Cs)), "min_H_minus_phi": float(slack[j]),
        "min_at_C": float(Cs[j]), "nonnegative": bool(slack[j] > -1e-9),
        "also_H_ge_minus_lnC": bool(np.all(Hs + 1e-12 >= -np.log(Cs))),
    }
    log("random upper bound check: samples", len(Cs), "min H-phi", float(slack[j]),
        "at C", float(Cs[j]))

    # a few scipy SLSQP direct constrained minimisations at selected C
    try:
        from scipy.optimize import minimize
        sel_idx = [0, len(distinct) // 4, len(distinct) // 2, 3 * len(distinct) // 4, len(distinct) - 1]
        sel_idx = sorted(set(sel_idx))
        slsqp_res = []
        for si in sel_idx:
            C = float(distinct[si])
            bestH = None
            for st in range(8):
                r0 = rng.dirichlet(np.ones(7) * (0.3 + st))
                r0 = r0 / r0.sum()
                # project to collision C approximately by scaling sqrt(C/C0)
                c0 = float((r0 * r0).sum())
                r0 = np.clip(r0 * math.sqrt(C / c0), 0, 1)
                r0 = r0 / r0.sum()

                def fobj(r):
                    rr = np.clip(r, 1e-300, None)
                    return float(-(rr * np.log(rr)).sum())

                cons = [{"type": "eq", "fun": lambda r: r.sum() - 1.0},
                        {"type": "eq", "fun": lambda r, C=C: float((r * r).sum()) - C}]
                res = minimize(fobj, r0, method="SLSQP", bounds=[(0, 1)] * 7,
                               constraints=cons, options={"maxiter": 500, "ftol": 1e-13})
                if res.success or res.status in (0,):
                    r = np.clip(res.x, 0, None)
                    r = r / r.sum()
                    c = float((r * r).sum())
                    if abs(c - C) < 1e-7:
                        H = float(-(np.clip(r, 1e-300, None) * np.log(np.clip(r, 1e-300, None))).sum())
                        if bestH is None or H < bestH:
                            bestH = H
            slsqp_res.append({"C": C, "phi_decimal_float": float(phi_dec(distinct[si])),
                              "slsqp_best_H": bestH,
                              "slsqp_minus_phi": None if bestH is None else bestH - float(phi_dec(distinct[si]))})
        out["phi_validation"]["slsqp_direct"] = slsqp_res
        log("slsqp direct:", [(round(x["C"], 6), None if x["slsqp_minus_phi"] is None else round(x["slsqp_minus_phi"], 9)) for x in slsqp_res])
    except Exception as e:  # pragma: no cover
        out["phi_validation"]["slsqp_direct_error"] = repr(e)
        log("slsqp skipped:", repr(e))

    # ---------------- inequalities
    out["inequalities"] = {
        "R_phi_ge_R2": bool(md["R_phi"] >= md["R2"]),
        "HminusL_ge_Rphi": bool(md["HminusL"] >= md["R_phi"]),
        "R2_positive": bool(md["R2"] > 0),
        "Rphi_positive": bool(md["R_phi"] > 0),
        "Rphi_ge_minus_target": bool(md["R_phi"] >= -md["target"]),
        "Rphi_minus_R2": dstr(md["R_phi"] - md["R2"], 30),
        "HminusL_minus_Rphi": dstr(md["HminusL"] - md["R_phi"], 30),
        "Rphi_minus_0": dstr(md["R_phi"], 30),
    }
    log("inequalities:", out["inequalities"])

    out["wall"] = round(time.time() - t0, 2)
    with open(OUT / "02_metrics_precision.json", "w") as f:
        json.dump(out, f, indent=1, default=str)
    with open(OUT / "02_run.log", "w") as f:
        f.write("\n".join(LOG) + "\n")
    log("wrote", OUT / "02_metrics_precision.json", "wall", out["wall"])


if __name__ == "__main__":
    main()
