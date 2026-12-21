#!/usr/bin/env python3
"""Phase 11 / w4: Gibbs coupling / CE-bound checks at u1."""
from __future__ import annotations
import json, math, pathlib
import numpy as np

ROOT = pathlib.Path(__file__).resolve().parent.parent
OUT = ROOT / "outputs" / "01_gibbs_ce.json"
U1 = 1 / (2 * math.cos(math.pi / 7))
TH = 7 / (1 + 2 * U1)
LNTH = math.log(TH)
LN1U = math.log(1 / U1)
LN7 = math.log(7)


def h(x):
    if x <= 0 or x >= 1:
        return 0.0
    return -x * math.log(x) - (1 - x) * math.log(1 - x)


def main():
    targets = {"weak_gap_per_n": (17 / 16 - 1) * LNTH,
               "strong_gap_per_n": (2 / 3) * LN7 - LNTH,
               "strong_entropy_per_n": (2 / 3) * LN7,
               "H_gap_target": (17 / 16) * LNTH}
    out = {"u1": U1, "theta": TH, "ln_theta": LNTH, "ln1_over_u1": LN1U,
           "targets": targets, "points": []}

    # Uniform full support at u1: p=1/7^n, m=theta^-n, t=(theta/7)^n
    for n in (1, 2, 3):
        t = (TH / 7) ** n
        Lam = 2 * U1 / (1 + 2 * U1)
        H = n * LN7
        L = n * LNTH
        gap = H - L
        mSth = h(t)  # m * sum t_x h(t_x) = h(t) since p uniform
        sub = n * Lam * LN1U
        ce_rhs = mSth - sub
        out["points"].append({
            "name": f"uniform n={n}", "n": n, "kind": "full-support face point",
            "t": t, "H": H, "L": L, "gap_H_minus_L": gap,
            "m_sum_t_h_t": mSth, "nLambda_ln1overu": sub, "CE_RHS": ce_rhs,
            "CE_rhs_negative": ce_rhs < 0,
            "CE_RHS_ge_weak_target": ce_rhs >= targets["weak_gap_per_n"] * n,
            "CE_RHS_ge_strong_target": ce_rhs >= targets["strong_gap_per_n"] * n,
        })
        print("uniform", n, "gap", gap, "CE_RHS", ce_rhs, "sub", sub, flush=True)

    # p_H n=3 at u1: uniform on H, t=theta^3/49
    n = 3
    m = TH ** (-n)
    t = 1 / (49 * m)
    H = math.log(49)
    L = n * LNTH
    gap = H - L
    # E_q[a] = 6u1^3/(1+2u1^3); n Lambda = E_a
    Ea = 6 * U1 ** 3 / (1 + 2 * U1 ** 3)
    nLam = Ea
    mSth = h(t)  # as computed: m*49*t*h(t)=h(t)
    sub = nLam * LN1U
    out["points"].append({
        "name": "p_H n=3", "n": 3, "kind": "u1 hyperplane global minimizer",
        "t": t, "H": H, "L": L, "gap_H_minus_L": gap,
        "m_sum_t_h_t": mSth, "nLambda_ln1overu": sub, "CE_RHS": mSth - sub,
        "CE_RHS_ge_weak_target": mSth - sub >= targets["weak_gap_per_n"] * 3,
        "CE_RHS_ge_strong_target": mSth - sub >= targets["strong_gap_per_n"] * 3,
        "gap_ge_weak_target": gap >= targets["weak_gap_per_n"] * 3,
        "gap_ge_strong_target": gap >= targets["strong_gap_per_n"] * 3,
    })

    # n=1 p1 vertex with rho=u1, phi=0: p_x=(1/7)(1+2u1 cos(2pi*3x/7))
    n = 1; m = TH ** (-1)
    ps = [(1 / 7) * (1 + 2 * U1 * math.cos(2 * math.pi * 3 * x / 7)) for x in range(7)]
    ps = [max(p, 0.0) for p in ps]
    ts = [p / m for p in ps]
    H = -sum(p * math.log(p) for p in ps if p > 1e-15)
    L = LNTH
    Lam = 0.23411318061389413
    mS = m * sum(t_ * h(t_) for t_ in ts)
    sub = n * Lam * LN1U
    out["points"].append({
        "name": "p1 n=1 vertex", "n": 1, "kind": "exact vertex",
        "t_values": ts, "H": H, "L": L, "gap_H_minus_L": H - L,
        "m_sum_t_h_t": mS, "nLambda_ln1overu": sub, "CE_RHS": mS - sub,
        "CE_RHS_ge_weak_target": mS - sub >= targets["weak_gap_per_n"],
        "CE_RHS_ge_strong_target": mS - sub >= targets["strong_gap_per_n"],
    })

    # n=2 p2 prior read-only
    try:
        path = ROOT.parents[3] / "runs/phase6/pod_e_entropy/members/c7-e-w1/outputs/n2_minimizers.json"
        d = json.loads(path.read_text())
        p = np.array(d[0]["p"], dtype=float)
        m2 = d[0]["m"]
        n = 2
        H = float(-np.sum(p[p > 1e-14] * np.log(p[p > 1e-14])))
        L = n * LNTH
        t2 = p / m2
        Lam = 0.19403410576928742
        mS = m2 * sum(float(t_ * h(float(t_))) for t_ in t2 if t_ > 1e-14)
        sub = n * Lam * LN1U
        out["points"].append({
            "name": "p2 n=2 prior", "n": 2, "kind": "phase6 exact global candidate",
            "H": H, "L": L, "gap_H_minus_L": H - L,
            "m_sum_t_h_t": mS, "nLambda_ln1overu": sub, "CE_RHS": mS - sub,
            "CE_RHS_ge_weak_target": mS - sub >= targets["weak_gap_per_n"] * n,
            "CE_RHS_ge_strong_target": mS - sub >= targets["strong_gap_per_n"] * n,
            "max_t": float(t2.max()), "min_t": float(t2[t2 > 1e-12].min()),
        })
    except Exception as e:
        out["p2_load_note"] = str(e)

    # uniform Gibbs kernel K eigenvalues at u1
    eigW = [1 + 2 * U1 * math.cos(2 * math.pi * k / 7) for k in range(7)]
    eigK = [ew / (1 + 2 * U1) for ew in eigW]
    out["uniform_K_spectrum"] = {
        "W_eigs": eigW, "K_eigs": eigK,
        "spectral_gap": 1 - sorted(eigK)[-2],
        "note": "K=(theta/7)^n W^⊗n at uniform; eigenvalues (1+2u1 cos(2pi k/7))/(1+2u1)."
    }
    out["conclusion"] = {
        "CE_bound_definition": "CE RHS = m sum_x t_x h(t_x) - n Lambda ln(1/u1); if valid, lower bounds H-L.",
        "uniform_negative": "At uniform full support, CE RHS = h((theta/7)^n) - n*(2u1/(1+2u1))*ln(1/u1). n=3: .3427-.9294=-.5867<0, while H-L=3ln(7/theta)=2.2399>0. CE bound alone cannot even prove positivity.",
        "pH_too_weak": "At n=3 hyperplane p_H, CE RHS=.117456; H-L=.294035; weak target n*.0749539=.224862; strong target .294035. CE RHS is below both targets.",
        "assessment": "The diagonal-atom CE lower bound is not tight enough at p_H and negative at uniform; a proof needs a stronger lower bound on H(Y|X) using full conditional K(x,.) distribution/weights/support or another entropy/spectral inequality. Uniform K has spectral gap ~0.198; no applicable quantitative lower bound reaching target was obtained."
    }
    OUT.write_text(json.dumps(out, indent=2) + "\n")
    print(json.dumps({"uniform points": [p for p in out["points"] if p["name"].startswith("uniform")],
                      "pH": [p for p in out["points"] if p["name"].startswith("p_H")],
                      "p2": [p for p in out["points"] if p["name"].startswith("p2")],
                      "uniform_K_spectrum": out["uniform_K_spectrum"]}, indent=2)[:3200])
    print("wrote", OUT)


if __name__ == "__main__":
    main()
