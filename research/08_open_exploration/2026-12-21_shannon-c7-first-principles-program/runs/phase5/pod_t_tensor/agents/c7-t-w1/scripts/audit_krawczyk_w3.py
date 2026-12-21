#!/usr/bin/env python3
"""Phase 4 w1: independent EXACT-RATIONAL Fraction interval audit of w3's
general Krawczyk64 certificate for E77_9_rank(7,7,7)_sz33.

Steps: reproduce the numeric solution xstar deterministically exactly as w3
(seed 31, restarts 8, max_nfev 300, attempts 31,48,65 until rank 64 and
residual<1e-11); rebuild T from escape77_milp.json support index 9; use w3's
free/fixed variable lists; do all Phi, Jacobian, interval products and Krawczyk
operator computations with fractions.Fraction interval arithmetic (no floats
in the interval part). The preconditioner Y is a rational approximate inverse
of J_sel at the rational center xc = exact binary values of xstar floats.
Outputs ../outputs/audit_krawczyk_w3_E77_9.json, .log
"""
import sys, os, json, math, time
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from fractions import Fraction
import numpy as np

ROOT = os.path.abspath(os.path.join(HERE, "..", "..", "..", "..", "..", ".."))
W3 = os.path.join(ROOT, "runs", "phase4", "pod_t_tensor", "agents", "c7-t-w3")
W4 = os.path.join(ROOT, "runs", "phase2", "pod_t_tensor", "agents", "c7-t-w4")
sys.path.insert(0, os.path.join(W3, "scripts"))
import w3p4_lib as L3
import krawczyk_general as KG

P = [1000003, 1000033]

def build_T(idx=9):
    with open(os.path.join(W4, "outputs", "escape77_milp.json")) as fh:
        e77 = json.load(fh)
    s = e77["supports"][idx]
    T = [[[Fraction(0) for _ in range(7)] for _ in range(7)] for _ in range(7)]
    for u in range(7): T[u][u][u] = Fraction(1)
    for (u, a, b) in s["O"]: T[int(u)][int(a)][int(b)] = Fraction(1)
    Tn = np.asarray(L3.T_to_numpy(T))
    supp = [(u, a, b, 1) for u in range(7) for a in range(7) for b in range(7) if T[u][a][b] != 0]
    return T, Tn, supp

def reproduce_xstar(Tn):
    attempts = []
    for attempt in range(3):
        seed = 31 + attempt * 17
        t0 = time.time()
        rn, x = L3.find_D4_numeric(Tn, restarts=8, seed=seed, max_nfev=300)
        rk = None
        if x is not None:
            J = L3.jacobian_d4(x, Tn)
            sv = np.linalg.svd(J, compute_uv=False)
            rk = int((sv > 1e-7).sum())
        attempts.append({"attempt": attempt, "seed": seed, "residual": rn, "rank": rk, "seconds": time.time() - t0})
        print("reproduce attempt", attempt, "seed", seed, "res", rn, "rank", rk, "t", attempt, time.time() - t0, flush=True)
        if x is not None and rk == 64 and rn < 1e-11:
            return x, attempts
    return None, attempts

def main():
    t0 = time.time()
    idx = int(sys.argv[1]) if len(sys.argv) > 1 else 9
    T, Tn, supp = build_T(idx)
    xstar, attempts = reproduce_xstar(Tn)
    out = {"candidate_index": idx, "T_nnz": len(supp), "reproduction_attempts": attempts,
           "xstar_found": xstar is not None}
    if xstar is None:
        out["verdict"] = "REJECT: could not reproduce numeric full-rank solution"
        _save(out, idx); return
    with open(os.path.join(W3, "outputs", "p4_krawczyk_general.json")) as fh:
        w3out = json.load(fh)
    keys = [k for k in w3out if k.startswith("E77_%d_" % idx)]
    if not keys:
        out["verdict"] = "REJECT: no w3 Krawczyk record for index %d" % idx; _save(out, idx); return
    rec = w3out[keys[0]]
    out["candidate"] = keys[0]
    free = rec["free_vars"]; fixed = rec["fixed_vars"]
    assert len(free) == 64 and len(fixed) == 20 and sorted(free + fixed) == list(range(84))
    # exact binary rational centers of the float xstar
    xc = [Fraction(float(v)) for v in xstar]  # exact rational of each float
    Jex = KG.jac_frac(xc, supp, list(range(84)))
    rk1 = KG.rank_mod_rows(KG.frac_m(Jex, P[0]), P[0])[0]
    rk2 = KG.rank_mod_rows(KG.frac_m(Jex, P[1]), P[1])[0]
    out["exact_rank_of_full_J_at_xstar_centers_mod_p"] = [rk1, rk2]
    Jsel = KG.jac_frac(xc, supp, free)
    Jsel_np = np.array([[float(Jsel[i][j]) for j in range(64)] for i in range(64)])
    Ynp = np.linalg.inv(Jsel_np)
    out["Jsel_float_cond"] = float(np.linalg.cond(Jsel_np))
    G0 = [a - Fraction(b) for a, b in zip(KG.phi_frac(xc, supp),
        [1 if (i == j == k) else 0 for i in range(4) for j in range(4) for k in range(4)])]
    out["max_abs_G_at_center_float"] = float(max(abs(v) for v in G0))
    out["num_nonzero_G_at_center"] = sum(1 for v in G0 if v != 0)
    trials = []
    verdict = None
    for yden in [10**7, 10**9, 10**6]:
        Yrat = [[Fraction(float(Ynp[i][j])).limit_denominator(yden) for j in range(64)] for i in range(64)]
        ry1 = KG.rank_mod_rows(KG.frac_m(Yrat, P[0]), P[0])[0]
        ry2 = KG.rank_mod_rows(KG.frac_m(Yrat, P[1]), P[1])[0]
        if ry1 < 64 or ry2 < 64: continue
        # z = Y G0 (exact rational vector)
        zvec = []
        for i in range(64):
            ssum = Fraction(0)
            for j in range(64):
                ssum += Yrat[i][j] * G0[j]
            zvec.append(ssum)
        Yiv = [[(Yrat[i][j], Yrat[i][j]) for j in range(64)] for i in range(64)]
        Iiv = [[(Fraction(1), Fraction(1)) if i == j else (Fraction(0), Fraction(0)) for j in range(64)] for i in range(64)]
        for r in [Fraction(1, 10**10), Fraction(1, 10**9), Fraction(1, 10**8), Fraction(1, 10**7),
                  Fraction(1, 10**6), Fraction(1, 10**5), Fraction(1, 10**4)]:
            xiv = [(v, v) for v in xc]
            for c in free:
                xiv[c] = (xc[c] - r, xc[c] + r)
            Jiv = KG.jac_interval(xiv, supp, free)
            YJ = KG.iv_matmul(Yiv, Jiv)
            Mmat = [[KG.iv_sub(Iiv[i][j], YJ[i][j]) for j in range(64)] for i in range(64)]
            dx = [(-r, r) for _ in range(64)]
            Mdx = KG.iv_matvec(Mmat, dx)
            Kiv = []
            for i in range(64):
                base = xc[free[i]] - zvec[i]
                Kiv.append((base + Mdx[i][0], base + Mdx[i][1]))
            included = all(Kiv[i][0] > xc[free[i]] - r and Kiv[i][1] < xc[free[i]] + r for i in range(64))
            margins = [min(Kiv[i][0] - (xc[free[i]] - r), (xc[free[i]] + r) - Kiv[i][1]) for i in range(64)]
            max_width = max(Kiv[i][1] - Kiv[i][0] for i in range(64))
            tr = {"Y_den_limit": yden, "Y_rank_mod_p": [ry1, ry2], "radius": str(r),
                  "krawczyk_inclusion_64": bool(included),
                  "min_margin_exact": str(min(margins)), "min_margin_float": float(min(margins)),
                  "max_K_width_float": float(max_width)}
            trials.append(tr)
            print("den", yden, "r", r, "included", included, "margin", float(min(margins)), flush=True)
            if included:
                verdict = "ACCEPT: exact-rational Krawczyk inclusion on all 64 equations, full 64x64 square subsystem"
                break
        if verdict: break
    out["trials"] = trials
    out["verdict"] = verdict if verdict else "REJECT: exact-rational Krawczyk inclusion failed for tested rational preconditioners/radii"
    out["w3_reported"] = {k: rec.get(k) for k in ["free_vars", "fixed_vars", "zmax", "radius", "krawczyk_inclusion_64", "min_margin", "status"]}
    out["elapsed_s"] = time.time() - t0
    _save(out, idx)
    print("VERDICT", out["verdict"], flush=True)

def _save(out, idx=9):
    os.makedirs(os.path.join(HERE, "..", "outputs"), exist_ok=True)
    with open(os.path.join(HERE, "..", "outputs", "audit_krawczyk_w3_E77_%d.json" % idx), "w") as fh:
        json.dump(out, fh, indent=1)

if __name__ == "__main__":
    main()
