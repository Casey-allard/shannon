#!/usr/bin/env python3
"""Lead Round-2: projected-gradient polish of the normalized rank-16 GNS
near-candidate (general PSD beta ensemble, m=11, r=16).

Loads agents/lq-pod4-lower/outputs/gns_r16/gns_r16_candidate.npz (from
lead_gns_reconstruct.py), runs PGD on Fo_cross with Dykstra projection onto
{beta_i^u >= 0, sum_u beta_i^u = rho (fixed or free)}, records the best
ensemble and verifies with common.verify_ensemble. Writes under lead outputs.
"""
import argparse
import json
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
AGENT = os.path.dirname(HERE)
R2 = os.path.dirname(os.path.dirname(AGENT))
OUT = os.path.join(AGENT, "outputs")
sys.path.insert(0, os.path.join(R2, "common"))
import c7sq  # noqa: E402

N = 49
NBR = np.array([[v for v in range(N) if c7sq.M[u, v] > 0] for u in range(N)], dtype=int)
assert NBR.shape == (49, 9)


def herm(B):
    return 0.5 * (B + np.conj(np.swapaxes(B, -1, -2)))


def proj_psd(B):
    w, V = np.linalg.eigh(herm(B))
    w = np.maximum(w, 0.0)
    return (V * w[..., None, :]) @ np.conj(np.swapaxes(V, -1, -2))


def proj_sum(B, rho_target=None):
    B = herm(B)
    S = B.sum(axis=1)
    if rho_target is None:
        rho_bar = S.mean(axis=0)
    else:
        rho_bar = rho_target
    delta = (rho_bar[None, :, :] - S) / float(N)
    return B + delta[:, None, :, :]


def proj_A(B, rho_target=None, inner=10):
    B = herm(B).copy()
    X = B.copy()
    p = np.zeros_like(X)
    q = np.zeros_like(X)
    for _ in range(inner):
        Y = proj_psd(X + p)
        p = X + p - Y
        X = proj_sum(Y + q, rho_target)
        q = Y + q - X
    return X


def cross_eval(B, need_grad=True):
    B = herm(B)
    B2 = np.matmul(B, B)
    S2 = B2[:, NBR].sum(axis=2)  # (m,N,r,r)
    T = S2.sum(axis=0, keepdims=True) - S2
    Fo = float(np.real(np.einsum("iuab,iuba->", B2, T)))
    if not need_grad:
        return Fo, None
    G = 2.0 * (np.matmul(B, T) + np.matmul(T, B))
    return Fo, herm(G)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--mode", choices=["fixed", "free"], default="fixed")
    ap.add_argument("--steps", type=int, default=80)
    ap.add_argument("--inner", type=int, default=10)
    ap.add_argument("--eta0", type=float, default=0.05)
    ap.add_argument("--tag", default="gns16")
    args = ap.parse_args()
    cand = os.path.join(OUT, "gns_r16", "gns_r16_candidate.npz")
    z = np.load(cand)
    rho0 = np.asarray(z["rho"], dtype=np.complex128)
    B = np.asarray(z["betas"], dtype=np.complex128)
    rho_target = rho0 if args.mode == "fixed" else None
    r, m = B.shape[2], B.shape[0]
    report = {"mode": args.mode, "steps": args.steps, "inner": args.inner,
              "eta0": args.eta0, "history": []}
    t0 = time.time()
    Fo, G = cross_eval(B)
    best_Fo = Fo
    best_B = B.copy()
    eta = args.eta0
    for k in range(args.steps):
        accepted = False
        shrinks = 0
        for _ in range(10):
            Bt = proj_A(B - eta * G, rho_target=rho_target, inner=args.inner)
            Ft, Gt = cross_eval(Bt)
            if Ft < Fo - 1e-16:
                B, Fo, G = Bt, Ft, Gt
                accepted = True
                break
            eta *= 0.5
            shrinks += 1
        if not accepted:
            # recompute at current B (may have stale G)
            Fo, G = cross_eval(B)
        if Fo < best_Fo:
            best_Fo = Fo
            best_B = B.copy()
        if k % 5 == 0 or k == args.steps - 1:
            rep = c7sq.verify_ensemble(best_B[0].sum(axis=0), best_B)
            print("k=%d Fo=%.8e best_Fo=%.8e eta=%.3e cross=%.4e minEig=%.3e (%.1fs)" % (
                k, Fo, best_Fo, eta, rep["cross_product_fro_max"],
                rep["min_eig_beta"], time.time() - t0), flush=True)
            report["history"].append({"k": k, "Fo": Fo, "best_Fo": best_Fo,
                                      "eta": eta,
                                      "cross_product_fro_max": rep["cross_product_fro_max"]})
        if accepted:
            eta = min(eta * 1.2, 2.0)
    rho_best = best_B[0].sum(axis=0)
    res = c7sq.verify_ensemble(rho_best, best_B)
    report["final_verify"] = {k: res[k] for k in (
        "min_eig_rho", "min_eig_beta", "sum_residual",
        "cross_product_fro_max", "cross_product_fro_rel",
        "feasible_numeric_1e-12")}
    report["best_Fo"] = best_Fo
    report["final_Fo"] = Fo
    report["elapsed_seconds"] = round(time.time() - t0, 2)
    odir = os.path.join(OUT, "lead_polish_" + args.tag)
    os.makedirs(odir, exist_ok=True)
    man = c7sq.save_candidate(
        odir, rho_best, best_B,
        meta={"note": "lead PGD polish of normalized rank-16 GNS candidate",
              "mode": args.mode, "steps": args.steps, "inner": args.inner,
              "best_Fo": best_Fo},
        prefix="polished_" + args.tag)
    report["saved_manifest"] = man
    with open(os.path.join(OUT, "lead_polish_%s.json" % args.tag), "w") as f:
        json.dump(report, f, indent=2)
    print(json.dumps({"best_Fo": best_Fo, "final_verify": report["final_verify"],
                      "elapsed": report["elapsed_seconds"]}, indent=2))


if __name__ == "__main__":
    main()
