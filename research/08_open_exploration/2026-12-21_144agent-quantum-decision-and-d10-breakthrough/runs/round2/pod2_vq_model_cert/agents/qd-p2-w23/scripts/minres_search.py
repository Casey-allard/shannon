#!/usr/bin/env python3
"""Bounded projected/min-residual search on the reduced pseudo-moment
variables z in R^4208 (x = T z, all 749 canonical equalities exact).

Objective (all 32 corrected PSD blocks, including the sign-corrected K_V
blocks):
    J(z) = sum_k sum_{lambda_i(B_k(z))<0} lambda_i^2
           + w_ineq * sum_r max((Aineq z - b_ineq)_r, 0)^2
           + w_p * (p(z) - p0)^2          (only if p is pinned)
where svec(B_k(z)) = b_psd_k - (Apsd_red z)_k.  The exported corrected model
has VQ tail A=-R so this gives svec(K_V block)=R_k x exactly.

Gradient via eigen-derivative:
  G_M = 2 sum_{lambda<0} lambda v v^T,  grad_z = -Apsd_red^T w_svec(G_M).
"""
from __future__ import annotations

import json
import os
import sys
import time

import numpy as np
import scipy.optimize as opt
import scipy.sparse as sp
import scipy.sparse.linalg as spla

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import vqlib as vl  # noqa: E402

OUT = vl.OUT


def make_problem(w_ineq=1e2, w_p=0.0, p0=0.0):
    m = vl.load_model()
    dims = m["dims"]
    labels = m["labels"]
    offs = m["row_offsets"]
    Ared = m["Apsd_red"].tocsr()
    AredT = Ared.T.tocsr()
    bpsd = m["b_psd"]
    Ai = m["Aineq_red"].tocsr()
    AiT = Ai.T.tocsr()
    bi = m["b_ineq"]
    Trow = m["T"].getrow(0).tocsc()
    stats = {"n_eval": 0, "n_grad": 0}

    def unpack_svec(s_all):
        blocks = []
        for k in range(32):
            lo, hi = int(offs[k]), int(offs[k + 1])
            blocks.append(vl.svec_to_mat(s_all[lo:hi], int(dims[k])))
        return blocks

    def eval_full(z, need_grad=True):
        z = np.asarray(z, dtype=np.float64).ravel()
        s_all = np.asarray(bpsd - Ared @ z).ravel()
        stats["n_eval"] += 1
        F = 0.0
        w_all = np.zeros(33048, dtype=np.float64) if need_grad else None
        min_eigs = np.zeros(32)
        neg_sq = np.zeros(32)
        for k in range(32):
            n = int(dims[k])
            lo, hi = int(offs[k]), int(offs[k + 1])
            M = vl.svec_to_mat(s_all[lo:hi], n)
            # eigh returns ascending eigenvalues
            ew, U = np.linalg.eigh(M)
            min_eigs[k] = float(ew[0])
            neg = ew < 0.0
            if np.any(neg):
                lam = ew[neg]
                neg_sq[k] = float(np.sum(lam ** 2))
                F += neg_sq[k]
                if need_grad:
                    # G_M = 2 sum lam v v^T
                    Vneg = U[:, neg]
                    Gmat = 2.0 * (Vneg * lam[None, :]) @ Vneg.T
                    # svec row-major sqrt2: diag G_ii; offdiag sqrt2 G_ij
                    iu, ju = np.triu_indices(n)
                    w = Gmat[iu, ju].copy()
                    off = iu != ju
                    w[off] *= np.sqrt(2.0)
                    w_all[lo:hi] = w
        grad = np.zeros_like(z) if need_grad else None
        if need_grad:
            grad = -(AredT @ w_all)
        # inequality penalty: max(Ai z - bi, 0)^2
        aiv = np.asarray(Ai @ z).ravel() - bi
        iv = np.maximum(aiv, 0.0)
        F += w_ineq * float(iv @ iv)
        if need_grad:
            grad += 2.0 * w_ineq * np.asarray(AiT @ iv).ravel()
        p = float(np.asarray(Trow @ z).ravel()[0]) if Trow.nnz else 0.0
        if w_p != 0.0:
            F += w_p * (p - p0) ** 2
            if need_grad:
                grad += 2.0 * w_p * (p - p0) * np.asarray(Trow.toarray()).ravel()
        return {
            "J": float(F), "grad": grad, "p": p,
            "min_eigs": min_eigs, "neg_sq": neg_sq,
            "ineq_viol": iv, "F_psd": float(np.sum(neg_sq)),
            "F_ineq": float(w_ineq * (iv @ iv)),
        }

    return {"m": m, "eval_full": eval_full, "stats": stats,
            "Ared": Ared, "Trow": Trow}


def summarize(ev):
    m = ev["min_eigs"]
    return {
        "J": ev["J"], "p": ev["p"],
        "F_psd": ev["F_psd"], "F_ineq": ev["F_ineq"],
        "min_eig_old22": float(np.min(m[:22])),
        "min_eig_VQ10": float(np.min(m[22:])),
        "min_eig_overall": float(np.min(m)),
        "neg_sq_old22": float(np.sum(ev["neg_sq"][:22])),
        "neg_sq_VQ10": float(np.sum(ev["neg_sq"][22:])),
        "max_ineq_viol": float(np.max(ev["ineq_viol"])),
        "block_min_eigs": [float(x) for x in m],
    }


def main():
    m = vl.load_model()
    T = m["T"]
    x_full = vl.round1_x_full()
    z_ls = spla.lsqr(T, x_full, atol=1e-13, btol=1e-13, iter_lim=10000)[0]
    p0 = float(np.asarray(T.getrow(0) @ z_ls).ravel()[0]) if T.getrow(0).nnz else float(x_full[0])
    lead_path = (vl.CAMP + "/runs/round2/pod2_vq_model_cert/agents/qd-pod2/"
                 "outputs/lead_scs_corrected_x.npz")
    x_lead = np.load(lead_path)["x"].astype(np.float64)
    z_lead = spla.lsqr(T, x_lead, atol=1e-14, btol=1e-14, iter_lim=20000)[0]
    p_lead = float(np.asarray(T.getrow(0) @ z_lead).ravel()[0])
    print("p0 (from z_ls) =", p0, "p_cap 1/49 =", 1 / 49, flush=True)

    # benchmark and gradient check with free-p problem
    prob = make_problem(w_ineq=1e2, w_p=0.0, p0=0.0)
    t0 = time.time()
    ev = prob["eval_full"](z_ls)
    print("benchmark free eval sec", round(time.time() - t0, 3),
          "J", ev["J"], "p", ev["p"], "min old", np.min(ev["min_eigs"][:22]),
          "min VQ", np.min(ev["min_eigs"][22:]), "F_psd", ev["F_psd"], flush=True)
    # finite-difference gradient check on a random direction at z_ls
    rng = np.random.default_rng(123)
    d = rng.normal(size=z_ls.size)
    d /= np.linalg.norm(d)
    eps = 1e-6
    evp = prob["eval_full"](z_ls + eps * d, need_grad=False)
    evm = prob["eval_full"](z_ls - eps * d, need_grad=False)
    num = (evp["J"] - evm["J"]) / (2 * eps)
    pred = float(ev["grad"] @ d)
    print("grad check pred", pred, "num", num,
          "rel", abs(pred - num) / max(abs(num), 1e-30), flush=True)

    ev_lead = prob["eval_full"](z_lead, need_grad=False)
    print("lead-projected point: p", ev_lead["p"], "J", ev_lead["J"],
          "min old", np.min(ev_lead["min_eigs"][:22]), "min VQ",
          np.min(ev_lead["min_eigs"][22:]), flush=True)
    out = {"p0_z_ls": p0, "p_lead": p_lead,
           "initial_evals": {"z_ls": summarize(ev),
                             "z_lead": summarize(ev_lead)}, "runs": {}}
    # ---- helper to run L-BFGS-B ---------------------------------------
    def run_lbfgs(tag, z0, w_ineq, w_p, p0_target, maxiter=80, maxfun=200,
                  ftol=1e-14, gtol=1e-9):
        prob = make_problem(w_ineq=w_ineq, w_p=w_p, p0=p0_target)
        hist = []
        t0 = time.time()

        def fun(z):
            ev = prob["eval_full"](z, need_grad=True)
            if len(hist) < 3 or len(hist) % 5 == 0:
                hist.append({"call": len(hist), "J": ev["J"], "p": ev["p"],
                             "F_psd": ev["F_psd"], "min_VQ": float(np.min(ev["min_eigs"][22:])),
                             "min_old": float(np.min(ev["min_eigs"][:22]))})
            return ev["J"], ev["grad"]

        res = opt.minimize(fun, z0, jac=True, method="L-BFGS-B",
                           options={"maxiter": maxiter, "maxfun": maxfun,
                                    "maxls": 40, "ftol": ftol, "gtol": gtol})
        evf = prob["eval_full"](res.x, need_grad=True)
        rec = {"tag": tag, "status": str(res.message), "nit": int(res.nit),
               "nfev": int(res.nfev), "w_ineq": w_ineq, "w_p": w_p,
               "p0_target": p0_target, "sec": round(time.time() - t0, 2),
               "final": summarize(evf), "history": hist,
               "z": res.x, "x": np.asarray(T @ res.x).ravel(),
               "grad_norm": float(np.linalg.norm(evf["grad"]))}
        print(f"RUN {tag}: status={res.message} nit={res.nit} sec={rec['sec']} "
              f"J={evf['J']:.6e} p={evf['p']:.8g} Fpsd={evf['F_psd']:.4e} "
              f"minOld={np.min(evf['min_eigs'][:22]):.3e} "
              f"minVQ={np.min(evf['min_eigs'][22:]):.3e}", flush=True)
        return rec

    runs = {}
    # 1. Start from lead's near-feasible corrected SCS point, free p
    runs["leadstart_free_p"] = run_lbfgs("leadstart_free_p", z_lead,
                                         w_ineq=1e2, w_p=0.0,
                                         p0_target=0.0, maxiter=80, maxfun=150)
    # 2. Start from lead point, p pinned near cap 1/49
    runs["leadstart_pinned_cap"] = run_lbfgs("leadstart_pinned_cap", z_lead,
                                             w_ineq=1e2, w_p=1e4,
                                             p0_target=1.0 / 49.0,
                                             maxiter=80, maxfun=150)
    # 3. Start from z_ls (round-1 SCS projected onto canonical equalities), free p
    runs["zls_free_p"] = run_lbfgs("zls_free_p", z_ls, w_ineq=1e2,
                                   w_p=0.0, p0_target=0.0,
                                   maxiter=80, maxfun=120)
    # 4. Start from z_ls, p pinned at its round-1 SCS value
    runs["zls_pinned_scs"] = run_lbfgs("zls_pinned_scs", z_ls, w_ineq=1e2,
                                       w_p=1e4, p0_target=p0,
                                       maxiter=80, maxfun=120)
    # Save arrays/records (without huge z/x in main json; save separately)
    for tag, rec in runs.items():
        z = rec.pop("z")
        x = rec.pop("x")
        np.savez_compressed(os.path.join(OUT, "arrays", f"minres_{tag}.npz"),
                            z=z, x=x)
        # evaluate cuts at final point
        cutnpz = np.load(os.path.join(OUT, "arrays", "kv_cuts.npz"))
        cz = cutnpz["c_z"]
        cut_vals = [float(cz[i] @ z) for i in range(cz.shape[0])]
        rec["cut_values_at_final"] = cut_vals
        rec["n_cuts_violated"] = int(sum(v < -1e-9 for v in cut_vals))
    out["runs"] = runs
    with open(os.path.join(OUT, "minres_results.json"), "w") as fh:
        json.dump(out, fh, indent=1)
    print("saved minres_results.json", flush=True)


if __name__ == "__main__":
    main()
