#!/usr/bin/env python3
"""W06 family A: fully translation-covariant rank-one-per-site frames.

Setting.  Vertices u=(a,b) in Z7^2.  For message i, assume each frame is
covariant under the translation group T=Z7^2 in a COMMON diagonal character
basis:
    w_i^u[a] = sqrt(p_a) exp(i theta_{i,a}) chi_{s_a}(u)
with distinct characters chi_{s_a}, s_a in Z7^2 (a=0..r-1) and p_a>0 shared
across messages.  Then
    W_i^* W_i = 49 diag(p_a) =: rho      (frame-exact for every theta, p),
and the zero-error condition for i != j and confusable d = v-u in N={-1,0,1}^2 is
    sum_a p_a exp(i(theta_{j,a}-theta_{i,a})) chi_{s_a}(d) = 0   (all d in N).
Define the 9 x r evaluation matrix L_S[d,a] = chi_{s_a}(d).
Necessary condition: for h_{ij}[a] = p_a exp(i(theta_{j,a}-theta_{i,a})) one has
L_S h_{ij} = 0.  If L_S has full column rank r then h_{ij}=0, impossible for p>0:
so any m>r solution requires rank(L_S) < r.  This file

  (1) records rank/LS data for structured and random character sets S;
  (2) runs deterministic L-BFGS-B phase/weight optimization for many sets S;
  (3) saves all outcomes + best frames in outputs/.
"""
from __future__ import annotations

import argparse
import json
import math
import sys
import time

import numpy as np
from scipy.optimize import minimize

import structlib as S

w7 = np.exp(2j * np.pi / 7.0)
NBOX = [(d1, d2) for d1 in (-1, 0, 1) for d2 in (-1, 0, 1)]
CHARS = [(p, q) for p in range(7) for q in range(7)]
VCOORD = np.array(S.VERT, dtype=int)            # (49,2)


def chi(s, d):
    return w7 ** ((s[0] * d[0] + s[1] * d[1]) % 7)


def eval_matrix(Sset):
    return np.array([[chi(s, d) for s in Sset] for d in NBOX], dtype=complex)


def rank_eval(Sset, tol=1e-9):
    if not Sset:
        return 0
    sv = np.linalg.svd(eval_matrix(Sset), compute_uv=False)
    return int(np.sum(sv > tol * max(1.0, float(sv[0]))))


def build_W(Sset, theta, p):
    """W_i (49 x r) rows (w_i^u)^*."""
    m, r = theta.shape
    Sset = np.asarray(Sset, dtype=int)
    # phase at vertex u: chi_{s_a}(u)  (49,r)
    C = w7 ** ((VCOORD @ Sset.T) % 7)
    W = []
    for i in range(m):
        # w_i^u[a] = sqrt(p_a) e^{i theta_ia} chi_{s_a}(u)
        # W_i[u,a] = conj(w_i^u[a]) = sqrt(p_a) e^{-i theta} conj(chi)
        W.append(C.conj() * (np.exp(-1j * theta[i]) * np.sqrt(p))[None, :])
    return W


def objective(theta, p, Sset, return_grad=True):
    """Fo (2 sum_{i<j}||M o W_i W_j^*||_F^2)."""
    W = build_W(Sset, theta, p)
    m, r = theta.shape
    Fo = 0.0
    G = [np.zeros_like(x) for x in W]
    for i in range(m):
        for j in range(i + 1, m):
            K = S.M * (W[i] @ W[j].conj().T)
            Fo += 2.0 * float(np.sum(np.abs(K) ** 2))
            if return_grad:
                G[i] += 2.0 * (K @ W[j])
                G[j] += 2.0 * (K.conj().T @ W[i])
    if not return_grad:
        return Fo
    # chain rule: dFo/dtheta_{i,a} = 2 Im( sum_u conj(G_i[u,a]) W_i[u,a] )
    gt = np.zeros_like(theta)
    gp = np.zeros_like(p)
    for i in range(m):
        A = np.conj(G[i]) * W[i]          # (49,r)
        gt[i] = 2.0 * np.imag(A.sum(axis=0))
    # p_a = softmax?  here p is given positive; derivative wrt p_a:
    # dW_i[u,a]/dp_a = W_i[u,a]/(2 p_a); dFo/dp_a = 2 Re sum_{i,u} conj(G_i)*dW/dp
    for i in range(m):
        B = np.conj(G[i]) * W[i]
        gp += np.real(B.sum(axis=0)) / p
    return Fo, gt, gp


def optimize_set(Sset, rng, n_restarts=6, maxiter=400, p_uniform=True,
                 steps_log=None):
    m = 11
    r = len(Sset)
    best = None
    for rs in range(n_restarts):
        theta0 = rng.uniform(0, 2 * np.pi, size=(m, r))
        if p_uniform:
            p0 = np.ones(r) / r
            free_p = False
        else:
            logits0 = rng.normal(0, 0.3, size=r)
            p0 = np.exp(logits0 - logits0.max())
            p0 = p0 / p0.sum()
            free_p = True

        if not free_p:
            def fun(x):
                th = x.reshape(m, r)
                Fo, gt, _ = objective(th, p0, Sset)
                return Fo, gt.reshape(-1)
            x0 = theta0.reshape(-1)
        else:
            def fun(x):
                th = x[:m * r].reshape(m, r)
                logits = x[m * r:]
                p = np.exp(logits - logits.max())
                p = p / p.sum()
                Fo, gt, gp = objective(th, p, Sset)
                # dFo/dlogits_b = p_b*(gp_b - sum_a p_a gp_a)
                gl = p * (gp - np.dot(p, gp))
                return Fo, np.concatenate([gt.reshape(-1), gl])
            x0 = np.concatenate([theta0.reshape(-1),
                                 np.log(np.maximum(p0, 1e-12))])

        res = minimize(fun, x0, jac=True, method="L-BFGS-B",
                       options={"maxiter": maxiter, "ftol": 1e-15,
                                "gtol": 1e-12, "maxls": 50})
        xb = res.x
        if not free_p:
            thb = xb.reshape(m, r)
            pb = p0
        else:
            thb = xb[:m * r].reshape(m, r)
            lg = xb[m * r:]
            pb = np.exp(lg - lg.max()); pb /= pb.sum()
        Fb = objective(thb, pb, Sset, return_grad=False)
        rec = {"Fo": float(Fb), "theta": thb, "p": pb,
               "nfev": int(res.nfev), "nit": int(res.nit),
               "restart": rs, "success": bool(res.success),
               "message": str(res.message)[:120]}
        if best is None or rec["Fo"] < best["Fo"]:
            best = rec
    return best


def choose_sets(r, rng, n_random=40):
    """Structured + random character sets of size r."""
    cand = []
    # subsets of lines (the 6 non-confusable line directions and coordinate lines)
    lines = []
    for a in range(7):
        for b in range(7):
            if a == b == 0:
                continue
            pts = sorted({((t * a) % 7, (t * b) % 7) for t in range(7)})
            lines.append(pts)
    # unique lines
    uniq = []
    seen = set()
    for pts in lines:
        key = frozenset(pts)
        if key in seen:
            continue
        seen.add(key)
        uniq.append(pts)
    for pts in uniq:
        if len(pts) >= r:
            # take first r (deterministic)
            cand.append(("line", tuple(pts[:r])))
    # boxes / small structured sets
    for name, pts in [
        ("line_plus", [(t * 2 % 7, t % 7) for t in range(7)] + [(1, 0)]),
    ]:
        if len(pts) >= r:
            cand.append((name, tuple(pts[:r])))
    # random subsets; keep those with rank deficiency, and some full-rank controls
    for _ in range(n_random * 6):
        Sset = [CHARS[i] for i in rng.choice(49, size=r, replace=False)]
        rk = rank_eval(Sset)
        cand.append(("random_rank%d" % rk, tuple(sorted(set(Sset)))))
        if len(cand) >= 4 * n_random + len(uniq):
            break
    # dedupe
    out = []
    seen = set()
    for name, Sset in cand:
        key = tuple(sorted(set(Sset)))
        if len(key) != r or key in seen:
            continue
        seen.add(key)
        out.append((name, list(key)))
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--restarts", type=int, default=3)
    ap.add_argument("--maxiter", type=int, default=250)
    ap.add_argument("--ranks", default="6,7,8,9,10")
    ap.add_argument("--nrandom", type=int, default=12)
    ap.add_argument("--seed", type=int, default=20261221)
    ap.add_argument("--maxsets", type=int, default=3)
    args = ap.parse_args()

    t0 = time.time()
    rng = np.random.default_rng(args.seed)
    out = {
        "description": "W06 family A: fully translation-covariant frames in a common "
                       "diagonal character basis; frame-exact parametrisation; "
                       "Fo=0 desired.",
        "status": "numerical structured search; nonzero minima are not impossibility proofs",
        "runs": [],
        "rank_analysis": [],
    }
    for r in [int(x) for x in args.ranks.split(",")]:
        sets = choose_sets(r, rng, n_random=args.nrandom)
        # rank summary
        rk_count = {}
        for name, Sset in sets:
            rk = rank_eval(Sset)
            rk_count[str(rk)] = rk_count.get(str(rk), 0) + 1
        out["rank_analysis"].append({"r": r, "n_sets": len(sets),
                                     "rank_counts": rk_count})
        print(f"r={r}: {len(sets)} sets, rank counts {rk_count}", flush=True)
        # optimize on a deterministic subset: all rank-deficient sets up to 8, plus 3 full-rank controls
        deficient = [(n, s) for (n, s) in sets if rank_eval(s) < r]
        full = [(n, s) for (n, s) in sets if rank_eval(s) == r]
        todo = (deficient[:args.maxsets] + full[:1])[:args.maxsets + 1]
        for name, Sset in todo:
            rec = optimize_set(Sset, rng, n_restarts=args.restarts,
                               maxiter=args.maxiter, p_uniform=True)
            rec.update({"r": r, "chars": [list(s) for s in Sset],
                        "rank": rank_eval(Sset), "name": name})
            out["runs"].append(rec)
            print(f"  r={r} {name} rank={rec['rank']} best_Fo={rec['Fo']:.6g}",
                  flush=True)
    out["runtime_sec"] = round(time.time() - t0, 2)
    out["best_Fo"] = float(min(x["Fo"] for x in out["runs"])) if out["runs"] else None
    S.save_json("translation_covariant.json", _jsonable(out))
    print("best_Fo =", out["best_Fo"], "runtime", out["runtime_sec"])


def _jsonable(o):
    if isinstance(o, dict):
        return {k: _jsonable(v) for k, v in o.items()}
    if isinstance(o, list):
        return [_jsonable(v) for v in o]
    if isinstance(o, (np.floating, float)):
        return float(o)
    if isinstance(o, (np.integer,)):
        return int(o)
    if isinstance(o, np.ndarray):
        return _jsonable(o.tolist())
    return o


if __name__ == "__main__":
    main()
