#!/usr/bin/env python3
"""independent_residuals.py -- second, standalone residual audit for
entanglement-assisted zero-error POVM candidates on C7⊠².

Imports NOTHING from common/c7sq.py, any producer's code, or even the
round2 verify_povm_witness.py: graph, constraints and residuals are
re-implemented from scratch (direct coordinate-based confusability and
explicit per-pair products; trace-inner-product and Frobenius checks).

Supported .npz layouts:
  * rho, betas (m,49,r,r)                      beta ensemble
  * rho, A (m,49,r,r)                          A-form effects (sum I)
  * rho, Y (m,49,r,s)                          factor arrays;
        auto-detected: A=YY^H summing to I (W07 convention, then
        beta=rho^{1/2} A rho^{1/2}) or beta=YY^H summing to rho
  * rho, W (m,49,r) or frames                  rank-one frames w_i^u
  * rho, effects                               auto beta vs A
  * Q, lam, W (W01 frames)                     W used as frames

Outputs a compact JSON-able dict with hermiticity, min eigenvalues, trace,
sum residuals, cross-message zero-product residuals at all 441 ordered
confusable pairs (plus trace-product max), frame/Gram residuals, and the
representation/keys/shape receipts.
"""
from __future__ import annotations

import hashlib
import json
import math
import os
import sys
import time

import numpy as np

N = 7
NV = 49
VERT = [(x, y) for x in range(N) for y in range(N)]


def confusable(a, b):
    dx = abs(a[0] - b[0])
    dy = abs(a[1] - b[1])
    return min(dx, N - dx) <= 1 and min(dy, N - dy) <= 1


NEI = [[v for v in range(NV) if confusable(VERT[u], VERT[v])] for u in range(NV)]
NCONF = sum(len(n) for n in NEI)
assert NCONF == 441 and all(len(n) == 9 for n in NEI)


def _sha_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def _herm(X):
    D = X - X.conj().T
    return float(np.max(np.abs(D))) if D.size else 0.0


def _min_eig(X):
    if X.size == 0:
        return 0.0
    H = 0.5 * (X + X.conj().T)
    return float(np.min(np.linalg.eigvalsh(H)))


def _herm_sqrt(X):
    H = 0.5 * (X + X.conj().T)
    w, V = np.linalg.eigh(H)
    wm = float(np.max(np.abs(w))) if w.size else 0.0
    pos = w > max(1e-12 * wm, 1e-300)
    vals = np.sqrt(np.where(pos, w, 0.0))
    return (V * vals) @ V.conj().T, int(np.sum(pos))


def _cross_beta(beta):
    """beta: (m,49,r,r).  Direct per-pair loop over all ordered confusable
    (u,v) for i<j; product norm, max entry and trace.  Also PSD-equivalence
    trace inner product Tr(beta_i^u beta_j^v)."""
    m = beta.shape[0]
    fro = 0.0
    amax = 0.0
    tmax = 0.0
    worst = None
    nei = np.array(NEI, dtype=int)  # (49, 9)
    for i in range(m):
        for j in range(i + 1, m):
            Bj = beta[j]
            for u in range(NV):
                P = beta[i, u] @ Bj[nei[u]]  # (9, r, r)
                fr = np.sqrt(np.sum(np.abs(P) ** 2, axis=(1, 2)))
                k = int(np.argmax(fr))
                if float(fr[k]) > fro:
                    fro = float(fr[k])
                    worst = [i, j, u, int(nei[u][k])]
                a = float(np.max(np.abs(P)))
                if a > amax:
                    amax = a
                tr = np.abs(np.trace(P, axis1=1, axis2=2))
                kt = int(np.argmax(tr))
                if float(tr[kt]) > tmax:
                    tmax = float(tr[kt])
    return {"fro_max": fro, "abs_max": amax, "trace_abs_max": tmax,
            "worst": worst, "n_products": (m * (m - 1) // 2) * NCONF}


def _cross_A(A, rho):
    """A-form condition A_i^u rho A_j^v = 0 (direct loop)."""
    m = A.shape[0]
    fro = 0.0
    amax = 0.0
    worst = None
    nei = np.array(NEI, dtype=int)
    Ar = np.einsum("iuab,bc->iuac", A, rho)
    for i in range(m):
        for j in range(i + 1, m):
            Aj = A[j]
            for u in range(NV):
                P = Ar[i, u] @ Aj[nei[u]]
                fr = np.sqrt(np.sum(np.abs(P) ** 2, axis=(1, 2)))
                k = int(np.argmax(fr))
                if float(fr[k]) > fro:
                    fro = float(fr[k])
                    worst = [i, j, u, int(nei[u][k])]
                a = float(np.max(np.abs(P)))
                if a > amax:
                    amax = a
    return {"A_rho_A_fro_max": fro, "A_rho_A_abs_max": amax,
            "worst": worst, "n_products": (m * (m - 1) // 2) * NCONF}


def audit_npz(path):
    t0 = time.time()
    with np.load(path, allow_pickle=False) as z:
        keys = list(z.files)
        data = {k: np.asarray(z[k]) for k in keys}
    info = {
        "path": os.path.abspath(path),
        "file": os.path.basename(path),
        "dir": os.path.basename(os.path.dirname(os.path.abspath(path))),
        "sha256": _sha_file(path),
        "keys": {k: [list(data[k].shape), str(data[k].dtype)] for k in keys},
        "size_bytes": os.path.getsize(path),
    }
    rho = data.get("rho")
    rep = None
    beta = None
    A = None
    W = None
    extra = {}
    if rho is None:
        return {"info": info, "error": "no rho key", "verdict": "ERROR"}
    rho = np.asarray(rho, dtype=np.complex128)
    if rho.ndim != 2 or rho.shape[0] != rho.shape[1]:
        return {"info": info, "error": "rho not square", "verdict": "ERROR"}
    r = rho.shape[0]
    m = None
    if "betas" in data:
        beta = np.asarray(data["betas"], dtype=np.complex128)
        rep = "betas"
    elif "Y" in data:
        Y = np.asarray(data["Y"], dtype=np.complex128)
        if Y.ndim != 4 or Y.shape[1] != NV:
            return {"info": info, "error": "bad Y shape", "verdict": "ERROR"}
        m, _, rr, s = Y.shape
        M = np.einsum("iuak,iubk->iuab", Y, Y.conj())
        sums = M.sum(axis=1)
        I_r = np.eye(rr, dtype=np.complex128)
        errI = max(float(np.max(np.abs(sums[i] - I_r))) for i in range(m))
        errR = max(float(np.max(np.abs(sums[i] - rho))) for i in range(m))
        extra.update({"Y_shape": list(Y.shape), "Y_factor_rank": int(s),
                      "Y_sum_err_I": errI, "Y_sum_err_rho": errR})
        if errI <= errR:
            A = M
            rep = "Y_A_factor"
        else:
            beta = M
            rep = "Y_beta_factor"
    elif "A" in data:
        A = np.asarray(data["A"], dtype=np.complex128)
        rep = "A"
    elif "effects" in data:
        E = np.asarray(data["effects"], dtype=np.complex128)
        sums = E.sum(axis=1)
        I_r = np.eye(r, dtype=np.complex128)
        errI = max(float(np.max(np.abs(sums[i] - I_r))) for i in range(E.shape[0]))
        errR = max(float(np.max(np.abs(sums[i] - rho))) for i in range(E.shape[0]))
        if errI <= errR:
            A = E
            rep = "effects_A_form"
        else:
            beta = E
            rep = "effects_beta_form"
    elif "W" in data or "frames" in data:
        W = np.asarray(data.get("W", data.get("frames")), dtype=np.complex128)
        rep = "frames"
    else:
        return {"info": info, "error": "no recognised ensemble key", "verdict": "ERROR"}

    out = {"info": info, "representation": rep}
    if rep == "frames":
        if W.ndim != 3 or W.shape[1] != NV:
            return {"info": info, "error": "bad W shape", "verdict": "ERROR"}
        m, _, r = W.shape
        beta = np.einsum("iua,iub->iuab", W, W.conj())
        rho_i = beta.sum(axis=1)
        frame_res = float(max(np.max(np.abs(rho_i[i] - rho)) for i in range(m)))
        out["frame_sum_residual_max_abs"] = frame_res
        # masked Gram inner products (w_i^u)^* w_j^v over confusable pairs
        gm = 0.0
        for i in range(m):
            for j in range(i + 1, m):
                G = np.einsum("ua,va->uv", W[i].conj(), W[j])
                for u in range(NV):
                    gm = max(gm, float(np.max(np.abs(G[u, NEI[u]]))))
        out["gram_masked_inner_max_abs"] = gm
    if beta is not None:
        m = beta.shape[0]
        if beta.shape[1:] != (NV, r, r):
            return {"info": info, "error": "beta shape mismatch", "verdict": "ERROR"}
        out["m"] = int(m)
        out["r"] = int(r)
        out["hermiticity_rho"] = _herm(rho)
        out["hermiticity_matrices"] = float(max(_herm(beta[i, u])
                                                 for i in range(m) for u in range(NV)))
        out["min_eig_rho"] = _min_eig(rho)
        out["min_eig_matrices"] = float(min(_min_eig(beta[i, u])
                                             for i in range(m) for u in range(NV)))
        tr = complex(np.trace(rho))
        out["trace_rho_abs_err"] = abs(tr - 1.0)
        out["trace_rho"] = [tr.real, tr.imag]
        sumres = 0.0
        for i in range(m):
            s = beta[i].sum(axis=0)
            sumres = max(sumres, float(np.max(np.abs(s - rho))))
        out["sum_residual_max_abs"] = sumres
        cr = _cross_beta(beta)
        out["cross_beta"] = cr
        out["orthogonality_residual_fro_max"] = cr["fro_max"]
        out["residual_metric"] = max(float(cr["fro_max"]), float(sumres))
        # rank-one Gram residual for frame input
        if rep == "frames":
            out["gram_residual_max_abs"] = out.get("frame_sum_residual_max_abs", 0.0)
        else:
            out["gram_residual_max_abs"] = 0.0
    elif A is not None:
        m = A.shape[0]
        if A.shape[1:] != (NV, r, r):
            return {"info": info, "error": "A shape mismatch", "verdict": "ERROR"}
        out["m"] = int(m)
        out["r"] = int(r)
        out["hermiticity_rho"] = _herm(rho)
        out["hermiticity_matrices"] = float(max(_herm(A[i, u])
                                                 for i in range(m) for u in range(NV)))
        out["min_eig_rho"] = _min_eig(rho)
        out["min_eig_matrices"] = float(min(_min_eig(A[i, u])
                                             for i in range(m) for u in range(NV)))
        tr = complex(np.trace(rho))
        out["trace_rho_abs_err"] = abs(tr - 1.0)
        out["trace_rho"] = [tr.real, tr.imag]
        I_r = np.eye(r, dtype=np.complex128)
        sumI = 0.0
        for i in range(m):
            sumI = max(sumI, float(np.max(np.abs(A[i].sum(axis=0) - I_r))))
        out["sum_A_minus_I_max_abs"] = sumI
        ca = _cross_A(A, rho)
        out["cross_A"] = ca
        R, rank_rho = _herm_sqrt(rho)
        beta_d = np.einsum("ab,iubc,cd->iuad", R, A, R)
        sumb = 0.0
        for i in range(m):
            sumb = max(sumb, float(np.max(np.abs(beta_d[i].sum(axis=0) - rho))))
        out["derived_beta_sum_residual_max_abs"] = sumb
        cr = _cross_beta(beta_d)
        out["cross_beta_derived"] = cr
        out["orthogonality_residual_fro_max"] = max(ca["A_rho_A_fro_max"],
                                                     cr["fro_max"])
        out["residual_metric"] = max(float(cr["fro_max"]), float(ca["A_rho_A_fro_max"]),
                                     float(sumI), float(sumb))
    # classification
    checks = {
        "hermitian_1e9": max(out["hermiticity_rho"], out["hermiticity_matrices"]) <= 1e-9,
        "psd_1e9": out["min_eig_rho"] >= -1e-9 and out["min_eig_matrices"] >= -1e-9,
        "trace_1e9": out["trace_rho_abs_err"] <= 1e-9,
    }
    if beta is not None:
        checks["completeness_1e9"] = out["sum_residual_max_abs"] <= 1e-9
        checks["orthogonality_1e12"] = out["cross_beta"]["fro_max"] < 1e-12
        checks["gram_1e12"] = out.get("gram_residual_max_abs", 0.0) <= 1e-12
    else:
        checks["completeness_1e9"] = out.get("sum_A_minus_I_max_abs", 0.0) <= 1e-9
        checks["orthogonality_1e12"] = out["orthogonality_residual_fro_max"] < 1e-12
        checks["gram_1e12"] = True
    out["shared_schema_ready"] = bool(all(checks.values()))
    out["checks"] = checks
    out["strict_all_residuals_lt_1e-12"] = bool(
        max(out["hermiticity_rho"], out["hermiticity_matrices"],
            out["trace_rho_abs_err"], out.get("sum_residual_max_abs", 0.0),
            out.get("sum_A_minus_I_max_abs", 0.0),
            out["orthogonality_residual_fro_max"]) < 1e-12
        and out["min_eig_rho"] >= -1e-12 and out["min_eig_matrices"] >= -1e-12)
    out["verdict"] = "READY" if out["shared_schema_ready"] else "NOT_READY"
    out["runtime_sec"] = round(time.time() - t0, 4)
    if extra:
        out.update(extra)
    return out


def main(argv=None):
    import argparse
    ap = argparse.ArgumentParser()
    ap.add_argument("paths", nargs="+")
    ap.add_argument("--json", default=None)
    args = ap.parse_args(argv)
    rows = []
    for p in args.paths:
        if os.path.isdir(p):
            for root, _dirs, files in os.walk(p):
                for f in sorted(files):
                    if f.endswith(".npz"):
                        rows.append(audit_npz(os.path.join(root, f)))
        else:
            rows.append(audit_npz(p))
    if args.json:
        with open(args.json, "w", encoding="utf-8") as fh:
            json.dump(rows, fh, indent=2)
    for row in rows:
        if "error" in row:
            print(row["info"]["file"], "ERROR", row["error"])
        else:
            print(row["info"]["file"], row.get("representation"), row.get("m"),
                  row.get("r"), "metric=%.6g" % row.get("residual_metric", -1),
                  row.get("verdict"))
    return 0


if __name__ == "__main__":
    sys.exit(main())
