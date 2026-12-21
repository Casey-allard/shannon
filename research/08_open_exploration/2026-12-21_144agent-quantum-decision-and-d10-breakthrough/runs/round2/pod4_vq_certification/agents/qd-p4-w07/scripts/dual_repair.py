#!/opt/homebrew/opt/python@3.15/bin/python3
"""Independent dual/Farkas search for the V_Q-strengthened degree-4 model (m=11).

Loads the canonical Round-2 Pod1 model if present (Aeq749, Aineq44, Apsd row-major
33048 rows, bpsd, bineq), otherwise reconstructs the equivalent 746-eq Round-1
tightened model.  Starts from the Round-1 SCS dual candidate (which is already
almost cone-feasible), maps it to the canonical equality basis, and runs
alternating projections (affine stationarity A^T y = e0  <->  cone y in K*)
to obtain a Farkas dual candidate certifying p=x[0] <= b^T y < 1.

Certificate logic: constraints are A x + s = b, s in K, with q=-e0
(min -p).  If y in K* and A^T y = e0 then for every feasible x,
p = x[0] = (A^T y)^T x = y^T (A x) = y^T (b - s) <= b^T y.
Thus p <= b^T y.  If b^T y < 1, no feasible point with p=1 exists (infeasibility
of the strengthened model at m=11).
"""
from __future__ import annotations
import json, sys, time
from pathlib import Path
import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import lsqr

ROOT = None
for _anc in Path(__file__).resolve().parents:
    if (_anc / "research" / "08_open_exploration").exists():
        ROOT = _anc
        break
assert ROOT is not None
R1 = ROOT / "research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough/runs/round1/pod1_quantum_upper/agents/qd-pod1/outputs"
R2 = ROOT / "research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough/runs/round2/pod1_quantum_upper_vq/model"
HERE = Path(__file__).resolve().parents[1]
OUT = HERE / "outputs"
OUT.mkdir(parents=True, exist_ok=True)
NVAR = 4957


def load_model():
    if (R2 / "VQ_full_Aeq749.npz").exists() and (R2 / "VQ_full_Apsd_rowmajor.npz").exists():
        Aeq = sp.load_npz(R2 / "VQ_full_Aeq749.npz").tocsr()
        Aineq = sp.load_npz(R2 / "VQ_full_Aineq44.npz").tocsr()
        Apsd = sp.load_npz(R2 / "VQ_full_Apsd_rowmajor.npz").tocsr()
        bpsd = np.load(R2 / "VQ_full_bpsd.npy")
        bineq = np.load(R2 / "VQ_full_bineq.npy")
        dims = np.load(R2 / "VQ_psd_dims.npy").tolist()
        labels = json.loads((R2 / "VQ_psd_labels.json").read_text())["labels"]
        return {"kind": "canonical749", "Aeq": Aeq, "Aineq": Aineq, "Apsd": Apsd,
                "bpsd": bpsd, "bineq": bineq, "dims": [int(x) for x in dims], "labels": labels}
    # fallback reconstruct 746-eq Round-1 model
    EXP = ROOT / "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round2/pod4_upper_round2/agents/lq-p4u-w06/outputs/sdp_export/m11"
    Araw = sp.load_npz(EXP / "A.npz").tocsr()
    braw = np.load(EXP / "b.npy")
    meta = json.loads((EXP / "block_metadata.json").read_text())
    psd_end = 19496
    neq, nineq = 53, 44
    Aaug = sp.load_npz(R1 / "A_aug_rows.npz").tocsr()
    Aineq = Araw[psd_end + neq:psd_end + neq + nineq].tocsr()
    bpsd_old = braw[:psd_end]
    V = np.load(R1 / "vq_blocks.npz")
    vmeta = json.loads((R1 / "vq_blocks_meta.json").read_text())["blocks"]
    Vrows = sp.vstack([sp.csr_matrix(V[f"R{k}"].astype(np.float64)) for k in range(10)]).tocsr()
    Apsd = sp.vstack([Araw[:psd_end], Vrows]).tocsr()
    bpsd = np.concatenate([bpsd_old, np.zeros(13552)])
    dims = [p["nreal"] for p in meta["psd_meta"]] + [m["nreal"] for m in vmeta]
    labels = [p["label"] for p in meta["psd_meta"]] + ["VQ:" + m["name"] for m in vmeta]
    return {"kind": "round1_746", "Aeq": Aaug, "Aineq": Aineq, "Apsd": Apsd,
            "bpsd": bpsd, "bineq": np.zeros(nineq), "dims": dims, "labels": labels}


def svec_to_mat(v, d):
    M = np.zeros((d, d))
    rr = 0
    for i in range(d):
        for j in range(i, d):
            val = v[rr] / np.sqrt(2.0) if i != j else v[rr]
            M[i, j] = val
            M[j, i] = val
            rr += 1
    return M


def mat_to_svec(M):
    d = M.shape[0]
    out = np.zeros(d * (d + 1) // 2)
    rr = 0
    for i in range(d):
        for j in range(i, d):
            out[rr] = M[i, j] * np.sqrt(2.0) if i != j else M[i, i]
            rr += 1
    return out


def analyse(y, A, b, dims, naug, nineq, tol_print=True):
    npsd_rows = A.shape[0] - naug - nineq
    r = A.T @ y - np.eye(1, NVAR, 0).ravel()
    yi = y[naug:naug + nineq]
    pos = naug + nineq
    blk = []
    for d in dims:
        cnt = d * (d + 1) // 2
        M = svec_to_mat(y[pos:pos + cnt], d)
        blk.append(float(np.linalg.eigvalsh(M)[0]))
        pos += cnt
    rec = {"stationarity_linf": float(np.max(np.abs(r))), "stationarity_l2": float(np.linalg.norm(r)),
           "p_coord_residual": float(r[0]), "y_ineq_min": float(yi.min()) if yi.size else None,
           "y_ineq_neg_count": int((yi < 0).sum()) if yi.size else 0,
           "psd_min_eig": float(min(blk)), "psd_neg_count": int(sum(e < 0 for e in blk)),
           "bTy": float(b @ y), "bTy_minus_1": float(b @ y - 1.0)}
    return rec, r, blk


def project_cone(y, dims, naug, nineq):
    y = y.copy()
    yi = y[naug:naug + nineq]
    y[naug:naug + nineq] = np.maximum(yi, 0.0)
    pos = naug + nineq
    for d in dims:
        cnt = d * (d + 1) // 2
        M = svec_to_mat(y[pos:pos + cnt], d)
        w, U = np.linalg.eigh(0.5 * (M + M.T))
        w = np.maximum(w, 0.0)
        M2 = (U * w) @ U.T
        y[pos:pos + cnt] = mat_to_svec(0.5 * (M2 + M2.T))
        pos += cnt
    return y


def main():
    maxit = int(sys.argv[1]) if len(sys.argv) > 1 else 80
    t0 = time.time()
    model = load_model()
    Aeq, Aineq, Apsd = model["Aeq"], model["Aineq"], model["Apsd"]
    naug, nineq = Aeq.shape[0], Aineq.shape[0]
    dims = model["dims"]
    A = sp.vstack([Aeq, Aineq, Apsd]).tocsr()
    b = np.concatenate([np.zeros(naug), model["bineq"], model["bpsd"]])
    e0 = np.zeros(NVAR); e0[0] = 1.0
    print("model", model["kind"], "A", A.shape, "nnz", A.nnz, "b_nz", np.flatnonzero(np.abs(b) > 1e-15).tolist(), flush=True)

    # Initialize from Round-1 SCS VQ dual (stored in qd-pod1 outputs), or resume
    resume = len(sys.argv) > 2 and sys.argv[2] == "resume" and (OUT / "dual_candidate_y.npz").exists()
    if resume:
        y = np.load(OUT / "dual_candidate_y.npz")["y"].copy()
        print("resumed from saved candidate, len", len(y), flush=True)
    else:
      old = np.load(R1 / "scs_vq_x.npz")["y"]
      # old ordering: [Aaug746, Aineq44, Apsd_old19496, VQ13552]; reuse cone segment after 746
      y_cone = old[746:].copy()
      if model["kind"] == "canonical749":
        y_old_aug = old[:746]
        Aaug = sp.load_npz(R1 / "A_aug_rows.npz").tocsr()
        rhs = Aaug.T @ y_old_aug
        sol = lsqr(Aeq.T, rhs, atol=1e-14, btol=1e-14, iter_lim=400)
        y_eq = sol[0]
        print("map Aaug746 dual -> Aeq749 dual: lsqr iters", sol[2], "rel residual", sol[3], flush=True)
        y = np.concatenate([y_eq, y_cone])
      else:
        y = np.concatenate([old[:746], y_cone])
    y = project_cone(y, dims, naug, nineq)
    rec0, r, _ = analyse(y, A, b, dims, naug, nineq)
    print("ITER 0", rec0, "elapsed", round(time.time() - t0, 3), flush=True)
    history = [{"iter": 0, **rec0}]
    best = (rec0["stationarity_l2"], y.copy(), rec0)
    for it in range(1, maxit + 1):
        # affine projection: min-norm correction Delta with A^T Delta = e0 - A^T y
        sol = lsqr(A.T, e0 - A.T @ y, atol=1e-13, btol=1e-13, iter_lim=120)
        dy = sol[0]
        y = y + dy
        # cone projection
        y = project_cone(y, dims, naug, nineq)
        rec, r, blk = analyse(y, A, b, dims, naug, nineq)
        history.append({"iter": it, **rec})
        if rec["stationarity_l2"] < best[0]:
            best = (rec["stationarity_l2"], y.copy(), rec)
        if it <= 5 or it % 5 == 0 or it == maxit:
            print(f"ITER {it}", rec, "lsqr_iters", sol[2], "lsqr_istop", sol[1], "elapsed", round(time.time() - t0, 2), flush=True)
        if rec["stationarity_linf"] < 1e-11 and rec["y_ineq_min"] >= -1e-15 and rec["psd_min_eig"] >= -1e-12:
            print("CONVERGED at iter", it, flush=True)
            break
    # Save best candidate and summary
    y_best = best[1]
    rec_best = best[2]
    np.savez_compressed(OUT / "dual_candidate_y.npz", y=y_best, eq=y_best[:naug],
                        ineq=y_best[naug:naug + nineq], psd=y_best[naug + nineq:])
    summary = {"model_kind": model["kind"], "A_shape": list(A.shape), "A_nnz": int(A.nnz),
               "naug": naug, "nineq": nineq, "n_psd_blocks": len(dims),
               "psd_dims": dims, "labels": model["labels"],
               "bTy": rec_best["bTy"], "bTy_minus_1": rec_best["bTy_minus_1"],
               "stationarity_linf": rec_best["stationarity_linf"],
               "stationarity_l2": rec_best["stationarity_l2"],
               "y_ineq_min": rec_best["y_ineq_min"],
               "y_ineq_neg_count": rec_best["y_ineq_neg_count"],
               "psd_min_eig": rec_best["psd_min_eig"],
               "psd_neg_count": rec_best["psd_neg_count"],
               "iterations": len(history), "elapsed_s": time.time() - t0,
               "history": history,
               "verdict": "numerical_dual_candidate" if rec_best["bTy"] < 1 else "no_certificate"}
    (OUT / "dual_repair_summary.json").write_text(json.dumps(summary, indent=1))
    print("SUMMARY", {k: summary[k] for k in ["model_kind", "bTy", "stationarity_linf", "y_ineq_min", "psd_min_eig", "psd_neg_count", "iterations", "elapsed_s", "verdict"]}, flush=True)


if __name__ == "__main__":
    main()
