#!/usr/bin/env python3
"""Round-2 w12 (3): SCS diagnostic on the CORRECTED-sign VQ-strengthened m=11 model.

Uses the lead's reduced 4208-variable model (corrected hashes: red4208 rowmajor
3d1a3a2d..., manifest ab7f1a54...). VQ rows are -R so slack b-Az = +svec(K_V)>=0.
Runs (a) max_p, (b) feasibility at p=1/49 (adds equality T[0,:] z = 1/49).
Diagnostic only, NOT a certificate. Writes outputs/scs_vq_m11.json incrementally.
"""
from __future__ import annotations

import argparse
import json
import os
import time
from pathlib import Path

for _ev in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
            "NUMEXPR_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ.setdefault(_ev, "1")

import numpy as np
import scipy.sparse as sp
import scs

HERE = Path(__file__).resolve().parent
AGENT = HERE.parent
OUT = AGENT / "outputs"
OUT.mkdir(parents=True, exist_ok=True)
ROOT = Path("/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon")
MODEL = ROOT / "research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough/runs/round2/pod1_quantum_upper_vq/model"


def svec_to_mat_rowmajor(v, d):
    M = np.zeros((d, d))
    r = 0
    for i in range(d):
        for j in range(i, d):
            val = v[r] / np.sqrt(2.0) if i != j else v[r]
            M[i, j] = val
            M[j, i] = val
            r += 1
    return M


def load_model():
    Apsd = sp.load_npz(MODEL / "VQ_red4208_Apsd_rowmajor.npz").tocsr()
    Aineq = sp.load_npz(MODEL / "VQ_red4208_Aineq44.npz").tocsr()
    bpsd = np.load(MODEL / "VQ_red4208_bpsd.npy")
    bineq = np.load(MODEL / "VQ_red4208_bineq.npy")
    qred = np.load(MODEL / "VQ_red4208_q.npy")
    T = sp.load_npz(MODEL / "VQ_T_4208_float.npz").tocsr()
    dims = np.load(MODEL / "VQ_psd_dims.npy").tolist()
    labels = json.loads((MODEL / "VQ_psd_labels.json").read_text())["labels"]
    Aeq793 = sp.load_npz(MODEL / "VQ_full_Aeq793_all.npz").tocsr()
    return Apsd, Aineq, bpsd, bineq, qred, T, dims, labels, Aeq793


def eval_blocks_from_slack(slack, dims, labels):
    out = {}
    off = 0
    mine = 1e9
    for d, lab in zip(dims, labels):
        cnt = d * (d + 1) // 2
        v = slack[off:off + cnt]
        M = svec_to_mat_rowmajor(v, d)
        ev = float(np.linalg.eigvalsh(0.5 * (M + M.T))[0])
        out[lab] = ev
        mine = min(mine, ev)
        off += cnt
    assert off == len(slack)
    return mine, out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--tasks", default="max_p,fixedp")
    ap.add_argument("--time-limit", type=float, default=200.0)
    ap.add_argument("--max-iters", type=int, default=30000)
    ap.add_argument("--eps", type=float, default=1e-5)
    ap.add_argument("--tag", default="scs_vq_m11")
    ap.add_argument("--pval", type=float, default=1.0 / 49.0)
    args = ap.parse_args()

    t0 = time.time()
    Apsd, Aineq, bpsd, bineq, qred, T, dims, labels, Aeq793 = load_model()
    p_row = np.asarray(T[0, :].todense()).ravel()
    print(f"loaded model in {time.time()-t0:.1f}s: Apsd {Apsd.shape} nnz {Apsd.nnz}, Aineq {Aineq.shape}, dims {len(dims)}", flush=True)
    print(f"p_row nnz {np.count_nonzero(p_row)}, p_row@? qred[0]={qred[0]} T[0] norm {np.linalg.norm(p_row)}", flush=True)

    result = {
        "agent": "qd-p1-w12", "model": "corrected-sign VQ-strengthened m=11 reduced 4208 model",
        "diagnostic_only": True, "solver": "SCS " + scs.__version__,
        "model_dir": str(MODEL.relative_to(ROOT)),
        "settings": {"eps_abs": args.eps, "eps_rel": args.eps, "max_iters": args.max_iters,
                     "time_limit_secs": args.time_limit},
        "runs": {},
    }
    out_path = OUT / f"{args.tag}.json"

    for task in [t.strip() for t in args.tasks.split(",") if t.strip()]:
        t1 = time.time()
        if task == "max_p":
            A = sp.vstack([Aineq, Apsd], format="csc")
            b = np.concatenate([bineq, bpsd])
            c = qred.astype(float).copy()
            cone = {"z": 0, "l": Aineq.shape[0], "s": list(dims)}
            eq_extra = None
        elif task == "fixedp":
            row = sp.csr_matrix(p_row.reshape(1, -1))
            A = sp.vstack([row, Aineq, Apsd], format="csc")
            b = np.concatenate([np.array([args.pval]), bineq, bpsd])
            c = np.zeros(Apsd.shape[1])
            cone = {"z": 1, "l": Aineq.shape[0], "s": list(dims)}
            eq_extra = row
        else:
            raise ValueError(task)
        print(f"[{task}] SCS start A {A.shape} nnz {A.nnz}", flush=True)
        sol = scs.solve({"A": A, "b": b, "c": c}, cone, verbose=False,
                        max_iters=args.max_iters, eps_abs=args.eps, eps_rel=args.eps,
                        time_limit_secs=args.time_limit)
        elapsed = time.time() - t1
        info = sol.get("info", {})
        rec = {
            "task": task, "status": str(info.get("status")), "iter": int(info.get("iter", -1)),
            "elapsed_s": elapsed,
            "pobj": info.get("pobj"), "dobj": info.get("dobj"),
            "res_pri": info.get("res_pri"), "res_dual": info.get("res_dual"),
            "gap": info.get("gap"),
        }
        z = sol.get("x")
        if z is not None:
            z = np.asarray(z, dtype=float)
            x = np.asarray(T @ z, dtype=float).ravel()
            rec["p"] = float(x[0])
            rec["z_norm"] = float(np.linalg.norm(z))
            rec["ineq_violation"] = float(np.max(np.maximum(Aineq @ z - bineq, 0.0)))
            rec["aug793_residual"] = float(np.max(np.abs(Aeq793 @ x))) if Aeq793.nnz else 0.0
            slack = bpsd - Apsd @ z
            mine, by = eval_blocks_from_slack(slack, dims, labels)
            rec["min_psd_eig"] = mine
            rec["block_min_eigs"] = by
            rec["vq_min_eig"] = min(v for k, v in by.items() if k.startswith("VQ:"))
            rec["old22_min_eig"] = min(v for k, v in by.items() if not k.startswith("VQ:"))
            # save x candidate for possible later audit
            np.savez_compressed(OUT / f"{args.tag}_{task}_x.npz", x=x, z=z,
                                y=(sol.get("y") if sol.get("y") is not None else np.array([])))
        result["runs"][task] = rec
        out_path.write_text(json.dumps(result, indent=2), encoding="utf-8")
        print(f"[{task}] status={rec['status']} it={rec['iter']} p={rec.get('p')} "
              f"pobj={rec['pobj']} dobj={rec['dobj']} min_eig={rec.get('min_psd_eig')} "
              f"vq_min={rec.get('vq_min_eig')} res_pri={rec['res_pri']} t={elapsed:.1f}s", flush=True)


if __name__ == "__main__":
    main()
