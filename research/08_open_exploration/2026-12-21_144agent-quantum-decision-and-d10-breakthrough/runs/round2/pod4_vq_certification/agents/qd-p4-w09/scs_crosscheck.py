#!/usr/bin/env python3
"""scs_crosscheck.py -- independent bounded SCS cross-check of the V_Q model.

Runs SCS 3.4 (row-major sqrt2 svec, as required by SCS) on the sign-corrected
(valid) exported model and on the superseded pre-fix orientation (+R rows) with
identical budgets, to test whether the qualitative 'p drops toward 0' behaviour
survives the sign correction.

Diagnostic only (bounded iterations / time limit; float64; not a certificate).
Writes: outputs/scs_crosscheck.json, outputs/scs_crosscheck_valid_x.npz,
        outputs/SCS_CROSSCHECK.txt
"""
from __future__ import annotations

import json
import time
from pathlib import Path

import numpy as np
import scipy.sparse as sp
import scs

import verify_vq_ledger as V

HERE = Path(__file__).resolve().parent
OUT = HERE / "outputs"


def build():
    M = V.load_model()
    Aeq = M["Aeq749"]
    Aineq = M["Aineq"]
    Apsd = M["Apsd"]
    b = np.concatenate([np.zeros(V.N_EQ), M["bineq"], M["bpsd"]])
    q = M["q"]
    A_valid = sp.vstack([Aeq, Aineq, Apsd], format="csr")
    # superseded pre-fix orientation: VQ rows were +R = -(current -R rows)
    A_bad = A_valid.copy().tolil()
    # safer: flip signs of VQ rows by sparse diagonal selector
    sel = np.concatenate([np.ones(V.N_EQ + V.N_INEQ + V.N_OLD_ROWS), -np.ones(V.N_VQ_ROWS)])
    A_bad = sp.diags(sel, format="csr") @ A_valid
    return M, A_valid, A_bad, b, q


def eval_run(M, x, orientation):
    res = {"orientation": orientation, "p": float(x[0]),
           "objective_cTx": float(M["q"] @ x)}
    r_eq = M["Aeq749"] @ x
    res["eq_maxabs"] = float(np.max(np.abs(r_eq)))
    r_eq793 = M["Aeq793"] @ x
    res["eq793_maxabs"] = float(np.max(np.abs(r_eq793)))
    sl = M["bineq"] - M["Aineq"] @ x
    res["ineq_min_slack"] = float(np.min(sl))
    res["ineq_max_violation"] = float(max(0.0, -float(np.min(sl))))
    dims = M["dims"]
    # old blocks
    old = []
    off = 0
    for k in range(22):
        d = dims[k]
        cnt = d * (d + 1) // 2
        s = M["bpsd"][off:off + cnt] - M["old_rows"][off:off + cnt, :] @ x
        ev = np.linalg.eigvalsh(V.svec_to_mat(s, d))
        old.append(float(ev[0]))
        off += cnt
    res["old_blocks_min_eig"] = float(min(old))
    res["old_blocks_argmin"] = M["labels"][int(np.argmin(old))]
    # valid VQ blocks K_V(x) = R_stack x
    vq = []
    off = 0
    for k in range(10):
        d = dims[22 + k]
        cnt = d * (d + 1) // 2
        Kv = M["R_stack"][off:off + cnt, :] @ x
        ev = np.linalg.eigvalsh(V.svec_to_mat(Kv, d))
        vq.append(float(ev[0]))
        off += cnt
    res["valid_VQ_min_eig"] = float(min(vq))
    res["valid_VQ_argmin"] = M["labels"][22 + int(np.argmin(vq))]
    # as-exported slack global (current export is -R; for bad orientation this is flipped)
    asexp = []
    off = 0
    for k, d in enumerate(dims):
        cnt = d * (d + 1) // 2
        s = M["bpsd"][off:off + cnt] - M["Apsd"][off:off + cnt, :] @ x
        ev = np.linalg.eigvalsh(V.svec_to_mat(s, d))
        asexp.append(float(ev[0]))
        off += cnt
    res["as_exported_PSD_min_eig"] = float(min(asexp))
    res["as_exported_PSD_argmin"] = M["labels"][int(np.argmin(asexp))]
    res["primal_feasible_valid_model_at_1e-5"] = bool(
        res["eq_maxabs"] <= 1e-5 and res["ineq_max_violation"] <= 1e-5
        and res["old_blocks_min_eig"] >= -1e-5 and res["valid_VQ_min_eig"] >= -1e-5)
    return res


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    M, A_valid, A_bad, b, q = build()
    dims = M["dims"]
    cones = {"z": V.N_EQ, "l": V.N_INEQ, "s": dims}
    print("build %.1fs; A_valid %s nnz %d" % (time.time() - t0, A_valid.shape, A_valid.nnz), flush=True)
    max_iters = 800
    time_limit = 75.0
    runs = {}
    for tag, A, orient in (("valid_sign_corrected", A_valid, "valid (-R VQ rows)"),
                           ("superseded_prefix_plusR", A_bad, "superseded (+R VQ rows)")):
        t_s = time.time()
        sol = scs.solve({"A": A, "b": b, "c": q}, cones, verbose=False,
                        max_iters=max_iters, eps_abs=1e-5, eps_rel=1e-5,
                        time_limit_secs=time_limit)
        el = time.time() - t_s
        info = sol["info"]
        out = {"tag": tag, "orientation": orient, "elapsed_s": float(el),
               "status": info.get("status"), "iters": int(info.get("iter", -1)),
               "pobj": float(info.get("pobj", np.nan)), "dobj": float(info.get("dobj", np.nan)),
               "res_pri": float(info.get("res_pri", np.nan)),
               "res_dual": float(info.get("res_dual", np.nan)),
               "gap": float(info.get("gap", np.nan)),
               "max_iters": max_iters, "time_limit_secs": time_limit}
        if sol.get("x") is not None:
            x = np.asarray(sol["x"], dtype=float)
            out["primal"] = eval_run(M, x, orient)
            if tag == "valid_sign_corrected":
                np.savez_compressed(OUT / "scs_crosscheck_valid_x.npz", x=x,
                                    y=(sol.get("y") if sol.get("y") is not None else np.array([])))
        print(tag, json.dumps(out)[:600], flush=True)
        runs[tag] = out
    res = {"solver": "SCS", "scs_version": scs.__version__,
           "diagnostic_only": True,
           "note": "bounded SCS runs; float64; not certificates. valid run uses the current "
                   "sign-corrected export (VQ rows -R); superseded run flips VQ rows back to +R.",
           "budget": {"max_iters": max_iters, "time_limit_secs": time_limit,
                      "eps_abs": 1e-5, "eps_rel": 1e-5},
           "runs": runs, "total_elapsed_s": time.time() - t0}
    (OUT / "scs_crosscheck.json").write_text(json.dumps(res, indent=1))

    L = []
    L.append("SCS cross-check (independent, bounded) -- qd-p4-w09")
    L.append("=" * 90)
    L.append(json.dumps(res["budget"]))
    for tag, out in runs.items():
        L.append("-" * 90)
        L.append(f"[{tag}] orientation={out['orientation']}")
        L.append(f"  status={out['status']} iters={out['iters']} elapsed={out['elapsed_s']:.1f}s "
                 f"pobj={out['pobj']:.6e} dobj={out['dobj']:.6e} res_pri={out['res_pri']:.3e} res_dual={out['res_dual']:.3e} gap={out['gap']:.3e}")
        if "primal" in out:
            p = out["primal"]
            L.append(f"  p=x0={p['p']:.9e} | eq maxabs={p['eq_maxabs']:.3e} | ineq viol={p['ineq_max_violation']:.3e}")
            L.append(f"  old blocks min eig={p['old_blocks_min_eig']:.3e} ({p['old_blocks_argmin']}) | "
                     f"valid VQ K_V min eig={p['valid_VQ_min_eig']:.3e} ({p['valid_VQ_argmin']}) | "
                     f"as-exported PSD min eig={p['as_exported_PSD_min_eig']:.3e} ({p['as_exported_PSD_argmin']})")
            L.append(f"  feasible valid model at 1e-5: {p['primal_feasible_valid_model_at_1e-5']}")
    (OUT / "SCS_CROSSCHECK.txt").write_text("\n".join(L) + "\n")
    print("\n".join(L))


if __name__ == "__main__":
    main()
