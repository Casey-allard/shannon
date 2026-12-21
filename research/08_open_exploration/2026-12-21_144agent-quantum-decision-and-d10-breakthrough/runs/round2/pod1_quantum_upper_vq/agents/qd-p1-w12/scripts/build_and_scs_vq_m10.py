#!/usr/bin/env python3
"""Round-2 w12 (2): build the m=10 VQ-strengthened model and run SCS calibration.

Builds, for m=10:
  * the prior 22-block degree-4 K-lift (old degree-3 + 10 K master blocks) via
    prior w06 clique_localizers.assemble_direct_model(m=10, mode='K') (row-major
    svec rows, A=-R conic convention, 53 eq + 44 ineq);
  * the 10 VQ Gram blocks K_V = [[L_H2,L_HV],[L_VH,L_V2]] at m=10 using the
    exact same algebra as the lead's round-1 build_vq_blocks.py with m=10;
  * assembles the 32-block SCS problem and runs max_p and fixed p=1/49.

Writes only under this agent's outputs/: vq_blocks_m10.npz (sparse R rows),
vq_blocks_m10_meta.json, scs_vq_m10.json, log.
"""
from __future__ import annotations

import argparse
import json
import os
import sys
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
PRIOR_W06 = ROOT / "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round2/pod4_upper_round2/agents/lq-p4u-w06/scripts"
sys.path.insert(0, str(PRIOR_W06))
import clique_localizers as CL  # noqa: E402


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


def build_vq_blocks_m(m, layout, blocks):
    """Exact copy of lead build_vq_blocks.py algebra parameterized by m."""
    N = 49
    orb = CL.build_orbits(m)
    funcs = CL.build_old_functionals(m, layout, orb)
    groups = CL.build_group_bases(m)
    by_name = {b["name"]: b for b in blocks}
    n = layout["npar"]; nold = layout["nold"]
    offX, offE, offT = layout["offset_X"], layout["offset_E"], layout["offset_T"]
    nX, nE, nT = layout["nX"], layout["nE_real"], layout["nT_real"]
    msg = orb["msg"]; vert = orb["vert"]; vpair = orb["vpair"]
    cH2 = funcs["cH2"]; cHA = funcs["cHA"]; cA2 = funcs["cA2"]
    cHA1_rel = funcs["cHA1_rel"]; cAH1_rel = funcs["cAH1_rel"]; cAA1_rel = funcs["cAA1_rel"]
    cA2V = m * cA2

    def per_site(catarr):
        return catarr[0] + (m - 1) * catarr[1]

    cHA1V_site = per_site(cHA1_rel)[vert]
    cAH1V_site = per_site(cAH1_rel)[vert]
    cAA1V_site = per_site(cAA1_rel)[vert]

    vq_blocks = []
    for g in groups:
        tb = time.time()
        Q = g["Q"]; b = g["b"]; name = g["name"] + "_" + g["sector"]
        Q0 = Q[0, :]; Qs = Q[1:, :]
        Qm = Qs.reshape(m, N, b)
        S0 = Qm[0]; Ssum = Qm[1:].sum(axis=0)
        R = [np.zeros((325, b, b), complex) for _ in range(5)]
        for u in range(N):
            for v in range(N):
                vp = int(vpair[u, v])
                R[0][vp] += np.outer(np.conj(S0[u]), S0[v])
                R[1][vp] += np.outer(np.conj(S0[u]), Ssum[v])
                R[2][vp] += np.outer(np.conj(Ssum[u]), S0[v])
                tmp = np.zeros((b, b), complex)
                for j in range(1, m):
                    tmp += np.outer(np.conj(Qm[j, u]), Qm[j, v])
                R[3][vp] += tmp
                R[4][vp] += np.outer(np.conj(Ssum[u]), Ssum[v]) - tmp
        HH_old = by_name[name]["HH_coef"]
        HA = np.zeros((b, b, nold + nT), complex)
        HA[:, :, :nold] += np.einsum("a,b,p->abp", np.conj(Q0), Q0, m * cHA)
        HA[:, :, :nold] += np.einsum("a,sb,sp->abp", np.conj(Q0), Qs, cHA1V_site)
        HA[:, :, :nold] += np.einsum("sa,b,sp->abp", np.conj(Qs), Q0, cAH1V_site)
        for vp in range(325):
            Same = R[0][vp] + R[3][vp]
            Diff = R[1][vp] + R[2][vp] + R[4][vp]
            for o, fac, M in ((0 * 325 + vp, 1.0, Same), (3 * 325 + vp, m - 1.0, Same),
                              (1 * 325 + vp, 1.0, Diff), (2 * 325 + vp, 1.0, Diff),
                              (4 * 325 + vp, m - 2.0, Diff)):
                for (pidx, coef) in layout["T_param"].get(o, []):
                    HA[:, :, nold + (pidx - offT)] += fac * coef * M
        AA = np.zeros((b, b, nold + nE), complex)
        AA[:, :, :nold] += np.einsum("a,b,p->abp", np.conj(Q0), Q0, cA2V)
        AA[:, :, :nold] += np.einsum("a,tp,tb->abp", np.conj(Q0), cAA1V_site, Qs)
        AA[:, :, :nold] += np.einsum("sa,sp,b->abp", np.conj(Qs), np.conj(cAA1V_site), Q0)
        for vp in range(325):
            Same = R[0][vp] + R[3][vp]
            Diff = R[1][vp] + R[2][vp] + R[4][vp]
            for o, fac, M in ((0 * 325 + vp, 1.0, Same), (3 * 325 + vp, m - 1.0, Same),
                              (1 * 325 + vp, 1.0, Diff), (2 * 325 + vp, 1.0, Diff),
                              (4 * 325 + vp, m - 2.0, Diff)):
                for (pidx, coef) in layout["E_param"].get(o, []):
                    AA[:, :, nold + (pidx - offE)] += fac * coef * M
        nc = 2 * b
        KV = np.zeros((nc, nc, n), complex)
        KV[:b, :b, :nold + nX] = HH_old
        KV[:b, b:, :nold] = HA[:, :, :nold]; KV[:b, b:, offT:offT + nT] = HA[:, :, nold:]
        KV[b:, :b, :] = np.conj(np.transpose(KV[:b, b:, :], (1, 0, 2)))
        KV[b:, b:, :nold] = AA[:, :, :nold]; KV[b:, b:, offE:offE + nE] = AA[:, :, nold:]
        herm = float(np.max(np.abs(KV - KV.conj().transpose(1, 0, 2))))
        Rmat, _bv = CL._svec_rows_complex_psd(KV, np.zeros((nc, nc), complex), n)
        # sparse early to save memory
        Rcsr = sp.csr_matrix(np.where(np.abs(Rmat) > 1e-13, Rmat, 0.0))
        vq_blocks.append({"name": name, "b": b, "nreal": 2 * nc,
                          "rows": int(Rmat.shape[0]), "R": Rcsr, "herm": herm})
    return vq_blocks


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--m", type=int, default=10)
    ap.add_argument("--tasks", default="max_p,fixedp")
    ap.add_argument("--time-limit", type=float, default=200.0)
    ap.add_argument("--max-iters", type=int, default=30000)
    ap.add_argument("--eps", type=float, default=1e-5)
    ap.add_argument("--tag", default="scs_vq_m10")
    ap.add_argument("--rebuild", action="store_true", default=False)
    args = ap.parse_args()
    m = args.m
    t0 = time.time()
    orb = CL.build_orbits(m)
    layout = CL.build_layout(m, orb)
    funcs = CL.build_old_functionals(m, layout, orb)
    groups = CL.build_group_bases(m)
    blocks = CL.build_reduced_blocks(m, layout, orb, funcs, groups)["blocks"]
    print(f"[m={m}] layout/funcs/blocks built {time.time()-t0:.1f}s n={layout['npar']}", flush=True)
    vq_file = OUT / f"vq_blocks_m{m}.npz"
    meta_file = OUT / f"vq_blocks_m{m}_meta.json"
    if args.rebuild or not vq_file.exists():
        t1 = time.time()
        vqb = build_vq_blocks_m(m, layout, blocks)
        print(f"[m={m}] VQ blocks built {time.time()-t1:.1f}s", flush=True)
        save = {}
        meta = []
        for k, bl in enumerate(vqb):
            save[f"R{k}"] = bl["R"]
            meta.append({kk: vv for kk, vv in bl.items() if kk != "R"})
        np.savez_compressed(vq_file, **save)
        meta_file.write_text(json.dumps({"blocks": meta, "n": layout["npar"],
                                         "order": "row-major svec R; A=-R in conic form"}, indent=1))
    else:
        meta = json.loads(meta_file.read_text())["blocks"]
        data = np.load(vq_file)
        vqb = [{"name": mo["name"], "b": mo["b"], "nreal": mo["nreal"], "rows": mo["rows"],
                "R": sp.csr_matrix(data[f"R{k}"]), "herm": mo.get("herm")} for k, mo in enumerate(meta)]
    print(f"[m={m}] VQ rows total {sum(bl['rows'] for bl in vqb)}", flush=True)

    # --- prior 22-block model at m ---
    t2 = time.time()
    build = CL.assemble_direct_model(m, layout, blocks, mode="K")
    Araw = build["A"].tocsr()
    braw = build["b"]
    neq, nineq = build["neq"], build["nineq"]
    psd_end = int(sum(pm["row_count"] for pm in build["psd_meta"]))
    assert psd_end == 19496, psd_end
    Apsd_old = Araw[:psd_end]
    bpsd_old = braw[:psd_end]
    Aeq = Araw[psd_end:psd_end + neq]
    Aineq = Araw[psd_end + neq:psd_end + neq + nineq]
    bineq = braw[psd_end + neq:psd_end + neq + nineq]
    old_dims = [pm["nreal"] for pm in build["psd_meta"]]
    print(f"[m={m}] 22-block model built {time.time()-t2:.1f}s A {Araw.shape} nnz {Araw.nnz} neq {neq} nineq {nineq}", flush=True)

    # --- corrected sign VQ rows: A = -R, b = 0 ---
    vq_dims = [bl["nreal"] for bl in vqb]
    A_vq = -sp.vstack([bl["R"] for bl in vqb], format="csr")
    b_vq = np.zeros(A_vq.shape[0])

    q = build["q"].copy()
    nvar = Araw.shape[1]
    # order rows: eq(z), ineq(l), psd(s)
    A_base = sp.vstack([Aeq, Aineq, Apsd_old], format="csc")
    b_base = np.concatenate([np.zeros(neq), bineq, bpsd_old])
    cone_base = {"z": neq, "l": nineq, "s": old_dims}

    result = {
        "agent": "qd-p1-w12", "model": f"m={m} VQ-strengthened degree-4 K-lift (as-built 53 eq, 44 ineq, 22 old+K blocks + 10 VQ blocks)",
        "diagnostic_only": True, "solver": "SCS " + scs.__version__, "m": m,
        "n_variables": int(nvar), "n_psd_blocks": len(old_dims) + len(vq_dims),
        "psd_rows": int(sum(old_dims) + sum(vq_dims)),
        "settings": {"eps_abs": args.eps, "eps_rel": args.eps, "max_iters": args.max_iters,
                     "time_limit_secs": args.time_limit},
        "runs": {},
    }
    out_path = OUT / f"{args.tag}.json"
    for task in [t.strip() for t in args.tasks.split(",") if t.strip()]:
        t1 = time.time()
        if task == "max_p":
            A = sp.vstack([A_base, A_vq], format="csc")
            b = np.concatenate([b_base, b_vq])
            c = q.astype(float)
            cone = {"z": cone_base["z"], "l": cone_base["l"], "s": old_dims + vq_dims}
        elif task == "fixedp":
            prow = sp.csr_matrix((np.array([1.0]), (np.array([0]), np.array([0]))), shape=(1, nvar))
            A = sp.vstack([prow, A_base, A_vq], format="csc")
            b = np.concatenate([np.array([1.0 / 49.0]), b_base, b_vq])
            c = np.zeros(nvar)
            cone = {"z": cone_base["z"] + 1, "l": cone_base["l"], "s": old_dims + vq_dims}
        else:
            raise ValueError(task)
        print(f"[m={m} {task}] SCS start A {A.shape} nnz {A.nnz}", flush=True)
        sol = scs.solve({"A": A, "b": b, "c": c}, cone, verbose=False,
                        max_iters=args.max_iters, eps_abs=args.eps, eps_rel=args.eps,
                        time_limit_secs=args.time_limit)
        el = time.time() - t1
        info = sol.get("info", {})
        rec = {"task": task, "status": str(info.get("status")), "iter": int(info.get("iter", -1)),
               "elapsed_s": el, "pobj": info.get("pobj"), "dobj": info.get("dobj"),
               "res_pri": info.get("res_pri"), "res_dual": info.get("res_dual")}
        x = sol.get("x")
        if x is not None:
            x = np.asarray(x, dtype=float)
            rec["p"] = float(x[0])
            rec["eq_max_abs"] = float(np.max(np.abs(Aeq @ x))) if Aeq.nnz else 0.0
            rec["ineq_violation"] = float(np.max(np.maximum(Aineq @ x - bineq, 0.0)))
            # PSD slacks: old blocks from b-Ax; VQ blocks from R x
            slack_old = bpsd_old - Apsd_old @ x
            off = 0; mine_old = 1e9
            for d in old_dims:
                cnt = d * (d + 1) // 2
                M = svec_to_mat_rowmajor(slack_old[off:off + cnt], d)
                mine_old = min(mine_old, float(np.linalg.eigvalsh(0.5 * (M + M.T))[0]))
                off += cnt
            mine_vq = 1e9
            for bl in vqb:
                v = bl["R"] @ x
                M = svec_to_mat_rowmajor(v, bl["nreal"])
                mine_vq = min(mine_vq, float(np.linalg.eigvalsh(0.5 * (M + M.T))[0]))
            rec["min_old22_eig"] = mine_old
            rec["min_vq_eig"] = mine_vq
            rec["min_psd_eig"] = min(mine_old, mine_vq)
        result["runs"][task] = rec
        out_path.write_text(json.dumps(result, indent=2), encoding="utf-8")
        print(f"[m={m} {task}] status={rec['status']} it={rec['iter']} p={rec.get('p')} "
              f"pobj={rec['pobj']} dobj={rec['dobj']} min_old={rec.get('min_old22_eig')} "
              f"min_vq={rec.get('min_vq_eig')} res_pri={rec['res_pri']} t={el:.1f}s", flush=True)


if __name__ == "__main__":
    main()
