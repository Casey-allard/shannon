#!/usr/bin/env python3
"""Independent model-validity checks for the V_Q-strengthened degree-4 model (qd-p4-w22).

Read-only checks over published Round-1/Round-2 artifacts. Writes only
captured/model_validity_checks.json (and prints a summary). No git, no installs.

Checks:
  H1  sha256 of every file in VQ_MODEL_SHA256.json (files + extra_files)
  H2  PSD dims / labels / svec row counts / block totals
  H3  row-major vs column-major svec permutation identity (sparse)
  H4  equality selection E749 == E793[keep]; E793@T == 0 (float), integer T exact check
  H5  reduced matrices equal full@T; qred == T^T q; inequality reduced
  H6  VQ blocks identical to round-1 vq_blocks.npz / meta; b, q constants
  H7  evaluate 32-block export at round-1 SCS candidate x1 (scs_vq_x): residuals, block eigs,
      objective, and SCS dual y pairing / stationarity
  H8  evaluate VQ blocks at pre-VQ weak candidate x_weak = T_reduction @ scs_probe_x
  H9  top-left H^2 block of each clique_K block equals top-left block of matching VQ block
      (numerical, at x1 and x_weak); Hermiticity of reconstructed complex blocks
"""
from __future__ import annotations

import hashlib
import json
import math
import sys
from pathlib import Path

import numpy as np
import scipy.sparse as sp

HERE = Path(__file__).resolve()
REPO = HERE.parents[8] if (HERE.parents[8] / "memory" / "ARCHIVE_INDEX.sqlite").exists() else None
if REPO is None:
    for p in HERE.parents:
        if (p / "memory" / "ARCHIVE_INDEX.sqlite").exists():
            REPO = p
            break
assert REPO is not None
C = REPO / "research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough"
A = C / "runs/round2/pod4_vq_certification/agents/qd-p4-w22"
CAP = A / "captured"
CAP.mkdir(exist_ok=True)
M = C / "runs/round2/pod1_quantum_upper_vq/model"
R1 = C / "runs/round1/pod1_quantum_upper/agents/qd-pod1/outputs"
PRIOR = REPO / "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round2/pod4_upper_round2/agents/lq-p4u-w06"


def sha_file(p: Path) -> str:
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def svec_to_mat(v: np.ndarray, d: int) -> np.ndarray:
    """Inverse of row-major upper-triangle sqrt2 svec."""
    M_ = np.zeros((d, d), dtype=np.float64)
    r = 0
    for i in range(d):
        for j in range(i, d):
            val = v[r] / math.sqrt(2.0) if i != j else v[r]
            M_[i, j] = val
            M_[j, i] = val
            r += 1
    return M_


def complex_from_realified(blk: np.ndarray) -> np.ndarray:
    """Given realified [[Re,-Im],[Im,Re]] (2nc x 2nc), return complex nc x nc."""
    nc = blk.shape[0] // 2
    return blk[:nc, :nc] + 1j * blk[nc:, :nc]


def main() -> int:
    out: dict = {"agent": "qd-p4-w22", "checks": {}, "inputs": {}}

    def rec(name, ok, **kw):
        d = {"pass": bool(ok)}
        d.update(kw)
        out["checks"][name] = d
        print(("PASS " if ok else "FAIL ") + name, {k: v for k, v in kw.items() if k in ("max_abs", "nnz", "n", "note")})

    # ---------- H1 hashes ----------
    man = json.loads((M / "VQ_MODEL_SHA256.json").read_text())
    hash_res = {"files": {}, "extra_files": {}}
    all_ok = True
    for grp in ("files", "extra_files"):
        for name, ent in man.get(grp, {}).items():
            p = M / name
            actual_sha = sha_file(p)
            actual_bytes = p.stat().st_size
            ok = actual_sha == ent["sha256"] and actual_bytes == ent["bytes"]
            all_ok &= ok
            hash_res[grp][name] = {"ok": ok, "actual_sha256": actual_sha, "actual_bytes": actual_bytes,
                                    "declared_sha256": ent["sha256"], "declared_bytes": ent["bytes"]}
    out["inputs"]["model_sha_manifest_sha256"] = sha_file(M / "VQ_MODEL_SHA256.json")
    out["inputs"]["interface_sha256"] = sha_file(C / "runs/round2/pod1_quantum_upper_vq/VQ_MODEL_INTERFACE.md")
    rec("H1_model_sha256", all_ok, n=len(man.get("files", {})) + len(man.get("extra_files", {})))

    # ---------- load matrices ----------
    Ap_r = sp.load_npz(M / "VQ_full_Apsd_rowmajor.npz").tocsr()
    Ap_c = sp.load_npz(M / "VQ_full_Apsd_colmajor.npz").tocsr()
    Ap_rr = sp.load_npz(M / "VQ_red4208_Apsd_rowmajor.npz").tocsr()
    Ap_cr = sp.load_npz(M / "VQ_red4208_Apsd_colmajor.npz").tocsr()
    Aineq = sp.load_npz(M / "VQ_full_Aineq44.npz").tocsr()
    Aineq_r = sp.load_npz(M / "VQ_red4208_Aineq44.npz").tocsr()
    E749 = sp.load_npz(M / "VQ_full_Aeq749.npz").tocsr()
    E793 = sp.load_npz(M / "VQ_full_Aeq793_all.npz").tocsr()
    z = np.load(M / "VQ_T_4208_float.npz")
    T = sp.csr_matrix((z["data"], z["indices"], z["indptr"]), shape=tuple(z["shape"]))
    bpsd = np.load(M / "VQ_full_bpsd.npy")
    bineq = np.load(M / "VQ_full_bineq.npy")
    q = np.load(M / "VQ_full_q.npy")
    qred = np.load(M / "VQ_red4208_q.npy")
    dims = np.load(M / "VQ_psd_dims.npy")
    perm = np.load(M / "VQ_svec_col_row_perm.npy")
    keep = np.load(M / "VQ_eq749_row_indices.npy")
    labels = json.loads((M / "VQ_psd_labels.json").read_text())

    # ---------- H2 dims ----------
    svec_rows = [int(d * (d + 1) // 2) for d in dims]
    h2_ok = (len(dims) == 32 and len(labels["labels"]) == 32 and sum(svec_rows) == 33048
             and sum(svec_rows[:22]) == 19496 and sum(svec_rows[22:]) == 13552
             and list(dims) == man["psd_dims"] and list(labels["dims"]) == list(man["psd_dims"]))
    rec("H2_dims_labels_rows", h2_ok,
        n_blocks=len(dims), psd_rows_total=int(sum(svec_rows)), old22=int(sum(svec_rows[:22])), vq10=int(sum(svec_rows[22:])))

    # ---------- H3 svec permutation ----------
    diff = (Ap_c - Ap_r[perm, :])
    h3_ok = (Ap_c.shape == Ap_r.shape == (33048, 4957) and perm.shape == (33048,)
             and np.array_equal(np.sort(perm), np.arange(33048)) and diff.nnz == 0)
    rec("H3_col_row_perm", h3_ok, nnz=int(diff.nnz), max_abs=float(np.max(np.abs(diff.data))) if diff.nnz else 0.0)

    # ---------- H4 equalities & exactness ----------
    h4a = (E749.shape == (749, 4957) and E793.shape == (793, 4957)
           and (E749 - E793[keep, :]).nnz == 0)
    res1 = (E793 @ T)
    max1 = float(np.max(np.abs(res1.data))) if res1.nnz else 0.0
    res2 = (E749 @ T)
    max2 = float(np.max(np.abs(res2.data))) if res2.nnz else 0.0
    # exact integer parameterization from round-1 w04 (denominator lcm 8)
    ex_ok = None
    ex_max = None
    pth = C / "runs/round1/pod1_quantum_upper/agents/qd-p1-w04/outputs/pivot_parameterization_full_4208.npz"
    if pth.exists():
        zz = np.load(pth)
        Tint = sp.csr_matrix((zz["N_num"].astype(np.int64) * (8 // zz["N_den"].astype(np.int64)),
                              (zz["N_row"], zz["N_col"])), shape=(4957, 4208))
        rr = E793.astype(np.int64) @ Tint
        ex_ok = rr.nnz == 0
        ex_max = int(np.max(np.abs(rr.data))) if rr.nnz else 0
        # compare float T to Tint/8
        dT = (T - Tint.astype(np.float64) * 0.125)
        ex_tdiff = float(np.max(np.abs(dT.data))) if dT.nnz else 0.0
        out["checks"]["H4_T_float_vs_exact"] = {"pass": ex_tdiff < 1e-12, "max_abs": ex_tdiff}
    rec("H4_equalities_exact", bool(h4a and max1 < 1e-9 and max2 < 1e-9 and (ex_ok is not False)),
        max_abs_E793_T=max1, max_abs_E749_T=max2, exact_int_E793_T_nnz=(None if ex_ok is None else int(ex_ok)))

    # ---------- H5 reduced matrices ----------
    D1 = (Ap_r @ T) - Ap_rr
    D2 = (Ap_c @ T) - Ap_cr
    D3 = (Aineq @ T) - Aineq_r
    dq = qred - np.asarray(T.T @ q).ravel()
    m1 = float(np.max(np.abs(D1.data))) if D1.nnz else 0.0
    m2 = float(np.max(np.abs(D2.data))) if D2.nnz else 0.0
    m3 = float(np.max(np.abs(D3.data))) if D3.nnz else 0.0
    mq = float(np.max(np.abs(dq)))
    h5_ok = (Ap_rr.shape == (33048, 4208) and Ap_cr.shape == (33048, 4208)
             and Aineq_r.shape == (44, 4208) and T.shape == (4957, 4208)
             and m1 < 1e-9 and m2 < 1e-9 and m3 < 1e-11 and mq < 1e-12)
    rec("H5_reduced_models", h5_ok, max_abs_diff_Apsd_red=m1, max_abs_diff_Apsd_col_red=m2,
        max_abs_diff_Aineq_red=m3, max_abs_diff_qred=mq)

    # ---------- H6 VQ blocks identical & constants ----------
    V1 = np.load(R1 / "vq_blocks.npz")
    V2 = np.load(M / "VQ_blocks_rowmajor.npz")
    vmax = 0.0
    for k in range(10):
        vmax = max(vmax, float(np.max(np.abs(V1[f"R{k}"] - V2[f"R{k}"]))))
    meta1 = json.loads((R1 / "vq_blocks_meta.json").read_text())
    meta2 = json.loads((M / "VQ_blocks_meta.json").read_text())
    bnz_p = np.flatnonzero(bpsd)
    bnz_i = np.flatnonzero(bineq)
    qnz = np.flatnonzero(q)
    h6_ok = (vmax == 0.0 and meta1 == meta2 and bpsd.shape == (33048,) and bineq.shape == (44,)
             and bnz_p.tolist() == [3444] and float(bpsd[3444]) == 1.0
             and bnz_i.tolist() == [1] and float(bineq[1]) == 1.0
             and qnz.tolist() == [0] and float(q[0]) == -1.0
             and V2["R0"].dtype == np.float32)
    rec("H6_vq_blocks_constants", h6_ok, max_abs_R_diff=vmax,
        bpsd_nonzero=bnz_p.tolist(), bineq_nonzero=bnz_i.tolist(), q_nonzero=qnz.tolist())

    # ---------- helpers to evaluate a full model at x ----------
    def block_slices():
        offs = np.concatenate([[0], np.cumsum(svec_rows)]).astype(int)
        return [(int(offs[k]), int(offs[k + 1])) for k in range(len(svec_rows))]

    slices = block_slices()

    def eval_blocks(x, mat, bvec, dims_=None, slices_=None, idxs=None):
        """Return per-block (name, min_eig, max_eig). Uses slack = b - A x."""
        dims_ = dims if dims_ is None else dims_
        slices_ = slices if slices_ is None else slices_
        slack = bvec - mat @ x
        res = []
        for k in (range(len(dims_)) if idxs is None else idxs):
            lo, hi = slices_[k]
            v = np.asarray(slack[lo:hi]).ravel()
            M_ = svec_to_mat(v, int(dims_[k]))
            ev = np.linalg.eigvalsh(M_)
            res.append((k, float(ev[0]), float(ev[-1])))
        return res

    # ---------- H7 evaluate at SCS x1 ----------
    x1z = np.load(R1 / "scs_vq_x.npz")
    x1 = np.asarray(x1z["x"], dtype=np.float64)
    y1 = np.asarray(x1z["y"], dtype=np.float64) if "y" in x1z.files else None
    probe = json.loads((R1 / "scs_vq_probe.json").read_text())
    p1 = float(x1[0])
    qx = float(q @ x1)
    eq749max = float(np.max(np.abs(E749 @ x1)))
    eq793max = float(np.max(np.abs(E793 @ x1)))
    ineqv = float(np.max(Aineq @ x1 - bineq))
    ev1 = eval_blocks(x1, Ap_r, bpsd)
    mine1 = min(e[1] for e in ev1)
    ev1_dict = {labels["labels"][k]: {"min_eig": mn, "max_eig": mx} for k, mn, mx in ev1}
    reported = probe.get("block_min_eigs", {})
    # map reported labels: keys like "K0_old:A1_triv" etc. Compare by suffix
    rep_cmp = {}
    for k, mn, mx in ev1:
        lab = labels["labels"][k]
        if k < 22:
            key = "K0_" + lab
        else:
            key = "VQ_" + lab.split(":", 1)[1]
        if key in reported:
            rep_cmp[lab] = {"mine": mn, "reported": reported[key], "diff": abs(mn - reported[key])}
    max_rep_diff = max([abs(v["mine"] - v["reported"]) for v in rep_cmp.values()], default=None)
    # SCS dual at x1: reconstruct the SCS ordering used by round-1 scs_vq_probe.py:
    # [A_aug(746) ; Aineq(44) ; Apsd(19496) ; VQ rows(13552)] and b=[0(746), bineq, bpsd, 0].
    Ag = None
    dual_info = {}
    if y1 is not None and y1.shape == (33838,):
        A_aug = sp.load_npz(R1 / "A_aug_rows.npz").tocsr()
        naug = A_aug.shape[0]
        b_scs = np.concatenate([np.zeros(naug), bineq, bpsd[:19496], np.zeros(13552)])
        bTy = float(b_scs @ y1)
        # The x1/y1 pair comes from the Round-1 scs_vq_probe.py, which stacked the V_Q rows
        # with the WRONG sign (+R).  Current Ap_r has corrected V_Q rows (-R), so the
        # historical SCS matrix is reconstructed with -Ap_r[19496:] on the VQ tail.
        A_scs = sp.vstack([A_aug.astype(np.float64), Aineq, Ap_r[:19496, :], -Ap_r[19496:, :]]).tocsr()
        stat = A_scs.T @ y1 + q
        dual_info = {"y_len": int(y1.shape[0]), "bTy_scs_order": bTy,
                     "recorded_dobj": probe.get("dobj"),
                     "-recorded_dobj": (-probe.get("dobj") if probe.get("dobj") is not None else None),
                     "stationarity_linf": float(np.max(np.abs(stat))),
                     "stationarity_l2": float(np.linalg.norm(stat))}
    h7_ok = (abs(p1 - probe.get("p", p1)) < 1e-15 and abs(qx + p1) < 1e-15
             and abs(mine1 - probe.get("min_psd_eig", mine1)) < 1e-15
             and (max_rep_diff is not None and max_rep_diff < 1e-14))
    rec("H7_scs_candidate_eval", h7_ok, p=p1, qx=qx, eq749max=eq749max, eq793max=eq793max,
        ineq_viol=ineqv, min_psd_eig=mine1, max_diff_vs_reported_block_min_eig=max_rep_diff,
        block_min_eigs_vq={k: v for k, v in ev1_dict.items() if k.startswith("VQ:")})
    out["checks"]["H7_dual_receipt"] = dual_info

    # ---------- H8 evaluate at pre-VQ weak candidate ----------
    rm = np.load(R1 / "reduction_map.npz")
    Trm = sp.csc_matrix((rm["T_data"], rm["T_indices"], rm["T_indptr"]), shape=tuple(rm["T_shape"]))
    xw = np.asarray(Trm @ np.load(R1 / "scs_probe_x.npz")["x"], dtype=np.float64).ravel()
    at = json.loads((R1 / "vq_blocks_at_scs.json").read_text())
    # evaluate VQ blocks only from the exported Ap_r rows 19496: by slack; b=0 there
    evw = eval_blocks(xw, Ap_r, bpsd, idxs=list(range(22, 32)))
    minew = min(e[1] for e in evw)
    evw_dict = {labels["labels"][k]: {"min_eig": mn, "max_eig": mx} for k, mn, mx in evw}
    # compare to round1 vq_build3.log per-block values (hardcoded from log) and union min eig json
    log_expect = {
        "VQ:A1_triv": -0.042622297525739636, "VQ:A1_std": 0.007414197250899124,
        "VQ:A2_triv": -0.009240043531082015, "VQ:A2_std": 0.0028069845290186225,
        "VQ:B1_triv": -0.0008944199722810047, "VQ:B1_std": 0.006530236992704828,
        "VQ:B2_triv": -0.000978097511457284, "VQ:B2_std": 0.001895366750040722,
        "VQ:E_triv": -0.001195347286184536, "VQ:E_std": 0.0041638962821141014,
    }
    maxlog = max(abs(evw_dict[k]["min_eig"] - v) for k, v in log_expect.items())
    h8_ok = (abs(minew - at["union_min_eig"]) < 1e-9 and maxlog < 1e-7
             and abs(xw[0] - at["p"]) < 1e-12)
    rec("H8_weak_candidate_vq", h8_ok, min_eig=float(minew), reported_union_min_eig=at["union_min_eig"],
        max_diff_vs_build3_log=maxlog, p_weak=float(xw[0]),
        vq_block_min_eigs=evw_dict)

    # ---------- H9 top-left H^2 block reuse & Hermiticity ----------
    # evaluate all 32 blocks at x1 and xw; compare complex top-left b x b of
    #   clique_K:<name> (index 12..21) with VQ:<name> (index 22..31)
    vmeta = json.loads((R1 / "vq_blocks_meta.json").read_text())["blocks"]
    for tag, x, mat in (("x1", x1, Ap_r), ("x_weak", xw, Ap_r)):
        slack = bpsd - mat @ x
        blocks = []
        for k in range(32):
            lo, hi = slices[k]
            blocks.append(svec_to_mat(np.asarray(slack[lo:hi]).ravel(), int(dims[k])))
        md = 0.0
        herm = 0.0
        for j in range(10):
            K0 = complex_from_realified(blocks[12 + j])
            KV = complex_from_realified(blocks[22 + j])
            b = int(vmeta[j]["b"])
            # top-left b x b complex subblocks
            md = max(md, float(np.max(np.abs(K0[:b, :b] - KV[:b, :b]))))
            herm = max(herm, float(np.max(np.abs(KV - KV.conj().T))))
        out["checks"][f"H9_top_left_H2_reuse_{tag}"] = {"pass": md < 1e-7 and herm < 1e-9,
                                                         "max_abs_top_left_diff": md, "max_abs_herm_diff": herm}
        print(("PASS " if md < 1e-7 and herm < 1e-9 else "FAIL ") +
              f"H9_top_left_H2_reuse_{tag} max_abs {md:.3e} herm {herm:.3e}")

    # ---------- H10 sign convention / erratum / interface table ----------
    Vstack = sp.vstack([sp.csr_matrix(V2[f"R{k}"].astype(np.float64)) for k in range(10)]).tocsr()
    d_plus = (Ap_r[19496:, :] - Vstack)
    d_minus = (Ap_r[19496:, :] + Vstack)
    d_old = None
    pA = PRIOR / "outputs/sdp_export/m11/A.npz"
    if pA.exists():
        Araw = sp.load_npz(pA).tocsr()
        dd = (Ap_r[:19496, :] - Araw[:19496, :])
        d_old = int(dd.nnz)
    # check public interface table rows against manifest/current files
    import re as _re
    itxt = (C / "runs/round2/pod1_quantum_upper_vq/VQ_MODEL_INTERFACE.md").read_text()
    table_rows = {}
    for line in itxt.splitlines():
        m = _re.match(r"\| `([^`]+)` \| (\d+) \| `([0-9a-f]{64})` \|", line.strip())
        if m:
            table_rows[m.group(1)] = (int(m.group(2)), m.group(3))
    table_mismatch = []
    for fn,(b,h) in table_rows.items():
        if fn in man.get("files", {}):
            if (b,h) != (man["files"][fn]["bytes"], man["files"][fn]["sha256"]):
                table_mismatch.append(fn)
    erratum_present = ("ERRATUM" in itxt and "corrected" in itxt.lower())
    h10_ok = (d_minus.nnz == 0 and d_plus.nnz == 3194867 and (d_old in (None, 0))
              and erratum_present and len(table_mismatch) == 0)
    out["checks"]["H10_sign_convention_erratum"] = {
        "pass": bool(h10_ok),
        "manifest_sign_convention": man.get("sign_convention"),
        "exported_utc": man.get("exported_utc"),
        "VQ_rows_equal_minus_Rstack_nnz": int(d_minus.nnz),
        "VQ_rows_equal_plus_Rstack_nnz": int(d_plus.nnz),
        "VQ_rows_equal_minus_R_ok": d_minus.nnz == 0,
        "old_rows_equal_prior_Araw_nnz_diff": d_old,
        "interface_table_rows": len(table_rows),
        "interface_table_mismatches": table_mismatch,
        "erratum_present": erratum_present,
    }
    print(("PASS " if h10_ok else "FAIL ") + "H10_sign_convention_erratum", out["checks"]["H10_sign_convention_erratum"])

    # summary
    failed = [k for k, v in out["checks"].items() if isinstance(v, dict) and v.get("pass") is False]
    out["summary"] = {"n_checks": len([k for k, v in out["checks"].items() if isinstance(v, dict) and "pass" in v]),
                      "failed": failed, "all_passed": len(failed) == 0}
    (CAP / "model_validity_checks.json").write_text(json.dumps(out, indent=1) + "\n")
    print("SUMMARY", out["summary"])
    return 0 if not failed else 1


if __name__ == "__main__":
    sys.exit(main())
