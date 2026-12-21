#!/opt/homebrew/opt/python@3.15/bin/python3
"""Sign audit of the Pod1 Round-2 VQ export (pre-fix erratum and post-fix verification)
and status of the w07 legacy dual candidate.

The pre-fix export (~11:11 ET) stacked VQ coefficient rows as +R, so with the conic
convention A x + s = b the VQ PSD slack was -R x = -K_V(x) (wrong direction,
enforcing K_V(x) <= 0).  The corrected export (11:23 ET) stacks -R; slack = +R x =
+K_V(x) >= 0.
"""
from __future__ import annotations
import json
from pathlib import Path
import numpy as np
import scipy.sparse as sp

ROOT = None
for a in Path(__file__).resolve().parents:
    if (a / "research" / "08_open_exploration").exists():
        ROOT = a; break
assert ROOT is not None
CR = ROOT / "research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough"
MODEL = CR / "runs/round2/pod1_quantum_upper_vq/model"
R1POD = CR / "runs/round1/pod1_quantum_upper/agents/qd-pod1/outputs"
HERE = Path(__file__).resolve().parents[1]
OUT = HERE / "outputs"


def svec_to_mat(v, d):
    M = np.zeros((d, d)); rr = 0
    for i in range(d):
        for j in range(i, d):
            val = v[rr] / np.sqrt(2.0) if i != j else v[rr]
            M[i, j] = M[j, i] = val; rr += 1
    return M


def main():
    Aeq = sp.load_npz(MODEL / "VQ_full_Aeq749.npz").tocsr()
    Aineq = sp.load_npz(MODEL / "VQ_full_Aineq44.npz").tocsr()
    Apsd = sp.load_npz(MODEL / "VQ_full_Apsd_rowmajor.npz").tocsr()
    bpsd = np.load(MODEL / "VQ_full_bpsd.npy")
    binq = np.load(MODEL / "VQ_full_bineq.npy")
    dims = np.load(MODEL / "VQ_psd_dims.npy").astype(int)
    labels = json.loads((MODEL / "VQ_psd_labels.json").read_text())["labels"]
    naug, nineq = Aeq.shape[0], Aineq.shape[0]
    old_rows = sum(d * (d + 1) // 2 for d in dims[:22])
    assert old_rows == 19496 and Apsd.shape[0] == 33048

    # raw VQ coefficient rows Rstack (from Round-1 build)
    V = np.load(R1POD / "vq_blocks.npz")
    Rstack = sp.vstack([sp.csr_matrix(V[f"R{k}"].astype(np.float64)) for k in range(10)]).tocsr()
    cur_tail = Apsd[old_rows:].tocsr()
    diff_neg = (cur_tail + Rstack)  # should be 0 if current = -R
    diff_pos = (cur_tail - Rstack)  # should be 0 if current = +R
    sign_rec = {"current_VQ_rows_match_minus_R": bool(diff_neg.nnz == 0 or np.max(np.abs(diff_neg.data)) < 1e-12),
                "current_minus_R_maxdiff": float(np.max(np.abs(diff_neg.data))) if diff_neg.nnz else 0.0,
                "current_plus_R_maxdiff": float(np.max(np.abs(diff_pos.data))) if diff_pos.nnz else None,
                "Rstack_nnz": int(Rstack.nnz), "current_VQ_tail_nnz": int(cur_tail.nnz)}

    # At the legacy Round-1 SCS primal x (computed on the pre-fix +R export):
    #   current corrected slack on VQ = b - (-R) x = +R x = K_V(x)
    #   legacy wrong slack          = b - (+R) x = -R x = -K_V(x)
    xleg = np.load(R1POD / "scs_vq_x.npz")["x"]
    scol = bpsd - Apsd @ xleg
    off = 0
    old_min = 1e9
    vq_correct_min = 1e9
    vq_wrong_min = 1e9
    vq_correct = {}
    vq_wrong = {}
    for k, d in enumerate(dims):
        cnt = d * (d + 1) // 2
        v = scol[off:off + cnt]; off += cnt
        if k < 22:
            old_min = min(old_min, float(np.linalg.eigvalsh(svec_to_mat(v, d))[0]))
        else:
            ev_cor = float(np.linalg.eigvalsh(svec_to_mat(v, d))[0])
            ev_wrong = float(np.linalg.eigvalsh(svec_to_mat(-v, d))[0])
            vq_correct[labels[k]] = ev_cor
            vq_wrong[labels[k]] = ev_wrong
            vq_correct_min = min(vq_correct_min, ev_cor)
            vq_wrong_min = min(vq_wrong_min, ev_wrong)
    primal_rec = {"x_source": "Round-1 qd-pod1/outputs/scs_vq_x.npz (computed on pre-fix +R model)",
                  "p": float(xleg[0]), "min_old_block_eig": old_min,
                  "min_VQ_slack_corrected_model_eig": vq_correct_min,
                  "min_VQ_slack_legacy_wrong_model_eig": vq_wrong_min,
                  "VQ_corrected_slack_eigs": vq_correct, "VQ_legacy_wrong_slack_eigs": vq_wrong,
                  "note": "old blocks unchanged; the legacy x satisfies the wrong -K_V slack better than the valid +K_V slack."}

    # Legacy dual candidate (for the pre-fix +R model)
    leg = np.load(OUT / "dual_candidate_legacy_wrong_sign.npz")
    y = leg["y"]
    b = np.concatenate([np.zeros(naug), binq, bpsd])
    e0 = np.zeros(4957); e0[0] = 1.0
    A_wrong = sp.vstack([Aeq, Aineq, Apsd[:old_rows], Rstack]).tocsr()
    A_correct = sp.vstack([Aeq, Aineq, Apsd]).tocsr()
    r_wrong = A_wrong.T @ y - e0
    r_correct = A_correct.T @ y - e0
    dual_rec = {"candidate": "outputs/dual_candidate_legacy_wrong_sign.npz (alternating projections on PRE-FIX +R model)",
                "y_ineq_min": float(y[naug:naug + nineq].min()),
                "bTy": float(b @ y), "bTy_minus_1": float(b @ y - 1),
                "stationarity_linf_legacy_wrong_model": float(np.max(np.abs(r_wrong))),
                "stationarity_l2_legacy_wrong_model": float(np.linalg.norm(r_wrong)),
                "stationarity_linf_current_corrected_model": float(np.max(np.abs(r_correct))),
                "stationarity_l2_current_corrected_model": float(np.linalg.norm(r_correct)),
                "is_farkas_certificate": False,
                "note": "D=bTy=8.491e-5 > 0 (a Farkas exclusion requires D<=0 / bTy<0 in the direct homogeneous dual). Moreover its stationarity holds only for the invalid +R sign; it is NOT a certificate for the corrected valid model."}
    out = {"sign_audit": sign_rec, "primal_at_legacy_scs_x": primal_rec, "legacy_dual_candidate": dual_rec,
           "conclusion": "Pre-fix export enforced K_V(x)<=0 (invalid); corrected export (11:23 ET) stores -R and slack +K_V(x)>=0. The w07 legacy dual was built on the pre-fix sign and is discarded for certification; independent dual search on the corrected model is reported separately (scs_corrected / final status)."}
    (OUT / "sign_audit.json").write_text(json.dumps(out, indent=1))
    print(json.dumps({"sign": sign_rec, "primal_min_eigs": {k: primal_rec[k] for k in ["min_old_block_eig", "min_VQ_slack_corrected_model_eig", "min_VQ_slack_legacy_wrong_model_eig"]}, "legacy_dual": {k: dual_rec[k] for k in ["bTy", "y_ineq_min", "stationarity_linf_legacy_wrong_model", "stationarity_linf_current_corrected_model"]}}, indent=1))


if __name__ == "__main__":
    main()
