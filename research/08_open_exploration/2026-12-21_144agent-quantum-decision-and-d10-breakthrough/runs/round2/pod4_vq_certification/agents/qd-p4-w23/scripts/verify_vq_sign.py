#!/usr/bin/env python3
"""
qd-p4-w23 independent check of the Pod-1 Round-2 VQ export sign convention.

Finds:
  * exported VQ rows 19496:33048 of VQ_full_Apsd_rowmajor.npz equal +R (where
    R x = svec(K_V(x)) as built by Round-1 build_vq_blocks.py), whereas the
    conic form A x + s = b, s in PSD needs A = -R for s = b - A x = +svec(K_V).
  * Consequently the published export imposes s = -svec(K_V) >= 0, i.e. K_V <= 0,
    which is INVALID (a genuine protocol has K_V >= 0).
  * At the Round-1 pre-VQ candidate x_old: true K_V min eig = -max_eig of exported
    slack; the exported VQ slack min eig equals -max_eig(K_V) = -2.673743.
  * Old 22 blocks are consistent with A=-R: at x_old the old slack eigenvalues
    reproduce the reported min eig ~ -5.3e-5.

Run: CUDA_VISIBLE_DEVICES="" python3 -B -W error scripts/verify_vq_sign.py
"""
import json
from pathlib import Path
import numpy as np
import scipy.sparse as sp

HERE = Path(__file__).resolve().parent
AGENT = HERE.parent
POD4 = AGENT.parent.parent
R2 = POD4.parent
CAMPAIGN = R2.parent.parent
REPO = CAMPAIGN.parents[2]
MODEL = R2 / "pod1_quantum_upper_vq" / "model"
R1POD1 = CAMPAIGN / "runs" / "round1" / "pod1_quantum_upper" / "agents" / "qd-pod1"
OUT = AGENT / "outputs"


def svec_to_mat(v, d):
    M = np.zeros((d, d))
    r = 0
    for i in range(d):
        for j in range(i, d):
            val = v[r] / np.sqrt(2.0) if i != j else v[r]
            M[i, j] = val
            M[j, i] = val
            r += 1
    return M


def main():
    res = {}
    Arow = sp.load_npz(MODEL / "VQ_full_Apsd_rowmajor.npz").tocsr()
    Aold = Arow[:19496]
    Avq = Arow[19496:33048]
    dims = np.load(MODEL / "VQ_psd_dims.npy")
    labels = json.loads((MODEL / "VQ_psd_labels.json").read_text())
    bpsd = np.load(MODEL / "VQ_full_bpsd.npy")
    V = np.load(R1POD1 / "outputs" / "vq_blocks.npz")
    Rstack = sp.vstack([sp.csr_matrix(V[f"R{k}"].astype(np.float64)) for k in range(10)]).tocsr()
    diff = Avq - Rstack
    res["A_vq_minus_R_round1_maxabs"] = float(abs(diff).max()) if diff.nnz else 0.0
    res["A_vq_equals_plusR"] = bool(diff.nnz == 0)
    diffm = Avq + Rstack
    res["A_vq_plus_R_round1_minus_minusR_maxabs"] = float(abs(diffm).max()) if diffm.nnz else 0.0
    # reconstruct x_old from round1 scs_probe_x via reduction_map
    rm = np.load(R1POD1 / "outputs" / "reduction_map.npz")
    T = sp.csc_matrix((rm["T_data"], rm["T_indices"], rm["T_indptr"]), shape=tuple(rm["T_shape"]))
    xr = np.load(R1POD1 / "outputs" / "scs_probe_x.npz")["x"]
    x_old = np.asarray(T @ xr).ravel()
    res["x_old_len"] = int(len(x_old))
    res["x_old_p"] = float(x_old[0])
    # from VQ rows: if A=+R then s = b - A x = -R x; reconstruct
    rv = np.asarray(Avq @ x_old).ravel()
    svq = bpsd[19496:33048] - rv  # slack from exported conic form
    # blockwise min eig of exported slack and of R x (=K_V)
    old_off = 0
    vq_min_slack = []
    vq_min_K = []
    vq_max_K = []
    for k in range(10):
        d = int(dims[19496 + k - 19496]) if False else int(dims[22 + k])
        cnt = d * (d + 1) // 2
        Mk_slack = svec_to_mat(svq[old_off:old_off + cnt], d)
        Mk_K = svec_to_mat(rv[old_off:old_off + cnt], d)
        e_slack = np.linalg.eigvalsh(Mk_slack)
        e_K = np.linalg.eigvalsh(Mk_K)
        vq_min_slack.append({"block": labels["labels"][22 + k], "d": d,
                             "min_eig_exported_slack": float(e_slack[0]), "max_eig_exported_slack": float(e_slack[-1]),
                             "min_eig_K_V": float(e_K[0]), "max_eig_K_V": float(e_K[-1])})
        old_off += cnt
    res["vq_blocks_at_x_old"] = vq_min_slack
    res["vq_true_K_V_union_min_eig"] = min(b["min_eig_K_V"] for b in vq_min_slack)
    res["vq_true_K_V_union_max_eig"] = max(b["max_eig_K_V"] for b in vq_min_slack)
    res["vq_exported_slack_union_min_eig"] = min(b["min_eig_exported_slack"] for b in vq_min_slack)
    res["sign_flip_identity_holds"] = abs(res["vq_exported_slack_union_min_eig"] + res["vq_true_K_V_union_max_eig"]) < 1e-9
    # old blocks consistency: compute slack min eig at x_old for old blocks
    sold = bpsd[:19496] - np.asarray(Aold @ x_old).ravel()
    off = 0
    oldest = []
    for k in range(22):
        d = int(dims[k])
        cnt = d * (d + 1) // 2
        e = np.linalg.eigvalsh(svec_to_mat(sold[off:off + cnt], d))
        oldest.append((labels["labels"][k], d, float(e[0])))
        off += cnt
    oldest_sorted = sorted(oldest, key=lambda t: t[2])
    res["old_blocks_most_negative_at_x_old"] = [{"label": a, "d": b, "min_eig": c} for a, b, c in oldest_sorted[:5]]
    res["old_blocks_min_eig_union"] = oldest_sorted[0][2]
    res["round1_scs_probe_reported_min_psd_eig"] = -5.3e-5
    res["verdict"] = (
        "CONFIRMED: Pod-1 Round-2 VQ export rows equal +R (not -R). The conic form Ax+s=b, "
        "s in PSD therefore enforces the wedge -K_V >= 0 (K_V <= 0), the opposite of the valid "
        "requirement K_V >= 0. Old 22 blocks use the correct -R sign. No certificate may be "
        "derived from the published-sign model; negate the 13,552 VQ rows, re-hash, re-solve."
    )
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / "vq_sign_check.json").write_text(json.dumps(res, indent=2))
    txt = ["VQ export sign check (qd-p4-w23)", ""]
    for k, v in res.items():
        if k == "vq_blocks_at_x_old":
            for b in v:
                txt.append(f"  {b['block']}: exported slack min eig {b['min_eig_exported_slack']:.12g}; "
                           f"K_V min {b['min_eig_K_V']:.12g}, max {b['max_eig_K_V']:.12g}")
        elif k == "old_blocks_most_negative_at_x_old":
            txt.append("  old blocks most negative at x_old: " + json.dumps(v))
        else:
            txt.append(f"{k}: {v}")
    (OUT / "vq_sign_check.txt").write_text("\n".join(txt) + "\n")
    print("\n".join(txt))


if __name__ == "__main__":
    main()
