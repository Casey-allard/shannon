#!/opt/homebrew/opt/python@3.15/bin/python3
"""Audit of the corrected-sign SCS diagnostic (primal/dual cone margins, bounds)."""
from pathlib import Path
import json
import numpy as np
import scipy.sparse as sp

ROOT = None
for a in Path(__file__).resolve().parents:
    if (a / "research" / "08_open_exploration").exists():
        ROOT = a; break
CR = ROOT / "research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough"
MODEL = CR / "runs/round2/pod1_quantum_upper_vq/model"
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
    bpsd = np.load(MODEL / "VQ_full_bpsd.npy"); bineq = np.load(MODEL / "VQ_full_bineq.npy")
    dims = np.load(MODEL / "VQ_psd_dims.npy").astype(int)
    labels = json.loads((MODEL / "VQ_psd_labels.json").read_text())["labels"]
    A = sp.vstack([Aeq, Aineq, Apsd]).tocsr()
    b = np.concatenate([np.zeros(Aeq.shape[0]), bineq, bpsd])
    z = np.load(OUT / "scs_corrected_xy.npz"); x = z["x"]; y = z["y"]
    naug, nineq = Aeq.shape[0], Aineq.shape[0]
    # primal slacks
    s = b - A @ x
    eq_res = float(np.max(np.abs(s[:naug])))
    ineq_min = float(np.min(s[naug:naug + nineq]))
    # per PSD block min eigenvalue
    pmin = 1e9; plist = {}
    pos = naug + nineq; ypos = pos
    dmin = 1e9; dlist = {}
    yineq_min = float(np.min(y[naug:naug + nineq]))
    for k, d in enumerate(dims):
        cnt = d * (d + 1) // 2
        evp = float(np.linalg.eigvalsh(svec_to_mat(s[pos:pos + cnt], d))[0])
        evd = float(np.linalg.eigvalsh(svec_to_mat(y[ypos:ypos + cnt], d))[0])
        plist[labels[k]] = evp; dlist[labels[k]] = evd
        pmin = min(pmin, evp); dmin = min(dmin, evd)
        pos += cnt; ypos += cnt
    r = A.T @ y - np.eye(1, 4957, 0).ravel()
    rec = {"x_source": "outputs/scs_corrected_xy.npz", "p": float(x[0]),
           "theta_cap_1_over_49": 1.0 / 49.0,
           "primal": {"eq_max_resid": eq_res, "ineq_min_slack": ineq_min,
                      "psd_min_eig": pmin, "psd_block_min_eigs": plist},
           "dual": {"y_ineq_min": yineq_min, "psd_min_eig": dmin, "psd_block_min_eigs": dlist,
                    "stationarity_linf": float(np.max(np.abs(r))),
                    "bTy": float(b @ y), "bTy_minus_1": float(b @ y - 1.0)},
           "verdict": "SCS inaccurate/time-limited; p ~ 1/49 and dual bound ~0.02067>0. No Farkas exclusion on the corrected valid VQ model; these are diagnostics only, not certificates."}
    (OUT / "corrected_scs_summary.json").write_text(json.dumps(rec, indent=1))
    print(json.dumps({k: rec[k] for k in ["p", "theta_cap_1_over_49", "verdict"]}, indent=1))
    print("primal min eq/ineq/psd:", eq_res, ineq_min, pmin, "dual min ineq/psd/stat/bTy:", yineq_min, dmin, rec["dual"]["stationarity_linf"], rec["dual"]["bTy"])


if __name__ == "__main__":
    main()
