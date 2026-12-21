#!/opt/homebrew/opt/python@3.15/bin/python3
"""Diagnostic SCS on the CORRECTED-sign Pod1 VQ model (VQ rows = -R, i.e. slack = +K_V(x)).
Returns primal/dual vectors for follow-up dual-Farkas repair. Diagnostic only."""
from pathlib import Path
import json, sys, time
import numpy as np
import scipy.sparse as sp

ROOT = None
for a in Path(__file__).resolve().parents:
    if (a / "research" / "08_open_exploration").exists():
        ROOT = a; break
assert ROOT is not None
CR = ROOT / "research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough"
MODEL = CR / "runs/round2/pod1_quantum_upper_vq/model"
HERE = Path(__file__).resolve().parents[1]
OUT = HERE / "outputs"
OUT.mkdir(parents=True, exist_ok=True)


def main():
    maxit = int(sys.argv[1]) if len(sys.argv) > 1 else 4000
    tl = float(sys.argv[2]) if len(sys.argv) > 2 else 120.0
    Aeq = sp.load_npz(MODEL / "VQ_full_Aeq749.npz").tocsr()
    Aineq = sp.load_npz(MODEL / "VQ_full_Aineq44.npz").tocsr()
    Apsd = sp.load_npz(MODEL / "VQ_full_Apsd_rowmajor.npz").tocsr()
    bpsd = np.load(MODEL / "VQ_full_bpsd.npy")
    bineq = np.load(MODEL / "VQ_full_bineq.npy")
    q = np.load(MODEL / "VQ_full_q.npy")
    dims = np.load(MODEL / "VQ_psd_dims.npy").astype(int).tolist()
    A = sp.vstack([Aeq, Aineq, Apsd]).tocsc()
    b = np.concatenate([np.zeros(Aeq.shape[0]), bineq, bpsd])
    cones = {"z": int(Aeq.shape[0]), "l": int(Aineq.shape[0]), "s": dims}
    import scs
    t0 = time.time()
    sol = scs.solve({"A": A, "b": b, "c": q}, cones, verbose=True, max_iters=maxit,
                    eps_abs=1e-5, eps_rel=1e-5, time_limit_secs=tl)
    el = time.time() - t0
    info = sol["info"]; x = sol["x"]; y = sol["y"]
    rec = {"solver": "SCS", "version": scs.__version__, "diagnostic_only": True,
           "model": "corrected-sign Pod1 VQ canonical749 (current hashes)",
           "elapsed_s": el, "status": info["status"], "iters": info["iter"],
           "pobj": info.get("pobj"), "dobj": info.get("dobj"),
           "pres": info.get("res_pri"), "dres": info.get("res_dual")}
    if x is not None:
        rec["p"] = float(x[0]); rec["bTy"] = float(b @ y)
        r = A.T @ y - np.array(q, dtype=float) * (-1)  # c = q = -e0; A^T y + c = 0 => A^T y = e0
        rec["dual_stationarity_linf"] = float(np.max(np.abs(r)))
    np.savez_compressed(OUT / "scs_corrected_xy.npz", x=x, y=y)
    (OUT / "scs_corrected.json").write_text(json.dumps(rec, indent=1))
    print("SCS corrected done", rec, flush=True)


if __name__ == "__main__":
    main()
