#!/usr/bin/env python3
"""Rebuild full 1080x1080 K_V at the round-1 SCS candidate, verify against
the published reduced blocks, and save spectrum/eigenvectors."""
from __future__ import annotations
import json
import sys
import time
from pathlib import Path

import numpy as np
import scipy.sparse as sp

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import vq_full as V  # noqa: E402

ROOT = Path("/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon")
CAMPAIGN = (ROOT / "research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough")
P1_OUT = CAMPAIGN / "runs/round1/pod1_quantum_upper/agents/qd-pod1/outputs"
R2_MODEL = CAMPAIGN / "runs/round2/pod1_quantum_upper_vq/model"
OUT = HERE.parent / "outputs"
ARR = OUT / "arrays"
ARR.mkdir(parents=True, exist_ok=True)

t0 = time.time()
orb, layout, funcs = V.build_context()
print(f"context built {time.time()-t0:.1f}s npar={layout['npar']}", flush=True)

# load round-1 SCS candidate reduced x and exact reduction map
rm = np.load(P1_OUT / "reduction_map.npz")
T = sp.csc_matrix((rm["T_data"], rm["T_indices"], rm["T_indptr"]), shape=tuple(rm["T_shape"]))
xr = np.load(P1_OUT / "scs_probe_x.npz")["x"]
x = np.asarray(T @ xr).ravel().astype(np.float64)
print("x_full shape", x.shape, "x_red", xr.shape, "p", x[0], flush=True)
np.save(ARR / "x_full_scs.npy", x)

comp = V.build_full_VQ(x, orb, layout, funcs)
KV = comp["KV"]
K0 = comp["K0"]
herm = float(np.max(np.abs(KV - KV.conj().T)))
herm0 = float(np.max(np.abs(K0 - K0.conj().T)))
KVh = 0.5 * (KV + KV.conj().T)
K0h = 0.5 * (K0 + K0.conj().T)
ev, Vv = np.linalg.eigh(KVh)
ev0, V0v = np.linalg.eigh(K0h)
neg = ev < -1e-9
neg0 = ev0 < -1e-9
print(f"KV herm err {herm:.2e} min eig {ev[0]:.16g} max eig {ev[-1]:.6g} "
      f"n_neg<-1e-9 {int(neg.sum())}", flush=True)
print(f"K0 herm err {herm0:.2e} min eig {ev0[0]:.16g} max eig {ev0[-1]:.6g} "
      f"n_neg<-1e-9 {int(neg0.sum())}", flush=True)
print("KV negative eigenvalues:", [float(z) for z in ev[neg]], flush=True)
print("K0 smallest eigenvalues:", [float(z) for z in ev0[:6]], flush=True)

np.save(ARR / "KV_full.npy", KVh.astype(np.complex128))
np.save(ARR / "K0_full.npy", K0h.astype(np.complex128))
np.save(ARR / "eigvals_KV_full.npy", ev)
np.save(ARR / "eigvecs_KV_neg.npy", Vv[:, neg])
np.save(ARR / "eigvals_K0_full.npy", ev0)

# ---- cross-check against Pod1 exported reduced VQ blocks -------------------
blk_meta = json.loads((R2_MODEL / "VQ_blocks_meta.json").read_text())
Rz = np.load(R2_MODEL / "VQ_blocks_rowmajor.npz")
names = ["A1_triv", "A1_std", "A2_triv", "A2_std", "B1_triv", "B1_std",
         "B2_triv", "B2_std", "E_triv", "E_std"]
# group metadata copies for sectors, from CL.build_group_bases(m)
groups = V.CL.build_group_bases(11)
copies = [int(g["dimrho"]) * (1 if g["sector"] == "triv" else 9) for g in groups]


def svec_to_sym(v, n):
    M = np.zeros((n, n), dtype=float)
    r = 0
    for i in range(n):
        for j in range(i, n):
            val = v[r] / np.sqrt(2.0) if i != j else v[r]
            M[i, j] = val
            M[j, i] = val
            r += 1
    assert r == len(v)
    return M


red_info = []
red_eigs_complex_all = []
red_neg_modes = []
for k in range(10):
    Rk = Rz[f"R{k}"].astype(np.float64)
    b = blk_meta["blocks"][k]["b"]
    nreal = blk_meta["blocks"][k]["nreal"]
    v = Rk @ x
    Mat = svec_to_sym(v, nreal)
    evr, Vr = np.linalg.eigh(Mat)
    # realified complex block: every eigenvalue appears twice
    pair_err = float(np.max(np.abs(evr[0::2] - evr[1::2])))
    ec = evr[0::2]  # complex 2b x 2b block eigenvalues
    red_eigs_complex_all.extend(list(ec) * copies[k])
    negr = evr < -1e-9
    red_info.append({
        "k": k, "name": names[k], "b": b, "nreal": nreal,
        "copies": copies[k], "pair_err": pair_err,
        "min_eig_realified": float(evr[0]),
        "n_neg_realified": int(negr.sum()),
        "neg_eigs_realified": [float(z) for z in evr[negr]],
        "neg_eigs_complex": [float(z) for z in ec[ec < -1e-9]],
    })
    for idx in np.where(negr)[0]:
        red_neg_modes.append({"k": k, "name": names[k], "b": b, "nreal": nreal,
                              "eig": float(evr[idx]), "vec": Vr[:, idx]})
    print(f"  reduced {names[k]:8s} b={b:2d} nreal={nreal:2d} copies={copies[k]:2d} "
          f"pair_err={pair_err:.2e} min={evr[0]:.12g} nneg={int(negr.sum())}", flush=True)

pred = np.sort(np.array(red_eigs_complex_all))
diff = pred - ev
print(f"full vs reduced-complex spectrum: max|diff|={np.max(np.abs(diff)):.3e} "
      f"len={len(pred)}/{len(ev)}", flush=True)

# save reduced negative info + vectors
np.savez_compressed(ARR / "VQ_reduced_eigs.npz",
                    names=np.array(names),
                    copies=np.array(copies),
                    neg_eigs_realified=np.array([z for zi in red_info for z in zi["neg_eigs_realified"]]),
                    )
with open(OUT / "spectrum_summary.json", "w") as fh:
    json.dump({
        "x_full_shape": list(x.shape),
        "p_scs": float(x[0]),
        "KV_shape": list(KVh.shape),
        "KV_hermiticity_err": herm,
        "KV_min_eig": float(ev[0]),
        "KV_max_eig": float(ev[-1]),
        "KV_n_neg_1e-9": int(neg.sum()),
        "KV_negative_eigs": [float(z) for z in ev[neg]],
        "K0_hermiticity_err": herm0,
        "K0_min_eig": float(ev0[0]),
        "K0_n_neg_1e-9": int(neg0.sum()),
        "K0_smallest6": [float(z) for z in ev0[:6]],
        "reduced_blocks": red_info,
        "full_vs_reduced_spectrum_max_abs_diff": float(np.max(np.abs(diff))),
        "elapsed_sec": time.time() - t0,
    }, fh, indent=2)
print(f"done {time.time()-t0:.1f}s", flush=True)
