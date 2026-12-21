#!/usr/bin/env python3
"""Project negative K_V eigenmodes onto parameter families old/X/E/T and
extract clean linear cutting inequalities g.x >= 0 with g.x_scs = lambda < 0."""
from __future__ import annotations
import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import vq_full as V  # noqa: E402

ROOT = Path("/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon")
CAMPAIGN = (ROOT / "research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough")
R2_MODEL = CAMPAIGN / "runs/round2/pod1_quantum_upper_vq/model"
OUT = HERE.parent / "outputs"
ARR = OUT / "arrays"

orb, layout, funcs = V.build_context()
x = np.load(ARR / "x_full_scs.npy").astype(np.float64)
nold = layout["nold"]
offX, offE, offT = layout["offset_X"], layout["offset_E"], layout["offset_T"]
nX, nE, nT = layout["nX"], layout["nE_real"], layout["nT_real"]
fams = {"old": (0, nold), "X": (offX, offX + nX),
        "E": (offE, offE + nE), "T": (offT, offT + nT)}
print({k: v for k, v in fams.items()}, "npar", layout["npar"])

# family-only K_V matrices (linearity of K_V in x)
Kpart = {}
for f in ("old", "X", "E", "T"):
    mask = {k: (k == f) for k in ("old", "X", "E", "T")}
    Kf = V.build_full_VQ(x, orb, layout, funcs, family_mask=mask)["KV"]
    Kpart[f] = 0.5 * (Kf + Kf.conj().T)
    print("built Kpart", f, flush=True)

eigvals = np.load(ARR / "eigvals_KV_full.npy")
Vneg = np.load(ARR / "eigvecs_KV_neg.npy")  # 1080 x 14 complex
KV = np.load(ARR / "KV_full.npy")
nneg = Vneg.shape[1]
print("nneg", nneg)

full_modes = []
for j in range(nneg):
    v = Vneg[:, j]
    lam = float(np.vdot(v, KV @ v).real)
    u = v[:540]
    w = v[540:]
    HH = np.load(ARR / "KV_full.npy")  # not needed; recompute blocks for u/w contributions
    # quadratic-form block split using v directly:
    # HH block: v[:540]^* HH v[:540], etc. build once from comp
    full_modes.append({"j": j, "eig": float(eigvals[np.where(eigvals < -1e-9)[0][j]]),
                       "rayleigh": lam})
# compute block split & family scalar contributions
comp = V.build_full_VQ(x, orb, layout, funcs)
HH, HA, AA = comp["HH"], comp["HA"], comp["AA"]
full_modes = []
for j in range(nneg):
    v = Vneg[:, j]
    u, w = v[:540], v[540:]
    hh = float(np.vdot(u, HH @ u).real)
    cr = float(2.0 * np.vdot(u, HA @ w).real)
    aa = float(np.vdot(w, AA @ w).real)
    cf = {}
    for f in ("old", "X", "E", "T"):
        cf[f] = float(np.vdot(v, Kpart[f] @ v).real)
    lam = float(np.vdot(v, KV @ v).real)
    rec = {"j": j, "eig": float(eigvals[np.where(eigvals < -1e-9)[0][j]]),
           "rayleigh": lam, "block_HH": hh, "block_cross_2Re": cr,
           "block_AA": aa, "sum_blocks": hh + cr + aa,
           "family_scalar": cf,
           "family_sum": sum(cf.values()),
           "norm_u": float(np.linalg.norm(u)), "norm_w": float(np.linalg.norm(w))}
    full_modes.append(rec)
    print(f"mode{j:2d} lam={lam:.8e} blocks HH={hh:.4e} cross={cr:.4e} AA={aa:.4e} | "
          f"fam old={cf['old']:.4e} X={cf['X']:.4e} E={cf['E']:.4e} T={cf['T']:.4e} "
          f"sum={sum(cf.values()):.8e}", flush=True)

# ---- reduced-block linear inequality gradients g (full 4957 variables) ----
blk_meta = json.loads((R2_MODEL / "VQ_blocks_meta.json").read_text())
# use the already-valid local copy of exported blocks via round1 vq_blocks (identical hash)
with np.load(CAMPAIGN / "runs/round1/pod1_quantum_upper/agents/qd-pod1/outputs/vq_blocks.npz") as Rz:
    Rks = [Rz[f"R{k}"].astype(np.float64) for k in range(10)]
names = ["A1_triv", "A1_std", "A2_triv", "A2_std", "B1_triv", "B1_std",
         "B2_triv", "B2_std", "E_triv", "E_std"]
groups = V.CL.build_group_bases(11)
copies = [int(g["dimrho"]) * (1 if g["sector"] == "triv" else 9) for g in groups]


def svec_to_sym(v, n):
    M = np.zeros((n, n))
    r = 0
    for i in range(n):
        for j in range(i, n):
            val = v[r] / np.sqrt(2.0) if i != j else v[r]
            M[i, j] = val
            M[j, i] = val
            r += 1
    return M


def dual_svec(w):
    n = len(w)
    h = np.zeros(n * (n + 1) // 2)
    r = 0
    for i in range(n):
        for j in range(i, n):
            h[r] = w[i] * w[j] * (np.sqrt(2.0) if i != j else 1.0)
            r += 1
    return h


red_modes = []
for k in range(10):
    Rk = Rks[k]
    b = blk_meta["blocks"][k]["b"]
    nreal = blk_meta["blocks"][k]["nreal"]
    v = Rk @ x
    Mat = svec_to_sym(v, nreal)
    evr, Vr = np.linalg.eigh(Mat)
    negidx = np.where(evr < -1e-9)[0]
    kept = []
    for idx in negidx:
        w = Vr[:, idx]
        h = dual_svec(w)
        g = Rk.T @ h
        val = float(g @ x)
        # dedupe against kept of same block: same quadratic form -> g nearly equal
        dup = None
        for kk in kept:
            if np.linalg.norm(g - kk["g"]) <= 1e-8 * max(1.0, np.linalg.norm(g)):
                dup = kk
                break
        if dup is not None:
            continue
        gf = {}
        gcontr = {}
        for f, (a, bnd) in fams.items():
            gf[f] = float(np.linalg.norm(g[a:bnd]))
            gcontr[f] = float(g[a:bnd] @ x[a:bnd])
        rec = {"k": k, "name": names[k], "b": b, "nreal": nreal,
               "copies": copies[k], "eig": float(evr[idx]),
               "g_dot_x": val, "g_norm": float(np.linalg.norm(g)),
               "g_norm_by_family": gf,
               "g_dot_x_by_family": gcontr,
               "g": g}
        kept.append(rec)
        red_modes.append(rec)
        print(f"red {names[k]:8s} eig={evr[idx]:.10e} g.x={val:.10e} | "
              f"g.x fam old={gcontr['old']:.4e} X={gcontr['X']:.4e} "
              f"E={gcontr['E']:.4e} T={gcontr['T']:.4e} | "
              f"||g|| old={gf['old']:.3e} X={gf['X']:.3e} E={gf['E']:.3e} T={gf['T']:.3e}", flush=True)

# save gradients
gkeys = []
gmat = []
meta = []
for i, m in enumerate(red_modes):
    gkeys.append(f"g_{i}_{m['name']}_{m['eig']:.6e}")
    gmat.append(m["g"])
    meta.append({kk: vv for kk, vv in m.items() if kk != "g"})
np.savez_compressed(ARR / "inequality_gradients.npz", **{k: g for k, g in zip(gkeys, gmat)})
with open(OUT / "family_projection.json", "w") as fh:
    json.dump({"n_full_negative": nneg, "full_modes": full_modes,
               "n_unique_reduced_modes": len(red_modes),
               "reduced_modes": meta,
               "family_slices": {k: list(v) for k, v in fams.items()}}, fh, indent=2)
print("saved", len(red_modes), "unique reduced modes")
