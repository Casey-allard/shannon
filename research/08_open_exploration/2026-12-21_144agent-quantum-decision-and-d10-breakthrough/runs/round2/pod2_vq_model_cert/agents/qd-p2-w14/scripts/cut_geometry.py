#!/usr/bin/env python3
"""Cut geometry of the most negative K_V mode at the round-1 SCS candidate:
block/family split, Cauchy-Schwarz 2x2 submatrix check, small principal
submatrices, and masked-family PSD minima."""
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
OUT = HERE.parent / "outputs"
ARR = OUT / "arrays"

orb, layout, funcs = V.build_context()
x = np.load(ARR / "x_full_scs.npy").astype(np.float64)
KV = np.load(ARR / "KV_full.npy")
eigvals = np.load(ARR / "eigvals_KV_full.npy")
Vneg = np.load(ARR / "eigvecs_KV_neg.npy")
v0 = Vneg[:, 0]
lam0 = float(eigvals[0])

# block-family split for each family mask: rebuild and return HH,HA,AA
parts = {}
for f in ("old", "X", "E", "T"):
    mask = {k: (k == f) for k in ("old", "X", "E", "T")}
    c = V.build_full_VQ(x, orb, layout, funcs, family_mask=mask)
    parts[f] = (0.5 * (c["HH"] + c["HH"].conj().T),
                 c["HA"], 0.5 * (c["AA"] + c["AA"].conj().T))

u, w = v0[:540], v0[540:]
split = {}
for f, (HH, HA, AA) in parts.items():
    split[f] = {
        "HH": float(np.vdot(u, HH @ u).real),
        "cross": float(2.0 * np.vdot(u, HA @ w).real),
        "AA": float(np.vdot(w, AA @ w).real),
    }
    split[f]["sum"] = split[f]["HH"] + split[f]["cross"] + split[f]["AA"]
print("mode0 block/family split:")
for f, s in split.items():
    print(f"  {f:4s} HH={s['HH']:+.8e} cross={s['cross']:+.8e} AA={s['AA']:+.8e} sum={s['sum']:+.8e}")
print("  sum all families", sum(s["sum"] for s in split.values()), "vs lambda", lam0)

comp = V.build_full_VQ(x, orb, layout, funcs)
HH, HA, AA = comp["HH"], comp["HA"], comp["AA"]
KVh = 0.5 * (KV + KV.conj().T)

# ---- 2x2 Cauchy-Schwarz principal submatrices between one H-word i, one V-word j
hh_diag = np.real(np.diag(HH))
aa_diag = np.real(np.diag(AA))
ratio = np.abs(HA) ** 2 / np.maximum(np.outer(hh_diag, aa_diag), 1e-300)
flat_idx = np.argsort(ratio.ravel())[::-1][:12]
cs = []
for flat in flat_idx:
    i, j = divmod(int(flat), 540)
    det = float(hh_diag[i] * aa_diag[j] - abs(HA[i, j]) ** 2)
    cs.append({"i": i, "j": j, "ratio": float(ratio[i, j]), "det2x2": det,
               "HH_ii": float(hh_diag[i]), "AA_jj": float(aa_diag[j]),
               "absHA_ij": float(abs(HA[i, j]))})
print("max 2x2 CS ratio", cs[0]["ratio"], "det", cs[0]["det2x2"], "i,j", cs[0]["i"], cs[0]["j"])
for z in cs[:6]:
    print("  CS", z)

# word labels
def word_label(k):
    if k == 0:
        return "1"
    kk = k - 1
    return f"A[{kk // 49},{kk % 49}:{divmod(kk % 49, 7)}]"

# top eigenvector components
absv = np.abs(v0)
top_idx = np.argsort(absv)[::-1][:20]
print("top |v0| components:")
for i in top_idx:
    lab = ("H:" + word_label(i)) if i < 540 else ("V:" + word_label(i - 540))
    print(f"  idx {i:4d} {lab:26s} |v|={absv[i]:.6f} phase={np.angle(v0[i]):+.3f}")

# top eigenvector block split
hh0 = float(np.vdot(u, HH @ u).real)
cr0 = float(2 * np.vdot(u, HA @ w).real)
aa0 = float(np.vdot(w, AA @ w).real)
print("sub-block diagonal min eig HH", float(np.linalg.eigvalsh(HH)[0]), "AA", float(np.linalg.eigvalsh(AA)[0]))

# smallest principal submatrices chosen greedily from largest eigenvector entries
sel = list(top_idx)
princ = []
for k in (2, 3, 4, 6, 8, 12, 20):
    inds = sel[:k]
    sub = KVh[np.ix_(inds, inds)]
    ev = np.linalg.eigvalsh(sub)
    princ.append({"k": k, "indices": [int(z) for z in inds],
                  "min_eig": float(ev[0]), "max_eig": float(ev[-1])})
    print(f"principal top-{k} min eig {ev[0]:.6e}")
# 2x2 principal submatrix chosen by largest |v_i v_j| product across all pairs
# (find best size-2 principal compression of the negative direction)
absv_sorted = np.argsort(absv)[::-1]
best2 = None
for a in range(30):
    for b in range(a + 1, 30):
        i, j = int(absv_sorted[a]), int(absv_sorted[b])
        sub = KVh[np.ix_([i, j], [i, j])]
        e = float(np.linalg.eigvalsh(sub)[0])
        if best2 is None or e < best2[0]:
            best2 = (e, i, j, sub)
print("best 2x2 principal among top-30 eigenvector components: min eig", best2[0], "idx", best2[1:3])

# ---- family masking PSD spectra ----
mask_results = {}
for name, mask in [
    ("full", None),
    ("no_T", {"T": False}),
    ("no_E", {"E": False}),
    ("no_X", {"X": False}),
    ("old_only", {"X": False, "E": False, "T": False}),
]:
    c = V.build_full_VQ(x, orb, layout, funcs, family_mask=mask)
    K = 0.5 * (c["KV"] + c["KV"].conj().T)
    ev = np.linalg.eigvalsh(K)
    mask_results[name] = {"min_eig": float(ev[0]), "n_neg": int((ev < -1e-9).sum()),
                         "smallest4": [float(z) for z in ev[:4]]}
    print(f"mask {name:8s} min eig {ev[0]:+.6e} nneg {int((ev<-1e-9).sum())}")

out = {"lambda_min_full": lam0, "mode0_block_family_split": split,
       "HH_min_eig": float(np.linalg.eigvalsh(HH)[0]),
       "AA_min_eig": float(np.linalg.eigvalsh(AA)[0]),
       "top_cs_2x2": cs,
       "top_eigenvector_components": [
           {"index": int(i), "label": (("H:" + word_label(i)) if i < 540 else ("V:" + word_label(i - 540))),
            "abs": float(absv[i]), "phase": float(np.angle(v0[i]))} for i in top_idx],
       "principal_submatrices_top_components": princ,
       "best_2x2_principal_top30": {"min_eig": best2[0], "indices": [int(best2[1]), int(best2[2])]},
       "family_masking_min_eigs": mask_results}
with open(OUT / "cut_geometry.json", "w") as fh:
    json.dump(out, fh, indent=2)
print("saved cut_geometry.json")
