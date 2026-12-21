#!/usr/bin/env python3
"""Inspect the clean linear cutting inequalities from reduced K_V eigenmodes:
family decomposition, dominant new-moment parameters, and reduced block
eigenvectors (group-basis coordinates)."""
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

with open(OUT / "family_projection.json") as fh:
    fp = json.load(fh)
with np.load(ARR / "inequality_gradients.npz") as z:
    gkeys = z.files
    gs = {k: z[k] for k in gkeys}
x = np.load(ARR / "x_full_scs.npy").astype(np.float64)
fams = {"old": (0, 392), "X": (392, 412), "E": (412, 1875), "T": (1875, 4957)}

# map gkeys to modes order in fp["reduced_modes"]
glist = list(gs.values())
modes = fp["reduced_modes"]
print("n gradient vectors", len(glist), "n modes", len(modes))
# identify top mode: eig closest to -0.0426223
imax = int(np.argmin([m["eig"] for m in modes]))
g0 = glist[imax]
m0 = modes[imax]
print("top mode", imax, m0["name"], m0["eig"], "g.x", float(g0 @ x))

# per-parameter contributions and coefficients
contrib = g0 * x
byfam = {}
for f, (a, b) in fams.items():
    idx = np.arange(a, b)
    c = contrib[idx]
    coef = g0[idx]
    order_c = idx[np.argsort(np.abs(c))[::-1]]
    order_g = idx[np.argsort(np.abs(coef))[::-1]]
    byfam[f] = {
        "sum_contrib": float(c.sum()),
        "sum_abs_contrib": float(np.abs(c).sum()),
        "max_abs_coeff": float(np.max(np.abs(coef))) if len(coef) else 0.0,
        "top_abs_coeff": [{"p": int(p), "coef": float(g0[p]), "x": float(x[p]),
                           "contrib": float(g0[p] * x[p])} for p in order_g[:12]],
        "top_abs_contrib": [{"p": int(p), "coef": float(g0[p]), "x": float(x[p]),
                             "contrib": float(g0[p] * x[p])} for p in order_c[:12]],
    }
    print(f"\nfamily {f}: sum contrib {c.sum():+.8e} sum|c| {np.abs(c).sum():.3e}")
    for z in byfam[f]["top_abs_contrib"][:8]:
        print(f"   p={z['p']:4d} coef={z['coef']:+.4e} x={z['x']:+.4e} contrib={z['contrib']:+.4e}")
    # how concentrated is the negative/positive contribution?
    allc = np.sort(c)
    print("   most negative contribs:", [float(z) for z in allc[:5]],
          " top positive:", [float(z) for z in allc[-3:]])

# complex reduced block eigenvectors for A1_triv top mode, in the group-basis Q columns
orb, layout, funcs = V.build_context()
groups = V.CL.build_group_bases(11)
# reconstruct A1_triv block directly from full K_V and group basis Q
KV = np.load(ARR / "KV_full.npy")
g = groups[0]  # A1_triv
Q = g["Q"]  # (540, b=21)
b = g["b"]
# doubled basis blockdiag(Q,Q): 1080 x 42
Q2 = np.zeros((1080, 2 * b), dtype=complex)
Q2[:540, :b] = Q
Q2[540:, b:] = Q
B = Q2.conj().T @ KV @ Q2
ev, Z = np.linalg.eigh(0.5 * (B + B.conj().T))
print("\nA1_triv reduced complex block size", B.shape, "min eig", ev[0], "smallest 4", ev[:4])
z = Z[:, 0]
zH, zV = z[:b], z[b:]
print("zH sorted abs:", np.round(np.sort(np.abs(zH))[::-1], 5))
print("zV sorted abs:", np.round(np.sort(np.abs(zV))[::-1], 5))
print("phase pattern zH (deg):", np.round(np.angle(zH) * 180 / np.pi, 1))
print("phase pattern zV (deg):", np.round(np.angle(zV) * 180 / np.pi, 1))
# map Q columns to word content: for each basis column list largest entries
# Q is (540,b); rows 0=word1; 1+msg*49+vert
Qb = np.abs(Q)
for j in range(b):
    top = np.argsort(Qb[:, j])[::-1][:4]
    nz = [(int(i), round(float(Q[i, j].real), 4)) for i in top if Qb[i, j] > 1e-8]
    print(f" Qcol {j:2d}: norm={np.linalg.norm(Q[:,j]):.4f} top={nz}")

# Which reduced blocks / modes are truly "purely new" (old contribution exactly zero)?
print("\nSummary over 11 unique modes:")
summary = []
for i, (mt, gv) in enumerate(zip(modes, glist)):
    cf = {f: float(gv[a:b] @ x[a:b]) for f, (a, b) in fams.items()}
    summary.append({"i": i, "name": mt["name"], "eig": mt["eig"],
                    "g_x": float(gv @ x), "family_contrib": cf,
                    "family_norm": {f: float(np.linalg.norm(gv[a:b])) for f, (a, b) in fams.items()}})
    print(f" {i:2d} {mt['name']:8s} eig={mt['eig']:+.6e} old={cf['old']:+.3e} X={cf['X']:+.3e} E={cf['E']:+.3e} T={cf['T']:+.3e}")

res = {"top_mode_index": imax, "top_mode": m0, "top_mode_family_details": byfam,
       "A1_triv_complex_block_min_eig": float(ev[0]),
       "A1_triv_complex_smallest4": [float(e) for e in ev[:4]],
       "A1_triv_top_eigvec": {"zH": [[float(z.real), float(z.imag)] for z in zH], "zV": [[float(z.real), float(z.imag)] for z in zV]},
       "all_unique_modes_summary": summary}
with open(OUT / "minimal_cut.json", "w") as fh:
    json.dump(res, fh, indent=2)
print("saved minimal_cut.json")
