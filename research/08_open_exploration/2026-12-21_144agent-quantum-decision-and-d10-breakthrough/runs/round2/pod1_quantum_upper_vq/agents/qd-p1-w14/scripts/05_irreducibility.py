#!/usr/bin/env python3
"""Round-2 qd-p1-w14: numerical irreducibility (simultaneous block decomposition) test
for the VQ blocks (and K control): generic Hermitian combinations M_a = sum_j r_{aj} H_j;
eigenbasis of M1; graph on eigenbasis indices with edge (i,k) if some M_a has nonzero
off-diagonal there; connected components = candidate invariant-block split.
A single component for several random seeds => commutant of the coefficient algebra is
scalars (no orthogonal common block decomposition beyond numerical noise).
"""
from __future__ import annotations
import json, time
from pathlib import Path
import numpy as np
from scipy import sparse as sp

HERE = Path(__file__).resolve().parent
AG = HERE.parent
MODEL = AG.parent.parent / "model"
OUT = AG / "outputs"
with open(MODEL / "VQ_psd_labels.json") as f:
    labels = json.load(f)["labels"]
dims = [int(x) for x in np.load(MODEL / "VQ_psd_dims.npy")]
Apsd = sp.load_npz(MODEL / "VQ_full_Apsd_rowmajor.npz").tocsr()
n = Apsd.shape[1]; SQ2 = np.sqrt(2.0)

def block_cols(r0, rc, d, s):
    Ablk = Apsd[r0:r0 + rc]
    ii, jj = np.triu_indices(d)
    mask = ii < s
    ii_u = ii[mask]; jj_u = jj[mask]
    Au = Ablk[mask].tocsc()
    cols = []
    for j in range(n):
        st, en = Au.indptr[j], Au.indptr[j + 1]
        cols.append((Au.indices[st:en], Au.data[st:en].astype(float)))
    return ii_u, jj_u, cols

def build_H(ii, jj, idx, vals, s):
    H = np.zeros((s, s), dtype=np.complex128)
    if idx.size == 0: return H
    a = ii[idx]; b = jj[idx]; v = vals
    m1 = b < s
    if np.any(m1):
        a1 = a[m1]; b1 = b[m1]; v1 = v[m1]
        diag = a1 == b1
        H[a1[diag], b1[diag]] += v1[diag]
        od = ~diag
        if np.any(od):
            vo = v1[od] / SQ2
            H[a1[od], b1[od]] += vo; H[b1[od], a1[od]] += vo
    m2 = ~m1
    if np.any(m2):
        a2 = a[m2]; b2 = b[m2] - s; v2 = v[m2] / SQ2
        H[a2, b2] += -1j * v2; H[b2, a2] += 1j * v2
    return H

def components(W, tol_rel=1e-8):
    s = W.shape[0]; sc = max(1.0, float(np.max(np.abs(W))))
    adj = np.abs(W) > tol_rel * sc
    np.fill_diagonal(adj, False)
    # BFS
    seen = np.zeros(s, bool); comps = []
    for i in range(s):
        if seen[i]: continue
        stack = [i]; seen[i] = True; comp = []
        while stack:
            v = stack.pop(); comp.append(v)
            for u in np.nonzero(adj[v])[0]:
                if not seen[u]: seen[u] = True; stack.append(u)
        comps.append(sorted(comp))
    return comps

res = {"blocks": {}, "method": "random Hermitian combos; eigenbasis of M1; adjacency graph of off-diagonals of M2..M5"}
r0 = 0
for lab, d in zip(labels, dims):
    rc = d * (d + 1) // 2
    Ablk = Apsd[r0:r0 + rc]; r0 += rc
    kind = lab.split(":")[0]
    if kind == "old":
        s = d // 2 if lab not in ("old:M2_triv", "old:M2_std") else d
        real = lab in ("old:M2_triv", "old:M2_std")
    else:
        s = d // 2; real = False
    if real:
        continue
    ii, jj, cols = block_cols(r0 - rc, rc, d, s)
    t0 = time.time()
    seeds_out = []
    for seed in (11, 23):
        rng = np.random.default_rng(1000 * seed + len(lab))
        R = rng.standard_normal((4, n))
        Ms = [np.zeros((s, s), dtype=np.complex128) for _ in range(4)]
        for j in range(n):
            idx, vals = cols[j]
            if idx.size == 0: continue
            H = build_H(ii, jj, idx, vals, s)
            for a in range(4):
                Ms[a] += R[a, j] * H
        Ms = [0.5 * (M + M.conj().T) for M in Ms]
        w, V = np.linalg.eigh(Ms[0])
        gaps = np.diff(w); scale = max(1.0, float(np.max(np.abs(w))))
        mingap = float(np.min(gaps) / scale) if gaps.size else 0.0
        # transformed M_a
        Ws = [V.conj().T @ M @ V for M in Ms[1:]]
        # combined offdiag magnitude
        off = np.sqrt(sum(np.abs(W) ** 2 for W in Ws))
        comps = components(off, tol_rel=1e-8)
        # robust: also with larger tolerance 1e-6
        comps6 = components(off, tol_rel=1e-6)
        seeds_out.append({"seed": seed, "min_eigengap_rel": mingap, "n_components_tol1e-8": len(comps),
                          "n_components_tol1e-6": len(comps6),
                          "offdiag_abs_min": float(np.min(off[off > 0]) / scale) if np.any(off > 0) else None,
                          "offdiag_abs_median": float(np.median(off) / scale)})
    res["blocks"][lab] = {"complex_size": int(s), "real_dim": int(d), "seeds": seeds_out,
                          "irreducible": bool(all(x["n_components_tol1e-8"] == 1 for x in seeds_out)),
                          "time_s": round(time.time() - t0, 1)}
    print(lab, res["blocks"][lab]["irreducible"], [{k: v for k, v in x.items() if k != "seed"} for x in seeds_out], f"{time.time()-t0:.1f}s", flush=True)

vq = {k: v for k, v in res["blocks"].items() if k.startswith("VQ:")}
res["vq_summary"] = {"n_blocks": len(vq), "irreducible_blocks": sum(1 for v in vq.values() if v["irreducible"]),
                     "all_irreducible": bool(all(v["irreducible"] for v in vq.values()))}
res["k_summary"] = {"n_blocks": sum(1 for k in res["blocks"] if k.startswith("clique_K:")),
                    "all_irreducible": bool(all(v["irreducible"] for k, v in res["blocks"].items() if k.startswith("clique_K:")))}
with open(OUT / "irreducibility.json", "w") as f:
    json.dump(res, f, indent=1)
print("summaries", res["vq_summary"], res["k_summary"])
