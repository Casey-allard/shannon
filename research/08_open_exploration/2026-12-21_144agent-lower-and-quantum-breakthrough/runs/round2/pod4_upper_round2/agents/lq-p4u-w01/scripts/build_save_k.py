#!/usr/bin/env python3
"""Build the Round-1 w06/w05 K-lift SDP data for m=11 and save raw arrays (read-only imports)."""
from __future__ import annotations
import json, os, sys, time
from pathlib import Path
import numpy as np
import scipy.sparse as sp

HERE = Path(__file__).resolve().parent
R2 = HERE.parent
OUT = R2 / "outputs"
OUT.mkdir(exist_ok=True)
ROOT = None
for p in [HERE] + list(HERE.parents):
    if (p / "research" / "08_open_exploration").is_dir():
        ROOT = p
        break
assert ROOT is not None
W05 = ROOT / "research" / "08_open_exploration" / "2026-12-21_144agent-lower-and-quantum-breakthrough" / "runs" / "round1" / "pod4_quantum_alpha" / "upper" / "agents" / "lq-p4u-w05"
sys.path.insert(0, str(W05))
import clique_data as cd  # noqa: E402

t0 = time.time()
m = 11
data, aux = cd.build_clique_data(m, "K", verbose=True)
layout = aux["layout"]
orb = aux["orb"]
build_time = time.time() - t0

meta = {
    "source": "Round-1 w05/clique_data.build_clique_data(11,'K') built from w06/clique_localizers.py",
    "m": m,
    "n": int(data.n),
    "nold": int(layout["nold"]),
    "nX": int(layout["nX"]),
    "nE_real": int(layout["nE_real"]),
    "nT_real": int(layout["nT_real"]),
    "offset_X": int(layout["offset_X"]),
    "offset_E": int(layout["offset_E"]),
    "offset_T": int(layout["offset_T"]),
    "p_idx": int(data.p_idx),
    "eq_shape": list(data.eq_rows.shape),
    "ineq_shape": list(data.ineq_rows.shape),
    "block_names": [b.name for b in data.blocks],
    "block_sizes": [int(b.size) for b in data.blocks],
    "block_nnz": [int(b.coef_svec.nnz) for b in data.blocks],
    "build_time_s": build_time,
}
(OUT / "K_m11_raw_meta.json").write_text(json.dumps(meta, indent=1))

# save dense small matrices
np.savez_compressed(
    OUT / "K_m11_raw_small.npz",
    eq_rows=data.eq_rows,
    eq_rhs=data.eq_rhs,
    ineq_rows=data.ineq_rows,
    ineq_rhs=data.ineq_rhs,
    p_idx=np.array(data.p_idx),
    q_max_p=data.q_max_p,
)
# save blocks as npz (const_svec + CSR pieces)
blk_npz = {}
for b in data.blocks:
    key = b.name.replace(":", "__").replace("/", "_")
    blk_npz[key + "__const"] = b.const_svec
    C = b.coef_svec.tocsr()
    blk_npz[key + "__data"] = C.data
    blk_npz[key + "__indices"] = C.indices
    blk_npz[key + "__indptr"] = C.indptr
np.savez_compressed(OUT / "K_m11_blocks.npz", **blk_npz)

# save orbit arrays needed for equality-row construction
np.savez_compressed(
    OUT / "K_m11_orbits.npz",
    orbX=orb["orbX"],
    orbTE=orb["orbTE"],
    e_zero=orb["e_zero"],
    t_zero=orb["t_zero"],
    swap=orb["swap"],
    rep_s=orb["rep_s"],
    rep_t=orb["rep_t"],
    msg=orb["msg"],
    vert=orb["vert"],
    counts=orb["counts"],
    nte=np.array(orb["nte"]),
)
(OUT / "K_m11_orbX_key.json").write_text(json.dumps(orb["orbX_key"]))
print("SAVED raw K data, build_time", build_time, "total", time.time() - t0)
