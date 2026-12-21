#!/usr/bin/env python3
"""qd-p4-w08 sign audit of VQ model export: checks whether current model's VQ rows
are -R_k (correct conic A=-R) by comparing block 0 with round-1 R0."""
import hashlib, json
from pathlib import Path
import numpy as np, scipy.sparse as sp
ROOT=Path(".").resolve()
CAMP=ROOT/"research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough"
M=CAMP/"runs/round2/pod1_quantum_upper_vq/model"
P1=CAMP/"runs/round1/pod1_quantum_upper/agents/qd-pod1/outputs"
R0=sp.csr_matrix(np.load(P1/"vq_blocks.npz")["R0"].astype(np.float64))
rows=sp.load_npz(M/"VQ_full_Apsd_rowmajor.npz").tocsr()[19496:19496+3570]
Dp=(rows-R0).tocsr(); Dm=(rows+R0).tocsr()
def sha(p):
    with open(p,"rb") as f: return hashlib.sha256(f.read()).hexdigest()
out={"block0_vs_plus_R0_maxdiff": float(np.max(np.abs(Dp.data))) if Dp.nnz else 0.0,
     "block0_vs_minus_R0_maxdiff": float(np.max(np.abs(Dm.data))) if Dm.nnz else 0.0,
     "interpretation":"VQ rows = -R_k (correct A=-R) iff minus-diff is zero",
     "sha256_prefixes":{"full_rowmajor":sha(M/"VQ_full_Apsd_rowmajor.npz")[:16],
                        "full_colmajor":sha(M/"VQ_full_Apsd_colmajor.npz")[:16],
                        "red_colmajor":sha(M/"VQ_red4208_Apsd_colmajor.npz")[:16]}}
print(json.dumps(out,indent=1))
