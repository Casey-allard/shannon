#!/usr/bin/env python3
"""Direct numerical documentation of the VQ sign erratum.

For any x, let svec(K_V(x)) = R(x) be the rowmajor svec of the V_Q Gram
localizer built in Round 1 (`vq_blocks.npz`, stored as +R rows).

Conic convention: A x + s = b, s in PSD, b_VQ=0.
  * published first export used A_VQ = +R  => s = -R x = -K_V(x); feasible
    iff K_V(x) <= 0  (INVALID: the valid constraint is K_V(x) >= 0).
  * corrected export uses A_VQ = -R     => s = +R x = +K_V(x); feasible
    iff K_V(x) >= 0  (valid).

We evaluate K_V(x) directly at (a) the Round-1 pre-VQ SCS candidate
(`scs_aug_x.npz`) and (b) the Round-1 VQ-probe candidate (`scs_vq_x.npz`).
"""
from __future__ import annotations
import json
import os
from pathlib import Path

os.environ.setdefault("CUDA_VISIBLE_DEVICES", "")
os.environ.setdefault("PYTHONDONTWRITEBYTECODE", "1")
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")

import numpy as np

HERE = Path(__file__).resolve().parents[1]
ROOT = HERE.parents[7]
CAMP = ROOT / "research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough"
P1OUT = CAMP / "runs/round1/pod1_quantum_upper/agents/qd-pod1/outputs"
OUT = HERE / "outputs"


def rowmajor_svec_minmax_eig(v, d):
    """v: rowmajor sqrt2 svec (offdiag sqrt2*M_ij), return (min eig, max eig)."""
    M = np.zeros((d, d), dtype=np.float64)
    pos = 0
    for i in range(d):
        for j in range(i, d):
            val = v[pos]
            if i == j:
                M[i, i] = val
            else:
                w = val / np.sqrt(2.0)
                M[i, j] = w
                M[j, i] = w
            pos += 1
    eigs = np.linalg.eigvalsh(M)
    return float(eigs[0]), float(eigs[-1])


def main():
    vmeta = json.loads((P1OUT / "vq_blocks_meta.json").read_text())["blocks"]
    V = np.load(P1OUT / "vq_blocks.npz")
    out = {}
    for label, xname in [("pre_VQ_candidate_scs_aug_x", "scs_aug_x.npz"),
                         ("VQ_candidate_scs_vq_x", "scs_vq_x.npz")]:
        x = np.load(P1OUT / xname)["x"]
        rec = {"candidate_file": xname, "x0": float(x[0]), "blocks": {}}
        mine = 1e9
        mink = None
        maxe = -1e9
        maxk = None
        for k, m in enumerate(vmeta):
            d = int(m["nreal"])
            rvec = V[f"R{k}"].astype(np.float64) @ x  # +R x = rowmajor svec(K_V(x))
            lo, hi = rowmajor_svec_minmax_eig(rvec, d)
            rec["blocks"][m["name"]] = {"min_eig_KV": lo, "max_eig_KV": hi}
            if lo < mine:
                mine, mink = lo, m["name"]
            if hi > maxe:
                maxe, maxk = hi, m["name"]
        rec["min_eig_K_V_over_10_blocks"] = mine
        rec["min_eig_K_V_block"] = mink
        rec["max_eig_K_V_over_10_blocks"] = maxe
        rec["max_eig_K_V_block"] = maxk
        # published A=+R imposes s=-K_V PSD  <=> K_V <= 0 <=> max eig(K_V) <= 0
        rec["published_plus_R_slack_min_eig"] = -maxe
        rec["published_plus_R_feasible_KV_negative_semidef"] = bool(maxe <= 1e-10)
        # corrected A=-R imposes s=+K_V PSD <=> K_V >= 0 <=> min eig(K_V) >= 0
        rec["corrected_minus_R_slack_min_eig"] = mine
        rec["corrected_minus_R_feasible_KV_positive_semidef"] = bool(mine >= -1e-10)
        out[label] = rec
    (OUT / "sign_erratum_check.json").write_text(json.dumps(out, indent=2, sort_keys=True) + "\n")
    print(json.dumps({
        k: {kk: v[kk] for kk in [
            "candidate_file", "x0", "min_eig_K_V_over_10_blocks", "min_eig_K_V_block",
            "max_eig_K_V_over_10_blocks", "published_plus_R_feasible_KV_negative_semidef",
            "corrected_minus_R_feasible_KV_positive_semidef"]}
        for k, v in out.items()}, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
