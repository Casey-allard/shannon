#!/usr/bin/env python3
"""Supplementary checks and wording fixes for audit_vq_formulas.json."""
from __future__ import annotations

import json
import os
import sys

import numpy as np
import scipy.sparse as sp

ROOT = "/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon"
CAMPAIGN = os.path.join(ROOT, "research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough")
PRIOR = os.path.join(ROOT, "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough")
R1_CL = os.path.join(PRIOR, "runs/round1/pod4_quantum_alpha/upper/agents/lq-p4u-w06")
R1_OUT = os.path.join(CAMPAIGN, "runs/round1/pod1_quantum_upper/agents/qd-pod1/outputs")
R2_MODEL = os.path.join(CAMPAIGN, "runs/round2/pod1_quantum_upper_vq/model")
AGENT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(AGENT, "outputs")
sys.path.insert(0, R1_CL)
import clique_localizers as CL

m, N = 11, 49


def svec_inverse(vec, nreal):
    nc = nreal // 2
    S = np.zeros((nreal, nreal))
    r = 0
    sq2 = np.sqrt(2.0)
    for i in range(nreal):
        for j in range(i, nreal):
            val = vec[r] / sq2 if i != j else vec[r]
            S[i, j] = S[j, i] = val
            r += 1
    return S[:nc, :nc] - 1j * S[:nc, nc:]


def main():
    with open(os.path.join(OUT, "audit_vq_formulas.json")) as f:
        rep = json.load(f)
    orb = CL.build_orbits(m)
    layout = CL.build_layout(m, orb)
    funcs = CL.build_old_functionals(m, layout, orb)
    groups = CL.build_group_bases(m)
    gmap = {g["name"] + "_" + g["sector"]: g for g in groups}
    nold = layout["nold"]
    with np.load(os.path.join(R1_OUT, "reduction_map.npz")) as rm:
        T1 = sp.csc_matrix((rm["T_data"], rm["T_indices"], rm["T_indptr"]), shape=tuple(rm["T_shape"]))
    with np.load(os.path.join(R1_OUT, "scs_probe_x.npz")) as zf:
        x_scs = np.asarray(T1 @ zf["x"]).ravel()
    T2 = sp.load_npz(os.path.join(R2_MODEL, "VQ_T_4208_float.npz")).tocsr()
    rng = np.random.default_rng(20261221)
    z_r1 = rng.normal(size=T2.shape[1])
    x_rand1 = np.asarray(T2 @ z_r1).ravel()
    with np.load(os.path.join(R1_OUT, "vq_blocks.npz")) as vz:
        Vblocks = {k: np.asarray(vz[k]) for k in vz.files}
    with open(os.path.join(R1_OUT, "vq_blocks_meta.json")) as fh:
        bmeta = json.load(fh)["blocks"]

    # coefficient-level vs evaluated difference between cAH1 and conj(cHA1)
    dcoef = np.asarray(funcs["cAH1_rel"]) - np.conj(np.asarray(funcs["cHA1_rel"]))
    fHVA = np.asarray(funcs["cHA1_rel"][0] + (m - 1) * funcs["cHA1_rel"][1])
    fAHV = np.asarray(funcs["cAH1_rel"][0] + (m - 1) * funcs["cAH1_rel"][1])
    extra = {}
    for tag, x in (("scs_probe_x", x_scs), ("random_T4208_a", x_rand1)):
        xo = x[:nold]
        extra[tag] = {
            "max|cAH1_rel-conj(cHA1_rel)| coefficient": float(np.max(np.abs(dcoef))),
            "max_v |(cAH1_rel-conj(cHA1_rel))[v] @ xold|": float(np.max(np.abs(dcoef @ xo))),
            "max|fAHV @ xold - conj(fHVA @ xold)|": float(np.max(np.abs(fAHV @ xo - np.conj(fHVA @ xo)))),
            "max|fHVA @ xold|": float(np.max(np.abs(fHVA @ xo))),
        }
    rep["HA_offdiag_coefficient_vs_evaluated"] = extra

    # block-level HA[1:,0] vs conj(HA[0,1:]) in each reduced block from R_k x
    block_ha = {}
    for tag, x in (("scs_probe_x", x_scs), ("random_T4208_a", x_rand1)):
        arr = []
        for k, bm in enumerate(bmeta):
            b = int(bm["b"])
            nreal = int(bm["nreal"])
            C = svec_inverse(Vblocks[f"R{k}"].astype(np.float64) @ x, nreal)
            HA = C[:b, b:]
            arr.append({
                "k": k, "name": bm["name"],
                "max|HA[1:,0]-conj(HA[0,1:])|": float(np.max(np.abs(HA[1:, 0] - np.conj(HA[0, 1:])))),
                "max|HA|": float(np.max(np.abs(HA))),
                "max|HA[1:,1:]-conj(HA[1:,1:].T)|": float(np.max(np.abs(HA[1:, 1:] - np.conj(HA[1:, 1:].T)))),
            })
        block_ha[tag] = arr
    rep["block_HA_offdiag_symmetry"] = block_ha

    # explicit colmajor = -R permuted check
    labels = rep and json.load(open(os.path.join(R2_MODEL, "VQ_psd_labels.json")))["labels"]
    dims = json.load(open(os.path.join(R2_MODEL, "VQ_psd_labels.json")))["dims"]
    rows = [int(d) * (int(d) + 1) // 2 for d in dims]
    off = sum(rows[:22])
    perm = np.load(os.path.join(R2_MODEL, "VQ_svec_col_row_perm.npy"))
    perm_seg = perm[off:off + 13552] - off
    Arow = sp.load_npz(os.path.join(R2_MODEL, "VQ_full_Apsd_rowmajor.npz")).tocsr()
    Acol = sp.load_npz(os.path.join(R2_MODEL, "VQ_full_Apsd_colmajor.npz")).tocsr()
    Ared_row = sp.load_npz(os.path.join(R2_MODEL, "VQ_red4208_Apsd_rowmajor.npz")).tocsr()
    Ared_col = sp.load_npz(os.path.join(R2_MODEL, "VQ_red4208_Apsd_colmajor.npz")).tocsr()
    Rstack = np.concatenate([Vblocks[f"R{k}"].astype(np.float64) @ x_rand1 for k in range(10)])
    yfull_row = Arow[off:off + 13552, :] @ x_rand1
    yfull_col = Acol[off:off + 13552, :] @ x_rand1
    yred_row = Ared_row[off:off + 13552, :] @ z_r1
    yred_col = Ared_col[off:off + 13552, :] @ z_r1
    rep["reduced_and_colmajor_checks"].update({
        "max|Afull_col_tail x + Rstack[perm_seg]|": float(np.max(np.abs(yfull_col + Rstack[perm_seg]))),
        "max|Ared_col_tail z + Rstack[perm_seg]|": float(np.max(np.abs(yred_col + Rstack[perm_seg]))),
        "interpretation": (
            "Corrected model: full rowmajor and reduced rowmajor tails equal -R (i.e. -svec(K_V)); "
            "full colmajor and reduced colmajor are exact row permutations of the corresponding "
            "rowmajor tails (max diff 0.0, A_col=A_row[perm]) and therefore equal -(Rstack)[perm_seg]; "
            "the earlier pre-correction export stored +R in both rowmajor and all permuted/reduced copies."
        ),
    })
    with open(os.path.join(OUT, "audit_vq_formulas.json"), "w") as f:
        json.dump(rep, f, indent=2)
    print("HA extra", extra)
    for tag in ("scs_probe_x", "random_T4208_a"):
        mx = max(a["max|HA[1:,0]-conj(HA[0,1:])|"] for a in block_ha[tag])
        print("block HA offdiag max", tag, mx)
    print("colmajor corrected checks",
          rep["reduced_and_colmajor_checks"]["max|Afull_col_tail x + Rstack[perm_seg]|"],
          rep["reduced_and_colmajor_checks"]["max|Ared_col_tail z + Rstack[perm_seg]|"])


if __name__ == "__main__":
    main()
