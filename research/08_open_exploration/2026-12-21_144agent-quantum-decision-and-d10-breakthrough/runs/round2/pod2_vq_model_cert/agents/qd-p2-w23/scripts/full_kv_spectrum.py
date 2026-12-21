#!/usr/bin/env python3
"""Full 1080x1080 K_0 and K_V Gram localizers at the round-1 SCS candidate.

Adapted from round-1 Pod1 lead test_vq_block.py (read-only prior artifact).
Builds the full-space word matrices from the round-1 SCS x_full and saves the
spectra and the most negative full-space eigenvectors of K_V.
"""
from __future__ import annotations

import json
import os
import sys

import numpy as np
import scipy.sparse as sp

HERE = os.path.dirname(os.path.abspath(__file__))
AGENT = os.path.dirname(HERE)
OUT = os.path.join(AGENT, "outputs")
ROOT = "/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon"
CAMP = (ROOT + "/research/08_open_exploration/"
        "2026-12-21_144agent-quantum-decision-and-d10-breakthrough")
PRIOR = ROOT + ("/research/08_open_exploration/"
                "2026-12-21_144agent-lower-and-quantum-breakthrough")
R1 = CAMP + "/runs/round1/pod1_quantum_upper/agents/qd-pod1"
sys.path.insert(0, PRIOR + "/runs/round1/pod4_quantum_alpha/upper/agents/lq-p4u-w06")
import clique_localizers as CL  # noqa: E402


def main():
    m = 11
    N = 49
    orb = CL.build_orbits(m)
    layout = CL.build_layout(m, orb)
    funcs = CL.build_old_functionals(m, layout, orb)
    nold = layout["nold"]
    offX, offE, offT = layout["offset_X"], layout["offset_E"], layout["offset_T"]
    rm = np.load(R1 + "/outputs/reduction_map.npz")
    T = sp.csc_matrix((rm["T_data"], rm["T_indices"], rm["T_indptr"]),
                      shape=tuple(int(s) for s in rm["T_shape"]))
    rm.close()
    z = np.load(R1 + "/outputs/scs_probe_x.npz")
    xr = z["x"].copy()
    z.close()
    x = np.asarray(T @ xr).ravel()
    xold = x[:nold]
    M = orb["M"]
    msg = orb["msg"]
    vert = orb["vert"]
    vpair = orb["vpair"]
    orTE = orb["orbTE"]
    nte = orb["nte"]

    def evals(fam):
        parammap = layout[fam]
        ev = np.zeros(nte, dtype=complex)
        for o, plist in parammap.items():
            v = 0j
            for pidx, coef in plist:
                v += coef * x[pidx]
            ev[o] = v
        return ev

    et = evals("T_param")
    ee = evals("E_param")
    ms = msg[:, None] * np.ones((1, M), dtype=int)
    mt = np.ones((M, 1), dtype=int) * msg[None, :]
    vp = vpair[np.ix_(vert, vert)]
    same = ms == mt
    cat0 = 0 * 325 + vp
    cat1 = 1 * 325 + vp
    cat2 = 2 * 325 + vp
    cat3 = 3 * 325 + vp
    cat4 = 4 * 325 + vp
    t_rel = np.where(same, et[cat0] + (m - 1) * et[cat3],
                     et[cat1] + et[cat2] + (m - 2) * et[cat4])
    e_rel = np.where(same, ee[cat0] + (m - 1) * ee[cat3],
                     ee[cat1] + ee[cat2] + (m - 2) * ee[cat4])
    nX = layout["nX"]
    xX = x[offX:offX + nX]
    Xmat = xX[orb["orbX"]]
    cH2 = complex(funcs["cH2"] @ xold)
    cHA = complex(funcs["cHA"] @ xold)
    cA2 = complex(funcs["cA2"] @ xold)
    cH2A = funcs["cH2A"] @ xold
    cAA1 = funcs["cAA1_site"] @ xold
    cHA1 = funcs["cHA1_site"] @ xold
    cAH1 = funcs["cAH1_site"] @ xold
    cHA1_rel = funcs["cHA1_rel"]
    cAH1_rel = funcs["cAH1_rel"]
    cAA1_rel = funcs["cAA1_rel"]
    cHA1_v = ((cHA1_rel[0] + (m - 1) * cHA1_rel[1]) @ xold)[vert]
    cAH1_v = ((cAH1_rel[0] + (m - 1) * cAH1_rel[1]) @ xold)[vert]
    cAA1_v = ((cAA1_rel[0] + (m - 1) * cAA1_rel[1]) @ xold)[vert]
    cHA_v = m * cHA
    cA2_v = m * cA2
    D = 1 + m * N

    def build(HB, HB1, AH1, A2, AA1, HAmat, A2mat):
        HH = np.empty((D, D), dtype=complex)
        HA = np.empty((D, D), dtype=complex)
        AA = np.empty((D, D), dtype=complex)
        HH[0, 0] = cH2
        HH[0, 1:] = cH2A
        HH[1:, 0] = np.conj(cH2A)
        HH[1:, 1:] = Xmat
        HA[0, 0] = HB
        HA[0, 1:] = HB1
        HA[1:, 0] = AH1
        HA[1:, 1:] = HAmat
        AA[0, 0] = A2
        AA[0, 1:] = AA1
        AA[1:, 0] = np.conj(AA1)
        AA[1:, 1:] = A2mat
        return np.block([[HH, HA], [HA.conj().T, AA]])

    K0 = build(cHA, cHA1, cAH1, cA2, cAA1, et[orTE], ee[orTE])
    KV = build(cHA_v, cHA1_v, cAH1_v, cA2_v, cAA1_v, t_rel, e_rel)
    K0 = 0.5 * (K0 + K0.conj().T)
    KV = 0.5 * (KV + KV.conj().T)
    w0, V0 = np.linalg.eigh(K0)
    wv, Vv = np.linalg.eigh(KV)
    n = 14
    res = {
        "p": float(x[0]),
        "K0_shape": list(K0.shape), "KV_shape": list(KV.shape),
        "K0_min_eig": float(w0[0]), "K0_max_eig": float(w0[-1]),
        "KV_min_eig": float(wv[0]), "KV_max_eig": float(wv[-1]),
        "K0_smallest_eigs": [float(v) for v in w0[:n]],
        "KV_smallest_eigs": [float(v) for v in wv[:n]],
        "KV_n_neg_below_-1e-6": int(np.sum(wv < -1e-6)),
        "KV_n_neg_below_-1e-3": int(np.sum(wv < -1e-3)),
        "K0_n_neg_below_-1e-6": int(np.sum(w0 < -1e-6)),
        "KV_hermiticity_err": float(np.max(np.abs(KV - KV.conj().T))),
    }
    np.savez_compressed(
        os.path.join(OUT, "arrays", "full_KV_K0_spectrum.npz"),
        KV_small_eigs=wv[:40], K0_small_eigs=w0[:20],
        KV_small_vecs=np.real(Vv[:, :n]), K0_small_vecs=np.real(V0[:, :n]),
        KV=KV.astype(np.complex128), K0=K0.astype(np.complex128))
    with open(os.path.join(OUT, "full_kv_spectrum.json"), "w") as fh:
        json.dump(res, fh, indent=1)
    print(json.dumps(res, indent=1))
    print("saved", os.path.join(OUT, "arrays", "full_KV_K0_spectrum.npz"))


if __name__ == "__main__":
    main()
