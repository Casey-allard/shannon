#!/usr/bin/env python3
"""Independent full-space rebuild of the V_Q Gram localizer K_V at a parameter
vector x (4957 real symmetry-reduced variables), following the exact definitions
of VQ_MODEL_INTERFACE.md and the prior w06 moment conventions.

K_V = [[L_{H^2}, L_{H V_Q}], [L_{V_Q H}, L_{V_Q^2}]]  (1080 x 1080 complex)
V_Q = sum_{i=0}^{m-1} B_i(Q0), B_i(Q0)=sum_{u in Q0} A_i^u, Q0={(0,0),(0,1),(1,0),(1,1)}.
Also returns K_0 = K_i(Q0) for the old clique-localizer block as a cross-check.
"""
from __future__ import annotations
import sys
from pathlib import Path

import numpy as np

ROOT = Path("/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon")
W06 = (ROOT / "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/"
       "runs/round1/pod4_quantum_alpha/upper/agents/lq-p4u-w06")
if str(W06) not in sys.path:
    sys.path.insert(0, str(W06))
import clique_localizers as CL  # noqa: E402

M_MSG = 11
N_VERT = 49
M_SITES = M_MSG * N_VERT
D_WORD = 1 + M_SITES  # 540


def build_context(m=M_MSG):
    orb = CL.build_orbits(m)
    layout = CL.build_layout(m, orb)
    funcs = CL.build_old_functionals(m, layout, orb)
    return orb, layout, funcs


def _evals_from_param(x, layout, fam, off):
    out = np.zeros(layout["par_old"].shape[0] if False else 0)  # unused
    # orbit count from T/E param keys maxima
    nte = max(layout[fam].keys()) + 1 if layout[fam] else 0
    vals = np.zeros(nte, dtype=complex)
    for o, plist in layout[fam].items():
        v = 0j
        for pidx, coef in plist:
            v += coef * x[pidx]
        vals[o] = v
    return vals


def build_full_VQ(x, orb, layout, funcs, m=M_MSG, family_mask=None):
    """Build 1080x1080 complex K_V(x) in the full word basis.

    family_mask: optional dict with keys 'old','X','E','T' booleans to retain
    only selected parameter families (for linear contributions).
    Returns dict with KV, K0, HH, HA, AA, Xmat, Tmat, Emat.
    """
    x = np.asarray(x, dtype=np.complex128)
    xold = x[:layout["nold"]].copy()
    offX, offE, offT = layout["offset_X"], layout["offset_E"], layout["offset_T"]
    nX, nE, nT = layout["nX"], layout["nE_real"], layout["nT_real"]
    mask = {"old": True, "X": True, "E": True, "T": True}
    if family_mask:
        mask.update(family_mask)
    if not mask["old"]:
        xold[:] = 0.0
    if not mask["X"]:
        x[offX:offX + nX] = 0.0
    if not mask["E"]:
        x[offE:offE + nE] = 0.0
    if not mask["T"]:
        x[offT:offT + nT] = 0.0

    M = orb["M"]
    msg = orb["msg"]
    vert = orb["vert"]
    vpair = orb["vpair"]
    orbTE = orb["orbTE"]
    nte = orb["nte"]

    # orbit values from T/E parameter maps (global x with family masks applied)
    et = np.zeros(nte, dtype=complex)
    for o, plist in layout["T_param"].items():
        v = 0j
        for pidx, coef in plist:
            v += coef * x[pidx]
        et[o] = v
    ee = np.zeros(nte, dtype=complex)
    for o, plist in layout["E_param"].items():
        v = 0j
        for pidx, coef in plist:
            v += coef * x[pidx]
        ee[o] = v

    # V_Q message-count formula per site pair (see VQ_MODEL_INTERFACE section 3)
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

    # old / X block values
    xX = x[offX:offX + nX]
    Xmat = np.zeros((M, M), dtype=complex)
    Xmat[:, :] = (xX[orb["orbX"]])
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
    D = D_WORD

    def build(HB, HB1, AH1, A2, AA1, HAmat, AAmat):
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
        AA[1:, 1:] = AAmat
        K = np.block([[HH, HA], [HA.conj().T, AA]])
        return K, HH, HA, AA

    KV, HHv, HAv, AAv = build(cHA_v, cHA1_v, cAH1_v, cA2_v, cAA1_v, t_rel, e_rel)
    K0, HH0, HA0, AA0 = build(cHA, cHA1, cAH1, cA2, cAA1, et[orbTE], ee[orbTE])
    return {"KV": KV, "K0": K0, "HH": HHv, "HA": HAv, "AA": AAv,
            "HH0": HH0, "HA0": HA0, "AA0": AA0,
            "Xmat": Xmat, "t_rel": t_rel, "e_rel": e_rel}
