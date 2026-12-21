#!/usr/bin/env python3
"""Evaluate full K_V(x) and reduced V_Q blocks at a moment vector x for general m."""
from __future__ import annotations
import sys
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))
import vq_helpers as VH

CL = VH.CL
N = 49


def _orbit_values_from_x(layout, orb, x, kind):
    """Evaluate T or E orbit values from x (kind 'T' or 'E')."""
    if kind == "T":
        parmap = layout["T_param"]
    else:
        parmap = layout["E_param"]
    nte = orb["nte"]
    vals = np.zeros(nte, dtype=complex)
    for o, plist in parmap.items():
        v = 0j
        for pidx, coef in plist:
            v += coef * x[pidx]
        vals[o] = v
    return vals


def full_KV_direct(m, layout, orb, funcs, x):
    """Independently build full (2D x 2D) K_V(x) from moment definitions."""
    D = 1 + m * N
    M = m * N
    msg = orb["msg"]
    vert = orb["vert"]
    vpair = orb["vpair"]
    x = np.asarray(x, dtype=complex)
    nold = layout["nold"]
    xold = x[:nold]
    cH2 = complex(funcs["cH2"] @ xold)
    cHA = complex(funcs["cHA"] @ xold)
    cA2 = complex(funcs["cA2"] @ xold)
    cH2A = complex(funcs["cH2A"] @ xold)
    cHA1_rel, cAH1_rel, cAA1_rel = funcs["cHA1_rel"], funcs["cAH1_rel"], funcs["cAA1_rel"]
    # per-site (independent of message) V_Q coefficient vectors
    cHA1V_v = cHA1_rel[0] + (m - 1.0) * cHA1_rel[1]  # (N,nold)
    cAH1V_v = cAH1_rel[0] + (m - 1.0) * cAH1_rel[1]
    cAA1V_v = cAA1_rel[0] + (m - 1.0) * cAA1_rel[1]
    cHA1V_x = cHA1V_v @ xold  # (N,)
    cAH1V_x = cAH1V_v @ xold
    cAA1V_x = cAA1V_v @ xold
    # X matrix
    xX = x[layout["offset_X"]: layout["offset_X"] + layout["nX"]]
    Xmat = xX[orb["orbX"]]  # real/complex (M,M)
    # T and E orbit values
    tvals = _orbit_values_from_x(layout, orb, x, "T")
    evals = _orbit_values_from_x(layout, orb, x, "E")
    # build vertex-pair matrices for same-message and different-message sums
    Tsame_v = np.zeros((N, N), dtype=complex)
    Tdiff_v = np.zeros((N, N), dtype=complex)
    Esame_v = np.zeros((N, N), dtype=complex)
    Ediff_v = np.zeros((N, N), dtype=complex)
    for u in range(N):
        for v in range(N):
            vp = int(vpair[u, v])
            # categories absent for m=2 (cat4) have tvals=0 and factor m-2=0
            T0 = tvals[0 * 325 + vp]
            T1 = tvals[1 * 325 + vp]
            T2 = tvals[2 * 325 + vp]
            T3 = tvals[3 * 325 + vp]
            T4 = tvals[4 * 325 + vp] if orb["nte"] >= 5 * 325 else 0j
            Tsame_v[u, v] = T0 + (m - 1.0) * T3
            Tdiff_v[u, v] = T1 + T2 + (m - 2.0) * T4
            E0 = evals[0 * 325 + vp]
            E1 = evals[1 * 325 + vp]
            E2 = evals[2 * 325 + vp]
            E3 = evals[3 * 325 + vp]
            E4 = evals[4 * 325 + vp] if orb["nte"] >= 5 * 325 else 0j
            Esame_v[u, v] = E0 + (m - 1.0) * E3
            Ediff_v[u, v] = E1 + E2 + (m - 2.0) * E4
    eq_msg = (orb["msg"][:, None] == orb["msg"][None, :])
    vv = np.ix_(vert, vert)
    T_site = np.where(eq_msg, Tsame_v[vv], Tdiff_v[vv])
    E_site = np.where(eq_msg, Esame_v[vv], Ediff_v[vv])
    # assemble blocks
    HH = np.zeros((D, D), dtype=complex)
    HA = np.zeros((D, D), dtype=complex)
    AA = np.zeros((D, D), dtype=complex)
    HH[0, 0] = cH2
    HH[0, 1:] = cH2A
    HH[1:, 0] = np.conj(cH2A)
    HH[1:, 1:] = Xmat
    HA[0, 0] = m * cHA
    HA[0, 1:] = cHA1V_x[vert]
    HA[1:, 0] = cAH1V_x[vert]
    HA[1:, 1:] = T_site
    AA[0, 0] = m * cA2
    AA[0, 1:] = cAA1V_x[vert]
    AA[1:, 0] = np.conj(cAA1V_x[vert])
    AA[1:, 1:] = E_site
    return np.block([[HH, HA], [HA.conj().T, AA]])


def _group_R_matrices(m, g, orb):
    """Pod1 build_vq_blocks per-vpair R[0..4] matrices for one group basis."""
    Q = g["Q"]
    b = g["b"]
    Q0 = Q[0, :]
    Qs = Q[1:, :]
    Qm = Qs.reshape(m, N, b)
    S0 = Qm[0]
    Ssum = Qm[1:].sum(axis=0)
    vpair = orb["vpair"]
    R = [np.zeros((325, b, b), complex) for _ in range(5)]
    for u in range(N):
        for v in range(N):
            vp = int(vpair[u, v])
            R[0][vp] += np.outer(np.conj(S0[u]), S0[v])
            R[1][vp] += np.outer(np.conj(S0[u]), Ssum[v])
            R[2][vp] += np.outer(np.conj(Ssum[u]), S0[v])
            tmp = np.zeros((b, b), complex)
            for j in range(1, m):
                tmp += np.outer(np.conj(Qm[j, u]), Qm[j, v])
            R[3][vp] += tmp
            R[4][vp] += np.outer(np.conj(Ssum[u]), Ssum[v]) - tmp
    return Q, Q0, Qs, R


def reduced_KV_at_x(m, layout, orb, funcs, g, x, R_cache=None):
    """Evaluate Pod1-generalized reduced V_Q complex block (2b x 2b) at x."""
    x = np.asarray(x, dtype=complex)
    nold = layout["nold"]
    nX = layout["nX"]
    nE = layout["nE_real"]
    nT = layout["nT_real"]
    offX, offE, offT = layout["offset_X"], layout["offset_E"], layout["offset_T"]
    xold = x[:nold]
    b = g["b"]
    if R_cache is None:
        Q, Q0, Qs, R = _group_R_matrices(m, g, orb)
    else:
        Q, Q0, Qs, R = R_cache
    cH2 = complex(funcs["cH2"] @ xold)
    cHA = complex(funcs["cHA"] @ xold)
    cA2 = complex(funcs["cA2"] @ xold)
    cH2A = complex(funcs["cH2A"] @ xold)
    cHA1V_v = funcs["cHA1_rel"][0] + (m - 1.0) * funcs["cHA1_rel"][1]
    cAH1V_v = funcs["cAH1_rel"][0] + (m - 1.0) * funcs["cAH1_rel"][1]
    cAA1V_v = funcs["cAA1_rel"][0] + (m - 1.0) * funcs["cAA1_rel"][1]
    vert = orb["vert"]
    cHA1V_x = (cHA1V_v @ xold)[vert]
    cAH1V_x = (cAH1V_v @ xold)[vert]
    cAA1V_x = (cAA1V_v @ xold)[vert]
    # HH
    Qsum = Qs.sum(axis=0)
    HH = np.outer(np.conj(Q0), Q0) * cH2
    HH += np.outer(np.conj(Q0), Qsum) * cH2A
    HH += np.outer(np.conj(Qsum), Q0) * np.conj(cH2A)
    offX = layout["offset_X"]
    for o in range(layout["nX"]):
        ws, wt = orb["pairX"][o]
        Mo = Qs[ws, :].T @ Qs[wt, :]
        HH += x[offX + o] * Mo
    # HA old part
    HA = np.outer(np.conj(Q0), Q0) * (m * cHA)
    HA += np.einsum("a,t,tb->ab", np.conj(Q0), cHA1V_x, Qs)
    HA += np.einsum("ta,t,b->ab", np.conj(Qs), cAH1V_x, Q0)
    tvals = _orbit_values_from_x(layout, orb, x, "T")
    for vp in range(325):
        Same = R[0][vp] + R[3][vp]
        Diff = R[1][vp] + R[2][vp] + R[4][vp]
        for o, fac, Mmat in (
            (0 * 325 + vp, 1.0, Same),
            (3 * 325 + vp, m - 1.0, Same),
            (1 * 325 + vp, 1.0, Diff),
            (2 * 325 + vp, 1.0, Diff),
            (4 * 325 + vp, m - 2.0, Diff),
        ):
            if fac == 0.0 or not layout["T_param"].get(o):
                continue
            HA += fac * tvals[o] * Mmat
    # AA old part
    AA = np.outer(np.conj(Q0), Q0) * (m * cA2)
    AA += np.einsum("a,t,tb->ab", np.conj(Q0), cAA1V_x, Qs)
    AA += np.einsum("ta,t,b->ab", np.conj(Qs), np.conj(cAA1V_x), Q0)
    evals = _orbit_values_from_x(layout, orb, x, "E")
    for vp in range(325):
        Same = R[0][vp] + R[3][vp]
        Diff = R[1][vp] + R[2][vp] + R[4][vp]
        for o, fac, Mmat in (
            (0 * 325 + vp, 1.0, Same),
            (3 * 325 + vp, m - 1.0, Same),
            (1 * 325 + vp, 1.0, Diff),
            (2 * 325 + vp, 1.0, Diff),
            (4 * 325 + vp, m - 2.0, Diff),
        ):
            if fac == 0.0 or not layout["E_param"].get(o):
                continue
            AA += fac * evals[o] * Mmat
    return np.block([[HH, HA], [HA.conj().T, AA]])


def direct_compression(m, layout, orb, funcs, g, x, Kfull=None):
    """Qfull^T K_V(x) Qfull with Qfull=diag(Q,Q), Q from group basis g."""
    if Kfull is None:
        Kfull = full_KV_direct(m, layout, orb, funcs, x)
    Q = g["Q"]
    D, b = Q.shape
    Qfull = np.zeros((2 * D, 2 * b), dtype=complex)
    Qfull[:D, :b] = Q
    Qfull[D:, b:] = Q
    return Qfull.conj().T @ Kfull @ Qfull
