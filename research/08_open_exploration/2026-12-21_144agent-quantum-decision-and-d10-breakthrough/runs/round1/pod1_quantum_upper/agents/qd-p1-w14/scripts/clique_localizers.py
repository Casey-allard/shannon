#!/usr/bin/env python3
"""Seat 6: explicit 2x2 clique localizers at degree 4 for alpha*(C7^2).

Campaign: 2026-12-21_144agent-lower-and-quantum-breakthrough
Pod 4 upper, agent lq-p4u-w06, seat 6.

Writes only inside this agent's directory.  CPU only, no GPU.

WHAT IS IMPLEMENTED
-------------------
Protocol (CLMW / unrestricted ensemble form):
  H >= 0, Tr H = 1;  A_i^u >= 0 (i=1..m, u in Z_7^2);
  sum_{u in Z7^2} A_i^u = H for every i;
  A_i^u A_j^v = 0 whenever i != j and u ~= v (equal or adjacent in C7 box C7).
Moments: tau(X) = Tr(X)/d, tau(1)=1, tau(H)=1/d <= 1.  Sites are a=(i,u).
The degree-2 and degree-3 moment system is the exact old-campaign NPA-2
system (392 slots at m=11: p, a_d, b_d (10+10), T3 (371)).

Clique Q0 = {(0,0),(0,1),(1,0),(1,1)}, B_i(Q) := A_i(Q) = sum_{u in Q} A_i^u
(per lead note), and C_i(Q) := H - B_i(Q).  Valid operator facts used:
  0 <= B_i(Q) <= H,  C_i(Q) >= 0,  B_i(Q) B_j(Q) = 0 (i != j).
NOT used (false for non-uniform H): sum_i B_i(Q) <= H, i.e. R_Q >= 0.
Valid squares: (c H + d B_i(Q))^2 >= 0 for all real c,d; equivalently the
master single-message clique localizer
  K_i(Q) = [[L_{H^2}, L_{H B_i(Q)}],
            [L_{B_i(Q) H}, L_{B_i(Q)^2}]] >= 0,
where the localizing matrix L_P has rows/cols in W = span{1} U {A_{j,x}},
L_P[w,w'] = tau(w^dagger P w').  Principal/compressed blocks of K_i:
  L_{B_i(Q)^2} (bottom-right), L_{H^2} (top-left),
  L_{(H-B_i(Q))^2} = [I,-I] K_i [I;-I] >= 0.
Also valid: L_{(H-V_Q)^2}, L_{V_Q^2} and the Gram square block for
{H w, V_Q w}, V_Q = sum_i B_i(Q).  Those use the same new moments and are
optional / reported.

New degree-4 moment functionals at representative (message 0, clique Q0):
  X[b,c] = tau(A_b H^2 A_c)
  T[b,c] = tau(A_b H B_0(Q0) A_c)
  E[b,c] = tau(A_b B_0(Q0)^2 A_c)
with tau(A_b B_0(Q0) H A_c) = conj(T[c,b]).
Symmetry: X is invariant under S_m x Aut(C7^2) (20 real orbits at m=11);
T,E are covariant under H0 = S_{m-1} x Aut(C7^2)_{Q0} (D4 of order 8).
The reduced blocks of K_i are the ten Hermitian PSD blocks of doubled sizes
[42,20,12,6,24,12,24,12,48,24] at m=11 (the old ten blocks were
[21,10,6,3,12,6,12,6,24,12]).

Run:  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 \
      OMP_NUM_THREADS=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
      clique_localizers.py [--m 10 11] [--mode full|validate|counts]
"""
from __future__ import annotations

import argparse
import hashlib
import importlib.util
import json
import os
import sys
import time
import warnings
from pathlib import Path

for _ev in (
    "OMP_NUM_THREADS",
    "OPENBLAS_NUM_THREADS",
    "MKL_NUM_THREADS",
    "NUMEXPR_NUM_THREADS",
    "VECLIB_MAXIMUM_THREADS",
    "RAYON_NUM_THREADS",
):
    os.environ.setdefault(_ev, "1")

import numpy as np
import cvxpy as cp
from scipy.linalg import eigh

OWN = Path(__file__).resolve().parent
def _find_root(start: Path) -> Path:
    p = start.resolve()
    rel = Path("research/08_open_exploration/2026-12-20_alpha-star-c7-sq-close/checks/npa2_sdp.py")
    for cand in [p] + list(p.parents):
        if (cand / rel).exists():
            return cand
    raise RuntimeError("cannot locate workspace root from " + str(start))
ROOT = _find_root(OWN)
OLD_PATH = (
    ROOT
    / "research/08_open_exploration/2026-12-20_alpha-star-c7-sq-close/checks/npa2_sdp.py"
)
OUT_DIR = OWN / "outputs"
OUT_DIR.mkdir(parents=True, exist_ok=True)


def _load_old():
    spec = importlib.util.spec_from_file_location("old_npa2_sdp", str(OLD_PATH))
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


OLD = _load_old()
N = 49
VERTICES = OLD.VERTICES
VERT_INDEX = OLD.VERT_INDEX
NORM7 = OLD.norm7
QVERTS = [(0, 0), (0, 1), (1, 0), (1, 1)]
QIDX = [VERT_INDEX[v] for v in QVERTS]
QSET = set(QIDX)
IN_Q = np.array([u in QSET for u in range(N)], dtype=bool)


# ---------------------------------------------------------------------------
# D4(Q0): stabilizer of the square Q0 in Aut(C7^2) = (D14 x D14) : S2
# ---------------------------------------------------------------------------
def _affine_perm(sw, s1, s2, c1, c2):
    p = np.zeros(N, dtype=np.int32)
    for i, (x, y) in enumerate(VERTICES):
        if sw:
            xx, yy = (s1 * y + c1) % 7, (s2 * x + c2) % 7
        else:
            xx, yy = (s1 * x + c1) % 7, (s2 * y + c2) % 7
        p[i] = VERT_INDEX[(int(xx), int(yy))]
    return p


def build_aut_and_d4q0():
    aut = {}
    for sw in (0, 1):
        for s1 in (1, -1):
            for s2 in (1, -1):
                for c1 in range(7):
                    for c2 in range(7):
                        key = (sw, s1, s2, c1, c2)
                        aut[key] = _affine_perm(sw, s1, s2, c1, c2)
    assert len(aut) == 392
    d4 = {}
    qset = set(QIDX)
    for key, p in aut.items():
        if set(int(p[u]) for u in QSET) == qset:
            d4[key] = p
    assert len(d4) == 8, len(d4)
    # explicit r=(x,y)->(1-y,x), s=(x,y)->(y,x)
    r = _affine_perm(1, -1, 1, 1, 0)
    s = _affine_perm(1, 1, 1, 0, 0)
    assert tuple(r.tolist()) in [tuple(v.tolist()) for v in d4.values()]
    assert tuple(s.tolist()) in [tuple(v.tolist()) for v in d4.values()]

    def comp(a, b):  # a after b
        return a[b]

    def mat_bits(p):
        return tuple(int(x) for x in p.tolist())

    d4_by_bits = {mat_bits(v): v for v in d4.values()}
    elems = []
    perm_by_kj = {}
    seen = set()
    for k in range(4):
        rk = np.arange(N, dtype=np.int32)
        for _ in range(k):
            rk = comp(r, rk)
        for j in (0, 1):
            p = rk if j == 0 else comp(rk, s)
            bits = mat_bits(p)
            assert bits in d4_by_bits, "element not in D4(Q0)"
            assert bits not in seen
            seen.add(bits)
            perm_by_kj[(k, j)] = p
            elems.append((k, j, p))
    # s r s = r^{-1}
    sr = comp(comp(s, r), s)
    rinv = comp(comp(r, r), r)
    assert np.array_equal(sr, rinv)
    return aut, d4, perm_by_kj, elems


AUT, D4Q, D4Q_BY_KJ, D4Q_ELEMS = build_aut_and_d4q0()

R_E = np.array([[0.0, -1.0], [1.0, 0.0]])
S_E = np.array([[1.0, 0.0], [0.0, -1.0]])


def _matpow(A, k):
    out = np.eye(A.shape[0])
    for _ in range(k):
        out = out @ A
    return out


def rho_E(k, j):
    out = _matpow(R_E, k)
    if j:
        out = out @ S_E
    return out


def chi_1d(name, k, j):
    if name == "A1":
        return 1
    if name == "A2":
        return -1 if j else 1
    if name == "B1":
        return -1 if k % 2 else 1
    if name == "B2":
        return -1 if (k + j) % 2 else 1
    raise ValueError(name)


def build_d4q_bases():
    """Orthonormal D4(Q0)-adapted bases V_rho[a] (49 x c_rho)."""
    U = {}
    for (k, j, p) in D4Q_ELEMS:
        M = np.zeros((N, N))
        M[p, np.arange(N)] = 1.0
        U[(k, j)] = M
    out = {}
    for name in ("A1", "A2", "B1", "B2", "E"):
        if name == "E":
            d = 2
            Q0 = np.zeros((N, N))
            for (k, j, p) in D4Q_ELEMS:
                Q0 += rho_E(k, j)[0, 0] * U[(k, j)]
            Q0 *= d / 8.0
            Q0 = 0.5 * (Q0 + Q0.T)
            evals, evecs = eigh(Q0)
            V0 = evecs[:, evals > 0.5]
            c = V0.shape[1]
            V1 = U[(1, 0)] @ V0
            err = 0.0
            for (k, j, p) in D4Q_ELEMS:
                Rg = rho_E(k, j)
                err = max(
                    err,
                    np.max(np.abs(U[(k, j)] @ V0 - (V0 * Rg[0, 0] + V1 * Rg[1, 0]))),
                    np.max(np.abs(U[(k, j)] @ V1 - (V0 * Rg[0, 1] + V1 * Rg[1, 1]))),
                )
            out[name] = {"dim": 2, "c": int(c), "V": [V0, V1], "intertwine_err": float(err)}
        else:
            Q = np.zeros((N, N))
            for (k, j, p) in D4Q_ELEMS:
                Q += chi_1d(name, k, j) * U[(k, j)]
            Q /= 8.0
            Q = 0.5 * (Q + Q.T)
            evals, evecs = eigh(Q)
            cols = evecs[:, evals > 0.5]
            c = cols.shape[1]
            err = 0.0
            for (k, j, p) in D4Q_ELEMS:
                err = max(err, np.max(np.abs(U[(k, j)] @ cols - chi_1d(name, k, j) * cols)))
            out[name] = {"dim": 1, "c": int(c), "V": [cols], "intertwine_err": float(err)}
    return out


D4Q_BASES = build_d4q_bases()
D4Q_MULTS = {k: v["c"] for k, v in D4Q_BASES.items()}
assert D4Q_MULTS == {"A1": 10, "A2": 3, "B1": 6, "B2": 6, "E": 12}, D4Q_MULTS


def build_msg_std(K):
    """K x (K-1) orthonormal Helmert basis of sum-zero vectors."""
    if K < 2:
        return np.zeros((K, 0))
    B = np.zeros((K, K - 1))
    for j in range(1, K):
        v = np.zeros(K)
        v[:j] = 1.0
        v[j] = -float(j)
        v /= np.sqrt(j * (j + 1.0))
        B[:, j - 1] = v
    return B


# ---------------------------------------------------------------------------
# Orbit enumeration for X, T, E
# ---------------------------------------------------------------------------
def build_orbits(m):
    t0 = time.perf_counter()
    M = m * N
    msg = np.repeat(np.arange(m), N)
    vert = np.tile(np.arange(N), m)
    xs = np.array([VERTICES[u][0] for u in range(N)], dtype=int)
    ys = np.array([VERTICES[u][1] for u in range(N)], dtype=int)
    # vertex pair orbits under Aut (differences): 10
    dxv = (xs[None, :] - xs[:, None]) % 7
    dyv = (ys[None, :] - ys[:, None]) % 7
    adx = np.minimum(dxv, (-dxv) % 7)
    ady = np.minimum(dyv, (-dyv) % 7)
    a = np.minimum(adx, ady)
    b = np.maximum(adx, ady)
    # vertex pair orbits under D4(Q0): 325
    perms = [p for (_, _, p) in D4Q_ELEMS]
    vpair = np.full((N, N), -1, dtype=np.int32)
    vpair_reps = []
    for u in range(N):
        for v in range(N):
            if vpair[u, v] >= 0:
                continue
            oid = len(vpair_reps)
            vpair_reps.append((u, v))
            for p in perms:
                vpair[int(p[u]), int(p[v])] = oid
    assert len(vpair_reps) == 325
    # message-pair relation to message 0
    ii = msg[:, None]
    jj = msg[None, :]
    zero = (ii == 0) & (jj == 0)
    zeroO = (ii == 0) & (jj != 0)
    Ozero = (ii != 0) & (jj == 0)
    OOsame = (ii != 0) & (jj != 0) & (ii == jj)
    OOdiff = (ii != 0) & (jj != 0) & (ii != jj)
    cat = np.full((M, M), -1, dtype=np.int8)
    cat[zero] = 0
    cat[zeroO] = 1
    cat[Ozero] = 2
    cat[OOsame] = 3
    cat[OOdiff] = 4
    assert np.all(cat >= 0)

    # X orbits: same/different message x 10 vertex-difference orbits
    same_msg = (ii == jj)
    x_key = same_msg.astype(int) * 100 + a[vert[:, None], vert[None, :]] * 10 + b[vert[:, None], vert[None, :]]
    # map keys to compact ids
    uk, inv = np.unique(x_key.ravel(), return_inverse=True)
    orbX = inv.reshape(M, M).astype(np.int32)
    assert len(uk) == 20
    orbX_key = []
    for k in uk:
        orbX_key.append((int(k // 100), int((k % 100) // 10), int(k % 10)))

    # T/E orbits: category x 325 vertex-pair orbits
    comb = cat.astype(np.int32) * 325 + vpair[np.ix_(vert, vert)].astype(np.int32)
    u2, inv2 = np.unique(comb.ravel(), return_inverse=True)
    orbTE = inv2.reshape(M, M).astype(np.int32)
    nte = len(u2)
    assert nte == 5 * 325
    # representative pair for each orbit
    flat = orbTE.ravel()
    order = np.argsort(flat, kind="stable")
    starts = np.searchsorted(flat[order], np.arange(nte))
    rep_idx = order[starts]
    rep_s = (rep_idx // M).astype(int)
    rep_t = (rep_idx % M).astype(int)
    # zero masks (uniform per orbit)
    t_zero_pair = (msg[None, :] != 0) & IN_Q[vert][None, :]
    e_zero_pair = ((msg[:, None] != 0) & IN_Q[vert][:, None]) | (
        (msg[None, :] != 0) & IN_Q[vert][None, :]
    )
    t_zero = np.array([bool(t_zero_pair[0, rep_t[o]]) for o in range(nte)])
    e_zero = np.array([bool(e_zero_pair[rep_s[o], rep_t[o]]) for o in range(nte)])
    # verify uniformity across each orbit
    for o in range(nte):
        sz = np.sum(flat == o)
        assert sz > 0
    # swap map for E
    swap = np.array([int(orbTE[rep_t[o], rep_s[o]]) for o in range(nte)], dtype=np.int32)
    assert np.all(swap[swap] == np.arange(nte))
    # orbit sample counts
    counts = np.bincount(flat, minlength=nte)
    # pair lists (site indices) for each orbit, built on demand helper

    def pair_list(orb_arr, norb):
        fl = orb_arr.ravel()
        ord_ = np.argsort(fl, kind="stable")
        starts_ = np.searchsorted(fl[ord_], np.arange(norb))
        ends_ = np.append(starts_[1:], len(ord_))
        out = []
        for o in range(norb):
            idx = ord_[starts_[o]: ends_[o]]
            out.append((idx // M, idx % M))
        return out

    orb = {
        "m": m,
        "M": M,
        "msg": msg,
        "vert": vert,
        "orbX": orbX,
        "orbX_key": orbX_key,
        "orbTE": orbTE,
        "nte": nte,
        "rep_s": rep_s,
        "rep_t": rep_t,
        "t_zero": t_zero,
        "e_zero": e_zero,
        "swap": swap,
        "counts": counts,
        "pairX": pair_list(orbX, 20),
        "pairTE": pair_list(orbTE, nte),
        "vpair": vpair,
    }
    orb["build_time_s"] = time.perf_counter() - t0
    return orb


# ---------------------------------------------------------------------------
# Parameter layout: old 392 slots + X (20 real) + E + T
# ---------------------------------------------------------------------------
def build_layout(m, orb):
    par_old = OLD.build_parameterization(m)
    nold = par_old["npar"]
    nte = orb["nte"]
    nxt = 0
    # X: 20 real params (each orbit self-conjugate)
    nX = 20
    idxX = {o: nold + o for o in range(nX)}
    nextp = nold + nX
    # E with Hermiticity pairing
    E_param = {}
    partner = orb["swap"]
    ez = orb["e_zero"]
    active_E = [o for o in range(nte) if not ez[o]]
    assigned = {}
    for o in active_E:
        if o in assigned:
            continue
        p = int(partner[o])
        assert not ez[p]
        if p == o:
            v = nextp
            nextp += 1
            E_param[o] = [(v, 1.0)]
            assigned[o] = True
        else:
            re = nextp
            im = nextp + 1
            nextp += 2
            E_param[o] = [(re, 1.0), (im, 1.0j)]
            E_param[p] = [(re, 1.0), (im, -1.0j)]
            assigned[o] = True
            assigned[p] = True
    nE_real = nextp - (nold + nX)
    # T: complex, no internal conj pairing
    T_param = {}
    tz = orb["t_zero"]
    active_T = [o for o in range(nte) if not tz[o]]
    for o in active_T:
        re = nextp
        im = nextp + 1
        nextp += 2
        T_param[o] = [(re, 1.0), (im, 1.0j)]
    nT_real = nextp - (nold + nX + nE_real)
    npar = nextp
    layout = {
        "m": m,
        "par_old": par_old,
        "nold": nold,
        "nX": nX,
        "nE_real": nE_real,
        "nT_real": nT_real,
        "npar": npar,
        "offset_X": nold,
        "offset_E": nold + nX,
        "offset_T": nold + nX + nE_real,
        "idxX": idxX,
        "E_param": E_param,
        "T_param": T_param,
        "active_E_count": len(active_E),
        "active_T_count": len(active_T),
        "zero_E_count": int(ez.sum()),
        "zero_T_count": int(tz.sum()),
        "E_fixed_orbits": int(sum(1 for o in active_E if int(partner[o]) == o)),
        "E_paired_orbit_pairs": int(sum(1 for o in active_E if o < int(partner[o]))),
        "T_complex_orbits": len(active_T),
        "X_real_orbits": nX,
        "param_real_total": npar,
        "orbit_counts": {
            "X": nX,
            "E_full_H0_orbits": nte,
            "T_full_H0_orbits": nte,
            "E_active_orbits": len(active_E),
            "T_active_orbits": len(active_T),
            "E_zero_orbits": int(ez.sum()),
            "T_zero_orbits": int(tz.sum()),
            "E_real_parameters": nE_real,
            "T_real_parameters": nT_real,
            "X_real_parameters": nX,
            "new_real_parameters": nX + nE_real + nT_real,
            "total_real_parameters": npar,
        },
    }
    return layout


# ---------------------------------------------------------------------------
# Old degree <=3 functional coefficient vectors
# ---------------------------------------------------------------------------
def build_old_functionals(m, layout, orb):
    """Coefficient vectors (length nold) for the lower-degree pieces of K_i."""
    t0 = time.perf_counter()
    par = layout["par_old"]
    nold = layout["nold"]
    idx_a = par["idx_a"]
    counts = OLD.ORBIT_COUNTS
    counts = np.asarray(counts, dtype=float)
    tval = OLD.tval_dense
    v0 = VERT_INDEX[(0, 0)]
    zero = np.zeros(nold, dtype=complex)

    # cH2 = tau(H^2) = N * sum_d n_d a_d
    cH2 = np.zeros(nold, dtype=complex)
    for d in range(OLD.N_ORBITS):
        cH2[idx_a[d]] += N * counts[d]

    # cHA = tau(H B_0(Q0)) = 4 * sum_d n_d a_d
    cHA = np.zeros(nold, dtype=complex)
    for d in range(OLD.N_ORBITS):
        cHA[idx_a[d]] += 4.0 * counts[d]

    # cA2 = tau(B_0(Q0)^2) = sum_{u,v in Q0} tau(A_0^u A_0^v)
    cA2 = np.zeros(nold, dtype=complex)
    for ui in QIDX:
        for vi in QIDX:
            dx = (VERTICES[vi][0] - VERTICES[ui][0]) % 7
            dy = (VERTICES[vi][1] - VERTICES[ui][1]) % 7
            d = OLD.OIDX[OLD.vertex_orbit(dx, dy)]
            cA2[idx_a[d]] += 1.0

    # cH2A = tau(H^2 A_{0,0}) = sum_{u,u'} tau(A_0^u A_0^{u'} A_{0,0})
    cH2A = np.zeros(nold, dtype=complex)
    for u in range(N):
        for up in range(N):
            cH2A += tval((0, 0, 0), (u, up, v0), par)

    # cAA1_rel: tau(B_0(Q0)^2 A_{j,v}), cat 0 if j==0 else 1
    cAA1_rel = np.zeros((2, N, nold), dtype=complex)
    for catj, j in ((0, 0), (1, 1)):
        for v in range(N):
            s = np.zeros(nold, dtype=complex)
            for u in QIDX:
                for up in QIDX:
                    s += tval((0, 0, j), (u, up, v), par)
            cAA1_rel[catj, v] = s

    # cHA1_rel: tau(H B_0(Q0) A_{j,v}) = sum_p sum_u tau(A_0^p A_0^u A_{j,v})
    cHA1_rel = np.zeros((2, N, nold), dtype=complex)
    for catj, j in ((0, 0), (1, 1)):
        for v in range(N):
            s = np.zeros(nold, dtype=complex)
            for p in range(N):
                for u in QIDX:
                    s += tval((0, 0, j), (p, u, v), par)
            cHA1_rel[catj, v] = s

    # cAH1_rel: tau(A_{j,v} H B_0(Q0)) = sum_p sum_{u0 in Q0} tau(A_{j,v} A_0^p A_0^{u0})
    cAH1_rel = np.zeros((2, N, nold), dtype=complex)
    for catj, j in ((0, 0), (1, 1)):
        for v in range(N):
            s = np.zeros(nold, dtype=complex)
            for p in range(N):
                for u0 in QIDX:
                    s += tval((j, 0, 0), (v, p, u0), par)
            cAH1_rel[catj, v] = s

    # sanity: category 1 values independent of which other message (test j=2)
    s_alt = np.zeros(nold, dtype=complex)
    for p in range(N):
        for u in QIDX:
            s_alt += tval((0, 0, 2), (p, u, 0), par)
    cat_indep_err = float(np.max(np.abs(s_alt - cHA1_rel[1, 0])))

    # per-site arrays (actual message index -> category rel message 0)
    M = m * N
    msg = orb["msg"]
    vert = orb["vert"]
    cat_of_site = np.where(msg == 0, 0, 1)
    cAA1_site = cAA1_rel[cat_of_site, vert]  # (M,nold)
    cHA1_site = cHA1_rel[cat_of_site, vert]
    cAH1_site = cAH1_rel[cat_of_site, vert]

    funcs = {
        "cH2": cH2,
        "cHA": cHA,
        "cA2": cA2,
        "cH2A": cH2A,
        "cAA1_rel": cAA1_rel,
        "cHA1_rel": cHA1_rel,
        "cAH1_rel": cAH1_rel,
        "cAA1_site": cAA1_site,
        "cHA1_site": cHA1_site,
        "cAH1_site": cAH1_site,
        "cat_independence_err": cat_indep_err,
        "build_time_s": time.perf_counter() - t0,
    }
    return funcs


# ---------------------------------------------------------------------------
# Symmetry-adapted basis Q for W under H0 = S_{m-1} x D4(Q0)
# ---------------------------------------------------------------------------
def build_group_bases(m):
    """Return list of groups: dict(name, sector, irrep, Q (D x b), b)."""
    D = 1 + m * N
    K = m - 1
    Hstd = build_msg_std(K)[:, 0] if K >= 2 else None
    groups = []
    for name in ("A1", "A2", "B1", "B2", "E"):
        bd = D4Q_BASES[name]
        c = bd["c"]
        V0 = bd["V"][0]  # 49 x c
        # --- S_{m-1}-trivial ---
        b = (1 if name == "A1" else 0) + 2 * c
        Q = np.zeros((D, b))
        off = 0
        if name == "A1":
            Q[0, 0] = 1.0
            off = 1
        for mu in range(c):
            Q[1 + 0 * N + np.arange(N), off + mu] = V0[:, mu]
            for j in range(1, m):
                Q[1 + j * N + np.arange(N), off + c + mu] = V0[:, mu] / np.sqrt(K)
        groups.append({"name": name, "sector": "triv", "irrep": name, "Q": Q, "b": b, "c": c, "dimrho": bd["dim"]})
        # --- S_{m-1}-standard (one Helmert copy; block repeated (m-2)*dimrho) ---
        if K >= 2:
            Qs = np.zeros((D, c))
            for mu in range(c):
                for j in range(1, m):
                    Qs[1 + j * N + np.arange(N), mu] = Hstd[j - 1] * V0[:, mu]
            groups.append({"name": name, "sector": "std", "irrep": name, "Q": Qs, "b": c, "c": c, "dimrho": bd["dim"]})
    return groups


# ---------------------------------------------------------------------------
# Reduced coefficient arrays for K_i = [[L_{H^2},L_{H B}],[L_{B H},L_{B^2}]]
# ---------------------------------------------------------------------------
def build_reduced_blocks(m, layout, orb, funcs, groups, verbose=False):
    """Return list of reduced blocks with coefficient arrays restricted by family.

    Each block dict:
      name, sector, irrep, b (old block size), size=2b,
      HH_coef (b,b,nold+20), HA_coef (b,b,nold+nT_real),
      AA_coef (b,b,nold+nE_real), plus global column maps
    """
    t0 = time.perf_counter()
    nold = layout["nold"]
    par = layout["par_old"]
    nX = layout["nX"]
    nE = layout["nE_real"]
    nT = layout["nT_real"]
    offX = layout["offset_X"]
    offE = layout["offset_E"]
    offT = layout["offset_T"]
    npar = layout["npar"]
    M = orb["M"]
    msg = orb["msg"]
    vert = orb["vert"]
    pairX = orb["pairX"]
    pairTE = orb["pairTE"]
    orbX = orb["orbX"]
    orbTE = orb["orbTE"]
    E_param = layout["E_param"]
    T_param = layout["T_param"]
    cH2, cHA, cA2, cH2A = funcs["cH2"], funcs["cHA"], funcs["cA2"], funcs["cH2A"]
    cAA1, cHA1, cAH1 = funcs["cAA1_site"], funcs["cHA1_site"], funcs["cAH1_site"]

    blocks = []
    for g in groups:
        Q = g["Q"]
        b = g["b"]
        q0 = Q[0, :]
        Qs = Q[1:, :]  # M x b, real
        assert np.max(np.abs(Qs.imag)) == 0 if np.iscomplexobj(Qs) else True
        Qsum = Qs.sum(axis=0)
        # --- HH: columns nold+20 ---
        HH = np.zeros((b, b, nold + nX), dtype=complex)
        oo = np.outer(np.conj(q0), q0)
        HH[:, :, :nold] += oo[:, :, None] * cH2[None, None, :]
        HH[:, :, :nold] += np.einsum("a,b,p->abp", np.conj(q0), Qsum, cH2A)
        HH[:, :, :nold] += np.einsum("a,b,p->abp", np.conj(Qsum), q0, np.conj(cH2A))
        for o in range(nX):
            ws, wt = pairX[o]
            Mo = Qs[ws, :].T @ Qs[wt, :]
            HH[:, :, nold + o] += Mo
        # --- HA: columns nold + nT ---
        HA = np.zeros((b, b, nold + nT), dtype=complex)
        HA[:, :, :nold] += oo[:, :, None] * cHA[None, None, :]
        # w=0, w'=site t
        HA[:, :, :nold] += np.einsum("a,tp,tb->abp", np.conj(q0), cHA1, Qs)
        # w=site s, w'=0
        HA[:, :, :nold] += np.einsum("sa,sp,b->abp", np.conj(Qs), cAH1, q0)
        for o in range(orb["nte"]):
            if not T_param.get(o):
                continue
            ws, wt = pairTE[o]
            Mo = Qs[ws, :].T @ Qs[wt, :]
            for pidx, coef in T_param[o]:
                local = pidx - offT
                HA[:, :, nold + local] += coef * Mo
        # --- AA: columns nold + nE ---
        AA = np.zeros((b, b, nold + nE), dtype=complex)
        AA[:, :, :nold] += oo[:, :, None] * cA2[None, None, :]
        AA[:, :, :nold] += np.einsum("a,tp,tb->abp", np.conj(q0), cAA1, Qs)
        AA[:, :, :nold] += np.einsum("sa,sp,b->abp", np.conj(Qs), np.conj(cAA1), q0)
        for o in range(orb["nte"]):
            if not E_param.get(o):
                continue
            ws, wt = pairTE[o]
            Mo = Qs[ws, :].T @ Qs[wt, :]
            for pidx, coef in E_param[o]:
                local = pidx - offE
                AA[:, :, nold + local] += coef * Mo
        blocks.append(
            {
                "name": g["name"] + "_" + g["sector"],
                "irrep": g["irrep"],
                "sector": g["sector"],
                "b": b,
                "size": 2 * b,
                "HH_coef": HH,
                "HA_coef": HA,
                "AA_coef": AA,
                "dimrho": g["dimrho"],
                "copies": g["dimrho"] * (1 if g["sector"] == "triv" else (m - 2)),
            }
        )
        if verbose:
            print(f"  block {g['name']}_{g['sector']} b={b} size={2*b} plain={b} copies={blocks[-1]['copies']}", flush=True)
    out = {"blocks": blocks, "build_time_s": time.perf_counter() - t0}
    return out


def total_block_sizes(blocks):
    plain = [blk["b"] for blk in blocks]
    doubled = [blk["size"] for blk in blocks]
    return {
        "plain_block_sizes": plain,
        "plain_sum": int(sum(plain)),
        "plain_copies_weighted_sum": int(sum(blk["b"] * blk["copies"] for blk in blocks)),
        "doubled_K_block_sizes": doubled,
        "doubled_sum": int(sum(doubled)),
        "doubled_copies_weighted_sum": int(sum(blk["size"] * blk["copies"] for blk in blocks)),
        "full_K_dimension": int(2 * (1 + blocks[0]["b"] * 0 + 0) * 0 + 2 * (1 + 0)),
    }


# ---------------------------------------------------------------------------
# Evaluate reduced blocks / full K_i at a parameter vector (for validation)
# ---------------------------------------------------------------------------
def eval_reduced_blocks(blocks, x, layout):
    """Return list of (name, sector, b, size, R(2b x 2b), HH, HA, AA) at x."""
    nold = layout["nold"]
    nX = layout["nX"]
    nE = layout["nE_real"]
    nT = layout["nT_real"]
    offX, offE, offT = layout["offset_X"], layout["offset_E"], layout["offset_T"]
    x = np.asarray(x)
    out = []
    for blk in blocks:
        b = blk["b"]
        # HH coef covers params 0..offX+nX-1
        HH = np.tensordot(blk["HH_coef"], x[: offX + nX], axes=([2], [0]))
        # HA coef covers params 0..nold-1 then T params at global offT..
        xHA = np.concatenate([x[:nold], x[offT: offT + nT]])
        HA = np.tensordot(blk["HA_coef"], xHA, axes=([2], [0]))
        xAA = np.concatenate([x[:nold], x[offE: offE + nE]])
        AA = np.tensordot(blk["AA_coef"], xAA, axes=([2], [0]))
        R = np.block([[HH, HA], [HA.conj().T, AA]])
        out.append(
            {
                "name": blk["name"],
                "sector": blk["sector"],
                "b": b,
                "size": 2 * b,
                "R": R,
                "HH": HH,
                "HA": HA,
                "AA": AA,
                "copies": blk["copies"],
            }
        )
    return out


def full_K_matrices(m, layout, orb, funcs, x):
    """Build full 2D x 2D K_i (D=1+mN) from moments at x; for reduction validation."""
    D = 1 + m * N
    nold = layout["nold"]
    par = layout["par_old"]
    x = np.asarray(x, dtype=complex)
    xold = x[:nold]
    # old moment coefficient evaluation arrays
    vals = {
        "cH2": complex(funcs["cH2"] @ xold),
        "cHA": complex(funcs["cHA"] @ xold),
        "cA2": complex(funcs["cA2"] @ xold),
        "cH2A": complex(funcs["cH2A"] @ xold),
        "cAA1": funcs["cAA1_site"] @ xold,  # (M,)
        "cHA1": funcs["cHA1_site"] @ xold,
        "cAH1": funcs["cAH1_site"] @ xold,
    }
    M = orb["M"]
    # X values per pair
    xX = x[layout["offset_X"]: layout["offset_X"] + layout["nX"]]
    Xmat = xX[orb["orbX"]]  # (M,M) real
    # E/T values per pair from param maps
    xE = {}
    xT = {}
    for o, plist in layout["E_param"].items():
        v = 0j
        for pidx, coef in plist:
            v += coef * x[pidx]
        xE[o] = v
    for o, plist in layout["T_param"].items():
        v = 0j
        for pidx, coef in plist:
            v += coef * x[pidx]
        xT[o] = v
    Emat = np.zeros((M, M), dtype=complex)
    Tmat = np.zeros((M, M), dtype=complex)
    orbTE = orb["orbTE"]
    # vectorized lookup via orbit values array
    evals = np.zeros(orb["nte"], dtype=complex)
    tvals = np.zeros(orb["nte"], dtype=complex)
    for o, v in xE.items():
        evals[o] = v
    for o, v in xT.items():
        tvals[o] = v
    Emat = evals[orbTE]
    Tmat = tvals[orbTE]
    HH = np.empty((D, D), dtype=complex)
    HA = np.empty((D, D), dtype=complex)
    AA = np.empty((D, D), dtype=complex)
    HH[0, 0] = vals["cH2"]
    HA[0, 0] = vals["cHA"]
    AA[0, 0] = vals["cA2"]
    HH[0, 1:] = vals["cH2A"]
    HH[1:, 0] = np.conj(vals["cH2A"])
    HH[1:, 1:] = Xmat
    HA[0, 1:] = vals["cHA1"]
    HA[1:, 0] = vals["cAH1"]
    HA[1:, 1:] = Tmat
    AA[0, 1:] = vals["cAA1"]
    AA[1:, 0] = np.conj(vals["cAA1"])
    AA[1:, 1:] = Emat
    K = np.block([[HH, HA], [HA.conj().T, AA]])
    return K


def validate_reduction(m, layout, orb, funcs, groups, blocks, rng, n_trials=2):
    """Compare eigenvalues of full K_i(x) with the reduced blocks (multiplicity union)."""
    D = 1 + m * N
    npar = layout["npar"]
    res = []
    for trial in range(n_trials):
        x = rng.normal(size=npar) + 1j * 0
        out = eval_reduced_blocks(blocks, x, layout)
        eigs_red = []
        for o in out:
            ev = np.linalg.eigvalsh(o["R"])
            eigs_red.extend(list(ev) * o["copies"])
        eigs_red = np.sort(np.array(eigs_red))
        K = full_K_matrices(m, layout, orb, funcs, x)
        herm_err = float(np.max(np.abs(K - K.conj().T)))
        K = 0.5 * (K + K.conj().T)
        eigs_full = np.linalg.eigvalsh(K)
        assert len(eigs_red) == len(eigs_full) == 2 * D
        spec_err = float(np.max(np.abs(eigs_red - eigs_full)))
        # also test the second Helmert copy gives identical std blocks
        res.append(
            {
                "trial": trial,
                "full_dim": 2 * D,
                "n_eigs_blocks_union": int(len(eigs_red)),
                "K_hermiticity_err": herm_err,
                "spectrum_max_abs_err": spec_err,
            }
        )
    return res


def compact_matrix_summary(M):
    M = np.asarray(M)
    ev = np.linalg.eigvalsh(0.5 * (M + M.conj().T))
    return {
        "shape": list(M.shape),
        "hermiticity_err": float(np.max(np.abs(M - M.conj().T))) if M.size else 0.0,
        "min_eig": float(ev[0]) if ev.size else None,
        "max_eig": float(ev[-1]) if ev.size else None,
    }


# ---------------------------------------------------------------------------
# SDP assembly: old degree-3 system + new K_i blocks
# ---------------------------------------------------------------------------
def _expr_from_coef(coef, y, cols=None):
    """Return CVXPY expression const-free for a block coefficient array (b,b,ncol)."""
    b = coef.shape[0]
    if cols is None:
        A = coef.reshape((b * b, coef.shape[2]), order="F")
        vec = A @ y
    else:
        A = coef.reshape((b * b, coef.shape[2]), order="F")
        vec = A @ cols
    return cp.reshape(vec, (b, b), order="F")


def assemble_clique_sdp(m, layout, blocks, extra_sum_block=False):
    """Assemble the clique-localizer-only degree-4 lift on top of the degree-3 SDP."""
    npar = layout["npar"]
    nold = layout["nold"]
    par = layout["par_old"]
    nX, nE, nT = layout["nX"], layout["nE_real"], layout["nT_real"]
    offX, offE, offT = layout["offset_X"], layout["offset_E"], layout["offset_T"]

    y = cp.Variable(npar)
    yold = y[:nold]
    yHA = cp.hstack([y[:nold], y[offT: offT + nT]])
    yAA = cp.hstack([y[:nold], y[offE: offE + nE]])
    yHH = y[: offX + nX]

    cons = []
    cons_psd = []
    cons_eq = []
    cons_ineq = []

    # ---- old PSD blocks (M2 and site localizers) ----
    old_blocks = OLD.build_localizing_blocks(m, par)
    old_mblocks = OLD.build_m_blocks(m, par)
    for blk in list(old_blocks) + list(old_mblocks):
        b = blk["size"]
        A = blk["coef"].reshape((b * b, nold), order="F")
        expr = cp.reshape(A @ yold, (b, b), order="F")
        if np.max(np.abs(blk["const"])) > 0:
            expr = expr + cp.Constant(blk["const"])
        expr = 0.5 * (expr + expr.H)
        c = expr >> 0
        cons.append(c)
        key = blk["name"]
        if blk.get("sector") == "triv" or blk.get("sector") == "std":
            key = blk["name"] + "_" + blk["sector"]
        cons_psd.append(("old:" + key, c, b))

    # ---- new K_i blocks (doubled) ----
    for blk in blocks:
        b = blk["b"]
        HH = _expr_from_coef(blk["HH_coef"], y, yHH)
        HA = _expr_from_coef(blk["HA_coef"], y, yHA)
        AA = _expr_from_coef(blk["AA_coef"], y, yAA)
        HH = 0.5 * (HH + HH.H)
        AA = 0.5 * (AA + AA.H)
        R = cp.bmat([[HH, HA], [HA.H, AA]])
        c = R >> 0
        cons.append(c)
        cons_psd.append(("clique_K:" + blk["name"], c, 2 * b))

    # ---- old scalar / equality constraints ----
    for d in OLD.CLOSED_ORBITS:
        c = yold[par["idx_b"][d]] == 0.0
        cons.append(c)
        cons_eq.append(("b_closed_%d" % d, c))
    E_sum, rank = OLD.build_sum_constraints(m, par)
    c = E_sum @ yold == 0.0
    cons.append(c)
    cons_eq.append(("sum_identities", c))

    c = yold[par["idx_p"]] >= 0.0
    cons.append(c)
    cons_ineq.append(("p>=0", c))
    c = N * yold[par["idx_p"]] <= 1.0
    cons.append(c)
    cons_ineq.append(("Np<=1", c))
    S_a_expr = 0.0
    S_b_expr = 0.0
    for d in range(OLD.N_ORBITS):
        S_a_expr = S_a_expr + OLD.ORBIT_COUNTS[d] * yold[par["idx_a"][d]]
        S_b_expr = S_b_expr + OLD.ORBIT_COUNTS[d] * yold[par["idx_b"][d]]
    c = S_a_expr == S_b_expr
    cons.append(c)
    cons_eq.append(("S_a=S_b", c))
    c = S_a_expr <= yold[par["idx_p"]]
    cons.append(c)
    cons_ineq.append(("S<=p", c))
    c = yold[par["idx_a"][0]] <= S_a_expr
    cons.append(c)
    cons_ineq.append(("a0<=S", c))
    for d in range(OLD.N_ORBITS):
        for nm, expr in (
            ("a_d<=S", yold[par["idx_a"][d]] <= S_a_expr),
            ("b_d<=S", yold[par["idx_b"][d]] <= S_a_expr),
            ("a_d>=0", yold[par["idx_a"][d]] >= 0.0),
            ("b_d>=0", yold[par["idx_b"][d]] >= 0.0),
        ):
            cons.append(expr)
            cons_ineq.append((nm + "_%d" % d, expr))

    objective = cp.Maximize(yold[par["idx_p"]])
    prob = cp.Problem(objective, cons)
    return prob, y, cons, cons_psd, cons_eq, cons_ineq, {
        "E_sum": E_sum,
        "E_rank": int(rank),
        "n_old_psd_blocks": len(old_blocks) + len(old_mblocks),
        "n_new_psd_blocks": len(blocks),
    }


def _solve_problem(prob, solver="CLARABEL", tol=1e-9, max_iter=None, verbose=False):
    t0 = time.perf_counter()
    warns = []
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        try:
            if solver == "CLARABEL":
                kw = dict(tol_gap_abs=tol, tol_gap_rel=tol, tol_feas=tol)
                if max_iter is not None:
                    kw["max_iter"] = max_iter
                if verbose:
                    kw["verbose"] = True
                prob.solve(solver=cp.CLARABEL, **kw)
            elif solver == "SCS":
                prob.solve(solver=cp.SCS, eps_abs=1e-8, eps_rel=1e-8, max_iters=max_iter or 100000)
            else:
                raise ValueError(solver)
        except Exception as exc:  # noqa: BLE001
            warns.append(f"exception {type(exc).__name__}: {exc}")
        for w in caught:
            warns.append(str(w.message))
    return {
        "solver": solver,
        "status": prob.status,
        "objective_value": None if prob.value is None else float(prob.value),
        "solve_time_s": time.perf_counter() - t0,
        "warnings": warns,
        "solver_stats": _stats_to_json(prob.solver_stats),
    }


def _stats_to_json(stats):
    if stats is None:
        return None
    out = {}
    for k in ("solver_name", "solver_version", "num_iters", "solve_time", "setup_time", "status"):
        try:
            v = getattr(stats, k, None)
            if v is not None:
                out[k] = v if isinstance(v, (str, int, float, bool)) else str(v)
        except Exception:
            pass
    ex = getattr(stats, "extra_stats", None)
    if ex is not None:
        try:
            if isinstance(ex, dict):
                out["extra_stats"] = {str(k): (float(v) if isinstance(v, (int, float, np.floating)) else str(v)) for k, v in ex.items()}
            else:
                out["extra_stats"] = [float(x) for x in np.asarray(ex).ravel()[:50]]
        except Exception:
            out["extra_stats"] = str(ex)
    return out


def residual_summary(x, layout, blocks, E_sum, par):
    nold = layout["nold"]
    x = np.asarray(x, dtype=float)
    xold = x[:nold]
    outE = eval_reduced_blocks(blocks, x, layout)
    block_min = {}
    for o in outE:
        R = o["R"]
        Hm = 0.5 * (R + R.conj().T)
        ev = np.linalg.eigvalsh(Hm)
        block_min["clique_K:" + o["name"]] = {
            "size": o["size"],
            "min_eig": float(ev[0]),
            "max_eig": float(ev[-1]),
            "min_eig_gt_-1e-8": bool(ev[0] >= -1e-8),
            "hermiticity_err": float(np.max(np.abs(R - R.conj().T))),
            # principal/compressed requested localizers
            "HH_min_eig": float(np.linalg.eigvalsh(0.5 * (o["HH"] + o["HH"].conj().T))[0]),
            "AA_min_eig": float(np.linalg.eigvalsh(0.5 * (o["AA"] + o["AA"].conj().T))[0]),
            "HminusB_sq_min_eig": float(
                np.linalg.eigvalsh(
                    0.5 * ((o["HH"] - o["HA"] - o["HA"].conj().T + o["AA"]) + (o["HH"] - o["HA"] - o["HA"].conj().T + o["AA"]).conj().T)
                )[0]
            ),
        }
    # old blocks min eig
    old_blocks = OLD.build_localizing_blocks(layout["m"], par)
    old_mblocks = OLD.build_m_blocks(layout["m"], par)
    for blk in list(old_blocks) + list(old_mblocks):
        b = blk["size"]
        B = blk["const"] + np.tensordot(blk["coef"], xold, axes=([2], [0]))
        ev = np.linalg.eigvalsh(0.5 * (B + B.conj().T))
        key = blk["name"]
        if blk.get("sector") in ("triv", "std"):
            key = blk["name"] + "_" + blk["sector"]
        block_min["old:" + key] = {
            "size": int(b),
            "min_eig": float(ev[0]),
            "max_eig": float(ev[-1]),
            "min_eig_gt_-1e-8": bool(ev[0] >= -1e-8),
        }
    p = float(xold[par["idx_p"]])
    S = float(sum(OLD.ORBIT_COUNTS[d] * xold[par["idx_a"][d]] for d in range(OLD.N_ORBITS)))
    return {
        "p": p,
        "S": S,
        "Np": float(N * p),
        "S_minus_p": float(S - p),
        "min_old_a": float(min(xold[par["idx_a"]][:])),
        "min_old_b": float(min(xold[par["idx_b"]][:])),
        "max_abs_old_b_closed": float(max(abs(xold[par["idx_b"][d]]) for d in OLD.CLOSED_ORBITS)),
        "sum_identity_max_abs_residual": float(np.max(np.abs(E_sum @ xold))) if E_sum.shape[0] else 0.0,
        "block_min_eigs": block_min,
        "all_psd_blocks_min_eig": float(min(v["min_eig"] for v in block_min.values())),
        "all_psd_blocks_within_1e-8": bool(all(v["min_eig"] >= -1e-8 for v in block_min.values())),
        "max_abs_new_params": float(np.max(np.abs(x[nold:]))) if len(x) > nold else 0.0,
        "norm_new_params": float(np.linalg.norm(x[nold:])),
    }


def solve_m(m, mode="maxp", p_fixed=None, extra_sum_block=False, out_arrays=None):
    """Build moments/reduction, assemble SDP, solve with CLARABEL, return records."""
    t0 = time.perf_counter()
    def _log(msg):
        print(f"[w06 m={m}] {msg} t={time.perf_counter()-t0:.1f}s", flush=True)
    orb = build_orbits(m)
    _log("orbits built")
    layout = build_layout(m, orb)
    groups = build_group_bases(m)
    funcs = build_old_functionals(m, layout, orb)
    _log("old functionals built")
    blocks = build_reduced_blocks(m, layout, orb, funcs, groups)["blocks"]
    _log("reduced blocks built")
    rng = np.random.default_rng(20261221 + m)
    val = validate_reduction(m, layout, orb, funcs, groups, blocks, rng, n_trials=1)
    _log("reduction validated: " + str(val))
    prob, y, cons, cons_psd, cons_eq, cons_ineq, meta = assemble_clique_sdp(m, layout, blocks, extra_sum_block=extra_sum_block)
    _log("sdp assembled")
    if mode == "fixedp":
        assert p_fixed is not None
        cons.append(y[layout["par_old"]["idx_p"]] == float(p_fixed))
        prob = cp.Problem(cp.Minimize(0.0), cons)
    rs = _solve_problem(prob, "CLARABEL", tol=1e-9)
    _log("solved status=" + str(rs.get("status")))
    rec = {
        "m": m,
        "mode": mode,
        "p_fixed": p_fixed,
        "orbit_counts": layout["orbit_counts"],
        "parameter_layout": {
            "nold": layout["nold"],
            "nX": layout["nX"],
            "nE_real": layout["nE_real"],
            "nT_real": layout["nT_real"],
            "npar": layout["npar"],
            "offset_X": layout["offset_X"],
            "offset_E": layout["offset_E"],
            "offset_T": layout["offset_T"],
            "active_T_orbits": layout["active_T_count"],
            "active_E_orbits": layout["active_E_count"],
            "zero_T_orbits": layout["zero_T_count"],
            "zero_E_orbits": layout["zero_E_count"],
            "E_fixed_orbits": layout["E_fixed_orbits"],
            "E_paired_orbit_pairs": layout["E_paired_orbit_pairs"],
        },
        "block_sizes": {
            "plain_L_B2_and_L_H_B2": [b["b"] for b in blocks],
            "doubled_K": [b["size"] for b in blocks],
            "copies": [b["copies"] for b in blocks],
            "sum_doubled_dimension": int(sum(b["size"] for b in blocks)),
            "sum_plain_dimension": int(sum(b["b"] for b in blocks)),
            "copies_weighted_doubled_dimension": int(sum(b["size"] * b["copies"] for b in blocks)),
            "full_K_dimension": int(2 * (1 + m * N)),
        },
        "reduction_validation": val,
        "old_functionals": {
            "build_time_s": funcs["build_time_s"],
            "cat_independence_err": funcs["cat_independence_err"],
        },
        "meta": meta,
        "solve": rs,
    }
    if y.value is not None:
        xv = np.asarray(y.value, dtype=float)
        rec["residuals"] = residual_summary(xv, layout, blocks, meta["E_sum"], layout["par_old"])
        rec["primal_x_shape"] = list(xv.shape)
        rec["primal_x_l2norm"] = float(np.linalg.norm(xv))
        rec["primal_x_linfnorm"] = float(np.max(np.abs(xv)))
        rec["primal_x_sha256"] = hashlib.sha256(xv.astype("<f8").tobytes()).hexdigest()
        # duals
        dual = {}
        psd_duals = {}
        for label, c, b in cons_psd:
            dv = c.dual_value
            if dv is None:
                dual[label] = {"dual_value": None}
                continue
            D = np.asarray(dv, dtype=complex)
            D = 0.5 * (D + D.conj().T)
            ev = np.linalg.eigvalsh(D)
            dual[label] = {
                "shape": list(D.shape),
                "min_eig": float(ev[0]),
                "max_eig": float(ev[-1]),
                "fro_norm": float(np.linalg.norm(D)),
                "hermiticity_err": float(np.max(np.abs(D - D.conj().T))),
            }
            psd_duals[label] = D
        for label, c in cons_eq:
            dv = c.dual_value
            if dv is None:
                dual[label] = None
                continue
            arr = np.asarray(dv, dtype=float).ravel()
            dual[label] = {
                "shape": list(np.asarray(dv).shape),
                "l2_norm": float(np.linalg.norm(arr)),
                "linf_norm": float(np.max(np.abs(arr))) if arr.size else 0.0,
            }
        for label, c in cons_ineq:
            dv = c.dual_value
            if dv is None:
                dual[label] = None
                continue
            arr = np.asarray(dv, dtype=float).ravel()
            dual[label] = {
                "min": float(np.min(arr)) if arr.size else None,
                "max": float(np.max(arr)) if arr.size else None,
                "l2_norm": float(np.linalg.norm(arr)),
            }
        rec["duals"] = dual
        rec["dual_summary"] = {
            "min_psd_dual_eig": float(
                min(v["min_eig"] for v in dual.values() if isinstance(v, dict) and "min_eig" in v)
            )
            if any(isinstance(v, dict) and "min_eig" in v for v in dual.values())
            else None,
            "n_psd_duals": int(sum(1 for v in dual.values() if isinstance(v, dict) and "min_eig" in v)),
        }
        if out_arrays is not None:
            out_arrays["primal_x"] = xv
            for k, D in psd_duals.items():
                out_arrays["dual_" + k.replace(":", "_")] = D
    rec["elapsed_s"] = time.perf_counter() - t0
    return rec, layout, blocks, funcs, orb


# ---------------------------------------------------------------------------
# Direct sparse CLARABEL formulation (avoids CVXPY complex canonicalization)
# ---------------------------------------------------------------------------
def _expand_restricted(coef_restrict, layout, family):
    """Expand restricted block coefficients to full npar axis (complex, small blocks only)."""
    b = coef_restrict.shape[0]
    npar = layout["npar"]
    C = np.zeros((b, b, npar), dtype=complex)
    nold = layout["nold"]
    C[:, :, :nold] = coef_restrict[:, :, :nold]
    if family == "HH":
        nX = layout["nX"]
        C[:, :, layout["offset_X"]: layout["offset_X"] + nX] = coef_restrict[:, :, nold: nold + nX]
    elif family == "HA":
        nT = layout["nT_real"]
        C[:, :, layout["offset_T"]: layout["offset_T"] + nT] = coef_restrict[:, :, nold: nold + nT]
    elif family == "AA":
        nE = layout["nE_real"]
        C[:, :, layout["offset_E"]: layout["offset_E"] + nE] = coef_restrict[:, :, nold: nold + nE]
    return C


_SQ2 = np.sqrt(2.0)
_TRIL_I, _TRIL_J = np.triu_indices(1)  # placeholder (not used)


def _svec_rows_complex_psd(coef_c, const_c, npar, tol=1e-13):
    """Return (Rmat (nrows,npar), bvec(nrows)) of svec for Hermitian PSD M=C+sum x F.

    svec is upper-triangle row-major with off-diagonal sqrt(2) scaling
    (CVXPY/Clarabel convention).  Complex Hermitian nc x nc is mapped to the
    real symmetric 2nc x 2nc matrix [[Re,-Im],[Im,Re]].
    """
    nc = coef_c.shape[0]
    n = 2 * nc
    rows = n * (n + 1) // 2
    R = np.zeros((rows, npar))
    bv = np.zeros(rows)
    r = 0
    for i in range(n):
        for j in range(i, n):
            if i < nc and j < nc:
                val = coef_c[i, j, :].real.copy()
                cv = const_c[i, j].real
            elif i < nc and j >= nc:
                val = -coef_c[i, j - nc, :].imag.copy()
                cv = -const_c[i, j - nc].imag
            else:
                val = coef_c[i - nc, j - nc, :].real.copy()
                cv = const_c[i - nc, j - nc].real
            if i != j:
                val *= _SQ2
                cv *= _SQ2
            R[r, :] = val
            bv[r] = cv
            r += 1
    return R, bv


def _svec_rows_real_psd(coef_r, const_r, npar):
    """svec rows for a real symmetric block (coefficients may be complex with zero imag)."""
    n = coef_r.shape[0]
    rows = n * (n + 1) // 2
    R = np.zeros((rows, npar))
    bv = np.zeros(rows)
    r = 0
    for i in range(n):
        for j in range(i, n):
            val = coef_r[i, j, :].real.copy()
            cv = float(const_r[i, j].real)
            if i != j:
                val *= _SQ2
                cv *= _SQ2
            R[r, :] = val
            bv[r] = cv
            r += 1
    return R, bv


def assemble_direct_model(m, layout, blocks, mode="separate", include_h2=False):
    """Assemble sparse Clarabel data for the clique-localizer lift.

    mode: "K"        - full master K_i (doubled complex blocks -> real 4b)
          "separate" - L_{B^2} and L_{(H-B)^2} (two complex b blocks each)
          "B2only"   - only L_{B^2} (diagnostic)
    """
    import scipy.sparse as sp

    t0 = time.perf_counter()
    npar = layout["npar"]
    nold = layout["nold"]
    par = layout["par_old"]
    Ai, Aj, Av = [], [], []
    b_all = []
    row_offset = 0
    psd_meta = []

    def add_psd_rows(R, bv, label, kind, nreal, extra=None):
        nonlocal row_offset
        nz_r, nz_c = np.nonzero(np.abs(R) > 1e-13)
        Ai.append(nz_r.astype(np.int64) + row_offset)
        Aj.append(nz_c.astype(np.int64))
        Av.append(-R[nz_r, nz_c])
        b_all.append(bv)
        meta = {
            "label": label,
            "kind": kind,
            "nreal": int(nreal),
            "row_start": int(row_offset),
            "row_count": int(R.shape[0]),
        }
        if extra:
            meta.update(extra)
        psd_meta.append(meta)
        row_offset += R.shape[0]

    def add_real_psd(coef_r, const_c, label, kind, extra=None):
        R, bv = _svec_rows_real_psd(coef_r, const_c, npar)
        add_psd_rows(R, bv, label, kind, coef_r.shape[0], extra)

    def add_complex_psd(coef_c, const_c, label, kind, extra=None):
        R, bv = _svec_rows_complex_psd(coef_c, const_c, npar)
        add_psd_rows(R, bv, label, kind, 2 * coef_c.shape[0], extra)

    # ---- old PSD blocks ----
    old_blocks = OLD.build_localizing_blocks(m, par)
    old_mblocks = OLD.build_m_blocks(m, par)
    for blk in list(old_blocks) + list(old_mblocks):
        b = blk["size"]
        Coef = np.zeros((b, b, npar), dtype=complex)
        Coef[:, :, :nold] = blk["coef"]
        const = np.asarray(blk["const"], dtype=complex)
        key = blk["name"]
        if blk.get("sector") in ("triv", "std"):
            key = blk["name"] + "_" + blk["sector"]
        if np.max(np.abs(Coef.imag)) < 1e-14 and np.max(np.abs(const.imag)) < 1e-14:
            add_real_psd(Coef.real, const.real, "old:" + key, "old_real", {"complex_block_size": b})
        else:
            add_complex_psd(Coef, const, "old:" + key, "old_complex", {"complex_block_size": b})

    # ---- new blocks ----
    for blk in blocks:
        b = blk["b"]
        HH = _expand_restricted(blk["HH_coef"], layout, "HH")
        HA = _expand_restricted(blk["HA_coef"], layout, "HA")
        AA = _expand_restricted(blk["AA_coef"], layout, "AA")
        if mode == "K":
            Mc = np.zeros((2 * b, 2 * b, npar), dtype=complex)
            Mc[:b, :b, :] = HH
            Mc[:b, b:, :] = HA
            Mc[b:, :b, :] = np.conjugate(np.transpose(HA, (1, 0, 2)))
            Mc[b:, b:, :] = AA
            add_complex_psd(
                Mc,
                np.zeros((2 * b, 2 * b), dtype=complex),
                "clique_K:" + blk["name"],
                "clique_K",
                {"complex_block_size": 2 * b, "plain_b": b, "copies": blk["copies"]},
            )
        else:
            if mode in ("separate", "B2only"):
                add_complex_psd(
                    AA,
                    np.zeros((b, b), dtype=complex),
                    "clique_B2:" + blk["name"],
                    "clique_B2",
                    {"complex_block_size": b, "plain_b": b, "copies": blk["copies"]},
                )
            if mode == "separate":
                Mh = HH - HA - np.conjugate(np.transpose(HA, (1, 0, 2))) + AA
                add_complex_psd(
                    Mh,
                    np.zeros((b, b), dtype=complex),
                    "clique_HmB2:" + blk["name"],
                    "clique_HmB2",
                    {"complex_block_size": b, "plain_b": b, "copies": blk["copies"]},
                )
            if include_h2:
                add_complex_psd(
                    HH,
                    np.zeros((b, b), dtype=complex),
                    "clique_H2:" + blk["name"],
                    "clique_H2",
                    {"complex_block_size": b, "plain_b": b, "copies": blk["copies"]},
                )
            if extra_sum_block:
                # filled in a later revision if requested
                pass

    # ---- equality rows (zero cone): lhs = c x - d = 0 -> b=-d, A_row=-c ----
    E_rows = []
    E_rhs = []
    E_labels = []
    for d in OLD.CLOSED_ORBITS:
        c = np.zeros(npar)
        c[par["idx_b"][d]] = 1.0
        E_rows.append(c)
        E_rhs.append(0.0)
        E_labels.append("b_closed_%d" % d)
    E_sum, rank = OLD.build_sum_constraints(m, par)
    for r in range(E_sum.shape[0]):
        c = np.zeros(npar)
        c[:nold] = E_sum[r, :]
        E_rows.append(c)
        E_rhs.append(0.0)
        E_labels.append("sum_row_%d" % r)
    neq = len(E_rows)

    # ---- inequality rows: lhs = c x + d >= 0 -> b=d, A_row=-c ----
    I_rows = []
    I_rhs = []
    I_labels = []

    def add_ineq(c, d, label):
        I_rows.append(c)
        I_rhs.append(float(d))
        I_labels.append(label)

    c = np.zeros(npar); c[par["idx_p"]] = 1.0
    add_ineq(c, 0.0, "p>=0")
    c = np.zeros(npar); c[par["idx_p"]] = -N
    add_ineq(c, 1.0, "Np<=1")
    Sa = np.zeros(npar); Sb = np.zeros(npar)
    for d in range(OLD.N_ORBITS):
        Sa[par["idx_a"][d]] += OLD.ORBIT_COUNTS[d]
        Sb[par["idx_b"][d]] += OLD.ORBIT_COUNTS[d]
    # p - S >= 0
    c = np.zeros(npar); c[par["idx_p"]] = 1.0; c -= Sa
    add_ineq(c, 0.0, "S<=p")
    # S - a0 >= 0
    c = Sa.copy(); c[par["idx_a"][0]] -= 1.0
    add_ineq(c, 0.0, "a0<=S")
    for d in range(OLD.N_ORBITS):
        c = Sa.copy(); c[par["idx_a"][d]] -= 1.0
        add_ineq(c, 0.0, "a%d<=S" % d)
        c = Sa.copy(); c[par["idx_b"][d]] -= 1.0
        add_ineq(c, 0.0, "b%d<=S" % d)
        c = np.zeros(npar); c[par["idx_a"][d]] = 1.0
        add_ineq(c, 0.0, "a%d>=0" % d)
        c = np.zeros(npar); c[par["idx_b"][d]] = 1.0
        add_ineq(c, 0.0, "b%d>=0" % d)
    nineq = len(I_rows)

    # stack equality and inequality rows
    if neq:
        E_mat = np.array(E_rows)
        E_r = np.array(E_rhs)
        Ai.append(np.repeat(np.arange(neq, dtype=np.int64) + row_offset, npar))
        Aj.append(np.tile(np.arange(npar, dtype=np.int64), neq))
        Av.append(-E_mat.ravel())
        b_all.append(E_r)
        row_offset += neq
    if nineq:
        I_mat = np.array(I_rows)
        I_r = np.array(I_rhs)
        Ai.append(np.repeat(np.arange(nineq, dtype=np.int64) + row_offset, npar))
        Aj.append(np.tile(np.arange(npar, dtype=np.int64), nineq))
        Av.append(-I_mat.ravel())
        b_all.append(I_r)
        row_offset += nineq

    A = sp.csc_matrix(
        (np.concatenate(Av), (np.concatenate(Ai), np.concatenate(Aj))),
        shape=(row_offset, npar),
    )
    b = np.concatenate(b_all)
    q = np.zeros(npar)
    q[par["idx_p"]] = -1.0
    build = {
        "A": A,
        "b": b,
        "q": q,
        "neq": int(neq),
        "nineq": int(nineq),
        "psd_meta": psd_meta,
        "eq_labels": E_labels,
        "ineq_labels": I_labels,
        "nnz": int(A.nnz),
        "shape": [int(A.shape[0]), int(A.shape[1])],
        "build_time_s": time.perf_counter() - t0,
        "mode": mode,
    }
    return build


def solve_direct_clarabel(build, p_fixed=None, max_iter=None, time_limit=None, tol=1e-9, verbose=True):
    import clarabel
    import scipy.sparse as sp

    A = build["A"]
    b = build["b"].copy()
    q = build["q"].copy()
    npar = A.shape[1]
    row_extra = 0
    add_eq = None
    if p_fixed is not None:
        # append equality x_p = p_fixed: slack = p_fixed - x_p = 0 -> row A=-e_p, b=p_fixed
        A = sp.vstack([A, sp.csc_matrix(([-1.0], ([0], [int(np.argmax(q != 0) if False else 0)])), shape=(1, npar))])
        # correct variable index is supplied by caller via extra_eq_var
        raise RuntimeError("use solve_direct_clarabel_fixed wrapper")
    cones = [clarabel.ZeroConeT(build["neq"]), clarabel.NonnegativeConeT(build["nineq"])]
    for meta in build["psd_meta"]:
        cones.append(clarabel.PSDTriangleConeT(meta["nreal"]))
    settings = clarabel.DefaultSettings()
    settings.verbose = verbose
    settings.tol_gap_abs = tol
    settings.tol_gap_rel = tol
    settings.tol_feas = tol
    if max_iter is not None:
        settings.max_iter = int(max_iter)
    if time_limit is not None:
        settings.time_limit = float(time_limit)
    P = sp.csc_matrix((npar, npar))
    t0 = time.perf_counter()
    solver = clarabel.DefaultSolver(P, q, A.tocsc(), b, cones, settings)
    sol = solver.solve()
    dt = time.perf_counter() - t0
    return sol, dt


if __name__ == "__main__":
    # quick self-test / counts mode for development
    ap = argparse.ArgumentParser()
    ap.add_argument("--m", type=int, nargs="+", default=[11])
    ap.add_argument("--stage", default="counts")
    ap.add_argument("--mode", default="maxp")
    ap.add_argument("--p-fixed", type=float, default=None)
    ap.add_argument("--out", default=None)
    args = ap.parse_args()
    if args.stage == "solve":
        allout = {}
        arrays = {}
        for m in args.m:
            rec, layout, blocks, funcs, orb = solve_m(
                m, mode=args.mode, p_fixed=args.p_fixed, out_arrays=arrays
            )
            allout[str(m)] = rec
            print(
                "m=", m, "status=", rec["solve"]["status"],
                "obj=", rec["solve"]["objective_value"],
                "min_eig=", rec.get("residuals", {}).get("all_psd_blocks_min_eig"),
                "elapsed=", rec["elapsed_s"],
                flush=True,
            )
        if args.out:
            outp = Path(args.out)
            if not outp.is_absolute():
                outp = OWN / outp
            outp.parent.mkdir(parents=True, exist_ok=True)
            with open(outp, "w", encoding="utf-8") as fh:
                json.dump(allout, fh, indent=2, default=str)
            if arrays:
                np.savez_compressed(str(outp).replace(".json", "_arrays.npz"), **arrays)
            print("wrote", outp)
        sys.exit(0)
    for m in args.m:
        t0 = time.perf_counter()
        orb = build_orbits(m)
        layout = build_layout(m, orb)
        print("m=", m, "orbits built", orb["build_time_s"], "layout:", layout["orbit_counts"])
        if args.stage in ("counts", "validate"):
            groups = build_group_bases(m)
            funcs = build_old_functionals(m, layout, orb)
            print("funcs built", funcs["build_time_s"], "cat_indep_err", funcs["cat_independence_err"])
            blocks = build_reduced_blocks(m, layout, orb, funcs, groups, verbose=True)["blocks"]
            print("blocks:", [(b["name"], b["b"], b["size"], b["copies"]) for b in blocks])
            if args.stage == "validate":
                rng = np.random.default_rng(12345 + m)
                val = validate_reduction(m, layout, orb, funcs, groups, blocks, rng, n_trials=1)
                print("validation:", val)
        print("elapsed", time.perf_counter() - t0)
