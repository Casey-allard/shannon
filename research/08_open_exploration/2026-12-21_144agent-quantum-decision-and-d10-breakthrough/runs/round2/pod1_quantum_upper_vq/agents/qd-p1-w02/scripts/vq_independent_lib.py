#!/usr/bin/env python3
"""Independent first-principles library for the m=11 V_Q Gram localizer audit.

Worker qd-p1-w02, Round-2 task-41.  This module is written from scratch from the
protocol/moment definitions in VQ_MODEL_INTERFACE.md and the old degree-3 NPA
moment definitions (same-message a_d, distinct-message b_d, triple families
same/two/dist).  It does NOT import prior w06 clique_localizers.py nor the
Round-1/2 lead build_vq_blocks.py.

Conventions
-----------
* Vertices V = [(x,y) for x in range(7) for y in range(7)], index 7*x+y.
* Q0 = {(0,0),(0,1),(1,0),(1,1)}.
* W = span{1} U {A_i^u}, dim 540: W[0]=1; W[1+i*49+u]=A_i^u.
* Moment parameter vector x (4957 real):
    old 0..391   : p, a_d (10), b_d (10), triple T3 (371 real)
    X   392..411 : 20 real orbits of tau(A_b H^2 A_c)
    E   412..1874: 1463 real active-orbit params of tau(A_b B_0(Q0)^2 A_c)
    T   1875..4956: 3082 real (1541 complex) active-orbit params of
                    tau(A_b H B_0(Q0) A_c)
* K_V(x) = [[L_{H^2}, L_{H V_Q}], [L_{V_Q H}, L_{V_Q^2}]], 1080x1080 complex
  Hermitian, V_Q = sum_i B_i(Q0).
* H0 = S_{m-1} x D4(Q0), m=11, D4(Q0) the order-8 stabilizer of Q0 in Aut(C7^2).

Only numpy/scipy are used.
"""
from __future__ import annotations

import itertools
import math
from collections import Counter

import numpy as np
from scipy.linalg import eigh
from scipy.linalg import eigh as sp_eigh

# ---------------------------------------------------------------------------
# Graph, Q0, closed-neighbourhood confusability
# ---------------------------------------------------------------------------
N7 = 7
NV = 49
VERTICES = [(a, b) for a in range(N7) for b in range(N7)]
VIDX = {v: i for i, v in enumerate(VERTICES)}
VERT_INDEX = VIDX
QVERTS = [(0, 0), (0, 1), (1, 0), (1, 1)]
QIDX = [VIDX[v] for v in QVERTS]
QSET = set(QIDX)
IN_Q = np.array([u in QSET for u in range(NV)], dtype=bool)


def norm7(x):
    return min(x % 7, (-x) % 7)


def vertex_orbit(dx, dy):
    a, b = norm7(dx), norm7(dy)
    return (min(a, b), max(a, b))


ORBITS = sorted({vertex_orbit(x, y) for x in range(7) for y in range(7)})
OIDX = {o: i for i, o in enumerate(ORBITS)}
N_ORBITS = len(ORBITS)
ORBIT_COUNTS = np.array(
    [sum(vertex_orbit(x, y) == o for x in range(7) for y in range(7)) for o in ORBITS],
    dtype=float,
)
assert N_ORBITS == 10 and ORBIT_COUNTS.sum() == 49

ADJ = np.zeros((NV, NV), dtype=bool)
for i, (x1, y1) in enumerate(VERTICES):
    for j, (x2, y2) in enumerate(VERTICES):
        if i != j and max(norm7(x2 - x1), norm7(y2 - y1)) <= 1:
            ADJ[i, j] = True
CLOSED = ADJ.copy()
np.fill_diagonal(CLOSED, True)
assert CLOSED.sum() == 49 * 9


# ---------------------------------------------------------------------------
# Old degree-3 moment parameterization (392 real variables at m=11)
# ---------------------------------------------------------------------------
def _canon_vertex_triple(u, v, w):
    d1 = ((v[0] - u[0]) % 7, (v[1] - u[1]) % 7)
    d2 = ((w[0] - u[0]) % 7, (w[1] - u[1]) % 7)
    best = None
    for s1 in (1, -1):
        for s2 in (1, -1):
            for sw in (0, 1):
                def g(z):
                    aa = (z[0] * s1) % 7
                    bb = (z[1] * s2) % 7
                    return (bb, aa) if sw else (aa, bb)
                cand = (g(d1), g(d2))
                if best is None or cand < best:
                    best = cand
    return best


def build_vertex_triple_data():
    vo = np.zeros((NV, NV, NV), dtype=np.int32)
    v_index = {}
    v_reps = []
    for iu in range(NV):
        for iv in range(NV):
            for iw in range(NV):
                c = _canon_vertex_triple(VERTICES[iu], VERTICES[iv], VERTICES[iw])
                if c not in v_index:
                    v_index[c] = len(v_index)
                    v_reps.append((iu, iv, iw))
                vo[iu, iv, iw] = v_index[c]
    VO = len(v_index)
    cyc_index = {}
    cyc_reps = []
    same_idx = np.zeros((NV, NV, NV), dtype=np.int32)
    for iu in range(NV):
        for iv in range(NV):
            for iw in range(NV):
                key = tuple(sorted((vo[iu, iv, iw], vo[iv, iw, iu], vo[iw, iu, iv])))
                if key not in cyc_index:
                    cyc_index[key] = len(cyc_index)
                    cyc_reps.append((iu, iv, iw))
                same_idx[iu, iv, iw] = cyc_index[key]
    CY = len(cyc_index)
    rev_same = np.zeros(CY, dtype=np.int32)
    for o, (iu, iv, iw) in enumerate(cyc_reps):
        rev_same[o] = same_idx[iw, iv, iu]
    rev_two = np.zeros(VO, dtype=np.int32)
    for o, (iu, iv, iw) in enumerate(v_reps):
        rev_two[o] = vo[iv, iu, iw]
    assert np.all(rev_same[rev_same] == np.arange(CY))
    assert np.all(rev_two[rev_two] == np.arange(VO))
    zero_two = np.zeros(VO, dtype=bool)
    for o, (iu, iv, iw) in enumerate(v_reps):
        zero_two[o] = bool(CLOSED[iv, iw] or CLOSED[iw, iu])
    zero_dist = np.zeros(CY, dtype=bool)
    for o, (iu, iv, iw) in enumerate(cyc_reps):
        zero_dist[o] = bool(CLOSED[iu, iv] or CLOSED[iv, iw] or CLOSED[iw, iu])
    return {
        "vo": vo, "VO": VO, "v_reps": v_reps, "same_idx": same_idx,
        "CY": CY, "cyc_reps": cyc_reps, "rev_same": rev_same,
        "rev_two": rev_two, "zero_two": zero_two, "zero_dist": zero_dist,
    }


TRIPLE = build_vertex_triple_data()
VO = TRIPLE["VO"]
CY = TRIPLE["CY"]
VO_ARR = TRIPLE["vo"]
SAME_IDX = TRIPLE["same_idx"]
REV_SAME = TRIPLE["rev_same"]
REV_TWO = TRIPLE["rev_two"]
ZERO_TWO = TRIPLE["zero_two"]
ZERO_DIST = TRIPLE["zero_dist"]
FAMILIES = ("same", "two", "dist")


def _rotate_put_singleton_last(messages, verts):
    for s in range(3):
        if sum(1 for x in messages if x == messages[s]) == 1:
            break
    r = (s - 2) % 3
    return messages[r:] + messages[:r], verts[r:] + verts[:r]


def t_orbit_of(messages, verts):
    ms = tuple(messages)
    if ms[0] == ms[1] == ms[2]:
        return ("same", int(SAME_IDX[verts[0], verts[1], verts[2]]))
    if len(set(ms)) == 2:
        ms2, vs2 = _rotate_put_singleton_last(list(ms), list(verts))
        o = int(VO_ARR[vs2[0], vs2[1], vs2[2]])
        if ZERO_TWO[o]:
            return ("two", None)
        return ("two", o)
    return ("dist", None if ZERO_DIST[int(SAME_IDX[verts[0], verts[1], verts[2]])]
            else int(SAME_IDX[verts[0], verts[1], verts[2]]))


def family_orbit_info(m):
    info = {"same": {"norb": CY, "rev": REV_SAME, "zero": np.zeros(CY, dtype=bool), "active": True}}
    if m >= 2:
        info["two"] = {"norb": VO, "rev": REV_TWO, "zero": ZERO_TWO, "active": True}
    else:
        info["two"] = {"norb": 0, "rev": np.zeros(0, dtype=int), "zero": np.zeros(0, dtype=bool), "active": False}
    if m >= 3:
        info["dist"] = {"norb": CY, "rev": REV_SAME, "zero": ZERO_DIST, "active": True}
    else:
        info["dist"] = {"norb": 0, "rev": np.zeros(0, dtype=int), "zero": np.zeros(0, dtype=bool), "active": False}
    return info


def build_old_parameterization(m):
    names = []

    def new(name):
        names.append(name)
        return len(names) - 1

    idx_p = new("p")
    idx_a = [new(f"a_{i}") for i in range(N_ORBITS)]
    idx_b = [new(f"b_{i}") for i in range(N_ORBITS)]
    info = family_orbit_info(m)
    tcode = {}
    for fam in FAMILIES:
        if not info[fam]["active"]:
            tcode[fam] = []
            continue
        norb = info[fam]["norb"]
        rev = info[fam]["rev"]
        zero = info[fam]["zero"]
        codes = [None] * norb
        for o in range(norb):
            if zero[o]:
                continue
            ro = int(rev[o])
            if ro == o:
                ir = new(f"T_{fam}_{o}_re")
                codes[o] = (ir, 1, -1, 0)
            elif o < ro:
                ir = new(f"T_{fam}_{o}_{ro}_re")
                ii = new(f"T_{fam}_{o}_{ro}_im")
                codes[o] = (ir, 1, ii, 1)
                codes[ro] = (ir, 1, ii, -1)
            else:
                assert codes[o] is not None
        tcode[fam] = codes
    npar = len(names)
    t_dense = {}
    for fam in FAMILIES:
        norb = info[fam]["norb"]
        arr = np.zeros((norb, npar), dtype=complex)
        for o in range(norb):
            code = tcode[fam][o]
            if code is None:
                continue
            ir, sr, ii, si = code
            arr[o, ir] += sr
            if ii >= 0 and si != 0:
                arr[o, ii] += 1j * si
        t_dense[fam] = arr
    return {"m": m, "npar": npar, "names": names, "idx_p": idx_p, "idx_a": idx_a,
            "idx_b": idx_b, "t_dense": t_dense, "info": info}


def tval_dense(messages, verts, par):
    fam, o = t_orbit_of(messages, verts)
    if o is None:
        return np.zeros(par["npar"], dtype=complex)
    return par["t_dense"][fam][o]


# ---------------------------------------------------------------------------
# D4(Q0) and the H0 = S_{m-1} x D4(Q0) adapted basis Q
# ---------------------------------------------------------------------------
def _affine_perm(sw, s1, s2, c1, c2):
    p = np.zeros(NV, dtype=np.int32)
    for i, (x, y) in enumerate(VERTICES):
        if sw:
            xx, yy = (s1 * y + c1) % 7, (s2 * x + c2) % 7
        else:
            xx, yy = (s1 * x + c1) % 7, (s2 * y + c2) % 7
        p[i] = VIDX[(int(xx), int(yy))]
    return p


def build_d4q0():
    """D4(Q0) elements and its 49-dim permutation matrices, aligned with the
    standard r=(x,y)->(1-y,x), s=(x,y)->(y,x) presentation."""
    # enumerate all affine automorphisms and select those stabilising Q0
    all_perms = []
    for sw in (0, 1):
        for s1 in (1, -1):
            for s2 in (1, -1):
                for c1 in range(7):
                    for c2 in range(7):
                        all_perms.append(_affine_perm(sw, s1, s2, c1, c2))
    assert len(all_perms) == 392
    qset = set(QIDX)
    stab = [p for p in all_perms if set(int(p[u]) for u in QSET) == qset]
    assert len(stab) == 8
    r = _affine_perm(1, -1, 1, 1, 0)
    s = _affine_perm(1, 1, 1, 0, 0)

    def comp(a, b):
        return a[b]

    elems = []
    for k in range(4):
        rk = np.arange(NV, dtype=np.int32)
        for _ in range(k):
            rk = comp(r, rk)
        for j in (0, 1):
            p = rk if j == 0 else comp(rk, s)
            elems.append((k, j, p))
    assert len({tuple(int(x) for x in p) for _, _, p in elems}) == 8
    assert all(any(np.array_equal(p, q) for q in stab) for _, _, p in elems)
    return r, s, elem_list(elems), stab


def elem_list(elems):
    return elems


R_D4, S_D4, D4Q_ELEMS, D4Q_STAB = build_d4q0()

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
    U = {}
    for (k, j, p) in D4Q_ELEMS:
        M = np.zeros((NV, NV))
        M[p, np.arange(NV)] = 1.0
        U[(k, j)] = M
    out = {}
    for name in ("A1", "A2", "B1", "B2", "E"):
        if name == "E":
            d = 2
            Q0 = np.zeros((NV, NV))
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
            Q = np.zeros((NV, NV))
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
assert D4Q_MULTS == {"A1": 10, "A2": 3, "B1": 6, "B2": 6, "E": 12}


def build_msg_std(K):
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


def build_group_bases(m):
    D = 1 + m * NV
    K = m - 1
    Hstd = build_msg_std(K)[:, 0] if K >= 2 else None
    groups = []
    for name in ("A1", "A2", "B1", "B2", "E"):
        bd = D4Q_BASES[name]
        c = bd["c"]
        V0 = bd["V"][0]
        # S_{m-1}-trivial
        b = (1 if name == "A1" else 0) + 2 * c
        Q = np.zeros((D, b))
        off = 0
        if name == "A1":
            Q[0, 0] = 1.0
            off = 1
        for mu in range(c):
            Q[1 + 0 * NV + np.arange(NV), off + mu] = V0[:, mu]
            for j in range(1, m):
                Q[1 + j * NV + np.arange(NV), off + c + mu] = V0[:, mu] / np.sqrt(K)
        groups.append({"name": name + "_triv", "irrep": name, "sector": "triv",
                       "Q": Q, "b": b, "c": c, "dimrho": bd["dim"]})
        # S_{m-1}-standard (one Helmert copy)
        if K >= 2:
            Qs = np.zeros((D, c))
            for mu in range(c):
                for j in range(1, m):
                    Qs[1 + j * NV + np.arange(NV), mu] = Hstd[j - 1] * V0[:, mu]
            groups.append({"name": name + "_std", "irrep": name, "sector": "std",
                           "Q": Qs, "b": c, "c": c, "dimrho": bd["dim"]})
    return groups


# ---------------------------------------------------------------------------
# Orbits and 4957-variable layout (old + X20 + E1463 + T3082)
# ---------------------------------------------------------------------------
def build_orbits(m):
    M = m * NV
    msg = np.repeat(np.arange(m), NV)
    vert = np.tile(np.arange(NV), m)
    xs = np.array([VERTICES[u][0] for u in range(NV)], dtype=int)
    ys = np.array([VERTICES[u][1] for u in range(NV)], dtype=int)
    dxv = (xs[None, :] - xs[:, None]) % 7
    dyv = (ys[None, :] - ys[:, None]) % 7
    adx = np.minimum(dxv, (-dxv) % 7)
    ady = np.minimum(dyv, (-dyv) % 7)
    a = np.minimum(adx, ady)
    b = np.maximum(adx, ady)
    perms = D4Q_STAB
    vpair = np.full((NV, NV), -1, dtype=np.int32)
    vpair_reps = []
    for u in range(NV):
        for v in range(NV):
            if vpair[u, v] >= 0:
                continue
            oid = len(vpair_reps)
            vpair_reps.append((u, v))
            for p in perms:
                vpair[int(p[u]), int(p[v])] = oid
    assert len(vpair_reps) == 325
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
    same_msg = (ii == jj)
    x_key = same_msg.astype(int) * 100 + a[vert[:, None], vert[None, :]] * 10 + b[vert[:, None], vert[None, :]]
    uk, inv = np.unique(x_key.ravel(), return_inverse=True)
    orbX = inv.reshape(M, M).astype(np.int32)
    assert len(uk) == 20
    comb = cat.astype(np.int32) * 325 + vpair[np.ix_(vert, vert)].astype(np.int32)
    u2, inv2 = np.unique(comb.ravel(), return_inverse=True)
    orbTE = inv2.reshape(M, M).astype(np.int32)
    nte = len(u2)
    assert nte == 5 * 325
    flat = orbTE.ravel()
    order = np.argsort(flat, kind="stable")
    starts = np.searchsorted(flat[order], np.arange(nte))
    rep_idx = order[starts]
    rep_s = (rep_idx // M).astype(int)
    rep_t = (rep_idx % M).astype(int)
    t_zero_site = (msg != 0) & IN_Q[vert]
    e_zero_pair = ((msg[:, None] != 0) & IN_Q[vert][:, None]) | (
        (msg[None, :] != 0) & IN_Q[vert][None, :]
    )
    t_zero = np.array([bool(t_zero_site[rep_t[o]]) for o in range(nte)])
    e_zero = np.array([bool(e_zero_pair[rep_s[o], rep_t[o]]) for o in range(nte)])
    # uniformity checks across orbit
    counts = np.bincount(flat, minlength=nte)
    tsum = np.bincount(flat, weights=t_zero_site[flat % M].astype(float), minlength=nte)
    esum = np.bincount(flat, weights=e_zero_pair.astype(float).ravel(), minlength=nte)
    assert np.all((tsum == 0) | (tsum == counts)), "t_zero not uniform per orbit"
    assert np.all((esum == 0) | (esum == counts)), "e_zero not uniform per orbit"
    swap = np.array([int(orbTE[rep_t[o], rep_s[o]]) for o in range(nte)], dtype=np.int32)
    assert np.all(swap[swap] == np.arange(nte))
    return {"m": m, "M": M, "msg": msg, "vert": vert, "orbX": orbX, "orbTE": orbTE,
            "nte": nte, "rep_s": rep_s, "rep_t": rep_t, "t_zero": t_zero,
            "e_zero": e_zero, "swap": swap, "vpair": vpair, "uk": uk,
            "u2": u2, "counts": counts}


def build_layout(m, orb):
    par_old = build_old_parameterization(m)
    nold = par_old["npar"]
    nte = orb["nte"]
    nX = 20
    idxX = {o: nold + o for o in range(nX)}
    nextp = nold + nX
    E_param = {}
    partner = orb["swap"]
    ez = orb["e_zero"]
    active_E = [o for o in range(nte) if not ez[o]]
    assigned = set()
    for o in active_E:
        if o in assigned:
            continue
        p = int(partner[o])
        assert not ez[p]
        if p == o:
            v = nextp
            nextp += 1
            E_param[o] = [(v, 1.0)]
            assigned.add(o)
        else:
            re = nextp
            im = nextp + 1
            nextp += 2
            E_param[o] = [(re, 1.0), (im, 1.0j)]
            E_param[p] = [(re, 1.0), (im, -1.0j)]
            assigned.add(o)
            assigned.add(p)
    nE_real = nextp - (nold + nX)
    offT = nextp
    T_param = {}
    tz = orb["t_zero"]
    active_T = [o for o in range(nte) if not tz[o]]
    for o in active_T:
        re = nextp
        im = nextp + 1
        nextp += 2
        T_param[o] = [(re, 1.0), (im, 1.0j)]
    nT_real = nextp - offT
    assert nextp == 4957, nextp
    return {"m": m, "par_old": par_old, "nold": nold, "nX": nX, "nE_real": nE_real,
            "nT_real": nT_real, "npar": nextp, "offset_X": nold,
            "offset_E": nold + nX, "offset_T": offT, "idxX": idxX,
            "E_param": E_param, "T_param": T_param,
            "active_E": active_E, "active_T": active_T,
            "zero_E": int(ez.sum()), "zero_T": int(tz.sum())}


def build_old_functionals(m, layout, orb):
    par = layout["par_old"]
    nold = layout["nold"]
    idx_a = par["idx_a"]
    counts = ORBIT_COUNTS
    tval = tval_dense
    v0 = VERT_INDEX[(0, 0)]
    zero = np.zeros(nold, dtype=complex)

    cH2 = np.zeros(nold, dtype=complex)
    for d in range(N_ORBITS):
        cH2[idx_a[d]] += NV * counts[d]

    cHA = np.zeros(nold, dtype=complex)
    for d in range(N_ORBITS):
        cHA[idx_a[d]] += 4.0 * counts[d]

    cA2 = np.zeros(nold, dtype=complex)
    for ui in QIDX:
        for vi in QIDX:
            dx = (VERTICES[vi][0] - VERTICES[ui][0]) % 7
            dy = (VERTICES[vi][1] - VERTICES[ui][1]) % 7
            d = OIDX[vertex_orbit(dx, dy)]
            cA2[idx_a[d]] += 1.0

    cH2A = np.zeros(nold, dtype=complex)
    for u in range(NV):
        for up in range(NV):
            cH2A += tval((0, 0, 0), (u, up, v0), par)

    cAA1_rel = np.zeros((2, NV, nold), dtype=complex)
    for catj, j in ((0, 0), (1, 1)):
        for v in range(NV):
            s = np.zeros(nold, dtype=complex)
            for u in QIDX:
                for up in QIDX:
                    s += tval((0, 0, j), (u, up, v), par)
            cAA1_rel[catj, v] = s

    cHA1_rel = np.zeros((2, NV, nold), dtype=complex)
    for catj, j in ((0, 0), (1, 1)):
        for v in range(NV):
            s = np.zeros(nold, dtype=complex)
            for p in range(NV):
                for u in QIDX:
                    s += tval((0, 0, j), (p, u, v), par)
            cHA1_rel[catj, v] = s

    cAH1_rel = np.zeros((2, NV, nold), dtype=complex)
    for catj, j in ((0, 0), (1, 1)):
        for v in range(NV):
            s = np.zeros(nold, dtype=complex)
            for p in range(NV):
                for u in QIDX:
                    s += tval((j, 0, 0), (v, p, u), par)
            cAH1_rel[catj, v] = s

    return {"cH2": cH2, "cHA": cHA, "cA2": cA2, "cH2A": cH2A,
            "cAA1_rel": cAA1_rel, "cHA1_rel": cHA1_rel, "cAH1_rel": cAH1_rel}


# ---------------------------------------------------------------------------
# Full 1080x1080 K_V(x) from moments
# ---------------------------------------------------------------------------
class MomentModel:
    def __init__(self, m=11):
        self.m = m
        self.orb = build_orbits(m)
        self.layout = build_layout(m, self.orb)
        self.funcs = build_old_functionals(m, self.layout, self.orb)
        self.old = self.layout["par_old"]
        self.msg = self.orb["msg"]
        self.vert = self.orb["vert"]
        self.M = self.orb["M"]
        self.W = 1 + m * NV
        # site-pair static matrices
        self.same = (self.msg[:, None] == self.msg[None, :])
        self.vpmat = self.orb["vpair"][np.ix_(self.vert, self.vert)]
        self.orbX_site = self.orb["orbX"]
        self.orbTE_site = self.orb["orbTE"]
        self.idx_a = self.old["idx_a"]
        self.idx_p = self.old["idx_p"]

    def old_scalar(self, x, vec):
        return complex(np.dot(vec, x[: self.layout["nold"]]))

    def T_values(self, x):
        Tval = np.zeros(self.orb["nte"], dtype=complex)
        for o, terms in self.layout["T_param"].items():
            s = 0.0 + 0.0j
            for pidx, coef in terms:
                s += coef * x[pidx]
            Tval[o] = s
        return Tval

    def E_values(self, x):
        Eval = np.zeros(self.orb["nte"], dtype=complex)
        for o, terms in self.layout["E_param"].items():
            s = 0.0 + 0.0j
            for pidx, coef in terms:
                s += coef * x[pidx]
            Eval[o] = s
        return Eval

    def build_K(self, x):
        """Return (K, parts) with K 1080x1080 complex Hermitian."""
        m = self.m
        N = NV
        x = np.asarray(x)
        assert x.shape == (4957,)
        xold = x[: self.layout["nold"]]
        f = self.funcs
        cH2 = complex(np.dot(f["cH2"], xold))
        cHA = complex(np.dot(f["cHA"], xold))
        cA2 = complex(np.dot(f["cA2"], xold))
        cH2A = complex(np.dot(f["cH2A"], xold))

        cHA1_rel = f["cHA1_rel"]
        cAH1_rel = f["cAH1_rel"]
        cAA1_rel = f["cAA1_rel"]
        # per-vertex old functionals (independent of message by S_m)
        cHA1V = np.array([np.dot(cHA1_rel[0, v] + (m - 1) * cHA1_rel[1, v], xold)
                          for v in range(N)])
        cAH1V = np.array([np.dot(cAH1_rel[0, v] + (m - 1) * cAH1_rel[1, v], xold)
                          for v in range(N)])
        cAA1V = np.array([np.dot(cAA1_rel[0, v] + (m - 1) * cAA1_rel[1, v], xold)
                          for v in range(N)])

        Xval = x[392:412].astype(complex)

        Tval = self.T_values(x)
        Eval = self.E_values(x)
        vp = self.vpmat
        same = self.same
        HA_sites = np.where(
            same,
            Tval[0 * 325 + vp] + (m - 1) * Tval[3 * 325 + vp],
            Tval[1 * 325 + vp] + Tval[2 * 325 + vp] + (m - 2) * Tval[4 * 325 + vp],
        )
        AA_sites = np.where(
            same,
            Eval[0 * 325 + vp] + (m - 1) * Eval[3 * 325 + vp],
            Eval[1 * 325 + vp] + Eval[2 * 325 + vp] + (m - 2) * Eval[4 * 325 + vp],
        )
        HH_sites = Xval[self.orbX_site]

        W = self.W
        HH = np.zeros((W, W), dtype=complex)
        HA = np.zeros((W, W), dtype=complex)
        AA = np.zeros((W, W), dtype=complex)
        HH[0, 0] = cH2
        HH[0, 1:] = cH2A
        HH[1:, 0] = np.conj(cH2A)
        HH[1:, 1:] = HH_sites
        HA[0, 0] = m * cHA
        HA[0, 1:] = cHA1V[self.vert]
        HA[1:, 0] = cAH1V[self.vert]
        HA[1:, 1:] = HA_sites
        AA[0, 0] = m * cA2
        AA[0, 1:] = cAA1V[self.vert]
        AA[1:, 0] = np.conj(cAA1V[self.vert])
        AA[1:, 1:] = AA_sites
        K = np.block([[HH, HA], [HA.conj().T, AA]])
        return K, {"HH": HH, "HA": HA, "AA": AA, "cH2": cH2, "cHA": cHA,
                   "cA2": cA2, "cH2A": cH2A, "cHA1V": cHA1V, "cAH1V": cAH1V,
                   "cAA1V": cAA1V, "Tval": Tval, "Eval": Eval}

    def direct_HA0_site_difference(self, x, j=1):
        """Cross-check lead's message-independent formula for tau(H V_Q A_{j,v})
        against the direct definition summing over messages and Q0, for j!=0."""
        raise NotImplementedError


# ---------------------------------------------------------------------------
# Realified svec utilities (upper triangle, sqrt2, complex Hermitian -> real)
# ---------------------------------------------------------------------------
SQ2 = math.sqrt(2.0)


def realify_complex(K):
    nc = K.shape[0]
    Re = K.real
    Im = K.imag
    return np.block([[Re, -Im], [Im, Re]])


def svec_upper_real(M):
    n = M.shape[0]
    out = []
    for i in range(n):
        for j in range(i, n):
            v = M[i, j]
            out.append(v * SQ2 if i != j else v)
    return np.array(out)


def svec_upper_complex_hermitian(K):
    """svec of the realified complex Hermitian K (row-major upper triangle,
    sqrt2 off-diagonal), matching the exported block convention."""
    R = realify_complex(K)
    return svec_upper_real(R)


def svec_to_matrix(v, n):
    """Inverse of svec_upper_real: v length n(n+1)/2 -> n x n symmetric."""
    M = np.zeros((n, n), dtype=float)
    r = 0
    for i in range(n):
        for j in range(i, n):
            val = v[r] / SQ2 if i != j else v[r]
            M[i, j] = val
            M[j, i] = val
            r += 1
    return M


# ---------------------------------------------------------------------------
# Independent projection onto the 10 H0 isotypic blocks
# ---------------------------------------------------------------------------
def project_K_blocks(K, groups, m=11):
    """Project full 1080x1080 K onto the H0 isotypic blocks.

    Returns list of dicts with complex reduced matrix (2b x 2b), realified
    matrix (4b x 4b), svec vector, and group info.
    """
    out = []
    for g in groups:
        Q = g["Q"]
        b = g["b"]
        Qbig = np.zeros((2 * Q.shape[0], 2 * b))
        Qbig[: Q.shape[0], :b] = Q
        Qbig[Q.shape[0]:, b:] = Q
        Kred = Qbig.conj().T @ K @ Qbig
        Kred = 0.5 * (Kred + Kred.conj().T)
        Rreal = realify_complex(Kred)
        svec = svec_upper_real(Rreal)
        copies = g["dimrho"] * (1 if g["sector"] == "triv" else (m - 2))
        out.append({"name": g["name"], "b": b, "nreal": 4 * b,
                    "rows": len(svec), "Kred": Kred, "Rreal": Rreal,
                    "svec": svec, "copies": copies,
                    "Q": Q, "dimrho": g["dimrho"], "sector": g["sector"],
                    "irrep": g["irrep"]})
    return out
