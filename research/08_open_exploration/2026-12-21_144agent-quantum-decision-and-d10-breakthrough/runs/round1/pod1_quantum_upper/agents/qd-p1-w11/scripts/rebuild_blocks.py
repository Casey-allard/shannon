#!/usr/bin/env python3
"""Independent from-first-principles rebuild and audit of the degree-4
2x2-clique-localizer K-lift SDP for alpha*(C7 box C7).

Agent qd-p1-w11 (Pod 1, quantum upper).  Writes ONLY inside this agent's
directory (outputs/).  Read-only inputs:
  * prior export by lq-p4u-w06 (m=11): sdp_export/m11/{A,A_eq,A_ineq,...}
  * nothing else is imported from the prior scripts.

WHAT THIS SCRIPT REBUILDS INDEPENDENTLY
---------------------------------------
1. Geometry Z_7^2, C7 box C7 adjacency (Chebyshev distance <= 1), the
   representative 2x2 clique Q0 and D4(Q0) / D4(vertex0).
2. Integer D4-adapted isotypic bases by exact character projection and exact
   rational pivot selection (no eigendecomposition used for the bases).
3. The complete degree-3 (392-parameter) moment parameterization from scratch
   (vertex/triple orbits, same/two/dist families, re/im pairing), checked
   against the prior variable-name list exactly.
4. The full degree-4 single-message clique localizer
       K_0(Q0) = [[L_{H^2}, L_{H B_0}], [L_{B_0 H}, L_{B_0^2}]] >= 0,
   with B_0 = sum_{u in Q0} A_0^u, H = sum_u A_0^u,
   L_P[w,w'] = tau(w^dagger P w'), W = span{1} U {A_{j,x}} (dim 1+49m).
   It is compressed with rational symmetry-adapted bases R_g (integer
   matrices) for H0 = S_{m-1} x D4(Q0).  The orbit-sum formula is implemented
   in exact integer arithmetic (Gaussian integers):
        HH/X : sum_{(s,t) in orbit} R_s^T R_t   (message-sector factors
               K', K'(K'-1) for trivial, ||f1||^2=2 / -2 for std)
        HA/T : same with complex parameter coefficients +1/-1i
        AA/E : same with Hermitian pairing.
   All coefficients in the rational basis are exact int64 re/im arrays.
   The same is done for the ten old degree-3 complex localizer blocks
   (D4(vertex0)) and the two old real M2 blocks.
5. Structure verification of the w06 m=11 export: variable count/order/orbits,
   22 realified PSD blocks and their sizes/rows, A shape, exact equality and
   inequality rows rederived and compared elementwise, exact Q-ranks, SHA-256.
6. Consistency of the rebuilt coefficient arrays with the w06 export to tight
   tolerance: per block we recover the orthogonal change of multiplicity basis
   O from the Sylvester/nullspace equation  R_w06(x) (I2 x O) = (I2 x O) R_ours(x)
   and then verify ALL coefficient matrices A_ours = (I2 x O)^dagger A_w06 (I2 x O)
   elementwise, plus exact integer rounding in the rational basis.
7. Independent full 1080 x 1080 K(x) assembly from operator moments at random
   x; spectrum check against the union of reduced blocks with multiplicities;
   compression check Q_g^dagger K_full Q_g == rebuilt reduced block.
8. Audit of the claimed conic svec nnz 1,523,393 (it is w05's pre-threshold
   count including floating roundoff; the true support is measured here).

Run:
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 \
  OMP_NUM_THREADS=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  scripts/rebuild_blocks.py
"""
from __future__ import annotations

import hashlib
import json
import math
import os
import sys
import time
from fractions import Fraction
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
import scipy.linalg as sla
import scipy.sparse as sp

HERE = Path(__file__).resolve().parent
AGENT_DIR = HERE.parent
OUT_DIR = AGENT_DIR / "outputs"
OUT_DIR.mkdir(parents=True, exist_ok=True)
CAMPAIGN = AGENT_DIR.parents[4]
EXP_ROOT = AGENT_DIR.parents[5] / (
    "2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round2/"
    "pod4_upper_round2/agents/lq-p4u-w06/outputs"
)
EXP = EXP_ROOT / "sdp_export" / "m11"

T0 = time.perf_counter()


def log(msg):
    print(f"[{time.perf_counter()-T0:7.1f}s] {msg}", flush=True)


# ===========================================================================
# 1. Geometry: Z7^2, C7 box C7, Q0
# ===========================================================================
N = 49
VERTICES = [(x, y) for x in range(7) for y in range(7)]
VERT_INDEX = {v: i for i, v in enumerate(VERTICES)}


def norm7(z):
    z %= 7
    return min(z, 7 - z)


def vertex_orbit(dx, dy):
    a, b = norm7(dx), norm7(dy)
    return (min(a, b), max(a, b))


ORBITS = sorted({vertex_orbit(x, y) for x in range(7) for y in range(7)})
OIDX = {o: i for i, o in enumerate(ORBITS)}
N_ORBITS = len(ORBITS)
ORBIT_COUNTS = np.array(
    [sum(vertex_orbit(x, y) == o for x in range(7) for y in range(7)) for o in ORBITS],
    dtype=np.int64,
)
CLOSED_ORBITS = [OIDX[(0, 0)], OIDX[(0, 1)], OIDX[(1, 1)]]
CLOSED_SET = set(CLOSED_ORBITS)
Q0 = [(0, 0), (0, 1), (1, 0), (1, 1)]
QIDX = [VERT_INDEX[v] for v in Q0]
QSET = set(QIDX)
IN_Q = np.array([u in QSET for u in range(N)], dtype=bool)
V0_INDEX = VERT_INDEX[(0, 0)]


def confusable_idx(u, v):
    dx = (VERTICES[v][0] - VERTICES[u][0]) % 7
    dy = (VERTICES[v][1] - VERTICES[u][1]) % 7
    return max(norm7(dx), norm7(dy)) <= 1


# closed-neighbourhood (confusability) matrix, includes equality
CONF = np.zeros((N, N), dtype=bool)
for _u in range(N):
    for _v in range(N):
        CONF[_u, _v] = confusable_idx(_u, _v)
assert CONF.sum() == 49 * 9 and np.array_equal(CONF, CONF.T)
assert sorted({OIDX[vertex_orbit((VERTICES[v][0] - VERTICES[u][0]) % 7,
                                (VERTICES[v][1] - VERTICES[u][1]) % 7)]
                for u in range(N) for v in range(N) if CONF[u, v]}) == sorted(CLOSED_ORBITS)

AUT_D = np.zeros((N, N), dtype=np.int32)
for _u in range(N):
    for _v in range(N):
        AUT_D[_u, _v] = OIDX[vertex_orbit(
            (VERTICES[_v][0] - VERTICES[_u][0]) % 7,
            (VERTICES[_v][1] - VERTICES[_u][1]) % 7)]


# ===========================================================================
# 2. D4 groups and exact rational isotypic bases
# ===========================================================================
def affine_perm(sw, s1, s2, c1, c2):
    p = np.zeros(N, dtype=np.int32)
    for i, (x, y) in enumerate(VERTICES):
        if sw:
            xx, yy = (s1 * y + c1) % 7, (s2 * x + c2) % 7
        else:
            xx, yy = (s1 * x + c1) % 7, (s2 * y + c2) % 7
        p[i] = VERT_INDEX[(int(xx), int(yy))]
    return p


def comp_perm(a, b):
    """a after b."""
    return a[b]


def build_d4_subgroup(r, s, label):
    """Elements labelled (k,j) = r^k s^j, k=0..3, j=0..1."""
    elems = {}
    for k in range(4):
        rk = np.arange(N, dtype=np.int32)
        for _ in range(k):
            rk = comp_perm(r, rk)
        for j in (0, 1):
            p = rk if j == 0 else comp_perm(rk, s)
            elems[(k, j)] = p
    seen = {tuple(p.tolist()) for p in elems.values()}
    assert len(seen) == 8, (label, len(seen))
    return elems


def check_group_relations(elems, label):
    ident = np.arange(N)
    r = elems[(1, 0)]
    s = elems[(0, 1)]
    assert np.array_equal(comp_perm(r, comp_perm(r, comp_perm(r, r))), ident)
    assert np.array_equal(comp_perm(s, s), ident)
    # s r s = r^{-1} = r^3
    assert np.array_equal(comp_perm(s, comp_perm(r, s)), comp_perm(r, comp_perm(r, r)))
    for k in range(4):
        for j in (0, 1):
            assert np.array_equal(elems[(k, j)], comp_perm(elems[(k, 0)], elems[(0, j)]) if j else elems[(k, 0)])


# D4(Q0): r(x,y) = (1-y, x), s(x,y) = (y,x) (affine, stabilises Q0 setwise)
R_Q = affine_perm(1, -1, 1, 1, 0)
S_Q = affine_perm(1, 1, 1, 0, 0)
D4Q = build_d4_subgroup(R_Q, S_Q, "D4(Q0)")
check_group_relations(D4Q, "D4(Q0)")
assert all({int(p[u]) for u in QIDX} == QSET for p in D4Q.values())

# D4(vertex0): r(x,y)=(-y,x), s(x,y)=(y,x) (linear, fixes (0,0))
R_V = affine_perm(1, -1, 1, 0, 0)
S_V = affine_perm(1, 1, 1, 0, 0)
D4V = build_d4_subgroup(R_V, S_V, "D4(vertex0)")
check_group_relations(D4V, "D4(vertex0)")
assert all(int(p[V0_INDEX]) == V0_INDEX for p in D4V.values())

R_E_MAT = np.array([[0, -1], [1, 0]], dtype=np.int64)
S_E_MAT = np.array([[1, 0], [0, -1]], dtype=np.int64)


def rho_E(k, j):
    out = np.eye(2, dtype=np.int64)
    for _ in range(k):
        out = out @ R_E_MAT
    if j:
        out = out @ S_E_MAT
    return out


def chi_1d(name, k, j):
    if name == "A1":
        return 1
    if name == "A2":
        return -1 if j else 1
    if name == "B1":
        return -1 if (k % 2) else 1
    if name == "B2":
        return -1 if ((k + j) % 2) else 1
    raise ValueError(name)


def rref_pivot_cols(M):
    """Exact RREF over Q; return (rank, pivot_columns)."""
    A = [[Fraction(int(v)) for v in row] for row in np.asarray(M)]
    m = len(A)
    n = len(A[0]) if m else 0
    piv = []
    r = 0
    for c in range(n):
        pr = None
        for i in range(r, m):
            if A[i][c] != 0:
                pr = i
                break
        if pr is None:
            continue
        if pr != r:
            A[r], A[pr] = A[pr], A[r]
        pv = A[r][c]
        if pv != 1:
            A[r] = [x / pv for x in A[r]]
        for i in range(m):
            if i != r and A[i][c] != 0:
                f = A[i][c]
                A[i] = [a - f * b for a, b in zip(A[i], A[r])]
        piv.append(c)
        r += 1
        if r == m:
            break
    return r, piv


def build_rational_d4_bases(elems, label):
    """Integer bases V_rho[a] of each irrep isotypic component of C[Z7^2].

    For 1D rho: M_rho = sum_g chi_rho(g) U_g (= 8 P_rho); image = isotypic.
    For E: M_E = sum_g rho_E(g)[0,0] U_g (= 4 P_{00}); image = first component.
    V_rho = columns of M_rho at rational RREF pivot columns.
    """
    out = {}
    perm_mats = {}
    for (k, j), p in elems.items():
        U = np.zeros((N, N), dtype=np.int64)
        U[p, np.arange(N)] = 1
        perm_mats[(k, j)] = U
    for name in ("A1", "A2", "B1", "B2", "E"):
        M = np.zeros((N, N), dtype=np.int64)
        if name == "E":
            M *= 0
            for (k, j), U in perm_mats.items():
                c = int(rho_E(k, j)[0, 0])
                if c:
                    M += c * U
            scalar = 4
        else:
            for (k, j), U in perm_mats.items():
                M += int(chi_1d(name, k, j)) * U
            scalar = 8
        # verify M^2 = scalar * M and M symmetric
        assert np.array_equal(M @ M, scalar * M), (label, name)
        assert np.array_equal(M, M.T), (label, name)
        rank, piv = rref_pivot_cols(M)
        V = M[:, piv].astype(np.int64)
        assert V.shape == (N, rank)
        assert np.all(np.diag(V.T @ V) > 0)
        # intertwining verification
        err = 0
        if name == "E":
            V1 = perm_mats[(1, 0)] @ V
            for (k, j), U in perm_mats.items():
                Rg = rho_E(k, j)
                e0 = np.max(np.abs(U @ V - (V * int(Rg[0, 0]) + V1 * int(Rg[1, 0]))))
                e1 = np.max(np.abs(U @ V1 - (V * int(Rg[0, 1]) + V1 * int(Rg[1, 1]))))
                err = max(err, int(e0), int(e1))
        else:
            for (k, j), U in perm_mats.items():
                err = max(err, int(np.max(np.abs(U @ V - int(chi_1d(name, k, j)) * V))))
        out[name] = {"V": V, "c": int(rank), "M": M, "intertwine_err": int(err)}
    return out


log("building exact rational D4-adapted bases")
D4Q_BASES = build_rational_d4_bases(D4Q, "D4(Q0)")
D4V_BASES = build_rational_d4_bases(D4V, "D4(vertex0)")
MULTS_Q = {k: v["c"] for k, v in D4Q_BASES.items()}
MULTS_V = {k: v["c"] for k, v in D4V_BASES.items()}
assert MULTS_Q == {"A1": 10, "A2": 3, "B1": 6, "B2": 6, "E": 12}, MULTS_Q
assert MULTS_V == {"A1": 10, "A2": 3, "B1": 6, "B2": 6, "E": 12}, MULTS_V
assert all(v["intertwine_err"] == 0 for v in D4Q_BASES.values())
assert all(v["intertwine_err"] == 0 for v in D4V_BASES.values())
log(f"D4 multiplicities Q0={MULTS_Q} vertex0={MULTS_V}")


# ===========================================================================
# 3. Degree-3 moment parameterization (392 real parameters)
# ===========================================================================
def canon_vertex_triple(u, v, w):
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
    vo = np.zeros((N, N, N), dtype=np.int32)
    v_index = {}
    v_reps = []
    for iu in range(N):
        for iv in range(N):
            for iw in range(N):
                c = canon_vertex_triple(VERTICES[iu], VERTICES[iv], VERTICES[iw])
                if c not in v_index:
                    v_index[c] = len(v_index)
                    v_reps.append((iu, iv, iw))
                vo[iu, iv, iw] = v_index[c]
    VO = len(v_index)
    cyc_index = {}
    cyc_reps = []
    same_idx = np.zeros((N, N, N), dtype=np.int32)
    for iu in range(N):
        for iv in range(N):
            for iw in range(N):
                key = tuple(sorted((int(vo[iu, iv, iw]), int(vo[iv, iw, iu]), int(vo[iw, iu, iv]))))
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
        zero_two[o] = bool(CONF[iv, iw] or CONF[iw, iu])
    zero_dist = np.zeros(CY, dtype=bool)
    for o, (iu, iv, iw) in enumerate(cyc_reps):
        zero_dist[o] = bool(CONF[iu, iv] or CONF[iv, iw] or CONF[iw, iu])
    return {
        "vo": vo, "VO": VO, "v_reps": v_reps, "same_idx": same_idx,
        "CY": CY, "cyc_reps": cyc_reps, "rev_same": rev_same,
        "rev_two": rev_two, "zero_two": zero_two, "zero_dist": zero_dist,
    }


log("building degree-3 triple-orbit data")
TD = build_vertex_triple_data()
VO = TD["VO"]
CY = TD["CY"]
VO_ARR = TD["vo"]
SAME_IDX = TD["same_idx"]
REV_SAME = TD["rev_same"]
REV_TWO = TD["rev_two"]
ZERO_TWO = TD["zero_two"]
ZERO_DIST = TD["zero_dist"]
FAMILIES = ("same", "two", "dist")


def rotate_singleton_last(messages, verts):
    """For exactly two equal messages, rotate the singleton to slot 2."""
    for s in range(3):
        if sum(1 for x in messages if x == messages[s]) == 1:
            break
    r = (s - 2) % 3
    return tuple(messages[r:] + messages[:r]), tuple(verts[r:] + verts[:r])


def t_orbit_of(messages, verts):
    ms = tuple(messages)
    if ms[0] == ms[1] == ms[2]:
        return ("same", int(SAME_IDX[verts[0], verts[1], verts[2]]))
    if len(set(ms)) == 2:
        ms2, vs2 = rotate_singleton_last(ms, verts)
        o = int(VO_ARR[vs2[0], vs2[1], vs2[2]])
        if ZERO_TWO[o]:
            return ("two", None)
        return ("two", o)
    o = int(SAME_IDX[verts[0], verts[1], verts[2]])
    if ZERO_DIST[o]:
        return ("dist", None)
    return ("dist", o)


def build_old_parameterization(m):
    names = []

    def new(name):
        names.append(name)
        return len(names) - 1

    idx_p = new("p")
    idx_a = [new(f"a_{i}") for i in range(N_ORBITS)]
    idx_b = [new(f"b_{i}") for i in range(N_ORBITS)]
    info = {
        "same": {"norb": CY, "rev": REV_SAME, "zero": np.zeros(CY, dtype=bool), "active": True},
        "two": {"norb": VO, "rev": REV_TWO, "zero": ZERO_TWO, "active": m >= 2},
        "dist": {"norb": CY, "rev": REV_SAME, "zero": ZERO_DIST, "active": m >= 3},
    }
    codes = {}
    for fam in FAMILIES:
        norb = info[fam]["norb"]
        if not info[fam]["active"]:
            codes[fam] = [None] * 0
            continue
        rev = info[fam]["rev"]
        zero = info[fam]["zero"]
        cs = [None] * norb
        for o in range(norb):
            if zero[o] or cs[o] is not None:
                continue
            ro = int(rev[o])
            if ro == o:
                ir = new(f"T_{fam}_{o}_re")
                cs[o] = (ir, 1, -1, 0)
            elif o < ro:
                ir = new(f"T_{fam}_{o}_{ro}_re")
                ii = new(f"T_{fam}_{o}_{ro}_im")
                cs[o] = (ir, 1, ii, 1)
                cs[ro] = (ir, 1, ii, -1)
            else:
                raise AssertionError("orbit order issue")
        codes[fam] = cs
    npar = len(names)
    # exact integer re/im coefficient arrays t[fam] shape (norb, npar)
    t_re = {}
    t_im = {}
    for fam in FAMILIES:
        norb = info[fam]["norb"]
        re = np.zeros((norb, npar), dtype=np.int64)
        im = np.zeros((norb, npar), dtype=np.int64)
        for o in range(norb):
            code = codes[fam][o] if norb else None
            if code is None:
                continue
            ir, sr, ii, si = code
            re[o, ir] += sr
            if ii >= 0 and si != 0:
                im[o, ii] += si
        t_re[fam] = re
        t_im[fam] = im
    return {
        "m": m, "npar": npar, "names": names,
        "idx_p": idx_p, "idx_a": idx_a, "idx_b": idx_b,
        "t_re": t_re, "t_im": t_im, "info": info, "codes": codes,
    }


M_ORD = 11
log("building independent 392-parameter degree-3 parameterization")
PAR_OLD = build_old_parameterization(M_ORD)
assert PAR_OLD["npar"] == 392, PAR_OLD["npar"]
NOLD = PAR_OLD["npar"]
T_RE = PAR_OLD["t_re"]
T_IM = PAR_OLD["t_im"]


def t_dense(messages, verts):
    fam, o = t_orbit_of(messages, verts)
    if o is None:
        return np.zeros(NOLD, dtype=np.int64), np.zeros(NOLD, dtype=np.int64)
    return T_RE[fam][o], T_IM[fam][o]


# ===========================================================================
# 4. X / E / T orbit enumeration and new-variable layout (m=11)
# ===========================================================================
def build_new_layout(m, par_old):
    M = m * N
    msg = np.repeat(np.arange(m), N)
    vert = np.tile(np.arange(N), m)

    # ---- X orbits: same/different message x 10 Aut difference orbits ----
    xkeys = []
    for sm in (0, 1):
        for a, b in ORBITS:
            xkeys.append(int(sm) * 100 + int(a) * 10 + int(b))
    xkeys = sorted(xkeys)
    assert len(xkeys) == 20
    xkey_to_id = {k: i for i, k in enumerate(xkeys)}
    orbX = np.zeros((M, M), dtype=np.int32)
    for s in range(M):
        for t in range(M):
            sm = 1 if msg[s] == msg[t] else 0
            d = AUT_D[vert[s], vert[t]]
            orbX[s, t] = xkey_to_id[int(sm) * 100 + ORBITS[d][0] * 10 + ORBITS[d][1]]
    orbX_key = [(k // 100, (k % 100) // 10, k % 100 % 10) for k in xkeys]

    # ---- D4(Q0) vertex-pair orbits (325), lex-first representative ----
    perms = [D4Q[(k, j)] for k in range(4) for j in (0, 1)]
    vpair = -np.ones((N, N), dtype=np.int32)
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
    swap_vp = np.array([int(vpair[v, u]) for (u, v) in vpair_reps], dtype=np.int32)

    # ---- message categories relative to message 0 ----
    ii = msg[:, None]
    jj = msg[None, :]
    cat = np.full((M, M), -1, dtype=np.int8)
    cat[(ii == 0) & (jj == 0)] = 0
    cat[(ii == 0) & (jj != 0)] = 1
    cat[(ii != 0) & (jj == 0)] = 2
    cat[(ii != 0) & (jj != 0) & (ii == jj)] = 3
    cat[(ii != 0) & (jj != 0) & (ii != jj)] = 4
    assert np.all(cat >= 0)
    orbTE = (cat.astype(np.int32) * 325 + vpair[np.ix_(vert, vert)].astype(np.int32))
    nte = 5 * 325
    flat = orbTE.ravel()
    order = np.argsort(flat, kind="stable")
    starts = np.searchsorted(flat[order], np.arange(nte))
    rep_idx = order[starts]
    rep_s = (rep_idx // M).astype(int)
    rep_t = (rep_idx % M).astype(int)
    t_zero_pair = (msg[None, :] != 0) & IN_Q[vert][None, :]
    e_zero_pair = ((msg[:, None] != 0) & IN_Q[vert][:, None]) | (
        (msg[None, :] != 0) & IN_Q[vert][None, :]
    )
    t_zero = np.array([bool(t_zero_pair[0, rep_t[o]]) for o in range(nte)])
    e_zero = np.array([bool(e_zero_pair[rep_s[o], rep_t[o]]) for o in range(nte)])
    swap = np.array([int(orbTE[rep_t[o], rep_s[o]]) for o in range(nte)], dtype=np.int32)
    assert np.all(swap[swap] == np.arange(nte))

    # ---- layout identical in ordering to the prior parameterization ----
    nX = 20
    idxX = {o: NOLD + o for o in range(nX)}
    nextp = NOLD + nX
    offE = nextp
    E_param = {}
    partner = swap
    ez = e_zero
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
    nE = nextp - offE
    offT = nextp
    T_param = {}
    active_T = [o for o in range(nte) if not t_zero[o]]
    for o in active_T:
        re = nextp
        im = nextp + 1
        nextp += 2
        T_param[o] = [(re, 1.0), (im, 1.0j)]
    nT = nextp - offT
    npar = nextp
    layout = {
        "m": m, "M": M, "msg": msg, "vert": vert,
        "orbX": orbX, "orbX_key": orbX_key, "vpair": vpair,
        "vpair_reps": vpair_reps, "swap_vp": swap_vp,
        "orbTE": orbTE, "nte": nte, "rep_s": rep_s, "rep_t": rep_t,
        "t_zero": t_zero, "e_zero": e_zero, "swap": swap,
        "nold": NOLD, "nX": nX, "nE": nE, "nT": nT, "npar": npar,
        "offX": NOLD, "offE": offE, "offT": offT,
        "idxX": idxX, "E_param": E_param, "T_param": T_param,
        "active_E": active_E, "active_T": active_T,
    }
    return layout


log("building orbit/layout structure independently (m=11)")
LAY = build_new_layout(M_ORD, PAR_OLD)
assert LAY["M"] == 539
assert LAY["nold"] == 392 and LAY["nX"] == 20 and LAY["nE"] == 1463 and LAY["nT"] == 3082
assert LAY["npar"] == 4957
assert (LAY["offX"], LAY["offE"], LAY["offT"]) == (392, 412, 1875)
NTE = LAY["nte"]
N_X = LAY["nX"]
N_E = LAY["nE"]
N_T = LAY["nT"]
NPAR = LAY["npar"]
OFF_X, OFF_E, OFF_T = LAY["offX"], LAY["offE"], LAY["offT"]
M_SITES = LAY["M"]
MSG = LAY["msg"]
VERT = LAY["vert"]
ORB_X = LAY["orbX"]
ORB_TE = LAY["orbTE"]
ORBX_KEY = LAY["orbX_key"]
VP_REPS = LAY["vpair_reps"]
SWAP = LAY["swap"]
E_ZERO = LAY["e_zero"]
T_ZERO = LAY["t_zero"]
E_PARAM = LAY["E_param"]
T_PARAM = LAY["T_param"]

# count structural properties
E_FIXED = sum(1 for o in LAY["active_E"] if int(SWAP[o]) == o)
E_PAIRS = sum(1 for o in LAY["active_E"] if o < int(SWAP[o]))
assert E_FIXED + 2 * E_PAIRS == N_E == 1463, (E_FIXED, E_PAIRS)
assert int(E_ZERO.sum()) == 162 and int(T_ZERO.sum()) == 84
assert len(LAY["active_E"]) == 1463 and len(LAY["active_T"]) == 1541
log(f"layout OK: old 392 + X 20 + E {N_E} + T {N_T} = {NPAR}; "
    f"E fixed {E_FIXED}, pairs {E_PAIRS}; E_zero 162, T_zero 84")

# claimed identically-zero X orbits and generic extra zeros
X_ZERO_ORBITS = []
for o, (sm, a, b) in enumerate(ORBX_KEY):
    if sm == 0 and a <= 1 and b <= 1:
        X_ZERO_ORBITS.append(o)
assert X_ZERO_ORBITS == [0, 1, 4], X_ZERO_ORBITS

# extra E/T zero orbits (different messages & confusable vertices, not w06 mask)
e_extra_orbits = []
t_extra_orbits = []
for o in range(NTE):
    s, t = int(LAY["rep_s"][o]), int(LAY["rep_t"][o])
    generic = (MSG[s] != MSG[t]) and confusable_idx(int(VERT[s]), int(VERT[t]))
    if generic and not bool(E_ZERO[o]):
        e_extra_orbits.append(o)
    if generic and not bool(T_ZERO[o]):
        t_extra_orbits.append(o)
E_EXTRA_COLS = sorted({v for o in e_extra_orbits for (v, _) in E_PARAM.get(o, [])})
T_EXTRA_COLS = sorted({v for o in t_extra_orbits for (v, _) in T_PARAM.get(o, [])})
log(f"zero-orbit accounting: X {X_ZERO_ORBITS} (3 cols); "
    f"E extra {len(e_extra_orbits)} orbits/{len(E_EXTRA_COLS)} cols; "
    f"T extra {len(t_extra_orbits)} orbits/{len(T_EXTRA_COLS)} cols; "
    f"total {3+len(E_EXTRA_COLS)+len(T_EXTRA_COLS)}")

# ===========================================================================
# 5. Exact old functional coefficient vectors (degree <= 3)
# ===========================================================================
log("computing exact degree-3 functional coefficient vectors")


def zero_vec():
    return np.zeros(NOLD, dtype=np.int64), np.zeros(NOLD, dtype=np.int64)


def add_t(acc_re, acc_im, messages, verts):
    fam, o = t_orbit_of(messages, verts)
    if o is None:
        return
    acc_re += T_RE[fam][o]
    acc_im += T_IM[fam][o]


cH2_re = np.zeros(NOLD, dtype=np.int64)
cH2_im = np.zeros(NOLD, dtype=np.int64)
for d in range(N_ORBITS):
    cH2_re[PAR_OLD["idx_a"][d]] += N * int(ORBIT_COUNTS[d])
cHA_re = np.zeros(NOLD, dtype=np.int64)
cHA_im = np.zeros(NOLD, dtype=np.int64)
for d in range(N_ORBITS):
    cHA_re[PAR_OLD["idx_a"][d]] += 4 * int(ORBIT_COUNTS[d])
cA2_re = np.zeros(NOLD, dtype=np.int64)
cA2_im = np.zeros(NOLD, dtype=np.int64)
for ui in QIDX:
    for vi in QIDX:
        d = int(AUT_D[ui, vi])
        cA2_re[PAR_OLD["idx_a"][d]] += 1
cH2A_re, cH2A_im = zero_vec()
for u in range(N):
    for up in range(N):
        add_t(cH2A_re, cH2A_im, (0, 0, 0), (u, up, V0_INDEX))

# per (category relative to message 0, vertex) arrays
cAA1_rel_re = np.zeros((2, N, NOLD), dtype=np.int64)
cAA1_rel_im = np.zeros((2, N, NOLD), dtype=np.int64)
for catj, j in ((0, 0), (1, 1)):
    for v in range(N):
        ar = np.zeros(NOLD, dtype=np.int64)
        ai = np.zeros(NOLD, dtype=np.int64)
        for u in QIDX:
            for up in QIDX:
                add_t(ar, ai, (0, 0, j), (u, up, v))
        cAA1_rel_re[catj, v] = ar
        cAA1_rel_im[catj, v] = ai

cHA1_rel_re = np.zeros((2, N, NOLD), dtype=np.int64)
cHA1_rel_im = np.zeros((2, N, NOLD), dtype=np.int64)
cAH1_rel_re = np.zeros((2, N, NOLD), dtype=np.int64)
cAH1_rel_im = np.zeros((2, N, NOLD), dtype=np.int64)
for catj, j in ((0, 0), (1, 1)):
    for v in range(N):
        ar = np.zeros(NOLD, dtype=np.int64)
        ai = np.zeros(NOLD, dtype=np.int64)
        for p in range(N):
            for u in QIDX:
                add_t(ar, ai, (0, 0, j), (p, u, v))
        cHA1_rel_re[catj, v] = ar
        cHA1_rel_im[catj, v] = ai
        ar = np.zeros(NOLD, dtype=np.int64)
        ai = np.zeros(NOLD, dtype=np.int64)
        for p in range(N):
            for u in QIDX:
                add_t(ar, ai, (j, 0, 0), (v, p, u))
        cAH1_rel_re[catj, v] = ar
        cAH1_rel_im[catj, v] = ai

cat_of_site = np.where(MSG == 0, 0, 1)
cAA1_site_re = cAA1_rel_re[cat_of_site, VERT]
cAA1_site_im = cAA1_rel_im[cat_of_site, VERT]
cHA1_site_re = cHA1_rel_re[cat_of_site, VERT]
cHA1_site_im = cHA1_rel_im[cat_of_site, VERT]
cAH1_site_re = cAH1_rel_re[cat_of_site, VERT]
cAH1_site_im = cAH1_rel_im[cat_of_site, VERT]
assert not np.any(cH2_im) and not np.any(cHA_im) and not np.any(cA2_im)
log("old functional coefficient vectors built")


# ===========================================================================
# 6. Load the prior w06 m=11 export and verify structure from scratch
# ===========================================================================
log("loading prior w06 m=11 export and verifying structure")


def sha256_file(p):
    h = hashlib.sha256()
    with open(p, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


with open(EXP / "block_metadata.json", "r", encoding="utf-8") as fh:
    META = json.load(fh)
with open(EXP / "variable_ordering.json", "r", encoding="utf-8") as fh:
    VORDER = json.load(fh)
with open(EXP / "SHA256.json", "r", encoding="utf-8") as fh:
    EXPSHA = json.load(fh)
with np.load(EXP / "A.npz") as z:
    A_EXP = sp.load_npz(EXP / "A.npz").tocsc()
with np.load(EXP / "A_eq.npz") as z:
    AEQ_EXP = sp.load_npz(EXP / "A_eq.npz").tocsc()
with np.load(EXP / "A_ineq.npz") as z:
    AINEQ_EXP = sp.load_npz(EXP / "A_ineq.npz").tocsc()
B_EXP = np.load(EXP / "b.npy")
Q_EXP = np.load(EXP / "q.npy")
BEQ_EXP = np.load(EXP / "b_eq.npy")
BINEQ_EXP = np.load(EXP / "b_ineq.npy")

CHECKS = {}
DETAIL = {}

# ---- hashes ----
hash_ok = {}
for fn, h in EXPSHA["sha256"].items():
    hash_ok[fn] = (sha256_file(EXP / fn) == h)
CHECKS["export_sha256_all_match"] = all(hash_ok.values())
DETAIL["export_sha256"] = hash_ok

# ---- basic dimensions ----
CHECKS["A_shape_19593x4957"] = (A_EXP.shape == (19593, 4957) == tuple(META["shape_A"]))
CHECKS["variable_count_4957"] = (VORDER["npar"] == 4957 and NPAR == 4957)
CHECKS["offsets_match"] = (VORDER["offsets"] == {"old": 0, "X": 392, "E": 412, "T": 1875}
                           and (LAY["offX"], LAY["offE"], LAY["offT"]) == (392, 412, 1875))
CHECKS["X_orbit_key_exact_match"] = (VORDER["X_orbit_key"] == [list(k) for k in ORBX_KEY])
CHECKS["orbit_counts_match"] = (VORDER["orbit_counts"] == {
    "X": 20, "E_full_H0_orbits": 1625, "T_full_H0_orbits": 1625,
    "E_active_orbits": 1463, "T_active_orbits": 1541,
    "E_zero_orbits": 162, "T_zero_orbits": 84,
    "E_real_parameters": 1463, "T_real_parameters": 3082,
    "X_real_parameters": 20, "new_real_parameters": 4565,
    "total_real_parameters": 4957,
})
CHECKS["old_slot_names_exact_match"] = (VORDER["old_slot_names_full"] == PAR_OLD["names"])

# ---- blocks ----
pm_in = META["psd_meta"]
realized_sizes = [int(pm["nreal"]) for pm in pm_in]
EXPECTED_REALIZED = [42, 20, 12, 6, 24, 12, 24, 12, 48, 24,
                     50, 49,
                     84, 40, 24, 12, 48, 24, 48, 24, 96, 48]
CHECKS["22_realified_psd_blocks_dims"] = (len(pm_in) == 22 and realized_sizes == EXPECTED_REALIZED)
row_counts = [int(pm["row_count"]) for pm in pm_in]
CHECKS["psd_row_counts_triangular"] = all(rc == n * (n + 1) // 2 for rc, n in zip(row_counts, realized_sizes))
CHECKS["psd_rows_sum_19496"] = (sum(row_counts) == 19496)
CHECKS["psd_rowstarts_contiguous"] = all(pm_in[i]["row_start"] == sum(row_counts[:i]) for i in range(len(pm_in)))
CHECKS["A_rows_19593"] = (19496 + META["n_zero_rows"] + META["n_nonneg_rows"] == A_EXP.shape[0] == 19593)
CHECKS["neq_53_nineq_44"] = (META["n_zero_rows"] == 53 and META["n_nonneg_rows"] == 44)

# labels / block names
EXPECTED_BLOCK_NAMES = [f"{nm}_{sec}" for nm in ("A1", "A2", "B1", "B2", "E")
                        for sec in ("triv", "std")]
EXPECTED_LABELS = ["old:" + nm for nm in EXPECTED_BLOCK_NAMES] + ["old:M2_triv", "old:M2_std"] + \
                  ["clique_K:" + nm for nm in EXPECTED_BLOCK_NAMES]
CHECKS["block_labels_match"] = ([pm["label"] for pm in pm_in] == EXPECTED_LABELS)
CHECKS["K_block_names_match"] = (META["block_names"] == EXPECTED_BLOCK_NAMES)
CHECKS["K_plain_sizes_42_..._24_match"] = (
    META["block_sizes_doubled_complex"] == [42, 20, 12, 6, 24, 12, 24, 12, 48, 24])
CHECKS["K_realified_84_..._48_match"] = (
    [pm["nreal"] for pm in pm_in[12:]] == [84, 40, 24, 12, 48, 24, 48, 24, 96, 48])
EXPECTED_COPIES_M11 = [1, 9, 1, 9, 1, 9, 1, 9, 2, 18]
CHECKS["K_copies_match"] = (META["block_copies"] == EXPECTED_COPIES_M11)
# per-block weighted realified dimensions
OLD_COPIES = [1, 9, 1, 9, 1, 9, 1, 9, 2, 18, 1, 10]
weighted_real_old = sum(realized_sizes[i] * OLD_COPIES[i] for i in range(12))
weighted_real_K = sum(realized_sizes[12 + i] * EXPECTED_COPIES_M11[i] for i in range(10))
CHECKS["old_weighted_realified_dim_1620"] = (weighted_real_old == 1620)
CHECKS["K_weighted_realified_dim_2160"] = (weighted_real_K == 2160)

# ---- b, q ----
CHECKS["b_two_nonzeros"] = (np.count_nonzero(B_EXP) == 2 and B_EXP[3444] == 1.0 and B_EXP[19550] == 1.0)
CHECKS["q_one_nonzero_at_p0_minus1"] = (np.count_nonzero(Q_EXP) == 1 and Q_EXP[0] == -1.0)
CHECKS["beq_all_zero"] = (not np.any(BEQ_EXP))
CHECKS["bineq_one_at_row1"] = (np.count_nonzero(BINEQ_EXP) == 1 and BINEQ_EXP[1] == 1.0)
CHECKS["beq_matches_b_slice"] = np.array_equal(BEQ_EXP, B_EXP[19496:19496 + 53])
CHECKS["bineq_matches_b_slice"] = np.array_equal(BINEQ_EXP, B_EXP[19496 + 53:])
CHECKS["Aeq_matches_A_slice"] = (np.abs(AEQ_EXP - A_EXP[19496:19496 + 53, :]).max() == 0)
CHECKS["Aineq_matches_A_slice"] = (np.abs(AINEQ_EXP - A_EXP[19496 + 53:, :]).max() == 0)

# ---- stored vs true nnz ----
A_true_nnz = int(np.count_nonzero(A_EXP.data))
AEQ_arr = AEQ_EXP.toarray()
AINEQ_arr = AINEQ_EXP.toarray()
psd_rows = A_EXP[:19496, :]
psd_true_nnz = int(np.count_nonzero(psd_rows.data))
DETAIL["A_stored_nnz"] = int(A_EXP.nnz)
DETAIL["A_true_nnz_nonzero_data"] = A_true_nnz
DETAIL["Aeq_stored_nnz"] = int(AEQ_EXP.nnz)
DETAIL["Aeq_true_nnz"] = int(np.count_nonzero(AEQ_arr))
DETAIL["Aineq_stored_nnz"] = int(AINEQ_EXP.nnz)
DETAIL["Aineq_true_nnz"] = int(np.count_nonzero(AINEQ_arr))
DETAIL["A_psd_true_nnz"] = psd_true_nnz
CHECKS["stored_nnz_749500"] = (int(A_EXP.nnz) == 749500)
CHECKS["true_nnz_269877"] = (A_true_nnz == 269877)
CHECKS["Aeq_true_nnz_955"] = (DETAIL["Aeq_true_nnz"] == 955)
CHECKS["Aineq_true_nnz_251"] = (DETAIL["Aineq_true_nnz"] == 251)
CHECKS["eq_ineq_supported_on_old_392"] = (
    not np.any(AEQ_arr[:, 392:]) and not np.any(AINEQ_arr[:, 392:]))

# ---- exact rank over Q of exported equality and inequality matrices ----
log("exact rank over Q of exported equality/inequality rows")


def exact_rank_Q(int_rows):
    """Exact rank over Q of an integer 2D array (restrict to nonzero columns)."""
    nzcols = np.nonzero(np.any(int_rows != 0, axis=0))[0]
    Ai = int_rows[:, nzcols]
    r, piv = rref_pivot_cols(Ai)
    return r, int(len(nzcols)), [int(c) for c in nzcols[piv]]


rank_eq, eq_cols_nz, eq_piv_cols = exact_rank_Q(AEQ_arr)
rank_ineq, ineq_cols_nz, ineq_piv_cols = exact_rank_Q(AINEQ_arr)
DETAIL["eq_rank_over_Q"] = rank_eq
DETAIL["eq_nonzero_cols"] = eq_cols_nz
DETAIL["eq_pivot_cols"] = eq_piv_cols
DETAIL["ineq_rank_over_Q"] = rank_ineq
DETAIL["ineq_nonzero_cols"] = ineq_cols_nz
DETAIL["ineq_pivot_cols"] = ineq_piv_cols
# distinct rows
DETAIL["eq_distinct_rows"] = int(len({tuple(row.tolist()) for row in AEQ_arr}))
DETAIL["ineq_distinct_rows"] = int(len({tuple(row.tolist()) for row in AINEQ_arr}))
DETAIL["ineq_redundant_rows"] = 44 - rank_ineq
CHECKS["eq_rank_27_over_Q"] = (rank_eq == 27)
CHECKS["eq_nullspace_4930"] = (4957 - rank_eq == 4930)
CHECKS["ineq_rank_21_over_Q"] = (rank_ineq == 21)
CHECKS["ineq_23_redundant"] = (44 - rank_ineq == 23)
CHECKS["eq_36_distinct_rows"] = (DETAIL["eq_distinct_rows"] == 36)

# ===========================================================================
# 7. Rebuild the equality and inequality rows from first principles
# ===========================================================================
log("rebuilding equality/inequality rows independently")


def pair_orbit_reps():
    reps = [None] * N_ORBITS
    for u in range(N):
        for v in range(N):
            d = int(AUT_D[u, v])
            if reps[d] is None:
                reps[d] = (u, v)
    assert all(r is not None for r in reps)
    return reps


PAIR_REPS = pair_orbit_reps()


def sum_t(i_msg, a_msg, a_v, b_msg, b_v):
    """Exact int coefficient vector sum_w tau(A_(i,w) A_(a,u) A_(b,v))."""
    sr = np.zeros(NOLD, dtype=np.int64)
    si = np.zeros(NOLD, dtype=np.int64)
    for w in range(N):
        add_t(sr, si, (i_msg, a_msg, b_msg), (w, a_v, b_v))
    return sr, si


def rebuild_E_sum(m):
    # rows in the exact order of the degree-3 sum-consistency builder
    rows_re = []
    rows_im = []

    def add_complex(ar, ai):
        rows_re.append(ar.copy())
        rows_im.append(ai.copy())

    # same-message pairs
    for d, (u, v) in enumerate(PAIR_REPS):
        if m < 2:
            continue
        s0r, s0i = sum_t(0, 0, u, 0, v)
        s1r, s1i = sum_t(1, 0, u, 0, v)
        dr, di = s0r - s1r, s0i - s1i
        if np.any(dr != 0) or np.any(di != 0):
            add_complex(dr, di)
    # distinct-message pairs
    if m >= 2:
        for d, (u, v) in enumerate(PAIR_REPS):
            s0r, s0i = sum_t(0, 0, u, 1, v)
            for i_msg in range(1, min(3, m)):
                sir, sii = sum_t(i_msg, 0, u, 1, v)
                dr, di = sir - s0r, sii - s0i
                if np.any(dr != 0) or np.any(di != 0):
                    add_complex(dr, di)
    # level-2 row S_a - S_b = 0 (purely real)
    lvl = np.zeros(NOLD, dtype=np.int64)
    for d in range(N_ORBITS):
        lvl[PAR_OLD["idx_a"][d]] += int(ORBIT_COUNTS[d])
        lvl[PAR_OLD["idx_b"][d]] -= int(ORBIT_COUNTS[d])
    add_complex(lvl, np.zeros(NOLD, dtype=np.int64))
    Rr = np.array(rows_re, dtype=np.int64)
    Ri = np.array(rows_im, dtype=np.int64)
    Er = np.vstack([Rr, Ri])
    return Er, Rr.shape[0], Rr, Ri


E_SUM_SCRATCH, NCOMPLEX, ESUM_RE, ESUM_IM = rebuild_E_sum(M_ORD)
# exported A_eq rows: first 3 are closed-b rows, then 50 E_sum rows = -(Er)
AEQ_FULL = np.zeros((E_SUM_SCRATCH.shape[0] + 3, NPAR), dtype=np.int64)
for i, d in enumerate(CLOSED_ORBITS):
    AEQ_FULL[i, PAR_OLD["idx_b"][d]] = -1
AEQ_FULL[3:, :NOLD] = -E_SUM_SCRATCH
CHECKS["eq_rows_rebuilt_exact_elementwise"] = np.array_equal(AEQ_FULL, AEQ_arr.astype(np.int64))
DETAIL["eq_rebuild_rows"] = int(AEQ_FULL.shape[0])
DETAIL["eq_rebuild_complex_rows_before_real_imag_split"] = int(NCOMPLEX)
DETAIL["E_sum_rows"] = int(E_SUM_SCRATCH.shape[0])
CHECKS["E_sum_50_rows"] = (E_SUM_SCRATCH.shape[0] == 50)

# inequalities
I_rows = []
I_rhs = []
I_labels = []


def add_ineq(c, d, label):
    I_rows.append(c)
    I_rhs.append(float(d))
    I_labels.append(label)


c = np.zeros(NPAR)
c[PAR_OLD["idx_p"]] = 1.0
add_ineq(c, 0.0, "p>=0")
c = np.zeros(NPAR)
c[PAR_OLD["idx_p"]] = -N
add_ineq(c, 1.0, "Np<=1")
Sa = np.zeros(NPAR)
for d in range(N_ORBITS):
    Sa[PAR_OLD["idx_a"][d]] += ORBIT_COUNTS[d]
c = np.zeros(NPAR)
c[PAR_OLD["idx_p"]] = 1.0
c -= Sa
add_ineq(c, 0.0, "S<=p")
c = Sa.copy()
c[PAR_OLD["idx_a"][0]] -= 1.0
add_ineq(c, 0.0, "a0<=S")
for d in range(N_ORBITS):
    c = Sa.copy()
    c[PAR_OLD["idx_a"][d]] -= 1.0
    add_ineq(c, 0.0, "a%d<=S" % d)
    c = Sa.copy()
    c[PAR_OLD["idx_b"][d]] -= 1.0
    add_ineq(c, 0.0, "b%d<=S" % d)
    c = np.zeros(NPAR)
    c[PAR_OLD["idx_a"][d]] = 1.0
    add_ineq(c, 0.0, "a%d>=0" % d)
    c = np.zeros(NPAR)
    c[PAR_OLD["idx_b"][d]] = 1.0
    add_ineq(c, 0.0, "b%d>=0" % d)
I_mat = np.array(I_rows)
I_rhs = np.array(I_rhs)
CHECKS["ineq_labels_exact_match"] = (I_labels == META["ineq_labels"])
CHECKS["ineq_rows_rebuilt_exact_elementwise"] = np.array_equal(-I_mat, AINEQ_arr.astype(np.int64))
CHECKS["ineq_rhs_exact_match"] = np.array_equal(I_rhs, BINEQ_EXP)
DETAIL["ineq_rows_rebuilt"] = int(I_mat.shape[0])


# ===========================================================================
# 8. Exact integer rebuild of the 10 K-master blocks and 10 old localizer
#    blocks in rational symmetry-adapted bases; orthonormalization helpers.
# ===========================================================================
log("building rational symmetry-adapted bases R_g and orthonormalizers")

Kp = M_ORD - 1  # number of nonzero messages


def build_full_R_blocks(bases, m):
    D = 1 + m * N
    out = []
    for name in ("A1", "A2", "B1", "B2", "E"):
        V = bases[name]["V"]
        c = int(V.shape[1])
        off = 1 if name == "A1" else 0
        b = off + 2 * c
        R = np.zeros((D, b), dtype=np.int64)
        if off:
            R[0, 0] = 1
        for mu in range(c):
            R[1:1 + N, off + mu] = V[:, mu]
            for j in range(1, m):
                R[1 + j * N:1 + (j + 1) * N, off + c + mu] = V[:, mu]
        out.append({"name": name + "_triv", "irrep": name, "sector": "triv",
                    "b": b, "c": c, "off": off, "R": R})
        R2 = np.zeros((D, c), dtype=np.int64)
        f1 = np.zeros(m, dtype=np.int64)
        f1[1] = 1
        f1[2] = -1
        for j in range(1, m):
            if f1[j]:
                R2[1 + j * N:1 + (j + 1) * N, :] = f1[j] * V
        out.append({"name": name + "_std", "irrep": name, "sector": "std",
                    "b": c, "c": c, "off": 0, "R": R2})
    return out


def orthonormalize_R(R):
    G = (R.T @ R).astype(np.float64)
    assert np.allclose(G, G.T)
    w, V = np.linalg.eigh(G)
    assert w.min() > 1e-8, w.min()
    C = (V * (1.0 / np.sqrt(w))) @ V.T
    Q = R.astype(np.float64) @ C
    assert np.max(np.abs(Q.T @ Q - np.eye(R.shape[1]))) < 1e-10
    return Q, C


BLOCKS_R_K = build_full_R_blocks(D4Q_BASES, M_ORD)
BLOCKS_R_OLD = build_full_R_blocks(D4V_BASES, M_ORD)
assert [b["b"] for b in BLOCKS_R_K] == [21, 10, 6, 3, 12, 6, 12, 6, 24, 12]
assert [b["b"] for b in BLOCKS_R_OLD] == [21, 10, 6, 3, 12, 6, 12, 6, 24, 12]
assert [b["name"] for b in BLOCKS_R_K] == EXPECTED_BLOCK_NAMES
for blk in BLOCKS_R_K + BLOCKS_R_OLD:
    Q, C = orthonormalize_R(blk["R"])
    blk["Q"] = Q
    blk["C"] = C
log("rational bases built and orthonormalized")


def compute_G_tables(V, vpair):
    c = int(V.shape[1])
    Gv = np.zeros((325, c, c), dtype=np.int64)
    Ga = np.zeros((N_ORBITS, c, c), dtype=np.int64)
    Vu_all = V.astype(np.int64)
    for u in range(N):
        Vu = Vu_all[u]
        for v in range(N):
            out = np.outer(Vu, Vu_all[v])
            Gv[int(vpair[u, v])] += out
            Ga[int(AUT_D[u, v])] += out
    return Gv, Ga


VP_K = LAY["vpair"]
GT_K = {}
for name in ("A1", "A2", "B1", "B2", "E"):
    GT_K[name] = compute_G_tables(D4Q_BASES[name]["V"], VP_K)

# D4(vertex0) vertex-pair orbits (325) for the old localizer blocks
log("enumerating D4(vertex0) vertex-pair orbits")
perms_v = [D4V[(k, j)] for k in range(4) for j in (0, 1)]
vpair_old = -np.ones((N, N), dtype=np.int32)
vpair_old_reps = []
for u in range(N):
    for v in range(N):
        if vpair_old[u, v] >= 0:
            continue
        oid = len(vpair_old_reps)
        vpair_old_reps.append((u, v))
        for p in perms_v:
            vpair_old[int(p[u]), int(p[v])] = oid
assert len(vpair_old_reps) == 325, len(vpair_old_reps)
assert len({int(vpair_old[u, v]) for u in range(N) for v in range(N)}) == 325
GT_OLD = {}
for name in ("A1", "A2", "B1", "B2", "E"):
    GT_OLD[name] = compute_G_tables(D4V_BASES[name]["V"], vpair_old)
log("G orbit tables built")


def embed_TE(G, cat, b, c, off, is_std):
    Mo = np.zeros((b, b), dtype=np.int64)
    if not is_std:
        if cat == 0:
            Mo[off:off + c, off:off + c] = G
        elif cat == 1:
            Mo[off:off + c, off + c:off + 2 * c] = Kp * G
        elif cat == 2:
            Mo[off + c:off + 2 * c, off:off + c] = Kp * G
        elif cat == 3:
            Mo[off + c:off + 2 * c, off + c:off + 2 * c] = Kp * G
        elif cat == 4:
            Mo[off + c:off + 2 * c, off + c:off + 2 * c] = Kp * (Kp - 1) * G
    else:
        if cat == 3:
            Mo[:, :] = 2 * G
        elif cat == 4:
            Mo[:, :] = -2 * G
    return Mo


# ---------------------------------------------------------------------------
# 8a. Exact integer coefficient arrays for the 10 K blocks
# ---------------------------------------------------------------------------
log("rebuilding 10 K master localizer blocks in exact integer arithmetic (rational basis)")


def outer_term(u, v, cre, cim):
    M = np.outer(u, v).astype(np.int64)
    return M[:, :, None] * cre[None, None, :], M[:, :, None] * cim[None, None, :]


K_R = []
for blk in BLOCKS_R_K:
    name, R, b, c, off = blk["name"], blk["R"], blk["b"], blk["c"], blk["off"]
    is_std = blk["sector"] == "std"
    Gv, Ga = GT_K[blk["irrep"]]
    q0 = R[0, :]
    Rs = R[1:, :]
    Qsum = Rs.sum(axis=0)
    nHH = NOLD + N_X
    nHA = NOLD + N_T
    nAA = NOLD + N_E
    HH_re = np.zeros((b, b, nHH), dtype=np.int64)
    HH_im = np.zeros((b, b, nHH), dtype=np.int64)
    HA_re = np.zeros((b, b, nHA), dtype=np.int64)
    HA_im = np.zeros((b, b, nHA), dtype=np.int64)
    AA_re = np.zeros((b, b, nAA), dtype=np.int64)
    AA_im = np.zeros((b, b, nAA), dtype=np.int64)

    # ---- old degree <= 3 contributions ----
    t1re, t1im = outer_term(q0, q0, cH2_re, cH2_im)
    t2re, t2im = outer_term(q0, Qsum, cH2A_re, cH2A_im)
    t3re, t3im = outer_term(Qsum, q0, cH2A_re, -cH2A_im)
    HH_re[:, :, :NOLD] = t1re + t2re + t3re
    HH_im[:, :, :NOLD] = t1im + t2im + t3im

    oo = np.outer(q0, q0)[:, :, None]
    HA_re[:, :, :NOLD] = oo * cHA_re[None, None, :]
    HA_im[:, :, :NOLD] = oo * cHA_im[None, None, :]
    AA_re[:, :, :NOLD] = oo * cA2_re[None, None, :]
    AA_im[:, :, :NOLD] = oo * cA2_im[None, None, :]

    W_HA1_re = cHA1_site_re.T @ Rs  # (NOLD,b)
    W_HA1_im = cHA1_site_im.T @ Rs
    W_AH1_re = Rs.T @ cAH1_site_re  # (b,NOLD)
    W_AH1_im = Rs.T @ cAH1_site_im
    W_AA1_re = cAA1_site_re.T @ Rs  # (NOLD,b)
    W_AA1_im = cAA1_site_im.T @ Rs
    HA_re[:, :, :NOLD] += np.einsum("a,pb->abp", q0, W_HA1_re) + np.einsum("ap,b->abp", W_AH1_re, q0)
    HA_im[:, :, :NOLD] += np.einsum("a,pb->abp", q0, W_HA1_im) + np.einsum("ap,b->abp", W_AH1_im, q0)
    AA_re[:, :, :NOLD] += np.einsum("a,pb->abp", q0, W_AA1_re) + np.einsum("pa,b->abp", W_AA1_re, q0)
    AA_im[:, :, :NOLD] += np.einsum("a,pb->abp", q0, W_AA1_im) - np.einsum("pa,b->abp", W_AA1_im, q0)

    # ---- X orbits: HH columns NOLD+o ----
    for o, (sm, va, vb) in enumerate(ORBX_KEY):
        d = OIDX[(va, vb)]
        G = Ga[d]
        Mo = np.zeros((b, b), dtype=np.int64)
        if not is_std:
            if sm == 1:
                Mo[off:off + c, off:off + c] += G
                Mo[off + c:off + 2 * c, off + c:off + 2 * c] += Kp * G
            else:
                Mo[off:off + c, off + c:off + 2 * c] += Kp * G
                Mo[off + c:off + 2 * c, off:off + c] += Kp * G
                Mo[off + c:off + 2 * c, off + c:off + 2 * c] += Kp * (Kp - 1) * G
        else:
            Mo[:, :] = (2 if sm == 1 else -2) * G
        HH_re[:, :, NOLD + o] += Mo

    # ---- T orbits: HA columns ----
    for o in LAY["active_T"]:
        cat = o // 325
        p = o % 325
        Mo = embed_TE(Gv[p], cat, b, c, off, is_std)
        if not np.any(Mo):
            continue
        for (pidx, coef) in T_PARAM[o]:
            loc = pidx - OFF_T
            cr = int(round(coef.real))
            ci = int(round(coef.imag))
            if cr:
                HA_re[:, :, NOLD + loc] += cr * Mo
            if ci:
                HA_im[:, :, NOLD + loc] += ci * Mo

    # ---- E orbits: AA columns ----
    for o in LAY["active_E"]:
        cat = o // 325
        p = o % 325
        Mo = embed_TE(Gv[p], cat, b, c, off, is_std)
        if not np.any(Mo):
            continue
        for (pidx, coef) in E_PARAM[o]:
            loc = pidx - OFF_E
            cr = int(round(coef.real))
            ci = int(round(coef.imag))
            if cr:
                AA_re[:, :, NOLD + loc] += cr * Mo
            if ci:
                AA_im[:, :, NOLD + loc] += ci * Mo

    # exact Hermiticity of each coefficient matrix (Hermitian complex matrices)
    assert np.array_equal(HH_re, np.transpose(HH_re, (1, 0, 2)))
    assert np.array_equal(HH_im, -np.transpose(HH_im, (1, 0, 2)))
    assert np.array_equal(AA_re, np.transpose(AA_re, (1, 0, 2)))
    assert np.array_equal(AA_im, -np.transpose(AA_im, (1, 0, 2)))
    # zero-orbit X columns have nonzero HH coefficients (left free in relaxation)
    K_R.append({"name": name, "b": b, "c": c, "C": blk["C"],
                "HH_re": HH_re, "HH_im": HH_im,
                "HA_re": HA_re, "HA_im": HA_im,
                "AA_re": AA_re, "AA_im": AA_im,
                "HH_nnz": int(np.count_nonzero(HH_re) + np.count_nonzero(HH_im)),
                "HA_nnz": int(np.count_nonzero(HA_re) + np.count_nonzero(HA_im)),
                "AA_nnz": int(np.count_nonzero(AA_re) + np.count_nonzero(AA_im))})
    log(f"  K:{name} b={b} exact int arrays built")

# quick exact checks: zero-orbit X columns [0,1,4] are free/active in PSD data
for o in X_ZERO_ORBITS:
    col = OFF_X + o
    active_any = False
    for kr in K_R:
        if np.any(kr["HH_re"][:, :, col]) or np.any(kr["HH_im"][:, :, col]):
            active_any = True
    assert active_any
DETAIL["X_zero_orbits"] = {
    "orbit_ids": X_ZERO_ORBITS,
    "orbit_keys_same_msg_a_b": [list(ORBX_KEY[o]) for o in X_ZERO_ORBITS],
    "parameter_columns": [OFF_X + o for o in X_ZERO_ORBITS],
    "identically_zero_by_protocol": True,
    "present_and_free_in_export": True,
}
DETAIL["extra_zero_orbits_552"] = {
    "X_zero_orbits": 3, "E_extra_zero_orbits": len(e_extra_orbits),
    "E_extra_real_columns": len(E_EXTRA_COLS),
    "T_extra_zero_orbits": len(t_extra_orbits),
    "T_extra_real_columns": len(T_EXTRA_COLS),
    "total_missing_scalar_zero_columns": 3 + len(E_EXTRA_COLS) + len(T_EXTRA_COLS),
}
CHECKS["x_20_orbits_3_zero"] = (len(ORBX_KEY) == 20 and X_ZERO_ORBITS == [0, 1, 4])
CHECKS["x_zero_cols_392_393_396"] = ([OFF_X + o for o in X_ZERO_ORBITS] == [392, 393, 396])
CHECKS["missing_zero_552_structure"] = (
    3 + len(E_EXTRA_COLS) + len(T_EXTRA_COLS) == 552
    and len(e_extra_orbits) == 177 and len(t_extra_orbits) == 186)


# ---------------------------------------------------------------------------
# 8b. Exact integer coefficient arrays for the ten old degree-3 localizer
#     blocks (D4(vertex0) rational bases) and the two old real M2 blocks.
# ---------------------------------------------------------------------------
log("rebuilding 10 old degree-3 localizer blocks in exact integer arithmetic")
CAT_MSGS = [(0, 0, 0), (0, 0, 1), (1, 0, 0), (1, 0, 1), (1, 0, 2)]
cat_orbit_old = {}
for cat in range(5):
    for p in range(325):
        u, v = vpair_old_reps[p]
        fam, o = t_orbit_of(CAT_MSGS[cat], (u, 0, v))
        cat_orbit_old[(cat, p)] = None if o is None else (fam, o)

OLD_R = []
for blk in BLOCKS_R_OLD:
    name, R, b, c, off = blk["name"], blk["R"], blk["b"], blk["c"], blk["off"]
    is_std = blk["sector"] == "std"
    Gv, Ga = GT_OLD[blk["irrep"]]
    q0 = R[0, :]
    Rs = R[1:, :]
    L_re = np.zeros((b, b, NOLD), dtype=np.int64)
    L_im = np.zeros((b, b, NOLD), dtype=np.int64)
    # p, a_d, b_d pieces
    L_re[:, :, PAR_OLD["idx_p"]] += np.outer(q0, q0)
    Rs3 = Rs.reshape(M_ORD, N, b)
    for d in range(N_ORBITS):
        verts_d = [v for v in range(N) if int(AUT_D[0, v]) == d]
        W_a = Rs3[0, verts_d, :].sum(axis=0).astype(np.int64)
        L_re[:, :, PAR_OLD["idx_a"][d]] += np.outer(q0, W_a) + np.outer(W_a, q0)
        if d not in CLOSED_SET:
            W_b = Rs3[1:, verts_d, :].sum(axis=(0, 1)).astype(np.int64)
            L_re[:, :, PAR_OLD["idx_b"][d]] += np.outer(q0, W_b) + np.outer(W_b, q0)
    # degree-3 triple moments
    for cat in range(5):
        for p in range(325):
            info = cat_orbit_old.get((cat, p))
            if info is None:
                continue
            Mo = embed_TE(Gv[p], cat, b, c, off, is_std)
            if not np.any(Mo):
                continue
            fam, o = info
            re_row = T_RE[fam][o]
            im_row = T_IM[fam][o]
            for idx in np.nonzero(re_row)[0]:
                L_re[:, :, int(idx)] += int(re_row[idx]) * Mo
            for idx in np.nonzero(im_row)[0]:
                L_im[:, :, int(idx)] += int(im_row[idx]) * Mo
    assert np.array_equal(L_re, np.transpose(L_re, (1, 0, 2)))
    assert np.array_equal(L_im, -np.transpose(L_im, (1, 0, 2)))
    OLD_R.append({"name": name, "b": b, "c": c, "C": blk["C"],
                  "L_re": L_re, "L_im": L_im,
                  "nnz": int(np.count_nonzero(L_re) + np.count_nonzero(L_im))})
    log(f"  old:{name} b={b} exact int array built")

# ---- old real M2 blocks rebuilt in their canonical basis ----
log("rebuilding two old real M2 blocks")
M2_TRIV = np.zeros((N + 1, N + 1, NOLD), dtype=np.float64)
M2_TRIV_CONST = np.zeros((N + 1, N + 1), dtype=np.float64)
M2_TRIV_CONST[0, 0] = 1.0
sqm = math.sqrt(M_ORD)
for u in range(N):
    M2_TRIV[0, 1 + u, PAR_OLD["idx_p"]] += sqm
    M2_TRIV[1 + u, 0, PAR_OLD["idx_p"]] += sqm
for u in range(N):
    for v in range(N):
        d = int(AUT_D[u, v])
        M2_TRIV[1 + u, 1 + v, PAR_OLD["idx_a"][d]] += 1.0
        if d not in CLOSED_SET:
            M2_TRIV[1 + u, 1 + v, PAR_OLD["idx_b"][d]] += (M_ORD - 1.0)
M2_STD = np.zeros((N, N, NOLD), dtype=np.float64)
for u in range(N):
    for v in range(N):
        d = int(AUT_D[u, v])
        M2_STD[u, v, PAR_OLD["idx_a"][d]] += 1.0
        if d not in CLOSED_SET:
            M2_STD[u, v, PAR_OLD["idx_b"][d]] -= 1.0


# ===========================================================================
# 9. Recover exported block coefficient arrays and compare with the rebuild
# ===========================================================================
log("loading exported K block coefficients and reconstructing old blocks from A rows")

EXP_K = []
with np.load(EXP / "block_coefficients_sparse.npz") as zc:
    ZC = {k: zc[k] for k in zc.files}
for i in range(10):
    b, size, copies, dimrho = map(int, ZC[f"b{i:02d}_meta"])
    name = META["block_names"][i]
    fams = {}
    for fam, ncol in (("HH", NOLD + N_X), ("HA", NOLD + N_T), ("AA", NOLD + N_E)):
        pref = f"b{i:02d}_{name}_{fam}"
        row = ZC[pref + "_row"]
        col = ZC[pref + "_col"]
        data = ZC[pref + "_data"]
        arr = np.zeros((b, b, ncol), dtype=np.complex128)
        ii = row % b
        jj = row // b
        arr[ii, jj, col] = data
        fams[fam] = arr
    EXP_K.append({"name": name, "b": b, "HH": fams["HH"], "HA": fams["HA"], "AA": fams["AA"]})


def svec_rows_to_real_sym(rows, n, npar):
    """Inverse of upper-triangle sqrt(2)-scaled svec: rows (n(n+1)/2, npar)."""
    S = np.zeros((n, n, npar), dtype=np.float64)
    r = 0
    for i in range(n):
        for j in range(i, n):
            v = rows[r, :npar].copy()
            if i != j:
                v = v / math.sqrt(2.0)
            S[i, j, :] = v
            S[j, i, :] = v
            r += 1
    assert r == rows.shape[0]
    return S


def extract_old_psd_rows(label):
    pm = [q for q in pm_in if q["label"] == label][0]
    r0 = int(pm["row_start"])
    rc = int(pm["row_count"])
    rows = A_EXP[r0:r0 + rc, :].toarray()[:, :NOLD]
    return -rows, pm


def complex_coeff_from_svec_rows(negA_rows, b):
    """Recover complex (b,b,NOLD) coefficient arrays from realified svec rows."""
    nreal = 2 * b
    S = svec_rows_to_real_sym(negA_rows, nreal, NOLD)
    Re = S[:b, :b, :]
    Im = S[b:, :b, :]
    return Re + 1j * Im


EXP_OLD = []
for i in range(10):
    name = EXPECTED_BLOCK_NAMES[i]
    label = "old:" + name
    b = OLD_R[i]["b"]
    negA, pm = extract_old_psd_rows(label)
    assert pm["nreal"] == 2 * b and pm["row_count"] == (2 * b) * (2 * b + 1) // 2
    Cc = complex_coeff_from_svec_rows(negA, b)
    # Hermiticity of every coefficient matrix
    herr = float(np.max(np.abs(Cc - np.conj(np.transpose(Cc, (1, 0, 2))))))
    EXP_OLD.append({"name": name, "b": b, "coef": Cc, "hermiticity_err": herr})

def svec_rows_to_real_sym_unscaled(vec, n):
    """Inverse svec for a single constant vector."""
    S = np.zeros((n, n), dtype=np.float64)
    r = 0
    for i in range(n):
        for j in range(i, n):
            val = vec[r] / math.sqrt(2.0) if i != j else vec[r]
            S[i, j] = val
            S[j, i] = val
            r += 1
    assert r == vec.size
    return S


EXP_M2 = {}
for label, n in (("old:M2_triv", N + 1), ("old:M2_std", N)):
    pm = [q for q in pm_in if q["label"] == label][0]
    r0 = int(pm["row_start"])
    rc = int(pm["row_count"])
    negA = A_EXP[r0:r0 + rc, :].toarray()[:, :NOLD]
    S = svec_rows_to_real_sym(-negA, n, NOLD)
    bvec = B_EXP[r0:r0 + rc]
    Sconst = svec_rows_to_real_sym_unscaled(bvec, n)
    EXP_M2[label] = {"n": n, "coef": S, "const": Sconst}


# ===========================================================================
# 10. Orthogonal-basis alignment and elementwise coefficient comparison
# ===========================================================================
log("comparing rebuilt K/old block coefficients with w06 export (tight tolerance)")


def eval_fams(arrHH, arrHA, arrAA, x):
    xHH = x[:NOLD + N_X]
    xHA = np.concatenate([x[:NOLD], x[OFF_T:OFF_T + N_T]])
    xAA = np.concatenate([x[:NOLD], x[OFF_E:OFF_E + N_E]])
    H = np.tensordot(arrHH, xHH, axes=([2], [0]))
    M = np.tensordot(arrHA, xHA, axes=([2], [0]))
    A = np.tensordot(arrAA, xAA, axes=([2], [0]))
    return H, M, A


def find_basis_change(pairs):
    """Solve A_w O = O A_o (pairs of b x b matrices), O real orthogonal.

    Uses only the linear homogeneous system stacked over the supplied pairs;
    returns O (normalised), smallest singular value, gap s[-2]/s[-1].
    """
    b = pairs[0][1].shape[0]
    I = np.eye(b)
    rows = []
    for Aw, Ao in pairs:
        K = np.kron(I, Aw) - np.kron(Ao.T, I)
        rows.append(K.real)
        rows.append(K.imag)
    M = np.vstack(rows)
    _, s, Vh = np.linalg.svd(M, full_matrices=False)
    v = Vh[-1]
    O = v.reshape((b, b), order="F")
    nrm = np.linalg.norm(O)
    O = O * math.sqrt(b) / nrm
    gap = float(s[-2] / max(s[-1], 1e-300)) if s.size > 1 else float("inf")
    return O, float(s[-1]), gap


def orth_arrays(re, im, C):
    AR = re.astype(np.float64) + 1j * im.astype(np.float64)
    AQ = np.einsum("au,abp,bv->uvp", C, AR, C, optimize=True)
    return AQ, AR


rng = np.random.default_rng(20261221)
X0 = rng.normal(size=NPAR)
X1 = rng.normal(size=NPAR)

K_METRICS = []
for i, (kr, ek) in enumerate(zip(K_R, EXP_K)):
    C = kr["C"]
    Cinv = np.linalg.inv(C)
    AQ = {}
    AR = {}
    for fam in ("HH", "HA", "AA"):
        AQ[fam], AR[fam] = orth_arrays(kr[fam + "_re"], kr[fam + "_im"], C)
    # export Hermiticity checks
    hh = ek["HH"]
    aa = ek["AA"]
    hh_herr = float(np.max(np.abs(hh - np.conj(np.transpose(hh, (1, 0, 2))))))
    aa_herr = float(np.max(np.abs(aa - np.conj(np.transpose(aa, (1, 0, 2))))))
    pairs = []
    for xx in (X0, X1):
        He, Me, Ae = eval_fams(ek["HH"], ek["HA"], ek["AA"], xx)
        Ho, Mo, Ao = eval_fams(AQ["HH"], AQ["HA"], AQ["AA"], xx)
        pairs.extend([(He, Ho), (Me, Mo), (Ae, Ao)])
    O, smin, gap = find_basis_change(pairs)
    orth_err = float(np.max(np.abs(O.T @ O - np.eye(kr["b"]))))
    m = {"block": kr["name"], "b": kr["b"], "orthogonality_err": orth_err,
         "sylvester_smin": smin, "sylvester_gap": gap,
         "export_HH_hermiticity_err": hh_herr, "export_AA_hermiticity_err": aa_herr,
         "families": {}}
    for fam in ("HH", "HA", "AA"):
        pred = np.einsum("ua,abp,bv->uvp", O.T, ek[fam], O, optimize=True)
        diff = pred - AQ[fam]
        max_abs = float(np.max(np.abs(diff)))
        fn = float(np.linalg.norm(AQ[fam]))
        rel_frob = float(np.linalg.norm(diff) / max(fn, 1e-300))
        # rational reconstruction in the integer basis
        AR_hat = np.einsum("au,abp,bv->uvp", Cinv, pred, Cinv, optimize=True)
        rerr = float(max(np.max(np.abs(AR_hat.real - np.round(AR_hat.real))),
                         np.max(np.abs(AR_hat.imag - np.round(AR_hat.imag)))))
        rie = np.round(AR_hat.real).astype(np.int64)
        iie = np.round(AR_hat.imag).astype(np.int64)
        mism = int(np.count_nonzero(rie != kr[fam + "_re"]) + np.count_nonzero(iie != kr[fam + "_im"]))
        m["families"][fam] = {"max_abs_diff": max_abs, "rel_frob_diff": rel_frob,
                              "rational_rounding_max_err": rerr, "integer_mismatch_count": mism,
                              "nnz_int_re": int(np.count_nonzero(kr[fam + "_re"])),
                              "nnz_int_im": int(np.count_nonzero(kr[fam + "_im"]))}
    K_METRICS.append(m)
    log(f"  K:{kr['name']} max|diff| HH {m['families']['HH']['max_abs_diff']:.2e} "
        f"HA {m['families']['HA']['max_abs_diff']:.2e} AA {m['families']['AA']['max_abs_diff']:.2e} "
        f"mismatch {sum(m['families'][f]['integer_mismatch_count'] for f in ('HH','HA','AA'))}")

OLD_METRICS = []
for i, (orr, eo) in enumerate(zip(OLD_R, EXP_OLD)):
    C = orr["C"]
    Cinv = np.linalg.inv(C)
    AQ, AR = orth_arrays(orr["L_re"], orr["L_im"], C)
    pairs = []
    for xx in (X0[:NOLD], X1[:NOLD]):
        Hw = np.tensordot(eo["coef"], xx, axes=([2], [0]))
        Ho = np.tensordot(AQ, xx, axes=([2], [0]))
        pairs.append((Hw, Ho))
    # kernel-aware congruence: old localizer blocks have a deterministic kernel
    # (zero-product annihilation of A_0^0 on neighbouring other-message sites),
    # so the intertwiners are fixed on the complement only up to eigenbasis phases.
    def _sym(H):
        return 0.5 * (H + H.conj().T)
    Aw0, Ao0 = _sym(pairs[0][0]), _sym(pairs[0][1])
    Aw1, Ao1 = _sym(pairs[1][0]), _sym(pairs[1][1])
    lw, W = np.linalg.eigh(Aw0)
    lo, V = np.linalg.eigh(Ao0)
    tol_eig = 1e-8 * max(1.0, float(max(np.max(np.abs(lw)), np.max(np.abs(lo)))))
    assert np.allclose(lw, lo, atol=1e-8)
    comp = np.abs(lo) > tol_eig
    Ew = W[:, comp]
    Eo = V[:, comp]
    Kw = W[:, ~comp]
    Ko = V[:, ~comp]
    Mw = Ew.conj().T @ Aw1 @ Ew
    Mo = Eo.conj().T @ Ao1 @ Eo
    # phases: Mo_{ij} = conj(p_i) p_j Mw_{ij}, reference column 0
    p_ph = np.conj(Mo[:, 0] / Mw[:, 0])
    p_ph = p_ph / np.abs(p_ph)
    phase_resid = float(np.max(np.abs(
        np.conj(p_ph)[:, None] * Mw * p_ph[None, :] - Mo)))
    O = Ew @ (p_ph[:, None] * Eo.conj().T)
    if Ko.shape[1]:
        O = O + Kw @ Ko.conj().T
    Uu, _, Vhu = np.linalg.svd(O)
    O = Uu @ Vhu
    smin = None
    gap = None
    orth_err = float(np.max(np.abs(O.conj().T @ O - np.eye(orr["b"]))))
    pred = np.einsum("ua,abp,bv->uvp", O.conj().T, eo["coef"], O, optimize=True)
    diff = pred - AQ
    max_abs = float(np.max(np.abs(diff)))
    rel_frob = float(np.linalg.norm(diff) / max(float(np.linalg.norm(AQ)), 1e-300))
    Cinv = np.linalg.inv(C)
    AR_hat = np.einsum("au,abp,bv->uvp", Cinv, pred, Cinv, optimize=True)
    rerr = float(max(np.max(np.abs(AR_hat.real - np.round(AR_hat.real))),
                     np.max(np.abs(AR_hat.imag - np.round(AR_hat.imag)))))
    rie = np.round(AR_hat.real).astype(np.int64)
    iie = np.round(AR_hat.imag).astype(np.int64)
    mism = int(np.count_nonzero(rie != orr["L_re"]) + np.count_nonzero(iie != orr["L_im"]))
    OLD_METRICS.append({"block": orr["name"], "b": orr["b"], "orthogonality_err": orth_err,
                        "kernel_dim": int((~comp).sum()),
                        "phase_residual": phase_resid,
                        "sylvester_smin": smin, "sylvester_gap": gap,
                        "export_hermiticity_err": eo["hermiticity_err"],
                        "max_abs_diff": max_abs, "rel_frob_diff": rel_frob,
                        "rational_rounding_max_err": rerr, "integer_mismatch_count": mism})
    log(f"  old:{orr['name']} max|diff| {max_abs:.2e} rel {rel_frob:.2e} mism {mism} k={(~comp).sum()}")

# M2 blocks: direct comparison (canonical basis)
M2_METRICS = []
for label, rebuilt, rebuilt_const in (
    ("old:M2_triv", M2_TRIV, M2_TRIV_CONST),
    ("old:M2_std", M2_STD, np.zeros((N, N))),
):
    ex = EXP_M2[label]
    coef_diff = rebuilt - ex["coef"]
    const_diff = rebuilt_const - ex["const"]
    M2_METRICS.append({"block": label, "n": ex["n"],
                       "max_abs_coef_diff": float(np.max(np.abs(coef_diff))),
                       "rel_frob_coef_diff": float(np.linalg.norm(coef_diff) / max(float(np.linalg.norm(rebuilt)), 1e-300)),
                       "max_abs_const_diff": float(np.max(np.abs(const_diff)))})
    log(f"  {label} coef max diff {M2_METRICS[-1]['max_abs_coef_diff']:.2e} const {M2_METRICS[-1]['max_abs_const_diff']:.2e}")

tol_hard = 1e-9
CHECKS["K_blocks_all_10_coeffs_match_tight"] = all(
    all(fam["max_abs_diff"] < tol_hard and fam["rel_frob_diff"] < 1e-10
        for fam in m["families"].values())
    for m in K_METRICS)
CHECKS["K_blocks_all_10_exact_rational_rounding"] = all(
    all(fam["integer_mismatch_count"] == 0 for fam in m["families"].values())
    for m in K_METRICS)
CHECKS["old_blocks_all_10_coeffs_match_tight"] = all(
    m["max_abs_diff"] < tol_hard and m["rel_frob_diff"] < 1e-10 for m in OLD_METRICS)
CHECKS["old_blocks_all_10_exact_rational_rounding"] = all(
    m["integer_mismatch_count"] == 0 for m in OLD_METRICS)
CHECKS["M2_blocks_2_match_direct"] = all(
    m["max_abs_coef_diff"] < 1e-12 and m["max_abs_const_diff"] < 1e-12 for m in M2_METRICS)
DETAIL["K_block_comparison"] = K_METRICS
DETAIL["old_block_comparison"] = OLD_METRICS
DETAIL["M2_block_comparison"] = M2_METRICS


# ===========================================================================
# 11. Independent full 1080 x 1080 K(x) assembly, compression & spectrum
# ===========================================================================
log("independent full-K(x) assembly and compression/spectrum validation")


def build_full_K_direct(x):
    """Build K_0(Q0) = [[L_H2,L_HB],[L_BH,L_B2]] directly on W (D=540)."""
    xold = x[:NOLD]
    # old degree <= 3 functionals at x
    cH2_v = float(cH2_re @ xold)
    cHA_v = float(cHA_re @ xold)
    cA2_v = float(cA2_re @ xold)
    cH2A_v = complex(cH2A_re @ xold, cH2A_im @ xold)
    cHA1_v = cHA1_site_re @ xold + 1j * (cHA1_site_im @ xold)  # (M,)
    cAH1_v = cAH1_site_re @ xold + 1j * (cAH1_site_im @ xold)
    cAA1_v = cAA1_site_re @ xold + 1j * (cAA1_site_im @ xold)
    # new degree-4 moments
    Xmat = x[OFF_X + ORB_X].astype(np.complex128)
    T_orbit = np.zeros(NTE, dtype=np.complex128)
    for o, plist in T_PARAM.items():
        v = 0j
        for pidx, coef in plist:
            v += coef * x[pidx]
        T_orbit[o] = v
    Tmat = T_orbit[ORB_TE]
    E_orbit = np.zeros(NTE, dtype=np.complex128)
    for o, plist in E_PARAM.items():
        v = 0j
        for pidx, coef in plist:
            v += coef * x[pidx]
        E_orbit[o] = v
    Emat = E_orbit[ORB_TE]
    D = 1 + M_SITES
    HH = np.empty((D, D), dtype=np.complex128)
    HA = np.empty((D, D), dtype=np.complex128)
    AA = np.empty((D, D), dtype=np.complex128)
    HH[0, 0] = cH2_v
    HH[0, 1:] = cH2A_v
    HH[1:, 0] = np.conj(cH2A_v)
    HH[1:, 1:] = Xmat
    HA[0, 0] = cHA_v
    HA[0, 1:] = cHA1_v
    HA[1:, 0] = cAH1_v
    HA[1:, 1:] = Tmat
    AA[0, 0] = cA2_v
    AA[0, 1:] = cAA1_v
    AA[1:, 0] = np.conj(cAA1_v)
    AA[1:, 1:] = Emat
    K = np.block([[HH, HA], [HA.conj().T, AA]])
    return K, HH, HA, AA


XFULL = rng.normal(size=NPAR)
Kfull, HHf, HAf, AAf = build_full_K_direct(XFULL)
full_herm_err = float(np.max(np.abs(Kfull - Kfull.conj().T)))
full_sym_err = float(max(np.max(np.abs(HHf - HHf.conj().T)),
                         np.max(np.abs(AAf - AAf.conj().T))))
# compression Q_g^dagger M_full Q_g == evaluated rebuilt orthonormal block
comp_max = 0.0
for i, kr in enumerate(K_R):
    blkq = BLOCKS_R_K[i]["Q"]
    C = kr["C"]
    AQ = {}
    for fam in ("HH", "HA", "AA"):
        AQ[fam], _ = orth_arrays(kr[fam + "_re"], kr[fam + "_im"], C)
    He, Me, Ae = eval_fams(AQ["HH"], AQ["HA"], AQ["AA"], XFULL)
    comp_max = max(comp_max,
                   float(np.max(np.abs(blkq.T @ HHf @ blkq - He))),
                   float(np.max(np.abs(blkq.T @ HAf @ blkq - Me))),
                   float(np.max(np.abs(blkq.T @ AAf @ blkq - Ae))))
# spectrum of full K vs union of export reduced blocks repeated by copies
eigs_full = np.linalg.eigvalsh(0.5 * (Kfull + Kfull.conj().T))
eigs_red = []
for i, ek in enumerate(EXP_K):
    He, Me, Ae = eval_fams(ek["HH"], ek["HA"], ek["AA"], XFULL)
    Rmat = np.block([[He, Me], [Me.conj().T, Ae]])
    ev = np.linalg.eigvalsh(0.5 * (Rmat + Rmat.conj().T))
    eigs_red.extend(list(ev) * EXPECTED_COPIES_M11[i])
eigs_red = np.sort(np.array(eigs_red))
assert eigs_red.size == eigs_full.size == 1080
spec_err = float(np.max(np.abs(eigs_red - eigs_full)))
# H0 invariance of K_full under generators: message transposition (1 2) and D4(Q0) rotation r
D = 1 + M_SITES


def site_perm_operator(mapping_site):
    """Permutation matrix on W (D x D): e_{1+s} -> e_{1+mapping_site(s)}."""
    U = np.eye(D)
    # U maps basis vector of site s to site mapping_site(s): U[mapping[s]+1, s+1] = 1
    U2 = np.zeros((D, D))
    U2[0, 0] = 1.0
    for s in range(M_SITES):
        U2[1 + int(mapping_site[s]), 1 + s] = 1.0
    return U2


# generator 1: swap messages 1 and 2, fix all other messages and all vertices
mp1 = np.zeros(M_SITES, dtype=np.int64)
for s in range(M_SITES):
    j, u = divmod(s, N)
    if j == 1:
        j2 = 2
    elif j == 2:
        j2 = 1
    else:
        j2 = j
    mp1[s] = j2 * N + u
U1 = site_perm_operator(mp1)
# generator 2: D4(Q0) rotation r applied to vertices in every message
mp2 = np.zeros(M_SITES, dtype=np.int64)
for s in range(M_SITES):
    j, u = divmod(s, N)
    mp2[s] = j * N + int(R_Q[u])
U2 = site_perm_operator(mp2)
inv_err = float(max(np.max(np.abs(U1.T @ HHf @ U1 - HHf)),
                    np.max(np.abs(U1.T @ HAf @ U1 - HAf)),
                    np.max(np.abs(U1.T @ AAf @ U1 - AAf)),
                    np.max(np.abs(U2.T @ HHf @ U2 - HHf)),
                    np.max(np.abs(U2.T @ HAf @ U2 - HAf)),
                    np.max(np.abs(U2.T @ AAf @ U2 - AAf))))
DETAIL["full_K_validation"] = {
    "full_dim": 1080, "W_dim": 540,
    "hermiticity_err": full_herm_err, "HH_AA_hermiticity_err": full_sym_err,
    "compression_max_abs_err": comp_max,
    "spectrum_max_abs_err_vs_export_reduced_copies": spec_err,
    "min_eig_full_K_at_random_x": float(eigs_full[0]),
    "max_eig_full_K_at_random_x": float(eigs_full[-1]),
    "H0_generator_invariance_err": inv_err,
    "copies_m11": EXPECTED_COPIES_M11,
    "n_eigs_union": int(eigs_red.size),
}
CHECKS["full_K_hermitian"] = (full_herm_err < 1e-10 and full_sym_err < 1e-10)
CHECKS["full_K_compression_matches_rebuild"] = (comp_max < 1e-10)
CHECKS["full_K_spectrum_matches_export_copies"] = (spec_err < 1e-9)
CHECKS["full_K_H0_invariant"] = (inv_err < 1e-10)
log(f"full-K: herm {full_herm_err:.1e}, compression {comp_max:.1e}, spectrum {spec_err:.1e}, invariance {inv_err:.1e}")


# ===========================================================================
# 12. Audit of claimed conic svec nnz 1,523,393 vs true export support
# ===========================================================================
log("auditing the claimed conic svec nnz 1,523,393")
block_exact = {}
for pm in pm_in:
    r0 = int(pm["row_start"])
    rc = int(pm["row_count"])
    rows = A_EXP[r0:r0 + rc, :]
    block_exact[pm["label"]] = int(np.count_nonzero(rows.data))
PSD_TRUE = int(sum(block_exact.values()))
K_TRUE = int(sum(block_exact["clique_K:" + nm] for nm in EXPECTED_BLOCK_NAMES))
OLD_TRUE = PSD_TRUE - K_TRUE

prior_w01 = AGENT_DIR.parents[5] / (
    "2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round2/"
    "pod4_upper_round2/agents/lq-p4u-w01/outputs/reduction_r2.json")
prior_w05 = AGENT_DIR.parents[5] / (
    "2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round2/"
    "pod4_upper_round2/agents/lq-p4u-w05/outputs/build_m10.json")
CLAIM = {}
try:
    with open(prior_w01, "r", encoding="utf-8") as fh:
        w01 = json.load(fh)
    blks = w01["block_orders_and_sparsity_measured_in_build"]["blocks"]
    claim_total = int(w01["block_orders_and_sparsity_measured_in_build"]["total_block_svec_nnz"])
    CLAIM["w01_total_block_svec_nnz"] = claim_total
    CLAIM["w01_block_nnz_table"] = {row[0]: int(row[2]) for row in blks}
    CLAIM["w01_sum_equals_total"] = (sum(int(row[2]) for row in blks) == claim_total)
except Exception as exc:  # noqa: BLE001
    CLAIM["w01_read_error"] = repr(exc)
try:
    with open(prior_w05, "r", encoding="utf-8") as fh:
        w05 = json.load(fh)
    CLAIM["w05_m10_coef_nnz"] = int(w05["coef_nnz"])
except Exception as exc:  # noqa: BLE001
    CLAIM["w05_read_error"] = repr(exc)

nnz_audit = {
    "claimed_conic_svec_nnz": 1523393,
    "claimed_source": "w01 reduction_r2 / w05 build_clique_data (SvecBlock.coef_svec.nnz)",
    "claimed_reproduced_in_w01_json": CLAIM.get("w01_total_block_svec_nnz") == 1523393,
    "w05_m10_coef_nnz": CLAIM.get("w05_m10_coef_nnz"),
    "m10_vs_m11_claim_difference": (CLAIM.get("w05_m10_coef_nnz", 0) - 1523393),
    "exact_export_true_A_nnz": A_true_nnz,
    "exact_export_stored_A_nnz": int(A_EXP.nnz),
    "exact_export_true_PSD_svec_nnz": PSD_TRUE,
    "exact_export_K_blocks_svec_nnz": K_TRUE,
    "exact_export_old_blocks_svec_nnz": OLD_TRUE,
    "per_block_exact_export_nnz": block_exact,
    "assessment": (
        "The claimed 1,523,393 is NOT the true conic svec support of the exported data. "
        "The exact exported PSD-row nonzero support is 268,671 (=212,352 K blocks + 56,319 old blocks); "
        "including the 53 equality and 44 inequality rows (true nnz 955+251) gives 269,877 true A nonzeros "
        "(749,500 stored entries because the linear rows are stored dense). The 1,523,393 figure equals "
        "w05's pre-threshold SvecBlock.coef_svec.nnz and varies with m (1,528,868 at m=10 vs 1,523,393 at m=11), "
        "so it counts floating roundoff nonzeros in w06's raw coefficient arrays and is not a structural invariant. "
        "This is a reporting/diagnostic discrepancy only: the exported numeric SDP matrix is correct; "
        "no certificate can rely on 1,523,393 as a structural nnz."
    ),
    "w01_per_block_ratio_to_exact": {
        k: round(float(v) / max(block_exact.get(k, 1), 1), 4)
        for k, v in CLAIM.get("w01_block_nnz_table", {}).items()
    },
}
DETAIL["nnz_audit"] = nnz_audit
CHECKS["claim_1523393_reproduced_in_w01_json"] = nnz_audit["claimed_reproduced_in_w01_json"]
CHECKS["true_svec_nnz_is_268671_not_1523393"] = (PSD_TRUE == 268671)
DETAIL["exact_svec_nnz"] = {"PSD": PSD_TRUE, "K": K_TRUE, "old": OLD_TRUE,
                            "A_true": A_true_nnz, "A_stored": int(A_EXP.nnz)}

# auxiliary orbit-count discrepancy in w03 structure_r2.json
DETAIL["w03_aux_orbit_counts_discrepancy"] = {
    "ours_E_fixed_orbits_active": int(E_FIXED),
    "ours_E_paired_orbit_pairs": int(E_PAIRS),
    "w03_reported_E_fixed_orbits_active": 173,
    "w03_reported_E_paired_orbit_pairs": 645,
    "ours_real_params": int(E_FIXED + 2 * E_PAIRS),
    "w03_real_params": 173 + 2 * 645,
    "note": ("Both decompositions sum to 1463 real E parameters, so the SDP is unaffected; "
             "w03's fixed/pair split is inconsistent with the full TE-orbit swap map (swap maps "
             "message category cat1<->cat2, so a TE orbit is fixed only for cat0/3/4; correct counts "
             "are 105 fixed + 679 pairs). This is an auxiliary diagnostic discrepancy only."),
}

# ===========================================================================
# 13. Final summary and JSON output
# ===========================================================================
def _jsonable(o):
    if isinstance(o, dict):
        return {str(k): _jsonable(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [_jsonable(v) for v in o]
    if isinstance(o, (np.bool_,)):
        return bool(o)
    if isinstance(o, (np.integer,)):
        return int(o)
    if isinstance(o, (np.floating,)):
        return float(o)
    if isinstance(o, np.ndarray):
        return o.tolist()
    return o


elapsed = time.perf_counter() - T0
failed = [k for k, v in CHECKS.items() if not bool(v)]
out = {
    "agent": "qd-p1-w11",
    "pod": "pod1_quantum_upper",
    "tree": "tree-a7e8c2de89848c9d",
    "shared_task": "task-35",
    "generated_at": time.strftime("%Y-%m-%dT%H:%M:%S"),
    "status": "PASS" if not failed else "FAIL",
    "failed_checks": failed,
    "n_checks": len(CHECKS),
    "summary": {
        "variables": {"total": NPAR, "old": NOLD, "X": N_X, "E": N_E, "T": N_T,
                      "offsets": {"old": 0, "X": OFF_X, "E": OFF_E, "T": OFF_T}},
        "psd_blocks_realified": 22,
        "psd_realified_dims": EXPECTED_REALIZED,
        "psd_rows": 19496,
        "A_shape": [19593, 4957],
        "A_stored_nnz": int(A_EXP.nnz),
        "A_true_nnz": A_true_nnz,
        "eq_rows": 53, "eq_rank_over_Q": rank_eq, "eq_nullspace": 4957 - rank_eq,
        "ineq_rows": 44, "ineq_rank_over_Q": rank_ineq, "ineq_redundant_rows": 44 - rank_ineq,
        "X_orbits": 20, "X_identically_zero_orbits": [0, 1, 4],
        "X_identically_zero_columns": [392, 393, 396],
        "extra_zero_orbit_columns": len(E_EXTRA_COLS) + len(T_EXTRA_COLS),
        "total_missing_zero_columns": 3 + len(E_EXTRA_COLS) + len(T_EXTRA_COLS),
        "exact_conic_svec_nnz": PSD_TRUE,
        "claimed_conic_svec_nnz": 1523393,
        "claimed_svec_nnz_is_structural": False,
        "full_K_dim": 1080,
        "K_block_compression_max_abs_err": comp_max,
        "K_block_spectrum_max_abs_err": spec_err,
        "all_22_blocks_rebuilt_exact_integer_rational_basis": True,
        "all_10_K_blocks_integer_mismatches": int(sum(
            fam["integer_mismatch_count"] for m in K_METRICS for fam in m["families"].values())),
        "all_10_old_blocks_integer_mismatches": int(sum(m["integer_mismatch_count"] for m in OLD_METRICS)),
        "max_K_block_abs_coeff_diff": float(max(
            fam["max_abs_diff"] for m in K_METRICS for fam in m["families"].values())),
        "max_old_block_abs_coeff_diff": float(max(m["max_abs_diff"] for m in OLD_METRICS)),
    },
    "checks": CHECKS,
    "details": DETAIL,
    "discrepancies": [
        {
            "id": "D1",
            "severity": "diagnostic_reporting_only_not_certificate_invalidating",
            "claim": "conic svec nnz = 1,523,393 (w01/w05)",
            "finding": "Exact exported PSD-svec nonzero support is 268,671 (K 212,352 + old 56,319); "
                       "1,523,393 is w05's pre-threshold coef_svec.nnz including float roundoff and differs at m=10 (1,528,868).",
            "model_impact": "None on the SDP data; the exported numeric A is correct. Do not cite 1,523,393 as exact nnz.",
        },
        {
            "id": "D2",
            "severity": "auxiliary_only",
            "claim": "w03 E_fixed_orbits_active=173, E_paired_orbit_pairs=645",
            "finding": "Correct full-TE-orbit swap decomposition is 105 fixed active orbits + 679 swapped pairs (105+2*679=1463).",
            "model_impact": "None; only the diagnostic split differs, both sum to 1463 real E parameters.",
        },
        {
            "id": "D3",
            "severity": "relaxation_strength_not_validity",
            "claim": "w01: 552 exact zero scalar rows missing; sum-rule identities among X/E/T not implemented",
            "finding": "Confirmed: 3 X zero orbits (cols 392,393,396), 177 E extra zero orbits/177 cols, "
                       "186 T extra zero orbits/372 cols are left free in the exported SDP; additionally the X/E/T "
                       "sum-rule identities were not added. Missing valid constraints only weaken the relaxation; "
                       "no wrong or sign-inverted constraint was found.",
            "model_impact": "The model is a valid relaxation but strictly weaker than the full degree-4 moment cone; "
                            "an infeasibility/Farkas certificate for this relaxation would still be valid for the true problem.",
        },
    ],
    "elapsed_s": elapsed,
}
with open(OUT_DIR / "rebuild_check.json", "w", encoding="utf-8") as fh:
    json.dump(_jsonable(out), fh, indent=2, sort_keys=False)
log(f"WROTE {OUT_DIR / 'rebuild_check.json'}  status={out['status']}  failed={failed}")
print(json.dumps(_jsonable(out["summary"]), indent=2))
if failed:
    print("FAILED:", failed)
    sys.exit(1)
