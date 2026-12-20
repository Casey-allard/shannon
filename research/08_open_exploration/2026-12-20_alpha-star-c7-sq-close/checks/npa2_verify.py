#!/usr/bin/env python3
"""Independent verifier for the degree-3 (NPA-2) symmetry-reduced moment SDP.

Task: task-13 (npa2-verifier), campaign 2026-12-20_alpha-star-c7-sq-close.
Standalone: shares no code with checks/npa2_sdp.py (npa-specialist).

It independently derives and checks:
  * Aut(C7 strong C7) pair/triple orbits, the 10 pair orbit values, the 325/109
    ordered vertex-triple orbit counts, the 37/37/37 Hermiticity fixed orbits,
    the 117/55 zero-product orbit counts, and the 371+21=392 parameter count.
  * the D4 isotypic multiplicities (10,3,6,6,12) and the ten localizing block
    orders 21,6,12,12,24  (S_{m-1}-trivial) and 10,3,6,6,12 (standard).
  * the exact third-moment Hermiticity (T_{abc}^* = T_{cba}), cyclic symmetry,
    zero-product and sum-consistency relations in the reduced variables.
  * reconstruction at m=2 and m=3 of full moment/localizing matrices from
    reduced blocks, plus PSD/spectrum equivalence.

Run with:
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
  OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 -B -W error checks/npa2_verify.py

Writes only results/npa2_verify.json.
"""
from __future__ import annotations

import json
import math
import os
import sys
import time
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

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
OUT_PATH = ROOT / "results" / "npa2_verify.json"
SOLVER_SCRIPT = HERE / "npa2_sdp.py"
SOLVER_RESULTS = ROOT / "results" / "npa2_sdp.json"
SOLVER_NOTES = ROOT / "notes" / "npa2_sdp.md"

T0 = time.time()
CHECKS: list[dict] = []


def record(name: str, ok: bool, detail=None) -> bool:
    entry = {"name": name, "pass": bool(ok)}
    if detail is not None:
        entry["detail"] = detail
    CHECKS.append(entry)
    print(("PASS " if ok else "FAIL ") + name + ("" if detail is None else f" :: {detail}"))
    return bool(ok)


# ---------------------------------------------------------------------------
# Lattice C7 strong C7
# ---------------------------------------------------------------------------
N = 49
VERTICES = [(x, y) for x in range(7) for y in range(7)]
VERT_INDEX = {v: i for i, v in enumerate(VERTICES)}


def norm7(x: int) -> int:
    x %= 7
    return min(x, 7 - x)


def vertex_orbit(dx: int, dy: int):
    a, b = norm7(dx), norm7(dy)
    return (min(a, b), max(a, b))


ORBITS = sorted({vertex_orbit(dx, dy) for dx in range(7) for dy in range(7)})
OIDX = {o: i for i, o in enumerate(ORBITS)}
ORBIT_COUNTS = np.array(
    [sum(vertex_orbit(dx, dy) == o for dx, dy in VERTICES) for o in ORBITS],
    dtype=np.int64,
)
CLOSED_ORBITS = [OIDX[o] for o in ((0, 0), (0, 1), (1, 1))]

CLOSED = np.zeros((N, N), dtype=bool)
for _i, (_x1, _y1) in enumerate(VERTICES):
    for _j, (_x2, _y2) in enumerate(VERTICES):
        if max(norm7(_x2 - _x1), norm7(_y2 - _y1)) <= 1:
            CLOSED[_i, _j] = True


def pair_orbit_of_vertices(u: int, v: int) -> int:
    dx = VERTICES[v][0] - VERTICES[u][0]
    dy = VERTICES[v][1] - VERTICES[u][1]
    return OIDX[vertex_orbit(dx, dy)]


PAIR_ORBIT_ARRAY = np.zeros((N, N), dtype=np.int32)
for _i in range(N):
    for _j in range(N):
        PAIR_ORBIT_ARRAY[_i, _j] = pair_orbit_of_vertices(_i, _j)

PAIR_REPS = []
for _d in range(len(ORBITS)):
    _found = None
    for _u in range(N):
        for _v in range(N):
            if PAIR_ORBIT_ARRAY[_u, _v] == _d:
                _found = (_u, _v)
                break
        if _found is not None:
            break
    PAIR_REPS.append(_found)

record(
    "pair_orbits_10_and_counts",
    len(ORBITS) == 10
    and ORBIT_COUNTS.tolist() == [1, 4, 4, 4, 4, 8, 8, 4, 8, 4],
    {"orbits": [list(o) for o in ORBITS], "counts": ORBIT_COUNTS.tolist()},
)
record(
    "closed_pair_orbits_are_(0,0),(0,1),(1,1)",
    CLOSED_ORBITS == [OIDX[(0, 0)], OIDX[(0, 1)], OIDX[(1, 1)]]
    and all(
        bool(CLOSED[PAIR_REPS[d][0], PAIR_REPS[d][1]]) == (d in CLOSED_ORBITS)
        for d in range(10)
    ),
)


# ---------------------------------------------------------------------------
# D4 stabilizer of vertex 0: r(a,b)=(-b,a), s(a,b)=(a,-b)
# ---------------------------------------------------------------------------
def d4_coord(k: int, j: int):
    def f(a: int, b: int):
        if j:
            b = (-b) % 7
        for _ in range(k % 4):
            a, b = (-b) % 7, a
        return (a, b)

    return f


D4_ELEMS = [(k, j) for k in range(4) for j in range(2)]
D4_FUNCS = {kj: d4_coord(*kj) for kj in D4_ELEMS}
D4_PERMS = {
    kj: np.array(
        [VERT_INDEX[D4_FUNCS[kj](*VERTICES[i])] for i in range(N)], dtype=np.int32
    )
    for kj in D4_ELEMS
}
U_D4 = {}
for kj in D4_ELEMS:
    M = np.zeros((N, N))
    M[D4_PERMS[kj], np.arange(N)] = 1.0
    U_D4[kj] = M

_rperm = D4_PERMS[(1, 0)]
_sperm = D4_PERMS[(0, 1)]
_srs = _sperm[_rperm[_sperm]]
_rinv = _rperm[_rperm[_rperm]]
record("D4_order_8_and_relation_srs_rinv", _srs.tolist() == _rinv.tolist())
_fixed_pts = [int(np.sum(D4_PERMS[kj] == np.arange(N))) for kj in D4_ELEMS]
record(
    "D4_rotations_and_reflections_fixed_point_counts",
    _fixed_pts[0] == 49
    and all(_fixed_pts[i] == 1 for i in (2, 4, 6))
    and all(_fixed_pts[i] == 7 for i in (1, 3, 5, 7)),
    {"D4_ELEMS": D4_ELEMS, "fixed_point_counts": _fixed_pts},
)

R_E = np.array([[0.0, -1.0], [1.0, 0.0]])
S_E = np.array([[1.0, 0.0], [0.0, -1.0]])


def matpow2(A, k):
    out = np.eye(2)
    for _ in range(k):
        out = out @ A
    return out


def rho_E(k: int, j: int):
    out = matpow2(R_E, k)
    if j:
        out = out @ S_E
    return out


def chi_1d(name: str, k: int, j: int) -> int:
    if name == "A1":
        return 1
    if name == "A2":
        return -1 if j else 1
    if name == "B1":
        return -1 if k % 2 else 1
    if name == "B2":
        return -1 if (k + j) % 2 else 1
    raise ValueError(name)


def build_d4_bases():
    """Return real isotypic bases V[a] (49 x c) and c multiplicities.

    For 1D irreps a=0 only.  For E, a=0,1 with U_g V[a] = sum_b V[b] rho_E(g)[b,a].
    Also return the complex +i eigenbasis Q_E = (V0 - i V1)/sqrt(2).
    """
    out = {}
    for name in ("A1", "A2", "B1", "B2"):
        P = np.zeros((N, N))
        for kj in D4_ELEMS:
            P += chi_1d(name, *kj) * U_D4[kj]
        P /= 8.0
        P = 0.5 * (P + P.T)
        evals, evecs = np.linalg.eigh(P)
        cols = evecs[:, evals > 0.5]
        out[name] = {
            "dim": 1,
            "c": int(cols.shape[1]),
            "V": [cols],
            "proj_rank_trace": float(np.trace(P)),
        }
    # E: use matrix-coefficient projector Q0 = (2/8) sum_g rho_E(g)[0,0] U_g
    Q0 = np.zeros((N, N))
    for kj in D4_ELEMS:
        Q0 += rho_E(*kj)[0, 0] * U_D4[kj]
    Q0 *= 2.0 / 8.0
    Q0 = 0.5 * (Q0 + Q0.T)
    evals, evecs = np.linalg.eigh(Q0)
    V0 = evecs[:, evals > 0.5]
    V1 = U_D4[(1, 0)] @ V0
    out["E"] = {
        "dim": 2,
        "c": int(V0.shape[1]),
        "V": [V0, V1],
        "proj_rank_trace": float(np.trace(Q0)),
    }
    # errors
    for name, bd in out.items():
        err_orth = 0.0
        for Va in bd["V"]:
            err_orth = max(err_orth, float(np.max(np.abs(Va.T @ Va - np.eye(bd["c"])))))
        err_int = 0.0
        if name == "E":
            for kj in D4_ELEMS:
                Rg = rho_E(*kj)
                for a in range(2):
                    lhs = U_D4[kj] @ bd["V"][a]
                    rhs = sum(bd["V"][b] * Rg[b, a] for b in range(2))
                    err_int = max(err_int, float(np.max(np.abs(lhs - rhs))))
        else:
            for kj in D4_ELEMS:
                err_int = max(
                    err_int,
                    float(np.max(np.abs(U_D4[kj] @ bd["V"][0] - chi_1d(name, *kj) * bd["V"][0]))),
                )
        bd["orth_err"] = err_orth
        bd["intertwine_err"] = err_int
    Q_E = (V0 - 1j * V1) / np.sqrt(2.0)
    out["E"]["Q_plus"] = Q_E
    return out


D4_BASES = build_d4_bases()
D4_MULTS = {k: v["c"] for k, v in D4_BASES.items()}

record(
    "D4_multiplicities_(10,3,6,6,12)",
    D4_MULTS == {"A1": 10, "A2": 3, "B1": 6, "B2": 6, "E": 12},
    D4_MULTS,
)
record(
    "D4_bases_orthonormal_and_intertwine",
    max(v["orth_err"] for v in D4_BASES.values()) < 1e-12
    and max(v["intertwine_err"] for v in D4_BASES.values()) < 1e-12,
    {
        k: {"orth_err": v["orth_err"], "intertwine_err": v["intertwine_err"]}
        for k, v in D4_BASES.items()
    },
)
Q_E = D4_BASES["E"]["Q_plus"]
record(
    "E_Qplus_orthonormal_and_U_r_eigen_i",
    float(np.max(np.abs(Q_E.conj().T @ Q_E - np.eye(12)))) < 1e-12
    and float(np.max(np.abs(U_D4[(1, 0)] @ Q_E - 1j * Q_E))) < 1e-12,
    {
        "orth_err": float(np.max(np.abs(Q_E.conj().T @ Q_E - np.eye(12)))),
        "Ur_i_err": float(np.max(np.abs(U_D4[(1, 0)] @ Q_E - 1j * Q_E))),
    },
)

# The ten claimed localizing block orders, ordered triv (A1,A2,B1,B2,E) then std.
TRIV_SIZES = {
    "A1": 1 + 2 * D4_MULTS["A1"],
    "A2": 2 * D4_MULTS["A2"],
    "B1": 2 * D4_MULTS["B1"],
    "B2": 2 * D4_MULTS["B2"],
    "E": 2 * D4_MULTS["E"],
}
STD_SIZES = {k: D4_MULTS[k] for k in ("A1", "A2", "B1", "B2", "E")}
CLAIMED_ORDER = [21, 6, 12, 12, 24, 10, 3, 6, 6, 12]
GOT_ORDER = [TRIV_SIZES[k] for k in ("A1", "A2", "B1", "B2", "E")] + [
    STD_SIZES[k] for k in ("A1", "A2", "B1", "B2", "E")
]
record(
    "ten_block_orders_21,6,12,12,24,10,3,6,6,12",
    GOT_ORDER == CLAIMED_ORDER,
    {"trivial": TRIV_SIZES, "standard": STD_SIZES, "total_block_order": sum(GOT_ORDER)},
)


# ---------------------------------------------------------------------------
# Vertex-triple orbits: Aut(G) and Aut(G) x C3
# ---------------------------------------------------------------------------
def _canon_diff_pair(d1, d2):
    best = None
    for kj in D4_ELEMS:
        f = D4_FUNCS[kj]
        cand = (f(*d1), f(*d2))
        if best is None or cand < best:
            best = cand
    return best


# orbit tables on relative pairs; d1,d2 in Z7^2 represented as int 0..48.
VO_KEY_TO_ID = {}
VO_REUS = []
VO_PAIR_ID = np.zeros((N, N), dtype=np.int32)
for _d1 in VERTICES:
    for _d2 in VERTICES:
        _k = _canon_diff_pair(_d1, _d2)
        if _k not in VO_KEY_TO_ID:
            VO_KEY_TO_ID[_k] = len(VO_KEY_TO_ID)
            VO_REUS.append(_k)
        VO_PAIR_ID[_d1[0] * 7 + _d1[1], _d2[0] * 7 + _d2[1]] = VO_KEY_TO_ID[_k]
VO = len(VO_KEY_TO_ID)


def _cyc_pair(d1, d2):
    return (
        ((d2[0] - d1[0]) % 7, (d2[1] - d1[1]) % 7),
        ((-d1[0]) % 7, (-d1[1]) % 7),
    )


# union-find on 2401 relative pairs; pair index = p1*49+p2
PAIRS = [(d1, d2) for d1 in VERTICES for d2 in VERTICES]
pair_pos = {p: i for i, p in enumerate(PAIRS)}
parent = list(range(len(PAIRS)))


def _find(a):
    while parent[a] != a:
        parent[a] = parent[parent[a]]
        a = parent[a]
    return a


def _union(a, b):
    ra, rb = _find(a), _find(b)
    if ra != rb:
        parent[rb] = ra


for _pa, (_d1, _d2) in enumerate(PAIRS):
    for _kj in D4_ELEMS:
        _f = D4_FUNCS[_kj]
        _q = (_f(*_d1), _f(*_d2))
        _union(_pa, pair_pos[_q])
    _c = _cyc_pair(_d1, _d2)
    # _c components are in VERTICES (pairs of ints); need ensure tuple keys match
    _q = ((int(_c[0][0]), int(_c[0][1])), (int(_c[1][0]), int(_c[1][1])))
    _union(_pa, pair_pos[_q])

_roots = {}
CY_PAIR_ID = np.zeros((N, N), dtype=np.int32)
for _pa, (_d1, _d2) in enumerate(PAIRS):
    _r = _find(_pa)
    if _r not in _roots:
        _roots[_r] = len(_roots)
    CY_PAIR_ID[_d1[0] * 7 + _d1[1], _d2[0] * 7 + _d2[1]] = _roots[_r]
CY = len(_roots)

# arrays over (u,v,w)
_U = np.repeat(np.arange(N), N * N).reshape(N, N, N)
# coordinates of relative pairs
_VX = np.array([v[0] for v in VERTICES])[None, :, None]
_VY = np.array([v[1] for v in VERTICES])[None, :, None]
_WX = np.array([v[0] for v in VERTICES])[None, None, :]
_WY = np.array([v[1] for v in VERTICES])[None, None, :]
_UX = np.array([v[0] for v in VERTICES])[:, None, None]
_UY = np.array([v[1] for v in VERTICES])[:, None, None]
_D1X = (_VX - _UX) % 7
_D1Y = (_VY - _UY) % 7
_D2X = (_WX - _UX) % 7
_D2Y = (_WY - _UY) % 7
_P1 = _D1X * 7 + _D1Y
_P2 = _D2X * 7 + _D2Y
VO_ARR = VO_PAIR_ID[_P1, _P2].astype(np.int32)
CY_ARR = CY_PAIR_ID[_P1, _P2].astype(np.int32)

record(
    "vertex_triple_orbits_Aut_325_and_AutxC3_109",
    VO == 325 and CY == 109,
    {"VO": VO, "CY": CY},
)


def _rep_for_vo(oid: int):
    # find (d1,d2) mapping to oid
    for d1 in VERTICES:
        for d2 in VERTICES:
            if VO_PAIR_ID[d1[0] * 7 + d1[1], d2[0] * 7 + d2[1]] == oid:
                return d1, d2
    raise RuntimeError("no VO rep")


def _rep_for_cy(oid: int):
    for d1 in VERTICES:
        for d2 in VERTICES:
            if CY_PAIR_ID[d1[0] * 7 + d1[1], d2[0] * 7 + d2[1]] == oid:
                return d1, d2
    raise RuntimeError("no CY rep")


VO_REPS = [_rep_for_vo(o) for o in range(VO)]
CY_REPS = [_rep_for_cy(o) for o in range(CY)]

# reversal maps
# same/dist: (u,v,w)->(w,v,u); relative to first vertex u=0: pair (d1,d2)->(d1-d2, -d2)
REV_SAME = np.zeros(CY, dtype=np.int32)
for o, (d1, d2) in enumerate(CY_REPS):
    nd1 = ((d1[0] - d2[0]) % 7, (d1[1] - d2[1]) % 7)
    nd2 = ((-d2[0]) % 7, (-d2[1]) % 7)
    REV_SAME[o] = CY_PAIR_ID[nd1[0] * 7 + nd1[1], nd2[0] * 7 + nd2[1]]
# exactly two equal: canonical (i,i,j) vertices (u,v,w); swap u<->v:
# relative to new first v: pair (u-v=-d1, w-v=d2-d1)
REV_TWO = np.zeros(VO, dtype=np.int32)
for o, (d1, d2) in enumerate(VO_REPS):
    nd1 = ((-d1[0]) % 7, (-d1[1]) % 7)
    nd2 = ((d2[0] - d1[0]) % 7, (d2[1] - d1[1]) % 7)
    REV_TWO[o] = VO_PAIR_ID[nd1[0] * 7 + nd1[1], nd2[0] * 7 + nd2[1]]


def _closed_rel(a, b):
    return max(norm7(b[0] - a[0]), norm7(b[1] - a[1])) <= 1


ZERO_TWO = np.zeros(VO, dtype=bool)
for o, (d1, d2) in enumerate(VO_REPS):
    # zero if closed(v,w) or closed(w,u), with u=0, v=d1, w=d2
    ZERO_TWO[o] = _closed_rel(d1, d2) or _closed_rel(d2, (0, 0))
ZERO_DIST = np.zeros(CY, dtype=bool)
for o, (d1, d2) in enumerate(CY_REPS):
    ZERO_DIST[o] = (
        _closed_rel((0, 0), d1) or _closed_rel(d1, d2) or _closed_rel(d2, (0, 0))
    )

FIX_SAME = int(np.sum(REV_SAME == np.arange(CY)))
FIX_TWO = int(np.sum(REV_TWO == np.arange(VO)))
FIX_DIST = int(np.sum(REV_SAME == np.arange(CY)))  # same vertex involution
record(
    "hermiticity_reversal_fixed_37_each_and_involutive",
    FIX_SAME == 37
    and FIX_TWO == 37
    and bool(np.array_equal(REV_SAME[REV_SAME], np.arange(CY)))
    and bool(np.array_equal(REV_TWO[REV_TWO], np.arange(VO))),
    {"fixed_same": FIX_SAME, "fixed_two": FIX_TWO, "fixed_dist": FIX_DIST},
)
record(
    "zero_product_orbits_117_two_55_dist_and_rev_invariant",
    int(ZERO_TWO.sum()) == 117
    and int(ZERO_DIST.sum()) == 55
    and bool(np.all(ZERO_TWO[REV_TWO] == ZERO_TWO))
    and bool(np.all(ZERO_DIST[REV_SAME] == ZERO_DIST)),
    {
        "zero_two": int(ZERO_TWO.sum()),
        "zero_dist": int(ZERO_DIST.sum()),
        "fixed_zero_two": int(np.sum(ZERO_TWO & (REV_TWO == np.arange(VO)))),
        "fixed_zero_dist": int(np.sum(ZERO_DIST & (REV_SAME == np.arange(CY)))),
    },
)


# ---------------------------------------------------------------------------
# Third-moment parameterization
# ---------------------------------------------------------------------------
FAMILIES = ("same", "two", "dist")


def family_info(m: int):
    info = {
        "same": {"norb": CY, "rev": REV_SAME, "zero": np.zeros(CY, dtype=bool), "active": True}
    }
    if m >= 2:
        info["two"] = {"norb": VO, "rev": REV_TWO, "zero": ZERO_TWO, "active": True}
    else:
        info["two"] = {"norb": 0, "rev": np.zeros(0, dtype=int), "zero": np.zeros(0, dtype=bool), "active": False}
    if m >= 3:
        info["dist"] = {"norb": CY, "rev": REV_SAME, "zero": ZERO_DIST, "active": True}
    else:
        info["dist"] = {"norb": 0, "rev": np.zeros(0, dtype=int), "zero": np.zeros(0, dtype=bool), "active": False}
    return info


def build_parameterization(m: int):
    names = []

    def new(name):
        names.append(name)
        return len(names) - 1

    idx_p = new("p")
    idx_a = [new(f"a_{i}") for i in range(10)]
    idx_b = [new(f"b_{i}") for i in range(10)]
    info = family_info(m)
    codes = {}
    for fam in FAMILIES:
        if not info[fam]["active"]:
            codes[fam] = []
            continue
        norb = info[fam]["norb"]
        rev = info[fam]["rev"]
        zero = info[fam]["zero"]
        c = [None] * norb
        for o in range(norb):
            if zero[o]:
                continue
            ro = int(rev[o])
            if ro == o:
                ir = new(f"T_{fam}_{o}_re")
                c[o] = (ir, 1, -1, 0)
            elif o < ro:
                ir = new(f"T_{fam}_{o}_{ro}_re")
                ii = new(f"T_{fam}_{o}_{ro}_im")
                c[o] = (ir, 1, ii, 1)
                c[ro] = (ir, 1, ii, -1)
        assert all((x is None) == bool(zero[o]) for o, x in enumerate(c))
        codes[fam] = c
    return {
        "m": m,
        "npar": len(names),
        "names": names,
        "idx_p": idx_p,
        "idx_a": idx_a,
        "idx_b": idx_b,
        "codes": codes,
        "info": info,
    }


def triple_orbit(messages, verts):
    i, j, k = messages
    u, v, w = verts
    if i == j == k:
        return ("same", int(CY_ARR[u, v, w]))
    if i == k and j == k:
        raise AssertionError
    if i == j or i == k or j == k:
        if i == j:
            uu, vv, ww = u, v, w
        elif i == k:
            uu, vv, ww = w, u, v
        else:  # j == k
            uu, vv, ww = v, w, u
        o = int(VO_ARR[uu, vv, ww])
        if ZERO_TWO[o]:
            return ("two", None)
        return ("two", o)
    o = int(CY_ARR[u, v, w])
    if ZERO_DIST[o]:
        return ("dist", None)
    return ("dist", o)


def tval_num(messages, verts, x: np.ndarray, par: dict) -> complex:
    fam, o = triple_orbit(messages, verts)
    if o is None:
        return 0.0j
    code = par["codes"][fam][o]
    ir, sr, ii, si = code
    val = sr * x[ir]
    if ii >= 0:
        val += 1j * si * x[ii]
    return complex(val)


def tval_coeff(messages, verts, par: dict) -> np.ndarray:
    out = np.zeros(par["npar"], dtype=complex)
    fam, o = triple_orbit(messages, verts)
    if o is None:
        return out
    ir, sr, ii, si = par["codes"][fam][o]
    out[ir] += sr
    if ii >= 0:
        out[ii] += 1j * si
    return out


def m2_num(ia, ua, ib, vb, x, par):
    d = int(PAIR_ORBIT_ARRAY[ua, vb])
    if ia == ib:
        return float(x[par["idx_a"][d]])
    if CLOSED[ua, vb]:
        return 0.0
    return float(x[par["idx_b"][d]])


PAR11 = build_parameterization(11)
PAR3 = build_parameterization(3)
PAR2 = build_parameterization(2)
record(
    "parameter_count_m11_392_and_breakdown",
    PAR11["npar"] == 392
    and PAR3["npar"] == 392
    and PAR2["npar"] == 338
    and PAR11["npar"] - 21 == 371
    and sum(int((~PAR11["info"][f]["zero"]).sum()) for f in FAMILIES) == 371,
    {
        "m11_npar": PAR11["npar"],
        "m3_npar": PAR3["npar"],
        "m2_npar": PAR2["npar"],
        "level1_slots": 21,
        "level1_free_after_b_closed_zero": 18,
        "third_real_params": PAR11["npar"] - 21,
        "nonzero_orbits": {
            f: int((~PAR11["info"][f]["zero"]).sum())
            for f in FAMILIES
            if PAR11["info"][f]["active"]
        },
        "free_total_after_b_closed_zero": PAR11["npar"] - 3,
    },
)
record(
    "third_moment_slots_543_before_zero_and_371_after",
    543
    == 109 + 325 + 109
    and 543 - 371 == 172
    and int(ZERO_TWO.sum()) + int(ZERO_DIST.sum()) == 172,
)

print(f"[setup done in {time.time() - T0:.2f}s]")


# ---------------------------------------------------------------------------
# Linear relations in the reduced variables
# ---------------------------------------------------------------------------
def build_equalities(m: int, par: dict):
    """Return list of (name, complex coefficient vector) homogeneous equalities."""
    rows = []

    # zero products: b on closed pairs = 0
    for d in CLOSED_ORBITS:
        row = np.zeros(par["npar"], dtype=complex)
        row[par["idx_b"][d]] = 1.0
        rows.append((f"b_closed_{d}", row))

    # degree-2 sum consistency: sum n_d a_d = sum n_d b_d
    row = np.zeros(par["npar"], dtype=complex)
    for d in range(10):
        row[par["idx_a"][d]] = ORBIT_COUNTS[d]
        row[par["idx_b"][d]] = -ORBIT_COUNTS[d]
    rows.append(("sum2_Sa=Sb", row))

    # degree-3 sum consistency.  For a fixed ordered pair of vertices (u,v)
    # and fixed messages of the two-word B, F(i)=sum_w tau(A_{i,w} A_{a,u} A_{b,v})
    # must be independent of the summed message i.  By S_m x Aut(G) symmetry it
    # suffices to test the 10 pair-orbit representatives.
    for d, (u, v) in enumerate(PAIR_REPS):
        # same-message B: (a,b)=(0,0); compare i=0 (all-equal) with i=1 (two-equal)
        S0 = np.zeros(par["npar"], dtype=complex)
        S1 = np.zeros(par["npar"], dtype=complex)
        for w in range(N):
            S0 += tval_coeff((0, 0, 0), (w, u, v), par)
            S1 += tval_coeff((1, 0, 0), (w, u, v), par)
        rows.append((f"sum3_same_d{d}", S1 - S0))

        # distinct-message B: (a,b)=(0,1); compare i=0, i=1 and (if m>=3) i=2
        T0 = np.zeros(par["npar"], dtype=complex)
        for w in range(N):
            T0 += tval_coeff((0, 0, 1), (w, u, v), par)
        for im in range(1, min(3, m)):
            Ti = np.zeros(par["npar"], dtype=complex)
            for w in range(N):
                Ti += tval_coeff((im, 0, 1), (w, u, v), par)
            rows.append((f"sum3_dist_d{d}_i{im}", Ti - T0))
    return rows


def rows_to_real(rows):
    names = []
    out = []
    for name, row in rows:
        if np.max(np.abs(row.imag)) > 1e-12:
            names.append(name + "_im")
            out.append(np.rint(row.imag).astype(np.int64))
        if np.max(np.abs(row.real)) > 1e-12:
            names.append(name + "_re")
            out.append(np.rint(row.real).astype(np.int64))
    return names, np.array(out, dtype=np.int64) if out else np.zeros((0, 0), dtype=np.int64)


def rank_mod(A: np.ndarray, p: int = 1_000_000_007) -> int:
    A = A.astype(np.int64) % p
    nr, nc = A.shape
    r = 0
    for c in range(nc):
        piv = None
        for i in range(r, nr):
            if A[i, c] % p:
                piv = i
                break
        if piv is None:
            continue
        A[[r, piv]] = A[[piv, r]]
        inv = pow(int(A[r, c]), p - 2, p)
        A[r] = (A[r] * inv) % p
        for i in range(nr):
            if i != r and A[i, c] % p:
                A[i] = (A[i] - A[i, c] * A[r]) % p
        r += 1
        if r == nr:
            break
    return r


print(f"[building m=11 constraint rows at {time.time() - T0:.2f}s]")
EQ_ROWS_11 = build_equalities(11, PAR11)
EQ_NAMES_11, EQ_A_11 = rows_to_real(EQ_ROWS_11)
RANK_11_MOD = rank_mod(EQ_A_11)
SV_11 = np.linalg.svd(EQ_A_11.astype(float), compute_uv=False)
RANK_11_SVD = int(np.sum(SV_11 > 1e-7 * max(1.0, SV_11[0])))
record(
    "sum_and_zero_linear_constraints_rank_m11",
    RANK_11_MOD == RANK_11_SVD,
    {
        "n_complex_rows": len(EQ_ROWS_11),
        "n_real_rows": int(EQ_A_11.shape[0]),
        "rank_mod_prime": int(RANK_11_MOD),
        "rank_svd": int(RANK_11_SVD),
        "npar": PAR11["npar"],
        "null_dim_after_equalities": int(PAR11["npar"] - RANK_11_MOD),
        "sample_names": EQ_NAMES_11[:8],
    },
)

# same for m=2 and m=3 (used in reconstruction checks)
EQ_ROWS_2 = build_equalities(2, PAR2)
_, EQ_A_2 = rows_to_real(EQ_ROWS_2)
RANK_2_MOD = rank_mod(EQ_A_2)
EQ_ROWS_3 = build_equalities(3, PAR3)
_, EQ_A_3 = rows_to_real(EQ_ROWS_3)
RANK_3_MOD = rank_mod(EQ_A_3)
record(
    "constraint_ranks_m2_m3",
    RANK_2_MOD <= PAR2["npar"] and RANK_3_MOD == RANK_11_MOD,
    {"m2_nrows": int(EQ_A_2.shape[0]), "m2_rank": int(RANK_2_MOD), "m2_npar": PAR2["npar"],
     "m3_nrows": int(EQ_A_3.shape[0]), "m3_rank": int(RANK_3_MOD), "m3_npar": PAR3["npar"]},
)


def integer_nullspace(A: np.ndarray, p: int = 1_000_000_007, rng=None):
    """A small random basis of the nullspace over the rationals modulo p, then lifted
    to rational vectors via modular Gaussian elimination; returned as float basis
    is fine for testing (the matrix has small integer entries)."""
    # We only need random points satisfying equalities; solve A x = 0 over reals via SVD.
    if A.shape[0] == 0:
        return np.eye(A.shape[1])
    U, S, Vt = np.linalg.svd(A.astype(float), full_matrices=True)
    rank = int(np.sum(S > 1e-8 * max(1.0, S[0])))
    return Vt[rank:].T  # npar x nullity


NULL11 = integer_nullspace(EQ_A_11)
print(f"[nullspace dim m11 {NULL11.shape[1]}, at {time.time() - T0:.2f}s]")


# ---------------------------------------------------------------------------
# Full (unreduced) moment and localizing matrices at small m (and tests at m=11)
# ---------------------------------------------------------------------------
def build_M_full(m: int, x: np.ndarray, par: dict) -> np.ndarray:
    dim = 1 + m * N
    M = np.zeros((dim, dim), dtype=float)
    M[0, 0] = 1.0
    p = x[par["idx_p"]]
    for i in range(m):
        for u in range(N):
            M[0, 1 + i * N + u] = p
            M[1 + i * N + u, 0] = p
    for i in range(m):
        for u in range(N):
            for j in range(m):
                for v in range(N):
                    M[1 + i * N + u, 1 + j * N + v] = m2_num(i, u, j, v, x, par)
    return M


def build_L_full(m: int, x: np.ndarray, par: dict) -> np.ndarray:
    dim = 1 + m * N
    L = np.zeros((dim, dim), dtype=complex)
    p = x[par["idx_p"]]
    L[0, 0] = p
    for j in range(m):
        for v in range(N):
            val = m2_num(0, 0, j, v, x, par)
            L[0, 1 + j * N + v] = val
            L[1 + j * N + v, 0] = val
    for i in range(m):
        for u in range(N):
            for j in range(m):
                for v in range(N):
                    L[1 + i * N + u, 1 + j * N + v] = tval_num(
                        (i, 0, j), (u, 0, v), x, par
                    )
    return L


def build_L_full_center(m: int, x: np.ndarray, par: dict, center_msg: int, center_vertex: int) -> np.ndarray:
    """L for an arbitrary center site a_c: L[b,c]=tau(A_b A_{a_c} A_c)."""
    dim = 1 + m * N
    L = np.zeros((dim, dim), dtype=complex)
    p = x[par["idx_p"]]
    L[0, 0] = p
    for j in range(m):
        for v in range(N):
            val = m2_num(center_msg, center_vertex, j, v, x, par)
            L[0, 1 + j * N + v] = val
            L[1 + j * N + v, 0] = val
    for i in range(m):
        for u in range(N):
            for j in range(m):
                for v in range(N):
                    L[1 + i * N + u, 1 + j * N + v] = tval_num(
                        (i, center_msg, j), (u, center_vertex, v), x, par
                    )
    return L


def std_basis_1perp(K: int) -> np.ndarray:
    """K x (K-1) orthonormal columns spanning vectors orthogonal to all-ones."""
    if K < 2:
        return np.zeros((K, 0))
    B = np.zeros((K, K - 1))
    for j in range(1, K):
        v = np.zeros(K)
        v[:j] = 1.0
        v[j] = -float(j)
        v /= math.sqrt(j * (j + 1.0))
        B[:, j - 1] = v
    return B


def build_Q_L(m: int):
    """H=S_{m-1}xD4-adapted real orthonormal basis of the localizing index space."""
    dim = 1 + m * N
    K = m - 1
    cols = []
    meta = []
    for name in ("A1", "A2", "B1", "B2", "E"):
        bd = D4_BASES[name]
        d = bd["dim"]
        c = bd["c"]
        for a in range(d):
            Va = bd["V"][a]
            if name == "A1" and a == 0:
                q = np.zeros(dim)
                q[0] = 1.0
                cols.append(q)
                meta.append((name, "triv", a, -1, -1))
            for j in range(c):
                q = np.zeros(dim)
                q[1 : 1 + N] = Va[:, j]
                cols.append(q)
                meta.append((name, "triv", a, 0, j))
            for j in range(c):
                q = np.zeros(dim)
                for i in range(1, m):
                    q[1 + i * N : 1 + (i + 1) * N] = Va[:, j] / math.sqrt(K)
                cols.append(q)
                meta.append((name, "triv", a, 1, j))
            if K >= 2:
                B = std_basis_1perp(K)
                for fj in range(K - 1):
                    for j in range(c):
                        q = np.zeros(dim)
                        for i in range(1, m):
                            q[1 + i * N : 1 + (i + 1) * N] = B[i - 1, fj] * Va[:, j]
                        cols.append(q)
                        meta.append((name, "std", a, fj, j))
    Q = np.column_stack(cols)
    return Q, meta


def build_Q_M(m: int):
    """S_m-adapted real orthonormal basis of the moment-matrix index space."""
    dim = 1 + m * N
    cols = []
    meta = []
    q = np.zeros(dim)
    q[0] = 1.0
    cols.append(q)
    meta.append(("triv", -1))
    for u in range(N):
        q = np.zeros(dim)
        for i in range(m):
            q[1 + i * N + u] = 1.0 / math.sqrt(m)
        cols.append(q)
        meta.append(("triv", u))
    if m >= 2:
        B = std_basis_1perp(m)
        for alpha in range(m - 1):
            for u in range(N):
                q = np.zeros(dim)
                for i in range(m):
                    q[1 + i * N + u] = B[i, alpha]
                cols.append(q)
                meta.append(("std", (alpha, u)))
    Q = np.column_stack(cols)
    return Q, meta


def group_L_columns(meta, m):
    """Map block key -> list of column indices for the 10 L blocks."""
    groups = {}
    K = m - 1
    for idx, (name, sec, a, slot, j) in enumerate(meta):
        if sec == "triv":
            if name == "E":
                key = (name, "triv", a)
            else:
                key = (name, "triv", 0)
        else:
            key = (name, "std", a, slot)
        groups.setdefault(key, []).append(idx)
    return groups


print(f"[building Q_L/Q_M bases at {time.time() - T0:.2f}s]")
Q_L_2, META_L_2 = build_Q_L(2)
Q_L_3, META_L_3 = build_Q_L(3)
Q_L_11, META_L_11 = build_Q_L(11)
Q_M_2, META_M_2 = build_Q_M(2)
Q_M_3, META_M_3 = build_Q_M(3)
Q_M_11, META_M_11 = build_Q_M(11)

record(
    "adapted_bases_orthonormal_m2_m3_m11",
    all(
        float(np.max(np.abs(Q.T @ Q - np.eye(Q.shape[1])))) < 1e-12
        for Q in (Q_L_2, Q_L_3, Q_L_11, Q_M_2, Q_M_3, Q_M_11)
    ),
    {
        "QL2": float(np.max(np.abs(Q_L_2.T @ Q_L_2 - np.eye(Q_L_2.shape[1])))),
        "QL3": float(np.max(np.abs(Q_L_3.T @ Q_L_3 - np.eye(Q_L_3.shape[1])))),
        "QL11": float(np.max(np.abs(Q_L_11.T @ Q_L_11 - np.eye(Q_L_11.shape[1])))),
        "QM2": float(np.max(np.abs(Q_M_2.T @ Q_M_2 - np.eye(Q_M_2.shape[1])))),
        "QM3": float(np.max(np.abs(Q_M_3.T @ Q_M_3 - np.eye(Q_M_3.shape[1])))),
        "QM11": float(np.max(np.abs(Q_M_11.T @ Q_M_11 - np.eye(Q_M_11.shape[1])))),
    },
)

# Block-type structure at m=11: per D4 irrep there is one trivial S_m type and
# (m-2) standard S_m types (the latter repeated over the standard carrier);
# E has two real carrier copies in the triv sector.
G_L_11 = group_L_columns(META_L_11, 11)
group_size_summary = {}
for k, idx in sorted(G_L_11.items(), key=lambda kv: str(kv[0])):
    group_size_summary[str(k)] = len(idx)
_bt_ok = True
for _name in ("A1", "A2", "B1", "B2"):
    _tk = [k for k in G_L_11 if k[0] == _name and k[1] == "triv"]
    _sk = [k for k in G_L_11 if k[0] == _name and k[1] == "std"]
    _bt_ok &= len(_tk) == 1 and len(_sk) == 9
    _bt_ok &= all(len(G_L_11[k]) == TRIV_SIZES[_name] for k in _tk)
    _bt_ok &= all(len(G_L_11[k]) == STD_SIZES[_name] for k in _sk)
_tk = [k for k in G_L_11 if k[0] == "E" and k[1] == "triv"]
_sk = [k for k in G_L_11 if k[0] == "E" and k[1] == "std"]
_bt_ok &= len(_tk) == 2 and all(len(G_L_11[k]) == TRIV_SIZES["E"] for k in _tk)
_bt_ok &= len(_sk) == 18 and all(len(G_L_11[k]) == STD_SIZES["E"] for k in _sk)
_bt_ok &= sum(len(v) for v in G_L_11.values()) == 540
record(
    "m11_adapted_basis_decomposes_into_ten_block_types_repeated",
    _bt_ok,
    {"n_groups": len(G_L_11), "group_sizes": group_size_summary},
)


# ---------------------------------------------------------------------------
# Reconstruction at m=2 and m=3 from the reduced blocks
# ---------------------------------------------------------------------------
def extract_L_blocks(L: np.ndarray, Q: np.ndarray, meta, m: int):
    """Decompose Q^T L Q; return canonical 10 blocks (or 5 at m=2) and errors."""
    Lq = Q.T @ L @ Q
    groups = group_L_columns(meta, m)
    # block-diagonal residual
    labels = np.empty(Q.shape[1], dtype=int)
    keys = list(groups.keys())
    for li, k in enumerate(keys):
        labels[groups[k]] = li
    off = labels[:, None] != labels[None, :]
    off_res = float(np.max(np.abs(Lq[off]))) if np.any(off) else 0.0
    blocks = {}
    max_same_types_res = 0.0
    for name in ("A1", "A2", "B1", "B2", "E"):
        idx_t = groups[(name, "triv", 0)]
        Bt = Lq[np.ix_(idx_t, idx_t)]
        blocks[(name, "triv")] = Bt
        if name == "E":
            for a in (1,):
                idx2 = groups[(name, "triv", a)]
                max_same_types_res = max(
                    max_same_types_res, float(np.max(np.abs(Lq[np.ix_(idx2, idx2)] - Bt)))
                )
        if m >= 3:
            idx_s = groups[(name, "std", 0, 0)]
            Bs = Lq[np.ix_(idx_s, idx_s)]
            blocks[(name, "std")] = Bs
            for a in range(1 if name != "E" else 2):
                for fj in range(m - 2):
                    if name != "E" and a != 0:
                        continue
                    if name == "E" and a == 0 and fj == 0:
                        continue
                    idx2 = groups[(name, "std", a, fj)]
                    max_same_types_res = max(
                        max_same_types_res,
                        float(np.max(np.abs(Lq[np.ix_(idx2, idx2)] - Bs))),
                    )
    # rebuild from canonical blocks
    Lq_rec = np.zeros_like(Lq)
    for key, idx in groups.items():
        name, sec = key[0], key[1]
        B = blocks[(name, sec)]
        Lq_rec[np.ix_(idx, idx)] = B
    L_rec = Q @ Lq_rec @ Q.T
    rec_res = float(np.max(np.abs(L_rec - L)))
    herm_res = float(np.max(np.abs(L - L.conj().T)))
    return {
        "blocks": blocks,
        "off_res": off_res,
        "same_type_res": max_same_types_res,
        "reconstruction_res": rec_res,
        "hermiticity_res": herm_res,
        "Lq": Lq,
        "L_rec": L_rec,
    }


def direct_M_blocks(x, m: int, par: dict):
    p = x[par["idx_p"]]
    A = np.zeros((N, N))
    B = np.zeros((N, N))
    for u in range(N):
        for v in range(N):
            d = int(PAIR_ORBIT_ARRAY[u, v])
            A[u, v] = x[par["idx_a"][d]]
            B[u, v] = 0.0 if CLOSED[u, v] else x[par["idx_b"][d]]
    T = np.zeros((N + 1, N + 1))
    T[0, 0] = 1.0
    T[0, 1:] = math.sqrt(m) * p
    T[1:, 0] = math.sqrt(m) * p
    T[1:, 1:] = A + (m - 1.0) * B
    S = A - B
    return T, S


def extract_M_blocks(M, Q, m: int):
    Mq = Q.T @ M @ Q
    dim = M.shape[0]
    triv_idx = np.arange(0, N + 1)
    labels = np.zeros(dim, dtype=int)
    # group labels: triv =0; std blocks by alpha
    pos = N + 1
    for alpha in range(m - 1):
        labels[pos : pos + N] = alpha + 1
        pos += N
    off = labels[:, None] != labels[None, :]
    off_res = float(np.max(np.abs(Mq[off]))) if np.any(off) else 0.0
    Bt = Mq[np.ix_(triv_idx, triv_idx)]
    Bs = None
    same_res = 0.0
    if m >= 2:
        Bs = Mq[np.ix_(np.arange(N + 1, N + 1 + N), np.arange(N + 1, N + 1 + N))]
        for alpha in range(1, m - 1):
            idx = np.arange(N + 1 + alpha * N, N + 1 + (alpha + 1) * N)
            same_res = max(same_res, float(np.max(np.abs(Mq[np.ix_(idx, idx)] - Bs))))
    Mq_rec = np.zeros_like(Mq)
    Mq_rec[np.ix_(triv_idx, triv_idx)] = Bt
    for alpha in range(m - 1):
        idx = np.arange(N + 1 + alpha * N, N + 1 + (alpha + 1) * N)
        Mq_rec[np.ix_(idx, idx)] = Bs
    M_rec = Q @ Mq_rec @ Q.T
    return {
        "B_triv": Bt,
        "B_std": Bs,
        "off_res": off_res,
        "same_type_res": same_res,
        "reconstruction_res": float(np.max(np.abs(M_rec - M))),
        "sym_res": float(np.max(np.abs(M - M.T))),
    }


NULL2 = integer_nullspace(EQ_A_2)
NULL3 = integer_nullspace(EQ_A_3)
print(f"[starting m=2,3 reconstruction trials at {time.time() - T0:.2f}s]")
rng = np.random.default_rng(20261220)
recon_results = {}
for m, par, QL, ML, QM, MM, NULL in (
    (2, PAR2, Q_L_2, META_L_2, Q_M_2, META_M_2, NULL2),
    (3, PAR3, Q_L_3, META_L_3, Q_M_3, META_M_3, NULL3),
):
    trials = []
    for trial in range(3):
        y = rng.normal(size=NULL.shape[1])
        x = NULL @ y
        # normalize x to a moderate scale
        x = x / max(1.0, float(np.max(np.abs(x))))
        L = build_L_full(m, x, par)
        M = build_M_full(m, x, par)
        d = extract_L_blocks(L, QL, ML, m)
        dm = extract_M_blocks(M, QM, m)
        Tdir, Sdir = direct_M_blocks(x, m, par)
        err_triv = float(np.max(np.abs(dm["B_triv"] - Tdir)))
        err_std = (
            float(np.max(np.abs(dm["B_std"] - Sdir))) if m >= 2 else 0.0
        )
        # spectra: L vs blocks repeated according to group dimensions
        eigL = np.linalg.eigvalsh(L)
        eig_union = []
        for name in ("A1", "A2", "B1", "B2", "E"):
            dcar = D4_BASES[name]["dim"]
            groups = group_L_columns(ML, m)
            nrep_triv = sum(1 for k in groups if k[0] == name and k[1] == "triv")
            # E has two a-copies, others one; each copy carries dcar eigenvalues
            Bt = d["blocks"][(name, "triv")]
            eig_union.extend(list(np.linalg.eigvalsh(Bt)) * nrep_triv)
            if m >= 3:
                nrep_std = sum(1 for k in groups if k[0] == name and k[1] == "std")
                Bs = d["blocks"][(name, "std")]
                eig_union.extend(list(np.linalg.eigvalsh(Bs)) * nrep_std)
        eig_union = np.sort(np.array(eig_union))
        # Here nrep_triv counts groups (a=0 and a=1 for E) each of size triv or 2c; for 1D dcar=1.
        # For E nrep_triv=2 handles the 2 carrier copies; good. For std nrep counts a and fj copies.
        spec_err = float(np.max(np.abs(eigL - eig_union)))
        trials.append(
            {
                "trial": trial,
                "L_offblock_res": d["off_res"],
                "L_same_type_res": d["same_type_res"],
                "L_reconstruction_res": d["reconstruction_res"],
                "L_hermiticity_res": d["hermiticity_res"],
                "L_spectrum_vs_block_union_res": spec_err,
                "M_offblock_res": dm["off_res"],
                "M_same_type_res": dm["same_type_res"],
                "M_reconstruction_res": dm["reconstruction_res"],
                "M_symmetric_res": dm["sym_res"],
                "M_triv_vs_direct_res": err_triv,
                "M_std_vs_direct_res": err_std,
            }
        )
    recon_results[f"m{m}"] = trials
    worst = {
        k: max(tr[k] for tr in trials)
        for k in trials[0]
        if k != "trial"
    }
    record(
        f"reconstruction_m{m}_full_M_L_from_blocks",
        all(v < 1e-10 for v in worst.values()),
        {"worst_residuals": worst, "n_trials": len(trials)},
    )

# m=11: invariance checks on a constraint-satisfying random point (no dense block transform yet)
y = rng.normal(size=NULL11.shape[1])
x11 = NULL11 @ y
x11 = x11 / max(1.0, float(np.max(np.abs(x11))))
print(f"[building m=11 full L at {time.time() - T0:.2f}s]")
L11 = build_L_full(11, x11, PAR11)
M11 = build_M_full(11, x11, PAR11)
# H-invariance checks via generators: D4 r,s on vertices and S_{m-1} transposition of messages 1,2
def permute_sites_L(perm_messages, perm_vertices):
    # returns index permutation P with new index for old index
    dim = 1 + 11 * N
    P = np.zeros((dim, dim))
    P[0, 0] = 1.0
    for i in range(11):
        for u in range(N):
            newi = perm_messages[i]
            newu = perm_vertices[u]
            P[1 + newi * N + newu, 1 + i * N + u] = 1.0
    return P


trans = list(range(11))
trans[1], trans[2] = 2, 1
inv_res = {}
for label, pm, pv in (
    ("r", list(range(11)), D4_PERMS[(1, 0)]),
    ("s", list(range(11)), D4_PERMS[(0, 1)]),
    ("swap_messages_1_2", trans, np.arange(N)),
):
    P = permute_sites_L(pm, pv)
    inv_res[label] = float(np.max(np.abs(L11 - P @ L11 @ P.T)))
record(
    "m11_full_L_is_H_invariant_under_generators",
    max(inv_res.values()) < 1e-10,
    {"residuals": inv_res},
)
# full M is S_m x Aut(G) invariant: check a message swap and lattice translation/rotation
def permute_sites_M(pm, pv):
    dim = 1 + 11 * N
    P = np.zeros((dim, dim))
    P[0, 0] = 1.0
    for i in range(11):
        for u in range(N):
            P[1 + pm[i] * N + pv[u], 1 + i * N + u] = 1.0
    return P


trans_M = list(range(11))
trans_M[0], trans_M[1] = 1, 0
trans_v = np.array([VERT_INDEX[((VERTICES[u][0] + 1) % 7, VERTICES[u][1])] for u in range(N)])
M_inv = {
    "msg_swap_0_1": float(np.max(np.abs(M11 - permute_sites_M(trans_M, np.arange(N)) @ M11 @ permute_sites_M(trans_M, np.arange(N)).T))),
    "translate_x": float(np.max(np.abs(M11 - permute_sites_M(list(range(11)), trans_v) @ M11 @ permute_sites_M(list(range(11)), trans_v).T))),
}
record("m11_full_M_is_S_m_x_Aut_invariant", max(M_inv.values()) < 1e-10, M_inv)
print(f"[m=11 full checks done at {time.time() - T0:.2f}s]")


# ---------------------------------------------------------------------------
# Lead-hint cross-check: E block via Q_E^H L Q_E on the U_r=+i eigenspace
# ---------------------------------------------------------------------------
def build_E_plus_basis(m: int):
    """Return (W_triv, W_std) complex bases of the U_r=+i E sectors.

    W_triv has columns msg0 and symmetric-others copies of Q_E = im(P_E P_+).
    W_std is indexed by standard S_{m-1} coordinates (K>=2).
    """
    dim = 1 + m * N
    K = m - 1
    Qp = D4_BASES["E"]["Q_plus"]
    c = Qp.shape[1]
    cols_triv = []
    for j in range(c):
        q = np.zeros(dim, dtype=complex)
        q[1 : 1 + N] = Qp[:, j]
        cols_triv.append(q)
    for j in range(c):
        q = np.zeros(dim, dtype=complex)
        for i in range(1, m):
            q[1 + i * N : 1 + (i + 1) * N] = Qp[:, j] / math.sqrt(K)
        cols_triv.append(q)
    W_triv = np.column_stack(cols_triv)
    W_std = None
    if K >= 2:
        B = std_basis_1perp(K)
        cols_std = []
        for fj in range(K - 1):
            for j in range(c):
                q = np.zeros(dim, dtype=complex)
                for i in range(1, m):
                    q[1 + i * N : 1 + (i + 1) * N] = B[i - 1, fj] * Qp[:, j]
                cols_std.append(q)
        W_std = np.column_stack(cols_std)
    return W_triv, W_std


def check_E_lead_basis(m: int, x: np.ndarray, par: dict, L: np.ndarray, QL, ML):
    d = extract_L_blocks(L, QL, ML, m)
    Wt, Ws = build_E_plus_basis(m)
    Bt_plus = Wt.conj().T @ L @ Wt
    res = {
        "W_triv_orth_err": float(np.max(np.abs(Wt.conj().T @ Wt - np.eye(Wt.shape[1])))),
        "E_triv_plus_vs_real_block_res": float(
            np.max(np.abs(Bt_plus - d["blocks"][("E", "triv")]))
        ),
        "E_triv_plus_hermiticity_res": float(np.max(np.abs(Bt_plus - Bt_plus.conj().T))),
    }
    if Ws is not None:
        Bs_plus = Ws.conj().T @ L @ Ws
        res["W_std_orth_err"] = float(np.max(np.abs(Ws.conj().T @ Ws - np.eye(Ws.shape[1]))))
        # Bs_plus has dim c*(m-2); it is block diagonal with identical c x c blocks
        c = D4_BASES["E"]["c"]
        blocks = [
            Bs_plus[j * c : (j + 1) * c, j * c : (j + 1) * c] for j in range(m - 2)
        ]
        res["E_std_plus_vs_real_block_res"] = float(
            max(np.max(np.abs(b - d["blocks"][("E", "std")])) for b in blocks)
        )
        off = 0.0
        for a in range(m - 2):
            for b in range(m - 2):
                if a != b:
                    off = max(
                        off,
                        float(
                            np.max(
                                np.abs(
                                    Bs_plus[
                                        a * c : (a + 1) * c, b * c : (b + 1) * c
                                    ]
                                )
                            )
                        ),
                    )
        res["E_std_plus_offblock_res"] = off
    return res


for m, par, QL, ML, NULL in ((2, PAR2, Q_L_2, META_L_2, NULL2), (3, PAR3, Q_L_3, META_L_3, NULL3)):
    x = NULL @ rng.normal(size=NULL.shape[1])
    x = x / max(1.0, float(np.max(np.abs(x))))
    L = build_L_full(m, x, par)
    er = check_E_lead_basis(m, x, par, L, QL, ML)
    record(
        f"E_block_via_Qplus_lead_hint_m{m}",
        max(er.values()) < 1e-10,
        er,
    )

# Also check E block at m=11 on x11
er11 = check_E_lead_basis(11, x11, PAR11, L11, Q_L_11, META_L_11)
record(
    "E_block_via_Qplus_lead_hint_m11",
    max(er11.values()) < 1e-9,
    er11,
)
print(f"[E lead-basis checks done at {time.time() - T0:.2f}s]")


# ---------------------------------------------------------------------------
# Independent reduced block coefficient builder (linear in the 392 params)
# and its verification against full projection at m=2,3,11.
# ---------------------------------------------------------------------------
def build_L_block_coeffs(m: int, par: dict):
    npar = par["npar"]
    K = m - 1
    name_order = ("A1", "A2", "B1", "B2", "E")

    def kernel(V, messages):
        c = V.shape[1]
        out = np.zeros((c, c, npar), dtype=complex)
        for u in range(N):
            vu = V[u, :]
            for w in range(N):
                fam, o = triple_orbit(messages, (u, 0, w))
                if o is None:
                    continue
                ir, sr, ii, si = par["codes"][fam][o]
                O = np.outer(vu, V[w, :])
                out[:, :, ir] += sr * O
                if ii >= 0:
                    out[:, :, ii] += 1j * si * O
        return out

    out = []
    for name in name_order:
        bd = D4_BASES[name]
        c = bd["c"]
        V0 = bd["V"][0]
        ks = kernel(V0, (0, 0, 0))
        k01 = kernel(V0, (0, 0, 1))
        kd = kernel(V0, (1, 0, 1))
        koff = kernel(V0, (1, 0, 2)) if m >= 3 else np.zeros((c, c, npar), dtype=complex)
        Acoef = np.zeros((c, npar), dtype=complex)
        Bcoef = np.zeros((c, npar), dtype=complex)
        for j in range(c):
            for u in range(N):
                d = int(PAIR_ORBIT_ARRAY[0, u])
                Acoef[j, par["idx_a"][d]] += V0[u, j]
                Bcoef[j, par["idx_b"][d]] += V0[u, j]
        ep = np.zeros(npar, dtype=complex)
        ep[par["idx_p"]] = 1.0
        bs = (1 if name == "A1" else 0) + 2 * c
        C = np.zeros((bs, bs, npar), dtype=complex)
        if name == "A1":
            C[0, 0] = ep
            for j in range(c):
                C[0, 1 + j] = Acoef[j]
                C[0, 1 + c + j] = math.sqrt(K) * Bcoef[j]
            o1 = 1
        else:
            o1 = 0
        for i in range(c):
            for j in range(c):
                C[o1 + i, o1 + j] = ks[i, j]
                C[o1 + i, o1 + c + j] = math.sqrt(K) * k01[i, j]
                C[o1 + c + i, o1 + c + j] = kd[i, j] + (K - 1) * koff[i, j]
        for j in range(bs):
            for i in range(j + 1, bs):
                C[i, j] = np.conjugate(C[j, i])
        asym = float(np.max(np.abs(C - np.conjugate(np.transpose(C, (1, 0, 2))))))
        out.append({"name": name, "sector": "triv", "size": bs, "coef": C, "const": np.zeros((bs, bs), dtype=complex), "asym": asym})
        if K >= 2:
            Cs = kd - koff
            asym2 = float(np.max(np.abs(Cs - np.conjugate(np.transpose(Cs, (1, 0, 2))))))
            Cs = 0.5 * (Cs + np.conjugate(np.transpose(Cs, (1, 0, 2))))
            out.append({"name": name, "sector": "std", "size": c, "coef": Cs, "const": np.zeros((c, c), dtype=complex), "asym": asym2})
    return out


def build_M_block_coeffs(m: int, par: dict):
    npar = par["npar"]
    TM = np.zeros((N + 1, N + 1, npar), dtype=float)
    TS = np.zeros((N, N, npar), dtype=float)
    for u in range(N):
        TM[0, 1 + u, par["idx_p"]] += math.sqrt(m)
        TM[1 + u, 0, par["idx_p"]] += math.sqrt(m)
    for u in range(N):
        for v in range(N):
            d = int(PAIR_ORBIT_ARRAY[u, v])
            TM[1 + u, 1 + v, par["idx_a"][d]] += 1.0
            TM[1 + u, 1 + v, par["idx_b"][d]] += (m - 1.0)
            TS[u, v, par["idx_a"][d]] += 1.0
            TS[u, v, par["idx_b"][d]] -= 1.0
    TM = TM.astype(complex)
    TS = TS.astype(complex)
    return [
        {"name": "M2_triv", "sector": "M2", "size": N + 1, "coef": TM,
         "const": np.array([[1.0] + [0.0] * N] + [[0.0] * (N + 1) for _ in range(N)], dtype=complex)},
        {"name": "M2_std", "sector": "M2", "size": N, "coef": TS,
         "const": np.zeros((N, N), dtype=complex)},
    ]


def eval_block(blk, x):
    C = blk["coef"]
    b = blk["size"]
    vec = C.reshape((b * b, -1), order="F") @ x
    return blk["const"] + vec.reshape((b, b), order="F")


print(f"[building independent coefficient blocks at {time.time() - T0:.2f}s]")
BLOCKS11 = build_L_block_coeffs(11, PAR11)
MBLOCKS11 = build_M_block_coeffs(11, PAR11)
record(
    "independent_L_block_coeffs_count_sizes_hermitian",
    [(b["name"], b["sector"], b["size"]) for b in BLOCKS11]
    == [
        ("A1", "triv", 21), ("A1", "std", 10),
        ("A2", "triv", 6), ("A2", "std", 3),
        ("B1", "triv", 12), ("B1", "std", 6),
        ("B2", "triv", 12), ("B2", "std", 6),
        ("E", "triv", 24), ("E", "std", 12),
    ]
    and max(b["asym"] for b in BLOCKS11) < 1e-12,
    {"blocks": [{"name": b["name"], "sector": b["sector"], "size": b["size"], "hermitize_asymmetry": b["asym"]} for b in BLOCKS11]},
)

# Evaluate our coefficient blocks at random feasible x and compare with Q_L^T L Q_L
for m, par, QL, ML, NULL in ((2, PAR2, Q_L_2, META_L_2, NULL2), (3, PAR3, Q_L_3, META_L_3, NULL3)):
    x = NULL @ rng.normal(size=NULL.shape[1])
    x = x / max(1.0, float(np.max(np.abs(x))))
    L = build_L_full(m, x, par)
    d = extract_L_blocks(L, QL, ML, m)
    blocks = build_L_block_coeffs(m, par)
    errs = {}
    for blk in blocks:
        B = eval_block(blk, x)
        key = (blk["name"], blk["sector"])
        errs[str(key)] = float(np.max(np.abs(B - d["blocks"][key])))
    record(
        f"independent_coeff_blocks_match_full_projection_m{m}",
        max(errs.values()) < 1e-10,
        {"max_abs_err": max(errs.values()), "n_blocks": len(blocks)},
    )

# m=11: compare our evaluated blocks with Q_L^T L Q_L for x11
print(f"[m=11 coefficient-vs-projection check at {time.time() - T0:.2f}s]")
d11 = extract_L_blocks(L11, Q_L_11, META_L_11, 11)
errs11 = {}
for blk in BLOCKS11:
    B = eval_block(blk, x11)
    key = (blk["name"], blk["sector"])
    errs11[str(key)] = float(np.max(np.abs(B - d11["blocks"][key])))
record(
    "independent_coeff_blocks_match_full_projection_m11",
    max(errs11.values()) < 1e-9,
    {"max_abs_err": max(errs11.values()), "n_blocks": len(BLOCKS11), "worst": max(errs11, key=errs11.get)},
)
print(f"[independent block checks done at {time.time() - T0:.2f}s]")


# ---------------------------------------------------------------------------
# Optional independent SDP solve (used for cross-checking the specialist)
# ---------------------------------------------------------------------------
def solve_independent_sdp(
    m: int = 11,
    include_sum2: bool = True,
    use_strong_S_bound: bool = True,
    solver: str = "SCS",
    eps: float = 1e-6,
    max_iters: int = 30000,
    p_fixed: float | None = None,
):
    """Solve the independently assembled corrected NPA-2 SDP with CVXPY.

    Note: this function is not executed on plain import; the caller controls it.
    Returns a dict with status, value, x (if available), residuals.
    """
    import warnings

    import cvxpy as cp

    par = build_parameterization(m)
    blocks = build_L_block_coeffs(m, par)
    mblocks = build_M_block_coeffs(m, par)
    rows = build_equalities(m, par)
    if not include_sum2:
        rows = [(nm, r) for nm, r in rows if not nm.startswith("sum2_")]
    names, Aint = rows_to_real(rows)
    if m >= 2:
        U, S, Vt = np.linalg.svd(Aint.astype(float), full_matrices=False)
        r = int(np.sum(S > 1e-8 * max(1.0, S[0])))
        Aeq = U[:, :r].T @ Aint.astype(float)
    else:
        Aeq = Aint.astype(float)
    x = cp.Variable(par["npar"])
    cons = []
    for blk in blocks + mblocks:
        B = eval_block(blk, x)
        cons.append(B >> 0)
    cons.append(Aeq @ x == 0.0)
    cons.append(x[par["idx_p"]] >= 0.0)
    cons.append(N * x[par["idx_p"]] <= 1.0)
    S_expr = sum(int(ORBIT_COUNTS[d]) * x[par["idx_a"][d]] for d in range(10))
    if use_strong_S_bound:
        cons.append(S_expr <= x[par["idx_p"]])
    else:
        cons.append(S_expr <= N * x[par["idx_p"]])
    for d in range(10):
        cons.append(x[par["idx_a"][d]] >= 0.0)
        cons.append(x[par["idx_b"][d]] >= 0.0)
    # valid operator inequalities: tau(A_a A_b) <= tau(H A_b) = S for every pair
    if include_sum2:
        for d in range(10):
            cons.append(x[par["idx_a"][d]] <= S_expr)
            cons.append(x[par["idx_b"][d]] <= S_expr)
    if p_fixed is not None:
        cons.append(x[par["idx_p"]] == float(p_fixed))
        obj = cp.Minimize(0.0)
    else:
        obj = cp.Maximize(x[par["idx_p"]])
    prob = cp.Problem(obj, cons)
    t0 = time.time()
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        try:
            if solver == "CLARABEL":
                prob.solve(
                    solver=cp.CLARABEL,
                    tol_gap_abs=eps,
                    tol_gap_rel=eps,
                    tol_feas=eps,
                    max_iter=max_iters,
                )
            else:
                prob.solve(solver=cp.SCS, eps_abs=eps, eps_rel=eps, max_iters=max_iters)
        except Exception as exc:
            return {
                "status": "exception",
                "exception": f"{type(exc).__name__}: {exc}",
                "warnings": [str(w.message) for w in caught],
                "solve_time_s": time.time() - t0,
            }
    out = {
        "solver": solver,
        "status": prob.status,
        "value": None if prob.value is None else float(prob.value),
        "solve_time_s": time.time() - t0,
        "warnings": [str(w.message) for w in caught],
        "x": None,
    }
    if x.value is not None:
        xv = np.asarray(x.value, dtype=float)
        out["x"] = xv
        out["p"] = float(xv[par["idx_p"]])
        out["Np"] = float(N * xv[par["idx_p"]])
        out["S"] = float(ORBIT_COUNTS @ xv[par["idx_a"]])
        out["S_minus_p"] = out["S"] - out["p"]
        out["eq_res"] = float(np.max(np.abs(Aeq @ xv))) if Aeq.size else 0.0
        min_e = []
        for blk in blocks + mblocks:
            B = eval_block(blk, xv)
            ev = np.linalg.eigvalsh(0.5 * (B + B.conj().T))
            min_e.append(float(ev[0]))
        out["min_block_eig"] = min(min_e)
        out["min_block_eigs"] = min_e
    return out


# ---------------------------------------------------------------------------
# Constraint-rank decomposition
# ---------------------------------------------------------------------------
def _rank_subset(prefixes):
    sel = [i for i, nm in enumerate(EQ_NAMES_11) if any(nm.startswith(p) for p in prefixes)]
    if not sel:
        return 0
    return int(rank_mod(EQ_A_11[sel]))


RANK_BCLOSED = _rank_subset(["b_closed_"])
RANK_SUM2 = _rank_subset(["sum2_"])
RANK_SUM3 = _rank_subset(["sum3_"])
record(
    "constraint_rank_decomposition_3+1+23=27",
    (RANK_BCLOSED, RANK_SUM2, RANK_SUM3, RANK_BCLOSED + RANK_SUM2 + RANK_SUM3)
    == (3, 1, 23, 27),
    {
        "rank_b_closed": RANK_BCLOSED,
        "rank_Sa_eq_Sb": RANK_SUM2,
        "rank_third_sum_consistency": RANK_SUM3,
        "rank_total": int(RANK_11_MOD),
        "n_third_complex_rows": sum(1 for nm, _ in EQ_ROWS_11 if nm.startswith("sum3_")),
    },
)

# ---------------------------------------------------------------------------
# Optional independent SDP evidence
# ---------------------------------------------------------------------------
def run_optional_independent_sdp():
    out = {}
    r_fix = solve_independent_sdp(
        m=11, solver="SCS", eps=1e-8, max_iters=50000, p_fixed=0.001
    )
    out["fixed_p_0.001_SCS_eps1e-8"] = _summarize_sdp_result(r_fix)
    r_max = solve_independent_sdp(
        m=11, solver="SCS", eps=1e-5, max_iters=15000
    )
    out["max_p_SCS_eps1e-5"] = _summarize_sdp_result(r_max)
    return out


def _summarize_sdp_result(r):
    keys = [
        "solver",
        "status",
        "value",
        "p",
        "Np",
        "S",
        "S_minus_p",
        "eq_res",
        "min_block_eig",
        "solve_time_s",
        "warnings",
        "exception",
    ]
    out = {k: r.get(k) for k in keys if k in r}
    if r.get("x") is not None:
        par = PAR11
        x = r["x"]
        out["min_a"] = float(min(x[par["idx_a"]]))
        out["min_b"] = float(min(x[par["idx_b"]]))
        out["max_a_over_S"] = float(max(x[par["idx_a"]]) / r["S"]) if r["S"] else None
        out["S_over_Np_sq"] = float(r["S"] / (N * r["p"] ** 2)) if r["p"] else None
    return out


# ---------------------------------------------------------------------------
# Solver results audit (filled in below; reads only, never imports for values)
# ---------------------------------------------------------------------------
def _load_solver_module():
    import importlib.util

    spec = importlib.util.spec_from_file_location("npa2_solver_audited", SOLVER_SCRIPT)
    if spec is None or spec.loader is None:
        raise RuntimeError("cannot load solver module spec")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def _map_solver_x_to_ours(xs, mod):
    """Translate the specialist's x_vector into my independent parameter order.

    Uses only the solver's public orbit representatives/codes as labels; all
    verification arithmetic afterwards uses this verifier's own code.
    """
    xs = np.asarray(xs, dtype=float)
    m = 11
    ps = mod.build_parameterization(m)
    # level-1
    x = np.zeros(PAR11["npar"], dtype=float)
    x[PAR11["idx_p"]] = xs[ps["idx_p"]]
    for d in range(10):
        x[PAR11["idx_a"][d]] = xs[ps["idx_a"][d]]
        x[PAR11["idx_b"][d]] = xs[ps["idx_b"][d]]
    # third moments: evaluate specialist's t_dense on each of MY orbit reps
    mismatches = []
    for fam in FAMILIES:
        info = PAR11["info"][fam]
        if not info["active"]:
            continue
        for o in range(info["norb"]):
            if info["zero"][o]:
                continue
            if fam == "same":
                d1, d2 = CY_REPS[o]
                messages, verts = (0, 0, 0), (0, VERT_INDEX[d1], VERT_INDEX[d2])
            elif fam == "two":
                d1, d2 = VO_REPS[o]
                messages, verts = (0, 0, 1), (0, VERT_INDEX[d1], VERT_INDEX[d2])
            else:
                d1, d2 = CY_REPS[o]
                messages, verts = (0, 1, 2), (0, VERT_INDEX[d1], VERT_INDEX[d2])
            fam_s, o_s = mod.t_orbit_of(messages, verts)
            if fam_s != fam or o_s is None:
                mismatches.append((fam, o, fam_s, o_s))
                continue
            z = complex(ps["t_dense"][fam_s][o_s] @ xs)
            ir, sr, ii, si = PAR11["codes"][fam][o]
            if ii < 0:
                x[ir] = z.real
            else:
                x[ir] = z.real
                x[ii] = si * z.imag
    return x, {"mapping_mismatches": mismatches}


def _audit_solver_results_legacy():
    """Audit results/npa2_sdp.json if the specialist has produced it.

    The audit reads the reported x_vector and independently rebuilds the full
    localizing/moment blocks with our own coefficient arrays.  If the JSON only
    contains summary residuals, we report what could be cross-checked.
    """
    if not SOLVER_RESULTS.exists():
        return {"present": False, "note": "results/npa2_sdp.json absent at verification time"}
    try:
        data = json.loads(SOLVER_RESULTS.read_text())
    except Exception as exc:
        record("solver_results_json_parseable", False, {"exception": str(exc)})
        return {"present": True, "parseable": False}
    record("solver_results_json_present_and_parseable", True, {"m": data.get("m")})
    info = {
        "present": True,
        "top_keys": sorted(data.keys()),
        "m": data.get("m"),
        "reported_solves": data.get("solves"),
        "reported_residuals_summary": None,
    }
    res = data.get("residuals")
    if isinstance(res, dict):
        info["reported_residuals_summary"] = {
            k: res.get(k)
            for k in (
                "p",
                "S",
                "Np",
                "S_minus_p",
                "S_a_minus_S_b",
                "sum_constraint_max_abs_residual",
                "max_abs_b_closed",
                "min_a",
                "min_b",
                "all_blocks_psd_within_1e-8",
            )
            if k in res
        }
    xs = data.get("x_vector")
    if xs is None and isinstance(data.get("SCS"), dict):
        xs = data["SCS"].get("x_vector")
    if xs is None:
        info["witness_audit"] = {
            "available": False,
            "note": "no x_vector in JSON; see specialist results/notes",
        }
        return info
    try:
        mod = _load_solver_module()
        x_ours, mapping = _map_solver_x_to_ours(xs, mod)
    except Exception as exc:
        info["witness_audit"] = {"available": True, "mapping_exception": f"{type(exc).__name__}: {exc}"}
        return info
    # independent verification of the mapped witness
    eq_res = float(np.max(np.abs(EQ_A_11.astype(float) @ x_ours)))
    b_closed = float(max(abs(x_ours[PAR11["idx_b"][d]]) for d in CLOSED_ORBITS))
    p = float(x_ours[PAR11["idx_p"]])
    S = float(ORBIT_COUNTS @ x_ours[PAR11["idx_a"]])
    min_a = float(min(x_ours[PAR11["idx_a"]]))
    min_b = float(min(x_ours[PAR11["idx_b"]]))
    max_a_over_S = float(max(x_ours[PAR11["idx_a"]]) / S) if S > 0 else None
    max_b_over_S = float(max(x_ours[PAR11["idx_b"]]) / S) if S > 0 else None
    evals = {}
    for blk in BLOCKS11 + MBLOCKS11:
        B = eval_block(blk, x_ours)
        ev = np.linalg.eigvalsh(0.5 * (B + B.conj().T))
        evals[blk["name"] + "_" + blk["sector"]] = {
            "size": blk["size"],
            "min_eig": float(ev[0]),
            "max_eig": float(ev[-1]),
        }
    min_eig = min(v["min_eig"] for v in evals.values())
    info["witness_audit"] = {
        "available": True,
        "mapping": mapping,
        "independent": {
            "p": p,
            "Np": float(N * p),
            "S": S,
            "S_minus_p": float(S - p),
            "S_over_Np_sq": float(S / (N * p * p)) if p > 0 else None,
            "Sa_minus_Sb": float(ORBIT_COUNTS @ x_ours[PAR11["idx_a"]]
                                 - ORBIT_COUNTS @ x_ours[PAR11["idx_b"]]),
            "eq_max_abs_residual": eq_res,
            "max_abs_b_closed": b_closed,
            "min_a": min_a,
            "min_b": min_b,
            "max_a_over_S": max_a_over_S,
            "max_b_over_S": max_b_over_S,
            "min_block_eig": min_eig,
            "block_eigs": evals,
        },
        "reported_residuals": res,
    }
    ok = (
        eq_res < 1e-6
        and b_closed < 1e-8
        and p > 0
        and min_a >= -1e-6
        and min_b >= -1e-6
        and S <= p + 1e-6
        and min_eig >= -1e-5
    )
    record("solver_witness_satisfies_independent_corrected_constraints", bool(ok), {
        "p": p, "S": S, "eq_res": eq_res, "min_block_eig": min_eig,
        "min_a": min_a, "min_b": min_b, "b_closed": b_closed,
    })
    return info


# ---------------------------------------------------------------------------
# Addendum audit of the specialist's final npa2_sdp.json witnesses
# ---------------------------------------------------------------------------
def _report_block_key(blk):
    if blk["name"].startswith("M2_"):
        return blk["name"]
    return blk["name"] + "_" + blk["sector"]


def _independent_block_metrics(x):
    evals = {}
    for blk in BLOCKS11 + MBLOCKS11:
        B = eval_block(blk, x)
        ev = np.linalg.eigvalsh(0.5 * (B + B.conj().T))
        evals[_report_block_key(blk)] = {
            "size": int(blk["size"]),
            "min_eig": float(ev[0]),
            "max_eig": float(ev[-1]),
        }
    return evals


def _full_matrix_metrics(x):
    M = build_M_full(11, x, PAR11)
    L = build_L_full(11, x, PAR11)
    evM = np.linalg.eigvalsh(M)
    evL = np.linalg.eigvalsh(0.5 * (L + L.conj().T))
    return {
        "full_M_dim": int(M.shape[0]),
        "full_M_min_eig": float(evM[0]),
        "full_M_max_eig": float(evM[-1]),
        "full_M_hermiticity_err": float(np.max(np.abs(M - M.conj().T))),
        "full_L_dim": int(L.shape[0]),
        "full_L_min_eig": float(evL[0]),
        "full_L_max_eig": float(evL[-1]),
        "full_L_hermiticity_err": float(np.max(np.abs(L - L.conj().T))),
        "full_L_max_abs_imag_part": float(np.max(np.abs(L.imag))),
    }


def _clique_audit_independent(x):
    Q = [
        VERT_INDEX[(0, 0)],
        VERT_INDEX[(0, 1)],
        VERT_INDEX[(1, 0)],
        VERT_INDEX[(1, 1)],
    ]
    clique_ok = all(bool(CLOSED[u, v]) for u in Q for v in Q)
    L0 = build_L_full_center(11, x, PAR11, 0, 0)
    ev0 = np.linalg.eigvalsh(0.5 * (L0 + L0.conj().T))
    Ls = [build_L_full_center(11, x, PAR11, 0, u) for u in Q]
    evs = [np.linalg.eigvalsh(0.5 * (L + L.conj().T)) for L in Ls]
    min_eigs = [float(ev[0]) for ev in evs]
    spec_diff = float(max(np.max(np.abs(ev - ev0)) for ev in evs))
    LQ = np.sum(Ls, axis=0)
    evQ = np.linalg.eigvalsh(0.5 * (LQ + LQ.conj().T))
    zero_pair_max = 0.0
    for k in (0, 1, 2):
        for w in range(N):
            for u in Q:
                for v in Q:
                    zero_pair_max = max(
                        zero_pair_max,
                        abs(tval_num((0, 1, k), (u, v, w), x, PAR11)),
                    )
    # message transitivity spot check
    Lm1 = build_L_full_center(11, x, PAR11, 1, 0)
    evm1 = np.linalg.eigvalsh(0.5 * (Lm1 + Lm1.conj().T))
    msg_spec_diff = float(np.max(np.abs(evm1 - ev0)))
    return {
        "Q_vertices": [[0, 0], [0, 1], [1, 0], [1, 1]],
        "Q_is_clique": bool(clique_ok),
        "site_localizing_min_eigs_on_Q": min_eigs,
        "spectrum_max_abs_diff_Q_vs_L_a0": spec_diff,
        "message1_center_spectrum_max_abs_diff": msg_spec_diff,
        "clique_localizing_min_eig_sum_of_site_matrices": float(evQ[0]),
        "clique_localizing_max_eig_sum_of_site_matrices": float(evQ[-1]),
        "max_abs_third_moment_with_clique_pair": float(zero_pair_max),
        "redundancy_math": (
            "L_{A_i(Q)} = sum_{u in Q} L_{A_i^u}; every site matrix is a "
            "unitary conjugate of L_{a0} for an S_m x Aut(G)-invariant moment "
            "functional, hence PSD; L_{H-A_i(Q)} is the sum over u outside Q; "
            "A_i(Q)A_j(Q)=0 is a sum of site zero products. No new independent "
            "degree-3 PSD constraint."
        ),
    }


def audit_solver_results():
    if not SOLVER_RESULTS.exists():
        return {"present": False, "note": "results/npa2_sdp.json absent at verification time"}
    try:
        data = json.loads(SOLVER_RESULTS.read_text())
    except Exception as exc:
        record("solver_results_json_parseable", False, {"exception": str(exc)})
        return {"present": True, "parseable": False}
    record("solver_results_json_present_and_parseable", True, {"m": data.get("m"), "top_keys": sorted(data.keys())})
    info = {
        "present": True,
        "top_keys": sorted(data.keys()),
        "meta": data.get("meta"),
        "symmetry_validation": data.get("symmetry_validation"),
        "threshold_bisection": data.get("threshold_bisection"),
        "m11_verdict_reported": (data.get("m11") or {}).get("verdict"),
        "witnesses": {},
        "clique_audit": None,
        "full_matrix_audit": {},
    }
    m11 = data.get("m11") or {}
    fixed = m11.get("fixed_p_SCS") or {}
    entries = []
    if isinstance(fixed, dict):
        for label, entry in fixed.items():
            if isinstance(entry, dict) and entry.get("x_vector") is not None:
                entries.append((str(label), entry))
    if not entries:
        legacy = _audit_solver_results_legacy()
        info["legacy_fallback"] = legacy
        return info
    try:
        mod = _load_solver_module()
    except Exception as exc:
        info["solver_module_load_exception"] = f"{type(exc).__name__}: {exc}"
        mod = None

    all_x = {}
    for label, entry in entries:
        xs = entry.get("x_vector")
        reported_res = entry.get("residuals") or {}
        wa = {
            "reported_status": entry.get("status"),
            "reported_solve_time_s": entry.get("solve_time_s"),
            "reported_residuals": reported_res,
        }
        if mod is None:
            info["witnesses"][label] = wa
            continue
        try:
            x_ours, mapping = _map_solver_x_to_ours(xs, mod)
        except Exception as exc:
            wa["mapping_exception"] = f"{type(exc).__name__}: {exc}"
            info["witnesses"][label] = wa
            continue
        all_x[label] = x_ours
        p = float(x_ours[PAR11["idx_p"]])
        S = float(ORBIT_COUNTS @ x_ours[PAR11["idx_a"]])
        Sb = float(ORBIT_COUNTS @ x_ours[PAR11["idx_b"]])
        Np = float(N * p)
        min_a = float(min(x_ours[PAR11["idx_a"]]))
        min_b = float(min(x_ours[PAR11["idx_b"]]))
        b_closed = float(max(abs(x_ours[PAR11["idx_b"][d]]) for d in CLOSED_ORBITS))
        eq_all = float(np.max(np.abs(EQ_A_11.astype(float) @ x_ours)))
        non_b = [i for i, nm in enumerate(EQ_NAMES_11) if not nm.startswith("b_closed_")]
        eq_sum = float(np.max(np.abs(EQ_A_11[non_b].astype(float) @ x_ours))) if non_b else 0.0
        evals = _independent_block_metrics(x_ours)
        min_eig = min(v["min_eig"] for v in evals.values())
        max_aS = float(max(x_ours[PAR11["idx_a"]]) / S) if S > 0 else None
        max_bS = float(max(x_ours[PAR11["idx_b"]]) / S) if S > 0 else None
        rep_blocks = reported_res.get("block_min_eigs") or {}
        block_min_diffs = {}
        block_max_diffs = {}
        # My D4 convention uses s:(a,b)->(a,-b); the specialist's uses the
        # conjugate reflection s:(a,b)->(b,a).  This swaps the labels B1<->B2.
        def _reported_key(k):
            if k.startswith("B1_"):
                return "B2_" + k[3:]
            if k.startswith("B2_"):
                return "B1_" + k[3:]
            return k

        for key, v in evals.items():
            rk = _reported_key(key)
            if rk in rep_blocks:
                block_min_diffs[key] = abs(v["min_eig"] - rep_blocks[rk].get("min_eig", np.nan))
                block_max_diffs[key] = abs(v["max_eig"] - rep_blocks[rk].get("max_eig", np.nan))
        residual_diffs = {}
        for key in ("p", "S", "Np", "S_minus_p", "S_a_minus_S_b", "sum_constraint_max_abs_residual", "max_abs_b_closed", "min_a", "min_b"):
            if key in reported_res and reported_res[key] is not None:
                ours = {
                    "p": p,
                    "S": S,
                    "Np": Np,
                    "S_minus_p": S - p,
                    "S_a_minus_S_b": S - Sb,
                    "sum_constraint_max_abs_residual": eq_sum,
                    "max_abs_b_closed": b_closed,
                    "min_a": min_a,
                    "min_b": min_b,
                }[key]
                residual_diffs[key] = abs(float(ours) - float(reported_res[key]))
        max_block_diff = max([0.0] + list(block_min_diffs.values()) + list(block_max_diffs.values()))
        max_res_diff = max([0.0] + list(residual_diffs.values()))
        within_1e8 = bool(min_eig >= -1e-8)
        near_feasible = bool(
            eq_all < 1e-10
            and b_closed < 1e-10
            and p > 0.0
            and min_a >= -1e-9
            and min_b >= -1e-9
            and S <= p + 1e-9
            and max_aS is not None and max_aS <= 1.0 + 1e-7
            and max_bS is not None and max_bS <= 1.0 + 1e-7
            and min_eig >= -5e-8
        )
        wa.update({
            "mapping_mismatches": mapping.get("mapping_mismatches"),
            "block_label_convention": "my D4 s=(a,-b) vs specialist s=(b,a): B1<->B2 labels swapped; spectra compared under this swap",
            "independent": {
                "p": p,
                "S": S,
                "Sb": Sb,
                "Np": Np,
                "S_minus_p": S - p,
                "Sa_minus_Sb": S - Sb,
                "S_over_Np_sq": float(S / (N * p * p)) if p > 0 else None,
                "eq_all_max_abs_residual": eq_all,
                "eq_sum_consistency_max_abs_residual": eq_sum,
                "max_abs_b_closed": b_closed,
                "min_a": min_a,
                "min_b": min_b,
                "max_a_over_S": max_aS,
                "max_b_over_S": max_bS,
                "min_block_eig": min_eig,
                "all_blocks_psd_within_1e-8": within_1e8,
                "block_eigs": evals,
                "block_min_eig_diffs_vs_reported": block_min_diffs,
                "block_max_eig_diffs_vs_reported": block_max_diffs,
                "residual_diffs_vs_reported": residual_diffs,
                "max_block_diff_vs_reported": max_block_diff,
                "max_residual_diff_vs_reported": max_res_diff,
                "numerically_near_feasible": near_feasible,
                "x_l_inf": float(np.max(np.abs(x_ours))),
                "x_l2": float(np.linalg.norm(x_ours)),
            },
        })
        fmc = _full_matrix_metrics(x_ours)
        wa["full_matrix"] = fmc
        info["full_matrix_audit"][label] = fmc
        record(
            f"solver_fixed_p_{label}_witness_independent_rebuild_matches_reported",
            bool(
                len(mapping.get("mapping_mismatches", [])) == 0
                and max_block_diff < 1e-9
                and max_res_diff < 1e-9
                and max(block_min_diffs.values() or [0.0]) < 1e-9
            ),
            {
                "mapping_mismatches": len(mapping.get("mapping_mismatches", [])),
                "max_residual_diff": max_res_diff,
                "max_block_eig_diff": max_block_diff,
                "min_block_eig": min_eig,
                "within_1e-8": within_1e8,
                "reported_within_1e-8": reported_res.get("all_blocks_psd_within_1e-8"),
                "residual_diffs": residual_diffs,
            },
        )
        record(
            f"solver_fixed_p_{label}_witness_numerically_near_feasible",
            near_feasible,
            {
                "p": p, "S": S, "Np": Np, "min_block_eig": min_eig,
                "min_a": min_a, "min_b": min_b, "eq_all": eq_all,
                "b_closed": b_closed, "max_a_over_S": max_aS,
                "max_b_over_S": max_bS, "S_over_Np_sq": float(S / (N * p * p)) if p > 0 else None,
            },
        )
        record(
            f"solver_fixed_p_{label}_reported_psd_threshold_consistent",
            bool(bool(reported_res.get("all_blocks_psd_within_1e-8")) == within_1e8),
            {"reported": reported_res.get("all_blocks_psd_within_1e-8"), "independent": within_1e8, "min_eig": min_eig},
        )
        info["witnesses"][label] = wa

    # reported witness_full_matrix_checks are for the 0.0005 witness
    rep_full = m11.get("witness_full_matrix_checks")
    if isinstance(rep_full, dict) and "0.0005" in all_x:
        ours = info["full_matrix_audit"]["0.0005"]
        diff_full = {
            k: abs(float(ours[k]) - float(rep_full[k]))
            for k in (
                "full_M_min_eig", "full_M_max_eig", "full_M_hermiticity_err",
                "full_L_min_eig", "full_L_max_eig", "full_L_hermiticity_err",
                "full_L_max_abs_imag_part",
            )
            if k in rep_full
        }
        dim_ok = ours["full_M_dim"] == rep_full.get("full_M_dim") == 540 and ours["full_L_dim"] == rep_full.get("full_L_dim") == 540
        info["reported_vs_independent_full_matrix_diffs"] = diff_full
        record(
            "solver_0.0005_reported_full_540x540_M_L_checks_match_independent",
            bool(dim_ok and max(diff_full.values()) < 1e-9),
            {"dim_540_ok": dim_ok, "max_diff": max(diff_full.values()), "diffs": diff_full},
        )

    # clique localizing redundancy audit on the 0.0005 witness
    if "0.0005" in all_x:
        ca = _clique_audit_independent(all_x["0.0005"])
        rep_ca = m11.get("clique_localizing_audit") or {}
        compare = {}
        if rep_ca:
            compare["min_eigs_max_abs_diff"] = float(
                max(
                    abs(a - b)
                    for a, b in zip(
                        ca["site_localizing_min_eigs_on_Q"],
                        rep_ca.get("site_localizing_min_eigs_on_Q", []),
                    )
                )
            ) if rep_ca.get("site_localizing_min_eigs_on_Q") else None
            compare["sum_min_eig_diff"] = abs(
                ca["clique_localizing_min_eig_sum_of_site_matrices"]
                - float(rep_ca.get("clique_localizing_min_eig_sum_of_site_matrices", np.nan))
            )
            compare["zero_pair_max_reported"] = rep_ca.get("max_abs_third_moment_with_clique_pair")
            compare["reported_new_constraint"] = rep_ca.get("new_independent_psd_constraint_added")
        ca["reported_comparison"] = compare
        info["clique_audit"] = ca
        record(
            "clique_localizing_redundancy_claim_independently_verified",
            bool(
                ca["Q_is_clique"]
                and ca["spectrum_max_abs_diff_Q_vs_L_a0"] < 1e-10
                and ca["message1_center_spectrum_max_abs_diff"] < 1e-10
                and ca["max_abs_third_moment_with_clique_pair"] == 0.0
                and ca["clique_localizing_min_eig_sum_of_site_matrices"] >= -1e-7
                and (not rep_ca or rep_ca.get("new_independent_psd_constraint_added") is False)
            ),
            {
                "Q_is_clique": ca["Q_is_clique"],
                "spectrum_diff_Q_vs_a0": ca["spectrum_max_abs_diff_Q_vs_L_a0"],
                "message1_spectrum_diff": ca["message1_center_spectrum_max_abs_diff"],
                "min_eig_sum_of_Q_site_matrices": ca["clique_localizing_min_eig_sum_of_site_matrices"],
                "max_abs_clique_pair_third_moment": ca["max_abs_third_moment_with_clique_pair"],
                "reported_comparison": compare,
            },
        )
    return info


# ---------------------------------------------------------------------------
# Main / output
# ---------------------------------------------------------------------------
if __name__ == "__main__":
    import argparse

    ap = argparse.ArgumentParser()
    ap.add_argument(
        "--independent-sdp",
        action="store_true",
        help="also run the optional independent SCS cross-check (slow)",
    )
    args = ap.parse_args()
    extra = {}
    if args.independent_sdp:
        print(f"[running optional independent SDP at {time.time() - T0:.2f}s]")
        extra["independent_sdp"] = run_optional_independent_sdp()
        print(f"[optional independent SDP done at {time.time() - T0:.2f}s]")
    extra["solver_audit"] = audit_solver_results()
    # refresh checks count after solver audit
    summary = {
        "n_checks": len(CHECKS),
        "n_pass": sum(1 for c in CHECKS if c["pass"]),
        "n_fail": sum(1 for c in CHECKS if not c["pass"]),
        "failed": [c["name"] for c in CHECKS if not c["pass"]],
    }
    out = {
        "task": "task-13 npa2-verifier",
        "campaign": "2026-12-20_alpha-star-c7-sq-close",
        "tree": "tree-2741210b4d3f76c9",
        "script": "checks/npa2_verify.py",
        "elapsed_s": time.time() - T0,
        "environment": {
            "CUDA_VISIBLE_DEVICES": os.environ.get("CUDA_VISIBLE_DEVICES"),
            "PYTHONDONTWRITEBYTECODE": os.environ.get("PYTHONDONTWRITEBYTECODE"),
            "OPENBLAS_NUM_THREADS": os.environ.get("OPENBLAS_NUM_THREADS"),
            "OMP_NUM_THREADS": os.environ.get("OMP_NUM_THREADS"),
        },
        "summary": summary,
        "checks": CHECKS,
        "key_counts": {
            "pair_orbits": 10,
            "pair_orbit_counts": ORBIT_COUNTS.tolist(),
            "vertex_triple_orbits_Aut": VO,
            "cyclic_orbits_Aut_x_C3": CY,
            "reversal_fixed": {"same": FIX_SAME, "two": FIX_TWO, "dist": FIX_DIST},
            "zero_orbits": {"two": int(ZERO_TWO.sum()), "dist": int(ZERO_DIST.sum())},
            "third_real_params_m11": 371,
            "level1_slots": 21,
            "npar_m11": PAR11["npar"],
            "npar_m3": PAR3["npar"],
            "npar_m2": PAR2["npar"],
            "npar_free_after_b_closed_zero": PAR11["npar"] - 3,
            "D4_multiplicities": D4_MULTS,
            "block_orders_claimed": CLAIMED_ORDER,
            "block_orders_derived": GOT_ORDER,
            "equality_real_rows": int(EQ_A_11.shape[0]),
            "equality_rank": int(RANK_11_MOD),
            "rank_breakdown": {
                "b_closed": RANK_BCLOSED,
                "Sa_eq_Sb": RANK_SUM2,
                "third_sum_consistency": RANK_SUM3,
            },
        },
        "extra": extra,
    }
    OUT_PATH.parent.mkdir(parents=True, exist_ok=True)
    OUT_PATH.write_text(json.dumps(out, indent=2))
    print(f"Wrote {OUT_PATH} with {summary['n_checks']} checks: {summary['n_pass']} PASS, {summary['n_fail']} FAIL")
    print(f"Total elapsed {time.time() - T0:.2f}s")
    if summary["n_fail"]:
        print("FAILED:", ", ".join(summary["failed"]))
