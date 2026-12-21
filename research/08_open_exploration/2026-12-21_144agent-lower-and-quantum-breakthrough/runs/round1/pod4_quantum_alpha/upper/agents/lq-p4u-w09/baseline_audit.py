#!/usr/bin/env python3
"""Seat 9 (lq-p4u-w09): independent from-scratch audit of the degree-3 baseline.

This script re-derives, in its own code, the symmetry-reduced degree-3 tracial
localizing SDP for alpha*(C7 (strong) C7) described in the old campaign
`research/08_open_exploration/2026-12-20_alpha-star-c7-sq-close/`.

What is checked (all independent of the old scripts; old JSON is only read for
the consistency audit):

  A. Graph C7 (strong) C7, |V|=49, closed neighbourhood, 49 maximal 2x2 cliques.
  B. Aut(G)=(D14 x D14) rtimes S2 order 392; stabilizer D4 order 8; orbit counts.
  C. D4 irreps on V=Z7^2: multiplicities (10,3,6,6,12) and explicit bases.
  D. Pair orbits (10), triple orbits under Aut (325) and Aut x C3 (109),
     reversal fixed orbits (37 each), zero-product orbits (117, 55), giving
     371 real third-moment parameters + 21 level-1 slots = 392 slots.
  E. Exact integer/Fraction rank of the degree-3 sum-consistency equalities
     (level-2 S_a=S_b plus third-moment sum rules) and with the 3 b_closed rows.
  F. Localizing block sizes [21,10,6,3,12,6,12,6,24,12] derived from the
     H=S_{m-1} x D4 decomposition, plus M2 blocks 50 and 49; explicit basis Q.
  G. Full 1+m*49 moment / localizing matrix reconstruction at random moment
     points in the equality nullspace is unitarily equivalent to the reduced
     blocks (m=3,10,11), and M2 likewise.
  H. Own cvxpy/CLARABEL solve of the reduced SDP at m=10 (max p) and m=11
     (CLARABEL max p, SCS fixed p=0.0005); residuals and min eigenvalues.
  I. Consistency/fragility audit of the old campaign README, notes and JSON.

Normalization: tau(X)=Tr(X)/d, tau(1)=1. p=tau(A_a), N p = tau(H)=1/d <= 1.
We never assume tau(H X)=tau(X) or H=I/d.

Run (mandated environment):
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 \\
  OMP_NUM_THREADS=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \\
  baseline_audit.py [--skip-sdp]
"""
from __future__ import annotations

import argparse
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

HERE = Path(__file__).resolve().parent
OUT_DIR = HERE / "outputs"
OUT_PATH = OUT_DIR / "baseline_audit.json"

# old campaign location (read-only source)
OLD_CAMPAIGN = HERE.parents[6] / "2026-12-20_alpha-star-c7-sq-close"
if not OLD_CAMPAIGN.exists():
    for cand in [
        HERE.parents[6] / "2026-12-20_alpha-star-c7-sq-close",
        HERE.parents[5] / "2026-12-20_alpha-star-c7-sq-close",
    ]:
        if cand.exists():
            OLD_CAMPAIGN = cand
            break

N = 49
VERTICES = [(a, b) for a in range(7) for b in range(7)]
VIDX = {v: i for i, v in enumerate(VERTICES)}


def norm7(x: int) -> int:
    return min(x % 7, (-x) % 7)


def orbit_key_from_delta(dx: int, dy: int):
    a, b = norm7(dx), norm7(dy)
    return (min(a, b), max(a, b))


ORBITS = sorted({orbit_key_from_delta(x, y) for x in range(7) for y in range(7)})
OIDX = {o: i for i, o in enumerate(ORBITS)}
N_ORBITS = len(ORBITS)
ORBIT_COUNTS = np.array(
    [sum(orbit_key_from_delta(x, y) == o for x in range(7) for y in range(7)) for o in ORBITS],
    dtype=float,
)
CLOSED_ORBITS = [OIDX[(0, 0)], OIDX[(0, 1)], OIDX[(1, 1)]]

CLOSED = np.zeros((N, N), dtype=bool)
for _i, (_x1, _y1) in enumerate(VERTICES):
    for _j, (_x2, _y2) in enumerate(VERTICES):
        if max(norm7(_x2 - _x1), norm7(_y2 - _y1)) <= 1:
            CLOSED[_i, _j] = True
ADJ = CLOSED.copy()
np.fill_diagonal(ADJ, False)


def pair_orbit_index(u: int, v: int) -> int:
    x1, y1 = VERTICES[u]
    x2, y2 = VERTICES[v]
    return OIDX[orbit_key_from_delta(x2 - x1, y2 - y1)]


PAIR_ORB = np.zeros((N, N), dtype=np.int32)
for _u in range(N):
    for _v in range(N):
        PAIR_ORB[_u, _v] = pair_orbit_index(_u, _v)


# ---------------------------------------------------------------------------
# D4 stabilizer of vertex 0 (as a permutation group on V=Z7^2)
# ---------------------------------------------------------------------------
def _elt_perm(s1: int, s2: int, sw: int) -> np.ndarray:
    p = np.zeros(N, dtype=np.int32)
    for i, (x, y) in enumerate(VERTICES):
        if sw:
            xx, yy = (s1 * y) % 7, (s2 * x) % 7
        else:
            xx, yy = (s1 * x) % 7, (s2 * y) % 7
        p[i] = VIDX[(int(xx), int(yy))]
    return p


def _comp(a: np.ndarray, b: np.ndarray) -> np.ndarray:
    return a[b]


def build_d4_elements():
    r = _elt_perm(-1, 1, 1)  # (x,y) -> (-y,x), rotation by 90 deg
    s = _elt_perm(1, 1, 1)  # (x,y) -> (y,x), reflection
    assert np.array_equal(_comp(_comp(s, r), s), _comp(_comp(r, r), r))
    rinv = _comp(_comp(r, r), r)
    assert np.array_equal(_comp(r, rinv), np.arange(N))
    elems = []
    for k in range(4):
        rk = np.arange(N, dtype=np.int32)
        for _ in range(k):
            rk = _comp(r, rk)
        for j in (0, 1):
            p = rk if j == 0 else _comp(rk, s)
            elems.append((k, j, p))
    assert len({tuple(p.tolist()) for _, _, p in elems}) == 8
    return elems, r, s


D4_ELEMS, D4_R, D4_S = build_d4_elements()

_R_E = np.array([[0.0, -1.0], [1.0, 0.0]])
_S_E = np.array([[1.0, 0.0], [0.0, -1.0]])


def _matpow(A: np.ndarray, k: int) -> np.ndarray:
    out = np.eye(A.shape[0])
    for _ in range(k):
        out = out @ A
    return out


def rho_E(k: int, j: int) -> np.ndarray:
    out = _matpow(_R_E, k)
    if j:
        out = out @ _S_E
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


def chi_E(k: int, j: int) -> float:
    # character of the 2D irrep, r^k s^j
    if j == 0:
        return float([2, 0, -2, 0][k])
    return 0.0


D4_IRREPS = ("A1", "A2", "B1", "B2", "E")
D4_DIM = {"A1": 1, "A2": 1, "B1": 1, "B2": 1, "E": 2}


def d4_fixed_counts():
    out = {}
    for k, j, p in D4_ELEMS:
        out[(k, j)] = int(np.sum(p == np.arange(N)))
    return out


def d4_multiplicities_by_character():
    fix = d4_fixed_counts()
    mult = {}
    for name in ("A1", "A2", "B1", "B2"):
        mult[name] = (
            sum(chi_1d(name, k, j) * fix[(k, j)] for k, j, _ in D4_ELEMS) / 8.0
        )
    mult["E"] = sum(chi_E(k, j) * fix[(k, j)] for k, j, _ in D4_ELEMS) / 8.0
    return {k: int(round(v)) for k, v in mult.items()}, fix


def build_d4_adapted_bases():
    U = {}
    for k, j, p in D4_ELEMS:
        M = np.zeros((N, N))
        M[p, np.arange(N)] = 1.0
        U[(k, j)] = M
    out = {}
    for name in ("A1", "A2", "B1", "B2"):
        Q = np.zeros((N, N))
        for k, j, p in D4_ELEMS:
            Q += chi_1d(name, k, j) * U[(k, j)]
        Q /= 8.0
        Q = 0.5 * (Q + Q.T)
        evals, evecs = np.linalg.eigh(Q)
        cols = evecs[:, evals > 0.5]
        err = 0.0
        for k, j, p in D4_ELEMS:
            err = max(err, float(np.max(np.abs(U[(k, j)] @ cols - chi_1d(name, k, j) * cols))))
        out[name] = {
            "dim": 1,
            "c": int(cols.shape[1]),
            "V": [cols],
            "intertwine_err": err,
            "orth_err": float(np.max(np.abs(cols.T @ cols - np.eye(cols.shape[1])))),
        }
    # E: use the (0,0)-matrix element of rho_E to isolate one component
    Q0 = np.zeros((N, N))
    for k, j, p in D4_ELEMS:
        Q0 += rho_E(k, j)[0, 0] * U[(k, j)]
    Q0 *= 2.0 / 8.0
    Q0 = 0.5 * (Q0 + Q0.T)
    evals, evecs = np.linalg.eigh(Q0)
    V0 = evecs[:, evals > 0.5]
    V1 = U[(1, 0)] @ V0
    err = 0.0
    for k, j, p in D4_ELEMS:
        Rg = rho_E(k, j)
        lhs0 = U[(k, j)] @ V0
        rhs0 = V0 * Rg[0, 0] + V1 * Rg[1, 0]
        lhs1 = U[(k, j)] @ V1
        rhs1 = V0 * Rg[0, 1] + V1 * Rg[1, 1]
        err = max(err, float(np.max(np.abs(lhs0 - rhs0))), float(np.max(np.abs(lhs1 - rhs1))))
    W = np.column_stack([V0, V1])
    out["E"] = {
        "dim": 2,
        "c": int(V0.shape[1]),
        "V": [V0, V1],
        "intertwine_err": err,
        "orth_err": float(np.max(np.abs(W.T @ W - np.eye(W.shape[1])))),
    }
    return out


D4_BASES = build_d4_adapted_bases()
D4_MULTS = {k: v["c"] for k, v in D4_BASES.items()}


# ---------------------------------------------------------------------------
# Vertex triple / cyclic orbits under Aut(G) = Z7^2 rtimes H, H order 8
# ---------------------------------------------------------------------------
H_SIGNED_PERMS = []
for _s1 in (1, -1):
    for _s2 in (1, -1):
        for _sw in (0, 1):
            H_SIGNED_PERMS.append((_s1, _s2, _sw))


def _h_apply(d, s1, s2, sw):
    x = (s1 * d[0]) % 7
    y = (s2 * d[1]) % 7
    if sw:
        return (y, x)
    return (x, y)


def canon_ordered_triple(u, v, w):
    """Canonical ordered vertex triple modulo Aut(G): translate u to 0 then H."""
    d1 = ((v[0] - u[0]) % 7, (v[1] - u[1]) % 7)
    d2 = ((w[0] - u[0]) % 7, (w[1] - u[1]) % 7)
    best = None
    for s1, s2, sw in H_SIGNED_PERMS:
        cand = (_h_apply(d1, s1, s2, sw), _h_apply(d2, s1, s2, sw))
        if best is None or cand < best:
            best = cand
    return best


def canon_cyclic_triple(u, v, w):
    """Canonical triple modulo Aut(G) and cyclic rotation of the three slots."""
    vs = (u, v, w)
    best = None
    for r in range(3):
        cand = canon_ordered_triple(vs[r], vs[(r + 1) % 3], vs[(r + 2) % 3])
        if best is None or cand < best:
            best = cand
    return best


def build_vertex_orbit_maps():
    ord_keys = set()
    cyc_keys = set()
    for d1 in VERTICES:
        for d2 in VERTICES:
            k_ord = canon_ordered_triple((0, 0), d1, d2)
            k_cyc = canon_cyclic_triple((0, 0), d1, d2)
            ord_keys.add(k_ord)
            cyc_keys.add(k_cyc)
    ord_keys = sorted(ord_keys)
    cyc_keys = sorted(cyc_keys)
    ord_map = {k: i for i, k in enumerate(ord_keys)}
    cyc_map = {k: i for i, k in enumerate(cyc_keys)}
    ord_reps = [None] * len(ord_keys)
    cyc_reps = [None] * len(cyc_keys)
    for d1 in VERTICES:
        for d2 in VERTICES:
            k_ord = canon_ordered_triple((0, 0), d1, d2)
            i = ord_map[k_ord]
            if ord_reps[i] is None:
                ord_reps[i] = ((0, 0), d1, d2)
            k_cyc = canon_cyclic_triple((0, 0), d1, d2)
            j = cyc_map[k_cyc]
            if cyc_reps[j] is None:
                cyc_reps[j] = ((0, 0), d1, d2)
    return ord_keys, cyc_keys, ord_map, cyc_map, ord_reps, cyc_reps


ORD_KEYS, CYC_KEYS, ORD_MAP, CYC_MAP, ORD_REPS, CYC_REPS = build_vertex_orbit_maps()


def ord_orbit_index(u, v, w) -> int:
    return ORD_MAP[canon_ordered_triple(u, v, w)]


def cyc_orbit_index(u, v, w) -> int:
    return CYC_MAP[canon_cyclic_triple(u, v, w)]


def build_family_data():
    """Orbit data for the three message-equality families.

    same: all three messages equal  -> cyclic vertex orbits (109)
    two : exactly two equal         -> ordered vertex orbits, singleton in slot 3 (325)
    dist: all three distinct        -> cyclic vertex orbits (109)
    """
    data = {}
    # same / dist: cyclic orbits; reversal = reverse vertex triple
    rev_same = np.zeros(len(CYC_REPS), dtype=np.int32)
    zero_dist = np.zeros(len(CYC_REPS), dtype=bool)
    for o, rep in enumerate(CYC_REPS):
        u, v, w = rep
        rev_same[o] = cyc_orbit_index(w, v, u)
        ui, vi, wi = VIDX[u], VIDX[v], VIDX[w]
        zero_dist[o] = bool(CLOSED[ui, vi] or CLOSED[vi, wi] or CLOSED[wi, ui])
    zero_same = np.zeros(len(CYC_REPS), dtype=bool)
    data["same"] = {
        "norb": len(CYC_REPS),
        "rev": rev_same.copy(),
        "zero": zero_same,
        "reps": CYC_REPS,
        "all_zero": False,
    }
    data["dist"] = {
        "norb": len(CYC_REPS),
        "rev": rev_same.copy(),
        "zero": zero_dist,
        "reps": CYC_REPS,
        "all_zero": False,
    }
    # two: ordered orbits; reversal = swap first two vertices
    rev_two = np.zeros(len(ORD_REPS), dtype=np.int32)
    zero_two = np.zeros(len(ORD_REPS), dtype=bool)
    for o, rep in enumerate(ORD_REPS):
        u, v, w = rep
        rev_two[o] = ord_orbit_index(v, u, w)
        # messages (0,0,1) with vertices (u,v,w): cross pairs (u,w),(v,w)
        ui, vi, wi = VIDX[u], VIDX[v], VIDX[w]
        zero_two[o] = bool(CLOSED[ui, wi] or CLOSED[vi, wi])
    data["two"] = {
        "norb": len(ORD_REPS),
        "rev": rev_two,
        "zero": zero_two,
        "reps": ORD_REPS,
        "all_zero": False,
    }
    return data


FAMILY = build_family_data()


def family_active(fam: str, m: int) -> bool:
    if fam == "same":
        return True
    if fam == "two":
        return m >= 2
    return m >= 3


# ---------------------------------------------------------------------------
# Parameterization of moments (392 slots at m=10,11)
# ---------------------------------------------------------------------------
def build_parameterization(m: int):
    names = []

    def new(name):
        names.append(name)
        return len(names) - 1

    idx_p = new("p")
    idx_a = [new(f"a_{i}") for i in range(N_ORBITS)]
    idx_b = [new(f"b_{i}") for i in range(N_ORBITS)]
    info = {}
    codes = {}
    for fam in ("same", "two", "dist"):
        fd = FAMILY[fam]
        if not family_active(fam, m):
            info[fam] = {"active": False, "norb": 0, "zero": np.zeros(0, bool)}
            codes[fam] = []
            continue
        norb = fd["norb"]
        rev = fd["rev"]
        zero = fd["zero"]
        cds = [None] * norb
        for o in range(norb):
            if zero[o]:
                cds[o] = []
                continue
            ro = int(rev[o])
            if ro == o:
                ir = new(f"T_{fam}_{o}_re")
                cds[o] = [(ir, 1.0 + 0.0j)]
            elif o < ro:
                ir = new(f"T_{fam}_{o}_{ro}_re")
                ii = new(f"T_{fam}_{o}_{ro}_im")
                cds[o] = [(ir, 1.0 + 0.0j), (ii, 1.0j)]
                cds[ro] = [(ir, 1.0 + 0.0j), (ii, -1.0j)]
            else:
                assert cds[o] is not None
        info[fam] = {"active": True, "norb": norb, "zero": zero}
        codes[fam] = cds
    npar = len(names)
    tmat = {}
    tpars = {}
    for fam in ("same", "two", "dist"):
        if not info[fam]["active"]:
            tmat[fam] = np.zeros((0, npar), dtype=complex)
            tpars[fam] = []
            continue
        norb = info[fam]["norb"]
        arr = np.zeros((norb, npar), dtype=complex)
        pars = []
        for o in range(norb):
            row = codes[fam][o]
            pars.append(tuple(row))
            for idx, val in row:
                arr[o, idx] += val
        tmat[fam] = arr
        tpars[fam] = pars
    return {
        "m": m,
        "npar": npar,
        "names": names,
        "idx_p": idx_p,
        "idx_a": idx_a,
        "idx_b": idx_b,
        "tmat": tmat,
        "tpars": tpars,
        "info": info,
    }


def orbit_of_sites(messages, verts):
    """Canonical (family, orbit index) for tau(A_a A_b A_c)."""
    msgs = tuple(int(x) for x in messages)
    if msgs[0] == msgs[1] == msgs[2]:
        return "same", cyc_orbit_index(*verts)
    if len(set(msgs)) == 3:
        return "dist", cyc_orbit_index(*verts)
    # exactly two equal: rotate so that the singleton is in slot 3
    s = None
    for t in range(3):
        if sum(1 for x in msgs if x == msgs[t]) == 1:
            s = t
            break
    r = (s - 2) % 3
    vs = (verts[r], verts[(r + 1) % 3], verts[(r + 2) % 3])
    return "two", ord_orbit_index(*vs)


def tvec(messages, verts, par):
    fam, o = orbit_of_sites(messages, verts)
    return par["tmat"][fam][o]


# ---------------------------------------------------------------------------
# Block construction (own implementation)
# ---------------------------------------------------------------------------
def _hermitize(C):
    asym = float(np.max(np.abs(C - np.conjugate(np.transpose(C, (1, 0, 2)))))) if C.size else 0.0
    Ch = 0.5 * (C + np.conjugate(np.transpose(C, (1, 0, 2))))
    return Ch, asym


def _kernel_grid_terms(messages, m, par):
    """Return (family, orbit_grid[49,49]) for middle site (message 0, vertex 0)."""
    fam0, _ = orbit_of_sites(messages, ((0, 0), (0, 0), (0, 0)))
    grid = np.full((N, N), -1, dtype=np.int32)
    if not par["info"][fam0]["active"]:
        return fam0, grid
    for u in range(N):
        for v in range(N):
            fam, o = orbit_of_sites(messages, (VERTICES[u], (0, 0), VERTICES[v]))
            assert fam == fam0
            grid[u, v] = o
    return fam0, grid


def build_kernels(Vmat, m, par):
    c = Vmat.shape[1]
    npar = par["npar"]
    specs = [("same", (0, 0, 0)), ("two01", (0, 0, 1)), ("twodiag", (1, 0, 1))]
    if m >= 3:
        specs.append(("dist", (1, 0, 2)))
    out = {}
    for kind, msgs in specs:
        fam, grid = _kernel_grid_terms(msgs, m, par)
        if not par["info"][fam]["active"]:
            out[kind] = np.zeros((c, c, npar), dtype=complex)
            continue
        norb = par["info"][fam]["norb"]
        S = np.zeros((norb, c, c), dtype=float)
        for u in range(N):
            vu = Vmat[u, :]
            for v in range(N):
                o = int(grid[u, v])
                if o >= 0:
                    S[o] += np.outer(vu, Vmat[v, :])
        out[kind] = np.tensordot(S, par["tmat"][fam], axes=([0], [0]))
    return out


def build_localizing_blocks(m, par):
    K = m - 1
    npar = par["npar"]
    blocks = []
    ep = np.zeros(npar, dtype=complex)
    ep[par["idx_p"]] = 1.0
    sqK = math.sqrt(K)
    for name in ("A1", "A2", "B1", "B2", "E"):
        bd = D4_BASES[name]
        c = bd["c"]
        V0 = bd["V"][0]
        ker = build_kernels(V0, m, par)
        Csame = ker["same"]
        C01 = ker["two01"]
        Cdiag = ker["twodiag"]
        Coff = ker.get("dist", np.zeros_like(Cdiag))
        Acoef = np.zeros((c, npar), dtype=complex)
        Bcoef = np.zeros((c, npar), dtype=complex)
        for j in range(c):
            for u in range(N):
                d = int(PAIR_ORB[0, u])
                Acoef[j, par["idx_a"][d]] += V0[u, j]
                if d not in CLOSED_ORBITS:
                    Bcoef[j, par["idx_b"][d]] += V0[u, j]
        # --- S_m-trivial block (size delta_{rho,A1}+2c) ---
        bs = (1 if name == "A1" else 0) + 2 * c
        C = np.zeros((bs, bs, npar), dtype=complex)
        if name == "A1":
            C[0, 0] = ep
            for j in range(c):
                C[0, 1 + j] = Acoef[j]
                C[0, 1 + c + j] = sqK * Bcoef[j]
            o1 = 1
        else:
            o1 = 0
        for i in range(c):
            for j in range(c):
                C[o1 + i, o1 + j] = Csame[i, j]
                C[o1 + i, o1 + c + j] = sqK * C01[i, j]
                C[o1 + c + i, o1 + c + j] = Cdiag[i, j] + (K - 1) * Coff[i, j]
        for j in range(bs):
            for i in range(j + 1, bs):
                C[i, j] = np.conjugate(C[j, i])
        Ch, asym = _hermitize(C)
        blocks.append(
            {
                "name": f"{name}_triv",
                "rho": name,
                "sector": "triv",
                "size": int(bs),
                "coef": Ch,
                "const": np.zeros((bs, bs), dtype=complex),
                "hermitize_asymmetry": asym,
            }
        )
        if K >= 2:
            Cstd = Cdiag - Coff
            Cstd, asym2 = _hermitize(Cstd)
            blocks.append(
                {
                    "name": f"{name}_std",
                    "rho": name,
                    "sector": "std",
                    "size": int(c),
                    "coef": Cstd,
                    "const": np.zeros((c, c), dtype=complex),
                    "hermitize_asymmetry": asym2,
                }
            )
    return blocks


def build_m2_blocks(m, par):
    npar = par["npar"]
    TM = np.zeros((N + 1, N + 1, npar), dtype=float)
    const = np.zeros((N + 1, N + 1), dtype=complex)
    const[0, 0] = 1.0
    for u in range(N):
        TM[0, 1 + u, par["idx_p"]] += math.sqrt(m)
        TM[1 + u, 0, par["idx_p"]] += math.sqrt(m)
    for u in range(N):
        for v in range(N):
            d = int(PAIR_ORB[u, v])
            TM[1 + u, 1 + v, par["idx_a"][d]] += 1.0
            if d not in CLOSED_ORBITS:
                TM[1 + u, 1 + v, par["idx_b"][d]] += (m - 1.0)
    blocks = [
        {
            "name": "M2_triv",
            "sector": "M2",
            "size": N + 1,
            "coef": TM.astype(complex),
            "const": const,
        }
    ]
    if m >= 2:
        TS = np.zeros((N, N, npar), dtype=float)
        for u in range(N):
            for v in range(N):
                d = int(PAIR_ORB[u, v])
                TS[u, v, par["idx_a"][d]] += 1.0
                if d not in CLOSED_ORBITS:
                    TS[u, v, par["idx_b"][d]] -= 1.0
        blocks.append(
            {
                "name": "M2_std",
                "sector": "M2",
                "size": N,
                "coef": TS.astype(complex),
                "const": np.zeros((N, N), dtype=complex),
            }
        )
    return blocks


# ---------------------------------------------------------------------------
# Exact equality constraints (integer/Fraction arithmetic)
# ---------------------------------------------------------------------------
def _add_into(d, key, val):
    d[key] = d.get(key, 0) + val
    if d[key] == 0:
        del d[key]


def sum_third_row(i_msg, a_msg, a_v, b_msg, b_v, par):
    """Exact complex Gaussian-integer row for sum_w tau(A_(i,w) A_a A_b)."""
    m = par["m"]
    row = {}
    for w in range(N):
        fam, o = orbit_of_sites((i_msg, a_msg, b_msg), (VERTICES[w], VERTICES[a_v], VERTICES[b_v]))
        if not par["info"][fam]["active"]:
            continue
        for idx, coeff in par["tpars"][fam][o]:
            val = (int(round(coeff.real)), int(round(coeff.imag)))
            cr, ci = row.get(idx, (0, 0))
            row[idx] = (cr + val[0], ci + val[1])
            if row[idx] == (0, 0):
                del row[idx]
    return row


def build_exact_equalities(m, par):
    """Return (complex_rows, real_rows, stats). Real rows are dict {col: int}."""
    npar = par["npar"]
    complex_rows = []
    complex_names = []
    # level-2: S_a - S_b = 0
    lvl2 = {}
    for d in range(N_ORBITS):
        _add_into(lvl2, par["idx_a"][d], float(ORBIT_COUNTS[d]))
        _add_into(lvl2, par["idx_b"][d], -float(ORBIT_COUNTS[d]))
    lvl2_int = {}
    for d in range(N_ORBITS):
        n_d = int(round(ORBIT_COUNTS[d]))
        _add_into(lvl2_int, par["idx_a"][d], n_d)
        _add_into(lvl2_int, par["idx_b"][d], -n_d)
    complex_rows.append({k: (v, 0) for k, v in lvl2_int.items()})
    complex_names.append("level2_Sa=Sb")
    # pair orbit representatives (differences)
    pair_reps = []
    for o in range(N_ORBITS):
        target = ORBITS[o]
        found = None
        for dx in range(7):
            for dy in range(7):
                if orbit_key_from_delta(dx, dy) == target:
                    found = (dx, dy)
                    break
            if found:
                break
        pair_reps.append(found)
    # same-message pairs: compare i=0 vs i=1
    if m >= 2:
        for d, (dx, dy) in enumerate(pair_reps):
            u = VIDX[(0, 0)]
            v = VIDX[(dx % 7, dy % 7)]
            S0 = sum_third_row(0, 0, u, 0, v, par)
            S1 = sum_third_row(1, 0, u, 0, v, par)
            row = dict(S0)
            for k, val in S1.items():
                r, i = row.get(k, (0, 0))
                row[k] = (r - val[0], i - val[1])
                if row[k] == (0, 0):
                    del row[k]
            if row:
                complex_rows.append(row)
                complex_names.append(f"sum3_same_d{d}")
    # distinct-message pairs: compare i=0 vs i=1,2
    if m >= 2:
        for d, (dx, dy) in enumerate(pair_reps):
            u = VIDX[(0, 0)]
            v = VIDX[(dx % 7, dy % 7)]
            S0 = sum_third_row(0, 0, u, 1, v, par)
            for i_msg in range(1, min(3, m)):
                Si = sum_third_row(i_msg, 0, u, 1, v, par)
                row = dict(S0)
                for k, val in Si.items():
                    r, i = row.get(k, (0, 0))
                    row[k] = (r - val[0], i - val[1])
                    if row[k] == (0, 0):
                        del row[k]
                if row:
                    complex_rows.append(row)
                    complex_names.append(f"sum3_dist_d{d}_i{i_msg}")
    # real rows from real and imaginary parts (keep all, including zero parts)
    real_rows = []
    real_names = []
    for name, row in zip(complex_names, complex_rows):
        rr = {k: v[0] for k, v in row.items() if v[0] != 0}
        ri = {k: v[1] for k, v in row.items() if v[1] != 0}
        real_rows.append(rr)
        real_names.append(name + "_re")
        real_rows.append(ri)
        real_names.append(name + "_im")
    return complex_rows, real_rows, real_names, complex_names, lvl2_int


def rank_fraction_rows(rows, ncols):
    """Exact rank of a list of dict rows with Fraction arithmetic."""
    basis = {}
    for r in rows:
        v = {c: Fraction(a) for c, a in r.items() if a != 0}
        while v:
            p = min(v)
            f = v[p]
            if p not in basis:
                basis[p] = {c: Fraction(val) / f for c, val in v.items()}
                break
            b = basis[p]
            for c, val in b.items():
                nv = v.get(c, Fraction(0)) - f * val
                if nv == 0:
                    v.pop(c, None)
                else:
                    v[c] = nv
    return len(basis)


def matrix_from_rows(rows, ncols, names=None):
    A = np.zeros((len(rows), ncols), dtype=float)
    for j, r in enumerate(rows):
        for c, a in r.items():
            A[j, int(c)] = float(a)
    return A


# ---------------------------------------------------------------------------
# Full moment matrices and basis validation
# ---------------------------------------------------------------------------
def std_message_basis(K):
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


def build_full_M(m, par, x):
    dim = 1 + m * N
    M = np.zeros((dim, dim), dtype=complex)
    M[0, 0] = 1.0
    p = complex(x[par["idx_p"]])
    for j in range(m):
        for v in range(N):
            M[0, 1 + j * N + v] = p
            M[1 + j * N + v, 0] = p
    for i in range(m):
        for u in range(N):
            for j in range(m):
                for v in range(N):
                    d = int(PAIR_ORB[u, v])
                    if i == j:
                        val = x[par["idx_a"][d]]
                    else:
                        val = 0.0 if CLOSED[u, v] else x[par["idx_b"][d]]
                    M[1 + i * N + u, 1 + j * N + v] = val
    return M


def _tval_arrays(par, x):
    return {fam: par["tmat"][fam].dot(x) for fam in ("same", "two", "dist")}


def build_full_L(m, par, x):
    dim = 1 + m * N
    L = np.zeros((dim, dim), dtype=complex)
    Tv = _tval_arrays(par, x)
    # L[0,0] = tau(A_{a0}) = p
    L[0, 0] = x[par["idx_p"]]
    # first row/col: tau(A_{a0} A_{j,v}) = M2(a0,(j,v))
    for j in range(m):
        for v in range(N):
            d = int(PAIR_ORB[0, v])
            if j == 0:
                val = x[par["idx_a"][d]]
            else:
                val = 0.0 if CLOSED[0, v] else x[par["idx_b"][d]]
            L[0, 1 + j * N + v] = val
            L[1 + j * N + v, 0] = val
    # precompute vertex pair tables
    cyc_mid = np.zeros((N, N), dtype=complex)  # Tval of cyclic orbit (u,0,v)
    ord_u0v = np.zeros((N, N), dtype=complex)
    ord_0vu = np.zeros((N, N), dtype=complex)
    ord_vu0 = np.zeros((N, N), dtype=complex)
    for u in range(N):
        for v in range(N):
            cyc_mid[u, v] = Tv["same"][cyc_orbit_index(VERTICES[u], (0, 0), VERTICES[v])]
            ord_u0v[u, v] = Tv["two"][ord_orbit_index(VERTICES[u], (0, 0), VERTICES[v])]
            ord_0vu[u, v] = Tv["two"][ord_orbit_index((0, 0), VERTICES[v], VERTICES[u])]
            ord_vu0[u, v] = Tv["two"][ord_orbit_index(VERTICES[v], VERTICES[u], (0, 0))]
    if m >= 3:
        dist_mid = np.zeros((N, N), dtype=complex)
        for u in range(N):
            for v in range(N):
                dist_mid[u, v] = Tv["dist"][cyc_orbit_index(VERTICES[u], (0, 0), VERTICES[v])]
    else:
        dist_mid = np.zeros((N, N), dtype=complex)
    L[1:1 + N, 1:1 + N] = cyc_mid
    for j in range(1, m):
        L[1:1 + N, 1 + j * N:1 + (j + 1) * N] = ord_u0v
        L[1 + j * N:1 + (j + 1) * N, 1:1 + N] = ord_0vu
        L[1 + j * N:1 + (j + 1) * N, 1 + j * N:1 + (j + 1) * N] = ord_vu0
    for i in range(1, m):
        for j in range(1, m):
            if i != j:
                L[1 + i * N:1 + (i + 1) * N, 1 + j * N:1 + (j + 1) * N] = dist_mid
    return L


def build_Q_localizing(m, par):
    dim = 1 + m * N
    K = m - 1
    cols = []
    meta = []
    for name in ("A1", "A2", "B1", "B2", "E"):
        bd = D4_BASES[name]
        d = bd["dim"]
        c = bd["c"]
        Vs = bd["V"]
        for a in range(d):
            Va = Vs[a]
            if name == "A1" and a == 0:
                q = np.zeros(dim)
                q[0] = 1.0
                cols.append(q)
                meta.append((name, "triv", a, -1, -1, 1))
            for mm in range(c):
                q = np.zeros(dim)
                q[1:1 + N] = Va[:, mm]
                cols.append(q)
                meta.append((name, "triv", a, -1, mm, 1))
            for mm in range(c):
                q = np.zeros(dim)
                for j in range(1, m):
                    q[1 + j * N:1 + (j + 1) * N] = Va[:, mm] / math.sqrt(K)
                cols.append(q)
                meta.append((name, "triv", a, -1, mm, 1))
            if K >= 2:
                Bstd = std_message_basis(K)
                for fj in range(K - 1):
                    for mm in range(c):
                        q = np.zeros(dim)
                        for j in range(1, m):
                            coef = Bstd[j - 1, fj]
                            if coef != 0.0:
                                q[1 + j * N:1 + (j + 1) * N] = coef * Va[:, mm]
                        cols.append(q)
                        meta.append((name, "std", a, fj, mm, 1))
    Q = np.column_stack(cols)
    return Q, meta


def build_Q_m2(m):
    dim = 1 + m * N
    cols = [np.eye(dim)[0]]
    for u in range(N):
        q = np.zeros(dim)
        for i in range(m):
            q[1 + i * N + u] = 1.0 / math.sqrt(m)
        cols.append(q)
    if m >= 2:
        # full standard subspace of S_m: vectors over all m messages with sum zero
        Bfull = std_message_basis(m)  # m x (m-1)
        for fj in range(m - 1):
            for u in range(N):
                q = np.zeros(dim)
                for i in range(m):
                    q[1 + i * N + u] = Bfull[i, fj]
                cols.append(q)
    Q = np.column_stack(cols)
    return Q


def _block_value(blk, x):
    B = blk["const"] + np.tensordot(blk["coef"], x, axes=([2], [0]))
    return B


def validate_against_full(m, par, blocks, mblocks, rng, n_trials=2):
    out = {"m": m, "trials": []}
    Q, meta = build_Q_localizing(m, par)
    dim = 1 + m * N
    orth_err = float(np.max(np.abs(Q.conj().T @ Q - np.eye(Q.shape[1]))))
    QM = build_Q_m2(m)
    orth_err_M = float(np.max(np.abs(QM.conj().T @ QM - np.eye(QM.shape[1]))))
    K = m - 1
    # coefficient rows for projection onto equality nullspace
    _, real_rows, _, _, _ = build_exact_equalities(m, par)
    E_real = matrix_from_rows(real_rows, par["npar"])
    eq_rows = []
    for d in CLOSED_ORBITS:
        r = {par["idx_b"][d]: 1.0}
        eq_rows.append(r)
    E_closed = matrix_from_rows(eq_rows, par["npar"])
    E_all = np.vstack([E_real, E_closed])
    out.update(
        {
            "full_dim": dim,
            "Q_dim": Q.shape[1],
            "Q_orth_err": orth_err,
            "QM_dim": QM.shape[1],
            "QM_orth_err": orth_err_M,
            "equality_rows_total": int(E_all.shape[0]),
            "equality_rank_float": int(np.linalg.matrix_rank(E_all)),
        }
    )
    # block placement in Q order
    for trial in range(n_trials):
        x = rng.normal(size=par["npar"])
        # project onto nullspace of E_all (least squares)
        coef = np.linalg.lstsq(E_all, E_all @ x, rcond=None)[0]
        x = x - coef
        L = build_full_L(m, par, x)
        M = build_full_M(m, par, x)
        # target block diagonal for L
        D = np.zeros((dim, dim), dtype=complex)
        pos = 0
        # group blocks by rho
        for name in ("A1", "A2", "B1", "B2", "E"):
            rho_blocks = [b for b in blocks if b["rho"] == name]
            b_triv = [b for b in rho_blocks if b["sector"] == "triv"][0]
            b_std = [b for b in rho_blocks if b["sector"] == "std"]
            d = D4_DIM[name]
            c = D4_BASES[name]["c"]
            for a in range(d):
                if name == "A1" and a == 0:
                    bs = b_triv["size"]
                    D[pos:pos + bs, pos:pos + bs] = _block_value(b_triv, x)
                    pos += bs
                else:
                    bs = b_triv["size"]
                    assert bs == 2 * c
                    D[pos:pos + bs, pos:pos + bs] = _block_value(b_triv, x)
                    pos += bs
                if K >= 2:
                    Bstd = _block_value(b_std[0], x)
                    for fj in range(K - 1):
                        D[pos:pos + c, pos:pos + c] = Bstd
                        pos += c
        assert pos == dim
        QHLQ = Q.conj().T @ L @ Q
        resid = float(np.max(np.abs(QHLQ - D)))
        herm_err = float(np.max(np.abs(L - L.conj().T)))
        imag_max = float(np.max(np.abs(L.imag))) if L.size else 0.0
        # M2 target
        Dm = np.zeros((dim, dim), dtype=complex)
        mtriv = [b for b in mblocks if b["name"] == "M2_triv"][0]
        pos = 0
        bs = mtriv["size"]
        Dm[pos:pos + bs, pos:pos + bs] = _block_value(mtriv, x)
        pos += bs
        if m >= 2:
            mstd = [b for b in mblocks if b["name"] == "M2_std"][0]
            Bm = _block_value(mstd, x)
            for rep in range(m - 1):
                Dm[pos:pos + N, pos:pos + N] = Bm
                pos += N
        assert pos == dim
        QHQ = QM.conj().T @ M @ QM
        resid_M = float(np.max(np.abs(QHQ - Dm)))
        out["trials"].append(
            {
                "trial": trial,
                "L_hermiticity_err": herm_err,
                "L_max_abs_imag": imag_max,
                "L_blockdiag_residual": resid,
                "M_blockdiag_residual": resid_M,
                "Q_dim": int(Q.shape[1]),
                "pos_check": int(pos),
            }
        )
    return out


# ---------------------------------------------------------------------------
# SDP solve and residual evaluation
# ---------------------------------------------------------------------------
def build_constraints_matrix(m, par, real_rows):
    rows = []
    # b_closed = 0
    for d in CLOSED_ORBITS:
        rows.append({par["idx_b"][d]: 1.0})
    rows.extend(real_rows)
    A = matrix_from_rows(rows, par["npar"])
    return A, len(rows)


def residual_summary(x, par, blocks, mblocks, E_comb, tol=1e-8):
    min_eigs = {}
    for blk in list(blocks) + list(mblocks):
        B = _block_value(blk, x)
        ev = np.linalg.eigvalsh(B)
        min_eigs[blk["name"]] = {
            "size": int(blk["size"]),
            "min_eig": float(ev[0]),
            "max_eig": float(ev[-1]),
            "min_eig_ge_-tol": bool(ev[0] >= -tol),
        }
    eq_res = float(np.max(np.abs(E_comb @ x))) if E_comb.shape[0] else 0.0
    p = float(x[par["idx_p"]])
    a = np.array([x[par["idx_a"][d]] for d in range(N_ORBITS)], dtype=float)
    b = np.array([x[par["idx_b"][d]] for d in range(N_ORBITS)], dtype=float)
    Sa = float(np.sum(ORBIT_COUNTS * a))
    Sb = float(np.sum(ORBIT_COUNTS * b))
    return {
        "p": p,
        "S": Sa,
        "S_b": Sb,
        "Np": N * p,
        "S_minus_p": Sa - p,
        "S_minus_Np": Sa - N * p,
        "S_a_minus_S_b": Sa - Sb,
        "max_abs_equality_residual": eq_res,
        "max_abs_b_closed": float(max(abs(x[par["idx_b"][d]]) for d in CLOSED_ORBITS)),
        "min_a": float(np.min(a)),
        "min_b": float(np.min(b)),
        "max_violation_a_minus_S": float(np.max(a - Sa)),
        "max_violation_b_minus_S": float(np.max(b - Sb)),
        "max_violation_Sa_minus_p": float(Sa - p),
        "violation_p_negative": float(-p),
        "violation_Np_gt_1": float(N * p - 1.0),
        "block_min_eigs": min_eigs,
        "global_min_block_eig": float(min(v["min_eig"] for v in min_eigs.values())),
        "all_blocks_psd_within_1e-8": bool(all(v["min_eig"] >= -1e-8 for v in min_eigs.values())),
    }


def solve_sdp(m, par, blocks, mblocks, E_comb, solver, p_fixed=None, maximize_p=True,
              solver_kwargs=None, timeout_note=""):
    import cvxpy as cp
    import warnings

    npar = par["npar"]
    x = cp.Variable(npar)
    cons = []
    for blk in list(blocks) + list(mblocks):
        b = blk["size"]
        A = blk["coef"].reshape((b * b, npar), order="F")
        vec = A @ x
        expr = cp.reshape(vec, (b, b), order="F")
        if np.max(np.abs(blk["const"])) > 0:
            expr = expr + cp.Constant(blk["const"])
        expr = 0.5 * (expr + expr.H)
        cons.append(expr >> 0)
    if E_comb.shape[0] > 0:
        cons.append(E_comb @ x == 0.0)
    # scalar inequalities
    cons.append(x[par["idx_p"]] >= 0.0)
    cons.append(N * x[par["idx_p"]] <= 1.0)
    Sa = 0.0
    Sb = 0.0
    for d in range(N_ORBITS):
        Sa = Sa + ORBIT_COUNTS[d] * x[par["idx_a"][d]]
        Sb = Sb + ORBIT_COUNTS[d] * x[par["idx_b"][d]]
    cons.append(Sa == Sb)
    cons.append(Sa <= x[par["idx_p"]])
    cons.append(x[par["idx_a"][0]] <= Sa)
    for d in range(N_ORBITS):
        cons.append(x[par["idx_a"][d]] <= Sa)
        cons.append(x[par["idx_b"][d]] <= Sa)
        cons.append(x[par["idx_a"][d]] >= 0.0)
        cons.append(x[par["idx_b"][d]] >= 0.0)
    if p_fixed is not None:
        cons.append(x[par["idx_p"]] == float(p_fixed))
    objective = cp.Maximize(x[par["idx_p"]]) if maximize_p else cp.Minimize(0.0)
    prob = cp.Problem(objective, cons)
    t0 = time.perf_counter()
    warnings_list = []
    status = None
    try:
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            if solver == "CLARABEL":
                kw = dict(tol_gap_abs=1e-9, tol_gap_rel=1e-9, tol_feas=1e-9)
                if solver_kwargs:
                    kw.update(solver_kwargs)
                prob.solve(solver=cp.CLARABEL, **kw)
            elif solver == "SCS":
                kw = dict(eps_abs=1e-8, eps_rel=1e-8, max_iters=100000)
                if solver_kwargs:
                    kw.update(solver_kwargs)
                prob.solve(solver=cp.SCS, **kw)
            else:
                raise ValueError(solver)
            status = prob.status
            for w in caught:
                warnings_list.append(str(w.message))
    except Exception as exc:  # solver failure is data, not a crash
        warnings_list.append(f"exception {type(exc).__name__}: {exc}")
        status = None
    elapsed = time.perf_counter() - t0
    xval = None
    if getattr(prob, "variables", None) and x.value is not None:
        xval = np.asarray(x.value, dtype=float)
    out = {
        "solver": solver,
        "status": status,
        "solve_time_s": elapsed,
        "warnings": warnings_list,
        "objective_value": None if getattr(prob, "value", None) is None else float(prob.value),
        "num_iters": None,
        "x_value_available": xval is not None,
    }
    try:
        if prob.solver_stats is not None:
            out["num_iters"] = prob.solver_stats.num_iters
            out["solver_stats_status"] = prob.solver_stats.status
    except Exception:
        pass
    if xval is not None:
        out["residuals"] = residual_summary(xval, par, blocks, mblocks, E_comb)
    return out, xval


def full_matrix_checks(m, par, x):
    L = build_full_L(m, par, x)
    M = build_full_M(m, par, x)
    return {
        "full_M_dim": int(M.shape[0]),
        "full_M_min_eig": float(np.min(np.linalg.eigvalsh(M))),
        "full_M_max_eig": float(np.max(np.linalg.eigvalsh(M))),
        "full_M_hermiticity_err": float(np.max(np.abs(M - M.conj().T))),
        "full_L_dim": int(L.shape[0]),
        "full_L_min_eig": float(np.min(np.linalg.eigvalsh(L))),
        "full_L_max_eig": float(np.max(np.linalg.eigvalsh(L))),
        "full_L_hermiticity_err": float(np.max(np.abs(L - L.conj().T))),
        "full_L_max_abs_imag": float(np.max(np.abs(L.imag))) if L.size else 0.0,
    }


# ---------------------------------------------------------------------------
# Old campaign consistency audit (read-only)
# ---------------------------------------------------------------------------
def _load_json(p):
    with open(p, "r", encoding="utf-8") as fh:
        return json.load(fh)


def audit_old_campaign():
    out = {"old_campaign": str(OLD_CAMPAIGN), "present": bool(OLD_CAMPAIGN.exists())}
    if not out["present"]:
        return out
    try:
        old_sdp = _load_json(OLD_CAMPAIGN / "results" / "npa2_sdp.json")
        old_verify = _load_json(OLD_CAMPAIGN / "results" / "npa2_verify.json")
        old_gap = _load_json(OLD_CAMPAIGN / "results" / "gap_probe.json")
    except Exception as exc:
        out["error"] = f"could not load old results: {exc}"
        return out
    checks = []

    def chk(name, actual, expected, cond=None, note=""):
        ok = bool(cond(actual, expected)) if cond is not None else (actual == expected)
        checks.append({"name": name, "actual": actual, "expected": expected, "pass": ok, "note": note})

    c = old_sdp.get("counts", {})
    chk("old_json_npar_m11", c.get("counts", {}).get("11", {}).get("npar"), 392)
    chk("old_json_npar_m10", c.get("counts", {}).get("10", {}).get("npar"), 392)
    chk("old_json_level1_slots", c.get("counts", {}).get("11", {}).get("n_level1"), 21)
    chk("old_json_third_real", c.get("counts", {}).get("11", {}).get("n_third_real"), 371)
    chk(
        "old_json_family_nonzero",
        c.get("counts", {}).get("11", {}).get("family_nonzero_orbit_count"),
        {"same": 109, "two": 208, "dist": 54},
    )
    chk("old_json_VO", c.get("vertex_triple_orbits_Aut"), 325)
    chk("old_json_CY", c.get("cyclic_orbits_Aut_x_C3"), 109)
    chk("old_json_zero_two", c.get("zero_two"), 117)
    chk("old_json_zero_dist", c.get("zero_dist"), 55)
    chk("old_json_D4_mult", c.get("D4_multiplicities"), {"A1": 10, "A2": 3, "B1": 6, "B2": 6, "E": 12})
    ebs = old_sdp.get("expected_block_sizes", {})
    chk("old_json_block_sizes", ebs.get("sizes"), [21, 10, 6, 3, 12, 6, 12, 6, 24, 12])
    chk("old_json_block_sum", ebs.get("sum"), 112)
    sv = old_sdp.get("symmetry_validation", {})
    for mm in ("3", "11"):
        if mm in sv:
            chk(f"old_json_sum_rows_m{mm}", sv[mm].get("sum_identity_rows"), 50)
            chk(f"old_json_sum_rank_m{mm}", sv[mm].get("sum_identity_rank"), 24)
    m10 = old_sdp.get("m10_sanity", {})
    r10 = m10.get("residuals", {})
    p10 = r10.get("p")
    chk("old_json_m10_p_vs_1/49_abs", abs((p10 or 0) - 1.0 / 49.0), 0.0,
        cond=lambda a, e: a < 1e-8, note=f"actual p={p10}")
    chk("old_json_m10_all_blocks_psd", r10.get("all_blocks_psd_within_1e-8"), True)
    fm10 = m10.get("full_matrix_checks", {})
    chk("old_json_m10_fullM_min_eig", fm10.get("full_M_min_eig"), 7.146952552116127e-14,
        cond=lambda a, e: abs(a - e) < 1e-17)
    chk("old_json_m10_fullL_min_eig", fm10.get("full_L_min_eig"), -4.295661772115224e-13,
        cond=lambda a, e: abs(a - e) < 1e-17)
    chk("old_json_m10_CLARABEL_status", m10.get("CLARABEL_max_p", {}).get("status"), "optimal_inaccurate")
    m11 = old_sdp.get("m11", {})
    f5 = m11.get("fixed_p_SCS", {}).get("0.0005", {})
    r5 = f5.get("residuals", {})
    chk("old_json_m11_p0005_min_block_eig", r5.get("block_min_eigs") and min(v["min_eig"] for v in r5["block_min_eigs"].values()),
        -1.9203529896092504e-09, cond=lambda a, e: a is not None and abs(a - e) < 1e-18)
    chk("old_json_m11_p0005_all_psd", r5.get("all_blocks_psd_within_1e-8"), True)
    chk("old_json_m11_p0005_eq_res", r5.get("sum_constraint_max_abs_residual"), 3.823800034474887e-13,
        cond=lambda a, e: abs(a - e) < 1e-18)
    wf = m11.get("witness_full_matrix_checks", {})
    chk("old_json_m11_fullL_min_eig", wf.get("full_L_min_eig"), -1.920352989609279e-09,
        cond=lambda a, e: abs(a - e) < 1e-18)
    chk("old_json_m11_fullM_min_eig", wf.get("full_M_min_eig"), -1.6619323781374184e-12,
        cond=lambda a, e: abs(a - e) < 1e-17)
    chk("old_json_m11_CLARABEL_unscaled_status_is_null", m11.get("CLARABEL_unscaled_max_p", {}).get("status"), None)
    clar_scaled = m11.get("CLARABEL_scaled_fixed_p_0.001", {})
    if clar_scaled.get("residuals"):
        chk("old_json_m11_CLARABEL_scaled_min_eig",
            min(v["min_eig"] for v in clar_scaled["residuals"]["block_min_eigs"].values()),
            -1.0895516223624263e-06, cond=lambda a, e: abs(a - e) < 1e-16)
    # verifier JSON
    vs = old_verify.get("summary", {})
    chk("old_verify_n_checks", vs.get("n_checks"), 38)
    chk("old_verify_n_pass", vs.get("n_pass"), 38)
    chk("old_verify_n_fail", vs.get("n_fail"), 0)
    kc = old_verify.get("key_counts", {})
    for key, exp in [
        ("pair_orbits", 10),
        ("vertex_triple_orbits_Aut", 325),
        ("cyclic_orbits_Aut_x_C3", 109),
        ("third_real_params_m11", 371),
        ("level1_slots", 21),
        ("npar_m11", 392),
        ("npar_m3", 392),
        ("npar_m2", 338),
        ("npar_free_after_b_closed_zero", 389),
        ("equality_real_rows", 35),
        ("equality_rank", 27),
    ]:
        chk(f"old_verify_key_count_{key}", kc.get(key), exp)
    chk("old_verify_rank_breakdown", kc.get("rank_breakdown"),
        {"b_closed": 3, "Sa_eq_Sb": 1, "third_sum_consistency": 23})
    chk("old_verify_reversal_fixed", kc.get("reversal_fixed"), {"same": 37, "two": 37, "dist": 37})
    chk("old_verify_zero_orbits", kc.get("zero_orbits"), {"two": 117, "dist": 55})
    # gap probe: recompute stored worst counterexample from stored matrices
    gap_sum = old_gap.get("summary", {})
    chk("old_gap_total_samples", gap_sum.get("nonuniform_total_samples"), 15000)
    chk("old_gap_trace_norm_violations", gap_sum.get("nonuniform_trace_norm_gt_2d_total"), 174)
    chk("old_gap_psi_violations", gap_sum.get("nonuniform_psi_gt_d_total"), 0)
    worst = None
    try:
        worst = old_gap["nonuniform_probe"]["rows"]["rank1"]["2"]["worst_norm_ratio_sample"]

        def to_mat(obj):
            if isinstance(obj, dict):
                if "real" in obj:
                    return np.array(obj["real"], dtype=complex) + 1j * np.array(obj.get("imag", np.zeros_like(obj["real"])), dtype=complex)
                for key in ("matrix", "value", "data"):
                    if key in obj:
                        return to_mat(obj[key])
            return np.array(obj, dtype=complex)

        H = to_mat(worst["H"])
        As = [to_mat(a) for a in worst["As"]]
        R = H - sum(As)
        ev = np.linalg.eigvalsh(R)
        d = float(np.real(np.trace(R)))
        trnorm = float(np.sum(np.abs(ev)))
        ratio = trnorm / d
        chk("old_gap_worst_d", d, worst["d"], cond=lambda a, e: abs(a - e) < 1e-12)
        chk("old_gap_worst_trace_norm", trnorm, worst["trace_norm"], cond=lambda a, e: abs(a - e) < 1e-10)
        chk("old_gap_worst_ratio", ratio, worst["ratio"], cond=lambda a, e: abs(a - e) < 1e-8)
        # validity of local clique configuration
        ok_valid = all(np.min(np.linalg.eigvalsh(a)) >= -1e-10 for a in As) and np.min(np.linalg.eigvalsh(H)) >= -1e-10
        chk("old_gap_worst_local_config_psd", bool(ok_valid), True)
    except Exception as exc:
        checks.append({"name": "old_gap_worst_counterexample_rebuild", "pass": False, "error": str(exc)})
    out["checks"] = checks
    out["n_checks"] = len(checks)
    out["n_pass"] = sum(1 for x in checks if x["pass"])
    out["n_fail"] = sum(1 for x in checks if not x["pass"])
    out["discrepancies_and_fragilities"] = [
        "No substantive numeric contradiction found between old README/notes and the stored npa2_sdp.json / npa2_verify.json / gap_probe.json: 392 slots (21+371), ten localizing blocks [21,10,6,3,12,6,12,6,24,12] summing to 112, M2 blocks 50/49, rank 24 (sum rows) + 3 b_closed = 27, m=10 p~1/49, m=11 near-feasible at -1.92e-9 all match.",
        "Wording separation to keep explicit: old npa2_sdp.md section 2.3 says '50 linear equality rows (rank 24)' while old README section 1 says 'exact linear equality rank is 27 = 3 closed-orbit b zeros + 1 level-2 row + 23 third-moment identities'. Both are right only if the 50-row matrix excludes the 3 separate b_closed rows; the paper trail should always state whether b_closed rows are included. (The stored symmetry_validation reports sum_identity_rows=50, sum_identity_rank=24; old verifier reports 35 real rows combining 3 b_closed + 1 level-2 + 30 third rows of rank 27.)",
        "Old JSON m10_sanity stores no x_vector: the m=10 residuals cannot be re-evaluated from npa2_sdp.json alone; only rerunning checks/npa2_sdp.py reproduces them. Also m=10 CLARABEL status is 'optimal_inaccurate' (numerical feasibility; classical Hales 10-code gives exact feasibility of the relaxation, but the stored SDP point is not an exact rational certificate).",
        "Old JSON m11 CLARABEL unscaled run stores only a generic wrapper warning \"exception SolverError: Solver 'CLARABEL' failed\"; the specific 'NumericalError at iteration 15' detail quoted in notes is from a separate verbose run not preserved in the JSON. The run is a solver failure, not an infeasibility certificate.",
        "Old JSON stores only the p=0.0005 SCS x_vector at m=11 (392 floats). The p=0.0005 point has min block eigenvalue -1.92035e-9 (E_triv), min a_d=+1.2250e-10, min b_d=-1.4888e-13, equality residual 3.82e-13; it is therefore NOT an exactly feasible point, only a tolerance-level pseudo-moment. The p=0.001 point fails the old 1e-8 block tolerance (E_triv min eig -1.527e-8).",
        "Model-internal check of old claims: c_A1+c_A2+c_B1+c_B2+2*c_E=10+3+6+6+24=49; block-size identity 21+9*10+6+9*3+12+9*6+12+9*6+2*24+2*9*12=540; 392-3-24=365 nullity. All exact.",
        "Fragility of 'm=10 is feasible' as a pure SDP statement: the stored point is optimal_inaccurate, but exact feasibility is not in doubt because a classical 10-message Hales code provides a true feasible moment sequence. The old campaign does not store that exact rational certificate; our audit doesn't claim the SDP alone proves it.",
        "Fragility of the near-feasibility evidence at m=11: SCS residual ~1e-9 below zero does not prove the degree-3 relaxation is feasible at m=11 (nor infeasible); it only shows the solver cannot certify exclusion. A rigorous conclusion needs either a true feasible point with a PSD margin certified in interval/exact arithmetic, or a dual infeasibility certificate. The old README labels this correctly, but downstream citations should not read it as 'm=11 is feasible'.",
        "Our independent construction and solve (see results below) should be cross-checked against the old numbers; any deviation at the same tolerance is documented in the top-level report.",
    ]
    return out


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--skip-sdp", action="store_true")
    ap.add_argument("--seed", type=int, default=20261221)
    args = ap.parse_args()
    t_start = time.perf_counter()
    result = {
        "agent": "lq-p4u-w09",
        "pod": "pod4_upper",
        "seat": 9,
        "task": "prior art + independent baseline audit",
        "environment": {
            "python": sys.version.split()[0],
            "numpy": np.__version__,
            "cuda_visible_devices": os.environ.get("CUDA_VISIBLE_DEVICES", ""),
            "OPENBLAS_NUM_THREADS": os.environ.get("OPENBLAS_NUM_THREADS"),
            "OMP_NUM_THREADS": os.environ.get("OMP_NUM_THREADS"),
        },
        "normalization": {
            "tau": "Tr/d, tau(1)=1",
            "p": "tau(A_a), a=(i,u) any site (S_m x Aut transitive)",
            "Np": "tau(H)=1/d <= 1 (NOT tau(A))",
            "warning": "tau(HX)=tau(X) is NOT assumed; S=tau(A_a H)=sum_d n_d a_d=sum_d n_d b_d is kept as its own variable",
        },
    }
    # ---- A. graph ----
    all4 = 0
    max_cliques = []
    for comb in __import__("itertools").combinations(range(N), 4):
        if all(CLOSED[a, b] for i, a in enumerate(comb) for b in comb[i + 1:]):
            all4 += 1
            max_cliques.append(comb)
    squares = []
    for a in range(7):
        for b in range(7):
            q = [
                VIDX[(a, b)],
                VIDX[((a + 1) % 7, b)],
                VIDX[(a, (b + 1) % 7)],
                VIDX[((a + 1) % 7, (b + 1) % 7)],
            ]
            squares.append(tuple(q))
    assert all(len(set(q)) == 4 for q in squares)
    assert all(all(CLOSED[u, v] for u in q for v in q) for q in squares)
    assert len(set(squares)) == 49
    assert set(tuple(sorted(q)) for q in squares) == set(max_cliques)
    verts_in_squares = np.zeros(N, dtype=int)
    for q in squares:
        for u in q:
            verts_in_squares[u] += 1
    result["graph"] = {
        "N": N,
        "edges": int(np.sum(ADJ) // 2),
        "closed_neighbourhood_size": int(np.min(np.sum(CLOSED, axis=1))),
        "closed_neighbourhood_all_equal_9": bool(np.all(np.sum(CLOSED, axis=1) == 9)),
        "maximal_4_cliques_count": len(max_cliques),
        "all_maximal_4_cliques_are_2x2_squares": True,
        "n_2x2_squares": len(squares),
        "each_vertex_in_4_squares": bool(np.all(verts_in_squares == 4)),
    }
    # ---- B. automorphism group ----
    # generators: translations in x,y, sign flip x, coordinate swap
    def perm_from_map(fn):
        p = np.zeros(N, dtype=np.int32)
        for i, (x, y) in enumerate(VERTICES):
            xx, yy = fn(x, y)
            p[i] = VIDX[(int(xx % 7), int(yy % 7))]
        return p

    gens = [
        perm_from_map(lambda x, y: (x + 1, y)),
        perm_from_map(lambda x, y: (x, y + 1)),
        perm_from_map(lambda x, y: (-x, y)),
        perm_from_map(lambda x, y: (y, x)),
    ]
    # BFS closure of group generated by gens (on vertices, starting from id)
    idp = np.arange(N, dtype=np.int32)
    seen = {tuple(idp.tolist())}
    frontier = [idp]
    while frontier:
        newf = []
        for p in frontier:
            for g in gens:
                q = _comp(g, p)
                k = tuple(q.tolist())
                if k not in seen:
                    seen.add(k)
                    newf.append(q)
        frontier = newf
    group = [np.array(k, dtype=np.int32) for k in seen]

    def is_aut(p):
        return bool(np.array_equal(CLOSED[np.ix_(p, p)], CLOSED))

    aut_ok = all(is_aut(p) for p in group)
    stab = [p for p in group if p[VIDX[(0, 0)]] == VIDX[(0, 0)]]
    orbit0 = sorted(set(int(p[VIDX[(0, 0)]]) for p in group))
    # upper-bound the stabilizer by brute force on the 8 neighbours of 0
    nbrs = [i for i in range(N) if i != VIDX[(0, 0)] and CLOSED[VIDX[(0, 0)], i]]
    import itertools

    brute_fix0 = 0
    for perm in itertools.permutations(nbrs):
        mapping = {VIDX[(0, 0)]: VIDX[(0, 0)]}
        for a, b in zip(nbrs, perm):
            mapping[a] = b
        ok = True
        for a in [VIDX[(0, 0)]] + nbrs:
            for b in [VIDX[(0, 0)]] + nbrs:
                if CLOSED[a, b] != CLOSED[mapping[a], mapping[b]]:
                    ok = False
                    break
            if not ok:
                break
        if ok:
            # check whether it extends to a global automorphism: any graph aut fixing 0 maps N(0) into N(0)
            # and is determined by its restriction to N(0) because every vertex is determined by its
            # closed-neighbourhood intersection with ... (we only need the upper bound if it extends)
            brute_fix0 += 1
    result["aut"] = {
        "generated_group_order": len(group),
        "all_group_elements_automorphisms": aut_ok,
        "transitive_on_vertices": len(orbit0) == N,
        "stabilizer_of_0_order": len(stab),
        "brute_force_stabilizer_candidates_on_N0": brute_fix0,
        "claimed_order": 392,
        "claimed_order_matches_transitive_49x8": len(group) == 49 * 8,
        "stabilizer_is_D4": len(stab) == 8,
    }
    # ---- C. D4 data ----
    d4_mult_char, d4_fix = d4_multiplicities_by_character()
    result["d4"] = {
        "fixed_point_counts_by_element_rk_sj": {f"r{k}s{j}": d4_fix[(k, j)] for k in range(4) for j in (0, 1)},
        "multiplicities_by_character": d4_mult_char,
        "multiplicities_from_explicit_bases": D4_MULTS,
        "isotypic_dimension_sum": int(sum(D4_MULTS[k] * D4_DIM[k] for k in D4_IRREPS)),
        "basis_checks": {
            k: {
                "c": v["c"],
                "intertwine_err": v["intertwine_err"],
                "orth_err": v["orth_err"],
            }
            for k, v in D4_BASES.items()
        },
    }
    # ---- D. orbits and slot counts ----
    pair_counts_actual = [int(np.sum(PAIR_ORB == o)) for o in range(N_ORBITS)]
    pair_diff_reps = []
    for o in range(N_ORBITS):
        for dx in range(7):
            for dy in range(7):
                if OIDX[orbit_key_from_delta(dx, dy)] == o:
                    pair_diff_reps.append((dx, dy))
                    break
            else:
                continue
            break
    fam_stats = {}
    for fam in ("same", "two", "dist"):
        fd = FAMILY[fam]
        rev = fd["rev"]
        zero = fd["zero"]
        fam_stats[fam] = {
            "norb": int(fd["norb"]),
            "reversal_fixed": int(np.sum(rev == np.arange(fd["norb"]))),
            "reversal_involutive": bool(np.all(rev[rev] == np.arange(fd["norb"]))),
            "zero_rev_invariant": bool(np.all(zero[rev] == zero)),
            "zero_orbits": int(zero.sum()),
            "nonzero_orbits": int((~zero).sum()),
        }
    par10 = build_parameterization(10)
    par11 = build_parameterization(11)
    par3 = build_parameterization(3)
    par2 = build_parameterization(2)
    # Check expected counts of zero orbits match old JSON
    result["orbits"] = {
        "pair_orbits": {
            "keys": ORBITS,
            "counts": pair_counts_actual,
            "closed_orbit_indices": CLOSED_ORBITS,
            "closed_counts_sum": int(sum(pair_counts_actual[d] for d in CLOSED_ORBITS)),
            "diffs_dx_dy": pair_diff_reps,
        },
        "vertex_orbit_counts_under_H": {
            "ordered_Aut": len(ORD_KEYS),
            "cyclic_Aut_x_C3": len(CYC_KEYS),
        },
        "triple_family_stats": fam_stats,
        "parameter_counts": {
            "m2": int(par2["npar"]),
            "m3": int(par3["npar"]),
            "m10": int(par10["npar"]),
            "m11": int(par11["npar"]),
            "level1": 1 + 2 * N_ORBITS,
            "third_real_m11": int(par11["npar"] - (1 + 2 * N_ORBITS)),
            "free_after_b_closed_zero": int(par11["npar"] - 3),
        },
    }
    # ---- E. exact equality ranks ----
    ex = {}
    for mm, par in ((3, par3), (10, par10), (11, par11)):
        complex_rows, real_rows, real_names, complex_names, lvl2 = build_exact_equalities(mm, par)
        # real row count matches old code style (all real/imag parts stacked)
        rank_sum = rank_fraction_rows(real_rows, par["npar"])
        closed_rows = []
        for d in CLOSED_ORBITS:
            closed_rows.append({par["idx_b"][d]: 1})
        rank_plus = rank_fraction_rows(real_rows + closed_rows, par["npar"])
        n_nonzero_real = sum(1 for r in real_rows if len(r) > 0)
        ex[f"m{mm}"] = {
            "complex_named_rows": len(complex_names),
            "real_rows_total": len(real_rows),
            "real_rows_identically_zero": len(real_rows) - n_nonzero_real,
            "rank_sum_rows_exact": int(rank_sum),
            "rank_with_3_b_closed_exact": int(rank_plus),
            "nullity_after_all_exact": int(par["npar"] - rank_plus),
            "complex_names": complex_names,
            "b_closed_rows": 3,
            "rank_breakdown": {"b_closed": 3, "level2": 1, "third_sum": int(rank_sum - 1)},
        }
    result["equality_ranks"] = ex
    # ---- F. block sizes ----
    def expected_sizes(m):
        K = m - 1
        sizes = []
        for name in ("A1", "A2", "B1", "B2", "E"):
            c = D4_MULTS[name]
            sizes.append((1 if name == "A1" else 0) + 2 * c)
            if K >= 2:
                sizes.append(c)
        return sizes

    blocks_11 = build_localizing_blocks(11, par11)
    mblocks_11 = build_m2_blocks(11, par11)
    result["block_sizes"] = {
        "expected_localizing_m11": expected_sizes(11),
        "actual_localizing_m11": [b["size"] for b in blocks_11],
        "actual_names_m11": [b["name"] for b in blocks_11],
        "localizing_order_sum_m11": int(sum(b["size"] for b in blocks_11)),
        "m2_block_sizes_m11": [b["size"] for b in mblocks_11],
        "full_dim_m11": 1 + 11 * N,
        "isotypic_multiplicity_check_m11": int(
            sum(
                D4_DIM[name] * (sum(b["size"] for b in blocks_11 if b["rho"] == name and b["sector"] == "triv")
                               + (11 - 2) * sum(b["size"] for b in blocks_11 if b["rho"] == name and b["sector"] == "std"))
                for name in ("A1", "A2", "B1", "B2", "E")
            )
        ),
        "localizing_hermitize_asymmetry_max": float(max(b["hermitize_asymmetry"] for b in blocks_11)),
    }
    # ---- G. full-vs-reduced validation ----
    rng = np.random.default_rng(args.seed)
    val = {}
    for mm, par in ((3, par3), (10, par10), (11, par11)):
        blocks = build_localizing_blocks(mm, par)
        mblocks = build_m2_blocks(mm, par)
        val[f"m{mm}"] = validate_against_full(mm, par, blocks, mblocks, rng, n_trials=1 if mm != 3 else 2)
    result["full_reconstruction_validation"] = val
    # ---- H. SDP solves ----
    if not args.skip_sdp:
        result["sdp"] = {}
        for mm, tag in ((10, "m10"), (11, "m11")):
            par = par10 if mm == 10 else par11
            blocks = build_localizing_blocks(mm, par)
            mblocks = build_m2_blocks(mm, par)
            _, real_rows, _, _, _ = build_exact_equalities(mm, par)
            E_comb, n_comb_rows = build_constraints_matrix(mm, par, real_rows)
            entry = {
                "n_rows_combined": int(n_comb_rows),
                "block_sizes": [b["size"] for b in blocks] + [b["size"] for b in mblocks],
            }
            if mm == 10:
                out, xval = solve_sdp(mm, par, blocks, mblocks, E_comb, "CLARABEL", maximize_p=True)
                entry["CLARABEL_max_p"] = out
                if xval is not None:
                    entry["full_matrix_checks"] = full_matrix_checks(mm, par, xval)
                # also a fixed-p feasibility check at p=1/49
                out2, xval2 = solve_sdp(mm, par, blocks, mblocks, E_comb, "CLARABEL", p_fixed=1.0 / 49.0, maximize_p=False)
                entry["CLARABEL_fixed_p_1over49"] = out2
            else:
                out, xval = solve_sdp(mm, par, blocks, mblocks, E_comb, "CLARABEL", maximize_p=True)
                entry["CLARABEL_max_p"] = out
                out2, xval2 = solve_sdp(
                    mm, par, blocks, mblocks, E_comb, "SCS", p_fixed=0.0005, maximize_p=False,
                    solver_kwargs={"eps_abs": 1e-8, "eps_rel": 1e-8, "max_iters": 100000},
                )
                entry["SCS_fixed_p_0.0005"] = out2
                if xval2 is not None:
                    entry["full_matrix_checks_at_SCS_p0005"] = full_matrix_checks(mm, par, xval2)
                out3, xval3 = solve_sdp(
                    mm, par, blocks, mblocks, E_comb, "SCS", p_fixed=0.001, maximize_p=False,
                    solver_kwargs={"eps_abs": 1e-8, "eps_rel": 1e-8, "max_iters": 100000},
                )
                entry["SCS_fixed_p_0.001"] = out3
            result["sdp"][tag] = entry
    # ---- I. old campaign audit ----
    result["old_campaign_audit"] = audit_old_campaign()
    result["elapsed_s"] = time.perf_counter() - t_start
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    with open(OUT_PATH, "w", encoding="utf-8") as fh:
        json.dump(result, fh, indent=1)
    # concise stdout summary
    print("== lq-p4u-w09 baseline audit ==")
    print("graph:", result["graph"])
    print("aut:", result["aut"])
    print("d4 mult (char):", d4_mult_char, " explicit:", D4_MULTS)
    print("orbits: pair counts", pair_counts_actual)
    print("triple orbits:", result["orbits"]["vertex_orbit_counts_under_H"])
    print("family stats:", fam_stats)
    print("parameter counts:", result["orbits"]["parameter_counts"])
    print("equality ranks:", {k: {kk: vv for kk, vv in v.items() if kk not in ("complex_names",)} for k, v in ex.items()})
    print("block sizes:", result["block_sizes"]["actual_localizing_m11"], "M2:", result["block_sizes"]["m2_block_sizes_m11"])
    for k, v in val.items():
        print(k, "orth_err", v["Q_orth_err"], "orth_err_M", v["QM_orth_err"], "trials", v["trials"])
    if "sdp" in result:
        for tag, e in result["sdp"].items():
            for kk, vv in e.items():
                if isinstance(vv, dict) and "status" in vv:
                    print(tag, kk, "status", vv["status"], "time", round(vv.get("solve_time_s", -1), 2),
                          "p", vv.get("residuals", {}).get("p"), "min_block_eig", vv.get("residuals", {}).get("global_min_block_eig"))
        for tag in ("m10", "m11"):
            e = result["sdp"][tag]
            for fk in ("full_matrix_checks", "full_matrix_checks_at_SCS_p0005"):
                if fk in e:
                    print(tag, fk, {k: e[fk][k] for k in ("full_M_dim", "full_M_min_eig", "full_L_dim", "full_L_min_eig")})
    oc = result["old_campaign_audit"]
    if "n_checks" in oc:
        print("old campaign consistency:", oc["n_pass"], "/", oc["n_checks"], "passed; failed:", [c["name"] for c in oc["checks"] if not c["pass"]])
    print("wrote", OUT_PATH)


if __name__ == "__main__":
    main()
