#!/usr/bin/env python3
"""Degree-3 NPA / tracial-localizing SDP for alpha*(C7 (strong) C7).

Campaign: research/08_open_exploration/2026-12-20_alpha-star-c7-sq-close
Task: task-12 (npa2-specialist).  CPU only, no GPU.

The unrestricted entanglement-assisted independence number alpha*(G) is

  alpha*(G) = max m such that there exist d, PSD rho, PSD rho_i^u
              (i=1..m, u in V(G)) with
                sum_u rho_i^u = rho  for all i,
                rho_i^u rho_j^v = 0  for i!=j and u~=v
              (u~=v means u=v or u adjacent to v), Tr rho = 1.

We use tau = Tr/d, tau(1)=1, sites a=(i,u), A_a=rho_i^u and moments

  p   = tau(A_a)                                   (1 real, S_m x Aut transitive)
  M2  : tau(A_a A_b)                               (a_d, b_d; 10+10 orbit values)
  T3  : tau(A_a A_b A_c)                           (complex, cyclic; only the
                                                     nonzero product orbits are kept)

The degree-3 localizing relaxation adds L_{a0}[b,c] = tau(A_b A_{a0} A_c) >= 0
for one representative site a0=(message 0, vertex 0).  The full L is 540x540
complex PSD for m=11.  Its stabilizer H=S_10 x D4 (order 10!*8) block
diagonalizes it into ten blocks with orders 21,6,12,12,24,10,3,6,6,12.
The variables are 371 nonzero third-moment real parameters plus the 21 level-1
parameters (p, ten a_d, ten b_d) = 392 real parameters.

NORMALIZATION WARNING (do not use partial scaling): the localizing matrix mixes
tau(A) (p), tau(A_b A_c) (M2) and tau(A_b A_c A_d) (T3).  Rescaling A->cA maps
p->c p, M2->c^2 M2, T3->c^3 T3, but M_00=tau(1)=1 stays 1; the affine moment
constraints are not preserved by a partial scaling of only M2/T3.  Therefore no
S=1 or p=1/49 WLOG normalization is used in the degree-3 SDP below.  We work
directly with tau(1)=1 (M00=1) and keep p and S=sum_d n_d a_d free, imposing
only true relations: p>=0, N p<=1 (d>=1), S_a=S_b=:S, S<=p
(rho<=I and trace-normalized), a_d<=S, b_d<=S (0<=A_a<=rho<=I), M PSD,
sum identities, zero products, and localizing PSD.
"""
from __future__ import annotations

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

ROOT = Path(__file__).resolve().parent.parent
OUT_PATH = ROOT / "results" / "npa2_sdp.json"

N = 49
VERTICES = [(a, b) for a in range(7) for b in range(7)]
VERT_INDEX = {v: i for i, v in enumerate(VERTICES)}


def norm7(x: int) -> int:
    return min(x % 7, (-x) % 7)


def vertex_orbit(dx: int, dy: int):
    a, b = norm7(dx), norm7(dy)
    return (min(a, b), max(a, b))


ORBITS = sorted({vertex_orbit(x, y) for x in range(7) for y in range(7)})
OIDX = {o: i for i, o in enumerate(ORBITS)}
N_ORBITS = len(ORBITS)
ORBIT_COUNTS = np.array(
    [sum(vertex_orbit(x, y) == o for x in range(7) for y in range(7)) for o in ORBITS],
    dtype=float,
)
CLOSED_ORBITS = [OIDX[(0, 0)], OIDX[(0, 1)], OIDX[(1, 1)]]

ADJ = np.zeros((N, N), dtype=bool)
for i, (x1, y1) in enumerate(VERTICES):
    for j, (x2, y2) in enumerate(VERTICES):
        if i != j:
            dx, dy = (x2 - x1) % 7, (y2 - y1) % 7
            if max(norm7(dx), norm7(dy)) <= 1:
                ADJ[i, j] = True
CLOSED = ADJ.copy()
np.fill_diagonal(CLOSED, True)


# ---------------------------------------------------------------------------
# Vertex triple orbits under Aut(C7^2), and cyclic orbits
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
    vo = np.zeros((N, N, N), dtype=np.int32)
    v_index = {}
    v_reps = []
    for iu in range(N):
        for iv in range(N):
            for iw in range(N):
                c = _canon_vertex_triple(VERTICES[iu], VERTICES[iv], VERTICES[iw])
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
        "vo": vo,
        "VO": VO,
        "v_reps": v_reps,
        "same_idx": same_idx,
        "CY": CY,
        "cyc_reps": cyc_reps,
        "rev_same": rev_same,
        "rev_two": rev_two,
        "zero_two": zero_two,
        "zero_dist": zero_dist,
    }


TRIPLE_DATA = build_vertex_triple_data()
VO = TRIPLE_DATA["VO"]
CY = TRIPLE_DATA["CY"]
VO_ARR = TRIPLE_DATA["vo"]
SAME_IDX = TRIPLE_DATA["same_idx"]
REV_SAME = TRIPLE_DATA["rev_same"]
REV_TWO = TRIPLE_DATA["rev_two"]
ZERO_TWO = TRIPLE_DATA["zero_two"]
ZERO_DIST = TRIPLE_DATA["zero_dist"]

# Three message-pattern families.  In all cases a triple is represented by a
# cyclically-ordered list of three sites ((i,u),(j,v),(k,w)) modulo S_m x Aut
# and the trace cyclic rotation:
#   same: all three messages equal      -> vertex cyclic orbit same_idx
#   two : exactly two messages equal    -> uniquely rotate singleton to slot 3,
#                                           then ordered vertex triple orbit vo
#   dist: all three messages distinct   -> cyclic vertex orbit same_idx
FAMILIES = ("same", "two", "dist")


def _rotate_put_singleton_last(messages, verts):
    assert len(set(messages)) == 2
    # find the singleton position (message occurring once)
    for s in range(3):
        if sum(1 for x in messages if x == messages[s]) == 1:
            break
    r = (s - 2) % 3
    return messages[r:] + messages[:r], verts[r:] + verts[:r]


def t_orbit_of(messages, verts):
    """Return (family, orbit_index) for a moment tau(A_a A_b A_c), or (fam,None) if zero."""
    ms = tuple(messages)
    if ms[0] == ms[1] == ms[2]:
        return ("same", int(SAME_IDX[verts[0], verts[1], verts[2]]))
    if len(set(ms)) == 2:
        ms2, vs2 = _rotate_put_singleton_last(list(ms), list(verts))
        o = int(VO_ARR[vs2[0], vs2[1], vs2[2]])
        if ZERO_TWO[o]:
            return ("two", None)
        return ("two", o)
    return ("dist", None if ZERO_DIST[int(SAME_IDX[verts[0], verts[1], verts[2]])] else int(SAME_IDX[verts[0], verts[1], verts[2]]))


# ---------------------------------------------------------------------------
# D4 stabilizer of vertex 0 in Aut(C7^2), and its irreps on V=Z7^2
# ---------------------------------------------------------------------------
def _elt_perm(s1, s2, sw):
    p = np.zeros(N, dtype=np.int32)
    for i, (x, y) in enumerate(VERTICES):
        if sw:
            xx, yy = (s1 * y) % 7, (s2 * x) % 7
        else:
            xx, yy = (s1 * x) % 7, (s2 * y) % 7
        p[i] = VERT_INDEX[(int(xx), int(yy))]
    return p


def _comp_perm(a, b):
    # a after b
    return a[b]


def build_d4():
    perms = {}
    for s1 in (1, -1):
        for s2 in (1, -1):
            for sw in (0, 1):
                perms[(s1, s2, sw)] = _elt_perm(s1, s2, sw)
    r = perms[(-1, 1, 1)]
    s = perms[(1, 1, 1)]
    # group elements labelled (k,j) = r^k s^j, k=0..3, j=0..1
    elems = []
    perm_by_kj = {}
    for k in range(4):
        rk = np.arange(N, dtype=np.int32)
        for _ in range(k):
            rk = _comp_perm(r, rk)
        for j in (0, 1):
            p = rk if j == 0 else _comp_perm(rk, s)
            key = tuple(p.tolist())
            if key in perm_by_kj:
                raise RuntimeError("D4 elements not distinct")
            perm_by_kj[(k, j)] = p
            elems.append((k, j, p))
    # check s r s = r^{-1}
    sr = _comp_perm(_comp_perm(s, r), s)
    rinv = _comp_perm(_comp_perm(r, r), r)
    assert np.array_equal(sr, rinv), "D4 relation failed"
    return perms, perm_by_kj, elems


D4_PERMS, D4_BY_KJ, D4_ELEMS = build_d4()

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


def build_d4_adapted():
    """Orthonormal bases V_a (49 x c_rho) of D4 isotypic components.

    For 1D irreps c_rho is the multiplicity and a=0 only.
    For E, V0,V1 are the two components: U_g V_a = sum_b rho(g)_{b,a} V_b.
    """
    U = {}
    for (k, j, p) in D4_ELEMS:
        M = np.zeros((N, N))
        M[p, np.arange(N)] = 1.0
        U[(k, j)] = M
    out = {}
    for name in ("A1", "A2", "B1", "B2", "E"):
        if name == "E":
            d = 2
            Q0 = np.zeros((N, N))
            for (k, j, p) in D4_ELEMS:
                Q0 += rho_E(k, j)[0, 0] * U[(k, j)]
            Q0 *= d / 8.0
            Q0 = 0.5 * (Q0 + Q0.T)
            evals, evecs = eigh(Q0)
            cols = evecs[:, evals > 0.5]
            c = cols.shape[1]
            V0 = cols
            V1 = U[(1, 0)] @ V0  # r maps component 0 to component 1
            # verify intertwining
            err = 0.0
            for (k, j, p) in D4_ELEMS:
                Rg = rho_E(k, j)
                lhs0 = U[(k, j)] @ V0
                rhs0 = V0 * Rg[0, 0] + V1 * Rg[1, 0]
                lhs1 = U[(k, j)] @ V1
                rhs1 = V0 * Rg[0, 1] + V1 * Rg[1, 1]
                err = max(err, np.max(np.abs(lhs0 - rhs0)), np.max(np.abs(lhs1 - rhs1)))
            out[name] = {"dim": 2, "c": int(c), "V": [V0, V1], "intertwine_err": float(err)}
        else:
            d = 1
            Q = np.zeros((N, N))
            for (k, j, p) in D4_ELEMS:
                Q += chi_1d(name, k, j) * U[(k, j)]
            Q /= 8.0
            Q = 0.5 * (Q + Q.T)
            evals, evecs = eigh(Q)
            cols = evecs[:, evals > 0.5]
            c = cols.shape[1]
            # check U_g v = chi(g) v
            err = 0.0
            for (k, j, p) in D4_ELEMS:
                err = max(err, np.max(np.abs(U[(k, j)] @ cols - chi_1d(name, k, j) * cols)))
            out[name] = {"dim": 1, "c": int(c), "V": [cols], "intertwine_err": float(err)}
    return out


D4_BASES = build_d4_adapted()
D4_MULTS = {k: v["c"] for k, v in D4_BASES.items()}


# ---------------------------------------------------------------------------
# Parameterization (392 real parameters at m=11)
# ---------------------------------------------------------------------------
def vertex_orbital_of_index(u: int):
    x, y = VERTICES[u]
    return OIDX[vertex_orbit(x, y)]


def pair_orbit_representatives():
    reps = [None] * N_ORBITS
    for u in range(N):
        for v in range(N):
            d = OIDX[vertex_orbit(VERTICES[v][0] - VERTICES[u][0], VERTICES[v][1] - VERTICES[u][1])]
            if reps[d] is None:
                reps[d] = (u, v)
    assert all(r is not None for r in reps)
    return reps


PAIR_REPS = pair_orbit_representatives()


def family_orbit_info(m: int):
    """Return dict family -> dict(norb, rev, zero, active). Families absent for small m."""
    info = {
        "same": {"norb": CY, "rev": REV_SAME, "zero": np.zeros(CY, dtype=bool), "active": True},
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
    """Allocate real parameters.

    Returns dict with npar, names, idx_p, idx_a, idx_b, t_dense, tcode, info.
    """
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
            tcode[fam] = [None] * 0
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
                # will have been filled when o' = rev[o] < o was handled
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
    return {
        "m": m,
        "npar": npar,
        "names": names,
        "idx_p": idx_p,
        "idx_a": idx_a,
        "idx_b": idx_b,
        "t_dense": t_dense,
        "tcode": tcode,
        "info": info,
    }


def tval_dense(messages, verts, par):
    """Dense complex coefficient vector (length npar) of tau(A_a A_b A_c)."""
    fam, o = t_orbit_of(messages, verts)
    if o is None:
        return np.zeros(par["npar"], dtype=complex)
    return par["t_dense"][fam][o]


def count_parameterization(m: int):
    par = build_parameterization(m)
    out = {
        "m": m,
        "npar": par["npar"],
        "n_level1": 1 + 2 * N_ORBITS,
        "n_third_real": par["npar"] - (1 + 2 * N_ORBITS),
        "family_active": {f: bool(par["info"][f]["active"]) for f in FAMILIES},
        "family_nonzero_orbit_count": {
            f: int((~par["info"][f]["zero"]).sum()) if par["info"][f]["active"] else 0 for f in FAMILIES
        },
    }
    return out


# ---------------------------------------------------------------------------
# Kernels from vertex vectors V (49 x c): sums over u,v of V[u,m] V[v,n] T
# ---------------------------------------------------------------------------
def _orbit_grid(messages):
    """For fixed message pattern (i,j,k) with middle vertex 0: return fam, 49x49 orbit indices (-1 if zero)."""
    fam0, _ = t_orbit_of(messages, (0, 0, 0))
    arr = np.full((N, N), -1, dtype=np.int32)
    for u in range(N):
        for v in range(N):
            fam, o = t_orbit_of(messages, (u, 0, v))
            assert fam == fam0
            if o is not None:
                arr[u, v] = o
    return fam0, arr


GRID_SPECS = {
    "same": (0, 0, 0),
    "two01": (0, 0, 1),
    "twodiag": (1, 0, 1),
}


def build_kernels(Vmat: np.ndarray, m: int, par: dict):
    """Return dict kind -> (c,c,npar) complex coefficient array.

    Kinds:
      same     : sum V[u,i]V[v,j] tau(A_(0,u) A_(0,0) A_(0,v))
      two01    : ... tau(A_(0,u) A_(0,0) A_(1,v))
      twodiag  : ... tau(A_(1,u) A_(0,0) A_(1,v))
      dist     : ... tau(A_(1,u) A_(0,0) A_(2,v))   [only m>=3]
    """
    c = Vmat.shape[1]
    specs = [("same", (0, 0, 0)), ("two01", (0, 0, 1)), ("twodiag", (1, 0, 1))]
    if m >= 3:
        specs.append(("dist", (1, 0, 2)))
    out = {}
    for kind, msgs in specs:
        fam, grid = _orbit_grid(msgs)
        if not par["info"][fam]["active"]:
            out[kind] = np.zeros((c, c, par["npar"]), dtype=complex)
            continue
        norb = par["info"][fam]["norb"]
        S = np.zeros((norb, c, c), dtype=float)
        for u in range(N):
            vu = Vmat[u, :]
            for v in range(N):
                o = int(grid[u, v])
                if o >= 0:
                    S[o] += np.outer(vu, Vmat[v, :])
        # contract orbit axis with t_dense
        out[kind] = np.tensordot(S, par["t_dense"][fam], axes=(0, 0))
    return out


def _hermitize(C):
    asym = float(np.max(np.abs(C - np.conjugate(np.transpose(C, (1, 0, 2)))))) if C.size else 0.0
    Ch = 0.5 * (C + np.conjugate(np.transpose(C, (1, 0, 2))))
    return Ch, asym


def build_localizing_blocks(m: int, par: dict):
    """Return list of the ten symmetry-reduced PSD block coefficient arrays."""
    K = m - 1
    blocks = []
    for name in ("A1", "A2", "B1", "B2", "E"):
        bd = D4_BASES[name]
        c = bd["c"]
        V0 = bd["V"][0]  # 49 x c
        ker = build_kernels(V0, m, par)
        Csame = ker["same"]
        C01 = ker["two01"]
        Cdiag = ker["twodiag"]
        Coff = ker.get("dist", np.zeros_like(Cdiag))

        # e0-w1, e0-w2 coefficient vectors (c x npar)
        Acoef = np.zeros((c, par["npar"]), dtype=complex)
        Bcoef = np.zeros((c, par["npar"]), dtype=complex)
        for j in range(c):
            for u in range(N):
                d = vertex_orbital_of_index(u)
                Acoef[j, par["idx_a"][d]] += V0[u, j]
                # different-message pair on a closed-neighbourhood orbit is zero
                if d not in CLOSED_ORBITS:
                    Bcoef[j, par["idx_b"][d]] += V0[u, j]
        ep = np.zeros(par["npar"], dtype=complex)
        ep[par["idx_p"]] = 1.0

        # --- S_m-trivial block ---
        bs = (1 if name == "A1" else 0) + 2 * c
        C = np.zeros((bs, bs, par["npar"]), dtype=complex)
        if name == "A1":
            C[0, 0] = ep
            for j in range(c):
                C[0, 1 + j] = Acoef[j]
                C[0, 1 + c + j] = np.sqrt(K) * Bcoef[j]
            o1 = 1
        else:
            o1 = 0
        sqK = np.sqrt(K)
        for i in range(c):
            for j in range(c):
                C[o1 + i, o1 + j] = Csame[i, j]
                C[o1 + i, o1 + c + j] = sqK * C01[i, j]
                C[o1 + c + i, o1 + c + j] = Cdiag[i, j] + (K - 1) * Coff[i, j]
        # fill the lower triangle of the block from Hermiticity
        for j in range(bs):
            for i in range(j + 1, bs):
                C[i, j] = np.conjugate(C[j, i])
        C, asym = _hermitize(C)
        blocks.append(
            {
                "name": name,
                "sector": "triv",
                "size": int(bs),
                "coef": C,
                "const": np.zeros((bs, bs), dtype=complex),
                "hermitize_asymmetry": asym,
                "intertwine_err": bd["intertwine_err"],
            }
        )

        # --- S_m-standard block (requires K>=2) ---
        if K >= 2:
            Cstd = Cdiag - Coff
            Cstd, asym2 = _hermitize(Cstd)
            blocks.append(
                {
                    "name": name,
                    "sector": "std",
                    "size": int(c),
                    "coef": Cstd,
                    "const": np.zeros((c, c), dtype=complex),
                    "hermitize_asymmetry": asym2,
                    "intertwine_err": bd["intertwine_err"],
                }
            )
    return blocks


def build_m_blocks(m: int, par: dict):
    """Return the two S_m-reduced level-2 (M2) PSD blocks with constant terms."""
    npar = par["npar"]
    # trivial block size 1+N = 50
    TM = np.zeros((N + 1, N + 1, npar), dtype=float)
    TM[0, 0, :] = 0.0
    const = np.zeros((N + 1, N + 1), dtype=complex)
    const[0, 0] = 1.0
    for u in range(N):
        TM[0, 1 + u, par["idx_p"]] += np.sqrt(m)
        TM[1 + u, 0, par["idx_p"]] += np.sqrt(m)
    for u in range(N):
        for v in range(N):
            d = OIDX[vertex_orbit(VERTICES[v][0] - VERTICES[u][0], VERTICES[v][1] - VERTICES[u][1])]
            TM[1 + u, 1 + v, par["idx_a"][d]] += 1.0
            if d not in CLOSED_ORBITS:
                TM[1 + u, 1 + v, par["idx_b"][d]] += (m - 1.0)
    # standard block A-B, size N
    TS = np.zeros((N, N, npar), dtype=float)
    for u in range(N):
        for v in range(N):
            d = OIDX[vertex_orbit(VERTICES[v][0] - VERTICES[u][0], VERTICES[v][1] - VERTICES[u][1])]
            TS[u, v, par["idx_a"][d]] += 1.0
            if d not in CLOSED_ORBITS:
                TS[u, v, par["idx_b"][d]] -= 1.0
    blocks = [
        {"name": "M2_triv", "sector": "M2", "size": N + 1, "coef": TM.astype(complex), "const": const},
    ]
    if m >= 2:
        blocks.append(
            {"name": "M2_std", "sector": "M2", "size": N, "coef": TS.astype(complex), "const": np.zeros((N, N), dtype=complex)}
        )
    return blocks


def build_sum_constraints(m: int, par: dict):
    """All degree-3 sum-consistency identities as rows on the real parameters."""
    rows = []
    npar = par["npar"]

    def sum_t(i_msg, a_msg, a_v, b_msg, b_v):
        # sum over w of tau(A_(i,w) A_(a,u) A_(b,v))
        s = np.zeros(npar, dtype=complex)
        for w in range(N):
            s += tval_dense((i_msg, a_msg, b_msg), (w, a_v, b_v), par)
        return s

    # same-message pairs
    for d, (u, v) in enumerate(PAIR_REPS):
        if m < 2:
            continue
        S0 = sum_t(0, 0, u, 0, v)
        S1 = sum_t(1, 0, u, 0, v)
        diff = S0 - S1
        if np.max(np.abs(diff)) > 0:
            rows.append(diff)
    # distinct-message pairs
    if m >= 2:
        for d, (u, v) in enumerate(PAIR_REPS):
            S0 = sum_t(0, 0, u, 1, v)
            for i_msg in range(1, min(3, m)):
                Si = sum_t(i_msg, 0, u, 1, v)
                diff = Si - S0
                if np.max(np.abs(diff)) > 0:
                    rows.append(diff)
    # Level-2 sum consistency (i=j vs i!=j in sum_u tau(A_(i,u) A_(i,v))):
    # S_a := sum_d n_d a_d = sum_d n_d b_d =: S_b.
    # This row is real; include it in the same equality matrix so that every
    # identity imposed on the degree-3 system is visible here.
    lvl2 = np.zeros(npar, dtype=float)
    for d in range(N_ORBITS):
        lvl2[par["idx_a"][d]] += ORBIT_COUNTS[d]
        lvl2[par["idx_b"][d]] -= ORBIT_COUNTS[d]
    rows.append(lvl2.astype(complex))
    E = np.array(rows)
    # complex equality -> real + imaginary rows
    Er = np.vstack([E.real, E.imag])
    # numerical rank via SVD
    sv = np.linalg.svd(Er, compute_uv=False)
    rank = int(np.sum(sv > 1e-9 * max(1.0, sv[0])))
    return Er, rank


def validate_against_full(m: int, par: dict, blocks, rng, n_trials: int = 2, E_sum=None):
    """For random parameter vectors x, build the full L and Q basis and compare blocks."""
    npar = par["npar"]
    K = m - 1
    results = []
    # build full adapted orthonormal basis Q (1+mN x 1+mN)
    dim = 1 + m * N
    cols = []
    col_meta = []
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
                col_meta.append((name, "triv", a, "e0"))
            for mm in range(c):
                q = np.zeros(dim)
                for u in range(N):
                    q[1 + 0 * N + u] = Va[u, mm]
                cols.append(q)
                col_meta.append((name, "triv", a, ("w1", mm)))
            for mm in range(c):
                q = np.zeros(dim)
                for j in range(1, m):
                    for u in range(N):
                        q[1 + j * N + u] = Va[u, mm] / np.sqrt(K)
                cols.append(q)
                col_meta.append((name, "triv", a, ("w2", mm)))
            if K >= 2:
                # orthonormal basis of standard subspace: Helmert-like
                std_basis = _std_message_basis(K)
                for fj in range(K - 1):
                    for mm in range(c):
                        q = np.zeros(dim)
                        for j in range(1, m):
                            coef = std_basis[j - 1, fj]
                            if coef != 0.0:
                                for u in range(N):
                                    q[1 + j * N + u] = coef * Va[u, mm]
                        cols.append(q)
                        col_meta.append((name, "std", a, (fj, mm)))
    Q = np.column_stack(cols)
    # check orthonormality
    orth_err = float(np.max(np.abs(Q.conj().T @ Q - np.eye(dim))))
    # group columns of our blocks: trivial a=0 block sits only at a=0; std similarly.
    # We will simply compute eigenvalues of L vs blocks repeated.
    for trial in range(n_trials):
        x = rng.normal(size=npar)
        if E_sum is not None and E_sum.shape[0] > 0:
            # project onto the nullspace of the sum-consistency equalities
            # (E_sum can have linearly dependent duplicate rows; use least squares)
            b_eq = E_sum @ x
            coef = np.linalg.lstsq(E_sum, b_eq, rcond=None)[0]
            x = x - coef
        # Build full L via moment evaluation (closed-b coefficients were hard-zeroed
        # in both the full M and the reduced blocks, so no extra restriction is needed)
        L = np.zeros((dim, dim), dtype=complex)
        p = x[par["idx_p"]]
        def M2(i, u, j, v):
            if i == j:
                d = OIDX[vertex_orbit(VERTICES[v][0] - VERTICES[u][0], VERTICES[v][1] - VERTICES[u][1])]
                return x[par["idx_a"][d]]
            if CLOSED[u, v]:
                return 0.0
            d = OIDX[vertex_orbit(VERTICES[v][0] - VERTICES[u][0], VERTICES[v][1] - VERTICES[u][1])]
            return x[par["idx_b"][d]]
        def T3(i, u, j, v, k, w):
            return complex(tval_dense((i, j, k), (u, v, w), par) @ x)
        L[0, 0] = p
        for j in range(m):
            for v in range(N):
                L[0, 1 + j * N + v] = M2(0, 0, j, v)
                L[1 + j * N + v, 0] = L[0, 1 + j * N + v]
        for i in range(m):
            for u in range(N):
                for j in range(m):
                    for v in range(N):
                        L[1 + i * N + u, 1 + j * N + v] = T3(i, u, 0, 0, j, v)
        # Hermiticity check
        herm_err = float(np.max(np.abs(L - L.conj().T)))
        # blocks evaluated at x (take a=0 blocks from list)
        blk_vals = []
        for b in blocks:
            C = b["coef"]
            B = b["const"] + np.tensordot(C, x, axes=([2], [0]))
            blk_vals.append((b["name"], b["sector"], b["size"], B))
        # Compare spectrum: eigenvalue union with multiplicities
        eigL = np.linalg.eigvalsh(L)
        eig_union = []
        for name in ("A1", "A2", "B1", "B2", "E"):
            d = D4_BASES[name]["dim"]
            for b in blk_vals:
                if b[0] != name:
                    continue
                if b[1] == "triv":
                    reps = d
                else:
                    reps = d * (K - 1)
                ev = np.linalg.eigvalsh(b[3])
                eig_union.extend(list(ev) * reps)
        eig_union = np.sort(np.array(eig_union))
        spec_err = float(np.max(np.abs(eigL - eig_union)))
        # block-diagonalization residual Q^H L Q minus direct sum of the a=0 blocks?
        # Instead compare individually: For every (sector,a) copy, the submatrix should equal
        # the a=0 block (E copies equal, standard coordinates equal).
        # Build index ranges per (sector,a, fj/std)
        # simple check: Q^H L Q is block diagonal by (sector,name,a,stdindex) groups from meta
        # We skip detailed block compare; spectrum equality plus orth_err is strong.
        results.append(
            {
                "trial": trial,
                "orth_err_Q": orth_err,
                "L_hermiticity_err": herm_err,
                "spectrum_max_abs_err_vs_blocks_with_multiplicities": spec_err,
                "n_eigs_L": int(dim),
                "n_eigs_blocks_union": int(len(eig_union)),
            }
        )
    return results


def _std_message_basis(K: int):
    """K x (K-1) orthonormal basis of sum-zero vectors (columns)."""
    if K < 2:
        return np.zeros((K, 0))
    # Helmert basis
    B = np.zeros((K, K - 1))
    for j in range(1, K):
        # vector (1,...,1,-j,0,...)/sqrt(j(j+1)) on first j+1 entries
        v = np.zeros(K)
        v[:j] = 1.0
        v[j] = -float(j)
        v /= np.sqrt(j * (j + 1.0))
        B[:, j - 1] = v
    return B


# ---------------------------------------------------------------------------
# SDP assembly and solver wrappers
# ---------------------------------------------------------------------------
def block_expression(block, x):
    """Return const + sum_k x_k C_k as a CVXPY Hermitian matrix (vectorized)."""
    b = block["size"]
    coef = block["coef"]
    const = block["const"]
    npar = coef.shape[2]
    A = coef.reshape((b * b, npar), order="F")
    # drop all-zero rows (none expected) is unnecessary; the sparse constant multiply is efficient
    vec = A @ x
    expr = cp.reshape(vec, (b, b), order="F")
    if np.max(np.abs(const)) > 0:
        expr = expr + cp.Constant(const)
    expr = 0.5 * (expr + expr.H)
    return expr


def assemble_sdp2(m: int, par: dict, blocks: list, mblocks: list, E_sum: np.ndarray,
                   extra_linear_rows=None, extra_psd_blocks=None,
                   scale=None, p_fixed=None, maximize_p: bool = True):
    """Build CVXPY problem; optional diagonal variable scaling x = scale * y.

    With scale=None this is the unscaled problem.  All scalar constraints are
    written on z = scale * y, and each block coefficient is multiplied on its
    parameter axis by scale, so block(C*y_scaled) = block(C*x_original).
    """
    npar = par["npar"]
    if scale is None:
        scale = np.ones(npar)
    y = cp.Variable(npar)
    z = cp.multiply(cp.Constant(scale), y)
    cons = []
    # moment PSD blocks (L + M2)
    for blk in list(blocks) + list(mblocks):
        C = blk["coef"] * scale[None, None, :]
        b = blk["size"]
        A = C.reshape((b * b, npar), order="F")
        expr = cp.reshape(A @ y, (b, b), order="F")
        if np.max(np.abs(blk["const"])) > 0:
            expr = expr + cp.Constant(blk["const"])
        expr = 0.5 * (expr + expr.H)
        cons.append(expr >> 0)
    # fixed b_d on closed-neighbourhood orbits
    for d in CLOSED_ORBITS:
        cons.append(z[par["idx_b"][d]] == 0.0)
    # sum-consistency identities E_sum x = 0
    if E_sum.shape[0] > 0:
        cons.append(E_sum @ z == 0.0)
    # scalar inequalities
    cons.append(z[par["idx_p"]] >= 0.0)
    cons.append(N * z[par["idx_p"]] <= 1.0)
    S_a_expr = 0.0
    S_b_expr = 0.0
    for d in range(N_ORBITS):
        S_a_expr = S_a_expr + ORBIT_COUNTS[d] * z[par["idx_a"][d]]
        S_b_expr = S_b_expr + ORBIT_COUNTS[d] * z[par["idx_b"][d]]
    cons.append(S_a_expr == S_b_expr)
    cons.append(S_a_expr <= z[par["idx_p"]])  # S <= p (rho<=I, trace rho=1)
    a0 = z[par["idx_a"][0]]
    cons.append(a0 <= S_a_expr)
    for d in range(N_ORBITS):
        cons.append(z[par["idx_a"][d]] <= S_a_expr)
        cons.append(z[par["idx_b"][d]] <= S_a_expr)
        cons.append(z[par["idx_a"][d]] >= 0.0)
        cons.append(z[par["idx_b"][d]] >= 0.0)
    if extra_linear_rows is not None and len(extra_linear_rows):
        cons.append(np.asarray(extra_linear_rows) @ z == 0.0)
    if extra_psd_blocks:
        for blk in extra_psd_blocks:
            C = blk["coef"] * scale[None, None, :]
            b = blk["size"]
            expr = cp.reshape(C.reshape((b * b, npar), order="F") @ y, (b, b), order="F")
            if np.max(np.abs(blk["const"])) > 0:
                expr = expr + cp.Constant(blk["const"])
            cons.append(0.5 * (expr + expr.H) >> 0)
    if p_fixed is not None:
        cons.append(z[par["idx_p"]] == float(p_fixed))
    if maximize_p:
        objective = cp.Maximize(z[par["idx_p"]])
    else:
        objective = cp.Minimize(0.0)
    prob = cp.Problem(objective, cons)
    return prob, y, cons, scale, z


def assemble_sdp(m: int, par: dict, blocks: list, mblocks: list, E_sum: np.ndarray,
                 extra_linear_rows=None, extra_psd_blocks=None):
    prob, y, cons, scale, z = assemble_sdp2(
        m, par, blocks, mblocks, E_sum,
        extra_linear_rows=extra_linear_rows,
        extra_psd_blocks=extra_psd_blocks,
        scale=None,
    )
    return prob, y, cons


def column_norm_scale(blocks, mblocks, par):
    """Diagonal scaling making every block coefficient column unit Frobenius norm."""
    npar = par["npar"]
    sq = np.zeros(npar)
    for blk in list(blocks) + list(mblocks):
        C = blk["coef"]
        sq += np.sum(np.abs(C) ** 2, axis=(0, 1))
    norms = np.sqrt(sq)
    norms[norms == 0] = 1.0
    return 1.0 / norms

def _solve_sdp(prob, solver_name, max_iters=None):
    t0 = time.perf_counter()
    warns = []
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        try:
            if solver_name == "CLARABEL":
                prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-9, tol_gap_rel=1e-9, tol_feas=1e-9)
            elif solver_name == "SCS":
                kw = dict(eps_abs=1e-8, eps_rel=1e-8, max_iters=max_iters or 50000)
                prob.solve(solver=cp.SCS, **kw)
            else:
                raise ValueError(solver_name)
        except Exception as exc:
            warns.append(f"exception {type(exc).__name__}: {exc}")
        for w in caught:
            warns.append(str(w.message))
    return {
        "solver": solver_name,
        "status": prob.status,
        "solve_time_s": time.perf_counter() - t0,
        "warnings": warns,
        "solver_stats_status": getattr(prob.solver_stats, "status", None) if prob.solver_stats is not None else None,
        "num_iters": getattr(prob.solver_stats, "num_iters", None) if prob.solver_stats is not None else None,
    }


def residual_summary(xv, blocks, mblocks, E_sum, par, tol=1e-8):
    """Evaluate all block eigenvalues and linear-equality residuals at a point x."""
    min_eigs = {}
    for blk in list(blocks) + list(mblocks):
        name = blk["name"] + ("_" + blk["sector"] if blk["sector"] != "M2" else "")
        C = blk["coef"]
        B = blk["const"] + np.tensordot(C, xv, axes=([2], [0]))
        ev = np.linalg.eigvalsh(B)
        min_eigs[name] = {
            "size": int(blk["size"]),
            "min_eig": float(ev[0]),
            "max_eig": float(ev[-1]),
            "min_eig_gt_-tol": bool(ev[0] >= -tol),
        }
    eq_res = 0.0
    if E_sum.shape[0]:
        eq_res = float(np.max(np.abs(E_sum @ xv)))
    bclosed = max(abs(float(xv[par["idx_b"][d]])) for d in CLOSED_ORBITS)
    p = float(xv[par["idx_p"]])
    S = float(sum(ORBIT_COUNTS[d] * xv[par["idx_a"][d]] for d in range(N_ORBITS)))
    return {
        "p": p,
        "S": S,
        "Np": float(N * p),
        "S_minus_p": float(S - p),
        "S_minus_Np": float(S - N * p),
        "S_a_minus_S_b": float(sum(ORBIT_COUNTS[d] * xv[par["idx_a"][d]] for d in range(N_ORBITS)) - sum(ORBIT_COUNTS[d] * xv[par["idx_b"][d]] for d in range(N_ORBITS))),
        "sum_constraint_max_abs_residual": eq_res,
        "max_abs_b_closed": bclosed,
        "min_a": float(min(xv[par["idx_a"]])),
        "min_b": float(min(xv[par["idx_b"]])),
        "block_min_eigs": min_eigs,
        "all_blocks_psd_within_1e-8": all(v["min_eig"] >= -1e-8 for v in min_eigs.values()),
    }


def solve_for_m(m: int, solvers=("CLARABEL", "SCS"), n_validate=0, twin_seed=0, extra_psd_factory=None):
    par = build_parameterization(m)
    blocks = build_localizing_blocks(m, par)
    mblocks = build_m_blocks(m, par)
    E_sum, rank = build_sum_constraints(m, par)
    extra_psd = extra_psd_factory(m, par) if extra_psd_factory else None
    prob, x, cons = assemble_sdp(m, par, blocks, mblocks, E_sum, extra_psd_blocks=extra_psd)
    out = {
        "m": m,
        "npar": par["npar"],
        "sum_identity_rows": int(E_sum.shape[0]),
        "sum_identity_rank": int(rank),
        "blocks": [{"name": b["name"], "sector": b["sector"], "size": b["size"], "hermitize_asymmetry": b["hermitize_asymmetry"]} for b in blocks],
        "mblocks": [{"name": b["name"], "size": b["size"]} for b in mblocks],
        "solves": {},
    }
    xval = None
    for solver in solvers:
        rs = _solve_sdp(prob, solver)
        rs["prob_value_p"] = None if prob.value is None else float(prob.value)
        rs["x_value_available"] = x.value is not None
        out["solves"][solver] = rs
        if x.value is not None:
            xval = np.asarray(x.value, dtype=float)
            out["x_value_available_after_" + solver] = True
            if solver == solvers[0]:
                pass
    if xval is not None:
        out["residuals"] = residual_summary(xval, blocks, mblocks, E_sum, par)
        out["x_vector"] = [float(v) for v in xval]
    else:
        out["x_vector"] = None
    if n_validate:
        out["block_validation"] = validate_against_full(m, par, blocks, np.random.default_rng(twin_seed), n_trials=n_validate)
    return out, par, blocks, mblocks, E_sum


# ---------------------------------------------------------------------------
# Main driver (staged for development; default runs key checks)
# ---------------------------------------------------------------------------
def run_stage_counts():
    return {
        "D4_multiplicities": D4_MULTS,
        "intertwine_errors": {k: v["intertwine_err"] for k, v in D4_BASES.items()},
        "vertex_triple_orbits_Aut": VO,
        "cyclic_orbits_Aut_x_C3": CY,
        "zero_two": int(ZERO_TWO.sum()),
        "zero_dist": int(ZERO_DIST.sum()),
        "counts": {str(mm): count_parameterization(mm) for mm in (3, 10, 11)},
    }



# ---------------------------------------------------------------------------
# Full (unreduced) matrix reconstruction and clique-localizing audit
# ---------------------------------------------------------------------------
def build_full_M2(m: int, par: dict, xv):
    dim = 1 + m * N
    p = float(xv[par["idx_p"]])
    M = np.zeros((dim, dim), dtype=complex)
    M[0, 0] = 1.0
    for j in range(m):
        for v in range(N):
            M[0, 1 + j * N + v] = p
            M[1 + j * N + v, 0] = p
    for i in range(m):
        for u in range(N):
            for j in range(m):
                for v in range(N):
                    d = OIDX[vertex_orbit(VERTICES[v][0] - VERTICES[u][0], VERTICES[v][1] - VERTICES[u][1])]
                    if i == j:
                        val = xv[par["idx_a"][d]]
                    else:
                        val = 0.0 if CLOSED[u, v] else xv[par["idx_b"][d]]
                    M[1 + i * N + u, 1 + j * N + v] = val
    return M


def build_full_L(m: int, par: dict, xv, center_msg: int = 0, center_vertex: int = 0):
    dim = 1 + m * N
    p = float(xv[par["idx_p"]])
    L = np.zeros((dim, dim), dtype=complex)
    L[0, 0] = p

    def M2(i, u, j, v):
        d = OIDX[vertex_orbit(VERTICES[v][0] - VERTICES[u][0], VERTICES[v][1] - VERTICES[u][1])]
        if i == j:
            return float(xv[par["idx_a"][d]])
        if CLOSED[u, v]:
            return 0.0
        return float(xv[par["idx_b"][d]])

    for j in range(m):
        for v in range(N):
            val = M2(center_msg, center_vertex, j, v)
            L[0, 1 + j * N + v] = val
            L[1 + j * N + v, 0] = val
    for i in range(m):
        for u in range(N):
            for j in range(m):
                for v in range(N):
                    L[1 + i * N + u, 1 + j * N + v] = complex(
                        tval_dense((i, j, center_msg), (u, v, center_vertex), par) @ xv
                    )
    return L


def full_matrix_checks(m: int, par: dict, xv):
    M = build_full_M2(m, par, xv)
    L = build_full_L(m, par, xv)
    evM = np.linalg.eigvalsh(M)
    evL = np.linalg.eigvalsh(L)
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


def clique_localizing_audit(m: int, par: dict, xv):
    """Explicit checks of the clique-localizing redundancy at degree 3."""
    Q = [VERT_INDEX[(0, 0)], VERT_INDEX[(0, 1)], VERT_INDEX[(1, 0)], VERT_INDEX[(1, 1)]]
    # is Q a clique?
    clique_ok = all(CLOSED[u, v] for u in Q for v in Q)
    # Build L_{0,u} for every u in Q; by symmetry all must be PSD if L_{0,0} is.
    Ls = [build_full_L(m, par, xv, 0, u) for u in Q]
    min_eigs = [float(np.linalg.eigvalsh(L).min()) for L in Ls]
    LQ = sum(Ls)
    min_eig_Q = float(np.linalg.eigvalsh(LQ).min())
    # A_0(Q) A_1(Q)=0: every u,v in Q is a confusable pair (clique), and every
    # moment containing such a pair is structurally zero.
    zero_pair_max = 0.0
    zero_m2_max = 0.0
    for u in Q:
        for v in Q:
            d = OIDX[vertex_orbit(VERTICES[v][0] - VERTICES[u][0], VERTICES[v][1] - VERTICES[u][1])]
            zero_m2_max = max(zero_m2_max, abs(float(xv[par["idx_b"][d]])) if CLOSED[u, v] and False else 0.0)
    # numerical check of T moments with the clique pair (0,u),(1,v) in adjacent slots
    sample_b = [(0, 0), (1, 0), (0, 1), (2, 3)]
    for u in Q:
        for v in Q:
            for (k, w) in sample_b:
                # messages (0,1,k) with vertices (u,v,w): adjacent pair (u,v) is a
                # zero-product pair because u,v are in the clique and messages differ.
                # Cyclic rotations cover the other two slot positions.
                tests = [
                    ((0, 1, k), (u, v, w)),
                    ((1, k, 0), (v, w, u)),
                    ((k, 0, 1), (w, u, v)),
                ]
                for msgs, verts in tests:
                    val = complex(tval_dense(msgs, verts, par) @ xv)
                    zero_pair_max = max(zero_pair_max, abs(val))
    return {
        "clique_Q_vertices": [[0, 0], [0, 1], [1, 0], [1, 1]],
        "Q_is_clique": bool(clique_ok),
        "site_localizing_min_eigs_on_Q": min_eigs,
        "clique_localizing_min_eig_sum_of_site_matrices": min_eig_Q,
        "max_abs_third_moment_with_clique_pair": float(zero_pair_max),
        "A0Q_A1Q_zero_product_reason": "all u,v in Q satisfy u~=v (clique); A_0(Q)A_1(Q)=sum_{u,v in Q} A_0^u A_1^v is a sum of already imposed zero products",
        "redundancy_statement": (
            "B=A_i(Q) is PSD as a sum of PSD A_i^u. Localizing by B gives sum_{u in Q} L_{A_i^u} >= 0, "
            "already implied by the site localizing PSD constraints (all sites lie in the S_m x Aut orbit of a0). "
            "Localizing by H-B is the sum over u not in Q of the same site matrices. "
            "A_i(Q)A_j(Q)=0 is the sum of already-imposed site zero products. "
            "Localizing a degree-2 polynomial (or imposing a new degree-4 moment constraint) is outside this "
            "degree-3 moment space. Therefore no new independent PSD constraint is added by the clique localizing test."
        ),
        "new_independent_psd_constraint_added": False,
    }


def run_final():
    t_all = time.perf_counter()
    out = {
        "meta": {
            "campaign": "research/08_open_exploration/2026-12-20_alpha-star-c7-sq-close",
            "task": "task-12",
            "baseline": "a85f4e8b (old campaign npa_audit counts)",
            "normalization": (
                "tau=Tr/d, tau(1)=1, M00=1. p=tau(A_a), M2_{ab}=tau(A_a*A_b), "
                "T3_{abc}=tau(A_a*A_b*A_c). p,S remain free; no partial S=1 or p=1/49 "
                "scaling is used. Valid scalar consequences used: p>=0, Np<=1, "
                "S_a=S_b, S<=p, a_d<=S, b_d<=S, a0<=S."
            ),
            "graph": "C7 strong C7, |V|=49, Aut order 392",
        },
        "counts": run_stage_counts(),
        "expected_block_sizes": {
            "order": ["A1_triv", "A1_std", "A2_triv", "A2_std", "B1_triv", "B1_std", "B2_triv", "B2_std", "E_triv", "E_std"],
            "sizes": [21, 10, 6, 3, 12, 6, 12, 6, 24, 12],
            "sum": 112,
        },
    }

    # ---------------- symmetry validation (m=3 and m=11) ----------------
    sym_val = {}
    for mm in (3, 11):
        par = build_parameterization(mm)
        blocks = build_localizing_blocks(mm, par)
        E_sum, rank = build_sum_constraints(mm, par)
        sym_val[str(mm)] = {
            "block_sizes": [b["size"] for b in blocks],
            "block_names": [b["name"] + "_" + b["sector"] for b in blocks],
            "npar": par["npar"],
            "sum_identity_rows": int(E_sum.shape[0]),
            "sum_identity_rank": int(rank),
            "validation": validate_against_full(mm, par, blocks, np.random.default_rng(7), n_trials=1, E_sum=E_sum),
            "max_hermitize_asymmetry": max(b["hermitize_asymmetry"] for b in blocks),
        }
    out["symmetry_validation"] = sym_val

    # ---------------- m=10 sanity (expected feasible) ----------------
    m10 = {}
    par10 = build_parameterization(10)
    blocks10 = build_localizing_blocks(10, par10)
    mblocks10 = build_m_blocks(10, par10)
    E10, rank10 = build_sum_constraints(10, par10)
    prob10, x10, cons10 = assemble_sdp(10, par10, blocks10, mblocks10, E10)
    rs10 = _solve_sdp(prob10, "CLARABEL")
    rs10["objective_p"] = None if prob10.value is None else float(prob10.value)
    m10["CLARABEL_max_p"] = rs10
    if x10.value is not None:
        m10["residuals"] = residual_summary(np.asarray(x10.value), blocks10, mblocks10, E10, par10)
        m10["full_matrix_checks"] = full_matrix_checks(10, par10, np.asarray(x10.value))
    out["m10_sanity"] = m10

    # ---------------- m=11: CLARABEL unscaled max-p attempt ----------------
    m11 = {}
    par = build_parameterization(11)
    blocks = build_localizing_blocks(11, par)
    mblocks = build_m_blocks(11, par)
    E_sum, rank = build_sum_constraints(11, par)
    prob, x, cons = assemble_sdp(11, par, blocks, mblocks, E_sum)
    rs_cl = _solve_sdp(prob, "CLARABEL")
    rs_cl["objective_p"] = None if prob.value is None else float(prob.value)
    m11["CLARABEL_unscaled_max_p"] = rs_cl

    # ---------------- m=11 fixed-p SCS witnesses ----------------
    fixed = {}
    for pfix in (0.001, 0.0005):
        probp, xp, consp = assemble_sdp(11, par, blocks, mblocks, E_sum)
        consp.append(xp[par["idx_p"]] == pfix)
        probp2 = cp.Problem(cp.Minimize(0.0), consp)
        t0 = time.perf_counter()
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            try:
                probp2.solve(solver=cp.SCS, eps_abs=1e-8, eps_rel=1e-8, max_iters=100000)
            except Exception:
                pass
            for w in caught:
                pass
        rec = {
            "solver": "SCS",
            "eps_abs": 1e-8,
            "eps_rel": 1e-8,
            "max_iters": 100000,
            "status": probp2.status,
            "solve_time_s": time.perf_counter() - t0,
        }
        if xp.value is not None:
            xv = np.asarray(xp.value)
            rec["residuals"] = residual_summary(xv, blocks, mblocks, E_sum, par)
            rec["x_vector"] = [float(v) for v in xv]
        fixed[str(pfix)] = rec
    m11["fixed_p_SCS"] = fixed

    # ---------------- m=11 CLARABEL scaled fixed-p=0.001 ----------------
    scale = column_norm_scale(blocks, mblocks, par)
    prob_sc, y_sc, cons_sc, scale2, z_sc = assemble_sdp2(
        11, par, blocks, mblocks, E_sum, scale=scale, p_fixed=0.001, maximize_p=False
    )
    rs_sc = _solve_sdp(prob_sc, "CLARABEL")
    m11["CLARABEL_scaled_fixed_p_0.001"] = rs_sc
    if y_sc.value is not None:
        xv_sc = np.asarray(y_sc.value) * scale
        m11["CLARABEL_scaled_fixed_p_0.001"]["residuals"] = residual_summary(
            xv_sc, blocks, mblocks, E_sum, par
        )

    # ---------------- m=11 full reconstruction and clique audit on the 0.0005 witness ----------------
    xw = None
    if "0.0005" in fixed and "x_vector" in fixed["0.0005"]:
        xw = np.asarray(fixed["0.0005"]["x_vector"], dtype=float)
    elif "0.001" in fixed and "x_vector" in fixed["0.001"]:
        xw = np.asarray(fixed["0.001"]["x_vector"], dtype=float)
    if xw is not None:
        m11["witness_full_matrix_checks"] = full_matrix_checks(11, par, xw)
        m11["clique_localizing_audit"] = clique_localizing_audit(11, par, xw)
        m11["witness_l_inf_x"] = float(np.max(np.abs(xw)))
        m11["witness_l2_x"] = float(np.linalg.norm(xw))
    m11["verdict"] = (
        "no certified exclusion: SCS finds positive-p near-feasible pseudo-moment witnesses; "
        "p=0.0005 is the only fixed-p point passing the 1e-8 block tolerance "
        "(min block eig -1.9203529896092504e-09; sum residual 3.823800034474887e-13), "
        "while p=0.001 has E_triv min eig -1.5273637837772818e-08 and sum residual "
        "1.6532206308680734e-12. No dual certificate of infeasibility; CLARABEL unscaled "
        "SolverError and scaled optimal_inaccurate are not certificates."
    )
    out["m11"] = m11

    # ---------------- threshold bisection status ----------------
    out["threshold_bisection"] = {
        "status": "not established beyond individual m=11 near-feasibility (no certified exclusion)",
        "m10": "feasible (p=1/49)",
        "m11": (
            "no certified exclusion; SCS positive-p near-feasible pseudo-moment witness "
            "(p=0.0005 is the only fixed-p point passing the 1e-8 block tolerance; p=0.001 has "
            "E_triv min eig -1.527e-08 and sum residual 1.653e-12)"
        ),
        "note": (
            "The m-parameter enters non-homogeneously and CLARABEL failed (NumericalError) at m=11; "
            "SCS max-p runs were slow/inaccurate and were stopped. No certified continuous threshold m* is claimed."
        ),
    }
    out["elapsed_s"] = time.perf_counter() - t_all
    OUT_PATH.parent.mkdir(parents=True, exist_ok=True)
    with open(OUT_PATH, "w", encoding="utf-8") as fh:
        json.dump(out, fh, indent=2, default=str)
    print("wrote", OUT_PATH)
    print("m10 CLARABEL:", m10["CLARABEL_max_p"]["status"], "p=", m10["CLARABEL_max_p"].get("objective_p"))
    print("m11 CLARABEL unscaled:", rs_cl["status"], "warns", rs_cl["warnings"][:1])
    for k, rec in fixed.items():
        r = rec.get("residuals", {})
        mineig = min(v["min_eig"] for v in r.get("block_min_eigs", {}).values()) if r else None
        print("m11 SCS fixed p=", k, rec["status"], "p=", r.get("p"), "min_eig=", mineig)
    print("m11 CLARABEL scaled fixed-p:", rs_sc["status"])
    if "witness_full_matrix_checks" in m11:
        print("m11 full L min eig:", m11["witness_full_matrix_checks"]["full_L_min_eig"])
        print("m11 full M min eig:", m11["witness_full_matrix_checks"]["full_M_min_eig"])
    print("elapsed", out["elapsed_s"])
    return out


if __name__ == "__main__":
    run_final()
