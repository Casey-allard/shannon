#!/usr/bin/env python3
"""qd-p4-w02 Round-2: INDEPENDENT reconstruction of the V_Q Gram localizer K_V
and its 10 H0-reduced Hermitian blocks / 13,552 svec rows.

Everything below is rebuilt from the operator definitions in
`runs/round2/pod1_quantum_upper_vq/VQ_MODEL_INTERFACE.md` Sec.2-3 and the
prior mathematical definitions (D4(Q0) isotypic basis, S_m Helmert basis,
degree-3 moment orbits / parameter slots, X/E/T degree-4 moments):

  W = span{1} U {A_{j,x}}  (dim 540 at m=11)
  B_i(Q0) = sum_{u in Q0} A_i^u,   Q0 = {(0,0),(0,1),(1,0),(1,1)}
  V_Q = sum_{i=0}^{m-1} B_i(Q0)   (Hermitian, invariant under S_m x D4(Q0))
  L_{XY}[w,w'] = tau(w^dagger X Y w')
  K_V(x) = [[L_{H^2}, L_{H V_Q}], [L_{V_Q H}, L_{V_Q^2}]] >= 0.

No code from Pod1 or the prior campaign is imported or executed.  Only the
Pod1 exported data files are read, and only for the final comparison/hash
check and evaluation at the Round-1 SCS point (use of exported x is labelled).

Outputs (written only into this agent directory):
  reconstruction_summary.json    -- dimensions, identities, comparisons
  VQ_blocks_reconstructed.npz   -- R0..R9 float32 rows x 4957 (same layout)
  reconstructed_meta.json
  reconstruction.log
"""
from __future__ import annotations

import hashlib
import json
import math
import time
from pathlib import Path

import numpy as np
from scipy.linalg import eigh

T0 = time.time()
HERE = Path(__file__).resolve().parent
ROOT = HERE
while not (ROOT / "research").exists():
    ROOT = ROOT.parent

M = 11
N = 49
D = 1 + M * N
K = M - 1
SQRT2 = math.sqrt(2.0)

VERTICES = [(a, b) for a in range(7) for b in range(7)]
VINDEX = {v: i for i, v in enumerate(VERTICES)}
QVERTS = [(0, 0), (0, 1), (1, 0), (1, 1)]
QIDX = [VINDEX[v] for v in QVERTS]
QSET = set(QIDX)
IN_Q = np.array([u in QSET for u in range(N)], dtype=bool)

LOG = []


def log(*a):
    s = " ".join(str(x) for x in a)
    LOG.append(s)
    print(s, flush=True)


def sha256_file(p: Path) -> str:
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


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
assert N_ORBITS == 10 and int(ORBIT_COUNTS.sum()) == 49

CLOSED = np.zeros((N, N), dtype=bool)
for i, (x1, y1) in enumerate(VERTICES):
    for j, (x2, y2) in enumerate(VERTICES):
        dx, dy = (x2 - x1) % 7, (y2 - y1) % 7
        if i == j or max(norm7(dx), norm7(dy)) <= 1:
            CLOSED[i, j] = True

# ----------------------------------------------------------------------------
# D4(Q0) = stabilizer of the square Q0 in Aut(C7 x C7)
# ----------------------------------------------------------------------------
def affine_perm(sw, s1, s2, c1, c2):
    p = np.zeros(N, dtype=np.int32)
    for i, (x, y) in enumerate(VERTICES):
        if sw:
            xx, yy = (s1 * y + c1) % 7, (s2 * x + c2) % 7
        else:
            xx, yy = (s1 * x + c1) % 7, (s2 * y + c2) % 7
        p[i] = VINDEX[(int(xx), int(yy))]
    return p


ALL_AUT = {}
for sw in (0, 1):
    for s1 in (1, -1):
        for s2 in (1, -1):
            for c1 in range(7):
                for c2 in range(7):
                    ALL_AUT[(sw, s1, s2, c1, c2)] = affine_perm(sw, s1, s2, c1, c2)
assert len(ALL_AUT) == 392
D4Q_PERMS = {}
for key, p in ALL_AUT.items():
    if set(int(p[u]) for u in QIDX) == QSET:
        D4Q_PERMS[key] = p
assert len(D4Q_PERMS) == 8, len(D4Q_PERMS)

r_perm = affine_perm(1, -1, 1, 1, 0)   # (x,y) -> (1-y, x)
s_perm = affine_perm(1, 1, 1, 0, 0)    # (x,y) -> (y, x)


def comp(a, b):
    return a[b]


def bits(p):
    return tuple(int(x) for x in p.tolist())


assert bits(r_perm) in {bits(p) for p in D4Q_PERMS.values()}
assert bits(s_perm) in {bits(p) for p in D4Q_PERMS.values()}
D4Q_ELEMS = []
for k in range(4):
    rk = np.arange(N, dtype=np.int32)
    for _ in range(k):
        rk = comp(r_perm, rk)
    for j in (0, 1):
        p = rk if j == 0 else comp(rk, s_perm)
        D4Q_ELEMS.append((k, j, p))
assert len({bits(p) for (_, _, p) in D4Q_ELEMS}) == 8
# group relation s r s = r^{-1}
assert np.array_equal(comp(comp(s_perm, r_perm), s_perm), comp(comp(r_perm, r_perm), r_perm))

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


# permutation matrices (columns: image of basis vector under p)
U_PERM = {}
for (k, j, p) in D4Q_ELEMS:
    U = np.zeros((N, N))
    U[p, np.arange(N)] = 1.0
    U_PERM[(k, j)] = U

D4_BASES = {}
for name in ("A1", "A2", "B1", "B2", "E"):
    if name == "E":
        P = np.zeros((N, N))
        for (k, j, p) in D4Q_ELEMS:
            P += rho_E(k, j)[0, 0] * U_PERM[(k, j)]
        P *= 2 / 8.0
        P = 0.5 * (P + P.T)
        evals, evecs = eigh(P)
        V0 = evecs[:, evals > 0.5]
        c = V0.shape[1]
        V1 = U_PERM[(1, 0)] @ V0
        err = 0.0
        for (k, j, p) in D4Q_ELEMS:
            Rg = rho_E(k, j)
            err = max(
                err,
                np.max(np.abs(U_PERM[(k, j)] @ V0 - (V0 * Rg[0, 0] + V1 * Rg[1, 0]))),
                np.max(np.abs(U_PERM[(k, j)] @ V1 - (V0 * Rg[0, 1] + V1 * Rg[1, 1]))),
            )
        D4_BASES[name] = {"dim": 2, "c": int(c), "V": [V0, V1], "intertwine_err": float(err)}
    else:
        P = np.zeros((N, N))
        for (k, j, p) in D4Q_ELEMS:
            P += chi_1d(name, k, j) * U_PERM[(k, j)]
        P /= 8.0
        P = 0.5 * (P + P.T)
        evals, evecs = eigh(P)
        cols = evecs[:, evals > 0.5]
        c = cols.shape[1]
        err = 0.0
        for (k, j, p) in D4Q_ELEMS:
            err = max(err, np.max(np.abs(U_PERM[(k, j)] @ cols - chi_1d(name, k, j) * cols)))
        D4_BASES[name] = {"dim": 1, "c": int(c), "V": [cols], "intertwine_err": float(err)}

D4_MULTS = {k: v["c"] for k, v in D4_BASES.items()}
assert D4_MULTS == {"A1": 10, "A2": 3, "B1": 6, "B2": 6, "E": 12}, D4_MULTS
log("D4(Q0) bases:", D4_MULTS, "max intertwine err:",
    max(v["intertwine_err"] for v in D4_BASES.values()))

# ----------------------------------------------------------------------------
# S_{m-1} Helmert standard vector and H0-adapted group bases Q (540 x b)
# ----------------------------------------------------------------------------
def helmert_first(K):
    B = np.zeros((K, K - 1))
    for j in range(1, K):
        v = np.zeros(K)
        v[:j] = 1.0
        v[j] = -float(j)
        v /= math.sqrt(j * (j + 1.0))
        B[:, j - 1] = v
    return B[:, 0]


HSTD = helmert_first(K)
assert len(HSTD) == K and abs(HSTD.sum()) < 1e-12

GROUPS = []
for name in ("A1", "A2", "B1", "B2", "E"):
    bd = D4_BASES[name]
    c = bd["c"]
    V0 = bd["V"][0]  # 49 x c
    b = (1 if name == "A1" else 0) + 2 * c
    Q = np.zeros((D, b))
    off = 0
    if name == "A1":
        Q[0, 0] = 1.0
        off = 1
    for mu in range(c):
        Q[1 + 0 * N + np.arange(N), off + mu] = V0[:, mu]
        for j in range(1, M):
            Q[1 + j * N + np.arange(N), off + c + mu] = V0[:, mu] / math.sqrt(K)
    GROUPS.append({"name": name, "sector": "triv", "Q": Q, "b": b, "c": c, "dimrho": bd["dim"]})
    if K >= 2:
        Qs = np.zeros((D, c))
        for mu in range(c):
            for j in range(1, M):
                Qs[1 + j * N + np.arange(N), mu] = HSTD[j - 1] * V0[:, mu]
        GROUPS.append({"name": name, "sector": "std", "Q": Qs, "b": c, "c": c, "dimrho": bd["dim"]})

for g in GROUPS:
    Q = g["Q"]
    gram = Q.T @ Q
    assert np.max(np.abs(gram - np.eye(g["b"]))) < 1e-10, g["name"] + g["sector"]
assert sum(g["b"] * g["dimrho"] * (1 if g["sector"] == "triv" else (M - 2)) for g in GROUPS) == D, "W dim mismatch"
PLAIN_SIZES = [g["b"] for g in GROUPS]
assert PLAIN_SIZES == [21, 10, 6, 3, 12, 6, 12, 6, 24, 12], PLAIN_SIZES
log("H0 blocks:", [(g["name"] + "_" + g["sector"], g["b"]) for g in GROUPS])

# ----------------------------------------------------------------------------
# Orbits of site pairs / X moments / T,E moments under H0
# ----------------------------------------------------------------------------
msg = np.repeat(np.arange(M), N)
vert = np.tile(np.arange(N), M)
MS = M * N

# vertex-pair orbits under D4(Q0): 325
d4_perms = [p for (_, _, p) in D4Q_ELEMS]
vpair = np.full((N, N), -1, dtype=np.int32)
nvpair = 0
for u in range(N):
    for v in range(N):
        if vpair[u, v] >= 0:
            continue
        for p in d4_perms:
            vpair[int(p[u]), int(p[v])] = nvpair
        nvpair += 1
assert nvpair == 325

xs = np.array([VERTICES[u][0] for u in range(N)], dtype=int)
ys = np.array([VERTICES[u][1] for u in range(N)], dtype=int)
dxv = (xs[None, :] - xs[:, None]) % 7
dyv = (ys[None, :] - ys[:, None]) % 7
adx = np.minimum(dxv, (-dxv) % 7)
ady = np.minimum(dyv, (-dyv) % 7)
a_v = np.minimum(adx, ady)
b_v = np.maximum(adx, ady)


def pair_lists_from_orbit(orb_arr, norb):
    flat = orb_arr.ravel()
    order = np.argsort(flat, kind="stable")
    starts = np.searchsorted(flat[order], np.arange(norb))
    ends = np.append(starts[1:], len(flat))
    out = []
    for o in range(norb):
        idx = order[starts[o]:ends[o]]
        out.append((idx // orb_arr.shape[1], idx % orb_arr.shape[1]))
    return out, np.bincount(flat, minlength=norb)


# message-pair category: 0=(0,0), 1=(0,other), 2=(other,0), 3=(other,same), 4=(other,diff)
ii = msg[:, None]
jj = msg[None, :]
cat = np.full((MS, MS), -1, dtype=np.int8)
zero = (ii == 0) & (jj == 0)
cat[zero] = 0
cat[(ii == 0) & (jj != 0)] = 1
cat[(ii != 0) & (jj == 0)] = 2
cat[(ii != 0) & (jj != 0) & (ii == jj)] = 3
cat[(ii != 0) & (jj != 0) & (ii != jj)] = 4
assert np.all(cat >= 0)

# X: S_m-symmetric, 10 vertex-difference orbits -> 20 real orbits
same_msg = (ii == jj)
x_key = same_msg.astype(int) * 100 + a_v[vert[:, None], vert[None, :]] * 10 + b_v[vert[:, None], vert[None, :]]
uk, inv = np.unique(x_key.ravel(), return_inverse=True)
orbX = inv.reshape(MS, MS).astype(np.int32)
assert len(uk) == 20
pairX, countX = pair_lists_from_orbit(orbX, 20)

# T/E: category x 325 vertex-pair orbits -> 1625 H0-orbits
comb = cat.astype(np.int32) * 325 + vpair[np.ix_(vert, vert)].astype(np.int32)
u2, inv2 = np.unique(comb.ravel(), return_inverse=True)
orbTE = inv2.reshape(MS, MS).astype(np.int32)
NTE = len(u2)
assert NTE == 5 * 325
pairTE, countTE = pair_lists_from_orbit(orbTE, NTE)

flatTE = orbTE.ravel()
orderTE = np.argsort(flatTE, kind="stable")
startsTE = np.searchsorted(flatTE[orderTE], np.arange(NTE))
rep_idx = orderTE[startsTE]
rep_s = (rep_idx // MS).astype(int)
rep_t = (rep_idx % MS).astype(int)

t_zero_pair = np.broadcast_to((msg[None, :] != 0) & IN_Q[vert][None, :], (MS, MS))
e_zero_pair = ((msg[:, None] != 0) & IN_Q[vert][:, None]) | ((msg[None, :] != 0) & IN_Q[vert][None, :])
t_zero = np.array([bool(t_zero_pair[0, rep_t[o]]) for o in range(NTE)])
e_zero = np.array([bool(e_zero_pair[rep_s[o], rep_t[o]]) for o in range(NTE)])
for o in range(NTE):
    assert np.all(t_zero_pair.ravel()[flatTE == o] == t_zero[o])
    assert np.all(e_zero_pair.ravel()[flatTE == o] == e_zero[o])
swap = np.array([int(orbTE[rep_t[o], rep_s[o]]) for o in range(NTE)], dtype=np.int32)
assert np.all(swap[swap] == np.arange(NTE))
log("orbits: vpair", nvpair, "X", len(uk), "TE", NTE,
    "t_zero", int(t_zero.sum()), "e_zero", int(e_zero.sum()))

# ----------------------------------------------------------------------------
# Old degree-3 parametrization (392 real slots) rebuilt from triple orbits
# ----------------------------------------------------------------------------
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

same_idx = np.zeros((N, N, N), dtype=np.int32)
cyc_index = {}
cyc_reps = []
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
    zero_two[o] = bool(CLOSED[iv, iw] or CLOSED[iw, iu])
zero_dist = np.zeros(CY, dtype=bool)
for o, (iu, iv, iw) in enumerate(cyc_reps):
    zero_dist[o] = bool(CLOSED[iu, iv] or CLOSED[iv, iw] or CLOSED[iw, iu])
log("triple orbits: VO", VO, "CY", CY, "zero_two", int(zero_two.sum()), "zero_dist", int(zero_dist.sum()))


def rotate_put_singleton_last(messages, verts):
    assert len(set(messages)) == 2
    for s in range(3):
        if sum(1 for x in messages if x == messages[s]) == 1:
            break
    r = (s - 2) % 3
    return messages[r:] + messages[:r], verts[r:] + verts[:r]


def t_orbit_of(messages, verts):
    ms = tuple(messages)
    if ms[0] == ms[1] == ms[2]:
        return ("same", int(same_idx[verts[0], verts[1], verts[2]]))
    if len(set(ms)) == 2:
        ms2, vs2 = rotate_put_singleton_last(list(ms), list(verts))
        o = int(vo[vs2[0], vs2[1], vs2[2]])
        if zero_two[o]:
            return ("two", None)
        return ("two", o)
    o = int(same_idx[verts[0], verts[1], verts[2]])
    return ("dist", None if zero_dist[o] else o)


FAMILIES = ("same", "two", "dist")
family_info = {
    "same": {"norb": CY, "rev": rev_same, "zero": np.zeros(CY, dtype=bool), "active": True},
    "two": {"norb": VO, "rev": rev_two, "zero": zero_two, "active": True},
    "dist": {"norb": CY, "rev": rev_same, "zero": zero_dist, "active": True},
}
names = []


def new_param(name):
    names.append(name)
    return len(names) - 1


idx_p = new_param("p")
idx_a = [new_param(f"a_{i}") for i in range(N_ORBITS)]
idx_b = [new_param(f"b_{i}") for i in range(N_ORBITS)]
TCODE = {}
for fam in FAMILIES:
    info = family_info[fam]
    norb, rev, zero = info["norb"], info["rev"], info["zero"]
    codes = [None] * norb
    for o in range(norb):
        if zero[o]:
            continue
        ro = int(rev[o])
        if ro == o:
            ir = new_param(f"T_{fam}_{o}_re")
            codes[o] = (ir, 1, -1, 0)
        elif o < ro:
            ir = new_param(f"T_{fam}_{o}_{ro}_re")
            ii = new_param(f"T_{fam}_{o}_{ro}_im")
            codes[o] = (ir, 1, ii, 1)
            codes[ro] = (ir, 1, ii, -1)
        else:
            assert codes[o] is not None
    TCODE[fam] = codes
NOLD = len(names)
assert NOLD == 392, NOLD
T_DENSE = {}
for fam in FAMILIES:
    info = family_info[fam]
    arr = np.zeros((info["norb"], NOLD), dtype=complex)
    for o in range(info["norb"]):
        code = TCODE[fam][o]
        if code is None:
            continue
        ir, sr, ii_, si = code
        arr[o, ir] += sr
        if ii_ >= 0 and si != 0:
            arr[o, ii_] += 1j * si
    T_DENSE[fam] = arr
log("old parameterization: nold", NOLD)


def tval(messages, verts):
    fam, o = t_orbit_of(messages, verts)
    if o is None:
        return np.zeros(NOLD, dtype=complex)
    return T_DENSE[fam][o]


# ----------------------------------------------------------------------------
# Layout: old 392 + X 20 + E (Hermiticity pairing) + T (complex pairs)
# ----------------------------------------------------------------------------
OFF_X = NOLD
OFF_E = NOLD + 20
NEXT = OFF_E
E_PARAM = {}
partner = swap
assigned = set()
for o in range(NTE):
    if e_zero[o] or o in assigned:
        continue
    p = int(partner[o])
    assert not e_zero[p]
    if p == o:
        E_PARAM[o] = [(NEXT, 1.0)]
        NEXT += 1
        assigned.add(o)
    else:
        re_, im_ = NEXT, NEXT + 1
        NEXT += 2
        E_PARAM[o] = [(re_, 1.0), (im_, 1.0j)]
        E_PARAM[p] = [(re_, 1.0), (im_, -1.0j)]
        assigned.add(o)
        assigned.add(p)
NE_REAL = NEXT - OFF_E
OFF_T = NEXT
T_PARAM = {}
for o in range(NTE):
    if t_zero[o]:
        continue
    re_, im_ = NEXT, NEXT + 1
    NEXT += 2
    T_PARAM[o] = [(re_, 1.0), (im_, 1.0j)]
NT_REAL = NEXT - OFF_T
NPAR = NEXT
assert NPAR == 4957, NPAR
assert OFF_T == 1875, OFF_T
log("layout: npar", NPAR, "nE_real", NE_REAL, "nT_real", NT_REAL,
    "E_active", len(E_PARAM), "T_active", len(T_PARAM))

# ----------------------------------------------------------------------------
# Old degree-<=3 coefficient vectors for the lower-degree pieces of K_V
# ----------------------------------------------------------------------------
zero_old = np.zeros(NOLD, dtype=complex)
counts = ORBIT_COUNTS
cH2 = zero_old.copy()
cHA = zero_old.copy()
for d in range(N_ORBITS):
    cH2[idx_a[d]] += N * counts[d]
    cHA[idx_a[d]] += 4.0 * counts[d]
cA2 = zero_old.copy()
for ui in QIDX:
    for vi in QIDX:
        dx = (VERTICES[vi][0] - VERTICES[ui][0]) % 7
        dy = (VERTICES[vi][1] - VERTICES[ui][1]) % 7
        d = OIDX[vertex_orbit(dx, dy)]
        cA2[idx_a[d]] += 1.0

v0 = VINDEX[(0, 0)]
cH2A = zero_old.copy()
for u in range(N):
    for up in range(N):
        cH2A += tval((0, 0, 0), (u, up, v0))

cAA1_REL = np.zeros((2, N, NOLD), dtype=complex)
cHA1_REL = np.zeros((2, N, NOLD), dtype=complex)
cAH1_REL = np.zeros((2, N, NOLD), dtype=complex)
for catj, j in ((0, 0), (1, 1)):
    for v in range(N):
        s1 = zero_old.copy()
        for u in QIDX:
            for up in QIDX:
                s1 += tval((0, 0, j), (u, up, v))
        cAA1_REL[catj, v] = s1
        s2 = zero_old.copy()
        for p in range(N):
            for u in QIDX:
                s2 += tval((0, 0, j), (p, u, v))
        cHA1_REL[catj, v] = s2
        s3 = zero_old.copy()
        for p in range(N):
            for u0 in QIDX:
                s3 += tval((j, 0, 0), (v, p, u0))
        cAH1_REL[catj, v] = s3

# sanity: cH2A independent of the chosen vertex; category-1 vectors independent of j
for vtest in (1, 7, 24, 48):
    s = zero_old.copy()
    for u in range(N):
        for up in range(N):
            s += tval((0, 0, 0), (u, up, vtest))
    assert np.max(np.abs(s - cH2A)) < 1e-9, ("cH2A vertex dependence", vtest)
cHA1_CAT_DIFF = np.max(np.abs(
    sum(tval((0, 0, 2), (p, u, 0)) for p in range(N) for u in QIDX) - cHA1_REL[1, 0]
))
assert cHA1_CAT_DIFF < 1e-9

# per-site vectors: V_Q sum over all messages; uniform in msg, vertex-dependent via Q0 orbit
cH2A_site = np.tile(cH2A, (MS, 1))  # uniform over all sites (used with Qsum)
cHA1V_v = cHA1_REL[0] + (M - 1) * cHA1_REL[1]
cAH1V_v = cAH1_REL[0] + (M - 1) * cAH1_REL[1]
cAA1V_v = cAA1_REL[0] + (M - 1) * cAA1_REL[1]
cHA1V_site = cHA1V_v[vert]
cAH1V_site = cAH1V_v[vert]
cAA1V_site = cAA1V_v[vert]
log("old functionals built; cHA1 cat-indep err", cHA1_CAT_DIFF)

# ----------------------------------------------------------------------------
# Build reduced blocks of K_V
# ----------------------------------------------------------------------------
# vertex-pair orbit lists for vpair (49x49)
vr_pairs = pair_lists_from_orbit(vpair, 325)[0]

n = NPAR
blocks_out = []
meta_out = []

for g in GROUPS:
    Q = g["Q"]
    name = g["name"] + "_" + g["sector"]
    b = g["b"]
    q0 = Q[0, :]
    Qs = Q[1:, :]  # MS x b
    assert not np.iscomplexobj(Qs)
    Qm = Qs.reshape(M, N, b)
    Qsum = Qs.sum(axis=0)

    # ---- HH = L_{H^2} ----
    HH = np.zeros((b, b, NOLD + 20), dtype=complex)
    oo = np.outer(np.conj(q0), q0)
    HH[:, :, :NOLD] += oo[:, :, None] * cH2[None, None, :]
    HH[:, :, :NOLD] += np.einsum("a,b,p->abp", np.conj(q0), Qsum, cH2A)
    HH[:, :, :NOLD] += np.einsum("a,b,p->abp", np.conj(Qsum), q0, np.conj(cH2A))
    for o in range(20):
        ws, wt_x = pairX[o]
        Mo = Qs[ws, :].T @ Qs[wt_x, :]
        HH[:, :, NOLD + o] += Mo
    herm_HH = np.max(np.abs(HH - np.conj(np.transpose(HH, (1, 0, 2))))) if False else 0.0

    # ---- HA = L_{H V_Q} ----
    HA = np.zeros((b, b, NOLD + NT_REAL), dtype=complex)
    HA[:, :, :NOLD] += oo[:, :, None] * (M * cHA)[None, None, :]
    HA[:, :, :NOLD] += np.einsum("a,tp,tb->abp", np.conj(q0), cHA1V_site, Qs)
    HA[:, :, :NOLD] += np.einsum("sa,sp,b->abp", np.conj(Qs), cAH1V_site, q0)

    # message-pair aggregates per vertex-pair orbit vp:
    #   Same[vp] = sum_{msg(s)=msg(t), vpair=vp} outer(Qs[s], Qs[t])
    #   Diff[vp] = sum_{msg(s)!=msg(t), vpair=vp} outer(Qs[s], Qs[t])
    # Derived from the category-sum identity
    #   T_V[s,t] = sum_i tau(A_s H B_i(Q0) A_t):
    #   msg(s)=msg(t): T0 + (m-1) T3 ; msg(s)!=msg(t): T1 + T2 + (m-2) T4.
    Same_v = np.zeros((325, b, b), dtype=complex)
    Diff_v = np.zeros((325, b, b), dtype=complex)
    Ssum = Qm.sum(axis=0)  # N x b
    for ov in range(325):
        us, vs = vr_pairs[ov]
        acc_same = np.zeros((b, b), dtype=complex)
        for j in range(M):
            acc_same += Qm[j][us].T @ Qm[j][vs]
        acc_all = Ssum[us].T @ Ssum[vs]
        Same_v[ov] = acc_same
        Diff_v[ov] = acc_all - acc_same

    # T_V block: same formula for AA (E_V)
    for o in range(NTE):
        if not T_PARAM.get(o):
            continue
        cat_o = o // 325
        vp = o % 325
        if cat_o == 0:
            Mat, fac = Same_v[vp], 1.0
        elif cat_o == 3:
            Mat, fac = Same_v[vp], float(M - 1)
        elif cat_o in (1, 2):
            Mat, fac = Diff_v[vp], 1.0
        elif cat_o == 4:
            Mat, fac = Diff_v[vp], float(M - 2)
        else:
            raise RuntimeError(cat_o)
        for pidx, coef in T_PARAM[o]:
            local = pidx - OFF_T
            HA[:, :, NOLD + local] += fac * coef * Mat

    # ---- AA = L_{V_Q^2} ----
    AA = np.zeros((b, b, NOLD + NE_REAL), dtype=complex)
    AA[:, :, :NOLD] += oo[:, :, None] * (M * cA2)[None, None, :]
    AA[:, :, :NOLD] += np.einsum("a,tp,tb->abp", np.conj(q0), cAA1V_site, Qs)
    AA[:, :, :NOLD] += np.einsum("sa,sp,b->abp", np.conj(Qs), np.conj(cAA1V_site), q0)
    for o in range(NTE):
        if not E_PARAM.get(o):
            continue
        cat_o = o // 325
        vp = o % 325
        if cat_o == 0:
            Mat, fac = Same_v[vp], 1.0
        elif cat_o == 3:
            Mat, fac = Same_v[vp], float(M - 1)
        elif cat_o in (1, 2):
            Mat, fac = Diff_v[vp], 1.0
        elif cat_o == 4:
            Mat, fac = Diff_v[vp], float(M - 2)
        else:
            raise RuntimeError(cat_o)
        for pidx, coef in E_PARAM[o]:
            local = pidx - OFF_E
            AA[:, :, NOLD + local] += fac * coef * Mat

    # diagnose the interface sentence "L_{V_Q^2} is also m x old block AA": build the
    # old single-message K_0 AA block L_{B_0(Q0)^2} in the same H0 basis.
    oldcat = np.where(msg == 0, 0, 1)
    cAA1_site_old = cAA1_REL[oldcat, vert]
    AA_old = np.zeros((b, b, NOLD + NE_REAL), dtype=complex)
    AA_old[:, :, :NOLD] += oo[:, :, None] * cA2[None, None, :]
    AA_old[:, :, :NOLD] += np.einsum("a,tp,tb->abp", np.conj(q0), cAA1_site_old, Qs)
    AA_old[:, :, :NOLD] += np.einsum("sa,sp,b->abp", np.conj(Qs), np.conj(cAA1_site_old), q0)
    for o in range(NTE):
        if not E_PARAM.get(o):
            continue
        ws, wt_e = pairTE[o]
        Mo = Qs[ws, :].T @ Qs[wt_e, :]
        for pidx, coef in E_PARAM[o]:
            local = pidx - OFF_E
            AA_old[:, :, NOLD + local] += coef * Mo
    diff_AA_mold = float(np.max(np.abs(AA - M * AA_old)))
    max_AA = float(np.max(np.abs(AA)))
    rel_AA_mold = diff_AA_mold / max(max_AA, 1e-30)

    # hermiticity of HH, HA? HH and AA must be Hermitian; HA need not be (lower-left is HA^dagger)
    herm_HH = float(np.max(np.abs(HH - np.conj(np.transpose(HH, (1, 0, 2))))))
    herm_AA = float(np.max(np.abs(AA - np.conj(np.transpose(AA, (1, 0, 2))))))
    assert herm_HH < 1e-9 and herm_AA < 1e-9, (name, herm_HH, herm_AA)

    # ---- assemble the doubled complex Hermitian block K_V (2b x 2b x npar) ----
    nc = 2 * b
    KV = np.zeros((nc, nc, n), dtype=complex)
    KV[:b, :b, :NOLD + 20] = HH
    KV[:b, b:, :NOLD] = HA[:, :, :NOLD]
    KV[:b, b:, OFF_T:OFF_T + NT_REAL] = HA[:, :, NOLD:]
    KV[b:, :b, :] = np.conj(np.transpose(KV[:b, b:, :], (1, 0, 2)))
    KV[b:, b:, :NOLD] = AA[:, :, :NOLD]
    KV[b:, b:, OFF_E:OFF_E + NE_REAL] = AA[:, :, NOLD:]
    herm = float(np.max(np.abs(KV - np.conj(np.transpose(KV, (1, 0, 2))))))
    assert herm < 1e-9, (name, herm)

    # ---- realified row-major sqrt2 svec rows: R x = svec(KV(x)) ----
    nr = 2 * nc  # = 4b realified dimension
    nrows = nr * (nr + 1) // 2
    R = np.zeros((nrows, n), dtype=np.float64)
    row = 0
    for i in range(nr):
        for j in range(i, nr):
            if i < nc and j < nc:
                val = KV[i, j, :].real
            elif i < nc and j >= nc:
                val = -KV[i, j - nc, :].imag
            else:
                val = KV[i - nc, j - nc, :].real
            if i != j:
                val = val * SQRT2
            R[row, :] = val
            row += 1
    assert row == nrows
    assert nrows == 2 * b * (4 * b + 1), (name, nrows, b)
    # helper: reconstruct Hermitian complex matrix from our realified svec value
    blocks_out.append({"name": name, "b": b, "nreal": nr, "rows": nrows, "R": R.astype(np.float32)})
    meta_out.append({"name": name, "b": b, "nreal": nr, "rows": nrows, "herm": herm,
                     "HH_herm": herm_HH, "AA_herm": herm_AA,
                     "AA_vs_m_times_old_K0_AA_maxabs": diff_AA_mold,
                     "AA_vs_m_times_old_K0_AA_rel": rel_AA_mold,
                     "AA_maxabs": max_AA})
    log(f"block {name}: b={b} nreal={nr} rows={nrows} herm={herm:.3e} HH_h={herm_HH:.3e} AA_h={herm_AA:.3e}")
    del KV, HH, HA, AA, R, Same_v, Diff_v

TOTAL_ROWS = sum(x["rows"] for x in blocks_out)
assert TOTAL_ROWS == 13552, TOTAL_ROWS
assert [x["b"] for x in blocks_out] == PLAIN_SIZES
assert [x["rows"] for x in blocks_out] == [3570, 820, 300, 78, 1176, 300, 1176, 300, 4656, 1176]

# save our reconstruction
save = {f"R{k}": bl["R"] for k, bl in enumerate(blocks_out)}
np.savez_compressed(HERE / "VQ_blocks_reconstructed.npz", **save)
(HERE / "reconstructed_meta.json").write_text(json.dumps({
    "blocks": meta_out, "n": n, "total_rows": TOTAL_ROWS,
    "order": "rows = row-major sqrt2 realified svec of [[Re,-Im],[Im,Re]]; R x = svec(K_V block)"
}, indent=1))
log("saved reconstruction, total rows", TOTAL_ROWS, "elapsed", round(time.time() - T0, 1))

# ----------------------------------------------------------------------------
# COMPARISON against Pod1 exported files (read-only)
# ----------------------------------------------------------------------------
CAMP = ROOT / "research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough"
P1_MODEL = CAMP / "runs/round2/pod1_quantum_upper_vq/model"
P1_R1_OUT = CAMP / "runs/round1/pod1_quantum_upper/agents/qd-pod1/outputs"
summary = {"status": "RECONSTRUCTION_DONE", "dimensions": {
    "n_parameters": n, "old": NOLD, "X": 20, "E_real": NE_REAL, "T_real": NT_REAL,
    "offsets": {"old": 0, "X": OFF_X, "E": OFF_E, "T": OFF_T},
    "plain_block_sizes": PLAIN_SIZES,
    "total_rows": TOTAL_ROWS,
}, "d4_mults": D4_MULTS, "blocks": meta_out}

# 1. Pod1 file hashes vs interface hash
hashes = {}
if (P1_MODEL / "VQ_blocks_rowmajor.npz").exists():
    p = P1_MODEL / "VQ_blocks_rowmajor.npz"
    h = sha256_file(p)
    hashes["VQ_blocks_rowmajor.npz"] = {"sha256": h, "bytes": p.stat().st_size,
                                        "matches_interface_b05bd57f": h.startswith("b05bd57f3080333d")}
if (P1_MODEL / "VQ_blocks_meta.json").exists():
    h = sha256_file(P1_MODEL / "VQ_blocks_meta.json")
    hashes["VQ_blocks_meta.json"] = {"sha256": h, "matches_interface_af48cbb8": h.startswith("af48cbb871ece928")}
if (P1_R1_OUT / "vq_blocks.npz").exists():
    p = P1_R1_OUT / "vq_blocks.npz"
    hashes["round1_vq_blocks.npz"] = {"sha256": sha256_file(p), "bytes": p.stat().st_size}
if (P1_R1_OUT / "vq_blocks_meta.json").exists():
    hashes["round1_vq_blocks_meta.json"] = {"sha256": sha256_file(P1_R1_OUT / "vq_blocks_meta.json")}
summary["pod1_hashes"] = hashes

# 2. elementwise array comparison
pod1_npz = P1_MODEL / "VQ_blocks_rowmajor.npz"
if not pod1_npz.exists():
    pod1_npz = P1_R1_OUT / "vq_blocks.npz"
if pod1_npz.exists():
    P1 = np.load(pod1_npz)
    keys = sorted(P1.files, key=lambda s: int(s[1:]))
    assert len(keys) == 10, P1.files
    cmps = []
    maxdiff_all = 0.0
    maxrel_all = 0.0
    exact_f32_all = True
    for k, bl in enumerate(blocks_out):
        A64 = bl["R"]  # float32
        B = P1[f"R{k}"]
        assert A64.shape == B.shape, (k, A64.shape, B.shape)
        a = A64.astype(np.float64)
        bb = B.astype(np.float64)
        d = np.abs(a - bb)
        denom = np.maximum(np.abs(bb), 1.0)
        rel = np.max(d / denom)
        md = float(d.max())
        maxdiff_all = max(maxdiff_all, md)
        maxrel_all = max(maxrel_all, rel)
        exact32 = bool(np.array_equal(A64, B.astype(A64.dtype)))
        exact_f32_all = exact_f32_all and exact32
        cmps.append({
            "block": k, "name": bl["name"], "shape": list(A64.shape),
            "pod1_dtype": str(B.dtype),
            "max_abs_diff": md, "max_rel_diff_over_maxabs1": float(rel),
            "rms_diff": float(np.sqrt(np.mean((a - bb) ** 2))),
            "bitwise_equal_float32": exact32,
            "num_abs_diff_gt_1e-5": int(np.sum(d > 1e-5)),
            "num_abs_diff_gt_1e-6": int(np.sum(d > 1e-6)),
            "pod1_norm": float(np.linalg.norm(bb)),
            "our_norm": float(np.linalg.norm(a)),
        })
        log(f"compare {k} {bl['name']}: maxabs {md:.3e} maxrel {rel:.3e} exact_f32={exact32} nd>1e-5={int(np.sum(d>1e-5))}")
    summary["comparison_vs_pod1_export"] = {
        "pod1_file": str(pod1_npz.relative_to(ROOT)),
        "blocks": cmps,
        "overall_max_abs_diff": maxdiff_all,
        "overall_max_rel_diff_over_maxabs1": maxrel_all,
        "all_blocks_bitwise_equal_after_float32_round": exact_f32_all,
        "match_verdict": "IDENTICAL_UP_TO_FLOAT32_ROUNDING" if maxdiff_all < 1e-3 else "MISMATCH",
    }
    # also compare our meta vs Pod1 meta
    if (P1_MODEL / "VQ_blocks_meta.json").exists():
        pm = json.loads((P1_MODEL / "VQ_blocks_meta.json").read_text())
        meta_match = all(
            pm["blocks"][k]["name"] == meta_out[k]["name"] and
            pm["blocks"][k]["b"] == meta_out[k]["b"] and
            pm["blocks"][k]["rows"] == meta_out[k]["rows"] and
            pm["blocks"][k]["nreal"] == meta_out[k]["nreal"]
            for k in range(10)
        )
        summary["meta_dimensions_match"] = bool(meta_match and pm["total_rows"] == TOTAL_ROWS and pm["n"] == n)

    # 3. evaluate at the Round-1 SCS candidate x (exported by Pod1; read-only)
    try:
        import scipy.sparse as sp
        rm = np.load(P1_R1_OUT / "reduction_map.npz")
        Tred = sp.csc_matrix((rm["T_data"], rm["T_indices"], rm["T_indptr"]), shape=tuple(rm["T_shape"]))
        xr = np.load(P1_R1_OUT / "scs_probe_x.npz")["x"]
        x = np.asarray(Tred @ xr).ravel()
        assert x.shape[0] == n
        evals_all = []
        eig_rows = []
        for k, bl in enumerate(blocks_out):
            nr = bl["nreal"]
            v = bl["R"].astype(np.float64) @ x
            Mat = np.zeros((nr, nr))
            r = 0
            for i in range(nr):
                for j in range(i, nr):
                    val = v[r] / SQRT2 if i != j else v[r]
                    Mat[i, j] = val
                    Mat[j, i] = val
                    r += 1
            ev = np.linalg.eigvalsh(Mat)
            evals_all.append(ev)
            eig_rows.append({"block": k, "name": bl["name"], "min_eig": float(ev[0]),
                             "max_eig": float(ev[-1]),
                             "n_eig_neg_1e-6": int(np.sum(ev < -1e-6))})
            log(f"at pod1 scs x: {bl['name']} min_eig {ev[0]:.12f} max_eig {ev[-1]:.12f}")
        union = np.sort(np.concatenate(evals_all))
        summary["evaluation_at_pod1_round1_scs_x"] = {
            "source": "round1 reduction_map.npz + scs_probe_x.npz (Pod1 export, read-only); this is a diagnostic evaluation, not a certificate",
            "p": float(x[0]),
            "union_min_eig": float(union[0]),
            "blocks": eig_rows,
            "matches_pod1_full_space_min_eig_-0.042622297525739636": bool(abs(union[0] + 0.042622297525739636) < 1e-9),
        }
        log("union min eig at scs x:", union[0])
    except Exception as exc:  # pragma: no cover
        summary["evaluation_at_pod1_round1_scs_x"] = {"error": repr(exc)}
        log("evaluation error", repr(exc))

# 4. algebraic identity checks on the construction
summary["identity_checks"] = {
    "W_dim_540": D,
    "K_V_full_dim": 2 * D,
    "sum_plain_b_times_copies": int(sum(g["b"] * g["dimrho"] * (1 if g["sector"] == "triv" else (M - 2)) for g in GROUPS)),
    "theoretical_equality_VQ2_equals_sum_Bi2": "V_Q^2 = sum_i B_i(Q0)^2 because B_i(Q0)B_j(Q0)=0 (i!=j; all pairs of vertices of Q0 are confusable); used to write L_{V_Q^2} in E-moments.",
    "V_Q_not_PSD_boundary": "L_{H-V_Q} would be invalid (H-V_Q not PSD); only trace bound Tr V_Q<=Tr H. K_V uses only PSD squares (cH+dV_Q)^2 and is valid.",
    "svec_convention": "realified 2*nc x 2*nc symmetric [[Re,-Im],[Im,Re]]; upper triangle row-major, off-diagonal sqrt2; R x = svec(K_V(x)).",
}

(HERE / "reconstruction_summary.json").write_text(json.dumps(summary, indent=1))
(HERE / "reconstruction.log").write_text("\n".join(LOG) + "\n")
log("DONE elapsed", round(time.time() - T0, 1))
print(json.dumps({"status": summary["status"],
                  "max_abs_diff": summary.get("comparison_vs_pod1_export", {}).get("overall_max_abs_diff"),
                  "match": summary.get("comparison_vs_pod1_export", {}).get("match_verdict"),
                  "union_min_eig": summary.get("evaluation_at_pod1_round1_scs_x", {}).get("union_min_eig")}, indent=1))
