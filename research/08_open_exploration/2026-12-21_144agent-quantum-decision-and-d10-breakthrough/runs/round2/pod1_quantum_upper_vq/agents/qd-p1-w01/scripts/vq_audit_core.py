#!/usr/bin/env python3
"""Independent clean-room core for the Round-2 V_Q Gram localizer audit.

Rebuilds graph/orbits/D4(Q0)/H0 orbits, the old degree-3 parameterization
mapping, the full-space 1080x1080 K_V(x) and K_0(x) matrices, and decoding of
the exported realified svec blocks.  Does NOT import any prior campaign code.

Conventions follow the definitions (see FORMULATION.md from qd-p1-w01 Round 1):
  N=49, m=11, M=539, D=1+M=540, W = span{1} union {A_(j,x)}.
  tau normalised trace.
"""
from __future__ import annotations

import numpy as np

M_MSG = 11
N = 49
Q0_VERT = [0, 1, 7, 8]  # (0,0),(0,1),(1,0),(1,1) in index 7*x+y
VERTICES = [(x, y) for x in range(7) for y in range(7)]
VERT_INDEX = {v: i for i, v in enumerate(VERTICES)}
Q0_COORDS = [(0, 0), (0, 1), (1, 0), (1, 1)]
Q0_SET = set(Q0_VERT)


def norm7(x):
    return min(x % 7, (-x) % 7)


def vdiff(u, v):
    ux, uy = VERTICES[u]
    vx, vy = VERTICES[v]
    a, b = norm7(vx - ux), norm7(vy - uy)
    return (min(a, b), max(a, b))


ORBITS = [(a, b) for a in range(4) for b in range(a, 4)]
OIDX = {o: i for i, o in enumerate(ORBITS)}
DISP_COUNTS = [sum(1 for dx in range(7) for dy in range(7)
                   if (min(norm7(dx), norm7(dy)), max(norm7(dx), norm7(dy))) == o)
               for o in ORBITS]
ORDERED_COUNTS = [N * c for c in DISP_COUNTS]
CLOSED_ORBITS = [OIDX[(0, 0)], OIDX[(0, 1)], OIDX[(1, 1)]]


def _adj():
    A = [[False] * N for _ in range(N)]
    for i, (x1, y1) in enumerate(VERTICES):
        for j, (x2, y2) in enumerate(VERTICES):
            if i != j:
                A[i][j] = max(norm7(x2 - x1), norm7(y2 - y1)) <= 1
    return A


ADJ = _adj()
CLOSED = [[i == j or ADJ[i][j] for j in range(N)] for i in range(N)]


def affine_perm(t):
    sw, s1, s2, c1, c2 = t
    out = []
    for x, y in VERTICES:
        if sw:
            xx, yy = (s1 * y + c1) % 7, (s2 * x + c2) % 7
        else:
            xx, yy = (s1 * x + c1) % 7, (s2 * y + c2) % 7
        out.append(VERT_INDEX[(xx, yy)])
    return tuple(out)


def build_group():
    allaff = [(sw, s1, s2, c1, c2) for sw in (0, 1) for s1 in (1, -1) for s2 in (1, -1)
              for c1 in range(7) for c2 in range(7)]
    gens = [(0, 1, 1, 1, 0), (0, -1, 1, 0, 0), (0, 1, 1, 0, 1), (0, 1, -1, 0, 0), (1, 1, 1, 0, 0)]
    G = [affine_perm(t) for t in gens]
    ident = tuple(range(N))
    seen = {ident}
    frontier = [ident]
    while frontier:
        nxt = []
        for p in frontier:
            for g in G:
                q = tuple(g[p[u]] for u in range(N))
                if q not in seen:
                    seen.add(q)
                    nxt.append(q)
        frontier = nxt
    assert len(seen) == 392
    perm2aff = {affine_perm(t): t for t in allaff}
    assert seen == set(perm2aff)
    return allaff, perm2aff, seen


ALL_AFFINE, PERM2AFF, GROUP_PERMS = build_group()
D4Q_AFF = []
for t in ALL_AFFINE:
    p = affine_perm(t)
    if {p[u] for u in Q0_VERT} == Q0_SET:
        D4Q_AFF.append(t)
D4Q_PERMS = [affine_perm(t) for t in D4Q_AFF]
assert len(D4Q_PERMS) == 8


def build_vpair():
    vpair = np.full((N, N), -1, dtype=np.int32)
    reps = []
    for u in range(N):
        for v in range(N):
            if vpair[u, v] >= 0:
                continue
            oid = len(reps)
            reps.append((u, v))
            for p in D4Q_PERMS:
                vpair[int(p[u]), int(p[v])] = oid
    assert len(reps) == 325
    return vpair, reps


VPAIR, VPAIR_REPS = build_vpair()


# ---- vertex triple orbits (Aut), cyclic orbits, reversal, zero masks ----
def canon_triple(u, v, w):
    ux, uy = VERTICES[u]
    d1 = ((VERTICES[v][0] - ux) % 7, (VERTICES[v][1] - uy) % 7)
    d2 = ((VERTICES[w][0] - ux) % 7, (VERTICES[w][1] - uy) % 7)
    best = None
    for s1 in (1, -1):
        for s2 in (1, -1):
            for sw in (0, 1):
                a = ((d1[0] * s1) % 7, (d1[1] * s2) % 7)
                b = ((d2[0] * s1) % 7, (d2[1] * s2) % 7)
                if sw:
                    a, b = (a[1], a[0]), (b[1], b[0])
                cand = (a, b)
                if best is None or cand < best:
                    best = cand
    return best


def build_triples():
    N3 = N * N * N
    VO_ARR = [0] * N3
    vo_index = {}
    vo_reps = []
    for u in range(N):
        for v in range(N):
            for w in range(N):
                k = canon_triple(u, v, w)
                oid = vo_index.get(k)
                if oid is None:
                    oid = len(vo_reps)
                    vo_index[k] = oid
                    vo_reps.append((u, v, w))
                VO_ARR[(u * N + v) * N + w] = oid
    VO = len(vo_reps)
    SAME_IDX = [0] * N3
    cyc_index = {}
    cyc_reps = []
    for u in range(N):
        for v in range(N):
            for w in range(N):
                ids = (VO_ARR[(u * N + v) * N + w], VO_ARR[(v * N + w) * N + u],
                       VO_ARR[(w * N + u) * N + v])
                key = tuple(sorted(ids))
                cid = cyc_index.get(key)
                if cid is None:
                    cid = len(cyc_reps)
                    cyc_index[key] = cid
                    cyc_reps.append((u, v, w))
                SAME_IDX[(u * N + v) * N + w] = cid
    CY = len(cyc_reps)
    REV_SAME = [SAME_IDX[(w * N + v) * N + u] for (u, v, w) in cyc_reps]
    REV_TWO = [VO_ARR[(v * N + u) * N + w] for (u, v, w) in vo_reps]
    ZERO_TWO = [bool(CLOSED[v][w] or CLOSED[w][u]) for (u, v, w) in vo_reps]
    ZERO_DIST = [bool(CLOSED[u][v] or CLOSED[v][w] or CLOSED[w][u]) for (u, v, w) in cyc_reps]
    assert (VO, CY) == (325, 109)
    return dict(N3=N3, VO_ARR=VO_ARR, vo_reps=vo_reps, SAME_IDX=SAME_IDX, cyc_reps=cyc_reps,
                VO=VO, CY=CY, REV_SAME=REV_SAME, REV_TWO=REV_TWO,
                ZERO_TWO=ZERO_TWO, ZERO_DIST=ZERO_DIST)


TRIPLES = build_triples()


def _rotate_singleton_last(messages, verts):
    for s in range(3):
        if sum(1 for x in messages if x == messages[s]) == 1:
            break
    r = (s - 2) % 3
    return messages[r:] + messages[:r], verts[r:] + verts[:r]


def t_orbit_of(messages, verts):
    tr = TRIPLES
    ms = tuple(messages)
    u, v, w = verts
    if ms[0] == ms[1] == ms[2]:
        return ("same", tr["SAME_IDX"][(u * N + v) * N + w])
    if len(set(ms)) == 2:
        ms2, vs2 = _rotate_singleton_last(list(ms), list(verts))
        o = tr["VO_ARR"][(vs2[0] * N + vs2[1]) * N + vs2[2]]
        if tr["ZERO_TWO"][o]:
            return ("two", None)
        return ("two", o)
    o = tr["SAME_IDX"][(u * N + v) * N + w]
    if tr["ZERO_DIST"][o]:
        return ("dist", None)
    return ("dist", o)


# ---- old parameter allocation: names and dense complex coefficient table ----
def build_old_param(m=M_MSG):
    tr = TRIPLES
    names = []

    def new(name):
        names.append(name)
        return len(names) - 1

    idx_p = new("p")
    idx_a = [new("a_%d" % d) for d in range(10)]
    idx_b = [new("b_%d" % d) for d in range(10)]
    fam_for = {"same": tr["CY"], "two": tr["VO"], "dist": tr["CY"]}
    rev_for = {"same": tr["REV_SAME"], "two": tr["REV_TWO"], "dist": tr["REV_SAME"]}
    zero_for = {"same": [False] * tr["CY"], "two": tr["ZERO_TWO"], "dist": tr["ZERO_DIST"]}
    codes = {}
    for fam in ("same", "two", "dist"):
        norb = fam_for[fam]
        cc = [None] * norb
        rev = rev_for[fam]
        z = zero_for[fam]
        for o in range(norb):
            if z[o]:
                continue
            ro = int(rev[o])
            if ro == o:
                ir = new("T_%s_%d_re" % (fam, o))
                cc[o] = (ir, 1, -1, 0)
            elif o < ro:
                ir = new("T_%s_%d_%d_re" % (fam, o, ro))
                ii = new("T_%s_%d_%d_im" % (fam, o, ro))
                cc[o] = (ir, 1, ii, 1)
                cc[ro] = (ir, 1, ii, -1)
            else:
                assert cc[o] is not None
        codes[fam] = cc
    nold = len(names)
    assert nold == 392, nold
    dense = {}
    for fam, norb in fam_for.items():
        arr = np.zeros((norb, nold), dtype=complex)
        for o in range(norb):
            code = codes[fam][o]
            if code is None:
                continue
            ir, sr, ii, si = code
            arr[o, ir] += sr
            if ii >= 0 and si != 0:
                arr[o, ii] += 1j * si
        dense[fam] = arr
    return dict(names=names, nold=nold, dense=dense, idx_a=idx_a, idx_b=idx_b)


OLD = build_old_param()


def tval(fam, o, xold):
    if o is None:
        return 0.0 + 0.0j
    return complex(np.dot(OLD["dense"][fam][o], xold))


def tau3(messages, verts, xold):
    fam, o = t_orbit_of(messages, verts)
    if o is None:
        return 0.0 + 0.0j
    return tval(fam, o, xold)


# ---- message categories / E,T layout ----
def cat_of(msgs_a, msgs_b):
    if msgs_a == 0 and msgs_b == 0:
        return 0
    if msgs_a == 0 and msgs_b != 0:
        return 1
    if msgs_a != 0 and msgs_b == 0:
        return 2
    if msgs_a != 0 and msgs_b != 0 and msgs_a == msgs_b:
        return 3
    if msgs_a != 0 and msgs_b != 0 and msgs_a != msgs_b:
        return 4
    raise ValueError


CAT_REP_MSG = {0: (0, 0), 1: (0, 1), 2: (1, 0), 3: (1, 1), 4: (1, 2)}


def build_e_t_layout(m=M_MSG):
    nte = 5 * 325
    # hard zero masks on H0 orbit ids o = cat*325 + vpair
    e_hard = np.zeros(nte, dtype=bool)
    t_hard = np.zeros(nte, dtype=bool)
    for cat in range(5):
        mi, mj = CAT_REP_MSG[cat]
        for vp in range(325):
            u, v = VPAIR_REPS[vp]
            o = cat * 325 + vp
            t_hard[o] = bool(mj != 0 and v in Q0_SET)
            e_hard[o] = bool((mi != 0 and u in Q0_SET) or (mj != 0 and v in Q0_SET))
    assert int(t_hard.sum()) == 84 and int(e_hard.sum()) == 162
    # swap map
    swap = np.zeros(nte, dtype=np.int32)
    for cat in range(5):
        mi, mj = CAT_REP_MSG[cat]
        for vp in range(325):
            u, v = VPAIR_REPS[vp]
            cat2 = cat_of(mj, mi)
            vp2 = int(VPAIR[v, u])
            swap[cat * 325 + vp] = cat2 * 325 + vp2
    assert np.all(swap[swap] == np.arange(nte))
    # allocate parameters in the same order as the prior layout
    offX = 392
    offE = 412
    offT = 1875
    nextp = offE
    E_param = {}
    assigned = {}
    for o in range(nte):
        if e_hard[o] or o in assigned:
            continue
        p = int(swap[o])
        assert not e_hard[p]
        if p == o:
            E_param[o] = [(nextp, 1.0)]
            nextp += 1
            assigned[o] = True
        else:
            re = nextp
            im = nextp + 1
            nextp += 2
            E_param[o] = [(re, 1.0), (im, 1.0j)]
            E_param[p] = [(re, 1.0), (im, -1.0j)]
            assigned[o] = True
            assigned[p] = True
    assert nextp == offT, nextp
    T_param = {}
    for o in range(nte):
        if t_hard[o]:
            continue
        re = nextp
        im = nextp + 1
        nextp += 2
        T_param[o] = [(re, 1.0), (im, 1.0j)]
    assert nextp == 4957, nextp
    return dict(nte=nte, e_hard=e_hard, t_hard=t_hard, swap=swap,
                E_param=E_param, T_param=T_param, offX=offX, offE=offE, offT=offT)


ET = build_e_t_layout()

# full site arrays (message-major: site s = msg*N + vertex)
SITE_MSG = np.repeat(np.arange(M_MSG), N)
SITE_VERT = np.tile(np.arange(N), M_MSG)
M_SITES = M_MSG * N
D_WORD = 1 + M_SITES
# category/vpair index for every ordered site pair
_VP_MAT = VPAIR[np.ix_(SITE_VERT, SITE_VERT)]
_CAT_MAT = np.zeros((M_SITES, M_SITES), dtype=np.int8)
for a in range(M_MSG):
    for b in range(M_MSG):
        _CAT_MAT[a * N:(a + 1) * N, b * N:(b + 1) * N] = cat_of(a, b)
ORB_TE = _CAT_MAT.astype(np.int32) * 325 + _VP_MAT.astype(np.int32)
assert ORB_TE.shape == (M_SITES, M_SITES)


def orbit_values(x, layout="E"):
    """Per-orbit complex value for E or T from the 4957 vector x."""
    if layout == "E":
        pm = ET["E_param"]
        off = ET["offE"]
        nte = ET["nte"]
    else:
        pm = ET["T_param"]
        off = ET["offT"]
        nte = ET["nte"]
    vals = np.zeros(nte, dtype=complex)
    for o, plist in pm.items():
        v = 0j
        for pidx, coef in plist:
            v += coef * x[pidx]
        vals[o] = v
    return vals


def old_functionals(xold):
    """Recompute cH2,cHA,cA2,cH2A and relative site vectors from definitions."""
    m = M_MSG
    counts = DISP_COUNTS
    a = np.array([xold[1 + d] for d in range(10)], dtype=complex)
    cH2 = N * np.dot(counts, a)
    cHA = 4.0 * np.dot(counts, a)
    cA2 = 0j
    for ui in Q0_VERT:
        for vi in Q0_VERT:
            d = OIDX[vdiff(ui, vi)]
            cA2 += a[d]
    v0 = VERT_INDEX[(0, 0)]
    cH2A = 0j
    for u in range(N):
        for up in range(N):
            cH2A += tau3((0, 0, 0), (u, up, v0), xold)
    out = {"cH2": cH2, "cHA": cHA, "cA2": cA2, "cH2A": cH2A}
    for key in ("cHA1_rel", "cAH1_rel", "cAA1_rel"):
        out[key] = np.zeros((2, N), dtype=complex)
    for cat, j in ((0, 0), (1, 1)):
        for v in range(N):
            sAA = 0j
            for u in Q0_VERT:
                for up in Q0_VERT:
                    sAA += tau3((0, 0, j), (u, up, v), xold)
            out["cAA1_rel"][cat, v] = sAA
            sHA = 0j
            sAH = 0j
            for p in range(N):
                for u in Q0_VERT:
                    sHA += tau3((0, 0, j), (p, u, v), xold)
                for u0 in Q0_VERT:
                    sAH += tau3((j, 0, 0), (v, p, u0), xold)
            out["cHA1_rel"][cat, v] = sHA
            out["cAH1_rel"][cat, v] = sAH
    return out


def build_full_KV(x):
    """Direct 1080x1080 complex Hermitian K_V(x) from the definitions."""
    m = M_MSG
    xold = x[:392]
    f = old_functionals(xold)
    xX = x[392:412]
    # X orbit index: OIDX[vdiff] + 10 if same message
    dmat = np.zeros((N, N), dtype=np.int32)
    for u in range(N):
        for v in range(N):
            dmat[u, v] = OIDX[vdiff(u, v)]
    X_orb = dmat[np.ix_(SITE_VERT, SITE_VERT)].astype(np.int32)
    same_msg = SITE_MSG[:, None] == SITE_MSG[None, :]
    X_orb = X_orb + np.where(same_msg, 10, 0).astype(np.int32)
    Xmat = np.array(xX, dtype=complex)[X_orb]
    tv = orbit_values(x, "T")
    ev = orbit_values(x, "E")
    cT = _CAT_MAT.astype(np.int32)
    id0 = 0 * 325 + _VP_MAT
    id1 = 1 * 325 + _VP_MAT
    id2 = 2 * 325 + _VP_MAT
    id3 = 3 * 325 + _VP_MAT
    id4 = 4 * 325 + _VP_MAT
    T_V = np.where(same_msg, tv[id0] + (m - 1) * tv[id3],
                   tv[id1] + tv[id2] + (m - 2) * tv[id4])
    E_V = np.where(same_msg, ev[id0] + (m - 1) * ev[id3],
                   ev[id1] + ev[id2] + (m - 2) * ev[id4])
    D = D_WORD
    HH = np.zeros((D, D), dtype=complex)
    HA = np.zeros((D, D), dtype=complex)
    AA = np.zeros((D, D), dtype=complex)
    HH[0, 0] = f["cH2"]
    HH[0, 1:] = f["cH2A"]
    HH[1:, 0] = np.conj(f["cH2A"])
    HH[1:, 1:] = Xmat
    vs = SITE_VERT
    HA[0, 0] = m * f["cHA"]
    cHA1_v = (f["cHA1_rel"][0] + (m - 1) * f["cHA1_rel"][1])[vs]
    cAH1_v = (f["cAH1_rel"][0] + (m - 1) * f["cAH1_rel"][1])[vs]
    cAA1_v = (f["cAA1_rel"][0] + (m - 1) * f["cAA1_rel"][1])[vs]
    HA[0, 1:] = cHA1_v
    HA[1:, 0] = cAH1_v
    HA[1:, 1:] = T_V
    AA[0, 0] = m * f["cA2"]
    AA[0, 1:] = cAA1_v
    AA[1:, 0] = np.conj(cAA1_v)
    AA[1:, 1:] = E_V
    K = np.block([[HH, HA], [HA.conj().T, AA]])
    return K, {"HH": HH, "HA": HA, "AA": AA}


def build_full_K0(x):
    """Direct 1080x1080 K_0(x) (prior block) from definitions for cross-check."""
    m = M_MSG
    xold = x[:392]
    f = old_functionals(xold)
    xX = x[392:412]
    dmat = np.zeros((N, N), dtype=np.int32)
    for u in range(N):
        for v in range(N):
            dmat[u, v] = OIDX[vdiff(u, v)]
    X_orb = dmat[np.ix_(SITE_VERT, SITE_VERT)].astype(np.int32)
    same_msg = SITE_MSG[:, None] == SITE_MSG[None, :]
    X_orb = X_orb + np.where(same_msg, 10, 0).astype(np.int32)
    Xmat = np.array(xX, dtype=complex)[X_orb]
    tv = orbit_values(x, "T")
    ev = orbit_values(x, "E")
    Tmat = tv[ORB_TE]
    Emat = ev[ORB_TE]
    vs = SITE_VERT
    cat_site = np.where(SITE_MSG == 0, 0, 1)
    D = D_WORD
    HH = np.zeros((D, D), dtype=complex)
    HA = np.zeros((D, D), dtype=complex)
    AA = np.zeros((D, D), dtype=complex)
    HH[0, 0] = f["cH2"]
    HH[0, 1:] = f["cH2A"]
    HH[1:, 0] = np.conj(f["cH2A"])
    HH[1:, 1:] = Xmat
    HA[0, 0] = f["cHA"]
    HA[0, 1:] = f["cHA1_rel"][cat_site, vs]
    HA[1:, 0] = f["cAH1_rel"][cat_site, vs]
    HA[1:, 1:] = Tmat
    AA[0, 0] = f["cA2"]
    AA[0, 1:] = f["cAA1_rel"][cat_site, vs]
    AA[1:, 0] = np.conj(f["cAA1_rel"][cat_site, vs])
    AA[1:, 1:] = Emat
    K = np.block([[HH, HA], [HA.conj().T, AA]])
    return K



# ---- exported-block decoding ----
def svec_row_map(nreal):
    """row-major upper-triangle map: list of (i,j) in row order."""
    pairs = []
    for i in range(nreal):
        for j in range(i, nreal):
            pairs.append((i, j))
    return pairs


def svec_to_real_symmetric(v, nreal):
    M = np.zeros((nreal, nreal), dtype=float)
    r = 0
    for i in range(nreal):
        for j in range(i, nreal):
            val = v[r]
            if i != j:
                val = val / np.sqrt(2.0)
            M[i, j] = val
            M[j, i] = val
            r += 1
    return M


def realified_to_complex(M):
    """Inverse of [[Re,-Im],[Im,Re]]."""
    nreal = M.shape[0]
    nc = nreal // 2
    C = M[:nc, :nc] + 1j * M[nc:, :nc]
    return C
