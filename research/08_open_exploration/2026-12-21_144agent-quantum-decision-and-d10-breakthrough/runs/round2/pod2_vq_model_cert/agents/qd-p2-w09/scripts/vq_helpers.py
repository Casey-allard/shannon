#!/usr/bin/env python3
"""General-m helpers for the V_Q Gram-localizer small-m calibration.

Read-only imports: prior w06 clique_localizers.py and old NPA2 definitions.
Adds generalized orbit enumeration (m=2 has only 4 relative message-pair
categories) and generalized old functional builders.
"""
from __future__ import annotations
import sys
from pathlib import Path
import numpy as np

ROOT = Path("/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon")
CLP = ROOT / "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round1/pod4_quantum_alpha/upper/agents/lq-p4u-w06"
if str(CLP) not in sys.path:
    sys.path.insert(0, str(CLP))
import clique_localizers as CL


def build_orbits_general(m):
    """Same as CL.build_orbits but supports m=2 (categories 0..3 only)."""
    N = 49
    msg = np.repeat(np.arange(m), N)
    vert = np.tile(np.arange(N), m)
    VERTICES = CL.VERTICES
    xs = np.array([VERTICES[u][0] for u in range(N)], dtype=int)
    ys = np.array([VERTICES[u][1] for u in range(N)], dtype=int)
    dxv = (xs[None, :] - xs[:, None]) % 7
    dyv = (ys[None, :] - ys[:, None]) % 7
    adx = np.minimum(dxv, (-dxv) % 7)
    ady = np.minimum(dyv, (-dyv) % 7)
    a = np.minimum(adx, ady)
    b = np.maximum(adx, ady)
    perms = [p for (_, _, p) in CL.D4Q_ELEMS]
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
    M = m * N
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
    orbX_key = []
    for k in uk:
        orbX_key.append((int(k // 100), int((k % 100) // 10), int(k % 10)))
    comb = cat.astype(np.int32) * 325 + vpair[np.ix_(vert, vert)].astype(np.int32)
    u2, inv2 = np.unique(comb.ravel(), return_inverse=True)
    orbTE = inv2.reshape(M, M).astype(np.int32)
    nte = len(u2)
    expected = 5 * 325 if m >= 3 else 4 * 325
    assert nte == expected, (m, nte, expected)
    assert np.array_equal(u2, np.arange(nte)), "orbTE ids must equal cat*325+vp"
    flat = orbTE.ravel()
    order = np.argsort(flat, kind="stable")
    starts = np.searchsorted(flat[order], np.arange(nte))
    rep_idx = order[starts]
    rep_s = (rep_idx // M).astype(int)
    rep_t = (rep_idx % M).astype(int)
    IN_Q = CL.IN_Q
    t_zero_pair = (msg[None, :] != 0) & IN_Q[vert][None, :]
    e_zero_pair = ((msg[:, None] != 0) & IN_Q[vert][:, None]) | (
        (msg[None, :] != 0) & IN_Q[vert][None, :]
    )
    t_zero = np.array([bool(t_zero_pair[0, rep_t[o]]) for o in range(nte)])
    e_zero = np.array([bool(e_zero_pair[rep_s[o], rep_t[o]]) for o in range(nte)])
    swap = np.array([int(orbTE[rep_t[o], rep_s[o]]) for o in range(nte)], dtype=np.int32)
    assert np.all(swap[swap] == np.arange(nte))
    counts = np.bincount(flat, minlength=nte)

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

    return {
        "m": m, "M": M, "msg": msg, "vert": vert,
        "orbX": orbX, "orbX_key": orbX_key, "orbTE": orbTE, "nte": nte,
        "rep_s": rep_s, "rep_t": rep_t, "t_zero": t_zero, "e_zero": e_zero,
        "swap": swap, "counts": counts,
        "pairX": pair_list(orbX, 20), "pairTE": pair_list(orbTE, nte),
        "vpair": vpair,
    }


def build_old_functionals_general(m, layout, orb):
    """CL.build_old_functionals with the m=2 message-index-2 sanity check skipped."""
    N = 49
    par = layout["par_old"]
    nold = layout["nold"]
    idx_a = par["idx_a"]
    counts = np.asarray(CL.OLD.ORBIT_COUNTS, dtype=float)
    tval = CL.OLD.tval_dense
    v0 = CL.VERT_INDEX[(0, 0)]
    cH2 = np.zeros(nold, dtype=complex)
    for d in range(CL.OLD.N_ORBITS):
        cH2[idx_a[d]] += N * counts[d]
    cHA = np.zeros(nold, dtype=complex)
    for d in range(CL.OLD.N_ORBITS):
        cHA[idx_a[d]] += 4.0 * counts[d]
    cA2 = np.zeros(nold, dtype=complex)
    for ui in CL.QIDX:
        for vi in CL.QIDX:
            dx = (CL.VERTICES[vi][0] - CL.VERTICES[ui][0]) % 7
            dy = (CL.VERTICES[vi][1] - CL.VERTICES[ui][1]) % 7
            d = CL.OLD.OIDX[CL.OLD.vertex_orbit(dx, dy)]
            cA2[idx_a[d]] += 1.0
    cH2A = np.zeros(nold, dtype=complex)
    for u in range(N):
        for up in range(N):
            cH2A += tval((0, 0, 0), (u, up, v0), par)
    cAA1_rel = np.zeros((2, N, nold), dtype=complex)
    for catj, j in ((0, 0), (1, 1)):
        for v in range(N):
            s = np.zeros(nold, dtype=complex)
            for u in CL.QIDX:
                for up in CL.QIDX:
                    s += tval((0, 0, j), (u, up, v), par)
            cAA1_rel[catj, v] = s
    cHA1_rel = np.zeros((2, N, nold), dtype=complex)
    for catj, j in ((0, 0), (1, 1)):
        for v in range(N):
            s = np.zeros(nold, dtype=complex)
            for p in range(N):
                for u in CL.QIDX:
                    s += tval((0, 0, j), (p, u, v), par)
            cHA1_rel[catj, v] = s
    cAH1_rel = np.zeros((2, N, nold), dtype=complex)
    for catj, j in ((0, 0), (1, 1)):
        for v in range(N):
            s = np.zeros(nold, dtype=complex)
            for p in range(N):
                for u0 in CL.QIDX:
                    s += tval((j, 0, 0), (v, p, u0), par)
            cAH1_rel[catj, v] = s
    cat_indep_err = 0.0
    if m >= 3:
        s_alt = np.zeros(nold, dtype=complex)
        for p in range(N):
            for u in CL.QIDX:
                s_alt += tval((0, 0, 2), (p, u, 0), par)
        cat_indep_err = float(np.max(np.abs(s_alt - cHA1_rel[1, 0])))
    M = m * N
    msg = orb["msg"]
    vert = orb["vert"]
    cat_of_site = np.where(msg == 0, 0, 1)
    return {
        "cH2": cH2, "cHA": cHA, "cA2": cA2, "cH2A": cH2A,
        "cAA1_rel": cAA1_rel, "cHA1_rel": cHA1_rel, "cAH1_rel": cAH1_rel,
        "cAA1_site": cAA1_rel[cat_of_site, vert],
        "cHA1_site": cHA1_rel[cat_of_site, vert],
        "cAH1_site": cAH1_rel[cat_of_site, vert],
        "cat_independence_err": cat_indep_err,
    }


def build_feasible_x(m, layout, orb, code_verts):
    """Symmetrized degree<=4 moment vector x of a deterministic classical code.

    Protocol: H=1 (d=1), A_i^{v_i}=1 at the code vertex v_i (pairwise
    non-confusable, v_0 in Q0), all other A_i^u=0.  Returns x in the symmetric
    parameter space of layout(m), with old moments averaged over S_m x Aut and
    T/E moments averaged over H0 = S_{m-1} x D4(Q0).
    """
    OLD = CL.OLD
    N = 49
    verts = [CL.VERT_INDEX[v] for v in code_verts]
    assert len(verts) == m and len(set(verts)) == m
    # verify pairwise non-confusable (code validity)
    for i in range(m):
        for j in range(m):
            if i == j:
                continue
            ui, uj = CL.VERTICES[verts[i]], CL.VERTICES[verts[j]]
            dx = min((ui[0] - uj[0]) % 7, (uj[0] - ui[0]) % 7)
            dy = min((ui[1] - uj[1]) % 7, (uj[1] - ui[1]) % 7)
            assert max(dx, dy) >= 2, ("confusable support vertices", ui, uj)

    par = layout["par_old"]
    npar = layout["npar"]
    x = np.zeros(npar, dtype=float)
    norbv = OLD.N_ORBITS
    x[par["idx_p"]] = 1.0 / N

    # ---- degree-2: a_d (same message) and b_d (different message) ----
    a_vals = np.zeros(norbv)
    d0 = OLD.OIDX[OLD.vertex_orbit(0, 0)]
    # average over m*N ordered same-message site pairs with difference orbit d0
    N_d = N * np.asarray(OLD.ORBIT_COUNTS, dtype=float)  # ordered vertex pairs per orbit
    a_vals[d0] = 1.0 / N_d[d0]  # m support pairs / (m*N_d0)
    b_counts = np.zeros(norbv)
    for i in range(m):
        for j in range(m):
            if i == j:
                continue
            dx = (CL.VERTICES[verts[j]][0] - CL.VERTICES[verts[i]][0]) % 7
            dy = (CL.VERTICES[verts[j]][1] - CL.VERTICES[verts[i]][1]) % 7
            d = OLD.OIDX[OLD.vertex_orbit(dx, dy)]
            b_counts[d] += 1.0
    b_vals = b_counts / (m * (m - 1) * N_d)
    for d in range(norbv):
        x[par["idx_a"][d]] = a_vals[d]
        x[par["idx_b"][d]] = b_vals[d]

    # ---- old degree-3 moments (families same/two/dist) ----
    SAME_IDX = OLD.SAME_IDX
    VO_ARR = OLD.VO_ARR
    count_same = np.bincount(SAME_IDX.ravel(), minlength=OLD.CY).astype(float)
    count_vo = np.bincount(VO_ARR.ravel(), minlength=OLD.VO).astype(float)
    num = {
        "same": np.zeros(OLD.CY),
        "two": np.zeros(OLD.VO),
        "dist": np.zeros(OLD.CY),
    }
    n_none = 0
    for i in range(m):
        for j in range(m):
            for k in range(m):
                fam, o = OLD.t_orbit_of((i, j, k), (verts[i], verts[j], verts[k]))
                if o is None:
                    n_none += 1
                else:
                    num[fam][int(o)] += 1.0
    avg3 = {}
    avg3["same"] = num["same"] / (m * count_same)
    if m >= 2:
        avg3["two"] = num["two"] / (3.0 * m * (m - 1) * count_vo)
    if m >= 3:
        avg3["dist"] = num["dist"] / (m * (m - 1) * (m - 2) * count_same)
    for fam in OLD.FAMILIES:
        info = par["info"][fam]
        if not info["active"]:
            continue
        codes = par["tcode"][fam]
        for o in range(info["norb"]):
            code = codes[o]
            if code is None:
                continue
            ir, sr, ii, si = code
            val = avg3[fam][o]
            if si > 0:
                x[ir] = val.real / sr
                x[ii] = val.imag / si
            elif si == 0:
                x[ir] = val.real / sr
            # si<0 assigned from its conjugate partner
    # ---- X (20 real orbits): same/different message x vertex orbit ----
    offX = layout["offset_X"]
    for o, (same_flag, av, bv) in enumerate(orb["orbX_key"]):
        d = OLD.OIDX[(av, bv)]
        x[offX + o] = a_vals[d] if same_flag else b_vals[d]

    # ---- T,E moments relative to fixed message0 / clique Q0 ----
    q0set = set(CL.QIDX)
    B0 = 1.0 if verts[0] in q0set else 0.0
    numTE = np.zeros(orb["nte"], dtype=float)
    for ms in range(m):
        for mt in range(m):
            sidx = ms * N + verts[ms]
            tidx = mt * N + verts[mt]
            o = int(orb["orbTE"][sidx, tidx])
            numTE[o] += B0
    countsTE = np.asarray(orb["counts"], dtype=float)
    avgTE = numTE / np.maximum(countsTE, 1.0)
    # T params: each active orbit has real+imag coordinate
    for o, plist in layout["T_param"].items():
        assert len(plist) == 2
        x[plist[0][0]] = avgTE[o].real
        x[plist[1][0]] = avgTE[o].imag
    # E params: Hermiticity-paired orbits
    assignedE = set()
    for o, plist in layout["E_param"].items():
        if o in assignedE:
            continue
        if len(plist) == 1:
            x[plist[0][0]] = avgTE[o].real
            assignedE.add(o)
        else:
            re_idx = plist[0][0]
            im_idx = plist[1][0]
            coef_im = plist[1][1]
            sign = 1.0 if coef_im.imag > 0 else -1.0
            v = avgTE[o]
            x[re_idx] = v.real
            x[im_idx] = sign * v.imag
            assignedE.add(o)
            # mark partner assigned so it is checked, not overwritten
            p = int(orb["swap"][o])
            x[par["idx_p"]] = x[par["idx_p"]]  # no-op
            if p != o:
                assignedE.add(p)
    # verify all T/E orbit values reproduced by x
    max_terr = 0.0
    for o, plist in layout["T_param"].items():
        val = sum(coef * x[pidx] for pidx, coef in plist)
        max_terr = max(max_terr, abs(val - avgTE[o]))
    for o, plist in layout["E_param"].items():
        val = sum(coef * x[pidx] for pidx, coef in plist)
        max_terr = max(max_terr, abs(val - avgTE[o]))
    return {
        "x": x,
        "b_vals": b_vals,
        "a_vals": a_vals,
        "avgTE": avgTE,
        "max_TE_reproduction_err": float(max_terr),
        "n_triples_zero_orbit": int(n_none),
        "B0": B0,
        "code_vertices": [tuple(v) for v in code_verts],
    }
