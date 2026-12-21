"""rho2_build.py -- build the translation-Fourier Lasserre-2 SDP for Q_H.

Returns the cvxpy variable x (55 orbit moments), the list of PSD constraints
(blocks), and metadata; used by 02_rho2_q.py and 03_rho2_dual_cert.py.
"""
import itertools
import math

import cvxpy as cp
import numpy as np

import qlib

P = 7
DIFFS = list(itertools.product(range(P), repeat=2))


def build_problem():
    verts, A, S = qlib.build_Q()
    idx = {v: i for i, v in enumerate(verts)}
    orbit_id, reps, by_k = qlib.independent_sets_by_k(A, 4, verts)
    id_to_rep = {}
    for canon, rep in reps.items():
        id_to_rep[orbit_id[canon]] = tuple(rep)
    oid_size = {oid: len(rep) for oid, rep in id_to_rep.items()}
    var_ids = sorted(id_to_rep)
    vid_of_oid = {oid: i for i, oid in enumerate(var_ids)}
    nvar = len(var_ids)
    single_orbit = [oid for oid in var_ids if oid_size[oid] == 1][0]
    pair_orbits = [oid for oid in var_ids if oid_size[oid] == 2]
    regular_orbits = [single_orbit] + pair_orbits
    rep_basis = [id_to_rep[oid] for oid in regular_orbits]
    trans = []
    for rep in rep_basis:
        row = []
        for t in DIFFS:
            row.append(tuple(sorted(idx[((verts[u][0] + t[0]) % P, (verts[u][1] + t[1]) % P)] for u in rep)))
        trans.append(row)

    def union_value(rep_j, translated_k):
        U = tuple(sorted(set(rep_j) | set(translated_k)))
        if len(U) == 0:
            return ("const", None)
        for a in range(len(U)):
            for b in range(a + 1, len(U)):
                if A[U[a], U[b]]:
                    return None
        Uc = tuple(verts[i] for i in U)
        canon = qlib.canon_translate_coords(Uc)
        return ("var", vid_of_oid[orbit_id[canon]])

    val_reg = [[[None for _ in range(49)] for _ in range(len(rep_basis))] for _ in range(len(rep_basis))]
    for j, rj in enumerate(rep_basis):
        for k in range(len(rep_basis)):
            tk = trans[k]
            for tid in range(49):
                val_reg[j][k][tid] = union_value(rj, tk[tid])

    def add_char_block(a_vec, use_empty):
        d = 13 if use_empty else 12
        Bc = np.zeros((d, d), dtype=complex)
        Bcoef = {}
        chis = np.array([np.exp(2j * math.pi * (a_vec[0] * t[0] + a_vec[1] * t[1]) / P) for t in DIFFS])
        off = 1 if use_empty else 0
        for j in range(12):
            for k in range(12):
                for tid in range(49):
                    val = val_reg[j][k][tid]
                    if val is None:
                        continue
                    c = chis[tid]
                    jj = j + off; kk = k + off
                    if val[0] == "const":
                        Bc[jj, kk] += c
                    else:
                        v = val[1]
                        if v not in Bcoef:
                            Bcoef[v] = np.zeros((d, d), dtype=complex)
                        Bcoef[v][jj, kk] += c
        if use_empty:
            Bc[0, 0] = 1.0
            for j in range(12):
                v = vid_of_oid[regular_orbits[j]]
                if v not in Bcoef:
                    Bcoef[v] = np.zeros((d, d), dtype=complex)
                Bcoef[v][0, j + 1] += 7.0
                Bcoef[v][j + 1, 0] += 7.0
        return Bc, Bcoef

    blocks = []  # (d, const_real, {v: coeff_real})
    B0, B0coef = add_char_block((0, 0), use_empty=True)
    R0 = np.real(B0); R0 = (R0 + R0.T) / 2
    coef0 = {}
    for v, M in B0coef.items():
        Rm = np.real(M); coef0[v] = (Rm + Rm.T) / 2
    blocks.append((13, R0, coef0))
    pair_reps = []
    seen = set()
    for a in DIFFS:
        if a == (0, 0) or a in seen:
            continue
        neg = ((-a[0]) % P, (-a[1]) % P)
        seen.add(a); seen.add(neg); pair_reps.append(a)
    assert len(pair_reps) == 24
    for a in pair_reps:
        Ba, Bacoef = add_char_block(a, use_empty=False)
        U = np.real(Ba); V = np.imag(Ba)
        d = 12
        Rc = np.zeros((2 * d, 2 * d))
        Rc[:d, :d] = U; Rc[:d, d:] = -V; Rc[d:, :d] = V; Rc[d:, d:] = U
        Rc = (Rc + Rc.T) / 2
        coefd = {}
        for v, M in Bacoef.items():
            Uv = np.real(M); Vv = np.imag(M)
            Rm = np.zeros((2 * d, 2 * d))
            Rm[:d, :d] = Uv; Rm[:d, d:] = -Vv; Rm[d:, :d] = Vv; Rm[d:, d:] = Uv
            coefd[v] = (Rm + Rm.T) / 2
        blocks.append((24, Rc, coefd))
    x = cp.Variable(nvar)
    exprs = []
    cons = []
    for d, Rc, coefd in blocks:
        expr = cp.Constant(Rc)
        for v, C in coefd.items():
            expr = expr + C * x[v]
        exprs.append(expr)
        cons.append(expr >> 0)
    single_vid = vid_of_oid[single_orbit]
    objective = cp.Maximize(49 * x[single_vid])
    meta = {
        "verts": verts, "A": A, "orbit_id": orbit_id, "id_to_rep": id_to_rep,
        "oid_size": oid_size, "var_ids": var_ids, "vid_of_oid": vid_of_oid,
        "nvar": nvar, "counts": {k: sum(1 for oid in oid_size if oid_size[oid] == k) for k in range(1, 5)},
        "blocks_meta": [(d, len(coefd)) for d, Rc, coefd in blocks],
        "blocks": blocks, "single_vid": single_vid, "x": x, "cons": cons,
        "objective": objective, "exprs": exprs,
    }
    return meta
