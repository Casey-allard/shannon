#!/usr/bin/env python3
"""Level-2 Lasserre (degree-4 SOS) bound rho_2 for finite graphs.

Moment matrix basis: independent subsets S of V(G) with |S| <= 2 (including empty).
Variables: mu_U for independent U with 1 <= |U| <= 4 (mu_empty = 1);
entries M_{S,T} = mu_{S union T} (0 if S union T contains an edge), M >= 0;
objective rho_2(G) = max sum_v mu_{v}.

Variants:
  plain   : no explicit nonnegativity of mu (exact assignment definition).
  signed  : mu_S >= 0 for |S| <= 2 (Stage-41 "Las_2^signed" convention).
  pos     : mu_S >= 0 for all |S| <= 4 (Stage-41 "Las_2^+" convention).

Two implementations:
  rho2_dense(A, ...)        -- direct SDP for small graphs.
  rho2_cycle_power(p,d,...) -- symmetry-reduced exact SDP for G=C_p^{boxtimes d}:
                                average mu over Aut(G) containing T=(Z_p)^d and
                                H=(sign changes) semidirect coordinate perms;
                                block-diagonalize the T-invariant moment matrix
                                by Fourier characters; realify each Hermitian block.
"""
import itertools
import time
import warnings
import numpy as np
import cvxpy as cp
from scipy.optimize import milp, LinearConstraint, Bounds
import scipy.sparse as sp


# --------------------------------------------------------------------------
# graphs
# --------------------------------------------------------------------------
def cycle_adj(n):
    A = np.zeros((n, n), dtype=int)
    for i in range(n):
        A[i, (i + 1) % n] = 1
        A[i, (i - 1) % n] = 1
    return A


def path_adj(n):
    A = np.zeros((n, n), dtype=int)
    for i in range(n - 1):
        A[i, i + 1] = A[i + 1, i] = 1
    return A


def complete_adj(n):
    A = np.ones((n, n), dtype=int)
    np.fill_diagonal(A, 0)
    return A


def complement_adj(A):
    n = A.shape[0]
    C = 1 - A.astype(int) - np.eye(n, dtype=int)
    return (C > 0).astype(int)


def strong_adj(A, B):
    n, m = A.shape[0], B.shape[0]
    P = np.kron(A + np.eye(n, dtype=int), B + np.eye(m, dtype=int))
    np.fill_diagonal(P, 0)
    return (P > 0).astype(int)


def strong_power(A, d):
    out = A.copy()
    for _ in range(d - 1):
        out = strong_adj(out, A)
    return out


def cycle_power_adj(p, d):
    return strong_power(cycle_adj(p), d)


# --------------------------------------------------------------------------
# independent sets / alpha
# --------------------------------------------------------------------------
def independent_subsets(adj, maxsize):
    n = adj.shape[0]
    masks = []
    for i in range(n):
        m = 0
        for j in range(n):
            if adj[i, j]:
                m |= 1 << j
        masks.append(m)
    out = {0: [()]}
    cur = [(i,) for i in range(n)]
    out[1] = cur
    for sz in range(2, maxsize + 1):
        nxt = []
        for S in out[sz - 1]:
            last = S[-1]
            # candidates > last, nonadjacent to all in S
            m = ((1 << n) - 1) & ~((1 << (last + 1)) - 1)
            for v in S:
                m &= ~masks[v]
            while m:
                lb = m & -m
                w = lb.bit_length() - 1
                m -= lb
                nxt.append(S + (w,))
        out[sz] = nxt
    return out


def exact_alpha_milp(adj, time_limit=120):
    n = adj.shape[0]
    rows, cols = [], []
    r = 0
    for i in range(n):
        for j in range(i + 1, n):
            if adj[i, j]:
                rows += [r, r]
                cols += [i, j]
                r += 1
    if r == 0:
        return n, list(range(n))
    A = sp.csr_matrix((np.ones(len(rows)), (rows, cols)), shape=(r, n))
    res = milp(c=-np.ones(n), constraints=LinearConstraint(A, -np.inf * np.ones(r), np.ones(r)),
               integrality=np.ones(n), bounds=Bounds(np.zeros(n), np.ones(n)),
               options={'time_limit': time_limit})
    if res.x is None:
        return None, None
    val = int(round(-res.fun))
    chosen = [i for i in range(n) if res.x[i] > 0.5]
    return val, chosen


# --------------------------------------------------------------------------
# dense SDP
# --------------------------------------------------------------------------
def rho2_dense(adj, variant='plain', solver='CLARABEL'):
    n = adj.shape[0]
    sets_up_to_4 = independent_subsets(adj, 4)
    sets_le2 = independent_subsets(adj, 2)
    basis = sets_le2[0] + sets_le2[1] + sets_le2[2]
    B = len(basis)
    var = {}
    for k in range(1, 5):
        for U in sets_up_to_4[k]:
            var[U] = cp.Variable()
    M = cp.Variable((B, B), symmetric=True)
    cons = [M >> 0]
    indep2 = set(sets_le2[2])
    # union independent lookup by tuple membership
    indep_all = set()
    for k in range(1, 5):
        for U in sets_up_to_4[k]:
            indep_all.add(U)
    const = set()
    cache = {}

    def mu_of(U):
        U = tuple(sorted(U))
        if len(U) == 0:
            return 1.0
        if U in indep_all:
            return var[U]
        return 0.0
    for a in range(B):
        S = basis[a]
        for b in range(a, B):
            T = basis[b]
            U = tuple(sorted(set(S) | set(T)))
            cons.append(M[a, b] == mu_of(U))
    if variant == 'signed':
        for k in (1, 2):
            for U in sets_up_to_4[k]:
                cons.append(var[U] >= 0)
    elif variant == 'pos':
        for k in range(1, 5):
            for U in sets_up_to_4[k]:
                cons.append(var[U] >= 0)
    elif variant != 'plain':
        raise ValueError(variant)
    obj = cp.Maximize(sum(var[(i,)] for i in range(n)))
    prob = cp.Problem(obj, cons)
    t0 = time.time()
    kw = {}
    if solver == 'CLARABEL':
        kw = dict(tol_gap_abs=1e-9, tol_gap_rel=1e-9, tol_feas=1e-9)
    elif solver == 'SCS':
        kw = dict(eps=1e-8, max_iters=200000)
    with warnings.catch_warnings():
        warnings.simplefilter('ignore')
        prob.solve(solver=getattr(cp, solver), **kw)
    return dict(value=None if prob.value is None else float(prob.value),
                status=str(prob.status), solver=solver,
                seconds=round(time.time() - t0, 3),
                n=n, basis=B, n_mu_vars=len(var), variant=variant,
                n_indep=[len(sets_up_to_4[k]) for k in range(5)])


# --------------------------------------------------------------------------
# symmetry-reduced SDP for C_p^{boxtimes d}
# --------------------------------------------------------------------------
def _add(t1, t2, p):
    return tuple((a + b) % p for a, b in zip(t1, t2))


def _sub(t1, t2, p):
    return tuple((a - b) % p for a, b in zip(t1, t2))


def _neg(t, p):
    return tuple((-a) % p for a in t)


def _h_elems(d):
    """H = (sign changes) x coordinate permutations."""
    out = []
    for signs in itertools.product((1, -1), repeat=d):
        for perm in itertools.permutations(range(d)):
            out.append((signs, perm))
    return out


def _apply_h_to_point(v, elem, p):
    signs, perm = elem
    # permute then sign
    return tuple((signs[j] * v[perm[j]]) % p for j in range(len(v)))


def _t_rep(U, p):
    """canonical representative of a nonempty subset under translations Z_p^d."""
    if not U:
        return U
    best = None
    for u in U:
        trans = tuple(sorted(tuple((a - b) % p for a, b in zip(v, u)) for v in U))
        if best is None or trans < best:
            best = trans
    return best


def _g_rep(U, p, h_elems):
    """canonical representative under G = T semidirect H."""
    best = None
    for signs_perm in h_elems:
        HU = tuple(sorted(_apply_h_to_point(v, signs_perm, p) for v in U))
        tr = _t_rep(HU, p)
        if best is None or tr < best:
            best = tr
    return best


def rho2_cycle_power(p, d, variant='plain', solver='CLARABEL', verbose=False):
    t0 = time.time()
    P = p ** d
    # vertices and adjacency
    verts = list(itertools.product(range(p), repeat=d))
    vid = {v: i for i, v in enumerate(verts)}
    A = cycle_power_adj(p, d)
    # independent subsets <=4
    indep = independent_subsets(A, 4)
    # group H
    h_elems = _h_elems(d)
    # T elements
    T_elems = list(itertools.product(range(p), repeat=d))
    # G orbits of independent subsets size 1..4
    orbit_id = {}
    orbit_size = []
    orbit_count_single = []
    for k in range(1, 5):
        for Ui in indep[k]:
            U = tuple(verts[i] for i in Ui)  # tuple of coordinate tuples
            # canonical G rep (as sorted tuple of vertex tuples)
            rep = _g_rep(U, p, h_elems)
            if rep not in orbit_id:
                orbit_id[rep] = len(orbit_size)
                orbit_size.append(k)
                orbit_count_single.append(0)
            if k == 1:
                orbit_count_single[orbit_id[rep]] += 1
    n_orb_vars = len(orbit_size)
    # basis:
    nonempty_basis = [tuple(verts[i] for i in S) for S in indep[1] + indep[2]]
    # T-orbits of nonempty basis
    basis_orbit_reps = []
    basis_orbit_map = {}  # S (vertex tuple sorted) -> (orbit_idx, shift t)
    seen = {}
    for S in nonempty_basis:
        key = tuple(sorted(S))
        if key in seen:
            continue
        orb_idx = len(basis_orbit_reps)
        # use canonical T-rep as representative
        repT = _t_rep(key, p)
        basis_orbit_reps.append(repT)
        # fill translations
        for t in T_elems:
            St = tuple(sorted(_add(v, t, p) for v in repT))
            seen[St] = (orb_idx, t)
    n_basis_orbits = len(basis_orbit_reps)
    # assert all nonempty basis covered
    for S in nonempty_basis:
        key = tuple(sorted(S))
        if key not in seen:
            raise RuntimeError('basis orbit fill incomplete')
    # canonical G orbit id for any independent vertex-subset
    def orb_of_union(Uverts):
        # Uverts: tuple of coordinate tuples, independent nonempty size<=4
        U = tuple(sorted(Uverts))
        rep = _g_rep(U, p, h_elems)
        return orbit_id[rep]

    # precompute for each pair of basis orbit reps (a,b): list of (s, orb_idx or -1)
    # M_{rep_a, rep_b + s}
    pair_orbits = [[None] * n_basis_orbits for _ in range(n_basis_orbits)]
    for a in range(n_basis_orbits):
        ra = basis_orbit_reps[a]
        for b in range(n_basis_orbits):
            rb = basis_orbit_reps[b]
            entries = []
            for s in T_elems:
                Sb = tuple(_add(v, s, p) for v in rb)
                U = tuple(sorted(set(ra) | set(Sb)))
                # check independent: union of two independent size<=2 sets
                # use set of vertex indices
                idxs = [vid[v] for v in U]
                ok = True
                for ii in range(len(idxs)):
                    for jj in range(ii + 1, len(idxs)):
                        if A[idxs[ii], idxs[jj]]:
                            ok = False
                            break
                    if not ok:
                        break
                if ok:
                    entries.append((s, orb_of_union(U)))
                else:
                    entries.append((s, -1))
            pair_orbits[a][b] = entries
    # character representatives: one per H-orbit modulo conjugation k -> -k.
    # Since y is G=T semidirect H invariant, blocks for characters in the same
    # H-orbit (or conjugate pair) are unitarily equivalent.
    def _dual_h(k, elem):
        signs, perm = elem
        return tuple((signs[m] * k[perm[m]]) % p for m in range(d))

    def char_orbit_key(k):
        cand = []
        for elem in h_elems:
            kt = _dual_h(k, elem)
            cand.append(tuple(kt))
            cand.append(tuple(_neg(kt, p)))
        return min(cand)

    seen_keys = set()
    chars = []
    for k in T_elems:
        key = char_orbit_key(k)
        if key not in seen_keys:
            seen_keys.add(key)
            chars.append(key)
    # cvxpy variables (one vector variable)
    yv = cp.Variable(n_orb_vars)
    cons = []
    if variant == 'signed':
        for o in range(n_orb_vars):
            if orbit_size[o] <= 2:
                cons.append(yv[o] >= 0)
    elif variant == 'pos':
        for o in range(n_orb_vars):
            cons.append(yv[o] >= 0)
    elif variant != 'plain':
        raise ValueError(variant)
    n_blocks = len(chars)
    block_dims = []
    max_asym = 0.0
    for k in chars:
        trivial = all(zi == 0 for zi in k)
        dn = n_basis_orbits + (1 if trivial else 0)
        # complex block B = X + iY: B[a,b] = sum_s exp(-2pi i k.s/p) y_orb
        Xd = [[{} for _ in range(dn)] for _ in range(dn)]
        Yd = [[{} for _ in range(dn)] for _ in range(dn)]
        for a in range(n_basis_orbits):
            for b in range(n_basis_orbits):
                for s, o in pair_orbits[a][b]:
                    if o < 0:
                        continue
                    ang = 2.0 * np.pi * sum(k[j] * s[j] for j in range(d)) / p
                    c = float(np.cos(ang))
                    sn = float(-np.sin(ang))
                    Xd[a][b][o] = Xd[a][b].get(o, 0.0) + c
                    Yd[a][b][o] = Yd[a][b].get(o, 0.0) + sn
        if trivial:
            eidx = n_basis_orbits
            for b in range(n_basis_orbits):
                rb = basis_orbit_reps[b]
                o = orb_of_union(rb)
                Xd[eidx][b][o] = Xd[eidx][b].get(o, 0.0) + float(np.sqrt(len(T_elems)))
                Xd[b][eidx][o] = Xd[b][eidx].get(o, 0.0) + float(np.sqrt(len(T_elems)))

        def combine_dict(d1, d2, sign=1.0):
            out = dict(d1)
            for kk, vv in d2.items():
                out[kk] = out.get(kk, 0.0) + sign * vv
            return out

        # Coeff matrices use Fortran flatten order: vec[i + dn*j] = M[i,j]
        AX = np.zeros((dn * dn, n_orb_vars))
        AY = np.zeros((dn * dn, n_orb_vars))
        cXvec = np.zeros(dn * dn)
        for i in range(dn):
            for j in range(dn):
                idx = i + dn * j
                Xsdict = {kk: 0.5 * vv for kk, vv in combine_dict(Xd[i][j], Xd[j][i], 1.0).items()}
                Ysdict = {kk: 0.5 * vv for kk, vv in combine_dict(Yd[i][j], Yd[j][i], -1.0).items()}
                for kk, vv in Xsdict.items():
                    if abs(vv) > 1e-16:
                        AX[idx, kk] = vv
                for kk, vv in Ysdict.items():
                    if abs(vv) > 1e-16:
                        AY[idx, kk] = vv
                if trivial and i == n_basis_orbits and j == n_basis_orbits:
                    cXvec[idx] = 1.0
                for kk in set(Xd[i][j]) | set(Xd[j][i]):
                    max_asym = max(max_asym, abs(Xd[i][j].get(kk, 0.0) - Xd[j][i].get(kk, 0.0)))
                for kk in set(Yd[i][j]) | set(Yd[j][i]):
                    max_asym = max(max_asym, abs(Yd[i][j].get(kk, 0.0) + Yd[j][i].get(kk, 0.0)))
        X = cp.reshape(cp.Constant(AX) @ yv + cp.Constant(cXvec), (dn, dn), order='F')
        Y = cp.reshape(cp.Constant(AY) @ yv, (dn, dn), order='F')
        R = cp.bmat([[X, -Y], [Y, X]])
        # enforce explicit symmetry for numerical safety
        cons.append((R + R.T) * 0.5 >> 0)
        block_dims.append(2 * dn)
    obj = cp.Maximize(cp.sum(cp.multiply(np.array(orbit_count_single, float), yv)))
    kw = {}
    if solver == 'CLARABEL':
        kw = {}  # solver defaults (fast path); SCS path for cross-check
    elif solver == 'SCS':
        kw = dict(eps=1e-8, max_iters=20000)
    with warnings.catch_warnings():
        warnings.simplefilter('ignore')
        prob = cp.Problem(obj, cons)
        build_time = time.time() - t0
        prob.solve(solver=getattr(cp, solver), **kw)
    val = None if prob.value is None else float(prob.value)
    yvals = None if yv.value is None else [float(z) for z in np.array(yv.value).ravel()]
    return dict(value=val, status=str(prob.status), solver=solver,
                seconds=round(time.time() - t0, 3), build_seconds=round(build_time, 3),
                p=p, d=d, n_vertices=P, basis=1 + len(indep[1]) + len(indep[2]),
                n_indep=[len(indep[k]) for k in range(5)],
                n_orbits_y=n_orb_vars, n_basis_orbits=n_basis_orbits,
                n_blocks=n_blocks, block_dims=block_dims, variant=variant,
                max_block_asymmetry=float(max_asym), y=yvals)


def reconstruct_blocks_check(p, d, yvals, variant='plain'):
    """Reconstruct and return min eigenvalue over realified blocks for a y-vector.
    Reuses cache-free logic by calling a small helper (not needed for main if solver returns KKT).
    """
    raise NotImplementedError
