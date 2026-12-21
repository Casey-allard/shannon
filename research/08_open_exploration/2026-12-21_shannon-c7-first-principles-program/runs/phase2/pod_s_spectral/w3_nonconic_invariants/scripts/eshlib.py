#!/usr/bin/env python3
"""Exact subgraph hierarchy (ESH) for the Lovasz theta SDP on C_p^{boxtimes d}.

Level k adds, for every k-vertex induced subgraph W of G, the exact subgraph
constraint (ESC) X[W] in STAB^2(G[W]) = conv{ s s^T : s stable-set incidence }.
Implemented for vertex-transitive G=C_p^{boxtimes d} using Aut(G)-invariant
matrix X (one scalar per ordered-pair orbit) and exact polytope facets of
STAB^2(G[W]) computed for one representative of every Aut-orbit of k-subsets.
"""
import itertools
import json
import os
import time
import warnings
import numpy as np
import cvxpy as cp


# --------------------------------------------------------------------------
# graph / automorphisms
# --------------------------------------------------------------------------
def vertices(p, d):
    return list(itertools.product(range(p), repeat=d))


def cycle_power_adj(p, d):
    V = vertices(p, d)
    N = len(V)
    A = np.zeros((N, N), dtype=int)
    for i in range(N):
        for j in range(i + 1, N):
            ok = True
            for k in range(d):
                diff = (V[i][k] - V[j][k]) % p
                if diff not in (0, 1, p - 1):
                    ok = False
                    break
            if ok:
                A[i, j] = A[j, i] = 1
    return A


def _vertex_perm(p, d, typ):
    V = vertices(p, d)
    idx = {v: i for i, v in enumerate(V)}
    perm = []
    for v in V:
        if typ == 'tax':
            w = tuple((v[k] + (1 if k == 0 else 0)) % p for k in range(d))
        elif typ == 'tay':
            w = tuple((v[k] + (1 if k == 1 else 0)) % p for k in range(d))
        elif typ == 'flipx':
            w = tuple(((-v[k]) % p if k == 0 else v[k]) for k in range(d))
        elif typ == 'swap':
            w = tuple(v[1 - k] for k in range(d))
        else:
            raise ValueError(typ)
        perm.append(idx[w])
    return perm


def aut_generators(p, d):
    opts = ['tax'] + (['tay'] if d >= 2 else []) + ['flipx'] + (['swap'] if d >= 2 else [])
    return [_vertex_perm(p, d, t) for t in opts]


def subset_orbit_reps(p, d, k, cache_dir=None, verbose=False):
    """Aut(G)-orbit representatives of k-subsets, as sorted tuples of vertex ids."""
    cache_path = None
    if cache_dir is not None:
        os.makedirs(cache_dir, exist_ok=True)
        cache_path = os.path.join(cache_dir, f'esh_orbits_p{p}_d{d}_k{k}.json')
        if os.path.exists(cache_path):
            with open(cache_path) as f:
                return [tuple(z) for z in json.load(f)]
    N = p ** d
    gens = aut_generators(p, d)
    visited = set()
    reps = []
    t0 = time.time()
    for comb in itertools.combinations(range(N), k):
        if comb in visited:
            continue
        reps.append(comb)
        visited.add(comb)
        stack = [comb]
        while stack:
            S = stack.pop()
            for g in gens:
                T = tuple(sorted(g[i] for i in S))
                if T not in visited:
                    visited.add(T)
                    stack.append(T)
    if verbose:
        print(f'orbit reps p={p} d={d} k={k}: {len(reps)} in {time.time()-t0:.2f}s', flush=True)
    if cache_path is not None:
        with open(cache_path, 'w') as f:
            json.dump([list(r) for r in reps], f)
    return reps


# --------------------------------------------------------------------------
# invariant X variables: ordered-pair/difference orbits
# --------------------------------------------------------------------------
def diff_key(diff, p):
    # H = sign flips + coordinate permutations, so canonical abs-sorted tuple
    return tuple(sorted(min(x % p, (-x) % p) for x in diff))


def pair_orbit_info(p, d):
    """Return list of all difference-orbit keys and classification."""
    V = vertices(p, d)
    keys = sorted({diff_key(tuple((V[j][k] - V[i][k]) % p for k in range(d)), p)
                   for i in range(len(V)) for j in range(len(V))})
    info = {}
    for key in keys:
        is_diag = all(x == 0 for x in key)
        is_edge = (not is_diag) and all(x <= 1 for x in key)
        info[key] = 'diag' if is_diag else ('edge' if is_edge else 'nonedge')
    return keys, info


def hull_constraints(points, tol=1e-9):
    """Return (A_ub, b_ub) for conv(points): A_ub x <= b_ub.
    Handles lower-dimensional point sets via SVD affine hull."""
    P = np.asarray(points, float)
    N, m = P.shape
    center = P.mean(axis=0)
    Q = P - center
    U, S, Vt = np.linalg.svd(Q, full_matrices=False)
    r = int(np.sum(S > 1e-8))
    cons_A = []
    cons_b = []
    # affine-hull equality constraints: orthogonal complement vectors n: n.(x-center)=0
    for idx in range(r, m):
        n = Vt[idx]
        # n.x = n.center
        cons_A.append(n.copy())
        cons_b.append(float(n @ center))
        cons_A.append(-n.copy())
        cons_b.append(float(-n @ center))
    if r == 0:
        # point/affine subspace: all coordinates fixed? handled by orth complement if r<m
        inst = Vt[:r]
    else:
        B = Vt[:r].T  # m x r
        Y = Q @ B
        if r == 1:
            ymin = float(np.min(Y[:, 0]))
            ymax = float(np.max(Y[:, 0]))
            # y <= ymax : (B[:,0]).(x-center) <= ymax -> a.x <= ymax + a.center
            a = B[:, 0]
            cons_A.append(a.copy()); cons_b.append(ymax + float(a @ center))
            cons_A.append(-a.copy()); cons_b.append(-ymin - float(a @ center))
            for i in range(5):
                pass
        else:
            hull = None
            try:
                hull = __import__('scipy.spatial', fromlist=['ConvexHull']).ConvexHull(Y)
            except Exception:
                try:
                    from scipy.spatial import ConvexHull
                    hull = ConvexHull(Y, qhull_options='QJ')
                except Exception:
                    hull = None
            if hull is not None:
                for eq in hull.equations:
                    a_y = eq[:-1]
                    b_y = eq[-1]
                    a_x = B @ a_y
                    # a_y.( (x-center) B ) + b_y <=0 -> (B a_y).(x-center)+b_y<=0
                    # a_x.x - a_x.center + b_y <=0 -> a_x.x <= a_x.center - b_y
                    cons_A.append(a_x.copy())
                    cons_b.append(float(a_x @ center - b_y))
    # validate on original points and drop nearly-nonconstraining / bad
    A = np.array(cons_A) if cons_A else np.zeros((0, m))
    b = np.array(cons_b) if cons_b else np.zeros(0)
    if len(b):
        res = A @ P.T - b[:, None]
        maxviol = np.max(res, axis=1)
        # keep only constraints that are valid (tolerance) ; drop clearly invalid due to numeric
        keep = maxviol < 1e-5
        A = A[keep]; b = b[keep]
    return A, b


# --------------------------------------------------------------------------
# ESH SDP
# --------------------------------------------------------------------------
def build_esh_constraints(p, d, ks, cache_dir=None, verbose=False,
                          filter_constraints=True):
    """Compute global inequalities on invariant variables z=[x0, X_nonedge...].
    Returns (z_keys, inequalities list (coeff np.array length M, rhs)).
    """
    V = vertices(p, d)
    N = len(V)
    vid = {v: i for i, v in enumerate(V)}
    A_adj = cycle_power_adj(p, d)
    keys, info = pair_orbit_info(p, d)
    nonedge_keys = [k for k in keys if info[k] == 'nonedge']
    X_index = {key: 1 + i for i, key in enumerate(nonedge_keys)}
    M = 1 + len(nonedge_keys)
    # pair global index matrix: diag ->0, edge -> -1, nonedge -> X_index[key]
    pair_idx = [[-1] * N for _ in range(N)]
    for i in range(N):
        for j in range(N):
            diff = tuple((V[j][t] - V[i][t]) % p for t in range(d))
            key = diff_key(diff, p)
            if info[key] == 'diag':
                pair_idx[i][j] = 0
            elif info[key] == 'edge':
                pair_idx[i][j] = -1
            else:
                pair_idx[i][j] = X_index[key]
    all_ineq = []  # list (tuple coeff, rhs)
    t0 = time.time()
    for k in ks:
        reps = subset_orbit_reps(p, d, k, cache_dir=cache_dir, verbose=verbose)
        if verbose:
            print(f'  processing k={k}: {len(reps)} orbit reps', flush=True)
        type_cache = {}
        pair_positions = [(ai, bi) for ai in range(k) for bi in range(ai + 1, k)]
        for ri, W in enumerate(reps):
            # labeled adjacency mask in the current order W[0],...,W[k-1]
            mask = 0
            for idx, (ai, bi) in enumerate(pair_positions):
                if A_adj[W[ai], W[bi]]:
                    mask |= (1 << idx)
            if mask not in type_cache:
                coords_c = [('diag', ci) for ci in range(k)]
                def cedge(a, b):
                    if a > b: a, b = b, a
                    idx = pair_positions.index((a, b))
                    return (mask >> idx) & 1
                for ai, bi in pair_positions:
                    if not cedge(ai, bi):
                        coords_c.append(('pair', ai, bi))
                m = len(coords_c)
                stable = []
                for sm in range(1 << k):
                    sel = [t for t in range(k) if (sm >> t) & 1]
                    ok = True
                    for ai in range(len(sel)):
                        for bi in range(ai + 1, len(sel)):
                            if cedge(sel[ai], sel[bi]):
                                ok = False; break
                        if not ok: break
                    if ok:
                        stable.append(set(sel))
                points = []
                for S in stable:
                    pt = []
                    for c in coords_c:
                        if c[0] == 'diag':
                            pt.append(1.0 if c[1] in S else 0.0)
                        else:
                            pt.append(1.0 if (c[1] in S and c[2] in S) else 0.0)
                    points.append(pt)
                points = np.array(points, float)
                Au, bu = hull_constraints(points)
                type_cache[mask] = (Au, bu, coords_c)
            Au, bu, coords_c = type_cache[mask]
            m = len(coords_c)
            # global map F: local coordinate -> global z
            F = np.zeros((m, M))
            for ci, c in enumerate(coords_c):
                if c[0] == 'diag':
                    F[ci, 0] = 1.0
                else:
                    u = W[c[1]]
                    v = W[c[2]]
                    gidx = pair_idx[u][v]
                    if gidx < 0:
                        raise RuntimeError('nonedge pair mapped to edge')
                    F[ci, gidx] = 1.0
            for a, rhs in zip(Au, bu):
                ga = F.T @ a
                nz = np.max(np.abs(ga))
                if nz < 1e-9:
                    if rhs < -1e-6:
                        raise RuntimeError('infeasible constant ESC inequality')
                    continue
                gc = tuple(np.round(ga / nz, 9).tolist()) + (round(float(rhs / nz), 9),)
                all_ineq.append(gc)
        if verbose:
            print(f'  k={k} done, raw inequalities {len(all_ineq)}, elapsed {time.time()-t0:.1f}s', flush=True)
    # dedupe
    uniq = list(dict.fromkeys(all_ineq))
    # optionally remove inequalities that are trivially satisfied for all z in [0,1]^M? keep all
    inequalities = []
    for t in uniq:
        coeff = np.array(t[:-1], float)
        rhs = float(t[-1])
        inequalities.append((coeff, rhs))
    return dict(z=keys, nonedge_keys=nonedge_keys, M=M, inequalities=inequalities,
                pair_idx=pair_idx, A_adj=A_adj, N=N)


def solve_esh(p, d, ks, solver='CLARABEL', cache_dir=None, verbose=False):
    t0 = time.time()
    dat = build_esh_constraints(p, d, ks, cache_dir=cache_dir, verbose=verbose)
    V = vertices(p, d)
    N = len(V)
    M = dat['M']
    nonedge_keys = dat['nonedge_keys']
    pair_idx = dat['pair_idx']
    A_adj = dat['A_adj']
    z = cp.Variable(M)
    cons = [c @ z <= rhs for (c, rhs) in dat['inequalities']]
    # moment matrix Mbig = [[1, x^T],[x, X]] PSD with x = x0 * ones, X_{ij}=pair_idx
    # Build X as linear combination of z entries
    Xexpr = np.zeros((N, N), dtype=object)
    for i in range(N):
        for j in range(N):
            idx = pair_idx[i][j]
            if idx < 0:
                Xexpr[i, j] = 0.0
            else:
                Xexpr[i, j] = z[idx]
    xexpr = cp.Constant(np.ones(N)) * z[0]
    Mbig = cp.bmat([[np.array([[1.0]]), cp.reshape(xexpr, (1, N), order='C')],
                    [cp.reshape(xexpr, (N, 1), order='C'), cp.bmat(Xexpr)]])
    cons.append(Mbig >> 0)
    obj = cp.Maximize(N * z[0])
    prob = cp.Problem(obj, cons)
    kw = {}
    if solver == 'CLARABEL':
        kw = {}
    elif solver == 'SCS':
        kw = dict(eps=1e-7, max_iters=200000)
    with warnings.catch_warnings():
        warnings.simplefilter('ignore')
        prob.solve(solver=getattr(cp, solver), **kw)
    val = None if prob.value is None else float(prob.value)
    zv = None if z.value is None else [float(t) for t in np.array(z.value).ravel()]
    return dict(p=p, d=d, ks=list(ks), solver=solver, value=val, status=str(prob.status),
                seconds=round(time.time() - t0, 3), n_vars=M,
                n_inequalities=len(dat['inequalities']), z=zv,
                nonedge_keys=nonedge_keys)


def theta_invariant(p, d, solver='CLARABEL'):
    """Pure invariant theta SDP (no ESCs), same variables; cross-check."""
    V = vertices(p, d); N = len(V)
    keys, info = pair_orbit_info(p, d)
    nonedge_keys = [k for k in keys if info[k] == 'nonedge']
    X_index = {key: 1 + i for i, key in enumerate(nonedge_keys)}
    M = 1 + len(nonedge_keys)
    z = cp.Variable(M)
    Xexpr = np.zeros((N, N), dtype=object)
    for i in range(N):
        for j in range(N):
            diff = tuple((V[j][t] - V[i][t]) % p for t in range(d))
            key = diff_key(diff, p)
            if info[key] == 'diag':
                Xexpr[i, j] = z[0]
            elif info[key] == 'edge':
                Xexpr[i, j] = 0.0
            else:
                Xexpr[i, j] = z[X_index[key]]
    xexpr = cp.Constant(np.ones(N)) * z[0]
    Mbig = cp.bmat([[np.array([[1.0]]), cp.reshape(xexpr, (1, N), order='C')],
                    [cp.reshape(xexpr, (N, 1), order='C'), cp.bmat(Xexpr)]])
    prob = cp.Problem(cp.Maximize(N * z[0]), [Mbig >> 0])
    with warnings.catch_warnings():
        warnings.simplefilter('ignore')
        prob.solve(solver=getattr(cp, solver))
    return float(prob.value), str(prob.status), [float(t) for t in np.array(z.value).ravel()]
