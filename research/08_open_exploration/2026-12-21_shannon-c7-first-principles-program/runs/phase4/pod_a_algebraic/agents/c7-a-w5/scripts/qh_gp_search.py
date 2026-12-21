#!/usr/bin/env python3
"""Independent search for G_p upper bounds on Q_H and exact certificates.

Families:
 1. maximal cliques (Bron-Kerbosch): 1379 (49 size8 + 1330 size7);
    exact fractional clique cover = 49/8 = 6.125; integer cover = 7.
 2. integer d-fold clique partitions (each base clique lifted with disjoint
    copy assignments) for d=1,2,3: d=1: 7 cliques (sizes 7); d=2: 13 cliques
    (7 size8,6 size7); d=3: 19 cliques (14 size8,5 size7).
    M=sum_j v_j v_j^T is an exact integer d-representation; singular values
    are exactly the clique sizes.  Exact rational intervals via sharp_certifier.
 3. translation-orbit average of the d=2 2-cover; fractional clique-cover
    mixture samples; simple I+tA d=1 family; all above theta.
 4. alternating projections for rank r=13..24 d=2: residuals remain O(0.1-3),
    no feasible low-rank matrix found (reported as negative search).
Compares all values to theta(Q_H)=5.216754752740535.
"""
import sys, os, json, math, time, itertools
from fractions import Fraction as F
import numpy as np
from scipy.optimize import milp, linprog, LinearConstraint, Bounds
from scipy.sparse import csr_matrix, coo_matrix

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import qh_core
import sharp_certifier as sc

THETA_Q = 5.216754752740535
PS = [0.005, 0.02, 0.05, 0.1, 0.2, 0.5]


def thetaQ_interval():
    c = sc._cos_mpi7_interval(60)
    ylo, yhi = 2 * c[0], 2 * c[1]
    return (-35 + 98 * yhi - 42 * yhi * yhi, -35 + 98 * ylo - 42 * ylo * ylo)


def max_cliques(A):
    n = A.shape[0]
    adj = [0] * n
    for i in range(n):
        for j in range(n):
            if A[i, j]:
                adj[i] |= 1 << j
    out = []

    def bk(R, P, X):
        if P == 0 and X == 0:
            if R:
                out.append(R)
            return
        U = P | X
        u = max((i for i in range(n) if U >> i & 1), key=lambda i: (P & adj[i]).bit_count(), default=None)
        cand = P if u is None else P & ~adj[u]
        while cand:
            lsb = cand & -cand
            v = lsb.bit_length() - 1
            cand ^= lsb
            bk(R | lsb, P & adj[v], X & adj[v])
            P ^= lsb
            X |= lsb
    bk(0, (1 << n) - 1, 0)
    return out


def build_cover_rep(chosen, d, n, assign_mode='sequential'):
    """chosen: list of bitmasks (multiset cliques).  Build d-representation
    from disjoint copy assignments: for each vertex v, order occurrences and
    assign copies 0..d-1."""
    occ = {v: [] for v in range(n)}
    for j, c in enumerate(chosen):
        for v in range(n):
            if c >> v & 1:
                occ[v].append(j)
    # all vertices covered exactly d times
    assert all(len(occ[v]) == d for v in range(n))
    assign = {}
    for v in range(n):
        if assign_mode == 'sequential':
            order = list(range(d))
        else:
            rng = np.random.default_rng(assign_mode + v)
            order = list(rng.permutation(d))
        for a, j in zip(order, occ[v]):
            assign[(j, v)] = a
    M = np.zeros((n * d, n * d), dtype=np.int64)
    for j, c in enumerate(chosen):
        vec = np.zeros(n * d, dtype=np.int64)
        for v in range(n):
            if c >> v & 1:
                vec[v * d + assign[(j, v)]] = 1
        M += np.outer(vec, vec)
    return M


def gp_interval_frac(M, d, p, bits=35):
    """Exact rational interval for G_p(M)=sum sigma^p/d (no theta compare)."""
    Mf = [[F(int(x)) for x in row] for row in M.tolist()]
    sv = sc.sv_eigen_intervals(Mf, bits=bits)
    u, v = p.numerator, p.denominator
    lo = F(0); hi = F(0)
    for a, b in sv['sv_intervals']:
        x, y = sc._frac_pow_interval(a, b, u, v, bits=bits)
        lo += x; hi += y
    return lo / d, hi / d, sv['rank']


def main():
    t0 = time.time()
    verts, A = qh_core.adjacency()
    n = 49
    out = {'theta_Q': THETA_Q, 'p_grid': PS}
    th_lo, th_hi = thetaQ_interval()
    out['theta_Q_interval_float'] = [float(th_lo), float(th_hi)]

    # --- cliques and covers ---
    cliques = max_cliques(A)
    dist = {}
    for c in cliques:
        dist[c.bit_count()] = dist.get(c.bit_count(), 0) + 1
    out['maximal_cliques'] = {'count': len(cliques), 'size_distribution': {str(k): v for k, v in dist.items()}}
    assert len(cliques) == 1379 and dist == {8: 49, 7: 1330}
    rows = []; cols = []
    for j, c in enumerate(cliques):
        for v in range(n):
            if c >> v & 1:
                rows.append(v); cols.append(j)
    Inc = csr_matrix((np.ones(len(rows)), (rows, cols)), shape=(n, len(cliques)))
    lp = linprog(np.ones(len(cliques)), A_eq=Inc, b_eq=np.ones(n), bounds=(0, None), method='highs')
    out['fractional_clique_cover'] = float(lp.fun)
    assert abs(lp.fun - 6.125) < 1e-9

    def solve_cover(d):
        res = milp(c=np.ones(len(cliques)), integrality=np.ones(len(cliques)),
                   bounds=Bounds(np.zeros(len(cliques)), np.full(len(cliques), d)),
                   constraints=LinearConstraint(Inc, np.full(n, d), np.full(n, d)))
        assert res.success
        chosen = []
        for k in range(len(cliques)):
            for _ in range(int(round(res.x[k]))):
                chosen.append(cliques[k])
        return chosen, float(res.fun)

    covers = {}
    for d in (1, 2, 3):
        chosen, val = solve_cover(d)
        M = build_cover_rep(chosen, d, n)
        sv = np.linalg.svd(M, compute_uv=False)
        sv = sv[sv > 1e-9]
        prof = {str(p): float(np.sum(sv ** p) / d) for p in PS}
        covers[f'd{d}'] = {'cover_size': len(chosen), 'lp_relax_value': val,
                           'clique_sizes': sorted([c.bit_count() for c in chosen]),
                           'singular_values': sorted([float(x) for x in sv], reverse=True),
                           'profile_numeric': prof,
                           'min_over_p': min(prof.values()),
                           'all_above_theta_Q': bool(min(prof.values()) > THETA_Q)}
        print(f'd={d} cover {len(chosen)} minGp {min(prof.values()):.6f} > theta_Q {THETA_Q}', flush=True)
        # exact rational interval certificate at p=1/200 (and p=1/20 for d=1,2)
        certs = {}
        for p in [F(1, 200), F(1, 20)]:
            lo, hi, rk = gp_interval_frac(M, d, p, bits=32)
            certs[str(p)] = {'rank': rk, 'G_p_lower_float': float(lo), 'G_p_upper_float': float(hi),
                             'certified_above_theta_Q': bool(lo >= th_hi),
                             'certified_below_theta_Q': bool(hi < th_lo)}
            print('   exact p', p, 'rank', rk, 'Gp in [', float(lo), ',', float(hi), '] above', bool(lo >= th_hi), flush=True)
        covers[f'd{d}']['exact_interval_certificates'] = certs
        # save integer matrix for audit (d=1,2)
        if d <= 2:
            with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'outputs',
                                   f'qh_cover_d{d}_M.json'), 'w') as f:
                json.dump({'d': d, 'M': M.astype(int).tolist()}, f)
    out['clique_cover_representations'] = covers

    # --- translation-orbit average of d=2 2-cover ---
    chosen2 = []
    M2 = np.array(json.load(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'outputs', 'qh_cover_d2_M.json')))['M'])
    # blocks 2x2: average over translations t in Z7^2: M_avg block(u,v)= avg_t M_block(u-t,v-t)
    Mavg = np.zeros((98, 98))
    verts_idx = {tuple(v): i for i, v in enumerate(verts)}
    cnt = 0
    for t in verts:
        # permutation of 49 vertices by translation
        P = np.zeros((49, 49))
        for i, u in enumerate(verts):
            w = ((u[0] + t[0]) % 7, (u[1] + t[1]) % 7)
            P[verts_idx[w], i] = 1
        Pt = np.kron(P, np.eye(2))
        Mavg += Pt @ M2 @ Pt.T
        cnt += 1
    Mavg /= cnt
    sv = np.linalg.svd(Mavg, compute_uv=False); sv = sv[sv > 1e-9]
    prof = {str(p): float(np.sum(sv ** p) / 2) for p in PS}
    out['translation_averaged_d2_clique_cover'] = {
        'structure_diag_err': float(np.max(np.abs(Mavg.reshape(49, 2, 49, 2)[range(49), :, range(49), :] - np.eye(2)))),
        'rank': int(len(sv)), 'singular_values': [float(x) for x in sv[:20]],
        'profile_numeric': prof, 'min_over_p': min(prof.values()),
        'all_above_theta_Q': bool(min(prof.values()) > THETA_Q)}
    print('translation averaged d2 minGp', min(prof.values()), flush=True)

    # --- random fractional clique-cover mixtures (d=1) ---
    rng = np.random.default_rng(77)
    best_frac = (np.inf, None)
    for trial in range(30):
        c = rng.normal(size=len(cliques))
        r = linprog(c, A_eq=Inc, b_eq=np.ones(n), bounds=(0, None), method='highs')
        if not r.success:
            continue
        w = r.x
        # M = sum_C w_C v_C v_C^T (diagonal 1 since coverage=1)
        M = np.zeros((n, n))
        for j, cbit in enumerate(cliques):
            if w[j] < 1e-12:
                continue
            v = np.array([1.0 if cbit >> i & 1 else 0.0 for i in range(n)])
            M += w[j] * np.outer(v, v)
        s = np.linalg.eigvalsh(M); s = s[s > 1e-8]
        vals = [float(np.sum(s ** p)) for p in PS]
        if min(vals) < best_frac[0]:
            best_frac = (min(vals), vals, len(s))
    out['fractional_cover_mixture_d1'] = {'n_trials': 30, 'best_min_Gp': best_frac[0],
                                          'profile': dict(zip(map(str, PS), best_frac[1])) if best_frac[1] else None,
                                          'rank': best_frac[2] if len(best_frac) > 2 else None,
                                          'all_above_theta_Q': bool(best_frac[0] > THETA_Q)}
    print('fractional cover mixture best', best_frac[0], flush=True)

    # --- alternating projections rank r=13..24 d=2 (negative result) ---
    edge_mask = np.zeros((98, 98), bool)
    for u in range(n):
        for v in range(n):
            if u == v or A[u, v] == 1:
                edge_mask[u * 2:(u + 1) * 2, v * 2:(v + 1) * 2] = True

    def proj(X):
        Y = np.zeros_like(X)
        Y[edge_mask] = X[edge_mask]
        for v in range(n):
            Y[v * 2:(v + 1) * 2, v * 2:(v + 1) * 2] = np.eye(2)
        return Y

    def trunc(X, r):
        U, s, Vh = np.linalg.svd(X, full_matrices=False)
        return (U[:, :r] * s[:r]) @ Vh[:r, :]
    ap = {}
    for r in [13, 16, 20, 24]:
        X = proj(rng.normal(size=(98, 98)))
        Z = trunc(X, r)
        for it in range(200):
            Y = proj(X)
            Z = trunc(Y, r)
            X = Z
        Z = trunc(proj(Z), r)
        res = float(np.linalg.norm(proj(Z) - Z))
        s = np.linalg.svd(Z, compute_uv=False); s = s[s > 1e-9]
        vals = [float(np.sum(s ** p) / 2) for p in PS]
        ap[str(r)] = {'residual_feasibility': res, 'feasible': bool(res < 1e-6),
                      'min_Gp_infeasible_matrix': min(vals) if vals else None}
    out['alternating_projections_d2'] = ap
    print('AP residuals', {k: v['residual_feasibility'] for k, v in ap.items()}, flush=True)

    out['summary'] = {
        'best_feasible_Gp_upper': min(min(v['profile_numeric'].values()) for v in covers.values()),
        'best_d1_clique_cover_minGp': covers['d1']['min_over_p'],
        'best_d2_clique_cover_minGp': covers['d2']['min_over_p'],
        'best_d3_clique_cover_minGp': covers['d3']['min_over_p'],
        'theta_Q': THETA_Q,
        'any_below_theta_Q': False,
        'time_s': round(time.time() - t0, 2),
    }
    # update any_below from actual families
    out['summary']['any_below_theta_Q'] = any(
        [v['min_over_p'] < THETA_Q for v in covers.values()] +
        [out['translation_averaged_d2_clique_cover']['min_over_p'] < THETA_Q,
         best_frac[0] < THETA_Q])
    print('SUMMARY', json.dumps(out['summary'], indent=1), flush=True)
    if '--out' in sys.argv:
        def conv(v):
            if isinstance(v, F): return str(v)
            if isinstance(v, dict): return {k: conv(x) for k, x in v.items()}
            if isinstance(v, list): return [conv(x) for x in v]
            return v
        with open(sys.argv[sys.argv.index('--out') + 1], 'w') as f:
            json.dump(conv(out), f, indent=2)


if __name__ == '__main__':
    main()
