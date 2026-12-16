#!/usr/bin/env python3
"""Step 06: the 'primal OA' LP variant proposed in the task, and its corrected form.

TASK PROPOSAL (literal): additionally force, for all t with w(t)=t1+t2+t3 <= T,
    a_t = Mult(d;t) * 2^{w(t)} / 7^{w(t)}.
THIS DERIVATION IS WRONG.  An OA of strength T only forces the *projections* of the
difference distribution to be uniform (equivalently: the Fourier/spectral vanish), not the
full difference counts.  Counterexample: {(i,2i): i in Z7} is OA(7,2,7,1) and an independent
set in C7^2, yet has zero weight-1 differences.  The literal variant is moreover immediately
INFEASIBLE for every T>=1, because t=(d-1,1,0,0) is an edge type (a_t=0) and the formula
forces a_t=2d/7>0.

CORRECT primal-OA constraints: for every s<=T and every projected type tau of size s,
    (1/N) sum_t a_t * prod_i C(t_i,tau_i)/C(d,s) = Mult(s;tau) 2^{w(tau)}/7^s,
i.e.  sum_t a_t [ prod_i C(t_i,tau_i) - C(d,s)*Mult(s;tau)2^{w(tau)}/7^s ] = 0.
These are the symmetrised projections of the OA condition.  We test numerically that they
are EQUIVALENT to the spectral OA rows of the main LP (same row space / same optimum).
"""
import numpy as np, math, json, os, itertools
from math import comb
from scipy.optimize import linprog
from qpsi_lib import build_K, edge_mask, types, multinom

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, 'results')
THETA = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))

def proj_constraints(d, T):
    """Matrix Cproc (rows: (s,tau), columns: t) of [prod C(t_i,tau_i) - C(d,s)*Mult(s;tau)2^w/7^s]."""
    ty = types(d, 4)
    rows = []
    for s in range(1, T + 1):
        pts = types(s, 4)
        for tau in pts:
            ntau = multinom(s, tau) * 2 ** sum(tau[1:])
            target = comb(d, s) * ntau / 7.0 ** s
            row = np.zeros(len(ty))
            for ti, t in enumerate(ty):
                k = 1
                for i in range(4): k *= comb(t[i], tau[i])
                row[ti] = k - target
            rows.append(row)
    return np.array(rows) if rows else np.zeros((0, len(ty)))

def main():
    out = {'meta': {'theta': THETA}}
    W = [(i, (2 * i) % 7) for i in range(7)]
    indep = all(not all(min((a - b) % 7, (b - a) % 7) <= 1 for a, b in zip(W[i], W[j])) for i in range(7) for j in range(i + 1, 7))
    lvl1 = (len(set(w[0] for w in W)) == 7) and (len(set(w[1] for w in W)) == 7)
    a_t = np.zeros(10)
    ti = {t: i for i, t in enumerate(types(2, 4))}
    for x in W:
        for y in W:
            cnt = [0, 0, 0, 0]
            for p, q in zip(x, y): cnt[min((p - q) % 7, (q - p) % 7)] += 1
            a_t[ti[tuple(cnt)]] += 1 / 7.0
    w1 = [t for t in types(2, 4) if sum(t[1:]) == 1]
    out['derivation_counterexample'] = {
        'set': W, 'independent': bool(indep), 'OA_strength1': bool(lvl1),
        'a_weight1_from_set': {str(t): float(a_t[ti[t]]) for t in w1},
        'formula_weight1': 4.0 / 7.0}
    print('counterexample', json.dumps(out['derivation_counterexample'])[:500])

    literal = {}
    for d in range(1, 13):
        ex = build_K(d, exact=True); ty = ex['types']; N = ex['N']; ka = ex['K_alg']
        al = 2.0 * math.cos(2.0 * math.pi / 7.0)
        K = ka[0].astype(float) + ka[1].astype(float) * al + ka[2].astype(float) * al ** 2
        phi = K / N[:, None]; i0 = ty.index(tuple([d] + [0] * 3)); em = edge_mask(ty)
        wt = np.array([sum(t[1:]) for t in ty])
        idx = ty.index((d - 1, 1, 0, 0))
        forced = multinom(d, (d - 1, 1, 0, 0)) * 2.0 / 7.0
        literal[str(d)] = {'edge_type_t': [d - 1, 1, 0, 0], 'forced_value': forced,
                           'is_edge': bool(em[idx]), 'contradiction': bool(em[idx] and forced > 0)}
    out['literal_infeasible_T1'] = literal
    print('literal T=1 contradiction count', sum(v['contradiction'] for v in literal.values()), '/ 12')

    eq = {}
    for d, T in [(2, 1), (4, 2), (6, 3), (8, 4), (10, 6), (11, 6), (12, 7)]:
        ex = build_K(d, exact=True); ty = ex['types']; N = ex['N']; ka = ex['K_alg']
        al = 2.0 * math.cos(2.0 * math.pi / 7.0)
        K = ka[0].astype(float) + ka[1].astype(float) * al + ka[2].astype(float) * al ** 2
        phi = K / N[:, None]; i0 = ty.index(tuple([d] + [0] * 3)); em = edge_mask(ty)
        wt = np.array([sum(t[1:]) for t in ty]); n = len(ty)
        Orows = np.array([m for m in range(n) if m != i0 and wt[m] <= T], dtype=int)
        Cproc = proj_constraints(d, T)
        r_spec = np.linalg.matrix_rank(phi[Orows], tol=1e-9)
        r_proc = np.linalg.matrix_rank(Cproc, tol=1e-9)
        Drows = np.array([m for m in range(n) if m != i0], dtype=int)
        E = np.vstack([np.eye(n)[i0][None, :], phi[Orows]]); b_eq = np.zeros(len(E)); b_eq[0] = 1.0
        bounds = [(0, 0) if em[i] else (0, None) for i in range(n)]
        res = linprog(-np.ones(n), A_ub=-phi[Drows], b_ub=np.zeros(len(Drows)), A_eq=E, b_eq=b_eq, bounds=bounds, method='highs')
        a = res.x; val = -res.fun
        proj_res = float(np.max(np.abs(Cproc @ a))) if len(Cproc) else 0.0
        Ep = np.vstack([np.eye(n)[i0][None, :], Cproc]) if len(Cproc) else np.eye(n)[i0][None, :]
        bp = np.zeros(len(Ep)); bp[0] = 1.0
        resp = linprog(-np.ones(n), A_ub=-phi[Drows], b_ub=np.zeros(len(Drows)), A_eq=Ep, b_eq=bp, bounds=bounds, method='highs')
        valp = -resp.fun if resp.status == 0 else None
        Eb = np.vstack([np.eye(n)[i0][None, :], phi[Orows], Cproc]) if len(Cproc) else np.eye(n)[i0][None, :]
        bb = np.zeros(len(Eb)); bb[0] = 1.0
        resb = linprog(-np.ones(n), A_ub=-phi[Drows], b_ub=np.zeros(len(Drows)), A_eq=Eb, b_eq=bb, bounds=bounds, method='highs')
        valb = -resb.fun if resb.status == 0 else None
        eq[f'{d}_{T}'] = {'rank_spec': int(r_spec), 'rank_proj': int(r_proc), 'n_spec': int(len(Orows)), 'n_proj': int(len(Cproc)),
                         'proj_res_on_opt': proj_res, 'val_spec': float(val),
                         'val_proj_only': float(valp) if valp is not None else None,
                         'status_proj_only': int(resp.status),
                         'val_both': float(valb) if valb is not None else None, 'status_both': int(resb.status),
                         'ratio_proj_only': (float(valp) / THETA ** d) if valp is not None else None}
        print('equiv', d, T, eq[f'{d}_{T}'], flush=True)
    out['projection_equivalence'] = eq
    json.dump(out, open(os.path.join(OUT, '06_primal_oa.json'), 'w'), indent=1)
    print('wrote 06_primal_oa.json')

if __name__ == '__main__':
    main()
