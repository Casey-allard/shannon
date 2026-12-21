#!/usr/bin/env python3
"""n=3 calibration of m_3(s).

* Independent exact verification of p* at s=3/5 (parsed from the prior read-only checkpoint):
  support 87, all weights >0, Wp = m*1 exactly on the support, all off-support slacks >0,
  m*=2218112/77998197.
* Structured endpoint laws: at u1, p1(u1) (x) p2(u1) is in the exact Argmin face
  (W p = theta^{-3} 1), giving the lowest-entropy minimizer candidate of record;
  at s=1, the uniform law on a 33-word independent set has Delta=0.
* Multi-start projected gradient + active-set KKT polish at s=0.56,0.58,0.60,0.62,0.625,0.70,
  seeded by the exact p*, the saved grid product branch, two homotopy chains and random starts.
  These are strict local KKT candidates selected by lowest objective; global optimality is
  NOT certified except where explicitly stated (m_n(u1)=theta^{-n} is proved).
"""
import sys, os, math, json, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fractions import Fraction as F
import numpy as np
from entropy_lib import (U1, THETA, tensor_W, features, pstar_exact, pstar_numpy, states,
                         code33_3d, OUT, REPO, W1_frac)
from opt_lib import projected_gradient, polish_kkt, tangent_hessian_min

z = np.load(REPO / 'research/07_mechanism_campaigns/operation_c7_crash/phase1/itgap-proof/minimizers_grid.npz')

def frac_pstar_check():
    p, S87, N87, D = pstar_exact()
    s = F(3, 5)
    S = states(3)
    # admissible pairs and a(x,y)
    nbr = []
    for x in S:
        row = []
        for j, y in enumerate(S):
            a = 0; ok = True
            for u, v in zip(x, y):
                d = (u - v) % 7
                if d in (1, 6): a += 1
                elif d != 0: ok = False; break
            if ok: row.append((j, a))
        assert len(row) == 27
        nbr.append(row)
    pS = [p.get(i, F(0)) for i in range(343)]
    Wp = []
    for i in range(343):
        Wp.append(sum((pS[j] * (s ** a) for j, a in nbr[i]), F(0)))
    m = sum((pS[i] * Wp[i] for i in range(343)), F(0))
    support = set(S87)
    onres = max(abs(Wp[i] - m) for i in S87)
    slacks = [Wp[i] - m for i in range(343) if i not in support]
    min_sl = min(slacks)
    out = dict(
        s='3/5', support_size=len(S87),
        m_num=m.numerator, m_den=m.denominator, m_float=float(m),
        m_equals = (m == F(2218112, 77998197)),
        sum_weights=str(sum(pS)),
        all_weights_positive=bool(all(pS[i] > 0 for i in S87) and all(pS[i] == 0 for i in range(343) if i not in support)),
        min_weight_float=float(min(p[i] for i in S87)),
        on_support_max_residual=str(onres),
        off_support_min_slack_num=min_sl.numerator, off_support_min_slack_den=min_sl.denominator,
        off_support_min_slack_float=float(min_sl),
        off_support_slacks_all_positive=bool(min_sl > 0),
    )
    return out

def endpoint_u1():
    p1 = z['p1_0.554958']; p2 = z['p2_0.554958']
    p = np.kron(p1, p2)
    p_old = z['p3_0.554958']
    W = tensor_W(U1, 3)
    m = float(p @ W @ p)
    Wp = W @ p
    resid = float(np.max(np.abs(Wp - m)))
    f = features(p, U1, 3)
    return dict(kind='u1 structured product p1(u1) (x) p2(u1)', s=U1,
                m=m, expected=1.0 / THETA ** 3,
                max_abs_Wp_minus_m1=resid,
                max_abs_diff_from_saved_p3=float(np.max(np.abs(p - p_old))),
                features=f,
                note='m_3(u1)=theta^-3 proved; p1(x)p2 is a vertex of Argmin; entropy-minimality over Argmin is a conjecture (W6_SP)')

def endpoint_s1():
    S = code33_3d()
    p = np.zeros(343); p[S] = 1.0 / 33.0
    W = tensor_W(1.0, 3)
    m = float(p @ W @ p)
    Wp = W @ p
    slacks = Wp - m
    outside = [i for i in range(343) if i not in set(S)]
    f = features(p, 1.0, 3)
    return dict(kind='s=1 uniform law on a 33-code', s=1.0, code=code33_3d(),
                m=m, expected=1.0 / 33.0,
                max_abs_Wp_minus_m1=float(np.max(np.abs(Wp - m))),
                min_off_support_slack=float(min(slacks[i] for i in outside)),
                features=f)

def collect(W, starts, iters=5000, support_tol=1e-10):
    results = {}
    for p0 in starts:
        p0 = np.maximum(np.asarray(p0, float), 0.0)
        if p0.sum() <= 0: continue
        p0 = p0 / p0.sum()
        p, fval = projected_gradient(W, p0, iters=iters)
        S, pf, m, on, sl, ok, log = polish_kkt(W, p, tol=1e-10)
        if not ok or on > 1e-8 or sl < -1e-8:
            continue
        lam = tangent_hessian_min(W, pf, S)
        if lam[0] is None or lam[0] < -1e-7 or lam[1] < -1e-7:
            continue
        key = tuple(S)
        if key not in results or m < results[key]['m']:
            results[key] = dict(m=float(m), p=pf, S=[int(i) for i in S], on=float(on), slack=float(sl),
                                lamW=float(lam[0]), lamK=float(lam[1]))
    return sorted(results.values(), key=lambda d: d['m'])

def main():
    t0 = time.time()
    exact = frac_pstar_check()
    print('EXACT p*:', {k: exact[k] for k in ['m_num','m_den','m_float','m_equals','on_support_max_residual',
          'off_support_min_slack_num','off_support_min_slack_den','off_support_min_slack_float']}, flush=True)
    pstar = pstar_numpy()
    old = z['p3_0.600000']
    W6 = tensor_W(0.6, 3)
    out = {'exact_pstar_at_3_5': exact, 'u1': endpoint_u1(), 's1': endpoint_s1(), 'grid': []}
    # homotopy chains: collect polished points along the path as additional starts
    def chain(p0, path):
        pts = {}
        p = p0.copy()
        for s in path:
            W = tensor_W(s, 3)
            p, _ = projected_gradient(W, p, iters=2500)
            S, pf, m, on, sl, ok, log = polish_kkt(W, p)
            if ok:
                pts[round(s, 6)] = pf.copy()
                p = pf.copy()
        return pts
    path_down = [0.6, 0.595, 0.59, 0.585, 0.58, 0.575, 0.57, 0.565, 0.56]
    path_up = [0.6, 0.605, 0.61, 0.615, 0.62, 0.625, 0.65, 0.70]
    chains = {}
    for name, base in [('pstar', pstar), ('old', old)]:
        chains[name] = {}
        chains[name].update(chain(base, path_down))
        chains[name].update(chain(base, path_up))
    # build start pools per grid s
    rng_global = np.random.default_rng(20261221)
    saved_keys = {0.56: '0.560000', 0.58: '0.580000', 0.6: '0.600000', 0.62: '0.620000'}
    for sval in [0.56, 0.58, 0.60, 0.62, 0.625, 0.70]:
        W = tensor_W(sval, 3)
        starts = [pstar, old]
        if sval in saved_keys: starts.append(z['p3_' + saved_keys[sval]])
        for name in chains:
            for k, v in chains[name].items():
                if abs(k - sval) < 1e-9: starts.append(v)
        # random Dirichlet and sparse starts
        rng = np.random.default_rng(100000 + int(round(sval * 10000)))
        for _ in range(55): starts.append(rng.dirichlet(np.ones(343)))
        for _ in range(30):
            k = int(rng.integers(10, 160)); idx = rng.choice(343, size=k, replace=False)
            v = np.zeros(343); v[idx] = rng.dirichlet(np.ones(k)); starts.append(v)
        # perturbations of the exact p*
        for sig in [0.001, 0.004, 0.02]:
            for _ in range(3):
                v = np.maximum(pstar + sig * rng.standard_normal(343), 0); starts.append(v)
        t1 = time.time()
        res = collect(W, starts, iters=5000)
        best = res[0]
        if sval == 0.6:
            # verify p* itself as a KKT candidate and that no candidate beats its exact value
            best_is_pstar = np.max(np.abs(best['p'] - pstar)) < 1e-9
            # if the selected best is numerically p*, replace by exact float pstar for feature evaluation
            if best_is_pstar: best['p'] = pstar.copy()
        f = features(best['p'], sval, 3)
        rec = dict(s=sval, m=best['m'], support_size=len(best['S']), support=best['S'],
                   on_support_residual=best['on'], min_off_support_slack=best['slack'],
                   lam_min_W_tangent=best['lamW'], lam_min_K_T=best['lamK'],
                   n_starts=len(starts), n_distinct_local_kkt=len(res),
                   second_best_m=(res[1]['m'] if len(res) > 1 else None),
                   p=[float(x) for x in best['p']], features=f)
        out['grid'].append(rec)
        print(f"n=3 s={sval:.4f} m={rec['m']:.12f} supp={rec['support_size']:3d} on={rec['on_support_residual']:.1e} "
              f"slack={rec['min_off_support_slack']:.2e} lamW={rec['lam_min_W_tangent']:.2e} "
              f"D={f['Delta']:.6f} L={f['Lambda']:.5f} ratio={f['Delta']/(f['Iq']/3):.5f} "
              f"distinct={rec['n_distinct_local_kkt']} t={time.time()-t1:.1f}s", flush=True)
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / 'n3_minimizers.json').write_text(json.dumps(out, indent=1) + '\n')
    print('wrote', OUT / 'n3_minimizers.json', 'total time', round(time.time() - t0, 1), 's')

if __name__ == '__main__':
    main()
