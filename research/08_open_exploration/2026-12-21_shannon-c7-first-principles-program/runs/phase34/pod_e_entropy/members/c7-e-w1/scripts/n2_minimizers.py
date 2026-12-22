#!/usr/bin/env python3
"""n=2 calibration of m_2(s): multi-start projected-gradient + active-set KKT polish.

Reports strict local KKT candidates; selects the lowest-m candidate found; records
first-order (KKT residual/slack) and second-order (tangent Hessian) checks; for rational s
solves the KKT system on the selected support exactly over Q and checks the exact off-support
slacks.  Global optimality is NOT certified here (only numerical multi-start evidence).
"""
import sys, os, math, json, itertools, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fractions import Fraction as F
import numpy as np
from entropy_lib import (U1, THETA, tensor_W, features, kkt_solve_support, S20,
                         states, OUT, REPO, CODE10_2D)
from opt_lib import projected_gradient, polish_kkt, tangent_hessian_min

z = np.load(REPO / 'research/07_mechanism_campaigns/operation_c7_crash/phase1/itgap-proof/minimizers_grid.npz')

def group_permutations_n2():
    """All 392 elements of D7 wr S2 acting on Z7^2 (index 7*i+j)."""
    perms = []
    for swap in (0, 1):
        for s0 in (1, -1):
            for s1 in (1, -1):
                for t0 in range(7):
                    for t1 in range(7):
                        perm = []
                        for i in range(7):
                            for j in range(7):
                                x = (i, j)
                                if swap:
                                    x = (x[1], x[0])
                                y0 = (s0 * x[0] + t0) % 7
                                y1 = (s1 * x[1] + t1) % 7
                                perm.append(7 * y0 + y1)
                        perms.append(tuple(perm))
    assert len(set(perms)) == 392
    return perms

PERMS2 = None

def orbit_size(p, tol=1e-8):
    global PERMS2
    if PERMS2 is None:
        PERMS2 = group_permutations_n2()
    S = frozenset(np.where(p > tol)[0].tolist())
    outs = set()
    for perm in PERMS2:
        outs.add(frozenset(perm[i] for i in S))
    return len(outs)

def run_s(sval, sfrac, seed=20261221, n_random=120, n_sparse=80, iters=5000):
    rng = np.random.default_rng(seed + int(round(sval * 100000)))
    W = tensor_W(sval, 2)
    starts = []
    # saved grid starts (if exact s matches one of the saved keys)
    for key in ['0.554958', '0.560000', '0.580000', '0.600000', '0.620000']:
        if abs(float(key) - sval) < 5e-7 or (key == '0.600000' and sfrac == F(3, 5)):
            starts.append(z['p2_' + key])
    for _ in range(n_random):
        starts.append(rng.dirichlet(np.ones(49)))
    for _ in range(n_sparse):
        k = int(rng.integers(4, 35))
        idx = rng.choice(49, size=k, replace=False)
        v = np.zeros(49); v[idx] = rng.dirichlet(np.ones(k)); starts.append(v)
    # a few perturbed copies of the best saved candidate
    if len(starts) > 0:
        base = starts[0]
        for _ in range(5):
            starts.append(np.maximum(base + 0.002 * rng.standard_normal(49), 0))
    results = {}
    for p0 in starts:
        p, f = projected_gradient(W, np.maximum(p0, 0), iters=iters)
        S, pf, m, on, sl, ok, log = polish_kkt(W, p)
        if not ok or on > 1e-9 or sl < -1e-8:
            continue
        lam = tangent_hessian_min(W, pf, S)
        key = tuple(S)
        if key not in results or m < results[key]['m']:
            results[key] = dict(m=m, p=pf, S=S, on=on, slack=sl, lamW=lam[0], lamK=lam[1], lamK2=lam[2])
    order = sorted(results.values(), key=lambda d: d['m'])
    # verify candidates with negative tangent curvature are excluded from local-min list
    local = [d for d in order if d['lamW'] >= -1e-8 and d['lamK'] >= -1e-8]
    best = local[0] if local else order[0]
    pf = best['p']; S = best['S']
    # At the two endpoints the Argmin set is not a singleton.  Delta_n(s) is defined as the
    # MINIMUM of (H(p)+ln m_n(s))/n over the whole Argmin set, so select the lowest-entropy
    # global minimizer found (and explicitly include the known structured ones).
    if sfrac is None and abs(sval - U1) < 1e-12:
        cand = [d for d in local + order if abs(d['m'] - 1.0 / THETA ** 2) < 1e-9]
        if 'p2_0.554958' in z.files:
            pass
        # saved p2 at u1 is a minimizer; add explicitly if not among the collected supports
        p2u = z['p2_0.554958']
        S2u = [int(i) for i in np.where(p2u > 1e-13)[0]]
        Wp2 = W @ p2u
        m2u = float(p2u @ Wp2)
        on2 = float(np.max(np.abs(Wp2[S2u] - m2u)))
        out2 = [i for i in range(49) if i not in set(S2u)]
        sl2 = float(min(Wp2[i] - m2u for i in out2))
        lam2 = tangent_hessian_min(W, p2u, S2u)
        cand.append(dict(m=m2u, p=p2u, S=S2u, on=on2, slack=sl2, lamW=lam2[0], lamK=lam2[1], lamK2=lam2[2]))
        def ent(d):
            pv = d['p']; nz = pv > 1e-15
            return float(-(pv[nz] * np.log(pv[nz])).sum())
        best = min(cand, key=ent)
        pf = best['p']; S = best['S']
    if sfrac is not None and sfrac == F(1, 1):
        # exact uniform law on a maximum independent set of C7^{boxtimes 2} (alpha=10):
        # Delta_2(1)=0 by the entropy-energy inequality and Motzkin-Straus/alpha_2=10.
        pcode = np.zeros(49); pcode[CODE10_2D] = 0.1
        Wpc = W @ pcode
        out10 = [i for i in range(49) if i not in set(CODE10_2D)]
        on10 = float(np.max(np.abs(Wpc[CODE10_2D] - 0.1)))
        sl10 = float(min(Wpc[i] - 0.1 for i in out10))
        lam10 = tangent_hessian_min(W, pcode, CODE10_2D)
        best = dict(m=0.1, p=pcode, S=CODE10_2D, on=on10, slack=sl10, lamW=lam10[0], lamK=lam10[1], lamK2=lam10[2])
        pf = pcode; S = CODE10_2D
    feat = features(pf, sval, 2)
    out = dict(s=float(sval), s_exact=str(sfrac) if sfrac is not None else None,
               m=float(best['m']), support_size=len(S), support=[int(i) for i in S],
               on_support_residual=float(best['on']), min_off_support_slack=float(best['slack']),
               lam_min_W_tangent=float(best['lamW']), lam_min_K_T=float(best['lamK']),
               orbit_size=orbit_size(pf),
               n_starts=len(starts), n_distinct_kkt=len(results), n_local_minima=len(local),
               second_best_m=(float(local[1]['m']) if len(local) > 1 else None),
               p=[float(x) for x in pf], features=feat)
    # exact rational KKT check at rational s on the selected support
    if sfrac is not None:
        sol = kkt_solve_support(2, sfrac, S)
        if sol is not None:
            pex, mexx = sol
            okpos = all(v > 0 for v in pex.values())
            # exact off-support slacks
            Wf = [[F(0)] * 49 for _ in range(49)]
            W1 = [[F(0)] * 7 for _ in range(7)]
            for i in range(7):
                W1[i][i] = F(1); W1[i][(i + 1) % 7] = F(sfrac); W1[i][(i - 1) % 7] = F(sfrac)
            for i in range(7):
                for j in range(7):
                    for a in range(7):
                        for b in range(7):
                            Wf[7 * i + a][7 * j + b] = W1[i][j] * W1[a][b]
            pfull = [pex.get(i, F(0)) for i in range(49)]
            Wp = [sum((Wf[i][j] * pfull[j] for j in range(49)), F(0)) for i in range(49)]
            onres = max(abs(Wp[i] - mexx) for i in S)
            slacks = [Wp[i] - mexx for i in range(49) if i not in S]
            out['exact'] = dict(
                m_num=mexx.numerator, m_den=mexx.denominator, m_float=float(mexx),
                all_weights_positive=bool(okpos),
                min_weight=float(min(pex.values())),
                on_support_max_residual=str(onres),
                off_support_min_slack_num=(min(slacks).numerator if slacks else None),
                off_support_min_slack_den=(min(slacks).denominator if slacks else None),
                off_support_min_slack_float=(float(min(slacks)) if slacks else None),
                weights_num_den={str(int(i)): [int(v.numerator), int(v.denominator)] for i, v in pex.items()},
            )
            out['exact_matches_float'] = abs(float(mexx) - float(best['m'])) < 1e-14
    return out

def main():
    grid = [(U1, None), (0.56, F(14, 25)), (0.58, F(29, 50)), (0.6, F(3, 5)),
            (0.625, F(5, 8)), (0.65, F(13, 20)), (0.7, F(7, 10)), (0.8, F(4, 5)),
            (0.9, F(9, 10)), (1.0, F(1, 1))]
    allout = []
    t0 = time.time()
    for sval, sf in grid:
        o = run_s(sval, sf)
        allout.append(o)
        print(f"n=2 s={sval:.6f} m={o['m']:.12f} supp={o['support_size']:2d} on={o['on_support_residual']:.1e} "
              f"slack={o['min_off_support_slack']:.2e} lamW={o['lam_min_W_tangent']:.2e} lamK={o['lam_min_K_T']:.2e} "
              f"D={o['features']['Delta']:.6f} ratio={o['features']['Delta']/(o['features']['Iq']/2):.5f} "
              f"exact={'yes' if 'exact' in o else 'no'} orb={o['orbit_size']}", flush=True)
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / 'n2_minimizers.json').write_text(json.dumps(allout, indent=1) + '\n')
    print('wrote', OUT / 'n2_minimizers.json', 'time', round(time.time() - t0, 1), 's')

if __name__ == '__main__':
    main()
