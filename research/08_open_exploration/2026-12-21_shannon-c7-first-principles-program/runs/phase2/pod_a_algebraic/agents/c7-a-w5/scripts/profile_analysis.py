#!/usr/bin/env python3
"""Small-singular-value profile analysis for G_p(C7).

For d in {2,3} the rank lower bound r >= ceil(H_f(C7)*d) = 7 (d=2), 11 (d=3)
and trace(M)=7d gives sum sigma_i >= 7d (nuclear norm >= |trace|).
We compute, for rank r (minimum r and r+1), the extremal profiles
(k large equal values a, r-k tiny values eps) satisfying sum sigma = 7d, and
report the threshold eps* below which G_p=(sum sigma^p)/d < theta(C7).
This quantifies exactly how small a singular value would have to be; it is a
diagnostic, not a lower-bound proof (structural constraints are missing).
"""
import sys, os, json, math
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sharp_certifier as sc

THETA = 7 * math.cos(math.pi / 7) / (1 + math.cos(math.pi / 7))
PS = [0.005, 0.01, 0.02, 0.05, 0.1, 0.2, 0.5]


def gp_profile(a, eps, k, r, d, p):
    return (k * a ** p + (r - k) * eps ** p) / d


def main():
    out = {'theta': THETA, 'profiles': {}}
    for d in (2, 3):
        r = 7 if d == 2 else 11  # minimal rank allowed by H_f*d (ceil)
        for rk in [r, r + 1, r + 2]:
            if rk > 7 * d:
                continue
            key = f'd{d}_rank{rk}'
            out['profiles'][key] = {}
            for p in PS:
                rows = []
                for k in range(1, rk):
                    # profile: k values a, rk-k values eps, sum = 7d
                    # 14^p baseline note: for p small even tiny eps contributes
                    # solve threshold eps* by bisection (monotone decreasing in eps:
                    # at eps=0 value=a^p*k/d; at eps=7d/rk value=(7d/rk)^p*...)
                    def val(eps):
                        a = (7 * d - (rk - k) * eps) / k
                        return gp_profile(a, eps, k, rk, d, p)
                    if val(0.0) >= THETA:
                        eps_star = 0.0  # even eps=0 (a^p k/d) can't beat theta
                        msg = 'eps=0 still >=theta at this k (need larger k or p)'
                    elif val(7 * d / rk) < THETA:
                        eps_star = 7 * d / rk
                        msg = 'equal profile already below theta (impossible by < check)'
                    else:
                        lo, hi = 0.0, 7 * d / rk
                        for _ in range(80):
                            mid = (lo + hi) / 2
                            if val(mid) < THETA:
                                lo = mid
                            else:
                                hi = mid
                        eps_star = lo
                        msg = 'bisection'
                    rows.append({'k_large': k, 'eps_threshold_below_theta': eps_star,
                                 'value_at_eps0': val(0.0), 'value_at_equal': val(7 * d / rk),
                                 'note': msg})
                out['profiles'][key][str(p)] = rows
                print(key, 'p', p, 'thresholds k=1..:', [round(x['eps_threshold_below_theta'], 6) for x in rows], flush=True)
    out['interpretation'] = ('For d=2 rank7, at p=.005 with one large sigma~14 and six tiny eps, '
                             'eps must be below the tabulated threshold for G_p<theta; equal sigma=2 is '
                             'the clique witness (value 3.5*2^p). The profile frontier alone does not '
                             'exclude theta; a structural bound forcing sigma_i away from 0 is needed.')
    if '--out' in sys.argv:
        with open(sys.argv[sys.argv.index('--out') + 1], 'w') as f:
            json.dump(out, f, indent=2)
    print('done')


if __name__ == '__main__':
    main()
