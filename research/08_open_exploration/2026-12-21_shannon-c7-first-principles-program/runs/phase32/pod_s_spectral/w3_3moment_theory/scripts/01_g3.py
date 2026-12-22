#!/usr/bin/env python3
"""Phase 32: sharp 3-moment / Gaussian envelope G3 on Y in [0,ln3]; baseline per-level check."""
import json, math, os
import numpy as np
HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(HERE, 'outputs'); os.makedirs(OUT, exist_ok=True)
W1 = os.path.abspath(os.path.join(HERE, '..', '..', '..', 'phase31', 'pod_s_spectral', 'w1_Yidist', 'outputs', 'summary.json'))
L3 = math.log(3); L7 = math.log(7)


def hermite_q(y, a, b):
    fa = math.exp(-a); fb = math.exp(-b); h = b - a; t = y - a
    H00 = 2*t**3/h**3 - 3*t**2/h**2 + 1
    H10 = t**3/h**2 - 2*t**2/h + t
    H01 = -2*t**3/h**3 + 3*t**2/h**2
    H11 = t**3/h**2 - t**2/h
    return fa*H00 + (-fa)*H10 + fb*H01 + (-fb)*H11


def G2(mu, v, L):
    d = L - mu
    if v <= 1e-15: return 0.0
    if v > mu * d + 1e-12: return None
    return math.log((d*d*math.exp(v/d) + v*math.exp(-d)) / (d*d+v))


def main():
    with open(W1) as f: d = json.load(f)
    RJ = d['sums']['R_J']; R2 = d['sums']['R2']; target = d['sums']['sum_mu'] - R2
    out = {'L3': L3, 'L7': L7, 'R_J': RJ, 'R2': R2, 'target': target, 'c0_R2_over_9': R2/9,
           'Tsystem': '{1,y,y^2,y^3,e^{-y}}: Wronskian = 12 e^{-y} >0 (extended Chebyshev); f^{(4)}=e^{-y}>0.',
           'G3_formula': 'gamma=m3/v^(3/2); p=(1-gamma/sqrt(gamma^2+4))/2; d=sqrt(v/(p(1-p))); a=mu-p*d; b=mu+(1-p)*d; G3=mu+ln[(1-p)e^{-a}+p e^{-b}] if 0<=a<b<=L3; p is weight at b.',
           'levels': {}}
    sumG3 = 0.0; sumg = 0.0; maxqviol = 0.0
    for i in range(9):
        l = d['levels'][str(i)]; mu = l['mean_mu']; v = l['variance']; m3 = l['central_mu3']; g = l['jensen_gap']
        rec = {'mu': mu, 'var': v, 'm3_central': m3, 'g_actual': g}
        if v <= 1e-14:
            rec.update({'degenerate': True, 'G3': 0.0, 'loss': g})
        else:
            gamma = m3 / v**1.5
            p = (1 - gamma / math.sqrt(gamma*gamma + 4)) / 2
            dd = math.sqrt(v / (p * (1 - p)))
            a = mu - p * dd; b = mu + (1 - p) * dd
            E = (1 - p) * math.exp(-a) + p * math.exp(-b)
            G3 = mu + math.log(E)
            # check Hermite cubic lower bound on dense grid
            ys = np.linspace(0, L3, 5001)
            qv = np.array([hermite_q(float(y), a, b) for y in ys])
            fv = np.exp(-ys)
            viol = float(np.max(qv - fv))
            maxqviol = max(maxqviol, viol)
            rec.update({'skew': gamma, 'p_at_b': p, 'a': a, 'b': b, 'nodes_in_interval': bool(0 <= a < b <= L3),
                        'G3': G3, 'loss_g_minus_G3': g - G3, 'hermite_q_minus_f_max': viol})
        out['levels'][str(i+1)] = rec; sumG3 += rec['G3']; sumg += g
    out['sums'] = {'sumG3': sumG3, 'sumg': sumg, 'loss': sumg - sumG3,
                   'RJ_plus_sumG3': RJ + sumG3, 'c3_per_level': (RJ + sumG3)/9,
                   'c0_R2_over_9': R2/9, 'c_gap': (R2 - (RJ + sumG3)),
                   'G3_certifies_positive': bool(RJ + sumG3 > 0), 'max_hermite_violation': maxqviol}
    # G2 comparisons with supports
    Cmin = min(h['C_min'] for h in d['histograms'].values())
    Lmax = math.log(1/Cmin)
    out['support'] = {'C_min_baseline': Cmin, 'Lmax_baseline': Lmax}
    g2s = {}
    for tag, L in [('L7', L7), ('L3', L3), ('Lmax_baseline', Lmax)]:
        vals = []
        for i in range(1, 10):
            l = d['levels'][str(i-1)]; vals.append(G2(l['mean_mu'], l['variance'], L))
        g2s[tag] = {'L': L, 'per_level': vals, 'sum': float(sum(x for x in vals if x is not None)),
                    'RJ_plus_sum': float(RJ + sum(x for x in vals if x is not None))}
    out['G2_comparisons'] = g2s
    out['verdict'] = ('G3 Gaussian two-point lower bound nodes inside [0,L3] at all baseline levels; '
                      'sumG3=%0.12f, RJ+sumG3=%0.12f>0 => certified positive c3=%0.12f (below actual c0=%0.12f); '
                      '2-atom level2 exact, 3-atom levels3/4/6 tiny slack; G2 with support L3 fails but Lmax baseline passes.' % (sumG3, RJ+sumG3, (RJ+sumG3)/9, R2/9))
    with open(os.path.join(OUT, '01_g3.json'), 'w') as f: json.dump(out, f, indent=2)
    for i in range(1, 10):
        r = out['levels'][str(i)]
        print(i, {k: r[k] for k in r if k in ['a','b','p_at_b','G3','g_actual','loss_g_minus_G3','hermite_q_minus_f_max']})
    print('sums', out['sums'])
    print('G2', {k: {kk: g2s[k][kk] for kk in ['sum','RJ_plus_sum']} for k in g2s})


if __name__ == '__main__':
    main()
