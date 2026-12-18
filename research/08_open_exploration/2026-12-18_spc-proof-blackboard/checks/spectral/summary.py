#!/usr/bin/env python3
"""Spectral seat: aggregate spectral_profile.json, fiber_split.json, local_budget.json (and theta_descent_*.json if present)
into the tables of seats/spectral.md, and test which features separate the C1<0 basin from the below-line points.

For each feature F we report the witness value and the range of F over the below-line points at the same s
(p*, B and the 16 C1-adversarial SPC chain ends at s = 3/5; the 16 chain ends at s = 0.615).  A feature can carry a
threshold-type implication 'm <= T => C1 > 0' only if the basin values lie outside the below-line range.
Usage: summary.py summary.json
"""
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
prof = json.loads((HERE / 'spectral_profile.json').read_text())
fib = json.loads((HERE / 'fiber_split.json').read_text())
loc = json.loads((HERE / 'local_budget.json').read_text())


def feats(label, name):
    r, f, l = prof[label]['points'][name], fib[label]['points'][name], loc[label][name]
    return {'C1': r['C1'], 'A=2<u,(2I-K)u>': r['A'], 'D=Var-E': r['D'], 'V_h': r['Vh'], 'x=<u,Ku>/V_h': r['x'], 'y=D/(2V_h)': r['y'],
            'Theta': r['Theta'], 'q(a=3)': r['law_a'][3], 'max_ij Cov_q(a_i,a_j)': max(r['cov12'], r['cov13'], r['cov23']),
            'E_p[d] (cond. overdispersion)': l['E_p[d]'], 'mass K(a=3|x)>=0.1': l['mass_K(a=3)>=0.1'],
            'CSB1-violating mass': l['CSB1_violating_mass'], 'mean eig K_T': r['trace_KT'] / (r['support'] - 1),
            'lambda_min K_T': r['lambda_min_KT'], 'V_h share at lambda>=0.98': r['Vh_band_fractions']['0.98-1.00'],
            'V_h share at lambda<0.05': r['Vh_band_fractions']['0.00-0.05'], 'neg. Fourier energy': r['negative_energy'],
            'min split ratio m/(m(P_i)m(P_jk))': min(t['m/(m(P_i)m(P_jk))'] for t in f['splits']),
            'min F1 slack': min(t['F1_slack e_-i/(m2|P_i|^2)'] for t in f['splits']),
            'min F2 slack': min(t['F2_slack e_-jk/(m1|P_jk|^2)'] for t in f['splits']),
            'max cross-split Cov': max(t['Cov_q(a_i, a_j + a_k)'] for t in f['splits']), '(m-T)/T': r['m_minus_T'] / prof[label]['T'],
            'support': r['support']}


out = {}
for label, basin in (('3/5', ['S62_witness', 'S65']), ('123/200', ['free_end_00', 'free_end_01'])):
    below = [n for n, r in prof[label]['points'].items() if r['below_T'] and n != 'product_p1xp2']
    rows = {}
    F = {n: feats(label, n) for n in below + basin}
    for key in F[basin[0]]:
        lo, hi = min(F[n][key] for n in below), max(F[n][key] for n in below)
        vals = [F[b][key] for b in basin]
        sep = all(v < lo or v > hi for v in vals)
        rows[key] = {'basin': vals, 'below_min': lo, 'below_max': hi, 'separates': sep}
    out[label] = {'n_below': len(below), 'features': rows}
    print('\n== s = %s: basin %s vs %d below-line points' % (label, basin, len(below)))
    for key, v in rows.items():
        print('  %-36s basin %-22s below [%+.4f, %+.4f]  %s' % (key, ' '.join('%+.4f' % t for t in v['basin']), v['below_min'], v['below_max'],
                                                              'SEPARATES' if v['separates'] else 'inside/overlaps'))
for tag in ('3_5', '123_200'):
    f = HERE / ('theta_targeted_%s.json' % tag)
    if f.exists():
        d = json.loads(f.read_text())
        out['theta_targeted_' + tag] = {'s': d['s'], 'T': d['T'], 'chains': len(d['sub']), 'sub_min_Theta': d['sub_min_Theta'],
                                         'sub_min_C1_seen': d['sub_min_C1_seen'],
                                         'ends': [[e['end']['Theta'], e['end']['C1'], e['end']['y'], e['end']['m'] - d['T'], e['steps']] for e in d['sub']]}
        print('\ntheta targeted', tag, json.dumps(out['theta_targeted_' + tag]))
    f = HERE / ('theta_descent_%s.json' % tag)
    if f.exists():
        d = json.loads(f.read_text())
        out['theta_descent_' + tag] = {k: d[k] for k in ('s', 'T', 'pool_size', 'pool_below_T', 'sub_min_Theta', 'sub_min_C1_seen', 'free_min_Theta')}
        below_pool = [r for r in d['pool'] if r[0] <= d['T']]
        out['theta_descent_' + tag]['pool_below_min_Theta'] = min(r[2] for r in below_pool)
        out['theta_descent_' + tag]['pool_below_max_y'] = max(r[4] for r in below_pool)
        out['theta_descent_' + tag]['pool_all_max_y'] = max(r[4] for r in d['pool'])
        print('\ntheta descent', tag, json.dumps(out['theta_descent_' + tag]))
Path(sys.argv[1]).write_text(json.dumps(out, indent=1) + '\n')
