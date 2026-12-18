#!/usr/bin/env python3
"""Exact re-solve of the lowest-Theta below-line point found by theta_descent_targeted.py at s = 123/200 (and of the
lowest one at s = 3/5): exact KKT validity, exact sign of m - T, exact Theta and C1 (rational), float lambda_min(K_T).
Usage: exact_theta_min_615.py"""
import importlib.util
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
spec = importlib.util.spec_from_file_location('sp', HERE / 'spectral_profile.py')
sp = importlib.util.module_from_spec(spec)
spec.loader.exec_module(sp)
for label, tag in (('123/200', '123_200'), ('3/5', '3_5')):
    s = sp.Fr(label)
    d = json.loads((HERE / ('theta_targeted_%s.json' % tag)).read_text())
    e = min(d['sub'], key=lambda e: e['end']['Theta'])
    p = sp.kkt_exact(sorted(e['end_support']), s)
    st = sp.exact_stats(p, s)                     # asserts exact KKT equalities, positivity and the C1 identities
    _, m1, m2 = sp.product_point(s)
    T = m1 * m2
    lam = sp.spectral(p, s)['lambda_min_KT']
    print('s=%s |S|=%d  m-T=%+.6e (exact sign %s)  min off-slack %.3e (>0: %s)  Theta=%+.6f (sign %s)  C1=%+.6f  y=%.4f  lambda_min(K_T)=%.3e'
          % (label, len(p), float(st['m'] - T), '-' if st['m'] < T else '+', float(st['min_slack']), st['min_slack'] > 0,
             float(st['Theta']), '+' if st['Theta'] > 0 else '-', float(st['C1']), float(st['D'] / (2 * st['Vh'])), lam))
