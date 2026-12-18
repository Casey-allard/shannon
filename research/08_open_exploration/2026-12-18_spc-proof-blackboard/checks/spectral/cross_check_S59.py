#!/usr/bin/env python3
"""Spectral seat: independent exact replay of the marginals seat's below-line point S59 (n = 3, s = 3/5;
checks/marginals/exact_marginals.py), plus the spectral-seat diagnostics at it.

Two exact routes that share no code with the marginals seat: spectral_profile.kkt_exact/exact_stats (sympy QQ) and
verify_exact.stats (plain Fractions).  Reports the exact sign of m - T, Theta = 2 V_h - D and C1, then x, y, the K_T profile
(float), the local budget (CSB1-violating mass, E_p[d], mass with K(a=3|x) >= 0.1) and q(a=3).  Usage: cross_check_S59.py
"""
import importlib.util
from pathlib import Path

HERE = Path(__file__).resolve().parent


def load(name):
    spec = importlib.util.spec_from_file_location(name, HERE / (name + '.py'))
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


sp, ve, lb = load('spectral_profile'), load('verify_exact'), load('local_budget')
S59 = [13, 15, 17, 24, 26, 28, 29, 40, 42, 47, 51, 53, 60, 62, 74, 76, 83, 87, 89, 105, 114, 123, 127, 128, 141, 146,
       150, 159, 161, 174, 175, 181, 186, 193, 195, 197, 206, 219, 221, 231, 233, 249, 251, 260, 265, 266, 273, 280,
       284, 285, 295, 296, 298, 305, 311, 318, 320, 331, 332]
s = sp.Fr(3, 5)
p = sp.kkt_exact(S59, s)
st = sp.exact_stats(p, s)                                   # asserts exact KKT equalities, p > 0, C1 identities
_, m1, m2 = sp.product_point(s)
T = m1 * m2
m_ve, r_ve = ve.stats(S59)                                  # second exact route (plain Fractions, asserts slacks > 0)
assert m_ve == st['m'] and r_ve['C1'] == st['C1'] and r_ve['D'] == st['D'] and r_ve['Vh'] == st['Vh']
theta = 2 * st['Vh'] - st['D']
spec_ = sp.spectral(p, s)
loc = lb.local(p, s)
print('S59: |S|=%d  m-T=%+.6e (exact sign %s)  min off-slack %.3e  C1=%+.6f  Theta=%+.6e (exact sign %s)'
      % (len(p), float(st['m'] - T), '-' if st['m'] < T else '+', float(st['min_slack']), float(st['C1']), float(theta),
         '+' if theta > 0 else '-'))
print('     x=%.4f  y=%.4f  V_h=%.4f  D=%.4f  q(a=3)=%.4f  lambda_min(K_T)=%.3e  V_h share lambda>=.98: %.3f, <.05: %.3f'
      % (float(st['Kuu'] / st['Vh']), float(st['D'] / (2 * st['Vh'])), float(st['Vh']), float(st['D']), float(st['law_a'][3]),
         spec_['lambda_min_KT'], spec_['Vh_band_fractions']['0.98-1.00'], spec_['Vh_band_fractions']['0.00-0.05']))
print('     E_p[d]=%+.4f  CSB1-violating mass %.3f  CSB-violating mass %.3f  mass K(a=3|x)>=0.1: %.3f  diagonal-state mass %.3f'
      % (loc['E_p[d]'], loc['CSB1_violating_mass'], loc['CSB_violating_mass'], loc['mass_K(a=3)>=0.1'], loc['diagonal_state_mass']))
