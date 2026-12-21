#!/usr/bin/env python3
"""Exact recomputation of TRMI(1/8) at the n=2 crystal phase s=0.70..0.95.
The crystal points are Stage-30 certified GLOBAL (Parrilo-K1 + KKT-MILP; see w4
phase-1 n2_crystal_exact.json note).  We solve the 13-state KKT system over Q,
recompute E_q[a] exactly and certify G=H+ln m-(1/8)Iq < 0 with rational log bounds.
"""
import sys, os, json, math
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fractions import Fraction as F
from entropy_lib import kkt_solve_support, states, OUT, REPO
from exact_ineq_check import log_linear_sign

W4 = REPO / 'research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase1/pod_e_entropy/members/c7-e-w4/outputs/n2_crystal_exact.json'
J = json.loads(W4.read_text())
S = J['support']
Sset = set(S)
st = states(2)
def a_xy(i, j):
    a = 0
    for u, v in zip(st[i], st[j]):
        d = (u - v) % 7
        if d in (1, 6): a += 1
        elif d != 0: return None
    return a

out = []
for row in J['results']:
    s = F(row['s'][0], row['s'][1])
    sol = kkt_solve_support(2, s, S)
    assert sol is not None
    pex, m = sol
    # exact E = sum p_x p_y s^a a / m
    Enum = F(0)
    for i in S:
        for j in S:
            a = a_xy(i, j)
            if a is None: continue
            Enum += pex[i] * pex[j] * (s ** a) * a
    E = Enum / m
    # H+ln m = -sum p ln p + ln m ; G = H+ln m - beta*(E ln s - ln m)
    beta = F(1, 8)
    coeffs = [(-v, v) for v in pex.values()]
    coeffs += [(F(-beta) * E, s), (F(1) + beta, m)]
    # Wait: H+ln m - beta*(E ln s - ln m) = -sum p ln p + (1+beta) ln m - beta E ln s
    lo, hi = log_linear_sign(coeffs)
    H = -sum(float(v) * math.log(float(v)) for v in pex.values())
    Iq = float(E) * math.log(float(s)) - math.log(float(m))
    Delta = (H + math.log(float(m))) / 2
    ratio = Delta / (Iq / 2)
    rec = dict(s=str(s), s_float=float(s), support_size=len(S),
               m=str(m), m_float=float(m), Lambda=float(E) / 2, E=str(E),
               H=H, Delta=Delta, Iq=Iq, Iq_over_2=Iq / 2,
               TRMI_ratio=ratio,
               beta_max_supported=ratio,
               G_upper_float=float(hi), G_lower_float=float(lo),
               G_positive_certified=bool(lo > 0), G_negative_certified=bool(hi < 0),
               TRMI_1_8_holds=bool(lo > 0),
               w4_H=row['H'], w4_Delta=row['Delta'], w4_Lambda=row['Lambda'],
               H_match=abs(H - row['H']) < 1e-12, Delta_match=abs(Delta - row['Delta']) < 1e-12)
    out.append(rec)
    print('n=2 crystal s=%s m=%s E=%s ratio=%.8f G in [%.6g,%.6g] TRMI holds=%s' % (
        s, m, E, ratio, float(lo), float(hi), rec['TRMI_1_8_holds']), flush=True)
(OUT / 'crystal_global_trmi.json').write_text(json.dumps({'note': J['note'], 'support': S, 'points': out}, indent=1) + '\n')
print('wrote', OUT / 'crystal_global_trmi.json')
