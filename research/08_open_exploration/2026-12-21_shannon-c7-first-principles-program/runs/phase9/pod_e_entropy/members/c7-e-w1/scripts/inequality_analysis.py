#!/usr/bin/env python3
"""Assemble all computed minimisers, evaluate the proposed two-replica inequality and
secondary candidate ratios, and record exact scaling obstructions.

Main candidate (TRMI):
    Delta_n(s) >= beta * I_q(X;Y) / n   for all global minimisers p at s in [u1, 3/5],
with beta = 1/8 (also tested: beta = 1/7).  Here I_q is the mutual information of the
two-replica law q(x,y)=p_x p_y W_s(x,y)^{tensor n}/m_n(s); I_q is O(n), so the /n is
essential and makes the inequality closed under products (tensorisation).
"""
import sys, os, math, json
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fractions import Fraction as F
import numpy as np
from entropy_lib import (U1, THETA, OUT, REPO, features, kkt_solve_support, tensor_W, adj_count_matrix)

def load():
    n1 = json.loads((OUT / 'n1_exact.json').read_text())
    n2 = json.loads((OUT / 'n2_minimizers.json').read_text())
    n3 = json.loads((OUT / 'n3_minimizers.json').read_text())
    rows = []
    # n=1 rows
    for r in n1['rational_grid']:
        rows.append(dict(n=1, s=r['s'], s_exact=r['s_exact'], source='n1_exact (' + r['s_exact'] + ')',
                         H=r['H'], Delta=r['Delta'], Lambda=r['Lambda'], E=r['E'], Vh=r['Vh'],
                         Vara=r['Vara'], Varr=r['Varr'], Theta=r['Theta'], C1=r['C1'], Phi=r['Phi'],
                         Iq=r['Iq'], HYX=r['HYX'], qx=r['qx'], IXa=r.get('IXa'), Ha=r.get('Ha'), m=r['m']))
    fu = n1['features_u1']
    rows.append(dict(n=1, s=U1, s_exact='u1', source='n1_exact u1 (Branch A vertex)', **{k: float(fu[k]) for k in
                         ['H','Delta','Lambda','E','Vh','Vara','Varr','Theta','C1','Phi','Iq','HYX','qx','IXa','Ha','m']}))
    # n=2 rows
    for o in n2:
        f = o['features']
        rows.append(dict(n=2, s=o['s'], s_exact=o['s_exact'], source='n2_minimizers', **{k: f[k] for k in
                         ['H','Delta','Lambda','E','Vh','Vara','Varr','Theta','C1','Phi','Iq','HYX','qx','IXa','Ha','m']}))
    # n=3 rows
    f = n3['u1']['features']
    rows.append(dict(n=3, s=U1, s_exact='u1', source='n3_minimizers u1 (structured p1(x)p2)', **{k: f[k] for k in
                         ['H','Delta','Lambda','E','Vh','Vara','Varr','Theta','C1','Phi','Iq','HYX','qx','IXa','Ha','m']}))
    for o in n3['grid']:
        f = o['features']
        rows.append(dict(n=3, s=o['s'], s_exact=str(F(o['s']).limit_denominator(1000)), source='n3_minimizers', **{k: f[k] for k in
                         ['H','Delta','Lambda','E','Vh','Vara','Varr','Theta','C1','Phi','Iq','HYX','qx','IXa','Ha','m']}))
    f = n3['s1']['features']
    rows.append(dict(n=3, s=1.0, s_exact='1', source='n3_minimizers s=1 (uniform 33-code)', **{k: f[k] for k in
                         ['H','Delta','Lambda','E','Vh','Vara','Varr','Theta','C1','Phi','Iq','HYX','qx','IXa','Ha','m']}))
    rows.sort(key=lambda r: (r['n'], r['s']))
    return rows

def add_ratios(r):
    n = r['n']; D = r['Delta']; Iq = r['Iq']; E = r['E']; Vara = r['Vara']; Varr = r['Varr']; Vh = r['Vh']
    eta = 1.0 - r['qx']; IXa = r.get('IXa'); Ha = r.get('Ha')
    def div(a, b): return (a / b) if (b is not None and b > 0) else None
    rr = dict(
        Delta=float(D),
        Delta_over_Iq_unscaled=div(D, Iq),
        Delta_over_Iq_per_n=div(D, Iq / n),
        Delta_over_Vara_per_n=div(D, Vara / n),
        Delta_over_Varr_per_n=div(D, Varr / n),
        Delta_over_Vh_per_n=div(D, Vh / n),
        Delta_over_E_per_n=div(D, E / n),
        Delta_over_eta_per_n=div(D, eta / n),
        Delta_over_IXa=div(D, IXa),
        Delta_over_Ha_per_n=div(D, (Ha / n) if Ha is not None else None),
        Var_q_a_per_n=float(Vara / n), Var_p_h_per_n=float(Vh / n), Var_q_r_per_n=float(Varr / n),
        E_per_n=float(E / n), eta_per_n=float(eta / n), Iq_per_n=float(Iq / n), IXa=IXa,
    )
    r['ratios'] = rr
    r['TRMI_1_8_holds'] = bool(D >= (1.0 / 8.0) * Iq / n)
    r['TRMI_1_7_holds'] = bool(D >= (1.0 / 7.0) * Iq / n)
    r['in_window'] = bool(U1 - 1e-9 <= r['s'] <= 0.6 + 1e-9)
    return r

def main():
    rows = [add_ratios(r) for r in load()]
    out = dict(candidate='TRMI(beta): Delta_n(s) >= beta * I_q(X;Y)/n on s in [u1,3/5]',
               beta=0.125, beta_variant=1.0/7.0, rows=rows)
    # min ratios over window and all rows
    win = [r for r in rows if r['in_window']]
    out['window_summary'] = {}
    for key in ['Delta_over_Iq_per_n', 'Delta_over_Vara_per_n', 'Delta_over_Varr_per_n',
                'Delta_over_Vh_per_n', 'Delta_over_eta_per_n', 'Delta_over_E_per_n', 'Delta_over_IXa']:
        vals = [(r['ratios'][key], r['n'], r['s']) for r in win if r['ratios'][key] is not None]
        vals.sort()
        out['window_summary'][key] = dict(min=vals[0][0], at_n=vals[0][1], at_s=vals[0][2],
                                           max=vals[-1][0], at_n_max=vals[-1][1], at_s_max=vals[-1][2],
                                           all_positive=bool(vals and vals[0][0] > 0))
    out['TRMI_1_8_all_window_hold'] = bool(all(r['TRMI_1_8_holds'] for r in win))
    out['TRMI_1_7_all_window_hold'] = bool(all(r['TRMI_1_7_holds'] for r in win))
    out['TRMI_1_8_failures_outside_window'] = [
        dict(n=r['n'], s=r['s'], Delta=r['Delta'], Iq_over_n=r['Iq'] / r['n'],
             ratio=r['ratios']['Delta_over_Iq_per_n']) for r in rows if not r['in_window'] and not r['TRMI_1_8_holds']]
    out['TRMI_1_8_holds_outside_window'] = [
        dict(n=r['n'], s=r['s'], ratio=r['ratios']['Delta_over_Iq_per_n']) for r in rows if not r['in_window'] and r['TRMI_1_8_holds']]
    # table at s=3/5
    tab = []
    for n in (1, 2, 3):
        r = [x for x in rows if x['n'] == n and abs(x['s'] - 0.6) < 1e-9][0]
        tab.append(dict(n=n, Delta=r['Delta'], Iq=r['Iq'], Iq_over_n=r['Iq'] / n,
                        ratios={k: r['ratios'][k] for k in ['Delta_over_Iq_unscaled', 'Delta_over_Iq_per_n',
                               'Delta_over_Vara_per_n', 'Delta_over_Varr_per_n', 'Delta_over_Vh_per_n',
                               'Delta_over_E_per_n', 'Delta_over_eta_per_n', 'Delta_over_IXa']}))
    out['s_three_fifths_table'] = tab
    # scaling obstruction constants
    theta_u1 = THETA * U1
    L0 = math.log(theta_u1)
    out['scaling'] = dict(
        theta=THETA, u1=U1, theta_times_u1=theta_u1, L0_ln_theta_u1=L0,
        Delta_upper_bound=math.log(3.0), Delta_upper_bound_note='Delta_n(s) <= ln 3 for all n and s in [u1,1] (H<=n ln7, m<=((1+2s)/7)^n)',
        Iq_lower_bound_linear='I_q(X;Y)/n >= ln(theta*u1) = %.12f' % L0,
        threshold_n_unscaled_1_8=math.log(3.0) / ((1.0 / 8.0) * L0),
        threshold_n_unscaled_general='n > ln 3 / (beta * ln(theta*u1)) refutes Delta_n >= beta I_q',
    )
    # identity verification on every row: Delta=(H-H2)/n+ln(1/qx)/n, Iq=H(p)-H(Y|X)=2H(p)-H(q)
    ident = []
    for r in rows:
        H = r['H']; n = r['n']; qx = r['qx']
        H2 = -math.log((qx * r['m']) / 1.0) if False else None
        # ||p||^2 = qx*m  -> H2 = -ln(qx*m)
        H2 = -math.log(qx * r['m'])
        lhs = (H - H2) / n + math.log(1.0 / qx) / n
        ident.append(abs(lhs - r['Delta']))
    out['identity_max_abs_error_Delta_H_H2'] = float(max(ident))
    out['identity_max_abs_error_Iq'] = float(max(abs(r['Iq'] - r['HYX'] - 2 * r['H']) if False else abs(r['Iq'] - (r['H'] - r['HYX'] - r['H'])) for r in rows))
    # better: Iq == H(p) - H(Y|X)  (check)
    out['identity_max_abs_error_Iq_eq_H_minus_HYX'] = float(max(abs(r['Iq'] - (r['H'] - r['HYX'])) for r in rows))
    # Local KKT (non-global) test at n=2, s=3/5, support 18 (W3 local point)
    S18 = [4,6,8,9,11,14,18,20,23,25,27,29,34,38,39,41,43,44]
    sol = kkt_solve_support(2, F(3, 5), S18)
    local_rows = []
    if sol is not None:
        pex, mex = sol
        pv = np.zeros(49)
        for i, v in pex.items(): pv[i] = float(v)
        fl = features(pv, 0.6, 2)
        rec = dict(kind='n=2,s=3/5,local KKT support18 (non-global; m=0.0941024377 > m_global=0.0932570702)',
                   exact_m=str(mex), m=float(mex), **{k: fl[k] for k in ['H','Delta','Lambda','E','Vh','Vara','Varr','Theta','C1','Phi','Iq','HYX','qx','IXa','Ha']})
        rec['ratio_TRMI'] = rec['Delta'] / (rec['Iq'] / 2)
        rec['Delta_over_Vara_per_n'] = rec['Delta'] / (rec['Vara'] / 2)
        rec['TRMI_1_8_holds'] = bool(rec['ratio_TRMI'] >= 1.0 / 8.0)
        local_rows.append(rec)
    # n=3 non-global saved product branch at s=.6 (m=0.028623457 > m*=0.0284379907)
    z = np.load(REPO / 'research/07_mechanism_campaigns/operation_c7_crash/phase1/itgap-proof/minimizers_grid.npz')
    fl = features(z['p3_0.600000'], 0.6, 3)
    rec = dict(kind='n=3,s=3/5,non-global KKT product branch (saved grid p3_0.600000; m=0.028623457 > m*)',
               m=float(z['p3_0.600000'] @ tensor_W(0.6, 3) @ z['p3_0.600000']),
               **{k: fl[k] for k in ['H','Delta','Lambda','E','Vh','Vara','Varr','Theta','C1','Phi','Iq','HYX','qx','IXa','Ha']})
    rec['ratio_TRMI'] = rec['Delta'] / (rec['Iq'] / 3)
    rec['Delta_over_Vara_per_n'] = rec['Delta'] / (rec['Vara'] / 3)
    rec['TRMI_1_8_holds'] = bool(rec['ratio_TRMI'] >= 1.0 / 8.0)
    local_rows.append(rec)
    out['non_global_local_KKT_checks'] = local_rows
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / 'inequality_tests.json').write_text(json.dumps(out, indent=1) + '\n')
    # stdout summary
    print('window summary:')
    for k, v in out['window_summary'].items():
        print(' ', k, 'min=%.6f at n=%d s=%.4f; max=%.6f; all_positive=%s' % (v['min'], v['at_n'], v['at_s'], v['max'], v['all_positive']))
    print('TRMI(1/8) all window holds:', out['TRMI_1_8_all_window_hold'], '| TRMI(1/7):', out['TRMI_1_7_all_window_hold'])
    print('s=3/5 table:')
    for t in tab:
        print(' n=%d Delta=%.8f Iq=%.8f Iq/n=%.8f unscaled=%.5f MI/n=%.5f Vara/n=%.5f Varr/n=%.5f Vh/n=%.5f eta/n=%.5f' % (
            t['n'], t['Delta'], t['Iq'], t['Iq_over_n'], t['ratios']['Delta_over_Iq_unscaled'],
            t['ratios']['Delta_over_Iq_per_n'], t['ratios']['Delta_over_Vara_per_n'], t['ratios']['Delta_over_Varr_per_n'],
            t['ratios']['Delta_over_Vh_per_n'], t['ratios']['Delta_over_eta_per_n']))
    print('scaling:', out['scaling'])
    print('TRMI(1/8) failures outside window:', out['TRMI_1_8_failures_outside_window'])
    print('local KKT:', [(r['kind'][:30], round(r['ratio_TRMI'], 4), r['TRMI_1_8_holds']) for r in local_rows])
    print('identity residuals Delta:', out['identity_max_abs_error_Delta_H_H2'],
          'Iq:', out['identity_max_abs_error_Iq_eq_H_minus_HYX'])
    print('wrote', OUT / 'inequality_tests.json')

if __name__ == '__main__':
    main()
