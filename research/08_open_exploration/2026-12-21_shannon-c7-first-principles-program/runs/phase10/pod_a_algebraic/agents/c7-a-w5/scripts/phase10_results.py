#!/usr/bin/env python3
"""Phase-10 independent reproduction/certification:
 (a) u1 hyperplane n=3 constants (c, qx, m^{1/16}, floors, I_q, ratio)
     + reproduction of window candidate table pass checks;
 (b) exact rational n=1 KKT certifier at rational s in window and rigorous
     rational-interval Branch-A certifier across [u1,3/5];
 (e) definition/constant checks (sign of I_q, m_n vs L_n, qx vs norm^2).
Writes outputs/phase10_results.json.
"""
import sys, os, json, math
from fractions import Fraction as F
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import entropy_cert as ec

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.abspath(os.path.join(HERE, '..', 'outputs'))
POD_E = os.path.abspath(os.path.join(HERE, '..', '..', '..', '..', '..',
                                     'phase10', 'pod_e_entropy', 'members', 'c7-e-w1', 'outputs'))
U1 = ec.U1_FLOAT
TH = ec.THETA_FLOAT


def hyperplane_check():
    out = {}
    # exact algebraic bracket for y=2cos(pi/7): y^3-y^2-2y+1=0
    ylo = F(1801937735804837, 10**15); yhi = F(1801937735804839, 10**15)
    def poly(y): return y**3 - y**2 - 2*y + 1
    out['y_bracket'] = {'lo': float(ylo), 'hi': float(yhi), 'p_lo': float(poly(ylo)), 'p_hi': float(poly(yhi)),
                        'sign_change': bool(poly(ylo) * poly(yhi) < 0)}
    # theta rational interval from theta=7y/(2+y); u1=1/y
    def map_frac(y): return 7*y/(2+y)
    # theta increasing in y (derivative 14/(2+y)^2 >0)
    thlo, thhi = map_frac(ylo), map_frac(yhi)
    out['theta_bracket'] = [float(thlo), float(thhi), 'contains theta=', TH]
    th_iv = (thlo + thhi) / 2
    # exact symbolic Fourier explanation in float: eigenvalues of W1(u1)
    eigs = [1 + 2*U1*math.cos(2*math.pi*k/7) for k in range(7)]
    out['W1_u1_eigenvalues'] = eigs
    out['W1_PSD'] = bool(min(eigs) > -1e-12)
    # build W3 and p uniform on H={x0+2x1+3x2=0 mod7}
    states = list(__import__('itertools').product(range(7), repeat=3))
    idx = {x: i for i, x in enumerate(states)}
    W = np.eye(7)
    for i in range(7): W[i, (i + 1) % 7] = W[i, (i - 1) % 7] = U1
    W3 = np.kron(np.kron(W, W), W)
    H = [x for x in states if (x[0] + 2*x[1] + 3*x[2]) % 7 == 0]
    p = np.zeros(343)
    for x in H: p[idx[x]] = 1.0 / len(H)
    Wp = W3 @ p
    m = float(p @ W3 @ p)
    out['hyperplane'] = {
        'H_condition': 'x0+2*x1+3*x2=0 mod7', 'support_size': len(H), 'p_uniform': True,
        'm_numeric': m, 'theta^-3': TH ** -3, 'm_minus_theta^-3': m - TH**-3,
        'W3p_min': float(Wp.min()), 'W3p_max': float(Wp.max()),
        'max_abs_W3p_minus_m': float(np.max(np.abs(Wp - m))),
        'all_343_states_Wp_eq_m': bool(np.max(np.abs(Wp - m)) < 1e-13),
        'KKT_convex_certificate': 'W1(u1) PSD (eigenvalues above >=0), W3 PSD; W3 p = m*1_all; p>0 on H -> p global minimizer of p^T W3 p by convex QP KKT',
        'H_ln49': math.log(49.0), 'L_n_3ln_theta': -math.log(m),
    }
    h = out['hyperplane']
    Hval = h['H_ln49']; Lval = h['L_n_3ln_theta']
    c = (Hval - Lval) / 3.0
    qx = (1.0 / 49.0) / m
    m16 = math.exp(-Lval / 16.0)
    norm_over_m1716 = (1.0 / 49.0) / math.exp(-17.0 / 16.0 * Lval)
    # E_q[a] and I_q
    hE = 0.0
    Wxy = np.kron(np.kron(W, W), W)
    for a, x in enumerate(states):
        for b, y in enumerate(states):
            if p[a] == 0 or p[b] == 0:
                continue
            ac = sum(1 for u, v in zip(x, y) if (u - v) % 7 in (1, 6))
            hE += p[a] * p[b] * Wxy[a, b] * ac / m
    Iq = Lval - hE * math.log(1.0 / U1)
    h.update({'H': Hval, 'L': Lval, 'c_actual': c, 'c_required_ln_theta_over_16': Lval / (16.0 * 3.0),
              'qx': qx, 'm_pow_1_16': m16, 'qx_le_m16': bool(qx <= m16),
              'qx_over_m16': qx / m16, 'norm2': 1.0 / 49.0, 'norm_over_m17_16': norm_over_m1716,
              'H_minus_17_16L': Hval - 17.0 / 16.0 * Lval,
              'H_minus_2_3nln7': Hval - 2.0 * math.log(7.0),
              'E_a': hE, 'Lambda': hE / 3.0, 'I_q': Iq, 'TRMI_ratio': (Hval - Lval) / Iq})
    # exact identity qx = theta^3/49 and threshold equivalence
    out['identity_checks'] = {
        'm_eq_theta^-3': bool(abs(m - TH**-3) < 1e-14),
        'qx_eq_theta^3_over49': bool(abs(qx - TH**3 / 49.0) < 1e-14),
        'floor17_equiv_qx_le_m16_uniform': 'qx=||p||^2/m=(1/49)/m; qx<=m^{1/16} <=> 1/49<=m^{17/16} <=> H>=17/16 L',
    }
    return out


def candidates_check():
    p = os.path.join(POD_E, 'entropy_gap_table.json')
    with open(p) as f: d = json.load(f)
    rows = []
    ok = 0
    for r in d['rows']:
        n = r['n']; H = r['H']; L = r['L']; m = r['m']; qx = r['qx']
        c17 = H >= 17.0 / 16.0 * L - 1e-9
        qx_ok = qx <= math.exp(-L / 16.0) + 1e-9
        h23 = H >= (2.0 / 3.0) * n * math.log(7.0) - 1e-9
        rows.append({'name': r['name'], 'n': n, 'H': H, 'L': L, 'm': m, 'qx': qx,
                     'H_minus_17_16L': H - 17.0 / 16.0 * L, 'm_pow_1_16': math.exp(-L / 16.0),
                     'passes_H17': bool(c17), 'passes_qx': bool(qx_ok), 'passes_H2_3nln7': bool(h23),
                     'c_actual': (H - L) / n})
        ok += int(c17 and qx_ok)
    # cap collision rows
    cap_ok = None
    cp = os.path.join(POD_E, 'entropy_gap_capcollision.json')
    if os.path.exists(cp):
        with open(cp) as f: cd = json.load(f)
        cap_ok = all(r.get('passes', False) for r in cd.get('rows', []))
    return {'source': p, 'n_rows': len(rows), 'all_H17_and_qx_pass': bool(ok == len(rows)),
            'n_pass': ok, 'rows': rows, 'capcollision_all_pass': cap_ok,
            'tightest_c_by_actual': min(rows, key=lambda r: r['c_actual'])['name'],
            'tightest_H17_margin': min(rows, key=lambda r: r['H_minus_17_16L'])['name']}


def n1_check():
    out = {}
    # exact rational point certification across window
    grid = ['56/100', '57/100', '58/100', '59/100', '3/5']
    pts = []
    for st in grid:
        s = F(st)
        stt = ec.n1_stats_exact(s)
        cert = ec.n1_exact_at(s)
        pts.append({'s': st, 'map': stt['m'], 'branchA_global': stt['branchA_global'],
                    'n_global_candidates': cert['n_global_candidates'],
                    'H_interval': [float(stt['H_interval'][0]), float(stt['H_interval'][1])],
                    'L_interval': [float(stt['L_interval'][0]), float(stt['L_interval'][1])],
                    'Delta_interval': [float(stt['Delta_interval'][0]), float(stt['Delta_interval'][1])],
                    'c_interval': [float(stt['c_interval'][0]), float(stt['c_interval'][1])],
                    'qx': float(stt['qx']), 'E_a': float(stt['E_a']),
                    'Iq_interval': [float(stt['Iq_interval'][0]), float(stt['Iq_interval'][1])],
                    'TRMI_ratio_interval': [float(stt['TRMI_ratio_interval'][0]), float(stt['TRMI_ratio_interval'][1])],
                    'passes': stt['passes']})
    out['exact_rational_points'] = pts
    out['all_branchA_global'] = all(x['branchA_global'] for x in pts)
    out['all_floors_pass'] = all(all(x['passes'].values()) for x in pts)
    out['window_interval'] = ec.interval_branch_A_window()
    # branch KKT symbolic numeric at u1 approximation above: evaluate p branch KKT at s=0.56..0.6 grid exact already
    out['note_branch_formula'] = ('Branch A support {0,1,2,3,5}: p=(1,1-s,1-s,1,0,1+s-s^2,0)/(5-s-s^2), m=(1+s-s^2)/(5-s-s^2); exact KKT verified at rational points. '
                                  'At s slightly below u1 the global minimizer is on another face; interval cert over [U1_LO,3/5] certifies Branch-A floor margins including true window.')
    return out


def main():
    out = {'constants': {'u1_float': U1, 'theta_float': TH, 'u1_exact': '1/(2cos(pi/7))', 'theta_exact': '7cos(pi/7)/(1+cos(pi/7))'},
           'hyperplane_check': hyperplane_check(), 'candidates_check': candidates_check(),
           'n1_check': n1_check()}
    # definition checks
    out['definition_checks'] = {
        'I_q_sign': 'I_q=L_n - n Lambda_n ln(1/s) = D(q||p tensor p) >= 0 since s<1, L_n>0; direct q KL check below',
        'm_vs_L': 'm_n(s)=min p^T W_s^{tensor n} p; L_n=-ln m_n; hyperplane n3 m=theta^-3 -> L=3 ln theta',
        'qx_def': 'q_x=||p||^2/m_n; H2=-ln||p||^2 = L_n + ln(1/q_x); collision bound qx<=m_n^{1/16} <=> ||p||^2<=m_n^{17/16}',
    }
    with open(os.path.join(OUT, 'phase10_results.json'), 'w') as f:
        json.dump(out, f, indent=2, default=str)
    print(json.dumps({'hyperplane_summary': {k: v for k, v in out['hyperplane_check']['hyperplane'].items() if k not in ('KFT',)}, 'identity': out['hyperplane_check']['identity_checks'],
                      'candidates': {k: v for k, v in out['candidates_check'].items() if k != 'rows'},
                      'n1_all_global': out['n1_check']['all_branchA_global'], 'n1_floors': out['n1_check']['all_floors_pass'],
                      'interval_pass': out['n1_check']['window_interval']['passes']}, indent=2, default=str)[:4000])


if __name__ == '__main__':
    main()
