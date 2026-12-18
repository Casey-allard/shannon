#!/usr/bin/env python3
"""Exact re-verification (own code, vlib.py) of every named n = 3, s = 3/5 point used by the seats:
witness S62, S65, p* (S87), B (S85), BLK = p1 (x) p2, S63 (marginals), S59 (marginals), S57 (theory),
plus p1 (n = 1) and the n = 2 S20 point that define T = m1 m2.

Writes v_points_s35.json.  Every assertion is an exact rational statement.
"""
import json
import sys
import time
from fractions import Fraction as Fr
from pathlib import Path

from vlib import S20, Point, Space, n1_global, sign

HERE = Path(__file__).resolve().parent
s = Fr(3, 5)
t0 = time.time()

# --- n = 1 and n = 2 factors -------------------------------------------------------------------------
P1 = n1_global(s)
assert P1.m == Fr(31, 101) and P1.strict_local_min, 'm1(3/5) != 31/101'
sp2 = Space(2, s)
P2 = Point(sp2, S20, 'S20')
assert P2.strict_local_min, 'S20 is not a strict local KKT minimiser at 3/5'
assert P2.m == Fr(143104, 1534511), P2.m
m1, m2 = P1.m, P2.m
T = m1 * m2
assert T == Fr(4436224, 154985611)
print('m1 = %s (support %s), m2(S20) = %s, T = %s = %.16g' % (m1, P1.S, m2, T, float(T)))

sp3 = Space(3, s)
SUP = {
    'S62_witness': [3, 18, 20, 29, 30, 34, 38, 39, 43, 48, 54, 57, 59, 64, 67, 73, 74, 98, 108, 117, 118, 127, 131, 132,
                    137, 139, 140, 142, 143, 152, 162, 171, 176, 178, 193, 194, 196, 205, 207, 214, 216, 218, 229, 231, 240,
                    258, 266, 268, 275, 276, 278, 280, 290, 292, 295, 300, 302, 305, 307, 310, 319, 337],
    'S65': [10, 20, 22, 23, 29, 30, 34, 39, 43, 45, 48, 54, 57, 59, 61, 64, 73, 74, 79, 98, 108, 117, 118, 127, 131, 132,
            137, 139, 140, 142, 152, 162, 171, 172, 176, 178, 193, 194, 196, 205, 207, 214, 216, 227, 229, 231, 240, 258, 266,
            268, 275, 276, 278, 280, 281, 283, 290, 292, 300, 301, 302, 304, 306, 319, 337],
    'pstar_S87': [9, 11, 22, 33, 34, 38, 45, 47, 49, 54, 55, 60, 61, 62, 69, 71, 73, 74, 78, 82, 83, 84, 85, 96, 100, 113,
                  120, 122, 127, 129, 136, 151, 152, 153, 160, 164, 165, 171, 173, 174, 175, 176, 178, 187, 189, 194, 195,
                  204, 209, 211, 227, 238, 240, 253, 254, 255, 257, 262, 264, 266, 267, 271, 272, 273, 274, 278, 279, 289,
                  290, 291, 293, 301, 302, 303, 306, 313, 318, 320, 321, 325, 327, 328, 330, 337, 338, 339, 342],
    'B_S85': [9, 11, 22, 33, 34, 38, 45, 47, 49, 54, 55, 60, 61, 62, 69, 71, 73, 74, 78, 82, 83, 84, 85, 96, 100, 113, 120,
              122, 127, 129, 136, 151, 152, 153, 160, 164, 165, 171, 173, 174, 175, 176, 178, 187, 189, 194, 195, 204, 209,
              211, 227, 238, 240, 253, 254, 255, 257, 262, 266, 267, 271, 272, 273, 274, 278, 286, 289, 290, 291, 293, 301,
              302, 303, 306, 318, 320, 321, 325, 327, 330, 335, 337, 338, 339, 342],
    'S63_highCC': [2, 3, 9, 18, 22, 24, 25, 35, 38, 49, 54, 60, 61, 69, 82, 83, 85, 96, 100, 113, 122, 126, 136, 151, 158,
                   160, 164, 173, 176, 187, 189, 194, 204, 209, 211, 217, 223, 227, 230, 234, 235, 240, 243, 255, 257, 267,
                   268, 270, 274, 284, 286, 287, 291, 299, 301, 302, 306, 321, 331, 334, 336, 337, 338],
    'S59_lowC1': [13, 15, 17, 24, 26, 28, 29, 40, 42, 47, 51, 53, 60, 62, 74, 76, 83, 87, 89, 105, 114, 123, 127, 128, 141,
                  146, 150, 159, 161, 174, 175, 181, 186, 193, 195, 197, 206, 219, 221, 231, 233, 249, 251, 260, 265, 266,
                  273, 280, 284, 285, 295, 296, 298, 305, 311, 318, 320, 331, 332],
    'S57_theory': [9, 14, 22, 26, 39, 45, 49, 54, 60, 69, 73, 83, 85, 89, 90, 96, 100, 113, 123, 127, 136, 151, 160, 164,
                   173, 174, 176, 187, 189, 202, 204, 214, 218, 225, 227, 231, 240, 254, 255, 256, 265, 267, 272, 278, 291,
                   293, 301, 305, 306, 318, 320, 322, 325, 328, 331, 337, 342],
}
pts = {k: Point(sp3, v, k) for k, v in SUP.items()}
# BLK = p1 (x) p2 as an exact product (coordinates: first = n=1 factor, last two = S20)
blk_support = [49 * a + i for a in P1.S for i in P2.S]
pts['BLK_p1xp2'] = Point(sp3, blk_support, 'BLK_p1xp2')
for a in P1.S:
    for i in P2.S:
        assert pts['BLK_p1xp2'].p[49 * a + i] == P1.p[a] * P2.p[i], 'BLK KKT solve is not the product'
assert pts['BLK_p1xp2'].m == T

out = {'s': '3/5', 'm1': str(m1), 'm2': str(m2), 'T': str(T), 'T_float': float(T), 'points': {}}
for name, P in pts.items():
    st = P.stats()
    lam, one = P.lambda_min_KT()
    assert abs(one - 1) < 1e-9
    # marginal energies and split gains
    mk = [P.marginal_energy((k,)) for k in range(3)]
    rest = {0: (1, 2), 1: (0, 2), 2: (0, 1)}
    mr = [P.marginal_energy(rest[k]) for k in range(3)]
    gains = [mk[k] * mr[k] - P.m for k in range(3)]
    rel = [1 - P.m / (mk[k] * mr[k]) for k in range(3)]
    prod3 = mk[0] * mk[1] * mk[2] - P.m
    dk = [mk[k] * mr[k] - T for k in range(3)]
    csb_viol = [(x, sp3.states[x], st['d'][x] - st['u'][x] ** 2) for x in P.S if st['d'][x] > st['u'][x] ** 2]
    csb1_margin = min(st['u'][x] ** 2 + st['g'][x] - st['d'][x] for x in P.S)
    csb1_viol_mass = sum(P.p[x] for x in P.S if st['d'][x] > st['u'][x] ** 2 + st['g'][x])
    csb_viol_mass = sum(P.p[x] for x in P.S if st['d'][x] > st['u'][x] ** 2)
    diag3 = {pat: float(v) for pat, v in st['qpat'].items() if sum(pat) == 3}
    rec = {
        'support': len(P.S), 'weights_positive': P.weights_positive, 'on_support_exact': P.on_support_exact,
        'min_off_slack': float(P.min_slack), 'n_off': len(P.slack), 'strict_compl': P.strict_compl,
        'W_SS_PD': P.W_SS_PD, 'n_pivots': len(P.pivots), 'strict_local_min': P.strict_local_min,
        'lambda_min_KT': lam,
        'm': float(P.m), 'm_minus_T': float(P.m - T), 'm_minus_T_sign': sign(P.m - T), 'm_over_T': float(P.m / T),
        'rel_m_minus_T_over_T': float((P.m - T) / T),
        'C1': float(st['C1']), 'C1_sign': sign(st['C1']), 'Theta': float(st['Theta']), 'Theta_sign': sign(st['Theta']),
        'E': float(st['E']), 'Vh': float(st['Vh']), 'uKu': float(st['uKu']), 'D': float(st['D']), 'R': float(st['R']),
        'x': float(st['x']), 'y': float(st['y']), 'x_plus_y': float(st['x'] + st['y']),
        'Gamma2': float(st['Gamma2']), 'X_CC': float(st['X']), 'Ei': [float(v) for v in st['Ei']],
        'sum_Ei2': float(sum(v * v for v in st['Ei'])), 'two_Vh': float(2 * st['Vh']),
        'kappa': float(st['kappa']), 'pos_part': float(st['pos_part']), 'kappa_over_pos': float(st['kappa'] / st['pos_part']),
        'q_a': [float(v) for v in st['qa']], 'q111': float(st['qpat'].get((1, 1, 1), 0)), 'q_diag': float(st['qdiag']),
        'q_a3_by_direction_pattern': {str(k): v for k, v in diag3.items()},
        'E_p_d': float(st['D'] - st['Vh']), 'Var_q_a': float(st['VarA']), 'Var_r': float(st['Var_r']),
        'mk': [float(v) for v in mk], 'mr': [float(v) for v in mr], 'gains': [float(v) for v in gains],
        'rel_gains': [float(v) for v in rel], 'prod3_minus_m': float(prod3), 'd_k': [float(v) for v in dk],
        'gains_all_positive': all(g > 0 for g in gains),
        'm_lt_m1_mrest_all': all(P.m < m1 * r for r in mr), 'm_lt_mk_m2_all': all(P.m < k * m2 for k in mk),
        'ratio_marg_product_over_m': [float(mk[k] * mr[k] / P.m) for k in range(3)],
        'CSB_violations': [(x, list(stt), float(v)) for x, stt, v in csb_viol],
        'CSB1_min_margin': float(csb1_margin), 'CSB1_violating_mass': float(csb1_viol_mass),
        'CSB_violating_mass': float(csb_viol_mass),
    }
    out['points'][name] = rec
    P._exact = dict(mk=mk, mr=mr, gains=gains, rel=rel, prod3=prod3, st=st)
    print('%-12s |S|=%3d strict=%s (wts>0 %s, slack>0 %s min %.3e, W_SS PD %s, %d pivots) lam_min=%.3e' % (
        name, len(P.S), P.strict_local_min, P.weights_positive, P.strict_compl, float(P.min_slack), P.W_SS_PD,
        len(P.pivots), lam))
    print('    m-T=%+.6e (sign %+d) (m-T)/T=%+.6f  C1=%+.10f Theta=%+.10f (sign %+d) R=%.10f D=%.10f Vh=%.6f x=%.4f y=%.4f'
          % (rec['m_minus_T'], rec['m_minus_T_sign'], rec['rel_m_minus_T_over_T'], rec['C1'], rec['Theta'],
             rec['Theta_sign'], rec['R'], rec['D'], rec['Vh'], rec['x'], rec['y']))
    print('    X=%.6f sumEi2=%.6f 2Vh=%.6f q(a)=%s q111=%.6f qdiag=%.4f kappa=%.4f kappa/pos=%.4f' % (
        rec['X_CC'], rec['sum_Ei2'], rec['two_Vh'], ['%.4f' % v for v in rec['q_a']], rec['q111'], rec['q_diag'],
        rec['kappa'], rec['kappa_over_pos']))
    print('    gains=%s rel=%s prod3-m=%.4e d_k=%s CSB1 margin=%.6f CSB1-viol mass=%.3f CSB viol states=%d' % (
        ['%.5e' % g for g in rec['gains']], ['%.5f' % g for g in rec['rel_gains']], rec['prod3_minus_m'],
        ['%.5e' % g for g in rec['d_k']], rec['CSB1_min_margin'], rec['CSB1_violating_mass'], len(csb_viol)), flush=True)

# ------------------------------------------------------------------------- exact assertions used in VERDICTS
W, PS, B, H, L, S57, S65 = (pts[k] for k in ('S62_witness', 'pstar_S87', 'BLK_p1xp2', 'S63_highCC', 'S59_lowC1',
                                             'S57_theory', 'S65'))
for P in pts.values():
    assert P.strict_local_min, P.name + ' is not a strict local KKT minimiser'
ex = {}
# marginals-1
w = W._exact
ex['witness_C1_negative'] = W.stats()['C1'] < 0
ex['witness_above_T'] = W.m > T
ex['witness_all_gains_positive'] = all(g > 0 for g in w['gains'])
ex['witness_below_half_intrinsic_lines'] = all(W.m < m1 * r for r in w['mr']) and all(W.m < k * m2 for k in w['mk'])
# marginals-2 bracket
stat = {'min gain': lambda e: min(e['gains']), 'max gain': lambda e: max(e['gains']), 'sum gain': lambda e: sum(e['gains']),
        'min rel': lambda e: min(e['rel']), 'max rel': lambda e: max(e['rel']), 'prod3-m': lambda e: e['prod3']}
br = {}
for k, f in stat.items():
    br[k] = [float(f(B._exact)), float(f(W._exact)), float(f(PS._exact)), f(B._exact) < f(W._exact) < f(PS._exact)]
ex['bracket_BLK_witness_pstar'] = br
ex['BLK_on_line'] = B.m == T
ex['pstar_below_line'] = PS.m < T
ex['BLK_C1_pos'] = B.stats()['C1'] > 0
ex['pstar_C1_pos'] = PS.stats()['C1'] > 0
# marginals-6
ex['S63_below_T'] = H.m < T
ex['S63_X_gt_witness_X'] = H.stats()['X'] > W.stats()['X']
ex['S63_C1_pos'] = H.stats()['C1'] > 0
# marginals-9 / spectral-9
ex['S59_below_T'] = L.m < T
ex['S59_C1_pos'] = L.stats()['C1'] > 0
ex['S59_Theta_pos'] = L.stats()['Theta'] > 0
# theory-8 and the cross-seat consequences of S57
ex['S57_below_T'] = S57.m < T
ex['S57_C1'] = float(S57.stats()['C1'])
ex['S57_C1_pos'] = S57.stats()['C1'] > 0
ex['S57_Theta_sign'] = sign(S57.stats()['Theta'])
ex['S57_C1_lt_S59_C1'] = S57.stats()['C1'] < L.stats()['C1']
ex['S57_X_gt_witness_X'] = S57.stats()['X'] > W.stats()['X']
ex['S57_y_gt_1'] = S57.stats()['y'] > 1
ex['S57_q111'] = float(S57.stats()['qpat'][(1, 1, 1)])
ex['S57_q111_lt_0.06'] = S57.stats()['qpat'][(1, 1, 1)] < Fr(6, 100)
ex['S57_D_gt_S59_R'] = S57.stats()['D'] > L.stats()['R']        # kills the Lemma A / Lemma B window
ex['S57_D'] = str(S57.stats()['D'])[:40]
ex['S59_R'] = float(L.stats()['R'])
# theory-3 exact values
ex['witness_D_minus_R_sign'] = sign(W.stats()['D'] - W.stats()['R'])
# identities asserted inside stats() for every point (C1 = Theta + 2Gamma = R - D, D = X - sum E_i^2, kappa form,
# D = 2q(a=2) + 6q(a=3) - E^2 = Vh + E_p[d], C1 = E_p[u^2 + g - d], tr K = 1/m)
ex['identities_asserted_at'] = list(pts)
out['exact_facts'] = ex
out['seconds'] = time.time() - t0
(HERE / 'v_points_s35.json').write_text(json.dumps(out, indent=1, default=str) + '\n')
print(json.dumps(ex, indent=1, default=str))
print('done in %.1f s' % (time.time() - t0))
sys.exit(0)
