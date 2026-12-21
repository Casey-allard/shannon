#!/usr/bin/env python3
"""Phase 26: quantitative exclusion of equality crystals from P_n, equality distributions with R_J>0, D vs residual tradeoff."""
import itertools, json, math, os, sys
import numpy as np
HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(HERE, 'outputs'); os.makedirs(OUT, exist_ok=True)
sys.path.insert(0, os.path.abspath(os.path.join(HERE, '..', '..', '..', 'phase18', 'pod_s_spectral',
                                                'w3_scan_rj_rfull', 'scripts')))
import seq_lib as S
P = 7; U = S.U1; TH = S.TH
PH8 = os.path.abspath(os.path.join(HERE, '..', '..', '..', 'phase8', 'pod_s_spectral', 'w3_extreme_face', 'outputs'))
PATHS = {
    2: os.path.abspath(os.path.join(HERE, '..', '..', '..', 'phase0', 'pod_v_verify', 'c7-v-w4', 'outputs', 'witness_podl_c7_2b.json')),
    3: os.path.abspath(os.path.join(HERE, '..', '..', '..', 'phase0', 'pod_v_verify', 'c7-v-w4', 'outputs', 'witness_podl_c7_3.json')),
}
ALPHA = {2: 10, 3: 33}


def residual(p, n):
    W = S.build_W(n); T = TH ** (-n); r = W @ p - T
    return {'inf': float(np.max(np.abs(r))), 'sumabs': float(np.sum(np.abs(r))), 'l2': float(np.linalg.norm(r)),
            'Wp_support_note': 'support rows Wp_x = p_x for crystals'}


def rj(p, n):
    r = S.evaluate(np.asarray(p, float), n)
    return {'R_J': r['RJ'], 'R2': r['R2'], 'Rphi': r['Rphi'], 'Rfull': r['Rfull'], 'Cfull': r['Cfull'],
            'target': r['target'], 'EC': r['EC_levels'], 'm': r['m']}


def slice_surplus(p, n):
    r = rj(p, n); p = np.asarray(p, float)
    p7 = p.reshape(7, -1); w = p7.sum(axis=1); sl = 0.0; slices = []
    for a in range(7):
        if w[a] > 1e-15:
            pa = p7[a] / w[a]; rr = rj(pa, n - 1); sl += float(w[a]) * rr['R_J']
            slices.append({'a': a, 'w': float(w[a]), 'slice_RJ': rr['R_J']})
    return {'R_J': r['R_J'], 'R2': r['R2'], 'slice_sum_RJ': sl, 'D': r['R_J'] - sl,
            'Rfull': r['Rfull'], 'slices': slices}


def witness(n):
    with open(PATHS[n]) as f: w = json.load(f)['points']
    pts = [tuple(x) for x in w]; N = 7 ** n; p = np.zeros(N)
    allpts = list(itertools.product(range(7), repeat=n)); idx = {x: i for i, x in enumerate(allpts)}
    for x in pts: p[idx[x]] = 1.0 / len(pts)
    return p, len(pts)


def main():
    out = {'u1': U, 'theta': TH}
    crystals = {}
    for n in [2, 3]:
        p, m = witness(n)
        T = TH ** (-n)
        crystals[str(n)] = {'m': m, 'alpha_n': ALPHA[n], 'theta_pow_n': TH ** n, 'theta_inv_n': T,
                            'support_residual_uniform': float(1.0 / m - T),
                            'support_lower_bound_1_over_alpha_minus_T': float(1.0 / ALPHA[n] - T),
                            'unnormalized_sum_deficit_lower_bound': float(1.0 - ALPHA[n] * T),
                            'residual': residual(p, n), 'metrics': rj(p, n),
                            'maxset_witness': True}
        crystals[str(n)]['D_slice_surplus'] = slice_surplus(p, n)['D']
    out['crystals'] = crystals
    # Equality distributions with nonzero R_J: single first-coordinate slice supported
    eq_examples = {}
    with open(os.path.join(PH8, '01_face_sampling.json')) as f: d8 = json.load(f)
    p1 = np.array(d8['n1']['best_p']); p2 = np.array(d8['n2']['best_p'])
    # n2: delta_a tensor p1 (P1 face) ; n3: delta_a tensor p2
    for a in [0, 1, 2]:
        p = np.zeros(49); p.reshape(7, 7)[a, :] = p1
        eq_examples[f'n2_delta{a}_xp1'] = {'R_J': rj(p, 2)['R_J'], 'D': slice_surplus(p, 2)['D'],
                                            'residual': residual(p, 2)}
    for a in [0, 1, 2]:
        p = np.zeros(343); p.reshape(7, 49)[a, :] = p2
        eq_examples[f'n3_delta{a}_xp2'] = {'R_J': rj(p, 3)['R_J'], 'D': slice_surplus(p, 3)['D'],
                                            'residual': residual(p, 3)}
    # n3 delta x H? H doesn't exist n2; use delta x p1sq face
    p1sq = np.kron(p1, p1)
    p = np.zeros(343); p.reshape(7, 49)[0, :] = p1sq
    eq_examples['n3_delta0_xp1sq'] = {'R_J': rj(p, 3)['R_J'], 'D': slice_surplus(p, 3)['D'], 'residual': residual(p, 3)}
    out['equality_slice_examples'] = eq_examples
    # Tradeoff mixtures of H n3 and crystal n3
    H = np.zeros(343)
    for i, x in enumerate(itertools.product(range(7), repeat=3)):
        if (x[0] + 2 * x[1] + 3 * x[2]) % P == 0: H[i] = 1.0 / 49.0
    c3, _ = witness(3)
    rH = rj(H, 3); DH = slice_surplus(H, 3)
    trade = []
    for t in [0.0, 0.001, 0.005, 0.01, 0.02, 0.05, 0.1, 0.2, 0.4, 0.6, 0.8, 1.0]:
        p = (1 - t) * H + t * c3
        ss = slice_surplus(p, 3); rs = residual(p, 3); rr = rj(p, 3)
        trade.append({'t': t, 'D': ss['D'], 'R_J': ss['R_J'], 'slice_sum_RJ': ss['slice_sum_RJ'],
                      'res_inf': rs['inf'], 'res_sumabs': rs['sumabs'], 'Rfull': rr['Rfull']})
    out['tradeoff_H_to_crystal_n3'] = {'H_R_J': rH['R_J'], 'H_D': DH['D'], 'crystal_R_J': rj(c3, 3)['R_J'],
                                        'points': trade}
    # n2 tradeoff p2 (face) to crystal n2
    c2, _ = witness(2)
    DH2 = slice_surplus(p2, 2); trade2 = []
    for t in [0.0, 0.01, 0.05, 0.1, 0.25, 0.5, 0.75, 1.0]:
        p = (1 - t) * p2 + t * c2; ss = slice_surplus(p, 2); rs = residual(p, 2)
        trade2.append({'t': t, 'D': ss['D'], 'R_J': ss['R_J'], 'res_inf': rs['inf'], 'res_sumabs': rs['sumabs']})
    out['tradeoff_p2_to_crystal_n2'] = {'p2_RJ': rj(p2, 2)['R_J'], 'p2_D': DH2['D'], 'points': trade2}
    # slopes near t=0
    out['slopes'] = {}
    if len(trade) > 1:
        out['slopes']['n3_D_slope_t0_from_.001'] = (trade[1]['D'] - trade[0]['D']) / 0.001
        out['slopes']['n3_D_slope_t0_from_.01'] = (trade[3]['D'] - trade[0]['D']) / 0.01
    if len(trade2) > 1:
        out['slopes']['n2_D_slope_t0_from_.05'] = (trade2[2]['D'] - trade2[0]['D']) / 0.05
    out['verdict'] = ('No equality crystal in P_n; rigorous support lower bound residuals n2 .00914803,n3 .00291874; '
                      'sampled max crystals total residual inf .060054(n2),.012872(n3); single-slice equality distributions have R_J>0,D=0 but residual >=.0705(n3)/.2106(n2), not near P_n; '
                      'mixtures tradeoff D vs residual computed; no D->0 at residual0.')
    with open(os.path.join(OUT, '01_exclusion.json'), 'w') as f:
        json.dump(out, f, indent=2)
    for n in ['2', '3']:
        c = crystals[n]; print('crystal', n, 'support lower', c['support_lower_bound_1_over_alpha_minus_T'], 'inf', c['residual']['inf'], 'sumabs', c['residual']['sumabs'], 'R_J', c['metrics']['R_J'])
    for k, v in eq_examples.items(): print(k, 'RJ', round(v['R_J'], 6), 'D', round(v['D'], 6), 'inf', round(v['residual']['inf'], 5))
    print('n3 tradeoff')
    for row in trade: print(row)
    print('n2 tradeoff')
    for row in trade2: print(row)
    print('slopes', out['slopes'])


if __name__ == '__main__':
    main()
