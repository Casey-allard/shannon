#!/usr/bin/env python3
"""Phase 30: analyze baseline n9 R2-min prefix collisions; local phi/order/line perturbations."""
import itertools, json, math, os, sys, time
import numpy as np
HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(HERE, 'outputs'); os.makedirs(OUT, exist_ok=True)
P = 7; U = 1.0 / (2.0 * math.cos(math.pi / 7.0)); TH = 7.0 / (1.0 + 2.0 * U); LN = math.log(1 / U)
D9 = np.array(list(itertools.product((0, 1, 6), repeat=9)), dtype=np.int16)
ac = np.sum(D9 != 0, axis=1); wD = (U ** ac).astype(float)


def phi(C):
    C = max(1 / 7, min(1.0, C)); best = float('inf')
    for m in range(1, 8):
        if abs(C - 1 / m) < 1e-12: best = min(best, math.log(m))
        if m == 1: continue
        for k in range(1, m):
            var = C / m - 1 / (m * m)
            if var < -1e-14: continue
            d = math.sqrt(max(0, var) / (k / m * (1 - k / m)))
            a = 1 / m - (k / m) * d; b = 1 / m + (1 - k / m) * d
            if a < -1e-12 or b < -1e-12: continue
            a = max(0, a); b = max(0, b); H = 0.0
            if b > 0: H -= k * b * math.log(b)
            if a > 0: H -= (m - k) * a * math.log(a)
            best = min(best, H)
    return best


def analyze_full(K):
    K = np.asarray(K, dtype=np.int64) % P
    mask = np.all((D9 @ K.T) % P == 0, axis=1); idx = np.where(mask)[0]
    wt = wD[idx]; Z = float(wt.sum()); prob = wt / Z; a = ac[idx]
    C = float(np.sum(prob * prob)); E = float(np.sum(prob * a)); target = E * LN
    ds = D9[idx]; n = 9; EC = np.zeros(n); Elog = np.zeros(n); Ephi = np.zeros(n); counts = []
    def rec(ids, level):
        if not ids: return
        bysym = {}
        for ii in ids:
            sym = int(ds[ii, level]); bysym[sym] = bysym.get(sym, 0.0) + float(prob[ii])
        tot = sum(bysym.values())
        if tot <= 0: return
        Cc = sum((v / tot) ** 2 for v in bysym.values())
        EC[level] += tot * Cc; Elog[level] += tot * (-math.log(Cc)); Ephi[level] += tot * phi(Cc)
        if len(counts) <= level: counts.append(0)
        counts[level] += 1
        if level + 1 < n:
            for sym in bysym: rec([ii for ii in ids if int(ds[ii, level]) == sym], level + 1)
    rec(list(range(len(idx))), 0)
    Rfull = -math.log(C) - target; RJ = float(-np.sum(np.log(EC)) - target)
    R2 = float(np.sum(Elog) - target); Rphi = float(np.sum(Ephi) - target)
    return {'K': K.tolist(), 'A_size': len(idx), 'Z': Z, 'C_full': C, 'E': E, 'target': target,
            'R_full': Rfull, 'R_J': RJ, 'R2': R2, 'R_phi': Rphi,
            'EC': EC.tolist(), 'Elog': Elog.tolist(), 'Ephi': Ephi.tolist(),
            'minus_ln_EC': (-np.log(EC)).tolist(), 'jensen_gap': (Elog + np.log(EC)).tolist(),
            'counts': counts}


def main():
    K0 = np.array([[4, 5, 0, 2, 5, 1, 1, 0, 0],
                   [5, 3, 4, 5, 5, 6, 6, 1, 1],
                   [0, 0, 0, 0, 0, 0, 1, 2, 3]], dtype=np.int64)
    out = {'HminusL9': 6 * math.log(7) - 9 * math.log(TH), 'baseline': analyze_full(K0)}
    base = out['baseline']
    out['baseline_checks'] = {'R2': base['R2'], 'Rphi': base['R_phi'], 'Ea': base['E'],
                              'Cfull': base['C_full'], 'target': base['target'], 'RJ': base['R_J'],
                              'Rfull': base['R_full'], 'D': base['A_size']}
    rng = np.random.default_rng(30)
    # coordinate permutations of baseline: sample 200
    perms = []
    for it in range(200):
        perm = rng.permutation(9); K = K0[:, perm]; rr = analyze_full(K)
        perms.append({'perm': [int(x) for x in perm], 'R2': rr['R2'], 'R_phi': rr['R_phi'], 'R_J': rr['R_J'],
                      'R_full': rr['R_full'], 'EC': rr['EC']})
    perms.sort(key=lambda x: x['R2'])
    out['random_orderings'] = {'count': 200, 'best_R2': perms[0], 'worst_R2': perms[-1],
                               'min_R2': min(x['R2'] for x in perms), 'max_R2': max(x['R2'] for x in perms),
                               'min_Rphi': min(x['R_phi'] for x in perms),
                               'min_RJ': min(x['R_J'] for x in perms),
                               'top5_R2': perms[:5]}
    # single-entry phi variations around baseline (phi is 3x2; K rows last3 columns phi)
    phi0 = K0[:2, 6:].T.copy()
    v1 = K0[0, :6]; v2 = K0[1, :6]; L = K0[2, 6:]
    neigh = []
    for i in range(3):
        for j in range(2):
            for delta in range(1, 7):
                ph = phi0.copy(); ph[i, j] = (ph[i, j] + delta) % P
                K = np.zeros((3, 9), dtype=np.int64); K[0, :6] = v1; K[1, :6] = v2
                K[0, 6:] = ph[:, 0]; K[1, 6:] = ph[:, 1]; K[2, 6:] = L
                rr = analyze_full(K)
                neigh.append({'entry': [i, j], 'delta': delta, 'R2': rr['R2'], 'R_phi': rr['R_phi']})
    neigh.sort(key=lambda x: x['R2'])
    out['phi_single_entry_neighbors'] = {'count': len(neigh), 'min_R2': neigh[0], 'max_R2': neigh[-1],
                                          'all_above_baseline': all(x['R2'] >= base['R2'] - 1e-12 for x in neigh),
                                          'top5': neigh[:5]}
    # random phi scan (hitting preserved by K6 hitting + row3 hitting)
    rows = []
    for it in range(1000):
        ph = rng.integers(0, 7, size=(3, 2))
        K = np.zeros((3, 9), dtype=np.int64); K[0, :6] = v1; K[1, :6] = v2
        K[0, 6:] = ph[:, 0]; K[1, 6:] = ph[:, 1]; K[2, 6:] = L
        rr = analyze_full(K)
        rows.append({'phi': ph.tolist(), 'R2': rr['R2'], 'R_phi': rr['R_phi'], 'R_J': rr['R_J'], 'R_full': rr['R_full'], 'A_size': rr['A_size']})
    rows.sort(key=lambda x: x['R2'])
    out['random_phi_scan'] = {'count': len(rows), 'min_R2_row': rows[0], 'max_R2': max(x['R2'] for x in rows),
                              'min_Rphi_row': min(rows, key=lambda x: x['R_phi']), 'top5_R2': rows[:5]}
    # eight hitting lines on row3 (keep phi)
    lines = [(1, 2, 3), (1, 2, 4), (1, 3, 2), (1, 3, 5), (1, 4, 2), (1, 4, 5), (1, 5, 3), (1, 5, 4)]
    lrows = []
    for L2 in lines:
        K = K0.copy(); K[2, 6:] = L2; rr = analyze_full(K)
        lrows.append({'L': L2, 'R2': rr['R2'], 'R_phi': rr['R_phi'], 'R_J': rr['R_J'], 'R_full': rr['R_full']})
    out['line_variations'] = lrows
    out['verdict'] = 'Baseline R2-near-zero is prefix cancellation between target and collision sum; single-entry phi neighbors and random phi/order samples summarized; no R2<=0 found in these samples.'
    with open(os.path.join(OUT, '01_r2_analysis.json'), 'w') as f:
        json.dump(out, f, indent=2)
    b = out['baseline']
    print('baseline', {k: b[k] for k in ['R2', 'R_phi', 'R_J', 'R_full', 'E', 'C_full', 'target', 'A_size']})
    print('EC', [round(x, 9) for x in b['EC']])
    print('Elog', [round(x, 9) for x in b['Elog']])
    print('minus_ln_EC', [round(x, 9) for x in b['minus_ln_EC']])
    print('jensen_gap', [round(x, 9) for x in b['jensen_gap']])
    print('sum terms', 'Elog', sum(b['Elog']), 'minus_lnEC', sum(b['minus_ln_EC']), 'R2', b['R2'])
    print('neighbors min', out['phi_single_entry_neighbors']['min_R2'], 'all_above', out['phi_single_entry_neighbors']['all_above_baseline'])
    print('random phi min', out['random_phi_scan']['min_R2_row'])
    print('order min', out['random_orderings']['min_R2'], 'minRphi', out['random_orderings']['min_Rphi'])
    print('line rows', lrows)


if __name__ == '__main__':
    main()
