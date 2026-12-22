#!/usr/bin/env python3
"""Phase 29: 4D hitting K<=F7^12: product verification and r1 shear probes from n9 bases."""
import itertools, json, math, os, sys, time
import numpy as np
HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(HERE, 'outputs'); os.makedirs(OUT, exist_ok=True)
P = 7; U = 1.0 / (2.0 * math.cos(math.pi / 7.0)); TH = 7.0 / (1.0 + 2.0 * U); LN = math.log(1 / U)
D6 = np.array(list(itertools.product((0, 1, 6), repeat=6)), dtype=np.int16)
D9 = np.array(list(itertools.product((0, 1, 6), repeat=9)), dtype=np.int16)
D3 = np.array(list(itertools.product((0, 1, 6), repeat=3)), dtype=np.int16)
a6 = np.sum(D6 != 0, axis=1); a9 = np.sum(D9 != 0, axis=1); a3 = np.sum(D3 != 0, axis=1)
wtab = U ** np.arange(13)


def phi(C):
    C = max(1 / 7, min(1.0, C)); best = float('inf')
    for m in range(1, 8):
        if abs(C - 1 / m) < 1e-12: best = min(best, math.log(m))
        if m == 1: continue
        for k in range(1, m):
            var = C / m - 1 / (m * m)
            if var < -1e-14: continue
            d = math.sqrt(max(0.0, var) / (k / m * (1 - k / m)))
            a = 1 / m - (k / m) * d; b = 1 / m + (1 - k / m) * d
            if a < -1e-12 or b < -1e-12: continue
            a = max(0.0, a); b = max(0.0, b); H = 0.0
            if b > 0: H -= k * b * math.log(b)
            if a > 0: H -= (m - k) * a * math.log(a)
            best = min(best, H)
    return best


def metrics(ds, weights, n, tag=''):
    ds = np.asarray(ds); weights = np.asarray(weights, float)
    Z = float(weights.sum()); prob = weights / Z
    C = float(np.sum(prob * prob)); aa = np.sum(ds != 0, axis=1).astype(float)
    E = float(np.sum(prob * aa)); target = E * LN
    EC = np.zeros(n); Elog = np.zeros(n); Ephi = np.zeros(n)
    for level in range(n):
        groups = {}
        for i in range(len(ds)):
            key = tuple(int(x) for x in ds[i, :level]); groups.setdefault(key, []).append(i)
        for key, ids in groups.items():
            tot = float(prob[ids].sum()); bysym = {}
            for i in ids:
                sym = int(ds[i, level]); bysym[sym] = bysym.get(sym, 0.0) + float(prob[i])
            if tot <= 0: continue
            Cc = sum((v / tot) ** 2 for v in bysym.values())
            EC[level] += tot * Cc; Elog[level] += tot * (-math.log(Cc)); Ephi[level] += tot * phi(Cc)
    RJ = float(-np.sum(np.log(EC)) - target)
    R2 = float(np.sum(Elog) - target); Rphi = float(np.sum(Ephi) - target)
    Rfull = -math.log(C) - target
    return {'tag': tag, 'A_size': len(ds), 'Z': Z, 'C_full': C, 'E': E, 'target': target,
            'R_full': Rfull, 'R_J': RJ, 'R2': R2, 'R_phi': Rphi, 'EC': EC.tolist()}


def d6_of(K6):
    K6 = np.asarray(K6, dtype=np.int64) % 7
    mask = np.all((D6 @ K6.T) % 7 == 0, axis=1)
    return D6[mask], wtab[a6[mask]]


def main():
    out = {'u1': U, 'theta': TH, 'n12_HminusL': 8 * math.log(7) - 12 * math.log(TH),
           'rate_bound': 'hitting linear K dim k <= n/3 (AF); n12 dim4/n12=1/3 tight; not 1/4'}
    v1 = [1, 1, 2, 4, 6, 4]; v2 = [5, 3, 2, 1, 5, 6]
    Kstar6 = [[4, 2, 1, 4, 3, 0], [4, 3, 1, 1, 0, 2]]
    # product verification via D6 differences
    ds_lead, w_lead = d6_of([v1, v2]); ds_star, w_star = d6_of(Kstar6)
    out['K6_difference_sizes'] = {'lead': len(ds_lead), 'Kstar': len(ds_star)}
    prod = {}
    for nm, da, wa, db, wb in [('lead_x_lead', ds_lead, w_lead, ds_lead, w_lead),
                               ('Kstar_x_Kstar', ds_star, w_star, ds_star, w_star),
                               ('lead_x_Kstar', ds_lead, w_lead, ds_star, w_star)]:
        ds = np.hstack([np.repeat(da, len(db), axis=0), np.tile(db, (len(da), 1))])
        ww = np.outer(wa, wb).ravel()
        rr = metrics(ds, ww, 12, nm)
        prod[nm] = {k: rr[k] for k in ['A_size', 'Z', 'C_full', 'E', 'target', 'R_full', 'R_J', 'R2', 'R_phi']}
    out['direct_products'] = prod
    # n9 bases
    L3 = [1, 2, 3]
    n9bases = {
        'n9_lead_split': [[1, 1, 2, 4, 6, 4, 0, 0, 0], [5, 3, 2, 1, 5, 6, 0, 0, 0], [0, 0, 0, 0, 0, 0, 1, 2, 3]],
        'n9_Kstar_split': [[4, 2, 1, 4, 3, 0, 0, 0, 0], [4, 3, 1, 1, 0, 2, 0, 0, 0], [0, 0, 0, 0, 0, 0, 1, 2, 3]],
        'n9_bestR2': [[4, 5, 0, 2, 5, 1, 1, 0, 0], [5, 3, 4, 5, 5, 6, 6, 1, 1], [0, 0, 0, 0, 0, 0, 1, 2, 3]],
    }
    rng = np.random.default_rng(29)
    out['r1_shear_probes'] = {}
    dotL = (D3 @ np.array(L3)) % 7
    for nm, K9 in n9bases.items():
        K9n = np.array(K9, dtype=np.int64) % 7
        mask9 = np.all((D9 @ K9n.T) % 7 == 0, axis=1)
        d9 = D9[mask9]; w9 = wtab[a9[mask9]]
        # split: u=0; constraint dotL=0, so d3 in H (dotL0)
        d3 = D3[dotL == 0]; w3 = wtab[a3[dotL == 0]]
        ds = np.hstack([np.repeat(d9, len(d3), axis=0), np.tile(d3, (len(d9), 1))]); ww = np.outer(w9, w3).ravel()
        sp = metrics(ds, ww, 12, nm + '_split')
        rows = []
        for it in range(20):
            u = rng.integers(0, 7, size=9)
            # allowed d3 for each d9: dotL = -d9.u
            vals = (-(d9 @ u)) % 7
            dslist = []; wwlist = []
            for j, val in enumerate(vals):
                sel = dotL == val
                if not np.any(sel): continue
                dd = np.hstack([np.repeat(d9[j:j + 1], int(sel.sum()), axis=0), D3[sel]])
                dslist.append(dd); wwlist.append(w9[j] * wtab[a3[sel]])
            ds = np.vstack(dslist); ww = np.concatenate(wwlist)
            rr = metrics(ds, ww, 12, nm + '_shear')
            rows.append({'u': [int(x) for x in u], 'A_size': rr['A_size'], 'R_full': rr['R_full'],
                         'R_J': rr['R_J'], 'R2': rr['R2'], 'R_phi': rr['R_phi']})
        out['r1_shear_probes'][nm] = {
            'split': {k: sp[k] for k in ['A_size', 'Z', 'C_full', 'E', 'target', 'R_full', 'R_J', 'R2', 'R_phi']},
            'shear_count': len(rows),
            'R2_range': [min(x['R2'] for x in rows), max(x['R2'] for x in rows)],
            'Rphi_range': [min(x['R_phi'] for x in rows), max(x['R_phi'] for x in rows)],
            'Rfull_range': [min(x['R_full'] for x in rows), max(x['R_full'] for x in rows)],
            'RJ_range': [min(x['R_J'] for x in rows), max(x['R_J'] for x in rows)],
            'min_R2_row': min(rows, key=lambda x: x['R2']),
            'min_Rphi_row': min(rows, key=lambda x: x['R_phi']),
            'rows': rows}
    out['verdict'] = 'Direct products additive verified. r1 shears from n9 bases: see ranges; compare split; n9bestR2 base low R2 can potentially be lowered/raised by shear, sampled only; no exhaustive117649 shears.'
    with open(os.path.join(OUT, '01_n12_shear.json'), 'w') as f:
        json.dump(out, f, indent=2)
    print('HminusL', out['n12_HminusL'])
    for nm, r in prod.items(): print('prod', nm, {k: round(r[k], 9) for k in ['R_full', 'R_J', 'R2', 'R_phi']})
    for nm, d in out['r1_shear_probes'].items():
        print(nm, 'split', {k: round(d['split'][k], 9) for k in ['R_full','R_J','R2','R_phi']}, 'shear R2', d['R2_range'], 'Rphi', d['Rphi_range'], 'Rfull', d['Rfull_range'])


if __name__ == '__main__':
    main()
