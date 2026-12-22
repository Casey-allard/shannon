#!/usr/bin/env python3
"""Phase-65 w1 baseline verification and independent cross-checks."""
import sys, os, json, math, time, random
from pathlib import Path
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import n15eval as E
from phi_collision import phi as phi_scalar

HERE = Path(__file__).resolve().parent
MEMBER = HERE.parent
OUT = MEMBER / 'outputs'
OUT.mkdir(parents=True, exist_ok=True)

K0 = [[1,0,0,0,2,2,0,0,0,3,0,0,0,0,0],
      [0,1,0,0,0,0,2,5,4,0,0,4,0,0,0],
      [0,0,1,0,0,0,4,0,5,0,0,0,0,0,0],
      [0,0,0,1,0,4,6,5,6,0,2,0,0,0,0],
      [0,0,0,0,0,0,0,0,0,0,0,0,1,2,3]]

def main():
    out = {'phase': 65, 'member': 'c7-e-w1', 'task': 'global stochastic/anneal/evolution over rank5 hitting K<=F7^15'}
    # 1. baseline
    t0 = time.time()
    rk = E.rank_mod7(K0)
    bad = E.bad_count(K0)
    key = E.rref_key(K0, 15, 5)
    ev = E.Evaluator()
    r = ev.eval_key(key, want_levels=True)
    print('BASELINE rank', rk, 'bad', bad, 'D', r['D_size'])
    for k in ['R2', 'R_phi', 'R_J', 'R_full', 'HminusL', 'Ea', 'target', 'Z', 'C_full']:
        print('  ', k, repr(r[k]))
    out['baseline'] = {'K_identity_rows': [list(map(int, x)) for x in key], 'rank': rk,
                       'hitting_bad_16806': bad, 'D': r['D_size'],
                       **{k: r[k] for k in ['R2', 'R_phi', 'R_J', 'R_full', 'HminusL', 'Ea', 'target', 'Z', 'C_full']}}
    # expected values from brief / phase63
    exp = {'D': 459, 'R_phi': 0.7115789432432673, 'R2': 0.4153175780676195,
           'R_J': 0.3330457785412735, 'R_full': -0.0631534692015512,
           'HminusL': 1.4701731768522617}
    checks = {'D': r['D_size'] == exp['D'],
              'R_phi_1e-12': abs(r['R_phi'] - exp['R_phi']) < 1e-12,
              'R2_1e-12': abs(r['R2'] - exp['R2']) < 1e-12,
              'RJ_1e-12': abs(r['R_J'] - exp['R_J']) < 1e-12,
              'Rfull_1e-12': abs(r['R_full'] - exp['R_full']) < 1e-12,
              'HminusL_1e-12': abs(r['HminusL'] - exp['HminusL']) < 1e-12}
    print('baseline checks', checks)
    out['baseline_checks_vs_phase63_record'] = checks

    # 2. phi_np vs scalar phi on dense grid + random
    Cs = np.concatenate([np.linspace(1/7, 1.0, 2001), np.random.default_rng(1).uniform(1/7, 1.0, 2000)])
    pn = E.phi_np(Cs)
    ps = np.array([phi_scalar(float(c)) for c in Cs])
    d = np.max(np.abs(pn - ps))
    print('phi_np vs scalar max diff', d)
    out['phi_check'] = {'max_abs_diff': float(d), 'n_points': int(len(Cs)), 'pass': bool(d < 1e-13)}

    # 3. independent cross-check against Phase51 trie21.trie_eval (original code)
    prior = HERE.parents[3] / 'phase51' / 'pod_e_entropy' / 'members' / 'c7-e-w1' / 'scripts'
    # HERE = .../runs/phase65/pod_e_entropy/members/c7-e-w1/scripts
    # parents: [0]c7-e-w1 [1]members [2]pod_e_entropy [3]phase65 [4]runs
    prior = HERE.parents[4] / 'phase51' / 'pod_e_entropy' / 'members' / 'c7-e-w1' / 'scripts'
    cross = {}
    if prior.exists():
        sys.path.insert(0, str(prior))
        import trie21
        # trie21 imports entropy_lib/phi_collision from prior; okay (read-only)
        r15 = trie21.trie_eval('baseline', K0, 15, check_hit=True)
        print('trie21 baseline: hit', r15['hitting'], 'D', r15['D_size'], 'Rphi', r15['R_phi'], 'R2', r15['R2'], 'RJ', r15['R_J'], 'Rfull', r15['R_full'])
        cross['baseline'] = {k: r15[k] for k in ['hitting', 'D_size', 'R_phi', 'R2', 'R_J', 'R_full', 'HminusL', 'Ea', 'target', 'C_full']}
        cross['baseline_deltas'] = {k: float(r15[k] - r[k]) for k in ['R_phi', 'R2', 'R_J', 'R_full', 'HminusL']}
        cross['baseline_pass'] = bool(r15['hitting'] and r15['D_size'] == 459 and
                                      abs(r15['R_phi'] - r['R_phi']) < 1e-12 and
                                      abs(r15['R2'] - r['R2']) < 1e-12 and
                                      abs(r15['R_J'] - r['R_J']) < 1e-11 and
                                      abs(r15['R_full'] - r['R_full']) < 1e-12 and
                                      abs(r15['HminusL'] - r['HminusL']) < 1e-12)
        # also a mutated hitting candidate (single entry edit)
        Kmut = [row[:] for row in K0]
        Kmut[0][4] = 3   # entry change
        kk = E.rref_key(Kmut, 15, 5)
        rmut = ev.eval_key(kk) if kk is not None else None
        badm = E.bad_count(Kmut)
        print('mutant rank', E.rank_mod7(Kmut), 'bad', badm, 'rref!=K0', kk != key)
        if rmut is not None:
            rm2 = trie21.trie_eval('mut', [list(x) for x in kk], 15, check_hit=False)
            print('trie21 mutant: D', rm2['D_size'], 'Rphi', rm2['R_phi'], 'R2', rm2['R2'], 'hitting', badm == 0)
            cross['mutant'] = {'K_mut': [list(x) for x in kk], 'bad': badm,
                               'eval': {k: rmut[k] for k in ['D_size', 'R_phi', 'R2', 'R_J', 'R_full', 'HminusL']},
                               'trie21': {k: rm2[k] for k in ['D_size', 'R_phi', 'R2', 'R_J', 'R_full', 'HminusL']},
                               'deltas': {k: float(rm2[k] - rmut[k]) for k in ['R_phi', 'R2', 'R_J', 'R_full', 'HminusL']},
                               'pass': bool(abs(rm2['R_phi'] - rmut['R_phi']) < 1e-12 and
                                            abs(rm2['R2'] - rmut['R2']) < 1e-12 and
                                            abs(rm2['R_full'] - rmut['R_full']) < 1e-12)}
            rmut = None
    out['independent_trie21_crosscheck'] = cross

    # 4. order invariance check: permuting columns of K and D should give same D size & hitting & Rphi when order follows
    rng = np.random.default_rng(7)
    perm = list(map(int, rng.permutation(15)))
    Kp = [[row[perm[j]] for j in range(15)] for row in K0]
    keyp = E.rref_key(Kp, 15, 5)
    rp = ev.eval_key(keyp)
    # if we evaluate Kp in natural order, that's equivalent to evaluating K0 in order=inv? check
    # Dp = D permuted columns. Compute stats on K0's D with order = perm (since coordinate perm[j] moves to position j)
    rperm = ev.eval_key(key, order=perm)
    print('perm check: D', rp['D_size'], 'Rphi(Kp identity)', rp['R_phi'], 'Rphi(K0 order=perm)', rperm['R_phi'], 'bad', E.bad_count(Kp))
    out['column_permutation_equivalence'] = {
        'perm': perm, 'K_permuted_key': [list(x) for x in keyp],
        'D_identity': rp['D_size'], 'D_order': rperm['D_size'],
        'Rphi_identity': rp['R_phi'], 'Rphi_order': rperm['R_phi'],
        'R2_identity': rp['R2'], 'R2_order': rperm['R2'],
        'delta_Rphi': rp['R_phi'] - rperm['R_phi'],
        'delta_R2': rp['R2'] - rperm['R2'],
        'pass': bool(rp['D_size'] == rperm['D_size'] and abs(rp['R_phi'] - rperm['R_phi']) < 1e-12 and abs(rp['R2'] - rperm['R2']) < 1e-12)}
    out['wall'] = round(time.time() - t0, 2)
    with open(OUT / 'verify_baseline.json', 'w') as f:
        json.dump(out, f, indent=1)
    print('wrote', OUT / 'verify_baseline.json', 'wall', out['wall'])

if __name__ == '__main__':
    main()
