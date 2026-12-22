import sys, json, time, os
from decimal import Decimal, getcontext
sys.path.insert(0, 'scripts')
import numpy as np, audit_lib as al, p81_lib as p81, audit_fast_p81 as af
from audit_fast_p81 import trie_decimal_fast

W1 = '../c7-e-w1/outputs/exhaustive_n27c_all.json'
r21, _ = al.rref_mod7(p81.K21_D7721)
D21 = al.build_D_mitm(r21, split_left=10)
r6, _ = al.rref_mod7(p81.K6_BEST)
D6 = al.build_D_mitm(r6, split_left=3)

# baseline exact n21 Decimal120 from factor crosscheck
fac = json.load(open('outputs/ptc_phase81_factor_decimal_crosscheck.json'))
base21 = Decimal(fac['results']['120']['d21']['R_phi'])
base27 = Decimal(fac['results']['120']['factor_sums']['R_phi'])
d6id = Decimal(fac['results']['120']['d6']['R_phi'])

# gather n27 orders with reported Rphi from w1 outputs
cands = []
for fn in [W1, '../c7-e-w1/outputs/exhaustive_n21.json']:
    if not os.path.exists(fn):
        continue
    j = json.load(open(fn))
    for e in j.get('top20', []):
        o = e.get('order')
        if isinstance(o, list) and len(o) in (21, 27) and sorted(o) == list(range(len(o))):
            cands.append({'file': fn, 'space': j.get('space'), 'reported_R_phi': e.get('R_phi'), 'order': o})

uniq = {}
for c in cands:
    o = c['order']
    if len(o) == 27:
        o21 = [x for x in o if x < 21]
        o6 = [x - 21 for x in o if x >= 21]
    else:
        o21 = list(o)
        o6 = list(range(6))
    k = tuple(o21)
    if k not in uniq:
        uniq[k] = {'order21': list(o21), 'order6': list(o6), 'sources': []}
    uniq[k]['sources'].append({'file': c['file'], 'space': c['space'], 'reported_R_phi': c['reported_R_phi'], 'order': o})

out = {'baseline_n21_R_phi_decimal120': al.dec_to_str(base21),
       'baseline_n6_identity_R_phi_decimal120': al.dec_to_str(d6id),
       'baseline_n27_R_phi_decimal120': al.dec_to_str(base27),
       'n_unique_n21_projections': len(uniq), 'candidates': []}
t0 = time.time()
tol = Decimal('1e-60')
for k, u in uniq.items():
    o21 = u['order21']
    f = al.trie_float(D21, order=o21)
    d = trie_decimal_fast(D21, order=o21, prec=100)
    diff = d['R_phi'] - base21
    cls = 'TIE' if abs(diff) <= Decimal('1e-70') else ('STRICTLY_LOWER' if diff < 0 else 'STRICTLY_HIGHER')
    rec = {'order21': o21, 'order6': u['order6'],
           'float_R_phi': f['R_phi'],
           'decimal100_R_phi': al.dec_to_str(d['R_phi']),
           'delta_vs_identity_decimal100': al.dec_to_str(diff),
           'classification': cls,
           'n27_R_phi_if_n6_identity': al.dec_to_str(d['R_phi'] + d6id),
           'sources': u['sources']}
    out['candidates'].append(rec)
    print(cls, 'delta', al.dec_to_str(diff)[:40], 'n21ord', o21, 'reported', u['sources'][0]['reported_R_phi'], flush=True)
out['n_strictly_lower'] = sum(1 for r in out['candidates'] if r['classification'] == 'STRICTLY_LOWER')
out['n_tie'] = sum(1 for r in out['candidates'] if r['classification'] == 'TIE')
out['n_strictly_higher'] = sum(1 for r in out['candidates'] if r['classification'] == 'STRICTLY_HIGHER')
out['wall_seconds'] = round(time.time() - t0, 2)
with open('outputs/ptc_phase81_w1_top20_exact_n21_audit.json', 'w') as f:
    json.dump(out, f, indent=1)
print('SUMMARY', out['n_strictly_lower'], out['n_tie'], out['n_strictly_higher'], 'wall', out['wall_seconds'])
