import sys, json, glob
from decimal import Decimal, getcontext
sys.path.insert(0, 'scripts')
import numpy as np, audit_lib as al, p81_lib as p81
from audit_fast_p81 import trie_decimal_fast
r21, _ = al.rref_mod7(p81.K21_D7721)
D21 = al.build_D_mitm(r21, split_left=10)
with open('outputs/ptc_phase81_factor_decimal_crosscheck.json') as f:
    fac = json.load(f)
base21 = Decimal(fac['results']['120']['d21']['R_phi'])
base27 = Decimal(fac['results']['120']['factor_sums']['R_phi'])
d6id = Decimal(fac['results']['120']['d6']['R_phi'])
cands = {}
for fn in glob.glob('../c7-e-w2/outputs/search/w1*.jsonl'):
    for line in open(fn):
        if not line.strip(): continue
        r = json.loads(line)
        o = tuple(r['order'])
        if len(o) == 21:
            prev = cands.get(o)
            if prev is None or r['value'] < prev['reported_value']:
                cands[o] = {'order21': list(o), 'reported_value': r['value'], 'reported_delta': r['delta'], 'tags': [r['tag']], 'files': [fn]}
            else:
                prev['tags'].append(r['tag'])
srt = sorted(cands.items(), key=lambda kv: kv[1]['reported_value'])
# audit all distinct orders with genuinely negative reported delta, capped at top 6 unique
neg = [(o, v) for o, v in srt if v['reported_delta'] < 0][:6]
if len(neg) < 6:
    neg += [(o, v) for o, v in srt[:6] if all(o != x[0] for x in neg)]
out = {'baseline_n21': al.dec_to_str(base21), 'n_unique_n21_orders_in_w2_wave1': len(cands),
       'n_reported_negative_delta_unique': sum(1 for o,v in srt if v['reported_delta']<0),
       'audited': []}
for o, v in neg:
    d = trie_decimal_fast(D21, order=list(o), prec=100)
    diff = d['R_phi'] - base21
    cls = 'TIE' if abs(diff) <= Decimal('1e-70') else ('STRICTLY_LOWER' if diff < 0 else 'STRICTLY_HIGHER')
    rec = {'order21': list(o), 'reported_value': v['reported_value'], 'reported_delta': v['reported_delta'],
           'tags': v['tags'], 'float_R_phi': al.trie_float(D21, order=list(o))['R_phi'],
           'decimal100_R_phi': al.dec_to_str(d['R_phi']), 'delta_vs_identity': al.dec_to_str(diff),
           'classification': cls, 'n27_R_phi': al.dec_to_str(d['R_phi'] + d6id)}
    out['audited'].append(rec)
    print(cls, 'delta', al.dec_to_str(diff)[:36], 'rep', v['reported_value'], 'ord', list(o), flush=True)
out['all_tie'] = all(r['classification']=='TIE' for r in out['audited'])
out['any_strictly_lower'] = any(r['classification']=='STRICTLY_LOWER' for r in out['audited'])
with open('outputs/ptc_phase81_w2_wave1_top_exact_audit.json', 'w') as f:
    json.dump(out, f, indent=1)
print('SUMMARY tie_all', out['all_tie'], 'any_lower', out['any_strictly_lower'], 'n_audited', len(neg))
