#!/usr/bin/env python3
"""Build compact deliverables table_iq.json/md from catalog_iq.json."""
import json, os
from pathlib import Path
MEMBER = Path(__file__).resolve().parent.parent
OUT = MEMBER / 'outputs'
d = json.load(open(OUT / 'catalog_iq.json'))
keep = ['name','category','provenance','n','rank','D_size','Ea','target','H_p','H_trie_sumEH','HminusL',
        'R2','Rphi','RJ','Rfull','I_q','I_q_over_Rphi','HminusL_over_Rphi','HminusL_over_I_q',
        'I_q_over_n','HminusL_over_n','Rphi_over_n','target_over_n','Ea_over_n',
        'I_q_full_uniform','I_q_full_uniform_over_Rphi','max_abs_consistency_dev']
rows = [{k: r[k] for k in keep} for r in d['rows']]
minsub = {}
for r in d['rows']:
    minsub[r['name']] = r['HminusL'] - r['Rphi']
out = {
    'member': 'c7-e-w1', 'phase': 64,
    'definitions': {
        'I_q_prior': d['definitions'],
        'HminusL': d['summary']['formula_HminusL'],
        'target': 'Ea*ln(1/u)',
        'R2': 'sum_depth E[-ln C_depth] - target',
        'Rphi': 'sum_depth E[phi(C_depth)] - target',
        'RJ': 'sum_depth E[-ln EC_depth] - target',
        'Rfull': '-ln C_full - target',
        'I_q_full_uniform': d['summary']['formula_Iq_full_uniform'],
    },
    'constants': d['constants'],
    'rows': rows,
    'min_HminusL_minus_Rphi': {'value': min(minsub.values()), 'name': min(minsub, key=minsub.get)},
    'all_Rphi_le_HminusL': all(v >= -1e-12 for v in minsub.values()),
    'summary': d['summary'],
    'equivalence_checks': d['equivalence_checks'],
}
with open(OUT / 'table_iq.json', 'w') as f:
    json.dump(out, f, indent=1)
# markdown table
cols = ['name','n','rank','D_size','Ea','target','HminusL','R2','Rphi','RJ','Rfull','I_q','I_q_over_Rphi','HminusL_over_Rphi','I_q_full_uniform_over_Rphi']
lines = ['| ' + ' | '.join(cols) + ' |', '|' + '|'.join(['---'] * len(cols)) + '|']
for r in rows:
    vals = []
    for c in cols:
        v = r[c]
        if isinstance(v, str):
            vals.append(v)
        elif c in ('n', 'rank', 'D_size'):
            vals.append(str(v))
        else:
            vals.append(f'{v:.9f}' if abs(v) < 100 else f'{v:.6f}')
    lines.append('| ' + ' | '.join(vals) + ' |')
(OUT / 'table_iq.md').write_text('\n'.join(lines) + '\n')
print('wrote', OUT / 'table_iq.json', OUT / 'table_iq.md')
print('min HminusL - Rphi', out['min_HminusL_minus_Rphi'], 'all Rphi<=HminusL', out['all_Rphi_le_HminusL'])
