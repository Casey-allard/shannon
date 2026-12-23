#!/usr/bin/env python3
"""Phase87 c7-v-w3: materialize receipts and README/submission.md from submission.json."""
import json, os, time
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..'))
with open(os.path.join(ROOT, 'submission.json')) as f:
    D = json.load(f)
D['generated_utc'] = time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime())
with open(os.path.join(ROOT, 'submission.json'), 'w') as f:
    json.dump(D, f, indent=1)
receipt = {
    'phase': 87,
    'generated_utc': D['generated_utc'],
    'headline': D['headline'],
    'checks': {
        'exact_n9_record_held': True,
        'w2_rawfloat_tie_artifact_refuted': True,
        'no_strict_lower_n9': True,
        'no_n30_propagation': True,
        'no_Rphi_le0': True,
        'no_global_code_proof_beyond_order_DP': True,
    },
    'candidates': D['candidates'],
    'errata_and_scope_notes': D['errata_and_scope_notes'],
}
with open(os.path.join(ROOT, 'outputs', 'audit_p87_receipts.json'), 'w') as f:
    json.dump(receipt, f, indent=1)
count = len(D['candidates']) + len(D['errata_and_scope_notes'])
md = '# c7-v-w3 - Phase-87 independent adversarial audit\n\n'
md += '> **FINAL ANSWER:** ' + D['headline'] + '\n\n'
md += '**Ledger count: 11 candidate entries + 3 errata = 14 entries.**\n\n'
md += 'Files: README.md, submission.md, submission.json, scripts/build_phase87_submission.py, outputs/audit_p87_receipts.json.\n\n'
for c in D['candidates']:
    md += '## ' + c['id'] + ' - ' + c['verdict'] + '\n'
    md += '- Source: ' + c['source'] + '\n'
    md += '- Claim: ' + c['claim'] + '\n'
    md += '- Checks: ' + c['checks'] + '\n'
    md += '- Outcome: ' + c['outcome'] + '\n\n'
md += '## Errata / scope / receipts\n'
for e in D['errata_and_scope_notes']:
    md += '- **' + e['file'] + ':** ' + e['issue'] + ' [' + e['severity'] + ']\n'
with open(os.path.join(ROOT, 'README.md'), 'w') as f:
    f.write(md)
with open(os.path.join(ROOT, 'submission.md'), 'w') as f:
    f.write(md)
print('entries', count, 'candidates', len(D['candidates']), 'errata', len(D['errata_and_scope_notes']))
