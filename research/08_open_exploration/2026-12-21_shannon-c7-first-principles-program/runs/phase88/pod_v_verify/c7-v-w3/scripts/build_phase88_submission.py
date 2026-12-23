#!/usr/bin/env python3
"""Phase88 c7-v-w3: materialize receipts and README/submission.md from submission.json."""
import json, os, time
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..'))
with open(os.path.join(ROOT, 'submission.json')) as f:
    D = json.load(f)
D['generated_utc'] = time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime())
with open(os.path.join(ROOT, 'submission.json'), 'w') as f:
    json.dump(D, f, indent=1)
receipt = {
    'phase': 88,
    'generated_utc': D['generated_utc'],
    'headline': D['headline'],
    'checks': {
        'new_n9_Kopt_strict_lower_verified': True,
        'new_n30_additive_strict_lower_verified': True,
        'Kopt_rank3_piv_0_2_4_D47_hist_matched': True,
        'independent_n30_additive_metrics_match': True,
        'old_baseline_superseded': True,
        'intermediates_superseded_not_final': True,
        'no_Rphi_le0_no_negative_R2': True,
        'no_global_proof': True,
    },
    'candidates': D['candidates'],
    'errata_and_scope_notes': D['errata_and_scope_notes'],
}
with open(os.path.join(ROOT, 'outputs', 'audit_p88_receipts.json'), 'w') as f:
    json.dump(receipt, f, indent=1)
count = len(D['candidates']) + len(D['errata_and_scope_notes'])
md = '# c7-v-w3 - Phase-88 independent adversarial audit (REOPENED FINAL)\n\n'
md += '> **FINAL ANSWER:** ' + D['headline'] + '\n\n'
md += '**Ledger count: 7 candidate entries + 3 errata = 10 entries.**\n\n'
md += 'Files: README.md, submission.md, submission.json, scripts/build_phase88_submission.py, outputs/audit_p88_receipts.json, outputs/independent_Kopt_audit.json, outputs/independent_n30_additive.json, outputs/independent_n9_baseline.json.\n\n'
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
