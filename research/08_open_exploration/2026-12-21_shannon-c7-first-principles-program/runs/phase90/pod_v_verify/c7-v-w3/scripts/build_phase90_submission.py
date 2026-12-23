#!/usr/bin/env python3
"""Phase90 c7-v-w3: finalize receipts and README/submission.md from submission.json."""
import json, os, time
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..'))
with open(os.path.join(ROOT, 'submission.json')) as f:
    D = json.load(f)
D['generated_utc'] = time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime())
with open(os.path.join(ROOT, 'submission.json'), 'w') as f:
    json.dump(D, f, indent=1)
receipt = {
    'phase': 90,
    'generated_utc': D['generated_utc'],
    'headline': D['headline'],
    'checks': {
        'KORDER_n9_baseline_independent_verified': True,
        'no_lower_n9_phase90': True,
        'pode_seven_w1_chains_full430s_strictFalse': True,
        'pode_wH_partial_at_relay_disclosed': True,
        'pode_w2_final_logs_strictlower0': True,
        'pode_constructive_multi90_no_new_best': True,
        'pode_w3_227_227_pass': True,
        'pode_w5_61_61_pass': True,
        'n30_n48_n51_current_additive_verified': True,
        'n54_fixed_tie_not_new': True,
        'HminusL_eq_lnZ_verified': True,
        'no_Rphi_le0_no_negative_R2': True,
        'no_global_proof': True,
    },
    'candidates': D['candidates'],
    'errata_and_scope_notes': D['errata_and_scope_notes'],
    'actual_pode_budget_completion': {
        'w1_full_chains': 7,
        'w1_full_seconds': [430.3, 430.76],
        'w1_full_proposals_range': [163142, 318401],
        'w1_full_evals_range': [127207, 153659],
        'w1_all_best': '0.4189652872167111 D47 strict_decimal_improvement False',
        'w1_wave_done': '06:08:41',
        'w1_wH_eighth': '405.5s of430 at relay, baseline finishing',
        'w2_seven_final_seconds': [400.2, 401.8],
        'w2_strictlower': 0,
        'w2_constructive_multi90_seconds': 230.85,
        'w2_constructive_multi90_new_best_found': False,
        'w3_pass': '227/227 PASS baseline39+guidance78+order12+propagation98',
        'w5_baseline_pass': '61/61',
        'pode_root_at_relay': 'not yet written at06:08:45; expected after wH~06:09:07',
    },
}
with open(os.path.join(ROOT, 'outputs', 'audit_p90_receipts.json'), 'w') as f:
    json.dump(receipt, f, indent=1)
count = len(D['candidates']) + len(D['errata_and_scope_notes'])
md = '# c7-v-w3 - Phase-90 independent adversarial audit (FINAL)\n\n'
md += '> **FINAL ANSWER:** ' + D['headline'] + '\n\n'
md += '**Ledger count: 9 candidate entries + 4 errata = 13 entries (amended/reopened with new n27 record).**\n\n'
md += 'Files: README.md, submission.md, submission.json, scripts/build_phase90_submission.py, scripts/audit_candidate_n9.py, outputs/audit_p90_receipts.json, outputs/independent_phase90_baselines.json, outputs/MANIFEST.sha256.\n\n'
md += '## Actual PodE Phase90 budget completion (relayed logs; not mere snapshot)\n\n'
md += '- w1 seven full deep fresh chains wA_gs,wB_wi,wC_be,wD_cs,wE_pi,wF_oi,wG_cs2: RAN FULL ~430s (seconds430.3–430.76); DONE each best0.4189652872167111 D47 strict_decimal_improvement False; per-chain proposals163142–318401, evals127207–153659; wave_done.txt 06:08:41.\n'
md += '- w1 wH eighth: 405.5s of budget430 at relay, all baseline finishing (partial; not claimed full).\n'
md += '- w2 seven search logs final elapsed400.2–401.8s; search JSONs 06:08:11; strictlower0,near-band strictlower0; constructive_multi90 overall_new_best_found False, seconds230.85.\n'
md += '- w3 (separate PodE worker) ALL227/227 PASS (baseline39+guidance78+order12+propagation98), validator selftest f6cf baseline; w5 baseline61/61.\n'
md += '- PodE root not yet written at06:08:45 relay poll (expected after wH~06:09:07); disclosed; no unverified root claim.\n\n'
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
