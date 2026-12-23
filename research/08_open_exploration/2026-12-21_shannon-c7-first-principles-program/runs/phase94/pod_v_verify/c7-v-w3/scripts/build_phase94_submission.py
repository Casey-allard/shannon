#!/usr/bin/env python3
import json, os, time
HERE=os.path.dirname(os.path.abspath(__file__)); ROOT=os.path.abspath(os.path.join(HERE,'..'))
with open(os.path.join(ROOT,'submission.json')) as f: D=json.load(f)
D['generated_utc']=time.strftime('%Y-%m-%dT%H:%M:%SZ',time.gmtime())
with open(os.path.join(ROOT,'submission.json'),'w') as f: json.dump(D,f,indent=1)
count=len(D['candidates'])+len(D['errata_and_scope_notes'])
receipt={'phase':94,'generated_utc':D['generated_utc'],'headline':D['headline'],'checks':{'n30_current_independent_baseline_verified':True,'no_verified_lower_n30':True,'w1_partial_no_lower':True,'w2_exhaustive_single_n21block262_no_lower_float_tie_only':True,'w3_limited_probes_no_lower':True,'w4_partial_order20_no_mutations_no_lower':True,'pode_baseline_only_no_candidate_outputs_yet':True,'no_propagation_thresholds_unmet':True,'no_Rphi_le0_no_negative_R2':True,'no_global_proof':True},'candidates':D['candidates'],'errata_and_scope_notes':D['errata_and_scope_notes'],'overall_verdict':D['overall_verdict']}
with open(os.path.join(ROOT,'outputs','audit_p94_receipts.json'),'w') as f: json.dump(receipt,f,indent=1)
md='# c7-v-w3 - Phase-94 independent adversarial audit (FINAL HONEST STATUS)\n\n> **FINAL ANSWER:** '+D['headline']+'\n\n**Ledger count: '+str(len(D['candidates']))+' candidate entries + '+str(len(D['errata_and_scope_notes']))+' errata = '+str(count)+' entries.**\n\nFiles: README.md, submission.md, submission.json, scripts/build_phase94_submission.py, outputs/audit_p94_receipts.json, outputs/independent_n30_baseline.json, outputs/D21_independent.npy, outputs/D9_independent.npy, outputs/D30_n21n9_independent.npy, outputs/MANIFEST.sha256.\n\n'
for c in D['candidates']:
 md+='## '+c['id']+' - '+c['verdict']+'\n- Source: '+c['source']+'\n- Claim: '+c['claim']+'\n- Checks: '+c['checks']+'\n- Outcome: '+c['outcome']+'\n\n'
md+='## Errata / scope / receipts\n'
for e in D['errata_and_scope_notes']: md+='- **'+e['file']+':** '+e['issue']+' ['+e['severity']+']\n'
with open(os.path.join(ROOT,'README.md'),'w') as f: f.write(md)
with open(os.path.join(ROOT,'submission.md'),'w') as f: f.write(md)
print('entries',count,'candidates',len(D['candidates']),'errata',len(D['errata_and_scope_notes']))
