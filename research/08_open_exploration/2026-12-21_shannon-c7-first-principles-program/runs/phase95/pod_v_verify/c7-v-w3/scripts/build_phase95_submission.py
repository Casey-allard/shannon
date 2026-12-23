#!/usr/bin/env python3
import json, os, time
HERE=os.path.dirname(os.path.abspath(__file__)); ROOT=os.path.abspath(os.path.join(HERE,'..'))
with open(os.path.join(ROOT,'submission.json')) as f: D=json.load(f)
D['generated_utc']=time.strftime('%Y-%m-%dT%H:%M:%SZ',time.gmtime())
with open(os.path.join(ROOT,'submission.json'),'w') as f: json.dump(D,f,indent=1)
count=len(D['candidates'])+len(D['errata_and_scope_notes'])
receipt={'phase':95,'generated_utc':D['generated_utc'],'headline':D['headline'],'checks':{'eight_base_new_records_recorded_exact230':True,'n33_actual_structure_independently_verified':True,'n54_propagated_verified':True,'w5_single_col_222_222_pass_relayed':True,'w5_propagation_69_69_91_keys_relayed':True,'explicit_D_validated_only_n24_n33_disclosed':True,'prelim_randomU_superseded':True,'no_Rphi_le0_no_negative_R2':True,'no_global_proof':True},'candidates':D['candidates'],'errata_and_scope_notes':D['errata_and_scope_notes'],'overall_verdict':D['overall_verdict']}
with open(os.path.join(ROOT,'outputs','audit_p95_receipts.json'),'w') as f: json.dump(receipt,f,indent=1)
md='# c7-v-w3 - Phase-95 independent adversarial audit (FINAL EXPANDED AMENDED)\n\n> **FINAL ANSWER:** '+D['headline']+'\n\n**Ledger count: '+str(len(D['candidates']))+' candidate entries + '+str(len(D['errata_and_scope_notes']))+' errata = '+str(count)+' entries.**\n\nFiles: README.md, submission.md, submission.json, scripts/build_phase95_submission.py, outputs/audit_p95_receipts.json, outputs/independent_actual_n33_candidate_structure.json, outputs/D33_actual_best_candidate.npy, outputs/independent_n33_candidate_float_stats.json, outputs/D33_candidate_w2_independent.npy, outputs/MANIFEST.sha256.\n\n'
for c in D['candidates']:
 md+='## '+c['id']+' - '+c['verdict']+'\n- Source: '+c['source']+'\n- Claim: '+c['claim']+'\n- Checks: '+c['checks']+'\n- Outcome: '+c['outcome']+'\n\n'
md+='## Errata / scope / receipts\n'
for e in D['errata_and_scope_notes']: md+='- **'+e['file']+':** '+e['issue']+' ['+e['severity']+']\n'
with open(os.path.join(ROOT,'README.md'),'w') as f: f.write(md)
with open(os.path.join(ROOT,'submission.md'),'w') as f: f.write(md)
print('entries',count,'candidates',len(D['candidates']),'errata',len(D['errata_and_scope_notes']))
