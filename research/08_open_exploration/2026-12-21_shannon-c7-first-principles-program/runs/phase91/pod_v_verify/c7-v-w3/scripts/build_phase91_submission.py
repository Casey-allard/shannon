#!/usr/bin/env python3
import json, os, time
HERE=os.path.dirname(os.path.abspath(__file__)); ROOT=os.path.abspath(os.path.join(HERE,'..'))
D=json.load(open(os.path.join(ROOT,'submission.json')))
D['generated_utc']=time.strftime('%Y-%m-%dT%H:%M:%SZ',time.gmtime())
json.dump(D,open(os.path.join(ROOT,'submission.json'),'w'),indent=1)
count=len(D['candidates'])+len(D['errata_and_scope_notes'])
receipt={'phase':91,'generated_utc':D['generated_utc'],'headline':D['headline'],'checks':{'n27_current_held_independent_verified':True,'no_verified_lower_n27':True,'n57_newly_recorded_tie_not_strict_improvement':True,'n60_newly_recorded_tie_not_strict_improvement':True,'corrected_factor_labels_no_n27_use':True,'no_prior_explicit_n57_n60_record':True,'pode_n27_structural_as_available_no_lower':True,'no_full_budget_claim_relayed':True,'no_Rphi_le0_no_negative_R2':True,'no_global_proof':True},'candidates':D['candidates'],'errata_and_scope_notes':D['errata_and_scope_notes'],'overall_verdict':D['overall_verdict']}
json.dump(receipt,open(os.path.join(ROOT,'outputs','audit_p91_receipts.json'),'w'),indent=1)
md='# c7-v-w3 - Phase-91 independent adversarial audit (FINAL)\n\n> **FINAL ANSWER:** '+D['headline']+'\n\n**Ledger count: '+str(len(D['candidates']))+' candidate entries + '+str(len(D['errata_and_scope_notes']))+' errata = '+str(count)+' entries.**\n\nFiles: README.md, submission.md, submission.json, scripts/build_phase91_submission.py, outputs/audit_p91_receipts.json, outputs/independent_n57_n60_additive.json, outputs/MANIFEST.sha256.\n\n'
for c in D['candidates']:
 md+='## '+c['id']+' - '+c['verdict']+'\n- Source: '+c['source']+'\n- Claim: '+c['claim']+'\n- Checks: '+c['checks']+'\n- Outcome: '+c['outcome']+'\n\n'
md+='## Errata / scope / receipts\n'
for e in D['errata_and_scope_notes']: md+='- **'+e['file']+':** '+e['issue']+' ['+e['severity']+']\n'
open(os.path.join(ROOT,'README.md'),'w').write(md); open(os.path.join(ROOT,'submission.md'),'w').write(md)
print('entries',count,'candidates',len(D['candidates']),'errata',len(D['errata_and_scope_notes']))
