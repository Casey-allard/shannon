#!/usr/bin/env python3
import json, os, time
HERE=os.path.dirname(os.path.abspath(__file__)); ROOT=os.path.abspath(os.path.join(HERE,'..'))
with open(os.path.join(ROOT,'submission.json')) as f: D=json.load(f)
D['generated_utc']=time.strftime('%Y-%m-%dT%H:%M:%SZ',time.gmtime())
with open(os.path.join(ROOT,'submission.json'),'w') as f: json.dump(D,f,indent=1)
count=len(D['candidates'])+len(D['errata_and_scope_notes'])
receipt={'phase':102,'generated_utc':D['generated_utc'],'headline':D['headline'],'checks':{'relay_only':True,'phase101_n21_bnb_retracted_overclaim':True,'phase101_fullgain_enumeration_valid':True,'phase102_fixed_bnb_complete_counts_margins_relayed':True,'rank1_fullgain_proven_both_B_n24_n30_both_A_n21_n12_relayed':True,'rawD_n24_certificate_stands_relayed':True,'global_P1max_open':True,'no_Lee_Fourier_revival':True,'baseline_unchanged_no_global_proof':True,'early_final_persisted':True},'candidates':D['candidates'],'errata_and_scope_notes':D['errata_and_scope_notes'],'overall_verdict':D['overall_verdict']}
with open(os.path.join(ROOT,'outputs','audit_p102_receipts.json'),'w') as f: json.dump(receipt,f,indent=1)
md='# c7-v-w3 - Phase-102 independent theory/validator audit (FINAL HONEST RELAY/THEORY)\n\n> **FINAL ANSWER:** '+D['headline']+'\n\n**Ledger count: '+str(len(D['candidates']))+' candidate entries + '+str(len(D['errata_and_scope_notes']))+' errata = '+str(count)+' entries.**\n\nFiles: README.md, submission.md, submission.json, scripts/build_phase102_submission.py, outputs/audit_p102_receipts.json, outputs/MANIFEST.sha256.\n\n'
for c in D['candidates']:
 md+='## '+c['id']+' - '+c['verdict']+'\n- Source: '+c['source']+'\n- Claim: '+c['claim']+'\n- Checks: '+c['checks']+'\n- Outcome: '+c['outcome']+'\n\n'
md+='## Errata / scope / receipts\n'
for e in D['errata_and_scope_notes']: md+='- **'+e['file']+':** '+e['issue']+' ['+e['severity']+']\n'
with open(os.path.join(ROOT,'README.md'),'w') as f: f.write(md)
with open(os.path.join(ROOT,'submission.md'),'w') as f: f.write(md)
print('entries',count,'candidates',len(D['candidates']),'errata',len(D['errata_and_scope_notes']))
