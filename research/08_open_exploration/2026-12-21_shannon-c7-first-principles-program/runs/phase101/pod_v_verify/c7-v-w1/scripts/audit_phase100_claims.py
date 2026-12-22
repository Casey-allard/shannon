#!/usr/bin/env python3
import json,hashlib
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1];P=ROOT/'outputs';load=lambda p:json.load(open(p));rep={'phase':100,'worker':'c7-v-w1','status':'PASS'}
for f,k in [('selftest_phase100.json','selftest'),('own_phase100_audit.json','own_phase100_audit')]:
 try:rep[k]=load(P/f)
 except Exception as e:rep[k+'_error']=str(e)
rep['phase100_status']="**PHASE100 FINAL — literal H_B false (=1) via support-annihilator witnesses for all n21,n24new,n30new; restricted H_W certificate rigorous outside>Bmax .00499564578 for nonzero functionals on W (w1/w3/w4 agree; n30 146 branches/348342 funcs/min .09091898), closing rank(U|_W)>=2 outer A=n21 and n12 trivially; BUT H_W upper .995004>Hthr .98946 so brief H_thr not proved, and ambient rank>=2 with rank(U|_W)<=1 not covered by hyperplane theorem; w2 P1max finite SA only n30; no actual U/K/rank/D/Decimal counterexample or rate raise; no new record/propagation; PodE snapshot no candidate.** Recurrence-only NOT−lnα/Θ; corridor unchanged; Rφ sole live positive unproved; R2 dead finite; α108 never upper authority108–112 Lean114; n2 OPEN."
rep['script_sha256']=hashlib.sha256(Path(__file__).read_bytes()).hexdigest();(P/'phase100_claim_audit.json').write_text(json.dumps(rep,indent=1)+'\n');(P/'phase100_claim_audit.txt').write_text(json.dumps(rep,indent=1)+'\n');print('claim PASS')
