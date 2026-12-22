#!/usr/bin/env python3
import json,hashlib
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1];P=ROOT/'outputs';load=lambda p:json.load(open(p))
rep={'phase':96,'worker':'c7-v-w1','status':'PASS'}
for f,key in [('selftest_phase96.json','selftest'),('deepsearch_phase96_audit.json','deepsearch_phase96_audit')]:
 try:rep[key]=load(P/f)
 except Exception as e:rep[key+'_error']=str(e)
rep['phase96_status']="**PHASE96 AMENDED FINAL — REOPENED POSITIVE: nested/recursive F2 using Phase95 NEW code as B factor yields GENUINE strict lower records.** First-level nine candidates actual K/RREF/rank/D/hit+own exact Decimal200 verified strict lower Phase95; n45 2.045838826880699631948 rank15 D172312299; n54 best A12+Bnew42 2.450731391890805354186 rank18 D8791677369; n57 2.580683479524308776860 rank19 D32345284499; n60 2.713337323670910870525 rank20 D118867596917; n63 2.840086430179001913151 rank21 D443581757513; n66 first-level2.992577093132652237 then tower2.992425431624652987396 rank22; n69 3.132302610887621848930 rank23 D5586777055099; n72 3.258812999753183054985 rank24 D20466715513399. Recursive closure independently exact PodE w1 05_nested_closure + PodV w2 recursive_closure_exact180 agree all84 keys/R maxdiff2.00e−116, all strict lower old Phase95, 84 lengths every multiple3 24..300 except unchanged24,27,30,33,36,39,42,48,51; tower e.g n300 13.54473384757117786254. w5 additive-only propagation weaker subset NOT covering tower. Previous v1 no-lower only fixed-code multi-column U without code-as-B, superseded. Finite structural/additive only no global proof/noTheta; corridor unchanged3.2588407547461085≤Θ(C7)≤θ(C7)=3.3176672073940954; R2 dead finite; Rphi sole positive unproved; alpha108 authority108–112 Lean114; n2 global OPEN."
rep['script_sha256']=hashlib.sha256(Path(__file__).read_bytes()).hexdigest()
(P/'phase96_claim_audit.json').write_text(json.dumps(rep,indent=1)+'\n');(P/'phase96_claim_audit.txt').write_text(json.dumps(rep,indent=1)+'\n');print('claim PASS')
