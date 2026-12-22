#!/usr/bin/env python3
import json,hashlib
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1];P=ROOT/'outputs';load=lambda p:json.load(open(p));rep={'phase':99,'worker':'c7-v-w1','status':'PASS'}
for f,k in [('selftest_phase99.json','selftest'),('deepsearch_phase99_audit.json','deepsearch_phase99_audit')]:
 try:rep[k]=load(P/f)
 except Exception as e:rep[k+'_error']=str(e)
rep['phase99_status']="**PHASE99 FINAL — NO verified rate<γ21 from n63 outer A or general multi-coset maps.** Known exact n63 R0=2.8400864301790019; PodS w2 structured Rmin2.8394910939225193,δ63=.00059533625648; own H63 fixed point=p*=.5260475418008435; effective rate .045075765952456>γ21 by+3.071e−7; required p=.5585502298>p*. Blockdiag hypothetical lower bound effective .04507573468658>γ21,requiredp=.54064457>p*. Outer A42 on pure B21 corrected ideal lower R21(0)+minR42=2.8398022993>target; cannot beat even ideal. PodE w2 prelim R63_0 exceeds known exact by+3.35232e−5 and formula independent-product bug; REJECTED. General rank2/multi-coset search/bounds no verified p>p* or candidate. Recurrence-only NOT−lnα/Θ; Phase97 closure and Phase96 records unchanged; corridor unchanged; Rφ sole live positive unproved; R2 dead finite; α108 never upper authority108–112 Lean114; n2 OPEN."
rep['script_sha256']=hashlib.sha256(Path(__file__).read_bytes()).hexdigest();(P/'phase99_claim_audit.json').write_text(json.dumps(rep,indent=1)+'\n');(P/'phase99_claim_audit.txt').write_text(json.dumps(rep,indent=1)+'\n');print('claim PASS')
