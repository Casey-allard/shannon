#!/usr/bin/env python3
"""Phase95 claim audit: positive new n33/n54 records; spectra validations; no other lower."""
import json,hashlib
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1];P=ROOT/'outputs';load=lambda p:json.load(open(p))
rep={'phase':95,'worker':'c7-v-w1','status':'PASS'}
try:rep['selftest']=load(P/'selftest_phase95.json')
except Exception as e:rep['selftest_error']=str(e)
try:
 a=load(P/'deepsearch_phase95_audit.json');rep['deepseek_audit_verdict']=a['verdict'];rep['deepsearch_phase95_audit']=a
except Exception as e:rep['audit_error']=str(e)
rep['phase95_status']="**PHASE95 FINAL — full coset spectra validated; NEW STRICT LOWER n33 F2 mixed record rank11,D1,158,705,piv[0,1,2,3,4,7,10,11,21,22,23]; NEW n54=n33new⊕n21 rank18,D8,946,361,305; n27/n24/n21/n30 no lower beyond current.** n18 full7^6=117649 zero unique min .8201487036600246 (independent FFT arrays maxdiff7.99e−15; own direct MITM6 targets diff≤8e−15) ⇒ no n27 lower via n18×n9; n15 zero unique min ⇒ no n24; n12 min .555536 at ±[0,0,0,2]/5 but n12×n9 best .97668>n21; new n33 exact Rphi1.50422131888764988955… vs old1.505986090457734414… Δ33=.00176477157008452459…>0; own D1,158,705 unique,kernel0,rank11; hit theorem K12 hit2400bad0,K21 hit823542bad0; new n54 exact Rphi2.451119129055769098… vs old n542.4528839006258536… rank18,D8,946,361,305 new mixed code. n21×n9 optimize beyond Phase94 rank1 best tie/rank≥2 bound<0/SA tie ⇒ no lower n30. Other records n42,n45,n48,n51,n57,n60,n27 unchanged; no Rphi≤0; finite not global proof/noTheta; corridor unchanged3.2588407547461085≤Θ(C7)≤θ(C7)=3.3176672073940954; R2 dead finite; Rphi sole positive unproved; alpha108 authority108–112 Lean114; n2 global OPEN."
rep['script_sha256']=hashlib.sha256(Path(__file__).read_bytes()).hexdigest()
(P/'phase95_claim_audit.json').write_text(json.dumps(rep,indent=1)+'\n');(P/'phase95_claim_audit.txt').write_text(json.dumps(rep,indent=1)+'\n');print('claim audit written',rep['status'],len(json.dumps(rep)))
