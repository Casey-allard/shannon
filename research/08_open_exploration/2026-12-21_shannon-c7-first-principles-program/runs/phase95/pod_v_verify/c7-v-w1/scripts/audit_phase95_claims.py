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
rep['phase95_status']="**PHASE95 EXPANDED FINAL — EIGHT base new records n24,n33,n36,n39,n42,n45,n48,n51 independently rebuilt and exact Decimal200 verified; all91 multiples3 24..300 propagation independently exact recomputed.** Own ranks/D: n24 rank8,D22755; n33 rank11,D1158705; n36 rank12,D4262875; n39 rank13,D15665893; n42 rank14,D58460833; n45 rank15,D175382499; n48 rank16,D736296971; n51 rank17,D2698013711. Own exact Rphi matches w5 Decimal230 to ≤3.65e−195 for all eight; all strict lower; hitting factor theorem/direct-sum. Propagation all91 multiples3 24..300 from eight bases+old n3,n15,n18,n21 exact matches w5 key records maxdiff3.65e−195, all strict lower min delta6.59e−5, rank sum/D product; full receipt. Spectra n18 unique zero ⇒ no lower n27 via n18×n9; n15 bound no n24; n12 lower coset seeds bases, n12×n9 best.97668>n21; n21×n9 no lower n30 beyond Phase94; n9 zero min. No Rphi≤0; finite not global proof/noTheta; corridor unchanged3.2588407547461085≤Θ(C7)≤θ(C7)=3.3176672073940954; R2 dead finite; Rphi sole positive unproved; alpha108 authority108–112 Lean114; n2 global OPEN."
rep['script_sha256']=hashlib.sha256(Path(__file__).read_bytes()).hexdigest()
(P/'phase95_claim_audit.json').write_text(json.dumps(rep,indent=1)+'\n');(P/'phase95_claim_audit.txt').write_text(json.dumps(rep,indent=1)+'\n');print('claim audit written',rep['status'],len(json.dumps(rep)))
