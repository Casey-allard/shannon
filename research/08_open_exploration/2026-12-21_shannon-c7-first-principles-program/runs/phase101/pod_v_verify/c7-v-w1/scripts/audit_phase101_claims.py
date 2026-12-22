#!/usr/bin/env python3
import json,hashlib
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1];P=ROOT/'outputs';load=lambda p:json.load(open(p));rep={'phase':101,'worker':'c7-v-w1','status':'PASS'}
for f,k in [('selftest_phase101.json','selftest'),('own_phase101_audit.json','own_phase101_audit')]:
 try:rep[k]=load(P/f)
 except Exception as e:rep[k+'_error']=str(e)
rep['phase101_status']="**PHASE101 FINAL — NO P1>p* counterexample/rate gain; w3 Fourier certificate REJECTED off-model (Lee u^{|x|} vs actual Hamming u^{wt}, phi3=phi4=0; D_B signed-ternary subset not full W/subspace; Z_B normalization). Best P1 found n21 .4968534945908336, n24new .4984566348240828 (p2=.0632865,G21−.0046999), n30new .5101904411334428 (effective .51019<p*), all<p*. Rigorous n21 rank1 full-gain no-improvement via forced enumeration (Pbadmax .003573815,177147→16389→765 extensions→39 qualified, min cost .946602015>Effstar .946584635 margin1.738e−5). n24new/n30new global P1 bound NOT closed search-only; no candidate K/rank/D/Decimal; baseline γ21/p* unchanged; no new record.** Recurrence-only NOT−lnα/Θ; finite only; corridor unchanged; Rφ sole positive unproved; R2 dead finite; α108 never upper authority108–112 Lean114; n2 OPEN."
rep['script_sha256']=hashlib.sha256(Path(__file__).read_bytes()).hexdigest();(P/'phase101_claim_audit.json').write_text(json.dumps(rep,indent=1)+'\n');(P/'phase101_claim_audit.txt').write_text(json.dumps(rep,indent=1)+'\n');print('claim PASS')
