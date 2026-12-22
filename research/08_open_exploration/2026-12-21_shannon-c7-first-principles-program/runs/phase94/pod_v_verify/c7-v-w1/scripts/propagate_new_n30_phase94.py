#!/usr/bin/env python3
"""Corrected propagation: new n30 F2 mixed code rank10,D355543. New records:
n48 = n30_new (+) n18 (indep) rank16,D355543*2069;
n51 = n30_new (+) n21 rank17,D355543*7721;
periodic B n30_new (+) k*n21 k=0..10 -> n=30+21k rank10+7k,D355543*7721^k (includes n240 k10).
Exact metrics direct additive from candidate exact + own exact n21/n18 factors; do NOT reuse old code D/rank metadata."""
import json
from decimal import Decimal,getcontext
getcontext().prec=240
P='outputs/';load=lambda p:json.load(open(P+p))
cand=load('own_n30_candidate_exact_phase94.json')['exact'];f89=load('own_factors_additive_phase89.json');n21=f89['factors_exact']['n21'];n18=f89['factors_exact']['n18']
mets=['R_phi','R2','RJ','Rfull','Ea','target'];D30=355543;D21=7721;D18=2069;rank30=10;rank21=7;rank18=6
z30=Decimal(cand['Z']);h30=Decimal(cand['HminusL']);print('candidate Z/HminusL guard vs baseline equal to precision:',str(z30)[:80],str(h30)[:80])
def add(parts):
 out={k:str(sum(Decimal(p[k]) for p in parts)) for k in mets};out['Cfull']=str(Decimal(1))
 for p in parts:out['Cfull']=str(Decimal(out['Cfull'])*Decimal(p['Cfull']))
 out['Z']=str(Decimal(1))
 for p in parts:out['Z']=str(Decimal(out['Z'])*Decimal(p['Z']))
 out['HminusL']=str(Decimal(out['Z']).ln());return out
out={'new_n30':{'exact':cand,'rank':10,'D':D30,'pivots':[0,2,4,5,9,10,11,12,13,20],'source':'PodE w1 candidate F2 B-first [[U,K21],[K9,0]] Ucol5=(-t*) mod7; own rebuild D355543 distinct/kernel0/rank10/hit theorem + PodE direct full hit282475248bad0; own exact Decimal200'},
     'delta_metrics_old_minus_new_n30':{},'propagated':{},'metadata_note':'CORRECTED: new n30 is mixed F2 code rank10,D355543. All new propagated records use new mixed factor D/rank; old D750813203/rank16 (n48 old code n21⊕n27old) and D2801850527/rank17 (n51 old code n21²⊕n9) and old periodicB rank3+7k,D47×7721^k are SUPERSEDED and NOT metadata of new records. n48_new=n30new⊕n18 independent is distinct code from old n21⊕n27; n51_new=n30new⊕n21 is distinct code from old n9⊕n21²; periodicB_new=n30new⊕k n21 rank10+7k,D355543×7721^k.'}
old30=load('own_baseline_n30_phase94.json')['exact'];out['delta_metrics_old_minus_new_n30']={k:str(Decimal(old30[k])-Decimal(cand[k])) for k in mets};out['delta_metrics_old_minus_new_n30']['Cfull_ratio_new_over_old']=str(Decimal(cand['Cfull'])/Decimal(old30['Cfull']))
out['propagated']['n30']={'name':'n30','code':'new n30 candidate F2 mixed','rank':10,'D':D30,'D_formula':'355543','exact_n30_factors':1,'exact':cand,'delta_old_minus_new':'Δ Rphi='+out['delta_metrics_old_minus_new_n30']['R_phi']}
# n48 = candidate + n18
new48=add([cand,n18]);out['propagated']['n48']={'name':'n48','code':'n30_new⊕n18 (independent n18 D2069 rank6); NOT old n21⊕n27 code','components':['new n30 rank10,D355543','n18 rank6,D2069'],'rank':16,'D':D30*D18,'D_formula':'355543*2069=735618467','hit_theorem':'direct sum of factors full hit bad0; all nonzero hit via first nonzero factor','exact':new48}
new51=add([cand,n21]);out['propagated']['n51']={'name':'n51','code':'n30_new⊕n21 (new n30 F2 mixed + n21 D7721 rank7); NOT old n9⊕n21² code','components':['new n30 rank10,D355543','n21 rank7,D7721'],'rank':17,'D':D30*D21,'D_formula':'355543*7721='+str(D30*D21),'hit_theorem':'direct sum of factors full hit bad0; all nonzero hit via first nonzero factor','exact':new51}
print('n30 D',D30,'rank10; n48 D',D30*D18,'rank16; n51 D',D30*D21,'rank17')
# periodic B n30_new (+) k*n21, k=0..10 -> n=30+21k including n240 k10
for k in range(11):
 n=30+21*k;parts=[cand]+[n21]*k;ex=add(parts);Dk=D30*(D21**k);rank=10+7*k
 out['propagated']['n%d'%n]={'name':'n%d'%n,'code':'n30_new⊕n21^%d (new mixed n30 + %d copies of independent n21 D7721); periodic B k=%d'%(k,k,k),'components':['new n30 rank10,D355543']+['n21 rank7,D7721']*k,'rank':rank,'D':Dk,'D_formula':'355543*7721^%d'%k,'hit_theorem':'direct sum of factors full hit bad0; all nonzero hit via first nonzero factor','exact':ex}
 if k>=0:print('n',n,'k',k,'rank',rank,'D',Dk,'Rphi',ex['R_phi'][:100])
out['unaffected']='n27,n27-driven periodic A,n57,n60,n54,n45,n42,n21,n18,n9 factor families unchanged; thresholds n45/n60/n54/n57/n42 alternatives not met by Δ=.0002298778; n30new² etc not records.'
out['Cfull_Z_HL_notes']='Additive exact metrics R2/RJ/Rfull/Ea/target additive; Cfull product; Z product; HminusL=ln Z additive. Candidate exact Z/HminusL equal baseline to precision (guard noise e−227); true partition unchanged.'
json.dump(out,open(P+'own_n30_new_record_and_propagation_phase94.json','w'),indent=1);print('propagated keys',list(out['propagated']))
