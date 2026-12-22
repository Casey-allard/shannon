#!/usr/bin/env python3
"""Propagate verified new n33 (n12 coset mix with K21) to n54=n33new⊕n21; exact metrics, corrected new-factor D/rank metadata."""
import json
from decimal import Decimal,getcontext
getcontext().prec=240
P='outputs/';load=lambda p:json.load(open(P+p));c=load('own_n33_candidate_exact_phase95.json');new33=c['exact'];old33=c['old_n33_exact'];f=load('own_factors_additive_phase89.json');n21=f['factors_exact']['n21'];n54old=f['n54']['exact_additive'] if 'n54' in f else None
print('f keys',list(f.keys()));
# find old n54 from factors additive
if n54old is None:print('no n54 key',list(f));raise SystemExit
mets=['R_phi','R2','RJ','Rfull','Ea','target'];delta={k:Decimal(old33[k])-Decimal(new33[k]) for k in mets};delta['Cfull_ratio']=Decimal(new33['Cfull'])/Decimal(old33['Cfull']);print('delta metrics old33-new33', {k:str(v)[:90] for k,v in delta.items()})
def addparts(parts):
 out={k:str(sum(Decimal(p[k]) for p in parts)) for k in mets};out['Cfull']=str(Decimal(1))
 for p in parts:out['Cfull']=str(Decimal(out['Cfull'])*Decimal(p['Cfull']))
 out['Z']=str(Decimal(1))
 for p in parts:out['Z']=str(Decimal(out['Z'])*Decimal(p['Z']))
 out['HminusL']=str(Decimal(out['Z']).ln());return out
new54=addparts([new33,n21]);out={'new_n33':{'exact':new33,'old_n33':old33,'rank':11,'D':1158705,'U':{'row':3,'col':10,'val':2},'K_structure':'[[U,K12],[K21,0]] natural a21 then b12; U only row3 col10=2 (j10,c1,t=[0,0,0,2])','D_build':'D21 signed kernel7721 rows; K12 cosets zero153,±2e3 size149; a10 counts +1:2826,0:2069,-1:2826; D=2069*153+5652*149=1,158,705 unique,kernel0 row,rank11,piv[0,1,2,3,4,7,10,11,21,22,23]; hitting factor theorem K12 hit2400bad0,K21 hit823542bad0 => all7^11−1 nonzero hit bad0','delta_old_minus_new':{k:str(v) for k,v in delta.items()}},'new_n54':{'exact':new54,'rank':18,'D':1158705*7721,'D_formula':'1158705*7721='+str(1158705*7721),'code':'n33_new⊕n21 independent; distinct new mixed code, NOT old n21²⊕n12/D9120917673','hit_theorem':'direct sum full-hit factors; all nonzero hit'},'thresholds':'Δ33=.00176477157 <.00706... etc: n42,n45,n48,n51,n57,n60,n27 alternatives not beaten; only n33 new and n54 new automatic. New n54 Rphi '+new54['R_phi']+' < old n54 '+n54old['R_phi']+'.'}
json.dump(out,open(P+'own_n33_new_record_and_n54_propagation_phase95.json','w'),indent=1);print('NEW33',json.dumps(new33,indent=1));print('NEW54',json.dumps(new54,indent=1));print('old54 Rphi',n54old['R_phi']);print('n54 D',1158705*7721,'delta Rphi',delta['R_phi'])
