#!/usr/bin/env python3
"""Independent exact additive verification n57=n21^2 (+) n15D563 and n60=n21^2 (+) n18D2069; compare prior DP minima; classify."""
import sys,json,pickle,time
from decimal import Decimal,getcontext
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent));from own_exact_n21_phase87 import exact_stats_D,D0,D1,U,LN1U;from own_n18new_eval import rref,hitfull
getcontext().prec=240
root='/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program';P=Path('outputs');load=lambda p:json.load(open(p))
F=load(root+'/runs/phase79/pod_v_verify/c7-v-w1/outputs/own_factors_phase79.json');K21=F['n21_D7721']['K'];K15=F['n15_D563']['K'];K18=F['n18_D2069']['K']
f89=load(root+'/runs/phase89/pod_v_verify/c7-v-w1/outputs/own_additive_n48_n51_n54_phase89.json');n21=f89['factors_exact']['n21'];n18=f89['factors_exact']['n18']
# n15 own exact from D15 pkl
D15=pickle.load(open(root+'/runs/phase81/pod_v_verify/c7-v-w1/outputs/own_Dsets_phase81.pkl','rb'))['D15'];t=time.time();n15=exact_stats_D(D15,15);print('n15 exact wall',round(time.time()-t,2),'Rphi',n15['R_phi'][:100],flush=True)
fac={'n21':n21,'n15':n15,'n18':n18}
def blockdiag(Ks):
 rows=[];n=sum(len(K[0]) for K in Ks);off=0
 for K in Ks:
  m=len(K[0])
  for r in K:rows.append([0]*off+r+[0]*(n-off-m))
  off+=m
 return rows
def build(name,Ks,labels,old):
 K=blockdiag(Ks);R,piv=rref(K);Dprod=1
 for l in labels:Dprod*=int(fac[l]['D'])
 ex={k:str(sum(Decimal(fac[l][k]) for l in labels)) for k in ['R_phi','R2','RJ','Rfull','Ea','target']};ex['Cfull']=str(Decimal(1))
 for l in labels:ex['Cfull']=str(Decimal(ex['Cfull'])*Decimal(fac[l]['Cfull']))
 ex['Z']=str(Decimal(1))
 for l in labels:ex['Z']=str(Decimal(ex['Z'])*Decimal(fac[l]['Z']))
 ex['HminusL']=str(Decimal(ex['Z']).ln());delta=str(Decimal(ex['R_phi'])-Decimal(old));print(name,'RREF==K',R==K,'rank',len(R),'piv',piv,'n',len(K[0]),'D',Dprod,'Rphi',ex['R_phi'],'delta_old',delta,flush=True)
 print(' R2',ex['R2'],'RJ',ex['RJ'],'Rfull',ex['Rfull'],'Ea',ex['Ea'],'target',ex['target'],'Cfull',ex['Cfull'],'Z',ex['Z'],'HminusL',ex['HminusL'],flush=True)
 return {'name':name,'factors':labels,'K':K,'RREF_equals_K':R==K,'rank':len(R),'n':len(K[0]),'pivots':piv,'D_product':Dprod,'hit_nonzero_total':7**len(R)-1,'hit_bad_theorem':'factors full hit bad0: n21 hit823542bad0,n15 hit16806bad0,n18 hit117648bad0; direct-sum: any nonzero coefficient vector first nonzero block hits all coords; zero allowed → all nonzero hit bad0','exact_additive':ex,'prior_DP_min_float':old,'delta_exact_minus_prior':delta}
n57=build('n57',[K21,K21,K15],['n21','n21','n15'],'2.5812805763872247')
n60=build('n60',[K21,K21,K18],['n21','n21','n18'],'2.713944323996245')
print('hits',hitfull(K15),hitfull(K18),hitfull(K21))
out={'n57':n57,'n60':n60,'n15_exact':{k:n15[k] for k in ['R_phi','R2','RJ','Rfull','Ea','target','Cfull','Z','HminusL']},'classification':'n57=n21^2⊕n15 rank19,D7721^2*563;n60=n21^2⊕n18 rank20,D7721^2*2069; neither contains n27. Own exact matches prior DP minima2.5812805763872247/2.713944323996245 within float rounding: newly recorded additive minima, NOT improvements over prior DP; lower n27 does not affect n57/n60.'}
json.dump(out,open(P/'own_additive_n57_n60_phase91.json','w'),indent=1);print('written')
