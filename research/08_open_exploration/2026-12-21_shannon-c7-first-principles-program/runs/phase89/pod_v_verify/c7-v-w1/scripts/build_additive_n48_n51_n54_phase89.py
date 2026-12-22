#!/usr/bin/env python3
"""Phase-89 independent additive audit n48=n21+n18+n9, n51=n21^2+n9, n54=n21^2+n12: exact Decimal factor stats + blockdiag rank/pivot/D/hit theorem."""
import sys,json,pickle,time,itertools
from decimal import Decimal,getcontext
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
from own_exact_n21_phase87 import exact_stats_D,D0,D1,U,LN1U
from own_exact_n9_phase87 import exact_stats_from_K
from own_n18new_eval import rref,hitfull,D_mitm
getcontext().prec=240
root=Path('/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program');P=Path('outputs')
F=json.load(open(root/'runs/phase79/pod_v_verify/c7-v-w1/outputs/own_factors_phase79.json'));K21=F['n21_D7721']['K'];K18=F['n18_D2069']['K'];K12=F['n12_D153']['K']
# n21 already exact own phase87 receipt
n21=json.load(open(str(root)+'/runs/phase87/pod_v_verify/c7-v-w1/outputs/own_exact_n21_additive_phase87.json'))
# n9 exact from Phase89 baseline K_ORDER
bas9=json.load(open(P/'own_baseline_KORDER_phase89.json'));n9=bas9['exact']
# n18 exact from D_mitm weights
t=time.time();D18=D_mitm(K18);print('D18 from K',len(D18),'seconds',round(time.time()-t,2),flush=True)
t=time.time();n18=exact_stats_D([(d,w,U**w) for d,w,tf in D18],18);print('n18 exact wall',round(time.time()-t,2),flush=True)
# n12 exact from saved D12
D12=pickle.load(open(root/'runs/phase81/pod_v_verify/c7-v-w1/outputs/own_Dsets_phase81.pkl','rb'))['D12'];t=time.time();n12=exact_stats_D(D12,12);print('n12 exact wall',round(time.time()-t,2),flush=True)
print('n21 Rphi',n21['R_phi'][:100]);print('n18 Rphi',n18['R_phi'][:100]);print('n12 Rphi',n12['R_phi'][:100]);print('n9 Rphi',n9['R_phi'][:100]);print('D/hits',len(D18),hitfull(K18),hitfull(K12),hitfull(K21),bas9['float']['hitting'])
fac={'n21':n21,'n18':n18,'n12':n12,'n9':n9}
def blockdiag(Ks):
 rows=[];n=sum(len(K[0]) for K in Ks);off=0
 for K in Ks:
  rk=len(K);m=len(K[0])
  for r in K:rows.append([0]*off+r+[0]*(n-off-m))
  off+=m
 return rows
def build(name,Ks,labels,old=None):
 K=blockdiag(Ks);R,piv=rref(K);print(name,'RREF==K',R==K,'rank',len(R),'piv',piv,'n',len(K[0]),flush=True)
 Dprod=1
 for l in labels:Dprod*=len(fac[l].get('D_vectors',[1]*fac[l].get('D',1))) if False else int(fac[l].get('D',0)) if False else 0
 # use D scalar from stats output ('D' key in n21 is count; n9 ex D; n18 n12 D)
 def dsize(l):return len(fac[l]['D_vectors']) if 'D_vectors' in fac[l] else fac[l]['D']
 Dprod=1
 for l in labels:Dprod*=dsize(l)
 metrics={}
 for k in ['R_phi','R2','RJ','Rfull','Ea','target']:
  metrics[k]=str(sum(Decimal(fac[l][k]) for l in labels))
 metrics['Cfull']=str(Decimal(1))
 for l in labels:metrics['Cfull']=str(Decimal(metrics['Cfull'])*Decimal(fac[l]['Cfull']))
 metrics['Z']=str(Decimal(1))
 for l in labels:metrics['Z']=str(Decimal(metrics['Z'])*Decimal(fac[l]['Z']))
 metrics['HminusL']=str(Decimal(metrics['Z']).ln())
 out={'name':name,'factors':labels,'K':K,'RREF_equals_K':R==K,'rank':len(R),'n':len(K[0]),'pivots':piv,'D_product':Dprod,'hit_nonzero_total':7**len(R)-1,'hit_bad_theorem':'all factors full hit bad0; direct-sum: any nonzero coefficient vector has first nonzero block factor hitting all coords; zero allowed','exact_additive':metrics}
 if old:out['old_record_Rphi_float']=old;out['delta_vs_old_float']=float(metrics['R_phi'])-old
 print(name,'D',Dprod,'Rphi',metrics['R_phi']);print('R2',metrics['R2'],'RJ',metrics['RJ'],'Rfull',metrics['Rfull']);print('Ea',metrics['Ea'],'target',metrics['target'],'Cfull',metrics['Cfull'],'Z',metrics['Z'],flush=True)
 return out
out={}
out['factors_exact']={k:{kk:fac[k][kk] for kk in ['D','R_phi','R2','RJ','Rfull','Ea','target','Cfull','Z']} for k in ['n21','n18','n12','n9']}
out['n18_D18_full']={'D':len(D18),'hist':n18.get('D_hist')}
out['n48']=build('n48',[K21,K18,bas9['K']],['n21','n18','n9'],2.1906430246776196)
out['n51']=build('n51',[K21,K21,bas9['K']],['n21','n21','n9'])
out['n54']=build('n54',[K21,K21,K12],['n21','n21','n12'])
out['note']='n48=n21D7721⊕n18D2069⊕n9KORDER; equals n39⊕n9 and n30_new⊕n18. n51=n21²⊕n9 = n30_new⊕n21. n54=n21²⊕n12 = n33⊕n21. K9 K_ORDER current canonical; Kopt distinct projective same exact metrics <e−170 gives identical additive values. Own exact factor stats: n21 phase87 exact; n9 current KORDER exact; n18/n12 computed own from full D. Hit all nonzero by direct-sum theorem; D product exact; no full float trie, checks exact additive sums/products.'
json.dump(out,open(P/'own_additive_n48_n51_n54_phase89.json','w'),indent=1);print('written')
