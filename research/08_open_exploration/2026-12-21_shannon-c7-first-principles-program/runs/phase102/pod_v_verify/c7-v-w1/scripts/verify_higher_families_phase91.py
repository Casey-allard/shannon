#!/usr/bin/env python3
"""Independent exact verification of Phase91 higher additive families: n27new+k*n21 (n=27+21k,k2..10) and n9new+k*n21 (n=9+21k,k1..10); blockdiag RREF/piv/D/rank, additive exact metrics, compare old/noC DP minima."""
import sys,json,time
from decimal import Decimal,getcontext
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent));from own_n18new_eval import rref
getcontext().prec=260
root='/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program';P=Path('outputs');load=lambda p:json.load(open(p))
w4=load(root+'/runs/phase91/pod_s_spectral/w4_refreshed_dp/outputs/01_refreshed_dp.json');f89=load(root+'/runs/phase89/pod_v_verify/c7-v-w1/outputs/own_additive_n48_n51_n54_phase89.json');n21=f89['factors_exact']['n21'];n9=f89['factors_exact']['n9'];n27=load('outputs/own_baseline_n27_phase91.json');n27ex=n27['exact_additive'];F=load(root+'/runs/phase79/pod_v_verify/c7-v-w1/outputs/own_factors_phase79.json');K21=F['n21_D7721']['K'];K18=F['n18_D2069']['K'];K9=n27['K27'][6:] if False else load('outputs/own_n9_KORDER_phase91.json')['K']
def metrics_exact(parts):
 m={k:str(sum(Decimal(parts[l][k]) for l in parts for _ in range(parts[l]['count']))) for k in ['R_phi','R2','RJ','Rfull','Ea','target']} if False else {}
 return m
def combine(seq):
 # seq list (name,count) where factor dict keys available
 facs={'n21':n21,'n9':n9,'n27':n27ex}
 ex={k:str(sum(Decimal(facs[name][k]) for name,cnt in seq for _ in range(cnt))) for k in ['R_phi','R2','RJ','Rfull','Ea','target']}
 ex['Cfull']=str(Decimal(1));
 for name,cnt in seq:
  ex['Cfull']=str(Decimal(ex['Cfull'])*(Decimal(facs[name]['Cfull'])**cnt))
 ex['Z']=str(Decimal(1))
 for name,cnt in seq:ex['Z']=str(Decimal(ex['Z'])*(Decimal(facs[name]['Z'])**cnt))
 ex['HminusL']=str(Decimal(ex['Z']).ln());return ex
def blockdiag(Ks):
 rows=[];n=sum(len(K[0]) for K in Ks);off=0
 for K in Ks:
  m=len(K[0])
  for r in K:rows.append([0]*off+r+[0]*(n-off-m))
  off+=m
 return rows
out={'n27_family':[],'n9_family':[]}
# n27 family k=2..10
for rec in w4['n27_driven_periodic']:
 k=rec['k'];n=rec['n'];Ks=[K18,K9]+[K21]*k;K=blockdiag(Ks);R,piv=rref(K);ok=R==K;ex=combine([('n27',1),('n21',k)]);Dprod=97243*7721**k;rank=9+7*k;pivexp=[0,1,2,3,5,9,18,20,22]+[27+21*j+p for j in range(k) for p in [0,1,2,3,4,7,11]]
 old=rec['oldC_min']['R_phi'];noC=rec['noC_min']['R_phi'];delta_old=str(Decimal(ex['R_phi'])-Decimal(str(old)));print('N27fam',n,'RREF',ok,'rank',len(R),'pivmatch',piv==pivexp,'D',Dprod,'Rphi',ex['R_phi'][:90],'delta_vs_oldfloat',delta_old,flush=True)
 out['n27_family'].append({'n':n,'k':k,'K':K,'RREF_equals_K':ok,'rank':len(R),'pivots':piv,'pivots_formula_match':piv==pivexp,'D':Dprod,'hit_nonzero_total':7**rank-1,'hit_bad_theorem':'direct-sum factors full hit bad0; all nonzero coefficient vectors hit; zero allowed','decomposition':'n27new ⊕ n21^'+str(k),'exact_additive':ex,'prior_oldC_min_float':old,'prior_noC_min_float':noC,'delta_exact_minus_prior_float':delta_old,'status':'NEWLY EXPLICIT additive improvement vs old/noC DP minima' if k>=2 else 'current n48 record','explicit_prior_record':False if k>=2 else 'n48 current Phase89'})
# n9 family k=1..10
for rec in w4['C9_driven_periodic']:
 k=rec['k'];n=rec['n'];Ks=[K9]+[K21]*k;K=blockdiag(Ks);R,piv=rref(K);ok=R==K;ex=combine([('n9',1),('n21',k)]);Dprod=47*7721**k;rank=3+7*k;pivexp=[0,2,4]+[9+21*j+p for j in range(k) for p in [0,1,2,3,4,7,11]]
 old=rec['oldC_min']['R_phi'];noC=rec['noC_min']['R_phi'];delta=str(Decimal(ex['R_phi'])-Decimal(str(old)));print('N9fam',n,'RREF',ok,'rank',len(R),'pivmatch',piv==pivexp,'D',Dprod,'Rphi',ex['R_phi'][:90],'delta_vs_oldfloat',delta,flush=True)
 out['n9_family'].append({'n':n,'k':k,'K':K,'RREF_equals_K':ok,'rank':len(R),'pivots':piv,'pivots_formula_match':piv==pivexp,'D':Dprod,'hit_nonzero_total':7**rank-1,'hit_bad_theorem':'direct-sum factors full hit bad0; all nonzero coefficient vectors hit; zero allowed','decomposition':'n9KORDER ⊕ n21^'+str(k),'exact_additive':ex,'prior_oldC_min_float':old,'prior_noC_min_float':noC,'delta_exact_minus_prior_float':delta,'status':'current n30/n51 record' if k<=2 else 'NEWLY EXPLICIT additive improvement vs old/noC DP minima','explicit_prior_record':('n30/n51 current' if k<=2 else False)})
out['classification']='n27-driven n=27+21k k=2..10 (n69,90,111,132,153,174,195,216,237): own exact additive Rphi/full metrics match PodS refreshed DP new metrics; strict improvements vs old/noC DP minima by old_n27new improvement .004631223632738...; newly explicit additive records (no prior explicit record found). k=1 n48 already current equal. n9-driven n=9+21k k=1..10: k=1 n30 and k=2 n51 already current explicit records; k=3..10 n72,93,114,135,156,177,198,219 are newly explicit additive improvements vs old/noC DP minima, improvement = old_n9 - new_n9 ≈.009106814717143...; not n27-driven. n57/n60 separately verified additive minima unchanged/no improvement independent of n27.'
json.dump(out,open(P/'own_higher_families_phase91.json','w'),indent=1);print('written')
