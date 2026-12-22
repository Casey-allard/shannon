import json,os,time
from decimal import Decimal,getcontext
from collections import Counter
from math import prod
getcontext().prec=220
W=os.path.dirname(os.path.dirname(os.path.abspath(__file__))); base=json.load(open(W+'/outputs/independent_phase91_baseline_reference.json')); add=json.load(open(W+'/outputs/independent_phase91_additive57_60.json')); w4=json.load(open('/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-08-01_no_such')) if False else json.load(open('/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase91/pod_s_spectral/w4_refreshed_dp/outputs/01_refreshed_dp.json'))
K21=[[1,0,0,0,0,0,1,0,0,0,0,0,0,0,5,0,1,0,4,3,2],[0,1,0,0,0,0,3,0,0,0,0,0,0,0,0,0,6,3,0,2,0],[0,0,1,0,0,0,0,0,2,0,5,0,0,4,0,1,0,0,0,0,5],[0,0,0,1,0,2,0,0,0,0,0,0,0,0,3,0,0,2,0,0,0],[0,0,0,0,1,0,0,0,0,5,0,0,4,0,0,5,6,1,0,0,0],[0,0,0,0,0,0,0,1,4,0,0,0,0,1,0,2,0,0,0,0,0],[0,0,0,0,0,0,0,0,0,0,0,1,0,0,0,0,5,3,0,0,0]]
K18=[[1,0,0,0,0,0,1,0,4,0,0,0,3,5,2,1,0,0],[0,1,0,0,0,0,3,0,0,0,0,3,2,0,0,6,0,0],[0,0,1,0,2,0,0,0,0,0,0,2,0,3,0,0,0,0],[0,0,0,1,0,0,0,5,0,0,3,0,0,0,0,0,0,0,0],[0,0,0,0,0,1,0,0,0,0,0,0,0,0,5,0,5,3],[0,0,0,0,0,0,0,0,0,1,0,3,0,0,0,5,0,0]]
K9=[[1,4,0,5,0,6,1,6,4],[0,0,1,0,0,1,0,3,5],[0,0,0,0,1,4,2,4,6]]
def rref(M):
 A=[r[:] for r in M]; rows=len(A); cols=len(A[0]); piv=[]; r=0
 for c in range(cols):
  f=next((i for i in range(r,rows) if A[i][c]%7),None)
  if f is None: continue
  A[r],A[f]=A[f],A[r]; inv=pow(A[r][c],-1,7); A[r]=[(x*inv)%7 for x in A[r]]; piv.append(c)
  for i in range(rows):
   if i!=r and A[i][c]%7:
    q=A[i][c]; A[i]=[(A[i][j]-q*A[r][j])%7 for j in range(cols)]
  r+=1
  if r==rows: break
 return A,piv,r
def blockdiag(Klist):
 n=sum(len(k[0]) for k in Klist); out=[]; off=0
 for K in Klist:
  w=len(K[0]); out += [[0]*off+r+[0]*(n-off-w) for r in K]; off+=w
 return out
M={l:{k:Decimal(base['factors'][l]['metrics'][k]) for k in ['Z','Ea','target','Cfull','R2','Rphi','RJ','Rfull','HminusL']} for l in ['n21','n18','n9']}; M['n15']={k:Decimal(add['factor_n15']['metrics'][k]) for k in ['Z','Ea','target','Cfull','R2','Rphi','RJ','Rfull','HminusL']}
Ds={l:sorted([tuple(x) for x in v['hist'].items()]) if False else {int(k):v for k,v in base['factors'][l]['hist'].items()} for l in ['n21','n18','n9']}; Ds['n15']=add['factor_n15']['hist']; Ds['n15']={int(k):v for k,v in Ds['n15'].items()}
def histconv(labels):
 hist={0:1}
 for l in labels:
  new={}
  for a,ca in hist.items():
   for b,cb in Ds[l].items(): new[a+b]=new.get(a+b,0)+ca*cb
  hist=new
 return dict(sorted(hist.items()))
out={'note':'Independent corrected probability-weighted Decimal220 additive products; ranks/pivs actual blockdiag RREF; hist convolutions full Python ints; hitting direct-sum theorem factors bad0; prior/noC Rphi from PodS w4 refreshed DP floats (authoritative exact additive here); newly recorded explicit minima/periodic improvements because prior explicit additive records absent per PodS w4 search.','families':{}}
def audit_family(name,recs):
 out['families'][name]={}
 for n,k,labels,old in recs:
  Kb=blockdiag([{'n21':K21,'n18':K18,'n9':K9}[l] for l in labels]); R,piv,rank=rref(Kb); hist=histconv(labels); Dprod=prod(sum(Ds[l].values()) for l in labels)
  met={}; met['Z']=prod(M[l]['Z'] for l in labels); met['Cfull']=prod(M[l]['Cfull'] for l in labels)
  for key in ['Ea','target','R2','Rphi','RJ','Rfull']: met[key]=sum((M[l][key] for l in labels),Decimal(0))
  met['HminusL']=met['Z'].ln(); assert sum(hist.values())==Dprod
  oldd=Decimal(str(old)); diff=met['Rphi']-oldd
  rec={'n':n,'k':k,'labels':labels,'rank':rank,'pivots':piv,'D':Dprod,'hist_sum':sum(hist.values()),'metrics':{key:str(v) for key,v in met.items()},'prior_noC_oldRphi_float':str(old),'new_minus_old_noC':str(diff),'strict_lower_old_noC':diff<0,'HminusL_equals_sum_factors':str(met['HminusL']-sum((M[l]['HminusL'] for l in labels),Decimal(0)))}
  out['families'][name][str(n)]=rec; print(name,n,'k',k,'labels',labels,'rank',rank,'piv',piv,'D',Dprod,'Rphi',str(met['Rphi'])[:48],'old_noC',old,'delta',str(diff)[:32],'Hdiff',rec['HminusL_equals_sum_factors'])
n27recs=[]
for e in w4['n27_driven_periodic']:
 k=e['k']; n=e['n']; labels=['n18','n9']+['n21']*k; old=e['noC_min']['R_phi']; n27recs.append((n,k,labels,old))
audit_family('n27_driven_n27plus_kM21',n27recs)
c9recs=[]
for e in w4['C9_driven_periodic']:
 if e['k']<1: continue
 k=e['k']; n=e['n']; labels=['n9']+['n21']*k; old=e['noC_min']['R_phi']; c9recs.append((n,k,labels,old))
audit_family('n9_driven_n9plus_kM21',c9recs)
# n57/n60 record identities and ties
out['n57_n60']={'n57':{'labels':['n21','n21','n15'],'Rphi':add['products']['n57']['metrics']['Rphi'],'D':add['products']['n57']['D'],'rank':add['products']['n57']['rank'],'status':'newly recorded explicit additive min; equals prior/noC DP min float2.5812805763872247 within rounding; NOT improvement; independent of n27'},'n60':{'labels':['n21','n21','n18'],'Rphi':add['products']['n60']['metrics']['Rphi'],'D':add['products']['n60']['D'],'rank':add['products']['n60']['rank'],'status':'newly recorded explicit additive min; equals prior/noC DP min float2.713944323996245 within rounding; NOT improvement; independent of n27'}}
out['classification']={'n27_driven':{'k0':'n27 Phase90 newly recorded new record vs old n27; k1 n48 existing Phase89 record unchanged; k2..10 n69,90,111,132,153,174,195,216,237 newly recorded periodic additive improvements over old/noC DP minima by Delta=old n9 D41? actually old n27−new n27=.00463122363273808828; prior explicit additive records absent per PodS w4 search'},'n9_driven':'k1 n30 existing record; k2 n51 existing record; k3..10 n72,93,114,135,156,177,198,219 newly recorded periodic additive improvements over old/noC DP minima by old n30−new n30=.0091068147171433; factors n9new+M21^k; prior explicit additive records absent per PodS w4 search','n57_n60':'newly recorded explicit additive minima but no improvement (tie prior/noC DP); independent of n27'}
json.dump(out,open(W+'/outputs/independent_phase91_periodic_records.json','w'),indent=1)
