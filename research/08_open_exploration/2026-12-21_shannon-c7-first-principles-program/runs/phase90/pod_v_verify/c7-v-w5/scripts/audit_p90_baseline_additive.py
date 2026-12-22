import json,os,sys,time,itertools
from math import prod
from decimal import Decimal,getcontext
from collections import Counter
import numpy as np
D88='/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase88/pod_v_verify/c7-v-w5'
src88=open(D88+'/scripts/audit_p88_kopt_decimal_propagation.py').read(); prefix=src88[:src88.index('K21=')]
exec(open(os.path.join(os.path.dirname(os.path.abspath(__file__)),'verify_lib_ref.py')).read().split("from collections import Counter")[0]); from collections import Counter
exec(prefix)
getcontext().prec=260
K21=[[1,0,0,0,0,0,1,0,0,0,0,0,0,0,5,0,1,0,4,3,2],[0,1,0,0,0,0,3,0,0,0,0,0,0,0,0,0,6,3,0,2,0],[0,0,1,0,0,0,0,0,2,0,5,0,0,4,0,1,0,0,0,0,5],[0,0,0,1,0,2,0,0,0,0,0,0,0,0,3,0,0,2,0,0,0],[0,0,0,0,1,0,0,0,0,5,0,0,4,0,0,5,6,1,0,0,0],[0,0,0,0,0,0,0,1,4,0,0,0,0,1,0,2,0,0,0,0,0],[0,0,0,0,0,0,0,0,0,0,0,1,0,0,0,0,5,3,0,0,0]]
K18=[[1,0,0,0,0,0,1,0,4,0,0,0,3,5,2,1,0,0],[0,1,0,0,0,0,3,0,0,0,0,3,2,0,0,6,0,0],[0,0,1,0,2,0,0,0,0,0,0,2,0,3,0,0,0,0],[0,0,0,1,0,0,0,5,0,0,3,0,0,0,0,0,0,5],[0,0,0,0,0,1,0,0,0,0,0,0,0,0,5,0,5,3],[0,0,0,0,0,0,0,0,0,1,0,3,0,0,0,5,0,0]]
K12=[[1,0,0,0,2,2,0,0,0,3,0,0],[0,1,0,0,0,0,2,5,4,0,0,4],[0,0,1,0,0,0,4,0,5,0,0,0],[0,0,0,1,0,4,6,5,6,0,2,0]]
K9=[[1,4,0,5,0,6,1,6,4],[0,0,1,0,0,1,0,3,5],[0,0,0,0,1,4,2,4,6]]
Ks={'n21':K21,'n18':K18,'n12':K12,'n9':K9}; M={}; Ds={}; out={'factors':{},'products':{}}
for lab,K in Ks.items():
 t=time.time(); R,piv,rank=rref(K); rr,total,bad=brutehit(K); DD=mitm_D(K); Ds[lab]=DD; m=metrics_dec(K,DD); hist=dict(sorted(Counter(int(np.sum(d!=0)) for d in DD).items())); print('FACTOR',lab,'rank',rank,'piv',piv,'brute',total,'bad',bad,'D',len(DD),'hist sum',sum(hist.values()),'sec',round(time.time()-t,2),flush=True); M[lab]=m; out['factors'][lab]={'K':K,'rank':rank,'pivots':piv,'brute_nonzero':total,'hitting_bad':bad,'D':len(DD),'hist':hist,'metrics':{k:str(m[k]) for k in ['Z','Ea','target','Cfull','R2','Rphi','RJ','Rfull','HminusL']}}
def blockdiag(Klist):
 n=sum(len(k[0]) for k in Klist); out=[]; off=0
 for K in Klist:
  w=len(K[0]); out += [[0]*off+r+[0]*(n-off-w) for r in K]; off+=w
 return out
def blockaudit(lab,labels):
 Klist=[Ks[x] for x in labels]; Kb=blockdiag(Klist); R,piv,rank=rref(Kb); hist=Counter({0:1}); Dprod=1
 for x in labels:
  DD=Ds[x]; Dprod*=len(DD); h=Counter(int(np.sum(d!=0)) for d in DD); new=Counter()
  for a,ca in hist.items():
   for b,cb in h.items(): new[a+b]+=ca*cb
  hist=new
 hist=dict(sorted(hist.items())); met={}
 met['Z']=prod(M[x]['Z'] for x in labels); met['Cfull']=prod(M[x]['Cfull'] for x in labels)
 for k in ['Ea','target','R2','Rphi','RJ','Rfull']: met[k]=sum((M[x][k] for x in labels),Decimal(0))
 met['HminusL']=met['Z'].ln(); print('PRODUCT',lab,labels,'n',len(Kb[0]),'rank',rank,'piv',piv,'D',Dprod,'hist sum',sum(hist.values()),'HminusL_add_sum_diff',str(met['HminusL']-sum((M[x]['HminusL'] for x in labels),Decimal(0))))
 for k in ['Z','Ea','target','Cfull','R2','Rphi','RJ','Rfull','HminusL']: print(lab,k,str(met[k])[:240])
 out['products'][lab]={'labels':labels,'n':len(Kb[0]),'rank':rank,'pivots':piv,'K_blockdiag':Kb,'D':Dprod,'hist':hist,'hist_sum':sum(hist.values()),'metrics':{k:str(v) for k,v in met.items()}}
blockaudit('n48',['n21','n18','n9']); blockaudit('n51',['n21','n21','n9']); blockaudit('n54',['n21','n21','n12'])
json.dump(out,open(os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),'outputs','independent_phase90_baseline_additive260.json'),'w'),indent=1)
