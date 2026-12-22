#!/usr/bin/env python3
"""Own Phase-68: factor eval, block-diagonal n21=n15⊕K6min, n24=n15⊕n9C1, full product D-trie + brute hitting all nonzero."""
import sys,json,time,itertools,math
from collections import Counter
from pathlib import Path
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parent))
from own_n18new_eval import rref,hitfull,D_mitm,stats
ROOT=Path(__file__).resolve().parents[1]
K15=[[1,0,0,3,4,0,0,1,0,0,2,0,1,0,0],[0,1,0,2,0,0,0,3,0,0,0,0,6,0,3],[0,0,1,0,0,0,2,0,0,0,0,5,0,3,0],[0,0,0,0,0,1,0,0,5,0,5,3,0,0,0],[0,0,0,0,0,0,0,0,0,1,0,0,5,0,3]]
K6=[[1,0,3,4,6,2],[0,1,0,3,2,0]]
K9=[[1,0,4,3,5,1,0,6,0],[0,1,2,0,0,4,0,5,3],[0,0,0,0,0,0,1,2,3]]
def blockdiag(A,B):
 nA=len(A[0]);mA=len(B[0]);return [r+[0]*mA for r in A]+[[0]*nA+r for r in B]
def factor(K,tag):
 R,piv=rref(K);bad,total=hitfull(R);D=D_mitm(R);st=stats(D,len(R[0]));out={'name':tag,'K':K,'RREF':R,'rank':len(R),'pivots':piv,'hitting_bad':bad,'hitting_nonzero':total,'D':len(D),'Z':st['Z'],'Ea':st['Ea'],'target':st['target'],'Cfull':st['Cfull'],'R_phi':st['R_phi'],'R2':st['R2'],'RJ':st['RJ'],'Rfull':st['Rfull'],'EC':st['EC'],'weight_hist':{str(w):c for w,c in sorted(Counter(x[1] for x in D).items())},'_D':D};print('FACTOR',tag,{k:out[k] for k in ['rank','pivots','hitting_bad','D','R_phi','R2','RJ','Rfull']},flush=True);return out
def brute_hitting_chunked(K,chunk=120000):
 R,piv=rref(K);A=np.array(R,dtype=np.int32);m=len(R);bad=0;total=0;t=time.time()
 for st in range(1,7**m,chunk):
  en=min(st+chunk,7**m);idx=np.arange(st,en,dtype=np.int64);cs=np.empty((len(idx),m),dtype=np.int32)
  for j in range(m-1,-1,-1):cs[:,j]=idx%7;idx//=7
  v=(cs@A)%7;h=np.any((v==3)|(v==4),axis=1);bad+=int(np.sum(~h));total+=len(idx)
 return {'bad_nonzero':bad,'nonzero_tested':total,'wall':round(time.time()-t,2)}
out={};t0=time.time();F15=factor(K15,'n15_final');F6=factor(K6,'K6min');F9=factor(K9,'n9C1');facs={'n15':F15,'K6min':F6,'n9C1':F9};out['factors']={k:{kk:vv for kk,vv in v.items() if kk!='_D'} for k,v in facs.items()}
for tag,other,n in [('n21_K15_plus_K6min',F6,21),('n24_K15_plus_n9C1',F9,24)]:
 K21=blockdiag(K15,other['K'] if 'K' in other else []);R,piv=rref(K21);t=time.time();Dprod=[(d1+d2,w1+w2,t1*t2) for d1,w1,t1 in F15['_D'] for d2,w2,t2 in other['_D']];st=stats(Dprod,n);t1=time.time();hit=brute_hitting_chunked(K21);t2=time.time();
 add={k:F15['_R_'+k] if False else None for k in []}
 sums={'R_phi':F15['R_phi']+other['R_phi'],'R2':F15['R2']+other['R2'],'RJ':F15['RJ']+other['RJ'],'Rfull':F15['Rfull']+other['Rfull'],'Ea':F15['Ea']+other['Ea'],'target':F15['target']+other['target'],'Z':F15['Z']*other['Z'],'Cfull':F15['Cfull']*other['Cfull']}
 diffs={k:st[k]-sums[k] for k in ['R_phi','R2','RJ','Rfull','Ea','target','Z','Cfull']};o={'K':K21,'RREF':R,'rank':len(R),'pivots':piv,'D':len(Dprod),'D_expected':F15['D']*other['D'],'Z':st['Z'],'Ea':st['Ea'],'target':st['target'],'Cfull':st['Cfull'],'R_phi':st['R_phi'],'R2':st['R2'],'RJ':st['RJ'],'Rfull':st['Rfull'],'EC':st['EC'],'weight_hist':{str(w):c for w,c in sorted(Counter(x[1] for x in Dprod).items())},'additivity_expected':sums,'additivity_diff':diffs,'hitting_brute':hit,'walls':{'product_trie':round(t1-t,2),'hitting':round(t2-t1,2)}};out[tag]=o;print(tag,{k:o[k] for k in ['rank','pivots','D','R_phi','R2','RJ','Rfull','Z','Ea','target','Cfull','hitting_brute','walls']},'Diffs',diffs,flush=True)
out['wall_total']=round(time.time()-t0,2);json.dump(out,open(ROOT/'outputs'/'own_products_phase68.json','w'),indent=1)
