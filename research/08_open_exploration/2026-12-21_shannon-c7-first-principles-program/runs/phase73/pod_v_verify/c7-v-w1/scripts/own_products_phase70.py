#!/usr/bin/env python3
"""Own Phase-70: n18 D2069⊕line -> n21, n18 D2069⊕K6min -> n24; full product D-trie + brute all nonzero hitting."""
import sys,json,time,itertools
from collections import Counter
from pathlib import Path
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parent))
from own_n18new_eval import rref,hitfull,D_mitm,stats
ROOT=Path(__file__).resolve().parents[1]
K18=[[1,0,0,0,0,0,1,0,4,0,0,0,3,5,2,1,0,0],[0,1,0,0,0,0,3,0,0,0,0,3,2,0,0,6,0,0],[0,0,1,0,2,0,0,0,0,0,0,2,0,3,0,0,0,0],[0,0,0,1,0,0,0,5,0,0,3,0,0,0,0,0,0,5],[0,0,0,0,0,1,0,0,0,0,0,0,0,0,5,0,5,3],[0,0,0,0,0,0,0,0,0,1,0,3,0,0,0,5,0,0]]
LINE=[[1,2,3]]
K6=[[1,0,3,4,6,2],[0,1,0,3,2,0]]
def blockdiag(A,B):
 nA=len(A[0]);mB=len(B[0]);return [r+[0]*mB for r in A]+[[0]*nA+r for r in B]
def factor(K,tag,n):
 R,piv=rref(K);bad,total=hitfull(R);D=D_mitm(R);st=stats(D,n);out={'name':tag,'K':K,'rank':len(R),'pivots':piv,'hitting_bad':bad,'hitting_nonzero':total,'D':len(D),'Z':st['Z'],'Ea':st['Ea'],'target':st['target'],'Cfull':st['Cfull'],'R_phi':st['R_phi'],'R2':st['R2'],'RJ':st['RJ'],'Rfull':st['Rfull'],'EC':st['EC'],'weight_hist':{str(w):c for w,c in sorted(Counter(x[1] for x in D).items())},'_D':D};print('FACTOR',tag,{k:out[k] for k in ['rank','pivots','hitting_bad','hitting_nonzero','D','Z','Ea','target','Cfull','R_phi','R2','RJ','Rfull']},flush=True);return out
def brute_hitting_chunked(K,chunk=120000):
 R,piv=rref(K);A=np.array(R,dtype=np.int32);m=len(R);bad=0;total=0;t=time.time()
 for st in range(1,7**m,chunk):
  en=min(st+chunk,7**m);idx=np.arange(st,en,dtype=np.int64);cs=np.empty((len(idx),m),dtype=np.int32)
  for j in range(m-1,-1,-1):cs[:,j]=idx%7;idx//=7
  v=(cs@A)%7;h=np.any((v==3)|(v==4),axis=1);bad+=int(np.sum(~h));total+=len(idx)
 return {'bad_nonzero':bad,'nonzero_tested':total,'wall':round(time.time()-t,2)}
out={};t0=time.time();F18=factor(K18,'n18_final_D2069',18);FL=factor(LINE,'line_L123',3);F6=factor(K6,'K6min',6);out['factors']={k:{kk:vv for kk,vv in v.items() if kk!='_D'} for k,v in {'n18':F18,'line':FL,'K6min':F6}.items()}
for tag,other,n in [('n21_n18D2069_plus_line',FL,21),('n24_n18D2069_plus_K6min',F6,24)]:
 K21=blockdiag(K18,other['K']);R,piv=rref(K21);t=time.time();Dprod=[(d1+d2,w1+w2,t1*t2) for d1,w1,t1 in F18['_D'] for d2,w2,t2 in other['_D']];st=stats(Dprod,n);t1=time.time();hit=brute_hitting_chunked(K21);t2=time.time();sums={'R_phi':F18['R_phi']+other['R_phi'],'R2':F18['R2']+other['R2'],'RJ':F18['RJ']+other['RJ'],'Rfull':F18['Rfull']+other['Rfull'],'Ea':F18['Ea']+other['Ea'],'target':F18['target']+other['target'],'Z':F18['Z']*other['Z'],'Cfull':F18['Cfull']*other['Cfull']};diffs={k:st[k]-sums[k] for k in ['R_phi','R2','RJ','Rfull','Ea','target','Z','Cfull']};o={'K':K21,'rank':len(R),'pivots':piv,'D':len(Dprod),'D_expected':F18['D']*other['D'],'Z':st['Z'],'Ea':st['Ea'],'target':st['target'],'Cfull':st['Cfull'],'R_phi':st['R_phi'],'R2':st['R2'],'RJ':st['RJ'],'Rfull':st['Rfull'],'EC':st['EC'],'weight_hist':{str(w):c for w,c in sorted(Counter(x[1] for x in Dprod).items())},'additivity_expected':sums,'additivity_diff':diffs,'hitting_brute':hit,'walls':{'product_trie':round(t1-t,2),'hitting':round(t2-t1,2)}};out[tag]=o;print(tag,{k:o[k] for k in ['rank','pivots','D','Z','Ea','target','Cfull','R_phi','R2','RJ','Rfull','hitting_brute','walls']},'Diffs',diffs,flush=True)
out['wall_total']=round(time.time()-t0,2);json.dump(out,open(ROOT/'outputs'/'own_products_phase70.json','w'),indent=1)
