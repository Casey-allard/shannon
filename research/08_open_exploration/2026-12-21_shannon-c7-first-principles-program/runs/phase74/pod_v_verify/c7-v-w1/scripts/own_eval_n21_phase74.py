#!/usr/bin/env python3
"""Own generic n21/n24 candidate evaluator: RREF, brute all nonzero, MITM full kernel D, trie stats, hist."""
import sys,json,time
from collections import Counter
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
from own_n18new_eval import rref,D_mitm,stats
import numpy as np
def brute_hitting_chunked(K,chunk=120000):
 R,piv=rref(K);A=np.array(R,dtype=np.int32);m=len(R);bad=0;total=0;t=time.time()
 for st in range(1,7**m,chunk):
  en=min(st+chunk,7**m);idx=np.arange(st,en,dtype=np.int64);cs=np.empty((len(idx),m),dtype=np.int32)
  for j in range(m-1,-1,-1):cs[:,j]=idx%7;idx//=7
  v=(cs@A)%7;h=np.any((v==3)|(v==4),axis=1);bad+=int(np.sum(~h));total+=len(idx)
 return {"bad_nonzero":bad,"nonzero_tested":total,"wall":round(time.time()-t,2)}
def evalk(K):
 t=time.time();R,piv=rref(K);t1=time.time();D=D_mitm(R);t2=time.time();st=stats(D,len(R[0]));t3=time.time();hit=brute_hitting_chunked(R);t4=time.time();return {'K':K,'RREF':R,'rank':len(R),'pivots':piv,'D':len(D),'hitting':hit,'Z':st['Z'],'Ea':st['Ea'],'target':st['target'],'Cfull':st['Cfull'],'R_phi':st['R_phi'],'R2':st['R2'],'RJ':st['RJ'],'Rfull':st['Rfull'],'EC':st['EC'],'weight_hist':{str(w):c for w,c in sorted(Counter(x[1] for x in D).items())},'walls':{'rref':round(t1-t,2),'D':round(t2-t1,2),'trie':round(t3-t2,2),'hit':round(t4-t3,2)}}
if __name__=='__main__':
 K=[[1,0,0,0,0,0,0,1,0,4,0,0,0,1,2,0,0,5,3,0,0],[0,1,0,0,0,2,0,0,0,0,0,0,0,0,0,0,2,0,0,0,3],[0,0,1,0,0,0,0,3,0,0,0,0,0,6,0,0,0,0,2,3,0],[0,0,0,1,0,0,0,0,0,0,0,3,0,0,5,5,0,0,0,0,0],[0,0,0,0,1,0,2,0,0,0,0,0,0,0,0,0,0,3,0,2,0],[0,0,0,0,0,0,0,0,1,0,2,1,0,0,0,0,4,0,0,0,0],[0,0,0,0,0,0,0,0,0,0,0,0,1,5,0,0,0,0,0,3,0]]
 r=evalk(K);print({k:r[k] for k in ['rank','pivots','D','hitting','Z','Ea','target','Cfull','R_phi','R2','RJ','Rfull','walls']});print('hist',r['weight_hist']);print('EC',r['EC']);json.dump(r,open(Path(__file__).resolve().parents[1]/'outputs'/'own_baseline_n21_D7317.json','w'),indent=1)
