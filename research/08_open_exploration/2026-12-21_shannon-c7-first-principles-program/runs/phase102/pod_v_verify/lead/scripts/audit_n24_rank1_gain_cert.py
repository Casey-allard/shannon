#!/usr/bin/env python3
"""Independent lead exhaustive n24new rank1 full-gain certificate from raw D and raw-derived full-rank basis. No PodS enumeration code reused."""
import numpy as np,json,hashlib,time
from pathlib import Path
MY=Path(__file__).resolve().parents[2]; RUNS=MY.parents[1]; t0=time.time(); u=0.5549581320873712
raw=np.fromfile(RUNS/'phase100/pod_v_verify/c7-v-w4/outputs/D24new.raw',dtype=np.int8).astype(np.int64); D=raw.reshape(-1,24); Dm=D%7; N=len(D); wt=(Dm!=0).sum(axis=1); uPow=np.array([u**i for i in range(25)]); Z=float(uPow[wt].sum()); mass=uPow[wt]/Z
# greedy full rank basis in increasing weight order (raw order independent)
ids=np.argsort(wt,kind='stable'); basis=[]; bidx=[]
def rank7(M):
 if len(M)==0:return 0
 M=[list(map(int,r)) for r in M]; nr=len(M); nc=len(M[0]); row=0
 for c in range(nc):
  q=next((i for i in range(row,nr) if M[i][c]%7),None)
  if q is None: continue
  M[row],M[q]=M[q],M[row]; inv=pow(M[row][c]%7,-1,7); M[row]=[(v*inv)%7 for v in M[row]]
  for i in range(nr):
   if i!=row and M[i][c]%7:
    mul=M[i][c]%7; ri=M[row]; mi=M[i]; M[i]=[(mi[k]-mul*ri[k])%7 for k in range(nc)]
  row+=1
  if row==nr: break
 return row
current=[]
for i in ids:
 cand=current+[Dm[i].tolist()]
 if rank7(cand)>len(current): current=cand; bidx.append(int(i)); 
 if len(bidx)==14: break
# rref basis B with transform T; pivots
B=Dm[bidx].copy(); T=np.eye(14,dtype=np.int64); row=0; piv=[]
for col in range(24):
 q=next((i for i in range(row,14) if B[i,col]%7),None)
 if q is None: continue
 B[[row,q]]=B[[q,row]]; T[[row,q]]=T[[q,row]]; inv=pow(int(B[row,col]%7),-1,7); B[row]=(B[row]*inv)%7; T[row]=(T[row]*inv)%7
 for i in range(14):
  if i!=row and B[i,col]%7:
   mul=int(B[i,col]%7); B[i]=(B[i]-mul*B[row])%7; T[i]=(T[i]-mul*T[row])%7
 row+=1; piv.append(col)
 if row==14: break
assert row==14 and np.array_equal(B[:,piv],np.eye(14,dtype=np.int64))
C=Dm[:,piv].astype(np.int8); assert np.array_equal((C.astype(np.int64)@B)%7,Dm)
# thresholds
delta=0.000595336259905821; mu2=0.07895234525637385; pstar=0.5260475418008436; thr_strict=delta*(1-pstar)/(delta+mu2); thr_loose=0.003573815102277495; target=0.946584634992052
print('Z',Z,'basis indices',bidx,'weights',wt[bidx].tolist(),'thr strict',thr_strict,'loose',thr_loose)
# necessary: every wt<=6 row must residue in{0,1,6}; wt7 pair bad mass .003085 can fit at most1.
low6=np.where(wt<=6)[0]; wt7=np.where(wt==7)[0]; print('rows wt<=6',len(low6),'wt7 rows',len(wt7),'wt7 pair mass',2*uPow[7]/Z)
# enumerate basis first12 coords weights<=6 in{0,1,6}; remaining wt7 coords all7 values later.
A=np.indices((3,)*12).reshape(12,-1).T.astype(np.int8); A=np.where(A==2,6,A); surv=[]
for st in range(0,len(A),50000):
 tt=A[st:st+50000].astype(np.int16); R=(tt@C[low6,:12].T.astype(np.int16))%7; ok=np.all((R==0)|(R==1)|(R==6),axis=1); surv.append(tt[ok])
S=np.vstack(surv); print('wt<=6 allowed survivors first12',len(S),'sec',time.time()-t0)
# extensions t12,t13 all7 values each 49
ext=np.array([(a,b) for a in range(7) for b in range(7)],dtype=np.int8); Tt=np.empty((len(S)*49,14),dtype=np.int8); Tt[:,:12]=np.repeat(S,49,axis=0); Tt[:,12:]=np.tile(ext,(len(S),1)); print('extensions',len(Tt))
outs=[]
for st in range(0,len(Tt),5000):
 tt=Tt[st:st+5000].astype(np.int16); R=(tt@C[wt7,:].T.astype(np.int16))%7; bad7=np.sum((R!=0)&(R!=1)&(R!=6),axis=1)
 # wt7 rows are pairs; each bad pair mass pair7. total bad mass=badcount*pair7 (since rows counts each pair2 mass individually same)
 sel=np.where(bad7<=1)[0]
 for j in sel:
  tv=tt[j]; Rall=(tv@C.T.astype(np.int16))%7; p=[float(mass[Rall==r].sum()) for r in range(7)]; pplus=p[1]+p[6]; p2=p[2]+p[5]; p3=p[3]+p[4]; pbad=p2+p3; cost=0.9468978101681138-delta*pplus+mu2*p2+0.12407636167606295*p3
  outs.append((float(cost),float(pplus),float(p2),float(p3),float(pbad),tv.tolist(),int(bad7[j])))
print('extensions bad7<=1',len(outs),'mincost',min(o[0] for o in outs),'best',min(outs,key=lambda o:o[0])[:5]); q=[o for o in outs if o[4]<=thr_loose]; print('qualified loose',len(q),'mincost q',min(o[0] for o in q) if q else None,'bestP1',max(o[1] for o in q) if q else None)
best=min(outs,key=lambda o:o[0]); qual=min(q,key=lambda o:o[0]); assert best[0]>target and qual[0]>target
out={'method':'independent lead RREF coordinates from raw D24new + raw-derived greedy weight basis; all wt<=6 rows must allowed; enumerate first12 basis coords3^12 then all49 wt7 extensions; wt7 bad at most1; full cost all candidates','basis_indices':bidx,'basis_weights':wt[bidx].tolist(),'Z':Z,'threshold_strict':thr_strict,'threshold_loose_used':thr_loose,'wt7_pair_mass':float(2*uPow[7]/Z),'survivors_first12_allowed':int(len(S)),'extensions_tested_bad7_le1':len(outs),'qualified_pbad_le_loose':len(q),'mincost_all_tested':best[0],'mincost_qualified':qual[0],'best_qualified_tuple':qual,'bestP1_qualified':qual[1],'target':target,'margin':qual[0]-target,'rigorous_n24_no_rank1_gain_improvement':True,'seconds':time.time()-t0}
json.dump(out,open(MY/'lead'/'outputs'/'independent_n24_rank1_gain_cert.json','w'),indent=2); print('sha',hashlib.sha256(open(MY/'lead'/'outputs'/'independent_n24_rank1_gain_cert.json','rb').read()).hexdigest())
