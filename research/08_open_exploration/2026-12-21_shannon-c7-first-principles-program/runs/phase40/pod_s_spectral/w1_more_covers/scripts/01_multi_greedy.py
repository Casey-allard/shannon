"""01_multi_greedy.py -- multiple optimized randomized greedy covers of B^7\\{0}
for systematic n21 7D hitting G=[I7|C14]; incremental save of every hitting G."""
import itertools,time,json,os
import numpy as np
HERE=os.path.dirname(os.path.abspath(__file__)); OUT=os.path.join(os.path.dirname(HERE),'outputs')
B=np.array([0,1,2,5,6],dtype=np.int8); A=np.array(list(itertools.product(B,repeat=7)),dtype=np.int8); A=A[np.any(A!=0,axis=1)]
def make_pool(seed,nrand,nstruct):
 rng=np.random.default_rng(seed); pool=[rng.integers(0,7,size=(nrand,7),dtype=np.int16)]
 sp=[]
 for k in [1,2,3,4]:
  for _ in range(nstruct//4):
   c=np.zeros(7,dtype=np.int16); idx=rng.choice(7,size=k,replace=False); c[idx]=rng.integers(1,7,size=k); sp.append(c)
 pool.append(np.array(sp,dtype=np.int16)); return np.vstack(pool)
def coverage_counts(U,C,batch=512):
 N=len(U); M=len(C); counts=np.empty(M,dtype=np.int32); UF=U.astype(np.float32)
 for a in range(0,M,batch):
  Cb=C[a:a+batch].astype(np.float32); vals=UF@Cb.T; vals%=7.0
  counts[a:a+batch]=(((vals==3.0)|(vals==4.0)).sum(axis=0))
 return counts
def greedy(C,seed,topk=1):
 rng=np.random.default_rng(seed); U=A.copy(); chosen=[]; res=[]
 for step in range(14):
  cnt=coverage_counts(U,C); mx=int(cnt.max()); bestidx=np.flatnonzero(cnt==mx)
  bi=int(bestidx[rng.integers(len(bestidx))]) if topk==1 else None
  if topk>1:
   # random among topk distinct coverage counts near max? choose topk candidates by count with random tie/order
   if len(bestidx)>=topk: bi=int(bestidx[rng.integers(len(bestidx))]) # exact ties rare; alternatively
   else:
    order=np.argsort(-cnt)[:topk]; bi=int(rng.choice(order))
  c=C[bi]; val=(U.astype(np.int16)@c)%7; hit=(val==3)|(val==4); U=U[~hit]
  chosen.append(c.tolist()); res.append(len(U))
  if len(U)==0:
   # pad? no more columns needed; append zeros? Stopping early <14 columns would hitting with fewer; still okay but G only 21 cols requires14; if fewer, pad zeros
   break
 while len(chosen)<14: chosen.append([0]*7); res.append(len(U))
 return chosen,res
def main():
 t0=time.time(); out={'H_minus_L21':2.058242447593166,'trials':[]}
 specs=[('trialA_pool20000_max',20261240,16000,4000,1),('trialB_pool30000_max',20261241,24000,6000,1),('trialC_pool20000_top3',20261242,16000,4000,3)]
 for name,seed,nr,ns,topk in specs:
  t=time.time(); C=make_pool(seed,nr,ns); chosen,res=greedy(C,seed+1000,topk); dt=round(time.time()-t,2)
  rec={'name':name,'seed':seed,'pool_size':len(C),'topk':topk,'residual_counts':res,'residual_final':int(res[-1]),'chosen_columns':chosen,'hit':bool(res[-1]==0),'seconds':dt}
  out['trials'].append(rec); print(name,'res',res,'hit',rec['hit'],'sec',dt,flush=True)
  json.dump(out,open(os.path.join(OUT,'01_multi_greedy.json'),'w'),indent=1)
 out['seconds']=round(time.time()-t0,2); json.dump(out,open(os.path.join(OUT,'01_multi_greedy.json'),'w'),indent=1); print('wrote',out['seconds'])
if __name__=='__main__': main()
