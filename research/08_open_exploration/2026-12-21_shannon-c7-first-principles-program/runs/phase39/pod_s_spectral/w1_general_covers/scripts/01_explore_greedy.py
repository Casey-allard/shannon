"""01_explore_greedy.py -- exploratory greedy linear-form cover of B^7\\{0}."""
import itertools,time,json,os,sys
import numpy as np
B=np.array([0,1,2,5,6],dtype=np.int8)
A=np.array(list(itertools.product(B,repeat=7)),dtype=np.int8); A=A[np.any(A!=0,axis=1)] # 78124 x7
print('A',A.shape,flush=True)
rng=np.random.default_rng(20261239)
# candidate pool: random + structured (small support/signs)
pool=[]
for c in rng.integers(0,7,size=(8000,7)): pool.append(c)
# plus random support1..3 with values 1..6
for k in [1,2,3,4]:
 for _ in range(1000):
  c=np.zeros(7,dtype=int); idx=rng.choice(7,size=k,replace=False); c[idx]=rng.integers(1,7,size=k); pool.append(c)
C=np.array(pool,dtype=np.int16); print('pool',C.shape,flush=True)
def hits(rows,c):
 # in chunks rows
 out=[]
 for r in rows:
  out.append(S if False else None)
def cover_mask(U,C):
 # U shape(N,7), C shape(M,7); returns bool N x M in batches to limit memory
 N=len(U); M=len(C); out=np.zeros((N,M),dtype=bool)
 for a in range(0,M,256):
  Cb=C[a:a+256]; val=np.zeros((N,len(Cb)),dtype=np.int16)
  for j in range(7): val+=U[:,j:j+1]*Cb[:,j][None,:]
  val%=7; out[:,a:a+256]=(val==3)|(val==4)
 return out
t0=time.time(); U=A.copy(); chosen=[]; res=[]
for step in range(14):
 # maybe sample subset of pool per step to save memory; use all for now
 hm=cover_mask(U,C); cnt=hm.sum(axis=0); best=int(np.argmax(cnt)); cov=hm[:,best]; U=U[~cov]; chosen.append(C[best].tolist()); res.append(len(U)); print('step',step+1,'bestcov',int(cnt[best]),'remaining',len(U),'col',C[best].tolist(),'time',round(time.time()-t0,2),flush=True)
out={'A_size':len(A),'chosen':chosen,'residual_counts':res,'pool_size':len(C),'seconds':round(time.time()-t0,2)}
json.dump(out,open(os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),'outputs','01_explore_greedy.json'),'w'),indent=1)
print('done',out['residual_counts'][-1])
