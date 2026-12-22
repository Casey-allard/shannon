import json,os,math,itertools,numpy as np
exec(open(os.path.join(os.path.dirname(os.path.abspath(__file__)),'verify_lib_ref.py')).read().split("from collections import Counter")[0])
D=np.array(mitm_D([[1,0,4,5,0,6,1,6,4],[0,1,0,0,0,1,0,3,5],[0,0,0,0,1,4,2,4,6]]))
n=9; wt=[int(np.sum(d!=0)) for d in D]; w=[u**k for k in wt]; Z=sum(w); q=[x/Z for x in w]; E=sum(p*k for p,k in zip(q,wt)); target=E*ln1u
# precompute groups for each subset S of coordinates: probability masses per prefix cell; contribution for next i
from collections import defaultdict
def step(S,i):
 mp=defaultdict(float); coords=[k for k in range(n) if (S>>k)&1]
 for j,d in enumerate(D):
  key=tuple(int(x) for x in d[coords]); mp[(key,int(d[i]))]+=q[j]
 pref=defaultdict(float)
 for (key,v),mass in mp.items(): pref[key]+=mass
 ep=0.0
 for key,tot in pref.items():
  vals=[mass for (k,v),mass in mp.items() if k==key]; C=sum((v/tot)**2 for v in vals); ep+=tot*phi(C)
 return ep
N=1<<n; dp=[1e9]*N; par=[None]*N; dp[0]=0.0
import time; t=time.time()
for S in range(N):
 if dp[S]>1e8: continue
 for i in range(n):
  if not (S>>i)&1:
   T=S|(1<<i); v=dp[S]+step(S,i)
   if v<dp[T]-1e-16: dp[T]=v; par[T]=i
# reconstruct order reversed
order=[]; T=N-1
while T:
 i=par[T]; order.append(i); T^=1<<i
order=order[::-1]; Rphi=dp[N-1]-target; print('stateK optimal order',order,'minRphi float',Rphi,'identity Rphi',trie_metrics([[1,0,4,5,0,6,1,6,4],[0,1,0,0,0,1,0,3,5],[0,0,0,0,1,4,2,4,6]],list(D))['Rphi'],'sec',time.time()-t)
# verify trie for optimal order
K=[[1,0,4,5,0,6,1,6,4],[0,1,0,0,0,1,0,3,5],[0,0,0,0,1,4,2,4,6]]; Ko=[[r[order[j]] for j in range(9)] for r in K]; m=trie_metrics(Ko,list(D)); print('opt K',Ko,'metrics', {k:m[k] for k in ['Z','Ea','target','Cfull','R2','Rphi','RJ','Rfull','HminusL']}); json.dump({'order':order,'K':Ko,'minRphi_float':m['Rphi'],'metrics':{k:str(m[k]) for k in ['Z','Ea','target','Cfull','R2','Rphi','RJ','Rfull','HminusL']}},open(os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),'outputs','independent_phase88_stateK_order_dp.json'),'w'),indent=1)
