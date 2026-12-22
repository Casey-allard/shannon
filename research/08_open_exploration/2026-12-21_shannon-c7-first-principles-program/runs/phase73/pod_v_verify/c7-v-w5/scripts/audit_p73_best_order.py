import numpy as np,itertools,math,json,os
u=1/(2*math.cos(math.pi/7)); ln1u=math.log(1/u); ln7=math.log(7)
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
def phi(C):
 C=min(1.0,max(1/7.0,float(C))); best=1e9
 for m in range(1,8):
  if abs(C-1/m)<1e-12: best=min(best,math.log(m))
  if m==1: continue
  for k in range(1,m):
   pp=k/m; var=C/m-1/(m*m)
   if var<-1e-14: continue
   d=math.sqrt(max(0.0,var)/(pp*(1-pp))); b=1/m+(1-pp)*d; a=1/m-pp*d
   if a<-1e-12 or b<-1e-12: continue
   a=max(a,0.0); b=max(b,0.0); H=0.0
   if b>0: H-=k*b*math.log(b)
   if a>0: H-=(m-k)*a*math.log(a)
   best=min(best,H)
 return best
def brutehit(K):
 K=np.array(K,dtype=np.int64); _a,_p,r=rref(K.tolist()); N=7**r; vals=(0,1,6); bad=0; total=N-1
 for start in range(1,N,100000):
  a=np.arange(start,min(start+100000,N),dtype=np.int64); C=np.empty((len(a),r),dtype=np.int64)
  for j in range(r): C[:,j]=(a//(7**j))%7
  V=(C@K)%7; bad+=int(np.sum(~np.any((V==3)|(V==4),axis=1)))
 return r,total,bad
def mitm_D(K):
 K=np.array(K,dtype=np.int64); n=K.shape[1]; h=n//2; vals=np.array([0,1,6],dtype=np.int64)
 def syn(off,colstart,st,cnt):
  C=np.empty((cnt,off),dtype=np.int64); a=np.arange(st,st+cnt,dtype=np.int64)
  for j in range(off): C[:,j]=(a//(3**j))%3
  return (vals[C]@K[:,colstart:colstart+off].T)%7
 # left enumerate
 nl=3**h; DL={}; left=[]
 for st in range(0,nl,20000):
  cnt=min(20000,nl-st); sy=syn(h,0,st,cnt)
  a=np.arange(st,st+cnt,dtype=np.int64); C=np.empty((cnt,h),dtype=np.int64)
  for j in range(h): C[:,j]=(a//(3**j))%3
  V=vals[C]
  for tup,s in zip(V,sy.tolist()): DL.setdefault(tuple(s),[]).append(tup)
 nr=3**(n-h); DD=[]
 for st in range(0,nr,20000):
  cnt=min(20000,nr-st); sy=syn(n-h,h,st,cnt); a=np.arange(st,st+cnt,dtype=np.int64); C=np.empty((cnt,n-h),dtype=np.int64)
  for j in range(n-h): C[:,j]=(a//(3**j))%3
  V=vals[C]
  for tup,s in zip(V,sy.tolist()):
   need=tuple((-x)%7 for x in s)
   for lv in DL.get(need,[]): DD.append(np.concatenate([lv,tup]))
 assert len(DD)==len({tuple(x) for x in DD})
 return DD
def trie_metrics(K,DD):
 n=len(K[0]); wt=[int(np.sum(d!=0)) for d in DD]; w=[u**k for k in wt]; Z=sum(w); q=[x/Z for x in w]; E=sum(p*k for p,k in zip(q,wt)); target=E*ln1u; Cfull=sum(p*p for p in q); Rfull=-math.log(Cfull)-target
 EC=[]; El=[]; Ep=[]
 for i in range(n):
  g={}
  for j,d in enumerate(DD): g.setdefault(tuple(d[:i]),{}); key=int(d[i]); g[tuple(d[:i])][key]=g[tuple(d[:i])].get(key,0.0)+q[j]
  ec=en=ep=0.0
  for kk,mp in g.items():
   tot=sum(mp.values()); C=sum((v/tot)**2 for v in mp.values()); ec+=tot*C; en+=tot*(-math.log(C)); ep+=tot*phi(C)
  EC.append(ec); El.append(en); Ep.append(ep)
 return dict(Z=Z,Ea=E,target=target,Cfull=Cfull,EC=EC,Elog=El,Ephi=Ep,R2=sum(El)-target,Rphi=sum(Ep)-target,RJ=-sum(math.log(x) for x in EC)-target,Rfull=Rfull,HminusL=math.log(Z))






from collections import Counter
K0=[[1,0,0,0,0,0,0,1,0,4,0,0,0,1,2,0,0,5,3,0,0],[0,1,0,0,0,2,0,0,0,0,0,0,0,0,0,0,2,0,0,0,3],[0,0,1,0,0,0,0,3,0,0,0,0,0,6,0,0,0,0,2,3,0],[0,0,0,1,0,0,0,0,0,0,0,3,0,0,5,5,0,0,0,0,0],[0,0,0,0,1,0,2,0,0,0,0,0,0,0,0,0,0,3,0,2,0],[0,0,0,0,0,0,0,0,1,0,2,1,0,0,0,0,4,0,0,0,0],[0,0,0,0,0,0,0,0,0,0,0,0,1,5,0,0,0,0,0,3,0]]
def permK(K,order): return [[row[order[j]] for j in range(len(row))] for row in K]
orders={'best_w1_order_0_2_3_1_5_4':[0,2,3,1,5,4,6,7,8,9,10,11,12,13,14,15,16,17,18,19,20],'intermediate_w4_adjacent_0_2_1_3_5_4':[0,2,1,3,5,4,6,7,8,9,10,11,12,13,14,15,16,17,18,19,20]}
out={}
for label,order in orders.items():
 K=permK(K0,order); R,piv,rank=rref(K); rr,total,bad=brutehit(K); DD=mitm_D(K); m=trie_metrics(K,DD); wt=[int(np.sum(d!=0)) for d in DD]; hist=dict(sorted(Counter(wt).items())); print('===',label,'order',order,'rank',rank,'piv',piv,'brute',total,'bad',bad,'D',len(DD)); print('metrics',{k:m[k] for k in ['Z','Ea','target','Cfull','R2','Rphi','RJ','Rfull','HminusL']}); print('EC',m['EC']); print('K',K)
 out[label]={'order':order,'K_input':K,'RREF':R,'pivots':piv,'rank':rank,'brute_nonzero':total,'hitting_bad':bad,'D':len(DD),'hist':hist,'metrics':m}
json.dump(out,open(os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),'outputs','independent_phase73_best_order.json'),'w'),indent=1)
