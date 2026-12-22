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



# checkpoint best key and order; actual ordered witness = key[:,order] (matches w4 eval_K_order)
key=[[1,0,3,0,4,0,1,0,2,1,0,0,0,0,0],[0,1,2,0,0,0,3,0,0,1,0,0,0,0,6],[0,0,0,1,0,0,0,0,0,0,2,0,5,3,0],[0,0,0,0,0,1,0,0,0,4,0,0,0,0,5],[0,0,0,0,0,0,0,1,5,0,0,5,3,0,0]]
order=[0,1,3,2,4,7,10,6,11,14,8,12,9,13,5]
K15=[[row[j] for j in order] for row in key]
print('K15_ordered',K15)
R,piv,rank=rref(K15); rr,total,bad=brutehit(K15); print('K15 rank',rank,'piv',piv,'brute',total,'bad',bad)
DD=mitm_D(K15); print('K15 D',len(DD)); m15=trie_metrics(K15,DD); print('K15 metrics',{k:m15[k] for k in ['Z','Ea','target','Cfull','R2','Rphi','RJ','Rfull','HminusL']})
from collections import Counter
wt=[int(np.sum(d!=0)) for d in DD]; hist=dict(sorted(Counter(wt).items())); print('K15 hist',hist)
K18=[r+[0,0,0] for r in K15]+[[0]*15+[1,2,3]]
R18,piv18,rank18=rref(K18); rr,total,bad=brutehit(K18); print('K18 rank',rank18,'piv',piv18,'brute',total,'bad',bad)
DD18=mitm_D(K18); print('K18 D',len(DD18)); m18=trie_metrics(K18,DD18); print('K18 metrics',{k:m18[k] for k in ['Z','Ea','target','Cfull','R2','Rphi','RJ','Rfull','HminusL']})
add={'Rphi':m15['Rphi']+.1524906629536505,'R2':m15['R2']+.08125121108865302,'RJ':m15['RJ']+.08125121108865302,'Rfull':m15['Rfull']+.08125121108865302,'Ea':m15['Ea']+.7642479631112005,'target':m15['target']+.4500370470057175,'HminusL':m15['HminusL']+.2940346353704521}
print('K18 additive expected',add); print('diffs',{k:m18[k]-add[k] for k in add})
wt=[int(np.sum(d!=0)) for d in DD18]; hist18=dict(sorted(Counter(wt).items())); print('K18 hist',hist18)
out={'checkpoint_key':key,'order':order,'K15_ordered_WITNESS':K15,'K15_rank':rank,'K15_RREF':R,'K15_pivots':piv,'K15_brute_nonzero':total,'K15_hitting_bad':bad,'K15_D':len(DD),'K15_hist':hist,'K15_metrics':m15,'K18_from_K15_line':K18,'K18_rank':rank18,'K18_RREF':R18,'K18_pivots':piv18,'K18_brute_nonzero':total,'K18_hitting_bad':bad,'K18_D':len(DD18),'K18_hist':hist18,'K18_metrics':m18,'K18_additive_expected':add}
with open(os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),'outputs','independent_phase67_pode_w1_687.json'),'w') as f: json.dump(out,f,indent=1)
