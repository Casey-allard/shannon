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
K15=[[1,0,0,3,4,0,0,1,0,0,2,0,1,0,0],[0,1,0,2,0,0,0,3,0,0,0,0,6,0,3],[0,0,1,0,0,0,2,0,0,0,0,5,0,3,0],[0,0,0,0,0,1,0,0,5,0,5,3,0,0,0],[0,0,0,0,0,0,0,0,0,1,0,0,5,0,3]]
K6=[[1,0,3,4,6,2],[0,1,0,3,2,0]]
K9=[[1,0,4,3,5,1,0,6,0],[0,1,2,0,0,4,0,5,3],[0,0,0,0,0,0,1,2,3]]
def blockdiag(Ks):
 out=[]; off=0; tot=sum(len(k[0]) for k in Ks)
 for K in Ks:
  w=len(K[0]);
  for row in K: out.append([0]*off+row+[0]*(tot-off-w))
  off+=w
 return out
def ev(K):
 R,piv,rank=rref(K); rr,total,bad=brutehit(K); DD=mitm_D(K); m=trie_metrics(K,DD); wt=[int(np.sum(d!=0)) for d in DD]; hist=dict(sorted(Counter(wt).items())); return R,piv,rank,total,bad,DD,m,hist
# factors
R15,p15,r15,n15,b15,D15,m15,h15=ev(K15); print('K15 canonical rank',r15,'piv',p15,'brute',n15,'bad',b15,'D',len(D15),'hist',h15); print('K15 metrics',{k:m15[k] for k in ['Z','Ea','target','Cfull','R2','Rphi','RJ','Rfull','HminusL']})
R6,p6,r6,n6,b6,D6,m6,h6=ev(K6); print('K6 rank',r6,'piv',p6,'brute',n6,'bad',b6,'D',len(D6),'hist',h6); print('K6 metrics',{k:m6[k] for k in ['Z','Ea','target','Cfull','R2','Rphi','RJ','Rfull','HminusL']})
R9,p9,r9,n9,b9,D9,m9,h9=ev(K9); print('K9 rank',r9,'piv',p9,'brute',n9,'bad',b9,'D',len(D9),'hist',h9); print('K9 metrics',{k:m9[k] for k in ['Z','Ea','target','Cfull','R2','Rphi','RJ','Rfull','HminusL']})
def addm(ms,names):
 o={k:sum(m[k] for m in ms) for k in ['Rphi','R2','RJ','Rfull','Ea','target','HminusL']}; o['Cfull']=math.prod(m['Cfull'] for m in ms); o['Z']=math.prod(m['Z'] for m in ms); return o
out={'K15_canonical':K15,'K6min':K6,'K9C1':K9}
for label,Ks,Ds,ms in [('n21_n15plusK6min',[K15,K6],[D15,D6],[m15,m6]),('n24_n15plusK9C1',[K15,K9],[D15,D9],[m15,m9])]:
 K=blockdiag(Ks); R,piv,rank=rref(K); rr,total,bad=brutehit(K); print(label,'rank',rank,'piv',piv,'brute',total,'bad',bad)
 # full product D-trie from independently MITM-enumerated factor D sets (cartesian concatenation exact direct sum)
 DD=[np.concatenate([a,b]) for a in Ds[0] for b in Ds[1]]; print(label,'product D size',len(DD),'expected',len(Ds[0])*len(Ds[1]))
 assert len(DD)==len({tuple(map(int,d)) for d in DD})
 m=trie_metrics(K,DD); wt=[int(np.sum(d!=0)) for d in DD]; hist=dict(sorted(Counter(wt).items())); am=addm(ms,''); print(label,'hist',hist); print(label,'direct full product D-trie',{k:m[k] for k in ['Z','Ea','target','Cfull','R2','Rphi','RJ','Rfull','HminusL']}); print(label,'additive expected',am); print(label,'diffs',{k:m[k]-am[k] for k in ['Z','Ea','target','Cfull','R2','Rphi','RJ','Rfull','HminusL']})
 out[label]={'K':K,'block_diag_factors':[len(k) for k in Ks],'rank':rank,'RREF':R,'pivots':piv,'brute_nonzero':total,'brute_hitting_bad':bad,'D':len(DD),'D_product':len(Ds[0])*len(Ds[1]),'hist':hist,'metrics':m,'EC':m['EC'],'additive_expected':am,'diffs':{k:m[k]-am[k] for k in ['Z','Ea','target','Cfull','R2','Rphi','RJ','Rfull','HminusL']}}
out['factors']={'K15_canonical':{'rank':r15,'pivots':p15,'brute_nonzero':n15,'hitting_bad':b15,'D':len(D15),'hist':h15,'metrics':m15},'K6min':{'rank':r6,'pivots':p6,'brute_nonzero':n6,'hitting_bad':b6,'D':len(D6),'hist':h6,'metrics':m6},'K9C1':{'rank':r9,'pivots':p9,'brute_nonzero':n9,'hitting_bad':b9,'D':len(D9),'hist':h9,'metrics':m9}}
with open(os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),'outputs','independent_phase68_n21_n24.json'),'w') as f: json.dump(out,f,indent=1)
