import numpy as np,itertools,math,json,os,sys
sys.path.insert(0,'/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase69/pod_v_verify/c7-v-w5/scripts')
# copy evaluator funcs inline from phase69 to avoid importing main execution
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
def brutehit(K):
 K=np.array(K,dtype=np.int64); _a,_p,r=rref(K.tolist()); N=7**r; bad=0; total=N-1; vals=(0,1,6)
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
 nl=3**h; DL={} 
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
 EC=[]
 for i in range(n):
  g={}
  for j,d in enumerate(DD): g.setdefault(tuple(d[:i]),{}); key=int(d[i]); g[tuple(d[:i])][key]=g[tuple(d[:i])].get(key,0.0)+q[j]
  ec=0.0
  for kk,mp in g.items():
   tot=sum(mp.values()); C=sum((v/tot)**2 for v in mp.values()); ec+=tot*C
  EC.append(ec)
 # direct per-column H from EC? For independent metrics need Elog/Ephi; recompute as original
 El=[]; Ep=[]; EC2=[]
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
 for i in range(n):
  g={}
  for j,d in enumerate(DD): g.setdefault(tuple(d[:i]),{}); key=int(d[i]); g[tuple(d[:i])][key]=g[tuple(d[:i])].get(key,0.0)+q[j]
  ec=en=ep=0.0
  for kk,mp in g.items():
   tot=sum(mp.values()); C=sum((v/tot)**2 for v in mp.values()); ec+=tot*C; en+=tot*(-math.log(C)); ep+=tot*phi(C)
  EC2.append(ec); El.append(en); Ep.append(ep)
 return dict(Z=Z,Ea=E,target=target,Cfull=Cfull,EC=EC2,Elog=El,Ephi=Ep,R2=sum(El)-target,Rphi=sum(Ep)-target,RJ=-sum(math.log(x) for x in EC2)-target,Rfull=Rfull,HminusL=math.log(Z))
K21=[[1,0,0,0,0,0,0,1,0,0,4,0,2,0,1,5,0,0,0,3,0],[0,1,0,0,0,0,0,3,0,0,0,0,0,0,6,0,0,0,3,2,0],[0,0,1,0,0,0,0,0,0,0,0,3,5,0,0,0,0,5,0,0,0],[0,0,0,1,0,0,0,0,4,3,0,4,0,0,6,0,2,0,6,0,1],[0,0,0,0,1,0,2,0,0,0,0,0,0,0,0,3,0,0,2,0,0],[0,0,0,0,0,1,0,0,2,0,0,2,0,0,0,0,0,0,0,0,4],[0,0,0,0,0,0,0,0,0,0,0,0,0,1,5,0,0,0,3,0,0]]
Kline=[[1,2,3]]
K24=[row+[0,0,0] for row in K21]+[[0]*21+[1,2,3]]
from collections import Counter
out={'K21':K21,'Kline':Kline,'K24':K24}
R21,p21,r21=rref(K21); rr,t21,b21=brutehit(K21); D21=mitm_D(K21); m21=trie_metrics(K21,D21); h21=dict(sorted(Counter(int(np.sum(d!=0)) for d in D21).items())); print('K21 rank',r21,'piv',p21,'brute',t21,'bad',b21,'D',len(D21)); print('K21 metrics',{k:m21[k] for k in ['Z','Ea','target','Cfull','R2','Rphi','RJ','Rfull','HminusL']}); print('K21 EC',m21['EC']); print('K21 hist',h21)
Rl,pl,rl=rref(Kline); rr,tl,bl=brutehit(Kline); Dl=mitm_D(Kline); ml=trie_metrics(Kline,Dl); print('line rank',rl,'piv',pl,'brute',tl,'bad',bl,'D',len(Dl),'metrics',{k:ml[k] for k in ['Z','Ea','target','Cfull','R2','Rphi','RJ','Rfull','HminusL']})
out['K21_metrics']={'rank':r21,'pivots':p21,'brute_nonzero':t21,'hitting_bad':b21,'D':len(D21),'hist':h21,'metrics':m21}
out['Kline_metrics']={'rank':rl,'pivots':pl,'brute_nonzero':tl,'hitting_bad':bl,'D':len(Dl),'metrics':ml}
R24,p24,r24=rref(K24); rr,t24,b24=brutehit(K24); print('K24 rank',r24,'piv',p24,'brute',t24,'bad',b24)
DD=[np.concatenate([a,b]) for a in D21 for b in Dl]; print('K24 Cartesian D',len(DD),'expected',len(D21)*len(Dl)); assert len(DD)==len({tuple(map(int,d)) for d in DD})
m24=trie_metrics(K24,DD); h24=dict(sorted(Counter(int(np.sum(d!=0)) for d in DD).items())); print('K24 full product D-trie metrics',{k:m24[k] for k in ['Z','Ea','target','Cfull','R2','Rphi','RJ','Rfull','HminusL']}); print('K24 EC',m24['EC']); print('K24 hist',h24)
# independent full-kernel MITM on K24 (not factor-product shortcut)
D24m=mitm_D(K24); print('K24 full-kernel MITM D',len(D24m)); assert len(D24m)==len(D21)*len(Dl)
# check set equality
s1={tuple(map(int,d)) for d in DD}; s2={tuple(map(int,d)) for d in D24m}; print('K24 sets equal',s1==s2)
am={k:m21[k]+ml[k] for k in ['Ea','target','HminusL','Rphi','R2','RJ','Rfull']}; am['Cfull']=m21['Cfull']*ml['Cfull']; am['Z']=m21['Z']*ml['Z']; print('additive',am); print('diff direct-additive',{k:m24[k]-am[k] for k in am})
out['K24_metrics']={'rank':r24,'pivots':p24,'brute_nonzero':t24,'hitting_bad':b24,'D':len(DD),'D_fullkernel_MITM':len(D24m),'D_sets_equal':s1==s2,'hist':h24,'metrics':m24,'additive':am,'diffs':{k:m24[k]-am[k] for k in am}}
json.dump(out,open('/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase75/pod_v_verify/c7-v-w5/outputs/independent_phase75_n24_prop.json','w'),indent=1)
