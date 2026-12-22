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
K15=[[1,0,0,3,0,0,3,6,0,1,0,4,0,2,5],[0,1,0,0,0,0,0,3,0,0,0,2,0,1,0],[0,0,1,0,0,0,6,2,2,5,0,6,0,3,0],[0,0,0,0,1,0,0,0,0,0,5,2,3,0,0],[0,0,0,0,0,1,2,0,0,3,0,0,0,0,0]]
K18=[r+[0,0,0] for r in K15]+[[0]*15+[1,2,3]]
R,piv,rank=rref(K18); rr,total,bad=brutehit(K18); print('K18 rank',rank,'piv',piv,'brute',total,'bad',bad,'wall...')
DD=mitm_D(K18); print('MITM D',len(DD)); met=trie_metrics(K18,DD); print('K18 direct trie metrics', {k:met[k] for k in ['Z','Ea','target','Cfull','R2','Rphi','RJ','Rfull','HminusL']})
# factor metrics independently verified earlier
F={}
F['line']=dict(n=3,rank=1,D=3,Rphi=.1524906629536505,R2=.08125121108865302,RJ=.08125121108865302,Rfull=.08125121108865302,Ea=.7642479631112005,target=.4500370470057175,Cfull=.5878471827791362,HminusL=.2940346353704521)
F['K6min']=dict(n=6,rank=2,D=11,Rphi=.29684740434135803,R2=.17195478994956304,RJ=.14589101945006422,Rfull=.04817111107854677,Ea=1.7703915576058784,target=1.0425173858302763,Cfull=.33598508935985066,HminusL=.5880692707409043)
F['K9C1']=dict(n=9,rank=3,D=41,Rphi=.429682791149131,R2=.2614514876514815,RJ=.20262957313767194,Rfull=-.047144442520557606,Ea=2.9012878582537067,target=1.7084599282760002,Cfull=.18988901942754208,HminusL=.8821039061113567)
F['n15new']=dict(n=15,rank=5,D=539,Rphi=.701946172903686,R2=.4291714627587333,RJ=.3182126942523311,Rfull=-.18767988723644136,Ea=5.026707944855289,target=2.9600403388104226,Cfull=.06251426854509569,HminusL=1.470173176852261)
F['n18new']=dict(n=18,rank=6,D=1617,**{k:met[k] for k in ['Rphi','R2','RJ','Rfull','Ea','target','Cfull','HminusL']})
F['n12D153v2']=dict(n=12,rank=4,D=153,Rphi=.5590882802896169,R2=.33406636697896674,RJ=.25179456745263495,Rfull=-.1444046802902026,Ea=4.029036883450888,target=2.3725491578988067,Cfull=.10772813676838934,HminusL=1.176138541481808)
F['line']=F['line']; F['line']['HminusL']=math.log(1.3418303776543588)
def add(fs):
 o={'n':sum(F[f]['n'] for f in fs),'rank':sum(F[f]['rank'] for f in fs),'D':math.prod(F[f]['D'] for f in fs)}
 for k in ['Rphi','R2','RJ','Rfull','Ea','target','HminusL']: o[k]=sum(F[f][k] for f in fs)
 o['Cfull']=math.prod(F[f]['Cfull'] for f in fs); o['Z']=math.prod(1 if False else 1 for f in fs) # not used
 return o
prods={
 'n18new=n15new+line':['n15new','line'],
 'n21_A=n15new+K6min':['n15new','K6min'],
 'n21_B=n15new+line+line':['n15new','line','line'],
 'n21_current=n12D153+K9C1':['n12D153v2','K9C1'],
 'n24_A=n15new+K9C1':['n15new','K9C1'],
 'n24_B=n15new+line+K6min':['n15new','line','K6min'],
 'n24_C=n18new^2':['n18new','n18new'],
 'n24_current=n12D153^2':['n12D153v2','n12D153v2'],
 'n24_old=n12D153+K6min^2':['n12D153v2','K6min','K6min'],
}
prodmet={k:add(v) for k,v in prods.items()}
# direct K18 comparisons to additive
o18=prodmet['n18new=n15new+line']; print('n18 additive', {k:o18[k] for k in ['Rphi','R2','RJ','Rfull','Ea','target','Cfull','HminusL']}); print('n18 direct-additive diffs',{k:met[k]-o18[k] for k in ['Rphi','R2','RJ','Rfull','Ea','target','Cfull','HminusL']})
for k,v in prodmet.items():
 if k.startswith('n24') or k.startswith('n21'): print(k,'n',v['n'],'rank',v['rank'],'D',v['D'],'Rphi',v['Rphi'],'R2',v['R2'],'RJ',v['RJ'],'Rfull',v['Rfull'],'HminusL',v['HminusL'])
# rank8 brute hitting for two options
K6=[[1,0,3,4,6,2],[0,1,0,3,2,0]]; K9=[[1,0,4,3,5,1,0,6,0],[0,1,2,0,0,4,0,5,3],[0,0,0,0,0,0,1,2,3]]
def block(Ks):
 ns=[len(k[0]) for k in Ks]; out=[]; off=0
 for K in Ks:
  for row in K: out.append(row+[0]*off if False else [0]*sum(ns[:Ks.index(K)])+row+[0]*sum(ns[Ks.index(K)+1:]))
  # index issue duplicate K? handle below
 return out
def blockdiag(Ks):
 out=[]; off=0; tot=sum(len(k[0]) for k in Ks)
 for K in Ks:
  w=len(K[0]);
  for row in K: out.append([0]*off+row+[0]*(tot-off-w))
  off+=w
 return out
K21=blockdiag([K18,K6]); r,tot,bad=brutehit(K21); print('n24 B=n18new+K6 brute',r,tot,bad)
K24A=blockdiag([K15,K9]); r2,tot2,bad2=brutehit(K24A); print('n24 A=n15new+K9 brute',r2,tot2,bad2)
out={'K18_new':K18,'K18_RREF':R,'K18_rank':rank,'K18_pivots':piv,'K18_brute_nonzero':total,'K18_hitting_bad':bad,'K18_D':len(DD),'K18_metrics':met,'factors':F,'products_additive':prodmet,'hitting_rank8_n24B':{'rank':r,'nonzero':tot,'bad':bad},'hitting_rank8_n24A':{'rank':r2,'nonzero':tot2,'bad':bad2}}
with open(os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),'outputs','independent_phase66_products.json'),'w') as f: json.dump(out,f,indent=1)
