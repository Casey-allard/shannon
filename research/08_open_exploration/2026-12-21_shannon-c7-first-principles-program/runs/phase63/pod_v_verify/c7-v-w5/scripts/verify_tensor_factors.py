import itertools,math,json,os
u=1/(2*math.cos(math.pi/7)); ln1u=math.log(1/u)
def rref_rank(M):
 A=[r[:] for r in M]; rows=len(A); cols=len(A[0]); r=0
 for c in range(cols):
  f=next((i for i in range(r,rows) if A[i][c]%7),None)
  if f is None: continue
  A[r],A[f]=A[f],A[r]; inv=pow(A[r][c],-1,7); A[r]=[(x*inv)%7 for x in A[r]]
  for i in range(rows):
   if i!=r and A[i][c]%7:
    q=A[i][c]; A[i]=[(A[i][j]-q*A[r][j])%7 for j in range(cols)]
  r+=1
  if r==rows: break
 return r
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
def ev(K):
 n=len(K[0]); D=[]; wt=[]
 for d in itertools.product((0,1,6),repeat=n):
  if all(sum(K[r][j]*d[j] for j in range(n))%7==0 for r in range(len(K))): D.append(d); wt.append(sum(x!=0 for x in d))
 w=[u**k for k in wt]; Z=sum(w); q=[x/Z for x in w]; E=sum(p*k for p,k in zip(q,wt)); target=E*ln1u; Cfull=sum(p*p for p in q); Rfull=-math.log(Cfull)-target
 EC=[]; El=[]; Ep=[]
 for i in range(n):
  g={}
  for j,d in enumerate(D): g.setdefault(d[:i],{}); g[d[:i]][d[i]]=g[d[:i]].get(d[i],0.0)+q[j]
  ec=en=ep=0.0
  for kk,mp in g.items():
   tot=sum(mp.values()); C=sum((v/tot)**2 for v in mp.values()); ec+=tot*C; en+=tot*(-math.log(C)); ep+=tot*phi(C)
  EC.append(ec); El.append(en); Ep.append(ep)
 return dict(n=n,rank=rref_rank(K),D=len(D),Z=Z,Ea=E,target=target,Cfull=Cfull,EC=EC,Elog=El,Ephi=Ep,R2=sum(El)-target,Rphi=sum(Ep)-target,RJ=-sum(math.log(x) for x in EC)-target,Rfull=Rfull)
K12=[[1,0,0,0,2,2,0,0,0,3,0,0],[0,1,0,0,0,0,2,5,4,0,0,4],[0,0,1,0,0,0,4,0,5,0,0,0],[0,0,0,1,0,4,6,5,6,0,2,0]]
K6=[[1,0,3,4,6,2],[0,1,0,3,2,0]]; K9=[[1,0,4,3,5,1,0,6,0],[0,1,2,0,0,4,0,5,3],[0,0,0,0,0,0,1,2,3]]; Kline=[[1,2,3]]
out={k:ev(K) for k,K in [('D153v2_n12',K12),('K6_Rphimin',K6),('K9_C1',K9),('line_n3',Kline)]}
for k,v in out.items(): print(k,'rank',v['rank'],'D',v['D'],'R2',v['R2'],'Rphi',v['Rphi'],'RJ',v['RJ'],'Rfull',v['Rfull'],'Ea',v['Ea'],'target',v['target'],'Cfull',v['Cfull'])
def prod(factors):
 out2={'n':0,'rank':0,'D':1}
 for f in factors:
  out2['n']+=f['n']; out2['rank']+=f['rank']; out2['D']*=f['D']
 for k in ['R2','Rphi','RJ','Rfull','Ea','target']: out2[k]=sum(f[k] for f in factors)
 out2['Cfull']=math.prod(f['Cfull'] for f in factors)
 return out2
prods={'n15':['D153v2_n12','line_n3'],'n18':['D153v2_n12','K6_Rphimin'],'n21':['D153v2_n12','K9_C1'],'n24_12sq':['D153v2_n12','D153v2_n12'],'n24_15x9':['D153v2_n12','line_n3','K9_C1'],'n24_12x6x6':['D153v2_n12','K6_Rphimin','K6_Rphimin'],'n24_6x4':['K6_Rphimin']*4}
print('PRODUCTS additive expected')
for name,fs in prods.items():
 pp=prod([out[f] for f in fs]); print(name,'n',pp['n'],'rank',pp['rank'],'D',pp['D'],'R2',pp['R2'],'Rphi',pp['Rphi'],'RJ',pp['RJ'],'Rfull',pp['Rfull'])
out['products_additive_expected']=prods
with open(os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),'outputs','independent_tensor_factors_additive.json'),'w') as f: json.dump(out,f,indent=1)
