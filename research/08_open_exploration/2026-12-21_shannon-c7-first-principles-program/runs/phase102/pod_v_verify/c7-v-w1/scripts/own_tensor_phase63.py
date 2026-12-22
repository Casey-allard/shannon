#!/usr/bin/env python3
"""Own from-scratch factor + full tensor-product evaluator for n15/n18/n21/n24."""
import itertools,math,time,json
u=1/(2*math.cos(math.pi/7)); ln1u=math.log(1/u)
def phi(C):
 if C>=1-1e-15:return 0.0
 best=1e99
 for m in range(2,8):
  if C<1/m-1e-14:continue
  for k in range(1,m):
   d2=((C-1/m)*m)/(k*(m-k))
   if d2<-1e-12:continue
   dd=math.sqrt(max(0.0,d2)); aa=(1-k*dd)/m; bb=aa+dd
   if aa<-1e-10 or bb>1+1e-10:continue
   H=0.0
   if bb>0:H-=k*bb*math.log(bb)
   if aa>0:H-=(m-k)*aa*math.log(aa)
   best=min(best,H)
 return best
def rref(rows):
 A=[[int(x)%7 for x in r] for r in rows];m=len(A);n=len(A[0]);r=0;piv=[]
 for c in range(n):
  pr=next((i for i in range(r,m) if A[i][c]%7),None)
  if pr is None:continue
  A[r],A[pr]=A[pr],A[r];inv=pow(A[r][c]%7,-1,7);A[r]=[(x*inv)%7 for x in A[r]]
  for i in range(m):
   if i!=r and A[i][c]%7:
    f=A[i][c]%7;A[i]=[(A[i][j]-f*A[r][j])%7 for j in range(n)]
  piv.append(c);r+=1
  if r==m:break
 return A[:r],piv
def kernel(rows):
 R,piv=rref(rows);n=len(R[0]);rk=len(R);out=[]
 for d in itertools.product((0,1,-1),repeat=n):
  v=[x%7 for x in d]
  if all(sum(R[r][j]*v[j] for j in range(n))%7==0 for r in range(rk)):
   wt=sum(1 for x in d if x!=0);out.append((d,wt,u**wt))
 return out
def stats(D,n):
 Z=sum(x[2] for x in D); Ea=sum(x[1]*x[2] for x in D)/Z; target=Ea*ln1u; Cfull=sum((x[2]/Z)**2 for x in D)
 EC=[0.0]*n;EL=[0.0]*n;EP=[0.0]*n
 def rec(its,depth,den):
  groups={}
  for item in its:
   z=item[0][depth];groups[z]=groups.get(z,0.0)+item[2]
  mass=den/Z;qz=[v/den for v in groups.values()];C=sum(v*v for v in qz);ph=phi(C)
  EC[depth]+=mass*C;EL[depth]+=mass*(-math.log(C));EP[depth]+=mass*ph
  if depth==n-1:return
  for z,v in groups.items():rec([it for it in its if it[0][depth]==z],depth+1,v)
 rec(D,0,Z)
 return {'n':n,'D':len(D),'Z':Z,'Ea':Ea,'target':target,'Cfull':Cfull,'R_phi':sum(EP)-target,'R2':sum(EL)-target,'RJ':sum(-math.log(x) for x in EC)-target,'Rfull':-math.log(Cfull)-target,'EC':EC}
def direct_sum(blocks):
 n=sum(len(r[0]) for r in blocks);rows=[];off=0
 for B in blocks:
  for row in B:rows.append([0]*off+list(row)+[0]*(n-off-len(row)))
  off+=len(B[0])
 return rows
def prodD(blocks):
 out=[((),0,1.0)]
 for D in blocks:
  new=[]
  for d0,w0,t0_ in out:
   for d1,w1,t1 in D:new.append((d0+d1,w0+w1,t0_*t1))
  out=new
 return out
K12=[[1,0,0,0,2,2,0,0,0,3,0,0],[0,1,0,0,0,0,2,5,4,0,0,4],[0,0,1,0,0,0,4,0,5,0,0,0],[0,0,0,1,0,4,6,5,6,0,2,0]]
K3=[[1,2,3]];K6=[[1,0,3,4,6,2],[0,1,0,3,2,0]];K9=[[1,0,4,3,5,1,0,6,0],[0,1,2,0,0,4,0,5,3],[0,0,0,0,0,0,1,2,3]]
comps={'n12':K12,'n3':K3,'n6':K6,'n9':K9};D={};S={}
t0=time.time()
for nm,K in comps.items():
 R,piv=rref(K);dd=kernel(R);D[nm]=dd;S[nm]=stats(dd,len(R[0]));print('COMP',nm,'rank',len(R),'piv',piv,'D',len(dd),{k:S[nm][k] for k in ['Z','Ea','target','Cfull','R_phi','R2','RJ','Rfull']},'t',round(time.time()-t0,2),flush=True)
prods={'n15':['n3','n12'],'n18':['n6','n12'],'n21':['n9','n12'],'n24_12sq':['n12','n12'],'n24_n15_n9':['n3','n12','n9'],'n24_n18_n6':['n6','n12','n6'],'n24_n6four':['n6','n6','n6','n6']}
out={'components':{nm:{'K':comps[nm],'rank':len(rref(comps[nm])[0]),'pivots':rref(comps[nm])[1],'stats':S[nm]} for nm in comps},'products':{}}
for nm,names in prods.items():
 t=time.time();dd=prodD([D[x] for x in names]);K=direct_sum([comps[x] for x in names]);R,piv=rref(K);st=stats(dd,sum(len(r[0]) for r in [comps[x] for x in names]));pred={k:sum(S[x][k] for x in names) for k in ['R_phi','R2','RJ','Rfull']};pred['D']=1
 for x in names:pred['D']*=S[x]['D']
 out['products'][nm]={'blocks':names,'K':K,'rank':len(R),'pivots':piv,'additive_pred':pred,'full_stats':st,'additivity_diff':{k:st[k]-pred[k] for k in ['R_phi','R2','RJ','Rfull']},'D_matches':st['D']==pred['D'],'wall':round(time.time()-t,2)}
 print('PROD',nm,'blocks',names,'rank',len(R),'D',st['D'],'Rphi',st['R_phi'],'R2',st['R2'],'RJ',st['RJ'],'Rfull',st['Rfull'],'diff',out['products'][nm]['additivity_diff'],'wall',round(time.time()-t,2),flush=True)
open('outputs/own_tensor_phase63.json','w').write(json.dumps(out,indent=1))
