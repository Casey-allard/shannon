import itertools, math, json, sys
u=1/(2*math.cos(math.pi/7)); theta=7/(1+2*u); ln=math.log(1/u)
phi_cache={}
def phi(C):
 if C<=1/7+1e-14: return math.log(7)
 if C>=1-1e-14: return 0.0
 key=round(C,12)
 if key in phi_cache: return phi_cache[key]
 best=float('inf')
 for m in range(2,8):
  if m*C<1-1e-12: continue
  for k in range(1,m):
   d2=(m*C-1)/(k*(m-k))
   if d2<-1e-12: continue
   d=math.sqrt(max(0,d2)); a=(1-k*d)/m; b=a+d
   if a<-1e-12 or b>1+1e-12: continue
   a=max(a,0); b=min(b,1); H=0.0
   if b>0: H-=k*b*math.log(b)
   if a>0: H-=(m-k)*a*math.log(a)
   if H<best: best=H
 phi_cache[key]=best; return best
def enumerate_D(G,n,k):
 # G: n x k rows coordinate functionals; d in {0,1,6}^n with G^T d=0 mod7; MITM 7+8
 vals=(0,1,6); split=7
 right={}
 for r in itertools.product(vals,repeat=n-split):
  # B r components for each parameter j
  key=tuple(sum(G[split+i][j]*r[i] for i in range(n-split))%7 for j in range(k))
  right.setdefault(key,[]).append(r)
 D=[]
 for l in itertools.product(vals,repeat=split):
  key=tuple((-sum(G[i][j]*l[i] for i in range(split)))%7 for j in range(k))
  for r in right.get(key,[]):
   D.append(l+r)
 return D
def run_from_basis(basis,name,n=None):
 # basis rows basis vectors of K in F7^n; G[i][j]=basis[j][i]
 if n is None: n=len(basis[0]); k=len(basis)
 G=[[basis[j][i]%7 for j in range(k)] for i in range(n)]
 # hitting nonzero a
 hit=True; bad=None
 for a in itertools.product(range(7),repeat=k):
  if not any(a): continue
  v=[sum(G[i][j]*a[j] for j in range(k))%7 for i in range(n)]
  if not any(x in (3,4) for x in v): hit=False; bad=(a,v); break
 D=enumerate_D(G,n,k)
 weights=[u**sum(1 for x in d if x) for d in D]; Z=sum(weights); q=[w/Z for w in weights]
 Ea=sum(qi*sum(1 for x in d if x) for qi,d in zip(q,D)); target=Ea*ln
 EC=[0.0]*n; Elog=[0.0]*n; Ephi=[0.0]*n
 def rec(i,items,prob):
  if i==n: return
  groups={}
  for d,qi in items: groups.setdefault(d[i],[]).append((d,qi))
  tot=sum(qi for d,qi in items); C=0.0
  for a,arr in groups.items():
   w=sum(qi for d,qi in arr); pr=w/tot; C+=pr*pr
  EC[i]+=prob*C; Elog[i]+=prob*(-math.log(C)); Ephi[i]+=prob*phi(C)
  for a,arr in groups.items():
   w=sum(qi for d,qi in arr)
   if i+1<n: rec(i+1,arr,w)
 rec(0,[(d,qi) for d,qi in zip(D,q)],1.0)
 Cfull=sum(qi*qi for qi in q); Rfull=-math.log(Cfull)-target
 RJ=-sum(math.log(x) for x in EC)-target; R2=sum(Elog)-target; Rphi=sum(Ephi)-target
 HL=(n-k)*math.log(7)-n*math.log(theta)
 print(name,"n",n,"k",k,"hit",hit,"bad",bad,"D",len(D),"Z",Z,"Ea",Ea,"target",target,"C_full",Cfull); print("  EC",EC); print("  R_J",RJ,"R2",R2,"R_phi",Rphi,"R_full",Rfull,"HminusL",HL); print()
 return R2,Rphi
if __name__=="__main__":
 ustar=[4,2,1,4,3,0]; vstar=[4,3,1,1,0,2]
 b9=[[4,5,0,2,5,1,1,0,0],[5,3,4,5,5,6,6,1,1],[0,0,0,0,0,0,1,2,3]]
 basis1=[ustar+[0]*9, vstar+[0]*9]+[[0]*6+row for row in b9]
 run_from_basis(basis1,"K*+n9shear")
 # w4 minRphi basis from JSON
 jp="/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase30/pod_e_entropy/members/c7-e-w4/outputs/hitting5d_n15.json"
 with open(jp) as f: d=json.load(f)
 b=d["min_Rphi"]["basis"]; print("w4 minRphi label",d["min_Rphi"].get("label"),"basis",b)
 run_from_basis(b,"w4_minRphi")
