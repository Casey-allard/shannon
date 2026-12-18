import numpy as np, json, sys, time
sys.path.insert(0,'/home/callard/shannon/research/07_mechanism_campaigns/c7_discovery_lab/checks')
import c1_modular as cm
P=cm.PRIME; ST=cm.ST['phase_structure_from_phase2_entropy_mechanism']; S21=ST['S21']; S20=ST['S20']
def interp(xs,ys,d):
 xs=[int(x)%P for x in xs]; ys=[int(y)%P for y in ys]; n=d+1; dd=ys[:n]
 for j in range(1,n):
  for i in range(n-1,j-1,-1): dd[i]=(dd[i]-dd[i-1])*pow((xs[i]-xs[i-j])%P,P-2,P)%P
 poly=[dd[n-1]]
 for k in range(n-2,-1,-1):
  new=[0]*(len(poly)+1)
  for i,a in enumerate(poly): new[i]=(new[i]-a*xs[k])%P; new[i+1]=(new[i+1]+a)%P
  new[0]=(new[0]+dd[k])%P; poly=new
 return np.array(poly,dtype=np.int64)
def evalp(co,x):
 acc=0
 for a in reversed(co): acc=(acc*int(x)+int(a))%P
 return acc
def degcheck(xs,vals,maxd):
 for d in range(maxd+1):
  co=interp(xs[:d+1],vals[:d+1],d)
  if all(evalp(co,x)==v for x,v in zip(xs,vals)): return d,co
 return None,None
def sample(S):
 n=len(S); coords,a,c0,c1,c2=cm.precomp(S); xs=list(range(100,100+80)); ds=[]; us=[]; gs=[]
 for s in xs:
  W=cm.Wmat_mod(S,s,P)[0]; M=[[int(v) for v in row] for row in W]; dd=1
  # det and solve via same elimination? use solve_mod separately, det via elimination
  for c in range(n):
   piv=next((r for r in range(c,n) if M[r][c]),None)
   if piv is None: dd=0; break
   if piv!=c: M[c],M[piv]=M[piv],M[c]; dd=(-dd)%P
   dd=dd*M[c][c]%P; inv=pow(M[c][c],P-2,P); M[c]=[x*inv%P for x in M[c]]
   for r in range(c+1,n):
    f=M[r][c]
    if f: M[r]=[(M[r][j]-f*M[c][j])%P for j in range(n)]
  assert dd!=0
  u=cm.solve_mod(W,[1]*n,P); Nu=np.array(u,dtype=object)*dd%P; us.append([int(x) for x in Nu]); ds.append(int(dd))
  A7=np.array([[1 if (i-j)%7 in (1,6) else 0 for j in range(7)] for i in range(7)],dtype=np.int64); W7=(np.eye(7,dtype=np.int64)+s*A7)%P
  coordsfull=[divmod(q,7) for q in range(49)]; gg=[]
  for i in range(49):
   if i in S: gg.append(None); continue
   ai,bi=divmod(i,7); val=0
   for k,u in enumerate(S):
    ak,bk=coords[k]; val=(val+int(W7[ai,ak])*int(W7[bi,bk])%P*us[-1][k])%P
   gg.append((val-dd)%P)
  gs.append(gg)
 return xs,ds,us,gs
for nm,S in [('S21',S21),('S20',S20)]:
 xs,ds,us,gs=sample(S); n=len(S)
 degdet,co=degcheck(xs,ds,min(45,len(xs)-1)); print(nm,'det deg',degdet,flush=True)
 maxd=0; nulldeg=0
 for i in range(n):
  vals=[r[i] for r in us]; d,co=degcheck(xs,vals,degdet); maxd=max(maxd,d); nulldeg+=(d is None)
 print(nm,'u degree max',maxd,'null',nulldeg,flush=True)
 maxg=0; nullg=0
 for i in range(49):
  if i in S: continue
  vals=[r[i] for r in gs]; d,co=degcheck(xs,vals,degdet+2); maxg=max(maxg,d); nullg+=(d is None)
 print(nm,'slack degree max',maxg,'null',nullg,flush=True)