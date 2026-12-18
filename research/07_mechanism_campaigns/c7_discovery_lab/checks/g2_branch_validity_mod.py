import numpy as np, json, sys, time
sys.path.insert(0,'/home/callard/shannon/research/07_mechanism_campaigns/c7_discovery_lab/checks')
import c1_modular as cm
P=cm.PRIME; ST=cm.ST['phase_structure_from_phase2_entropy_mechanism']; S21=ST['S21']; S20=ST['S20']
def interp(xs,ys,d):
 # Newton divided differences mod P, return monic coeff high? return coefs low->high
 xs=[int(x)%P for x in xs]; ys=[int(y)%P for y in ys]; n=d+1
 dd=ys[:n]
 for j in range(1,n):
  for i in range(n-1,j-1,-1): dd[i]=(dd[i]-dd[i-1])*pow((xs[i]-xs[i-j])%P,P-2,P)%P
 # convert Newton to standard
 poly=[dd[n-1]]
 for k in range(n-2,-1,-1):
  # poly = poly*(x-xs[k])+dd[k]
  new=[0]*(len(poly)+1)
  for i,a in enumerate(poly): new[i]=(new[i]-a*xs[k])%P; new[i+1]=(new[i+1]+a)%P
  new[0]=(new[0]+dd[k])%P; poly=new
 return np.array(poly,dtype=np.int64)
def evalp(co,x): return sum(int(a)*pow(int(x),i,P) for i,a in enumerate(co))%P
def branch(nm,S,D):
 coords,a,c0,c1,c2=cm.precomp(S); n=len(S); t0=time.time()
 # sample xs in 100..(100+D+20)
 xs=list(range(100,100+D+40)); Δs=[]; Us=[]; Gs=[]
 for s in xs:
  Wmod=cm.Wmat_mod(S,s,P)[0]; det=int(round(np.linalg.det(Wmod)))%P if False else None
  # compute det/solve over mod
  # use custom det via solve: solve_mod and determinant function
  # implement gaussian det mod
  M=[list(map(int,row)) for row in Wmod%P]; dd=1
  for c in range(n):
   piv=next((r for r in range(c,n) if M[r][c]%P),None)
   if piv is None: dd=0; break
   if piv!=c: M[c],M[piv]=M[piv],M[c]; dd=(-dd)%P
   dd=dd*M[c][c]%P; inv=pow(M[c][c],P-2,P); M[c]=[x*inv%P for x in M[c]]
   for r in range(c+1,n):
    f=M[r][c]
    if f: M[r]=[(M[r][j]-f*M[c][j])%P for j in range(n)]
  if dd==0: print('zero det at',s); continue
  u=cm.solve_mod(Wmod,list(np.ones(n,dtype=int)),P); u=np.array(u)%P
  # validate Q u = 1
  # full Q row for each outside via coords
  A7=np.array([[1 if (i-j)%7 in (1,6) else 0 for j in range(7)] for i in range(7)],dtype=np.int64)
  W7=(np.eye(7,dtype=np.int64)+s*A7)%P
  Δs.append(dd); Nu=dd*u%P; Us.append(Nu.tolist())
  # full Q row: q((i,j),(k,l)) = W[i,k]W[j,l]
  Gs.append([None]*49)
  Glist=[]
  # Need Nu for all n; for ext i compute sum_{u in S} Q(i,u) Nu_u - det
  coordsfull=[divmod(x,7) for x in range(49)]
  for i in range(49):
   if i in S: continue
   ai,bi=divmod(i,7); val=0
   for kk,u in enumerate(S):
    ak,bk=coords[kk]; val=(val+W7[ai,ak]*W7[bi,bk]%P*int(Nu[kk]))%P
   Glist.append((i,(val-dd)%P))
  Gs[-1]=Glist
 print(nm,'samples',len(xs),'time',time.time()-t0,flush=True)
 # interpolate det degree D? use first D+1 points and verify at rest
 for d in range(0,2*n+5):
  co=interp(xs[:d+1],Δs[:d+1],d); ok=all(evalp(co,x)==y for x,y in zip(xs,Δs))
  if ok: print(nm,'det degree',d); break

branch('S21',S21,21)