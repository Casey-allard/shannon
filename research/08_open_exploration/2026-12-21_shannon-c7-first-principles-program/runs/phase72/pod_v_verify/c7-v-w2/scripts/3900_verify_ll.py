import numpy as np, math, itertools, time
u=1/(2*math.cos(math.pi/7)); theta=7/(1+2*u); invu=math.log(1/u)
def rank_mod(K):
 M=[[int(x)%7 for x in r] for r in K]; m=len(M); n=len(M[0]); rr=0
 for c in range(n):
  p=next((i for i in range(rr,m) if M[i][c]),None)
  if p is None: continue
  M[rr],M[p]=M[p],M[rr]; iv=pow(M[rr][c],5,7); M[rr]=[(x*iv)%7 for x in M[rr]]
  for i in range(m):
   if i!=rr and M[i][c]:
    f=M[i][c]; M[i]=[(M[i][k]-f*M[rr][k])%7 for k in range(n)]
  rr+=1
 return rr
def hitting(K):
 m=len(K); n=len(K[0]); bad=0; tot=0
 for coeff in itertools.product(range(7),repeat=m):
  if not any(coeff): continue
  tot+=1
  ok=False
  for j in range(n):
   v=sum(coeff[i]*K[i][j] for i in range(m))%7
   if v in (3,4): ok=True; break
  if not ok: bad+=1
 return tot,bad
def D_build(K):
 m=len(K); n=len(K[0]); n1=n//2; n2=n-n1
 # enumerate offsets {0,1,6} each half; syndrome K d mod7
 def en(block, cols):
  out={}
  for d in itertools.product((0,1,6),repeat=len(cols)):
   syn=tuple(sum(block[i][cols[j]]*d[j] for j in range(len(cols)))%7 for i in range(m))
   w=sum(1 for x in d if x!=0)
   out.setdefault(syn,[]).append((d,w))
  return out
 L=en(K,list(range(n1))); R=en(K,list(range(n1,n)))
 D=[]
 for syn,ls in L.items():
  neg=tuple((-x)%7 for x in syn); rs=R.get(neg,[])
  for dl,wl in ls:
   for dr,wr in rs: D.append((dl+dr,wl+wr))
 return D
def phi(C):
 if C>=1: return 0.0
 if C<=1/7: return math.log(7)
 best=1e9
 for m in range(2,8):
  mu=1/m; V=C-1/m
  if V<-1e-14: continue
  for k in range(1,m):
   db=math.sqrt(max(0,V)*(m-k)/(k*m)); da=math.sqrt(max(0,V)*k/((m-k)*m)); bb=mu+db; aa=mu-da
   if aa<-1e-9: continue
   aa=max(1e-300,aa); bb=max(1e-300,bb); ent=-k*bb*math.log(bb)-(m-k)*aa*math.log(aa); best=min(best,ent)
 return best
def evalD(D,n):
 Z=sum(u**w for d,w in D); Ea=sum(u**w*w for d,w in D)/Z; target=Ea*invu; Cfull=sum((u**w/Z)**2 for d,w in D)
 Eneg=0.0; Ephi=0.0; EC=[0.0]*n
 def rec(pref, items): # items list (d,w,prob weight W/Z)
  nonlocal Eneg,Ephi
  if not items: return
  # conditional given prefix pref: items have equal prefix; at root prob distribution is overall W/Z; at deeper rec receives conditional weights already normalized to prefix prob? pass weight normalized relative to root times prefix prob => sum prob = P(prefix)
  i=len(pref)
  if i>=n: return
  groups={}
  for d,w,p in items: groups.setdefault(d[i],[]).append((d,w,p))
  tot=sum(p for it in groups.values() for d,w,p in it)
  if tot<=0: return
  ws=[sum(p for d,w,p in its) for its in groups.values()]
  C=sum((x/tot)**2 for x in ws)
  EC[i]+=tot*C; Eneg+=tot*(-math.log(C)); Ephi+=tot*phi(round(C,15))
  for a,its in groups.items(): rec(pref+(a,),its)
 items=[(d,w,u**w/Z) for d,w in D]
 rec((),items)
 R2=Eneg-target; Rphi=Ephi-target; RJ=sum(-math.log(x) for x in EC if x>0)-target
 return dict(D=len(D),Z=Z,Ea=Ea,target=target,Cfull=Cfull,Eneg=Eneg,Ephi=Ephi,R2=R2,Rphi=Rphi,RJ=RJ,Rfull=-math.log(Cfull)-target,EC=EC)
import time
K18=[[1,0,0,0,0,0,1,0,4,0,0,0,3,5,2,1,0,0],[0,1,0,0,0,0,3,0,0,0,0,3,2,0,0,6,0,0],[0,0,1,0,2,0,0,0,0,0,0,2,0,3,0,0,0,0],[0,0,0,1,0,0,0,5,0,0,3,0,0,0,0,0,0,5],[0,0,0,0,0,1,0,0,0,0,0,0,0,0,5,0,5,3],[0,0,0,0,0,0,0,0,0,1,0,3,0,0,0,5,0,0]]
t=[0,3,0,6,2,2,1,1,6,4,4,1,2,2,4,1,6,0]
K21=[r+[0,0,0] for r in K18]+[t+[1,2,3]]
t5=[6,1,2,4,5,6,2,0,1,5,0,3,5,5,1,4,0,4]; t6=[4,3,4,4,0,5,2,1,1,0,0,2,6,3,6,0,6,2]
K24=[r+[0]*6 for r in K18]+[t5+[0,0,0,1,2,3]]+[t6+[3,1,2,0,0,1]]
D18=D_build(K18); print("D18",len(D18),flush=True)
def sub(tlist):
 return [(d,w) for d,w in D18 if all(sum(t[j]*d[j] for j in range(18))%7==0 for t in tlist)]
print("== n21 lower-left shear ==",flush=True); print("K21",K21,flush=True); t0=time.time(); print("rank",rank_mod(K21),flush=True); print("hitting",hitting(K21),"wall",round(time.time()-t0,2),flush=True); ds=sub([t]); print("Dsub",len(ds)); D=[(d1+d2,w1+w2) for d1,w1 in ds for d2,w2 in D_build([[1,2,3]])]; print("D",len(D),"Z",sum(u**w for d,w in D)); t0=time.time(); ev=evalD(D,21); print("evalwall",round(time.time()-t0,2),{k:round(v,15) if isinstance(v,float) else v for k,v in ev.items() if k!="EC"},flush=True); print("EC",[round(x,12) for x in ev["EC"]],flush=True); print("R2 negative?",ev["R2"]<0,"Rphi positive?",ev["Rphi"]>0)
print("== n24 lower-left shear ==",flush=True); print("K24",K24,flush=True); print("rank",rank_mod(K24),flush=True); t0=time.time(); print("hitting",hitting(K24),"wall",round(time.time()-t0,2),flush=True); ds=sub([t5,t6]); print("Dsub",len(ds)); K6=[[0,0,0,1,2,3],[3,1,2,0,0,1]]; D6=D_build(K6); D=[(d1+d2,w1+w2) for d1,w1 in ds for d2,w2 in D6]; print("D",len(D),"Z",sum(u**w for d,w in D)); t0=time.time(); ev=evalD(D,24); print("evalwall",round(time.time()-t0,2),{k:round(v,15) if isinstance(v,float) else v for k,v in ev.items() if k!="EC"},flush=True); print("R2 negative?",ev["R2"]<0,"Rphi positive?",ev["Rphi"]>0)
