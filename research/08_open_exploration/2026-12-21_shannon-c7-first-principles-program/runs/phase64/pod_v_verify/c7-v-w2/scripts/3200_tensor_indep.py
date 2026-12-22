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
K12=[[1,0,0,0,2,2,0,0,0,3,0,0],[0,1,0,0,0,0,2,5,4,0,0,4],[0,0,1,0,0,0,4,0,5,0,0,0],[0,0,0,1,0,4,6,5,6,0,2,0]]
KL=[[1,2,3]]
K6=[[1,0,3,4,6,2],[0,1,0,3,2,0]]
K9=[[1,0,4,3,5,1,0,6,0],[0,1,2,0,0,4,0,5,3],[0,0,0,0,0,0,1,2,3]]
def factor(name,K):
 print("FACTOR",name,"n",len(K[0]),"rank",rank_mod(K),"hitting",hitting(K),"D",len(D_build(K))); return D_build(K)
facs={}
for name,K in [("n12",K12),("line",KL),("n6",K6),("n9",K9)]:
 D=factor(name,K); ev=evalD(D,len(K[0])); facs[name]=ev
 print("  ",{k:(round(v,15) if isinstance(v,float) else v) for k,v in ev.items() if k not in ["EC"]})
print("n6 alternative w4 rows factor:")
K6b=[[0,0,0,1,2,3],[3,1,2,0,0,1]]
print("rank",rank_mod(K6b),"hitting",hitting(K6b),"D",len(D_build(K6b))); evb=evalD(D_build(K6b),6); print({k:(round(v,15) if isinstance(v,float) else v) for k,v in evb.items() if k!="EC"})
def product(name,names,ncoords):
 D=[]
 for d1,w1 in facs_D[names[0]]:
  for d2,w2 in facs_D[names[1]]: D.append((d1+d2,w1+w2))
 n=ncoords; t=time.time(); ev=evalD(D,n); print("PRODUCT",name,names,"n",n,"D",len(D),"Rphi",ev["Rphi"],"R2",ev["R2"],"RJ",ev["RJ"],"Rfull",ev["Rfull"],"target",ev["target"],"Ea",ev["Ea"],"Cfull",ev["Cfull"],"wall",round(time.time()-t,2),flush=True); return ev
# store D lists
facs_D={}
for name,K in [("n12",K12),("line",KL),("n6",K6),("n9",K9)]: facs_D[name]=D_build(K)
for name,A,B in [("n15", "n12","line"),("n18","n12","n6"),("n21","n12","n9"),("n24_n12sq","n12","n12"),("n24_n15xn9","n12","line"),("n24_n12xn6sq","n12","n6")]:
 if name=="n15": product("n15",["n12","line"],15); continue
 if name=="n18": product("n18",["n12","n6"],18); continue
 if name=="n21": product("n21",["n12","n9"],21); continue
 if name=="n24_n12sq": product("n24_n12sq",["n12","n12"],24); continue
 if name=="n24_n15xn9":
  # n15 product D then n9
  D15=[(d1+d2,w1+w2) for d1,w1 in facs_D["n12"] for d2,w2 in facs_D["line"]]
  D=[(d1+d2,w1+w2) for d1,w1 in D15 for d2,w2 in facs_D["n9"]]
  t=time.time(); ev=evalD(D,24); print("PRODUCT n24_n15xn9 n24 D",len(D),"Rphi",ev["Rphi"],"R2",ev["R2"],"RJ",ev["RJ"],"Rfull",ev["Rfull"],"wall",round(time.time()-t,2),flush=True); continue
 if name=="n24_n12xn6sq":
  D=[(d1+d2+d3,w1+w2+w3) for d1,w1 in facs_D["n12"] for d2,w2 in facs_D["n6"] for d3,w3 in facs_D["n6"]]
  t=time.time(); ev=evalD(D,24); print("PRODUCT n24_n12xn6sq n24 D",len(D),"Rphi",ev["Rphi"],"R2",ev["R2"],"RJ",ev["RJ"],"Rfull",ev["Rfull"],"wall",round(time.time()-t,2),flush=True); continue
D=[(sum(ws),sum(wt for d,wt in tup)) for tup in []]
# n24 K6^4
D4=[(d1+d2+d3+d4,w1+w2+w3+w4) for d1,w1 in facs_D["n6"] for d2,w2 in facs_D["n6"] for d3,w3 in facs_D["n6"] for d4,w4 in facs_D["n6"]]
t=time.time(); ev=evalD(D4,24); print("PRODUCT n24_K6pow4 n24 D",len(D4),"Rphi",ev["Rphi"],"R2",ev["R2"],"RJ",ev["RJ"],"Rfull",ev["Rfull"],"wall",round(time.time()-t,2),flush=True)
