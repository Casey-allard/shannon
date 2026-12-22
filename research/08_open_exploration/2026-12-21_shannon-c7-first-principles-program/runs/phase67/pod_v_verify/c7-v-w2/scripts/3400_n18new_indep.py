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
import time,json
K15=[[1,0,0,3,0,0,3,6,0,1,0,4,0,2,5],[0,1,0,0,0,0,0,3,0,0,0,2,0,1,0],[0,0,1,0,0,0,6,2,2,5,0,6,0,3,0],[0,0,0,0,1,0,0,0,0,0,5,2,3,0,0],[0,0,0,0,0,1,2,0,0,3,0,0,0,0,0]]
KL=[[1,2,3]]
K18=[r+[0,0,0] for r in K15]+[[0]*15+[1,2,3]]
print("== n15new factor ==",flush=True); t=time.time(); print("rank",rank_mod(K15),"hitting",hitting(K15),"wall",time.time()-t); D15=D_build(K15); print("D15",len(D15)); ev15=evalD(D15,15); print({k:(round(v,15) if isinstance(v,float) else v) for k,v in ev15.items() if k!="EC"})
print("== n18 new product ==",flush=True); t=time.time(); print("rank",rank_mod(K18),"pivots",[K18[r][c] for r,c in enumerate([0,1,2,4,5,12])],"wall",time.time()-t,flush=True); t=time.time(); print("hitting",hitting(K18),"wall",time.time()-t,flush=True); DL=D_build(KL); D=[(d1+d2,w1+w2) for d1,w1 in D15 for d2,w2 in DL]; print("D",len(D),"hist",{w:sum(1 for d,x in D if x==w) for w in sorted(set(x for d,x in D))}); ev=evalD(D,18); print({k:(round(v,15) if isinstance(v,float) else v) for k,v in ev.items() if k!="EC"}); print("EC",[round(x,12) for x in ev["EC"]],flush=True)
for k in ["Rphi","R2","RJ","Rfull"]:
 print("product",k,ev[k],"sum factors+line",ev15[k]+([0.152490662953651,0.081251211088653,0.081251211088653,0.081251211088653][["Rphi","R2","RJ","Rfull"].index(k)]),"diff",ev[k]-ev15[k]-(0.152490662953651 if k=="Rphi" else 0.081251211088653))
print("vs old n18 newest .8559356846309742",ev["Rphi"]-0.8559356846309742,"vs n9",ev["Rphi"]-0.42968279114913055)
# predicted combos
facs={"n15new":ev15,"line":evalD(DL,3),"n6":None,"n9C1":None,"n12D153":None}
K6=[[1,0,3,4,6,2],[0,1,0,3,2,0]]; K9=[[1,0,4,3,5,1,0,6,0],[0,1,2,0,0,4,0,5,3],[0,0,0,0,0,0,1,2,3]]; K12=[[1,0,0,0,2,2,0,0,0,3,0,0],[0,1,0,0,0,0,2,5,4,0,0,4],[0,0,1,0,0,0,4,0,5,0,0,0],[0,0,0,1,0,4,6,5,6,0,2,0]]
for nm,K in [("n6",K6),("n9C1",K9),("n12D153",K12)]: facs[nm]=evalD(D_build(K),len(K[0]))
facs["n18new"]=ev
print("== combos predicted additive (exact factors) ==")
combos=[("n21 n15new+n6",["n15new","n6"],7,539*11),("n21 n18new+line",["n18new","line"],7,539*9),("n24 n18new+n6",["n18new","n6"],8,539*3*11),("n24 n15new+n9C1",["n15new","n9C1"],8,539*41),("n24 n18new^2",["n18new","n18new"],12,1617*1617),("n24 D153^2 old",["n12D153","n12D153"],8,153*153),("n24 D153xK6^2 old",["n12D153","n6","n6"],8,153*11*11),("n24 n15newxK6? n24? n15new+n6min",["n15new","n6"],7,539*11)]
for nm,keys,rank,Dprod in combos:
 out={"rank":rank,"D":Dprod}
 for k in ["Rphi","R2","RJ","Rfull"]: out[k]=sum(facs[a][k] for a in keys)
 out["HL"]=sum(({"n15new":1.4701731768522617,"line":.2940346353704522,"n18new":1.4701731768522617+.2940346353704522,"n6":.5880692707409045,"n9C1":.8821039061113567,"n12D153":1.17613854148181}[a]) for a in keys)
 print(nm,keys,"rank",rank,"D",Dprod,{k:round(out[k],15) for k in ["Rphi","R2","RJ","Rfull","HL"]})
