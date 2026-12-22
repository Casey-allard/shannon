#!/usr/bin/env python3
"""Own from-scratch n21 Base1 shear evaluator: D21(s)=X0x0 + X_s x(-V) + X_-s x V via K18=blockdiag(K9,K9)."""
import itertools,math,time
u=1/(2*math.cos(math.pi/7)); ln1u=math.log(1/u); theta=7/(1+2*u)
K9=((1,0,4,3,5,1,0,6,0),(0,1,2,0,0,4,0,5,3),(0,0,0,0,0,0,1,2,3))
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
# precompute K9 cosets by syndrome (a,b,c) code a*49+b*7+c
by=[[] for _ in range(343)]; cnt=[0]*343
for d in itertools.product((0,1,-1),repeat=9):
 sy=tuple(sum(K9[r][i]*d[i] for i in range(9))%7 for r in range(3)); code=sy[0]*49+sy[1]*7+sy[2]; wt=sum(1 for x in d if x!=0); by[code].append((d,wt,float(u**wt))); cnt[code]+=1
Z18=sum(cnt[s]*cnt[s]*float(u**(0)) for s in []) # dummy
# Z21 constant computed directly from one s
def code3(a,b,c):return a*49+b*7+c
def build_items(s):
 sa,sb,sc,ta,tb,tc=s; sA=code3(sa,sb,sc); sB=code3(ta,tb,tc)
 def neg(code):
  a=code//49; b=(code//7)%7; c=code%7; return code3((-a)%7,(-b)%7,(-c)%7)
 items=[]; Z=0.0
 for dA,wtA,wA in by[0]:
  for dB,wtB,wB in by[0]:
   w=wA*wB; items.append((dA+dB+(0,0,0),w)); Z+=w
 for sign,d3,codeA,codeB in [(1,(1,1,6),neg(sA),neg(sB)),(-1,(6,6,1),sA,sB)]:
  for dA,wtA,wA in by[codeA]:
   for dB,wtB,wB in by[codeB]:
    w=wA*wB*(u**3); items.append((dA+dB+d3,w)); Z+=w
 return items,Z
def eval_s(s,ret_ec=False):
 t0=time.time(); items,Z=build_items(s); n=21; EC=[0.0]*n; EL=[0.0]*n; EP=[0.0]*n
 def rec(its,depth,den):
  groups={}
  for d,w in its:
   z=d[depth]; groups[z]=groups.get(z,0.0)+w
  mass=den/Z; qz=[v/den for v in groups.values()]; C=sum(v*v for v in qz); ph=phi(C)
  EC[depth]+=mass*C; EL[depth]+=mass*(-math.log(C)); EP[depth]+=mass*ph
  if depth==n-1:return
  for z,v in groups.items():rec([(d,w) for d,w in its if d[depth]==z],depth+1,v)
 rec(items,0,Z)
 Ea=sum(w*sum(1 for x in d if x!=0) for d,w in items)/Z; target=Ea*ln1u
 out={'s':s,'D':len(items),'Z':Z,'Ea':Ea,'target':target,'R_phi':sum(EP)-target,'R2':sum(EL)-target,'wall':round(time.time()-t0,3)}
 if ret_ec:out['EC']=EC
 return out
if __name__=='__main__':
 for s in [(0,0,0,0,0,0),(0,0,0,0,0,1),(0,0,0,0,1,0),(1,2,3,4,5,6)]:
  print(eval_s(s),flush=True)
