#!/usr/bin/env python3
"""Independent audit of n6 mixture 0.8 HxH + 0.2 H2xH2 (H1=ker(1,2,3),H2=ker(1,2,4)).
Compute m, C_full, Lambda, R_full directly on sparse n6 pair states; compare lead .11489899 and Pod E w2 output."""
import itertools,math,json
u=1/(2*math.cos(math.pi/7)); theta=7/(1+2*u); ln=math.log
P=7
def digits(x,n=3):
 return tuple((x//(7**(n-1-t)))%7 for t in range(n))
def sup(k):
 out=[]
 for x in range(343):
  a=digits(x)
  if sum(k[t]*a[t] for t in range(3))%7==0: out.append(a)
 return out
H1=sup((1,2,3)); H2=sup((1,2,4))
def state(a,b): return a+b
def add1(x):
 a=digits(x); return [state(a,tuple((v+1)%7 for v in b)) for b in []] # unused
# dict p over 6-tuples
def build(lam):
 p={}
 for a in H1:
  for b in H1: p[state(a,b)]=p.get(state(a,b),0)+(1-lam)/(49*49)
 for a in H2:
  for b in H2: p[state(a,b)]=p.get(state(a,b),0)+lam/(49*49)
 return p
def energy_a(x):
 # number of adjacent coordinates within each block? a(x,y) = count coords with y_i - x_i = +-1
 return None
def compute(lam):
 p=build(lam); states=list(p); S=set(p)
 m=0.0; numC=0.0; numE=0.0; sumP=sum(p.values())
 # for each x support, enumerate y in support differing ±1 or 0 each coordinate, weight W6_xy = u^(#moves)
 for x in states:
  px=p[x]
  # each coordinate y_i = x_i + delta, delta in {-1,0,1}; weight u^|delta|, a=#nonzero
  for deltas in itertools.product((-1,0,1),repeat=6):
   y=tuple((x[i]+deltas[i])%7 for i in range(6))
   if y not in S: continue
   wy=1.0; adj=sum(1 for d in deltas if d!=0)
   wy=(u**adj)
   py=p[y]
   m+=px*py*wy
   numC+=px*(py**2)*(wy**2)
   numE+=px*py*wy*adj
 Cfull=numC/(m*m); target=numE/m*ln(1/u); Rfull=-ln(Cfull)-target
 return {"lam":lam,"support":len(p),"sum_p":sumP,"m":m,"C_full":Cfull,"Lambda":numE/m/6,"E_a":numE/m,"target":target,"R_full":Rfull,"R_full_over_n":Rfull/6,"E_Z?":None}
out={"lead_claim":{"R_full":0.11489899,"C_full":0.26667963,"Lambda":0.34156475},"pure_H1xH1":compute(0.0),"mixture_0.2_H2":compute(0.2),"mixture_0.5":compute(0.5),"pure_H2xH2":compute(1.0),"podE_w2_mix_claim":{"R_full":0.1625024221773027,"C_full":0.34556431030136814,"Lambda":0.254749321037067},"podE_w2_bug":"Tmat(H1,H1,0.8) called with both HA=HB=H1 => pure HxH; grid Tmat(H1,HB,lam) normalizes diagonal blocks not p⊗p; output mix identical HxH."}
print(json.dumps(out,indent=2))
