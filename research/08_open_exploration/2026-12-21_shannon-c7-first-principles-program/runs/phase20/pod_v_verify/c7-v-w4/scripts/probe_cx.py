#!/usr/bin/env python3
import itertools,math
u=1/(2*math.cos(math.pi/7)); ln=math.log
def digits(x,n=3): return tuple((x//(7**(n-1-t)))%7 for t in range(n))
def sup(k): return [digits(x) for x in range(343) if sum(k[t]*digits(x)[t] for t in range(3))%7==0]
H1=sup((1,2,3)); H2=sup((1,2,4))
p={}
for a in H1:
 for b in H1: p[a+b]=p.get(a+b,0)+.8/2401
for a in H2:
 for b in H2: p[a+b]=p.get(a+b,0)+.2/2401
S=set(p); mx=0; arg=None; sumC=0.0; sumE=0.0; msum=None
for x in p:
 px=p[x]; numC=0.0; den=0.0; en=0.0
 for deltas in itertools.product((-1,0,1),repeat=6):
  y=tuple((x[i]+deltas[i])%7 for i in range(6))
  if y not in S: continue
  adj=sum(1 for d in deltas if d!=0); wy=u**adj; py=p[y]
  den+=py*wy; numC+=(py*wy)**2; en+=py*wy*adj
 Cx=numC/(den*den); sumC+=px*Cx; sumE+=px*en/den
 if Cx>mx: mx=Cx; arg=(x,px,Cx,den)
 if msum is None: msum=den
print("m",msum,"maxCx",mx,"arg",arg[:3],"Cfull_avg",sumC,"Lambda",sumE/msum/6)
# unweighted average Cx
print("unweighted mean?",sumC)
