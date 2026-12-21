#!/usr/bin/env python3
import itertools,math,json
u=1/(2*math.cos(math.pi/7)); ln=math.log; P=7
def digits(x,n=3): return tuple((x//(7**(n-1-t)))%7 for t in range(n))
def sup(k): return [digits(x) for x in range(343) if sum(k[t]*digits(x)[t] for t in range(3))%7==0]
H1=sup((1,2,3)); H2=sup((1,2,4)); S1=set(H1); S2=set(H2)
def compute(p):
 states=list(p); S=set(p); m=numC=numE=0.0
 for x in states:
  px=p[x]
  for deltas in itertools.product((-1,0,1),repeat=6):
   y=tuple((x[i]+deltas[i])%7 for i in range(6))
   if y not in S: continue
   adj=sum(1 for d in deltas if d!=0); wy=u**adj; py=p[y]
   m+=px*py*wy; numC+=px*(py**2)*(wy**2); numE+=px*py*wy*adj
 return {"support":len(p),"m":m,"C_full":numC/m**2,"Lambda":numE/m/6,"target":numE/m*ln(1/u),"R_full":-math.log(numC/m**2)-numE/m*ln(1/u)}
# product of mixed block distributions
p={}
for a in H1+H2:
 for b in H1+H2:
  wa=(0.8 if a in S1 else 0)+(0.2 if a in S2 else 0)
  wb=(0.8 if b in S1 else 0)+(0.2 if b in S2 else 0)
  p[a+b]=wa*wb
print("product_of_mixed_blocks",json.dumps(compute(p)))
# diagonal mixture but cross terms? p = .8 H1xH1+.2 H2xH2 already computed .1998856
# maybe H2 = ker((1,2,4)) with coset? try all H2 cosets c, diagonal .8/.2 values
for c in range(7):
 H2c=[digits(x) for x in range(343) if sum(((1,2,4)[t])*digits(x)[t] for t in range(3))%7==c]
 p={}
 for a in H1:
  for b in H1: p[a+b]=p.get(a+b,0)+0.8/2401
 for a in H2c:
  for b in H2c: p[a+b]=p.get(a+b,0)+0.2/2401
 r=compute(p)
 if abs(r["C_full"]-0.26667963)<.05: print("coset",c,r)
 print("coset",c,"Cfull",r["C_full"],"Lambda",r["Lambda"],"Rfull",r["R_full"])
