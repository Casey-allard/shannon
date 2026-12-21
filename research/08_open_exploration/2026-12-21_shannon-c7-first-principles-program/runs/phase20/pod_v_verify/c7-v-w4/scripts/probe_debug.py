#!/usr/bin/env python3
import numpy as np, math, json
u=1/(2*math.cos(math.pi/7)); theta=7/(1+2*u); ln=math.log
def W1(s):
 W=np.zeros((7,7))
 for i in range(7): W[i,i]=1; W[i,(i+1)%7]=s; W[i,(i-1)%7]=s
 return W
def build_W(n,s):
 W=W1(s)
 for _ in range(n-1): W=np.kron(W,W1(s))
 return W
Hp=np.array([1/49 if sum(k*((x//(7**(2-t)))%7) for t,k in enumerate((1,2,3)))%7==0 else 0.0 for x in range(343)])
Hsupp=np.where(Hp>1e-14)[0]
k2=(1,2,4)
H2p=np.array([1/49 if sum(k2[t]*((x//(7**(2-t)))%7) for t in range(3))%7==0 else 0.0 for x in range(343)])
H2supp=np.where(H2p>1e-14)[0]; unionblock=np.array(sorted(set(int(v) for v in list(Hsupp)+list(H2supp))))
nbu={}
W3=build_W(3,u)
for x in unionblock:
 arr=[]
 for y in unionblock:
  if W3[x,y]!=0:
   dx=[(int(x)//(7**(2-t)))%7 for t in range(3)]; dy=[(int(y)//(7**(2-t)))%7 for t in range(3)]
   a=sum(1 for t in range(3) if (dy[t]-dx[t])%7 in (1,6))
   arr.append((int(y),float(W3[x,y]),a))
 nbu[int(x)]=arr
lam_mix=0.8; p6=np.zeros(117649)
for x1 in Hsupp:
 for x2 in Hsupp: p6[x1*343+x2]+=lam_mix/2401
for x1 in H2supp:
 for x2 in H2supp: p6[x1*343+x2]+=(1-lam_mix)/2401
p6/=p6.sum(); supp6=np.where(p6>1e-15)[0]; posset=set(int(v) for v in supp6)
rowmix={}; mx=0; sumC=0; ms=[]; Cxs=[]
for x in supp6:
 x1,x2=divmod(int(x),343); ent=[]
 for y1,w1,a1 in nbu[x1]:
  for y2,w2,a2 in nbu[x2]:
   y=y1*343+y2
   if y in posset: ent.append((y,w1*w2*p6[y],a1+a2))
 rowmix[int(x)]=[(y,w) for y,w,a in ent]
 px=float(p6[x]); en=[(y,float(p6[y])*w) for y,w in rowmix[int(x)] if p6[y]>1e-14]
 rs=sum(v for y,v in en)
 row=[(y,v/rs) for y,v in en]
 Cx=sum(v*v for y,v in row); sumC+=px*Cx; Cxs.append((Cx,int(x),px,rs))
 if Cx>mx: mx=Cx; arg=(int(x),px,Cx,rs)
 ms.append(rs)
print("nbu0",nbu[0][:6]); print("nbu322",nbu[322][:12]); print("row arg",rowmix[110446][:12]); print("p6 0",p6[0],"p6 arg",p6[110446]);
print("sum p6",p6.sum(),"nonzero",len(supp6),"m first",ms[0],"minmax m",min(ms),max(ms))
print("max Cx",mx,"arg",arg,"Cfull",sumC,"sum px",float(p6[supp6].sum()))
print("top5 Cx",sorted(Cxs,reverse=True)[:5])
