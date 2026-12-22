import itertools, math, numpy as np
u=1/(2*math.cos(math.pi/7)); theta=7/(1+2*u); ln=math.log(1/u)
v1=np.array([1,1,2,4,6,4]); v2=np.array([5,3,2,1,5,6])
# enumerate K (49 elements) and Kperp
K=[]
for a in range(7):
 for b in range(7):
  k=(a*v1+b*v2)%7; K.append(tuple(int(x) for x in k))
Kset=set(K); print("K size",len(Kset),"contains0",(0,0,0,0,0,0) in Kset)
# check K is 2-dim linear and v1,v2 basis
print("v1,v2 in K",tuple(v1%7) in Kset,tuple(v2%7) in Kset)
# nonzero hitting {3,4}
bad=[k for k in K if any(k) and not any(x in (3,4) for x in k)]
print("nonzero K elements not hitting {3,4}:",bad[:5],"count",len(bad))
# K∩{0,±1,±2}^6
D={0,1,2,5,6}; boxbad=[k for k in K if any(k) and all(x in D for x in k)]
print("K∩D6 nonzero count",len(boxbad),boxbad[:5])
# K subset A6: every nonzero has coord3/4
# Kperp states dense index
states=np.array(list(itertools.product(range(7),repeat=6)),dtype=np.int8)
mask=((states@v1)%7==0)&((states@v2)%7==0)
print("Kperp size",int(mask.sum()))
assert int(mask.sum())==2401
p=np.zeros(7**6); p[mask]=1/2401
# W1 and W tensor apply
W1=np.zeros((7,7))
for i in range(7): W1[i,i]=1; W1[i,(i+1)%7]=u; W1[i,(i-1)%7]=u
def apply(P,M,n=6):
 Q=P.copy()
 for ax in range(n): Q=np.moveaxis(np.tensordot(M,Q,axes=(1,ax)),0,ax)
 return Q
P=p.reshape((7,)*6); WP=apply(P,W1); Wp=WP.reshape(-1); m=float(p@Wp); print("m",m,"theta^-6",theta**-6,"max|Wp-m|",float(np.max(np.abs(Wp-m))))
print("P6 member Wp=m1",float(np.max(np.abs(Wp-m)))<1e-12,"energy",m,"KKT off supp?",float(Wp.min()))
# derivative a-weight and E[a]
D1=np.zeros((7,7))
for i in range(7): D1[i,(i+1)%7]=u; D1[i,(i-1)%7]=u
sumD=0.
for ax in range(6):
 Q=P.copy()
 for j in range(6): Q=np.moveaxis(np.tensordot(D1 if j==ax else W1,Q,axes=(1,j)),0,j)
 sumD+=float(p@Q.reshape(-1))
mu=sumD/m; target=mu*ln; print("sumD",sumD,"mu=Ea",mu,"Lambda",mu/6,"target",target)
# Cfull via W2 tensor (u^2)
W2=np.zeros((7,7))
for i in range(7): W2[i,i]=1; W2[i,(i+1)%7]=u*u; W2[i,(i-1)%7]=u*u
Cfull=float(p@apply((p*p).reshape((7,)*6),W2).reshape(-1))/m**2
Rfull=-math.log(Cfull)-target
H=math.log(2401); L=6*math.log(theta); gap=H-L
print("C_full",Cfull,"R_full",Rfull,"H",H,"L",L,"H-L",gap,"Rfull<=gap",Rfull<=gap,"Rfull-target?")
print("Fourier support: direct? p uniform Kperp; K subset A6 verified; P6 Wp=m1 verified")
