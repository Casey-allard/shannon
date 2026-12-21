import itertools, math, numpy as np
u1=1/(2*math.cos(math.pi/7)); theta=7/(1+2*u1); ln1u=math.log(1/u1); cH=0.027083737029551063
states=np.array(list(itertools.product(range(7),repeat=6)),dtype=np.int8)
HA=((states[:,0]+2*states[:,1]+3*states[:,2])%7==0)&((states[:,3]+2*states[:,4]+3*states[:,5])%7==0)
HB=((states[:,0]+2*states[:,1]+4*states[:,2])%7==0)&((states[:,3]+2*states[:,4]+4*states[:,5])%7==0)
print("sizes",HA.sum(),HB.sum(),"overlap",(HA&HB).sum())
p=np.zeros(7**6); p[HA]+=0.8/HA.sum(); p[HB]+=0.2/HB.sum(); p=p/p.sum()
m=theta**-6
def W1(s):
 W=np.zeros((7,7))
 for i in range(7): W[i,i]=1; W[i,(i+1)%7]=s; W[i,(i-1)%7]=s
 return W
W=W1(u1); D=np.zeros((7,7))
for i in range(7): D[i,(i+1)%7]=u1; D[i,(i-1)%7]=u1
W2=W1(u1*u1)
P=p.reshape((7,)*6); P2=(p*p).reshape((7,)*6)
def apply(P,M):
 Q=P.copy()
 for ax in range(6): Q=np.moveaxis(np.tensordot(M,Q,axes=(1,ax)),0,ax)
 return Q
# check p^T W p = m
pWp=float(p@apply(P,W).reshape(-1))
# C_full = Σ_x p_x Σ_y K_x(y)^2 = m^-2 Σ_{x,y} p_x p_y^2 W_xy^2 = m^-2 p^T W^{⊗2}p^2
Cfull_raw=float(p@apply(P2,W2).reshape(-1)); Cfull=Cfull_raw/m**2
# Σ_{x,y} p_x p_y W a = Σ_i p^T W_i(D) p
sumD=0.0
for ax in range(6):
 Q=P.copy()
 for j in range(6): Q=np.moveaxis(np.tensordot(D if j==ax else W,Q,axes=(1,j)),0,j)
 sumD+=float(p@Q.reshape(-1))
mu=sumD/m; target=mu*ln1u; Rfull=-math.log(Cfull)-target
print("m",m,"pWp",pWp,"C_full",Cfull,"Cfull_raw",Cfull_raw,"mu",mu,"Lambda",mu/6,"target",target)
print("R_full",Rfull,"R_full/n",Rfull/6,"cH",cH,"Rfull-6cH",Rfull-6*cH)
print("mixture support union",int((p>0).sum()),"overlap weight",float(p[HA&HB].sum()))
print("If w2 double-counts p_y in row weights: C_full would be sum_x p_x Σ_y (p_y^2 W/sum_y p_y^2 W)^2; compare .26667963/.11489899")
# Also verify phase19 w2's reported values by reproducing double-count formula in a compressed way? report direct calculation only.
# single block C_full check H/H2
for name,inds in [("HxH",HA),("H2xH2",HB)]:
 q=np.zeros(7**6); q[inds]=1/inds.sum(); Q=q.reshape((7,)*6); q2=(q*q).reshape((7,)*6)
 C=float(q@apply(q2,W2).reshape(-1))/m**2; print(name,"Cfull",C)
