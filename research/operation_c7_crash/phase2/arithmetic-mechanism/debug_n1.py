import numpy as np, math
from arith_common import *
from q_lp_general import setup, rhs_for, sigma2, sigma4
e1=2*math.cos(2*math.pi/7); e2=2*math.cos(4*math.pi/7)
n=1; M=3
NR,nD,Aeq,sym=setup(n)
print("NR",NR,"nD",nD,"Aeq",Aeq.shape,"sym",sym.shape)
C=[0,2,4]
def cnt_for(xi):
    c=[0]*7
    for x in C: c[(xi*x)%7]+=1
    return c
def eb(c):
    w0=sum(c[a]*c[a] for a in range(7)); w1=sum(c[a]*c[(a+1)%7] for a in range(7)); w2=sum(c[a]*c[(a+2)%7] for a in range(7)); w3=sum(c[a]*c[(a+3)%7] for a in range(7))
    return (2*(w0-w3),2*(w1-w3),2*(w2-w3))
xi=1
c=cnt_for(xi); print("counts",c)
b1=eb(c); print("b1",b1, "real", (b1[0]+b1[1]*e1+b1[2]*e2)/2)
X=np.zeros(9*NR); X[0:3]=b1; X[3:6]=sigma2(*b1); X[6:9]=sigma4(*b1)
print("2xi counts",cnt_for(2), "eb", eb(cnt_for(2)), "sigma2",sigma2(*b1))
print("4xi counts",cnt_for(4), "eb", eb(cnt_for(4)), "sigma4",sigma4(*b1))
beq=rhs_for(n,nD,M)
print("Aeq@X",Aeq@X, "beq",beq)
print("sym@X",sym@X)
print("T",3*X[0]-X[1]-X[2]," q",(3*X[0]-X[1]-X[2]+M*M)/7)
zeta=np.exp(2j*np.pi/7)
Nhat={0:M*M}
for r,idx in ((1,0),(2,3),(4,6)): Nhat[r]=(X[idx]+X[idx+1]*e1+X[idx+2]*e2)/2
print("Nhat",Nhat)
print("a1 numerator", sum(Nhat[xi]*zeta**(-xi*1) for xi in Nhat))