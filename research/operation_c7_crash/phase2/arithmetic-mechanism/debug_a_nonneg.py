import numpy as np, math, itertools
from arith_common import *
from q_lp_general import rhs_for
import a_nonneg_lp as al
e1=2*math.cos(2*math.pi/7); e2=2*math.cos(4*math.pi/7)
n=1; M=3
reps,Ds,rows,rhs=build_system(n)
print("reps",reps,"Ds",Ds,"len rows",len(rows))
print("rows0",rows[:len(Ds)*3])
CV=al.cos_coeff_all(n,reps)
print("CV shape",CV.shape)
print("CV[0]",CV[0])
# 3-code X
C=[0,2,4]
def cnt(xi):
    c=[0]*7
    for x in C: c[(xi*x)%7]+=1
    return c
def eb(c):
    w0=sum(c[a]*c[a] for a in range(7)); w1=sum(c[a]*c[(a+1)%7] for a in range(7)); w2=sum(c[a]*c[(a+2)%7] for a in range(7)); w3=sum(c[a]*c[(a+3)%7] for a in range(7))
    return (2*(w0-w3),2*(w1-w3),2*(w2-w3))
def sig2(a,b,c): return (a-c,-c,b-c)
def sig4(a,b,c): return (a-b,c-b,-b)
X=np.zeros(9); b1=eb(cnt(1)); X[0:3]=b1; X[3:6]=sig2(*b1); X[6:9]=sig4(*b1)
beq=rhs_for(n,len(Ds),M)
A0=np.array(rows[:3*len(Ds)],dtype=float)
print("A0@X",A0@X,"beq",beq[:3*len(Ds)])
print("CV@X",CV@X, "need >= -M^2",-M*M)
print("CV@X + M^2",CV@X+M*M)
# check a values
print("a from formula", (M*M+CV@X)/(7*M))