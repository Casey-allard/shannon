from fractions import Fraction as F
import numpy as np, itertools, json
d=16; N=49
V=[(a,b) for a in range(7) for b in range(7)]
Q0={(0,0),(0,1),(1,0),(1,1)}
# p_i^u(k): k=0: 1/4 on Q0; k>=1: 1/45 on complement
def p(k,u):
    return F(1,4) if (k==0 and u in Q0) else (F(1,45) if (k>=1 and u not in Q0) else F(0))
# H = I/16 ; a_i^u(k) = (1/16) p(k,u)
def a(k,u): return F(1,16)*p(k,u)
# check sum_u a(k,u)=1/16
assert all(sum(a(k,u) for u in V)==F(1,16) for k in range(d))
def conf(u,v):
    dx=min((u[0]-v[0])%7,(v[0]-u[0])%7); dy=min((u[1]-v[1])%7,(v[1]-u[1])%7)
    return dx<=1 and dy<=1
def rect(Q):
    # 2x2 squares: {(a,b),(a+1,b),(a,b+1),(a+1,b+1)} mod7 ; there are 49
    pass
squares=[{(a,b),((a+1)%7,b),(a,(b+1)%7),((a+1)%7,(b+1)%7)} for a in range(7) for b in range(7)]
def dQ(Q):
    # 1 - Tr V_Q; Tr=(1/16)*sum_k sum_i sum_{u in Q} p(k,u) ; sum_i=11
    return F(1)-F(11,16)*sum(p(k,u) for k in range(d) for u in Q)
vals=[dQ(Q) for Q in squares]
print("min d(Q)",min(vals),"max",max(vals),"sum",sum(vals),"count neg d",sum(v<0 for v in vals))
indef=[]
for Q in squares:
    # R_Q diagonal entries h - h*n_k ; n_k = 11 * sum_{u in Q} p(k,u)
    eigs=[F(1,16)-F(11,16)*sum(p(k,u) for u in Q) for k in range(d)]
    if min(eigs)<0: indef.append((sorted(Q),min(eigs),sum(eigs)))
print("squares with indefinite R_Q:",len(indef))
print("Q0 defect",dQ(Q0),"Q0 eigen entries neg count",sum((F(1,16)-F(11,16)*sum(p(k,u) for u in Q0))<0 for k in range(d)))
print("example adjacents:",sorted(set((Q_def:=vals[i])) for i in range(49))[:10])
from collections import Counter
print(Counter(vals))
# trace V_Q max
print("max Tr V_Q",max(F(1)-v for v in vals),"min",min(F(1)-v for v in vals))
