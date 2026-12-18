import json, numpy as np, math, itertools
from arith_common import *
reps,Ds,rows,rhs=build_system(3)
C=[tuple(w) for w in json.load(open("/home/callard/shannon/external/c7_proof_bundle/certificates/witness_k3_33.json"))["words"]]
M=33; zeta=np.exp(2j*np.pi/7)
def chat(xi): return sum(zeta**(sum(xi[j]*x[j] for j in range(3))) for x in C)
d=(1,0,0)
def counts(C,xi):
    c=[0]*7
    for x in C: c[sum(xi[j]*x[j] for j in range(3))%7]+=1
    return c
def eb(c):
    w0=sum(c[a]*c[a] for a in range(7)); w1=sum(c[a]*c[(a+1)%7] for a in range(7)); w2=sum(c[a]*c[(a+2)%7] for a in range(7)); w3=sum(c[a]*c[(a+3)%7] for a in range(7))
    return (2*(w0-w3),2*(w1-w3),2*(w2-w3))
def val(x): return (x[0]+x[1]*2*math.cos(2*math.pi/7)+x[2]*2*math.cos(4*math.pi/7))/2
def sig2(a,b,c): return (a-c,-c,b-c)
def sig4(a,b,c): return (a-b,c-b,-b)
totX=0; totN=0
for i,xi in enumerate(reps[:12]):
    b1=eb(counts(C,xi)); X=[b1,sig2(*b1),sig4(*b1)]
    e=0.0
    for ri,r in enumerate((1,2,4)):
        t=sum(r*xi[j]*d[j] for j in range(3))%7
        e += val(X[ri])*math.cos(2*math.pi*t/7)
    # expected: sum over the 3 classes [xi],[2xi],[4xi] of 2 Nhat cos
    ee=0.0
    for r in (1,2,4):
        xi2=tuple((r*x)%7 for x in xi)
        t2=sum(xi2[j]*d[j] for j in range(3))%7
        ee += 2*abs(chat(xi2))**2*math.cos(2*math.pi*t2/7)
    print(i,xi,"X contrib",round(e,4),"expected 2Ncos",round(ee,4),"N vals",[round(abs(chat(tuple((r*x)%7 for x in xi)))**2,3) for r in (1,2,4)],"X vals",[round(val(X[ri]),3) for ri in range(3)])
    totX+=e; totN+=ee
print("tot",totX,totN)