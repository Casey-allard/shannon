import json, numpy as np, math, itertools
from arith_common import *
reps,Ds,rows,rhs=build_system(3)
C=[tuple(w) for w in json.load(open("/home/callard/shannon/external/c7_proof_bundle/certificates/witness_k3_33.json"))["words"]]
M=33
from collections import Counter
cnt=Counter()
for x in C:
    for y in C: cnt[tuple((x[j]-y[j])%7 for j in range(3))]+=1
all_d=[d for d in itertools.product(range(7),repeat=3) if any(d)]
av=np.array([cnt.get(d,0)/M for d in all_d])
e1=2*math.cos(2*math.pi/7); e2=2*math.cos(4*math.pi/7)
def counts(C,xi):
    c=[0]*7
    for x in C: c[sum(xi[j]*x[j] for j in range(3))%7]+=1
    return c
def eb(c):
    w0=sum(c[a]*c[a] for a in range(7)); w1=sum(c[a]*c[(a+1)%7] for a in range(7)); w2=sum(c[a]*c[(a+2)%7] for a in range(7)); w3=sum(c[a]*c[(a+3)%7] for a in range(7))
    return (2*(w0-w3),2*(w1-w3),2*(w2-w3))
def sig2(a,b,c): return (a-c,-c,b-c)
def sig4(a,b,c): return (a-b,c-b,-b)
X=np.zeros(9*len(reps))
for i,xi in enumerate(reps):
    b1=eb(counts(C,xi)); X[9*i:9*i+3]=b1; X[9*i+3:9*i+6]=sig2(*b1); X[9*i+6:9*i+9]=sig4(*b1)
def cos_coeff(d):
    v=np.zeros(9*len(reps))
    for i,xi in enumerate(reps):
        for ri,r in enumerate((1,2,4)):
            t=sum(r*xi[j]*d[j] for j in range(3))%7
            ct=math.cos(2*math.pi*t/7)
            v[9*i+3*ri]=ct; v[9*i+3*ri+1]=e1*ct; v[9*i+3*ri+2]=e2*ct
    return v
pred=np.array([(M*M+cos_coeff(d)@X)/(343*M) for d in all_d])
print("pred range",pred.min(),pred.max(),"max diff",np.abs(pred-av).max())
print(np.round(av[:5],5), np.round(pred[:5],5))