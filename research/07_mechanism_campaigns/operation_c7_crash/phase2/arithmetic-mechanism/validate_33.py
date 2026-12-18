import json, itertools, numpy as np, math
from arith_common import *
e1=2*math.cos(2*math.pi/7); e2=2*math.cos(4*math.pi/7)
reps,Ds,rows,rhs=build_system(3)
code=json.load(open("/home/callard/shannon/external/c7_proof_bundle/certificates/witness_k3_33.json"))
C=[tuple(w) for w in code["words"]]
def counts(C, xi):
    n=[0]*7
    for x in C: n[sum(xi[j]*x[j] for j in range(3))%7]+=1
    return n
def ebasis_from_counts(n):
    w0=sum(n[a]*n[a] for a in range(7)); w1=sum(n[a]*n[(a+1)%7] for a in range(7)); w2=sum(n[a]*n[(a+2)%7] for a in range(7)); w3=sum(n[a]*n[(a+3)%7] for a in range(7))
    return (2*(w0-w3),2*(w1-w3),2*(w2-w3))
def sig2(a,b,c): return (a-c, -c, b-c)
def sig4(a,b,c): return (a-b, c-b, -b)
X=np.zeros(513)
for i,xi in enumerate(reps):
    n=counts(C,xi); b1=ebasis_from_counts(n); b2=sig2(*b1); b3=sig4(*b1)
    X[9*i:9*i+3]=b1; X[9*i+3:9*i+6]=b2; X[9*i+6:9*i+9]=b3
    n2=counts(C,tuple((2*x)%7 for x in xi)); b2b=ebasis_from_counts(n2)
    assert max(abs(b2[j]-b2b[j]) for j in range(3))<1e-6, (i,b2,b2b)
A=np.array(rows[:39],dtype=float); b=np.zeros(39); b[0::3]=-2*33*33
res=A@X-b
print("zero eq max residual",np.abs(res).max())
print("sum rule", X[0::3].sum(),343*33-33*33, X[1::3].sum(), X[2::3].sum())
def lamreal(x): return (x[0]+x[1]*e1+x[2]*e2)/2
vals=np.array([lamreal(X[9*i+3*r:9*i+3*r+3]) for i in range(57) for r in range(3)])
print("min val",vals.min(),"max",vals.max())
T=3*X[0::9]-X[1::9]-X[2::9]
print("trace sample",T[:5], "trace mod7",np.unique(np.round(T)%7), "should be",(-33*33)%7)
q=(T+33*33)/7; print("Q sample",q[:5], "integer?", np.abs(q-np.round(q)).max())
print("min positive val",vals[vals>1e-9].min())
# also check positivity and traceQ condition for the true code