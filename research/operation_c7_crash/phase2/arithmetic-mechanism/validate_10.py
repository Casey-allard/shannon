import json, numpy as np, math
from arith_common import *
e1=2*math.cos(2*math.pi/7); e2=2*math.cos(4*math.pi/7)
nn3=2
reps,Ds,rows,rhs=build_system(nn3)
print("NR",len(reps),"Ds",Ds)
print("reps",reps)
code=json.load(open("/home/callard/shannon/external/c7_proof_bundle/certificates/witness_k2_10.json"))
C=[tuple(w) for w in code["words"]]
def counts(C, xi):
    cnt=[0]*7
    for x in C: cnt[sum(xi[j]*x[j] for j in range(nn3))%7]+=1
    return cnt
def ebasis_from_counts(cnt):
    w0=sum(cnt[a]*cnt[a] for a in range(7)); w1=sum(cnt[a]*cnt[(a+1)%7] for a in range(7)); w2=sum(cnt[a]*cnt[(a+2)%7] for a in range(7)); w3=sum(cnt[a]*cnt[(a+3)%7] for a in range(7))
    return (2*(w0-w3),2*(w1-w3),2*(w2-w3))
def sig2(a,b,c): return (a-c, -c, b-c)
def sig4(a,b,c): return (a-b, c-b, -b)
X=np.zeros(9*len(reps))
for i,xi in enumerate(reps):
    cnt=counts(C,xi); b1=ebasis_from_counts(cnt); X[9*i:9*i+3]=b1; X[9*i+3:9*i+6]=sig2(*b1); X[9*i+6:9*i+9]=sig4(*b1)
A=np.array(rows[:3*len(Ds)],dtype=float); b=np.zeros(3*len(Ds)); b[0::3]=-2*100
print("zero resid", np.abs(A@X-b).max())
print("sum", X[0::3].sum(), 49*10-100, X[1::3].sum(), X[2::3].sum())
T=3*X[0::9]-X[1::9]-X[2::9]; print("T",T, "q",(T+100)/7)
print("Q from counts",[sum(x*x for x in counts(C,xi)) for xi in reps])
print("Tr from direct vals", [sum((X[9*i+3*r]+X[9*i+3*r+1]*e1+X[9*i+3*r+2]*e2)/2 for r in range(3)) for i in range(3)])