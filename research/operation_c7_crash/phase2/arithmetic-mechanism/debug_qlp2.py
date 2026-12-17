import json, numpy as np, math
from arith_common import *
import q_lp_general as qg
from scipy.optimize import LinearConstraint
e1=2*math.cos(2*math.pi/7); e2=2*math.cos(4*math.pi/7)
reps,Ds,rows,rhs=build_system(2)
NR,Ds,Aeq,sym=qg.setup(2)
print(Aeq.shape, sym.shape, len(Ds))
code=json.load(open("/home/callard/shannon/external/c7_proof_bundle/certificates/witness_k2_10.json"))
C=[tuple(w) for w in code["words"]]
def counts(C, xi):
    cnt=[0]*7
    for x in C: cnt[sum(xi[j]*x[j] for j in range(2))%7]+=1
    return cnt
def ebasis_from_counts(cnt):
    w0=sum(cnt[a]*cnt[a] for a in range(7)); w1=sum(cnt[a]*cnt[(a+1)%7] for a in range(7)); w2=sum(cnt[a]*cnt[(a+2)%7] for a in range(7)); w3=sum(cnt[a]*cnt[(a+3)%7] for a in range(7))
    return (2*(w0-w3),2*(w1-w3),2*(w2-w3))
def sig2(a,b,c): return (a-c, -c, b-c)
def sig4(a,b,c): return (a-b, c-b, -b)
X=np.zeros(9*NR)
for i,xi in enumerate(reps):
    cnt=counts(C,xi); b1=ebasis_from_counts(cnt); X[9*i:9*i+3]=b1; X[9*i+3:9*i+6]=sig2(*b1); X[9*i+6:9*i+9]=sig4(*b1)
beq=np.zeros(Aeq.shape[0]); beq[len(Ds)*3+0]=-2*100; beq[-3]=49*10-100
print("Aeq resid",np.abs(Aeq@X-beq).max())
print("sym resid",np.abs(sym@X).max())
T=3*X[0::9]-X[1::9]-X[2::9]; print("T",T); q=(T+100)/7; print("q",q)
print("trace resid", np.abs(T-7*q+100).max())
# check X within [0,200]
print("X min max", X.min(), X.max(), "q min",q.min())
# Now build qlp and print constraint violation for 10-code
# reconstruct vectors from qlp code by calling setup and computing
# check whether bounds q >= ceil(100/7)=15 -> q 16,18,26,34 ok
print("all good?")