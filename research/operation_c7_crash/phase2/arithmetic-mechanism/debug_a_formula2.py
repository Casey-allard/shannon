import json, numpy as np, math, itertools
from arith_common import *
reps,Ds,rows,rhs=build_system(3)
C=[tuple(w) for w in json.load(open("/home/callard/shannon/external/c7_proof_bundle/certificates/witness_k3_33.json"))["words"]]
M=33; zeta=np.exp(2j*np.pi/7)
def chat(xi): return sum(zeta**(sum(xi[j]*x[j] for j in range(3))) for x in C)
d=(1,0,0)
lhs=sum(abs(chat(xi))**2*zeta**(-sum(xi[j]*d[j] for j in range(3))) for xi in itertools.product(range(7),repeat=3)).real
print("direct lhs",lhs,"expected",343*33*(1/33)*0)
# count N(d)
Nd=sum(1 for x in C for y in C if tuple((x[j]-y[j])%7 for j in range(3))==d)
print("N(d)",Nd)
# now X-based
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
sumx=0.0
for i,xi in enumerate(reps):
    for ri,r in enumerate((1,2,4)):
        t=sum(r*xi[j]*d[j] for j in range(3))%7
        val=(X[9*i+3*ri]*2) if False else None
        sumx += X[9*i+3*ri]*math.cos(2*math.pi*t/7)
print("Xcos sum",sumx,"expected",343*Nd-M*M)
# try computing sum over all chars of Nhat*cos directly from counts: Nhat at class = |chat|^2
sum_all=0.0
for xi in itertools.product(range(7),repeat=3):
    if all(x==0 for x in xi): continue
    sum_all += abs(chat(xi))**2*math.cos(2*math.pi*sum(xi[j]*d[j] for j in range(3))/7)
print("sum_all",sum_all,"expected",343*Nd-M*M)
# check the factor 2: sum over all chars of Nhat*cos = 2 * sum over +- classes = ?