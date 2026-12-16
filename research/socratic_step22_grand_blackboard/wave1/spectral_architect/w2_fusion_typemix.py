"""w2_fusion_typemix.py (Round 2): type-adaptive mixed Lovasz-Motzkin -- theta=0 endpoint test.

For C5: L = I + u1 A(C5), u1=1/(2cos(pi/5))=0.618034; Q = I+A.
For rational type P (n=2,3 type class T_P of C5^{boxtimes n}):
   min_{x in Delta(T_P)} x^T L^{\otimes n} x   ?=  e^{-n lambda(C5,P)}
   min_{x in Delta(T_P)} x^T Q^{\otimes n} x   ->  1/min ... =? a type-adaptive alpha-like bound
We brute-force the simplex minimum over all supports (N<=6).
"""
import itertools, json, math
import numpy as np

# data from Round 1
lam = json.load(open("results/02b_type_lambdas.json"))
tc  = json.load(open("results/02a_typeclasses.json"))

def cyc_dist(a,b):
    d=(a-b)%5; return min(d,5-d)

PENT=[(0,1),(1,2),(2,3),(3,4),(4,0)]
u1 = 1.0/(2.0*math.cos(math.pi/5.0))
L = np.eye(5) + u1*np.eye(5)[[ (i+1)%5 for i in range(5)]] + u1*np.eye(5)[[ (i-1)%5 for i in range(5)]]
# fix: construct explicitly
L = np.zeros((5,5))
for i in range(5):
    L[i,i]=1.0; L[i,(i+1)%5]=u1; L[i,(i-1)%5]=u1
Q = np.zeros((5,5))
for i in range(5):
    Q[i,i]=1.0; Q[i,(i+1)%5]=1.0; Q[i,(i-1)%5]=1.0

def kronpow(M,n):
    R=np.array([[1.0]])
    for _ in range(n): R=np.kron(R,M)
    return R

def words_of(counts):
    letters=[]
    for i,c in enumerate(counts): letters += [i]*c
    return sorted(set(itertools.permutations(letters)))

def idxwords(words,n):
    return [sum(w[i]*5**i for i in range(n)) for w in words]

def simplex_min(M):
    N=M.shape[0]; best=1e9
    for r in range(1,N+1):
        for S in itertools.combinations(range(N),r):
            S=list(S)
            A=M[np.ix_(S,S)]
            try: x=np.linalg.solve(A,np.ones(r))
            except np.linalg.LinAlgError: continue
            if x.min()<=0: continue
            v=1.0/x.sum()
            if v<best: best=v
    return best

res={}
for n in ("2","3"):
    nn=int(n); Lp=kronpow(L,nn); Qp=kronpow(Q,nn)
    for k,v in lam[n].items():
        c=list(map(int,k.split(",")))
        ws=words_of(c); ind=idxwords(ws,nn)
        ML=Lp[np.ix_(ind,ind)]; MQ=Qp[np.ix_(ind,ind)]
        m0=simplex_min(ML); m1=simplex_min(MQ)
        res[n+":"+k]=dict(counts=c, lam=v["lam_TH"], H=v["H"], theta0=-math.log(m0)/nn,
                           exp_lam=math.exp(v["lam_TH"]), theta1=-math.log(m1)/nn)
    print("n",n,"done",flush=True)

# summarize: compare theta0 = -(1/n) log min x^T L^n x with lambda(P)
errs=[]; 
for k,v in res.items():
    errs.append(abs(v["theta0"]-v["lam"]))
print("max |theta0 - lambda(P)| =",max(errs))
print("mean",sum(errs)/len(errs))
for k,v in list(res.items())[:12]:
    print(k,"lam %.6f theta0 %.6f  e^{n lam} %.6f  1/m0 %.6f"%(v["lam"],v["theta0"],v["exp_lam"],math.exp(nn*v["theta0"]) if False else 0))
json.dump(res,open("results/w2_fusion_typemix.json","w"),indent=1)
