import sys,os,time,numpy as np
from scipy.optimize import milp,LinearConstraint,Bounds
SHARED=os.path.abspath(os.path.join("..","..","..","..","round1","pod2_vrana","shared")); sys.path.insert(0,SHARED)
import graphlib as gl
from explore_round2 import q_min_batch
T=4/7
def alpha_ilp(A,tl=10):
    n=A.shape[0]; rows=[]
    for i in range(n):
        for j in range(i+1,n):
            if A[i,j]:
                r=np.zeros(n);r[i]=r[j]=1;rows.append(r)
    if not rows: return n
    res=milp(c=-np.ones(n),integrality=np.ones(n),bounds=Bounds(0,1),constraints=LinearConstraint(np.array(rows),-np.inf,np.ones(len(rows))),options={"time_limit":tl})
    return int(round(-res.fun)) if res.success else None
def qval(A):
    n=A.shape[0]; M=np.eye(n)+T*A.astype(float)
    return q_min_batch(M,n_starts=40,iters=3500,seed=3)[0]
rng=np.random.default_rng(4242)
recs=[]
for trial in range(160):
    n=int(rng.integers(4,8)); p=float(rng.choice([0.2,0.3,0.4,0.5,0.6,0.7,0.8]))
    A=np.triu(rng.random((n,n))<p,1); A=A|A.T
    al=alpha_ilp(A)
    if al is None: continue
    q=qval(A)
    gap=1/al-q
    if gap < 1e-7:  # convex-QP candidate q=1/alpha
        recs.append((trial,n,int(A.sum()//2),al,q,A))
print("convex-QP candidates",len(recs),"of 160")
for r in recs[:30]: print(r[0],r[1],r[2],"alpha",r[3],"q",r[4],"gap",1/r[3]-r[4])
# search product alpha violation among convex-QP graphs (product n <= 49)
viol=0; tested=0
for ii in range(len(recs)):
    for jj in range(ii,len(recs)):
        ri,rj=recs[ii],recs[jj]
        if ri[1]*rj[1]>49: continue
        P=gl.strong_product(ri[5],rj[5]); ap=alpha_ilp(P,tl=5)
        if ap is None: continue
        tested+=1
        if ap>ri[3]*rj[3]:
            print("ALPHA SUPERMULT FOUND",ri[0],rj[0],"n",ri[1],rj[1],"alphas",ri[3],rj[3],"alpha(GH)",ap,">",ri[3]*rj[3])
            np.savez("convexqp_violation.npz",A=ri[5],B=rj[5],alphaA=ri[3],alphaB=rj[3],alphaP=ap)
            viol+=1
            if viol>=5: break
    if viol>=5: break
print("tested",tested,"viol",viol)
