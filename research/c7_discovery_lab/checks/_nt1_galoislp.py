
import itertools, numpy as np
from scipy.optimize import linprog
import math

Mval=11.0
V=[(i,j) for i in range(7) for j in range(7)]
z=np.exp(2j*np.pi/7)
D=[tuple(k%7 for k in d) for d in itertools.product([-1,0,1],repeat=2) if d!=(0,0)]
# projective classes under multiplication by (Z/7)^x
seen=set(); reps=[]
for xi in V:
    if xi==(0,0) or xi in seen: continue
    orb={tuple((k*a)%7 for a in xi) for k in range(1,7)}; seen|=orb; reps.append(xi)
print('reps',reps)
# map each xi to (class index, k)
cls={}; kk={}
for i,r in enumerate(reps):
    for k in range(1,7):
        key=((k*r[0])%7,(k*r[1])%7); cls[key]=i; kk[key]=k
# embeddings of K: t_j = 2 cos(2 pi j/7), j=1,2,3
tj=np.array([2*math.cos(2*math.pi*j/7) for j in (1,2,3)])
# E[j,coeff] evaluation c0+c1*t+c2*t^2
E=np.array([[1, t, t*t] for t in tj])
# for each class i and k (=> embed index e=min(k,7-k)-1), alpha value at k*rep = E[e] @ c_i
def alpha_all(c):
    # c shape (8,3) coefficients
    al=np.zeros(49,complex)
    for vi,xi in enumerate(V):
        if xi==(0,0): al[vi]=Mval*Mval; continue
        i=cls[xi]; k=kk[xi]; e=min(k,7-k)-1
        al[vi]=E[e]@c[i]
    return al
# build linear operator Aop (49,24): alpha from c; then Fourier transform to a_d
F=np.array([[z**(-(xi[0]*d[0]+xi[1]*d[1])) for xi in V] for d in V])  # d x xi
# Check alpha_all linear map: perhaps use loop to build 49x24
L=np.zeros((49,24))
for i in range(8):
    for j in range(3):
        c=np.zeros((8,3)); c[i,j]=1
        L[:,i*3+j]=alpha_all(c).real
print('rank L',np.linalg.matrix_rank(L,tol=1e-8))
# then a = F @ alpha /(49*M)
def a_from_c(cmat):
    al=alpha_all(cmat)
    return (F@al).real/(49*Mval)
# constraints as linear functions of 24 c-coeffs
A=np.array([a_from_c(np.eye(24)[i].reshape(8,3)) for i in range(24)])  # 24 x 49
# target and equalities
eqrows=[]; eqval=[]
# a0 = 1
eqrows.append(A[:,0].copy()); eqval.append(1.0)
for d in D: eqrows.append(A[:,V.index(d)].copy()); eqval.append(0.0)
eqrows=np.array(eqrows); eqval=np.array(eqval)
print('eq shape',eqrows.shape,'rank',np.linalg.matrix_rank(eqrows,tol=1e-8))
# inequality: a_d>=0 all, and alpha embeddings >=0 and <=M^2
# alpha_i embeddings positivity = E @ c_i >=0
B=[]; b=[]
for i in range(8):
    for e in range(3):
        row=np.zeros(24); row[3*i:3*i+3]=E[e]; B.append(-row); b.append(0.)
        B.append(row); b.append(Mval*Mval)
for d in range(49):
    B.append(-A[:,d]); b.append(0.)
B=np.array(B); b=np.array(b)
# feasibility LP
res=linprog(np.zeros(24), A_ub=B, b_ub=b, A_eq=eqrows, b_eq=eqval, bounds=[(None,None)]*24, method='highs')
print('M=11 Galois LP', res.status,res.message)
if res.success:
    c=res.x.reshape(8,3); print('c=',np.round(c,6)); print('alphas',np.round(E@c.T,6) if False else np.round((E@c.T).T,6))
# what is maximum M under Galois constraints? set M variable? skip
# dimension: sample random objectives if feasible
if res.success:
    pts=[]
    rng=np.random.default_rng(0)
    for it in range(100):
        obj=rng.normal(size=24)
        rr=linprog(-obj,A_ub=B,b_ub=b,A_eq=eqrows,b_eq=eqval,bounds=[(None,None)]*24,method='highs')
        if rr.success: pts.append(rr.x)
    P=np.array(pts); print('feasible points',len(P),'rank',np.linalg.matrix_rank(P-P.mean(0),tol=1e-6) if len(P) else None)
    print('c sample',np.round(P[0].reshape(8,3),6))
    print('alpha sample',np.round((E@P[0].reshape(8,3).T).T,6))
else:
    print('infeasible')