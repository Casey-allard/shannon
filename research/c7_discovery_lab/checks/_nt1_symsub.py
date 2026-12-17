
import itertools, numpy as np, math
from fractions import Fraction
from scipy.optimize import linprog
import sympy as sp

# ---- setup Galois-symmetric M=11 Delsarte LP in K-coefficients (24 vars) ----
Mval=11.0
V=[(i,j) for i in range(7) for j in range(7)]
z=np.exp(2j*np.pi/7); zeta=np.exp(2j*np.pi/7)
D=[tuple(k%7 for k in d) for d in itertools.product([-1,0,1],repeat=2) if d!=(0,0)]
seen=set(); reps=[]
for xi in V:
    if xi==(0,0) or xi in seen: continue
    orb={tuple((k*a)%7 for a in xi) for k in range(1,7)}; seen|=orb; reps.append(xi)
cls={}; kk={}
for i,r in enumerate(reps):
    for k in range(1,7):
        key=((k*r[0])%7,(k*r[1])%7); cls[key]=i; kk[key]=k
tj=np.array([2*math.cos(2*math.pi*j/7) for j in (1,2,3)])
E=np.array([[1,t,t*t] for t in tj])
def alpha_all(c):
    al=np.zeros(49)
    for vi,xi in enumerate(V):
        if xi==(0,0): al[vi]=Mval*Mval; continue
        i=cls[xi]; k=kk[xi]; e=min(k,7-k)-1
        al[vi]=E[e]@c[i]
    return al
F=np.array([[zeta**(-(xi[0]*d[0]+xi[1]*d[1])) for xi in V] for d in V])
L=np.zeros((49,24))
for i in range(8):
    for j in range(3):
        cc=np.zeros((8,3)); cc[i,j]=1; L[:,i*3+j]=alpha_all(cc)
A=(F@L).real/(49*Mval)   # 49 x 24: a_d from c vars
eqrows=[A[0].copy()]; eqval=[1.0]
for d in D: eqrows.append(A[V.index(d)].copy()); eqval.append(0.0)
eqrows=np.array(eqrows); eqval=np.array(eqval)
B=[]; b=[]
for i in range(8):
    for e in range(3):
        row=np.zeros(24); row[3*i:3*i+3]=E[e]; B.append(-row); b.append(0.)
        B.append(row); b.append(Mval*Mval)
for d in range(49): B.append(-A[d]); b.append(0.)
B=np.array(B); b=np.array(b)


# ---------- fully symmetric (rational-valued alpha) subspace ----------
sub=[3*i for i in range(8)]
A_sub=A[:,sub]
eqs=np.vstack([A_sub[0], A_sub[[V.index(d) for d in D]]])
bqs=np.r_[1.0, np.zeros(len(D))]
Bsub=[]
for i in range(8):
    row=np.zeros(8); row[i]=-1; Bsub.append(row); 
Bsub=np.array(Bsub); bsub=np.zeros(8)
# add a_d >=0 rows
Bsub=np.vstack([Bsub, -A_sub])
bsub=np.r_[bsub, np.zeros(49)]
# also upper bound on alpha: 0<=alpha<=121: alpha_i = E[c_i] -> if c_i=(r_i,0,0): alpha=r_i
for i in range(8):
    row=np.zeros(8); row[i]=1
    Bsub=np.vstack([Bsub,row]); bsub=np.r_[bsub, Mval*Mval]
res=linprog(np.zeros(8),A_ub=Bsub,b_ub=bsub,A_eq=eqs,b_eq=bqs,bounds=[(None,None)]*8,method='highs')
print('fully symmetric M=11 LP feasible?',res.success,res.message[:80])
if res.success:
    r=res.x; print('r=',np.round(r,4))
    print('sum',r.sum())
    pts=[]
    rrng=np.random.default_rng(7)
    for it in range(200):
        o=rrng.normal(size=8)
        z=linprog(-o,A_ub=Bsub,b_ub=bsub,A_eq=eqs,b_eq=bqs,bounds=[(None,None)]*8,method='highs')
        if z.success: pts.append(z.x)
    PP=np.array(pts); print('symmetric samples',len(PP),'rank',np.linalg.matrix_rank(PP-PP.mean(0),tol=1e-6))
    print('r range',PP.min(0).round(4),PP.max(0).round(4))
    print('sample r',np.round(PP[0],4))
