#!/usr/bin/env python3
r"""Degree-2 Handelman orbit-sum evaluation LP (22 orbit variables) on sampled P3 points.
Farkas dual extracted for sampled infeasibility. Degree3 586-orbit LP not assembled."""
import itertools, json, math, sys
from pathlib import Path
import numpy as np
from scipy.optimize import linprog
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/"outputs"; OUT.mkdir(exist_ok=True)
C0=0.4048817487
# cyclic group Z7^3 index x0*49+x1*7+x2
coords=list(itertools.product(range(7),repeat=3)); idx={c:i for i,c in enumerate(coords)}
def addidx(x,d): return ((x[0]+d[0])%7)*49+((x[1]+d[1])%7)*7+((x[2]+d[2])%7)
# signed coordinate permutations H on F7^3
H=[]
for perm in itertools.permutations(range(3)):
    for signs in itertools.product([1,-1],repeat=3):
        H.append((perm,signs))
def applyH(d,perm,signs):
    return tuple((signs[j]*d[perm[j]])%7 for j in range(3))
# orbits of nonzero differences
seen=set(); reps=[]
for d in itertools.product(range(7),repeat=3):
    if d==(0,0,0) or d in seen: continue
    orb={applyH(d,p,s) for p,s in H}; seen|=orb; reps.append(d)
print('H order',len(H),'difference orbits',len(reps),flush=True)
assert len(reps)==19
# basis functions: 1, sum p, sum p^2, and cross for each rep d
def basis_values(p):
    p=np.asarray(p,float); M=[1.0,float(p.sum()),float(np.dot(p,p))]
    for d in reps:
        M.append(float(sum(p[i]*p[addidx(coords[i],d)] for i in range(343))))
    return np.array(M)
# load Phase19 points (values only C_full,target; need p vectors not stored!) -> regenerate candidates' p? Phase19 output only stats.
# Build a fresh sample set of P3 points: H, uniform, p1^3, random LP vertices using A from phase16; calculate L via seq_lib.
sys.path.insert(0,str(HERE.parents[3]/"phase16/pod_s_spectral/w2_n6_optim/scripts")); import seq_lib
U1=seq_lib.U1; TH=seq_lib.TH; m=TH**(-3)
M7=np.zeros((7,7))
for i in range(7): M7[i,i]=1.0; M7[i,(i+1)%7]=U1; M7[i,(i-1)%7]=U1
W=np.kron(np.kron(M7,M7),M7)
def Lval(p):
    p=np.asarray(p,float); r=seq_lib.summarize(p); mm=r['m']; K=(p[None,:]*W)/mm; Cx=np.sum(K*K,axis=1); Cf=float(p@Cx)
    target=r['target']; return 1-math.log(C0)-Cf/C0-target
Hidx=[a*49+b*7+c for a,b,c in coords if (a+2*b+3*c)%7==0]
pH=np.zeros(343); pH[Hidx]=1/49
den=5-U1-U1*U1; aa=1/den; bb=(1-U1)/den; cc=(1+U1-U1*U1)/den
p1=np.zeros(7); p1[[0,1,2,3,5]]=[aa,bb,bb,aa,cc]; p13=np.kron(np.kron(p1,p1),p1)
# build LP sample points: known + random P3 LP vertices
def build_A():
    N=343; B=[0,1,2,5,6]; freqs=[f for f in itertools.product(B,repeat=3) if any(f)]; seen=set(); pairs=[]
    for f in freqs:
        neg=tuple((-x)%7 for x in f); key=tuple(sorted([f,neg]))
        if key in seen: continue
        seen.add(key); pairs.append(f)
    rows=[[1.0]*N]
    for k in pairs:
        cr=[]; sr=[]
        for c in coords:
            ang=2*math.pi*sum(k[j]*c[j] for j in range(3))/7; cr.append(math.cos(ang)); sr.append(math.sin(ang))
        rows.append(cr); rows.append(sr)
    return np.array(rows),np.array([1.0]+[0.0]*(len(rows)-1))
A,b=build_A(); rng=np.random.default_rng(2121); pts=[pH,np.ones(343)/343,p13]
for it in range(36):
    c=rng.normal(size=343); res=linprog(-c,A_eq=A,b_eq=b,bounds=(0,None),method='highs')
    if res.success:
        p=res.x; p[p<1e-12]=0; p=p/p.sum(); pts.append(p)
Mmat=np.array([basis_values(p) for p in pts]); q=np.array([Lval(p) for p in pts])
print('samples',len(pts),'M shape',Mmat.shape,'q range',q.min(),q.max(),flush=True)
# feasibility: M c = q, c>=0
res=linprog(np.zeros(Mmat.shape[1]),A_eq=Mmat,b_eq=q,bounds=(0,None),method='highs')
print('primal degree2 sample LP',res.status,res.success,res.message,flush=True)
out={'C0':C0,'degree':2,'num_orbit_variables':int(Mmat.shape[1]),'num_samples':int(len(pts)),
     'basis':'1, sum p, sum p^2, and 17 cross-correlation orbit sums sum_x p_x p_{x+d} (d reps of signed-permutation orbits of F7^3\\{0})',
     'M_shape':list(Mmat.shape),'q_min':float(q.min()),'q_max':float(q.max()),
     'primal_status':str(res.status),'primal_success':bool(res.success),'primal_message':str(res.message)}
if not res.success:
    # Farkas: y with M^T y >=0 and q^T y <0. minimize q.y s.t. -M^T y <=0, -1<=y<=1
    rf=linprog(q,A_ub=-Mmat.T,b_ub=np.zeros(Mmat.shape[1]),bounds=[(-1,1)]*len(pts),method='highs')
    out['farkas']={'status':str(rf.status),'success':bool(rf.success),'objective_q_dot_y':None if not rf.success else float(q@rf.x),
                   'y':None if not rf.success else [float(z) for z in rf.x],
                   'min_Mt_y':None if not rf.success else float(np.min(Mmat.T@rf.x)),
                   'note':'Farkas certificate is for the degree-2 orbit-sum equality system on the sampled P3 points only; NOT a global infeasibility proof for degree3.'}
    print('Farkas',out['farkas']['status'],out['farkas'].get('objective_q_dot_y'),out['farkas'].get('min_Mt_y'),flush=True)
# also slack fit c0-: minimal uniform residual (optional)
c=np.zeros(Mmat.shape[1]+1); c[-1]=-1  # maximize t
Aeq2=np.hstack([Mmat,np.ones((len(pts),1))])
r2=linprog(c,A_eq=Aeq2,b_eq=q,bounds=[(0,None)]*Mmat.shape[1]+[(None,None)],method='highs')
out['slack_fit']={'status':str(r2.status),'success':bool(r2.success),'t':None if not r2.success else float(r2.x[-1]),'note':'M c + t = q, c>=0; t uniform offset'}
with open(OUT/'01_degree2_handelman.json','w') as f: json.dump(out,f,indent=2)
print('slack',out['slack_fit'])
