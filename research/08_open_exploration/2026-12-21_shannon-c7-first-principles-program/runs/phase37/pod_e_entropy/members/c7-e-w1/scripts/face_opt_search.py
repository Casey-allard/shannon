#!/usr/bin/env python3
"""Phase-6: optimize/search TRMI ratio over the s=u1 face M_n=ker R_n cap Delta.
n=2: SLSQP in face coordinates; n=3: line/perturbation/convex-combination searches."""
import sys, os, json, math, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from scipy.optimize import minimize, linprog
from entropy_lib import tensor_W, features, OUT, U1, THETA

def ratio_p(p,n):
    p=np.maximum(np.asarray(p,float),0); p=p/p.sum(); f=features(p,U1,n)
    return f['Delta']/(f['Iq']/n), f, p

def build_face(n):
    N=7**n; W=tensor_W(U1,n); R=W-(THETA**(-n))*np.ones((N,N))
    ev,evec=np.linalg.eigh(R); ker=[evec[:,i] for i in range(N) if abs(ev[i])<1e-8]
    one=np.ones(N)/math.sqrt(N); B=[]
    for v in ker:
        v=v-one*(one@v)
        for b in B: v=v-b*(b@v)
        nv=np.linalg.norm(v)
        if nv>1e-7: B.append(v/nv)
    B=np.array(B).T; p0=np.ones(N)/N
    return N,R,B,p0

out={}
rng=np.random.default_rng(2026)
# n=2 SLSQP
N2,R2,B2,p02=build_face(2)
J2=json.loads((OUT/'n2_minimizers.json').read_text()); p2=np.array([o for o in J2 if abs(o['s']-U1)<1e-12][0]['p'])
den=5-U1-U1*U1; pb=np.zeros(7); pb[0]=1/den; pb[1]=(1-U1)/den; pb[2]=(1-U1)/den; pb[3]=1/den; pb[5]=(1+U1-U1*U1)/den
p1=np.roll(pb,1); p11=np.kron(p1,p1)
starts=[('p2_mix',.99*p2+.01*p02),('p2',p2),('p1p1',p11),('uniform',p02)]
for _ in range(5):
    y=rng.standard_normal(B2.shape[1]); y*=rng.random()*0.01/max(np.linalg.norm(y),1e-12); pv=p02+B2@y
    if pv.min()>=0: starts.append(('randfeas',pv))
res2=[]; best2=None
def y_of(p): return B2.T@(np.asarray(p,float)-p02)
for nm,pstart in starts:
    y0=y_of(pstart)
    # objective with p clipped positive for safety
    def obj(y):
        p=p02+B2@y
        if p.min()<-1e-9: return 1e6+1e6*float(-p.min())
        p=np.maximum(p,0); p=p/p.sum(); r,_,_=ratio_p(p,2); return r
    cons=[{'type':'ineq','fun':lambda y: p02+B2@y, 'jac':lambda y: B2}]
    try:
        res=minimize(obj,y0,method='SLSQP',constraints=cons,options={'maxiter':300,'ftol':1e-11,'disp':False})
    except Exception as e:
        continue
    p=p02+B2@res.x
    if p.min()<-1e-7: continue
    p=np.maximum(p,0); p=p/p.sum(); r,f,_=ratio_p(p,2)
    facer=float(np.max(np.abs(R2@p))); rec=dict(start=nm,ratio=float(r),H=f['H'],Delta=f['Delta'],Iq=f['Iq'],min_p=float(p.min()),face_res=facer,success=bool(res.success),fun=float(res.fun))
    res2.append(rec)
    if best2 is None or r<best2['ratio']: best2=rec
out['n2_SLSQP']=dict(best=best2,rows=res2)
print('n2 SLSQP best:',best2)
# n=3 face
N3,R3,B3,p03=build_face(3)
p3=np.kron(p1,p2)
# known vertices
verts=[p3,np.kron(p2,p1),np.kron(p1,np.kron(p1,p1)),p03]
# random LP vertices for n3 (few)
for t in range(8):
    c=rng.standard_normal(N3)
    res=linprog(B3.T@c,A_ub=-B3,b_ub=p03,bounds=[(None,None)]*B3.shape[1],method='highs')
    if res.success:
        pv=np.maximum(p03+B3@res.x,0); pv/=pv.sum(); verts.append(pv)
# evaluate known/random vertices
vrows=[]
for i,pv in enumerate(verts):
    r,f,_=ratio_p(pv,3); vrows.append(dict(idx=i,ratio=float(r),Delta=f['Delta'],H=f['H'],supp=int((pv>1e-10).sum()),face_res=float(np.max(np.abs(R3@pv)))))
# line searches from p3 to each other vertex/rand
line_best=None; line_rows=[]
for i,pv in enumerate(verts[1:]):
    for t in np.linspace(0,1,41):
        pm=(1-t)*p3+t*pv
        r,f,_=ratio_p(pm,3)
        if line_best is None or r<line_best['ratio']: line_best=dict(ratio=float(r),t=float(t),other_idx=i+1,Delta=f['Delta'],H=f['H'])
    line_rows.append(dict(i=i+1,min_ratio=float(min(ratio_p((1-t)*p3+t*pv,3)[0] for t in np.linspace(0,1,41)))))
# random convex combinations of verts
mix_min=None
for _ in range(200):
    w=rng.dirichlet(np.ones(len(verts))*.5); pm=w@np.array(verts)
    r,f,_=ratio_p(pm,3)
    if mix_min is None or r<mix_min['ratio']: mix_min=dict(ratio=float(r),Delta=f['Delta'],H=f['H'])
# kernel-direction perturbations of p3: d in span(B3), p=p3+eps*d, ensure >=0
pert_min=None
for _ in range(100):
    y=rng.standard_normal(B3.shape[1]); d=B3@y
    # max eps keeping p3+eps*d >=0
    neg=d<0; epsmax=np.min(-p3[neg]/d[neg]) if np.any(neg) else 1.0
    for frac in [0.001,0.01,0.05,0.2,0.5,0.9]:
        eps=frac*epsmax; pm=p3+eps*d
        if pm.min()<-1e-12: continue
        r,f,_=ratio_p(pm,3)
        if pert_min is None or r<pert_min['ratio']: pert_min=dict(ratio=float(r),frac=float(frac),eps=float(eps),Delta=f['Delta'],H=f['H'])
out['n3_face']=dict(vertices=vrows,best_vertex=min(vrows,key=lambda r:r['ratio']),line_best=line_best,line_rows=line_rows,mix_min=mix_min,pert_min=pert_min)
print('n3 vertices:',[(round(r['ratio'],6),r['supp']) for r in vrows[:4]])
print('n3 line_best:',line_best,'mix_min:',mix_min,'pert_min:',pert_min)
(OUT/'face_opt_search.json').write_text(json.dumps(out,indent=1)+'\n')
print('wrote',OUT/'face_opt_search.json')
