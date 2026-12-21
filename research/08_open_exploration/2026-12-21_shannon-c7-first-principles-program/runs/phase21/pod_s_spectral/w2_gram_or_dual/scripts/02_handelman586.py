#!/usr/bin/env python3
r"""Full 586-orbit degree<=3 Handelman evaluation LP on sampled P3 points (w4 orbit data read-only).
Solve M c = q, c>=0; if infeasible extract Farkas y for the sampled system."""
import base64,gzip,itertools,json,math,time,sys
from pathlib import Path
import numpy as np
from scipy.linalg import null_space
from scipy.optimize import linprog
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/"outputs"; W4=HERE.parents[1]/"w4_orbit_assembly/outputs"
P=7; N=343; U1=1/(2*math.cos(math.pi/7)); TH=7/(1+2*U1); M=TH**(-3); LN=math.log(1/U1); C0=0.40488174868787347
# load w4 orbits
meta=json.loads((W4/'orbits_degree0123_reps_sizes.json').read_text())
with gzip.open(W4/'orbits_degree0123_members.json.gz','rt') as f: mem=json.load(f)
idx={}; oid={}; gid=0
for d in range(4):
    lengths=mem['degrees'][str(d)]['lengths']; arr=np.frombuffer(base64.b64decode(mem['degrees'][str(d)]['b64']),dtype='<u4')
    oids=np.repeat(np.arange(gid,gid+len(lengths),dtype=np.int64),lengths); oid[d]=oids
    if d==3:
        a=arr//(N*N); rem=arr%(N*N); b=rem//N; c=rem%N; idx[d]=(a.astype(np.uint16),b.astype(np.uint16),c.astype(np.uint16))
    elif d==2:
        a=arr//N;b=arr%N; idx[d]=(a.astype(np.uint16),b.astype(np.uint16))
    gid+=len(lengths)
assert gid==586
# W and nullspace
M7=np.zeros((7,7))
for i in range(7): M7[i,i]=1; M7[i,(i+1)%7]=U1; M7[i,(i-1)%7]=U1
W=np.kron(np.kron(M7,M7),M7); W2=W*W
# Aadj count adjacent coordinates
A1=M7-np.eye(7); A3=np.zeros((N,N))
for coord in range(3):
    term=np.array([[1.0]])
    for j in range(3): term=np.kron(term, A1 if j==coord else np.ones((7,7)))
    A3+=term
WA=W*A3
Q=null_space(W); print('Q',Q.shape,flush=True)
rng=np.random.default_rng(2026122101)
def make_points(m):
    u=np.ones(N)/N; pts=[]
    while len(pts)<m:
        z=rng.standard_normal(Q.shape[1]); dz=Q@z
        mn=dz.min(); target_min=1e-5 if len(pts)%3 else 1e-4
        alpha=(target_min-u[0])/mn if mn<0 else 0.05/max(dz.max(),1e-12)
        p=u+alpha*dz
        if p.min()<0: p=np.maximum(p,0); p/=p.sum()
        pts.append(p)
    return np.array(pts)
def eval_orbits(Pmat):
    m=Pmat.shape[0]; out=np.zeros((m,586))
    out[:,0]=1.0; out[:,1]=Pmat.sum(axis=1)
    a,b=idx[2]; vals2=Pmat[:,a]*Pmat[:,b]
    aa,bb,cc=idx[3]
    for r in range(m):
        out[r,2:22]=np.bincount(oid[2]-2,weights=vals2[r],minlength=20)
        vals=Pmat[r,aa]*Pmat[r,bb]; vals*=Pmat[r,cc]
        out[r,22:]=np.bincount(oid[3]-22,weights=vals,minlength=564)
    return out
def Lvals(Pmat):
    Cfull=np.sum((Pmat**2)*(Pmat@W2.T),axis=1)/M**2
    target=(Pmat@WA.T*Pmat).sum(axis=1)*LN/M
    return 1-math.log(C0)-Cfull/C0-target
m=140; t0=time.time(); pts=make_points(m); print('points',len(pts),'t',round(time.time()-t0,1),flush=True)
A=eval_orbits(Pmat=None) if False else eval_orbits(pts); print('A',A.shape,'eval t',round(time.time()-t0,1),flush=True)
q=Lvals(pts); out={'C0':C0,'degree':3,'num_orbit_variables':586,'num_samples':m,'A_shape':list(A.shape),'q_range':[float(q.min()),float(q.max())],'eval_seconds':round(time.time()-t0,1)}
np.save(OUT/'handel586_A140.npy',A); np.save(OUT/'handel586_q140.npy',q)
sv=np.linalg.svd(A,compute_uv=False); out['rank_A_1e-9']=int(np.sum(sv>sv[0]*1e-9)); out['sv_min']=float(sv[-1]); out['sv_max']=float(sv[0])
res=linprog(np.zeros(586),A_eq=A,b_eq=q,bounds=[(0,None)]*586,method='highs')
out['primal_status']=str(res.status); out['primal_success']=bool(res.success); out['primal_message']=str(res.message)
print('LP',res.status,res.success,res.message,'rank',out['rank_A_1e-9'],flush=True)
if res.success:
    c=res.x; out['coeff_min']=float(c.min()); out['coeff_max']=float(c.max()); out['n_positive']=int((c>1e-9).sum()); np.save(OUT/'handel586_c.npy',c)
    # validate on fresh 40 points
    tv=time.time(); vp=make_points(40); Av=eval_orbits(vp); qv=Lvals(vp); resid=Av@c-qv
    out['validation_40']={'max_abs_resid':float(np.max(np.abs(resid))),'rms':float(np.sqrt(np.mean(resid**2))),'seconds':round(time.time()-tv,1)}
    print('validation',out['validation_40'],flush=True)
else:
    # Farkas: y with A^T y >=0, q.y <0 ; normalize |y|<=1
    rf=linprog(q,A_ub=-A.T,b_ub=np.zeros(586),bounds=[(-1,1)]*m,method='highs')
    out['farkas']={'status':str(rf.status),'success':bool(rf.success),'q_dot_y':None if not rf.success else float(q@rf.x),'min_ATy':None if not rf.success else float(np.min(A.T@rf.x)),'y':None if not rf.success else [float(z) for z in rf.x]}
    print('farkas',out['farkas']['status'],out['farkas'].get('q_dot_y'),out['farkas'].get('min_ATy'),flush=True)
out['seconds_total']=round(time.time()-t0,1)
with open(OUT/'02_handelman586.json','w') as f: json.dump(out,f,indent=2)
print('DONE',out['seconds_total'],flush=True)
