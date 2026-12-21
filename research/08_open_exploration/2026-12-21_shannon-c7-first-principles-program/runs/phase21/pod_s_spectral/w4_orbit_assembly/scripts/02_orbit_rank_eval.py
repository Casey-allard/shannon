#!/usr/bin/env python3
"""Phase 21 / w4: orbit-sum evaluator, rank on P3 face samples, unique L coefficients."""
import base64,gzip,json,itertools,math,pathlib,time
import numpy as np
from scipy.linalg import null_space
ROOT=pathlib.Path(__file__).resolve().parent.parent
OUT=ROOT/'outputs'
P=7;N=343;U1=1/(2*math.cos(math.pi/7));TH=7/(1+2*U1);M=TH**(-3);LN1U=math.log(1/U1);C0=.40488174868787347

# load orbits
meta=json.loads((OUT/'orbits_degree0123_reps_sizes.json').read_text())
with gzip.open(OUT/'orbits_degree0123_members.json.gz','rt') as f: mem=json.load(f)
# decode arrays per degree and global orbit ids
idx_arrays={}; oid_arrays={}; offs={}; orbit_ids_by_deg={}
gid=0
for d in range(4):
    lengths=mem['degrees'][str(d)]['lengths']
    arr=np.frombuffer(base64.b64decode(mem['degrees'][str(d)]['b64']),dtype='<u4')
    assert len(arr)==sum(lengths)
    oids=np.repeat(np.arange(gid,gid+len(lengths),dtype=np.int64),lengths)
    orbit_ids_by_deg[d]=oids
    if d==3:
        a=arr//(N*N); rem=arr%(N*N); b=rem//N; c=rem%N
        idx_arrays[d]=(a.astype(np.uint16),b.astype(np.uint16),c.astype(np.uint16))
    elif d==2:
        a=arr//N; b=arr%N
        idx_arrays[d]=(a.astype(np.uint16),b.astype(np.uint16))
    elif d==1:
        idx_arrays[d]=(arr.astype(np.uint16),)
    gid+=len(lengths)
print('orbits',gid,'members',len(idx_arrays[3][0])+len(idx_arrays[2][0])+len(idx_arrays[1][0]),flush=True)

def eval_orbits_samples(Pmat):
    m=Pmat.shape[0]; out=np.zeros((m,586),dtype=np.float64)
    out[:,0]=1.0
    out[:,1]=Pmat.sum(axis=1)
    # degree2
    a,b=idx_arrays[2]; vals=Pmat[:,a]*Pmat[:,b]
    for r in range(m):
        out[r,2:22]=np.bincount(orbit_ids_by_deg[2]-2,weights=vals[r],minlength=20)
    # degree3
    a,b,c=idx_arrays[3]; 
    for r in range(m):
        vals=Pmat[r,a]*Pmat[r,b]; vals*=Pmat[r,c]
        out[r,22:]=np.bincount(orbit_ids_by_deg[3]-22,weights=vals,minlength=564)
    return out

# build W3 and nullspace for face direction
W1=np.zeros((P,P));
for i in range(P): W1[i,i]=1.0;W1[i,(i+1)%P]=U1;W1[i,(i-1)%P]=U1
W=np.array([[1.0]])
for _ in range(3): W=np.kron(W,W1)
Q=null_space(W) # 343x218
u=np.ones(N)/N
rng=np.random.default_rng(20261221)
# generate 600 random positive face points: u + alpha*Qz with min>=1e-4
pts=[]
for i in range(600):
    z=rng.standard_normal(Q.shape[1]); dz=Q@z
    mn=dz.min()
    target_min=1e-5 if i%3 else 1e-4
    alpha=(target_min-u[0])/mn if mn<0 else 0.05/max(dz.max(),1e-12)
    p=u+alpha*dz
    if p.min()<0: p=np.maximum(p,0);p/=p.sum()
    pts.append(p)
Pmat=np.array(pts)
print('points min/max avg',Pmat.min(),Pmat.max(),Pmat.mean(),flush=True)
t0=time.time(); A=eval_orbits_samples(Pmat); print('eval matrix',A.shape,'time',time.time()-t0,flush=True)
# rank/singular values
# normalize columns? orbit sums scales differ; raw rank
sv=np.linalg.svd(A,compute_uv=False)
rank_tol=np.sum(sv>sv[0]*1e-10); rank_1e7=np.sum(sv>sv[0]*1e-7)
print('sv max min',sv[0],sv[-1],'rank tol1e-10',rank_tol,'1e-7',rank_1e7,flush=True)
# compute L values at points
Aadj=np.zeros((P,P));
for i in range(P): Aadj[i,(i+1)%P]=Aadj[i,(i-1)%P]=1.0
A3=np.zeros((N,N))
O7=np.ones((P,P))
for coord in range(3):
    mats=[Aadj if j==coord else O7 for j in range(3)]; term=np.array([[1.0]])
    for mat in mats: term=np.kron(term,mat)
    A3+=term
W2=W*W; WA=W*A3
C=np.einsum('rx,ry,xy->r',Pmat,Pmat,Pmat**2*0+0) if False else None
# C = m^-2 sum_x,y p_x p_y^2 W_xy^2 = m^-2 sum_y p_y^2 (W2 p)_y? W2 matrix: sum_x p_x W2_xy; so C=m^-2 sum_y p_y^2 (W2 @ p)_y
Cp=(Pmat**2)*((Pmat@W2.T))/M**2
Cfull=Cp.sum(axis=1)
T=(Pmat@WA.T*Pmat).sum(axis=1)*LN1U/M  # sum_x,y p_x WA_xy p_y
Lvals=1-math.log(C0)-Cfull/C0-T
# solve A c = Lvals
c,res,rank,sv2=np.linalg.lstsq(A,Lvals,rcond=None)
pred=A@c
print('coeff max residual',np.max(np.abs(pred-Lvals)),'normres',np.linalg.norm(pred-Lvals),'coeff range',c.min(),c.max(),'neg',np.sum(c<-1e-8),'pos',np.sum(c>1e-8),flush=True)
out={'n_points':600,'rank_1e_10':int(rank_tol),'rank_1e_7':int(rank_1e7),'sv_max':float(sv[0]),'sv_min':float(sv[-1]),
 'sv_top5':sv[:5].tolist(),'sv_small10':sv[-10:].tolist(),
 'coeff_min':float(c.min()),'coeff_max':float(c.max()),'n_positive':int(np.sum(c>1e-8)),'n_negative':int(np.sum(c<-1e-8)),'n_abs_lt1e8':int(np.sum(np.abs(c)<=1e-8)),
 'lstsq_residual_max':float(np.max(np.abs(pred-Lvals))),'C0':C0,
 'note':'586 orbit sums degree<=3 evaluated at 600 random positive affine face points (p=u+alpha Qz). Unique least-squares coefficients of L_C0 on the sampled face; numerical nonzero residual indicates either rank deficiency or ill-conditioning.'}
if rank==586:
    out['coeffs']=c.tolist()
np.save(OUT/'orbit_sample_matrix.npy',A) if False else None
(OUT/'orbit_rank_eval.json').write_text(json.dumps(out,indent=2)+'\n')
print('wrote',OUT/'orbit_rank_eval.json')
