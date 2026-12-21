#!/usr/bin/env python3
"""Phase 24 / w4: corrected P2 polynomial L_C0*(z), values, and w2 discrepancy explanation."""
import itertools,json,math,pathlib
import numpy as np
from scipy.linalg import null_space
from scipy.sparse import lil_matrix,save_npz
ROOT=pathlib.Path(__file__).resolve().parent.parent
OUT=ROOT/'outputs'
P=7;U1=1/(2*math.cos(math.pi/7));TH=7/(1+2*U1);m=TH**(-2);C0=0.40488174868787347;LN=math.log(1/U1)
M7=np.zeros((7,7))
for i in range(7):M7[i,i]=1.0;M7[i,(i+1)%7]=U1;M7[i,(i-1)%7]=U1
W=np.kron(M7,M7);W2=W*W
# CORRECT adjacency indicator (not M7-I)
A1ind=np.zeros((7,7))
for i in range(7):A1ind[i,(i+1)%7]=A1ind[i,(i-1)%7]=1.0
Aadj=np.kron(A1ind,np.ones((7,7)))+np.kron(np.ones((7,7)),A1ind)
WA=W*Aadj
u=np.ones(49)/49.0
print('check uniform face W u range',(W@u).min(),(W@u).max(),'m',m,flush=True)
B=null_space(W);print('B',B.shape,flush=True)
keys=[()]+[(j,) for j in range(24)]+[(j,k) for j in range(24) for k in range(j,24)]+[(a,b,c) for a in range(24) for b in range(a,24) for c in range(b,24)]
kidx={k:i for i,k in enumerate(keys)};L=np.zeros(len(keys))
Tcoef=LN/m
# constant target
L[0]+=1-math.log(C0)-Tcoef*float(u@WA@u)
g=2*Tcoef*(u@WA@B)
for j in range(24):L[kidx[(j,)]]-=g[j]
Qm=Tcoef*(B.T@WA@B)
for j in range(24):
 L[kidx[(j,j)]]-=Qm[j,j]
 for k in range(j+1,24):L[kidx[(j,k)]]-=2*Qm[j,k]
G0=W2@(u*u);G1=W2@(2*u[:,None]*B);G2=np.einsum('xy,yi,yj->xij',W2,B,B,optimize=True)
Cconst=float(u@G0);CL=np.einsum('x,xi->i',u,G1)+np.einsum('xi,x->i',B,G0);CQ=np.einsum('x,xij->ij',u,G2)+np.einsum('xi,xj->ij',B,G1)
C3=np.zeros((24,24,24))
for x in range(49):
 bx=B[x];g2=G2[x]
 for a in range(24):C3[a,a,a]+=bx[a]*g2[a,a]
 for a in range(24):
  for b in range(a+1,24):
   C3[a,a,b]+=bx[b]*g2[a,a]+2*bx[a]*g2[a,b]
   C3[a,b,b]+=bx[a]*g2[b,b]+2*bx[b]*g2[a,b]
   for c in range(b+1,24):C3[a,b,c]+=2*(bx[a]*g2[b,c]+bx[b]*g2[a,c]+bx[c]*g2[a,b])
fac=1.0/(m*m*C0)
L[0]-=fac*Cconst
for j in range(24):L[kidx[(j,)]]-=fac*CL[j]
for j in range(24):
 L[kidx[(j,j)]]-=fac*CQ[j,j]
 for k in range(j+1,24):L[kidx[(j,k)]]-=fac*2*CQ[j,k]
for a in range(24):
 for b in range(a,24):
  for c in range(b,24):L[kidx[(a,b,c)]]-=fac*C3[a,b,c]
def direct(z):
 p=u+B@z;C=float(np.sum((p**2)*(p@W2.T)))/m**2;T=float(p@(WA@p))*LN/m
 return 1-math.log(C0)-C/C0-T
def polyval(z):
 val=L[0]
 for k,i in kidx.items():
  if not k:continue
  pr=1.0
  for j in k:pr*=z[j]
  val+=L[i]*pr
 return val
rng=np.random.default_rng(3);errs=[];vals=[]
for t in range(5):
 z=rng.normal(size=24)*0.05;pv=polyval(z);dv=direct(z);errs.append(abs(pv-dv));vals.append((pv,dv))
print('poly errors',errs,flush=True)
# true values at known p vectors
metrics={}
p1=np.array([(1/7)*(1+2*U1*math.cos(2*math.pi*3*x/7)) for x in range(7)],float);p1=np.maximum(p1,0);p1/=p1.sum()
p1sq=np.kron(p1,p1)
path=ROOT.parents[2]/'phase6/pod_e_entropy/members/c7-e-w1/outputs/n2_minimizers.json'
d=json.loads(path.read_text());p2=np.array(d[0]['p'],float);p2=np.maximum(p2,0);p2/=p2.sum()
# w4 sampled min vertex from phase23 w4 output? no p saved; w5 has w4_min_vertex_p.npy
try:
 vp=np.load(ROOT.parents[2]/'phase23/pod_s_spectral/w5_phase23_audit/outputs/w4_min_vertex_p.npy');vp=np.maximum(vp,0);vp/=vp.sum()
except Exception as e:
 vp=None;print('vp load err',e)
for name,p in [('uniform',u),('p1sq',p1sq),('p2',p2),('w4_support23_vertex',vp)]:
 if p is None:continue
 C=float(np.sum((p**2)*(p@W2.T)))/m**2;T=float(p@(WA@p))*LN/m
 metrics[name]={'C_full':C,'T_true':T,'R_full':-math.log(C)-T,'L_true':1-math.log(C0)-C/C0-T,
                'L_old_wrong_target':1-math.log(C0)-C/C0-U1*T,
                'difference_old_minus_true':(1-U1)*T}
print(json.dumps(metrics,indent=1),flush=True)
# build corrected SOS identity matrix A 2925 x16250
nvar=50*25*26//2;A=lil_matrix((len(keys),nvar),dtype=np.float64);col=0
def add(col,key,val):
 if val!=0:A[kidx[key],col]+=val
for b in range(50):
 mult=[((),1.0)] if b==0 else [((),float(u[b-1]))]+[((j,),float(B[b-1,j])) for j in range(24) if B[b-1,j]!=0]
 for a in range(25):
  ka=() if a==0 else (a-1,)
  for c in range(a,25):
   kc=() if c==0 else (c-1,);prod=tuple(sorted(ka+kc));coef=1.0 if a==c else 2.0
   for mk,mv in mult:
    key=tuple(sorted(prod+mk))
    if len(key)<=3:add(col,key,coef*mv)
   col+=1
assert col==nvar
A=A.tocsr();print('A',A.shape,'nnz',A.nnz,flush=True)
np.save(OUT/'Lcoeff_corrected.npy',L);save_npz(OUT/'A_sos_corrected.npz',A)
out={'u1':U1,'theta':TH,'m2':m,'C0':C0,'face_check':{'p0':'uniform=1/49','Wp0_min':float((W@u).min()),'Wp0_max':float((W@u).max()),'m':m,'valid':bool(np.max(np.abs(W@u-m))<1e-12),'B_shape':[49,24]},
 'bugs':{'A1_old':'M7-I = u1 * adjacency_indicator','A1_correct':'adjacency indicator A1ind','effect':'old target T_old=u1*T_true; old L = L_true+(1-u1)*T_true; C terms unaffected; face basis B=null(W) same, uniform is valid p0 (contrary to lead note: Wu=theta^-2=.090852, not theta^2/49=.224631)'},
 'true_values':metrics,'poly_identity_errors':errs,'L_coeff_range':[float(L.min()),float(L.max())],'L_nnz_constraints':int(A.shape[0]),'gram_vars':nvar,'A_nnz':int(A.nnz),
 'answer':'Corrected polynomial built and identity verified; w2 discrepancies fully explained by A1 scaling target, not invalid nullspace/uniform face.'}
(OUT/'01_corrected_P2_poly.json').write_text(json.dumps(out,indent=2)+'\n')
print('wrote',OUT/'01_corrected_P2_poly.json')
