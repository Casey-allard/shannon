"""01_corrected_sos_p2.py -- TRUE P2 quadratic-module SOS SDP for L_C0*>=0.
Fixes: (i) target uses adjacency indicator A1_ind=(M7-I)/U1 (or Tcoef/(U1));
(ii) p0=uniform1/49 satisfies W p0=theta^-2 1 (verified), B=nullspace(W) dim24.
Ansatz L(z)=sigma0 + sum_i p_i sigma_i, sigma_i=m^T G_i m, G_i PSD 25x25,
m=[1,z0..z23]; 50 blocks,16250 Gram vars,2925 polynomial identity equations.
Runs CLARABEL then SCS. Saves status/objective/Gram matrices/min eig/residual.
"""
import itertools,json,math,sys,time,os
from pathlib import Path
import numpy as np
from scipy.linalg import null_space
from scipy.sparse import lil_matrix,save_npz
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/"outputs"; OUT.mkdir(exist_ok=True)
P=7; U1=1/(2*math.cos(math.pi/7)); TH=7/(1+2*U1); m=TH**(-2); C0=0.404881748688; LN=math.log(1/U1)
M7=np.zeros((7,7))
for i in range(7): M7[i,i]=1.0; M7[i,(i+1)%7]=U1; M7[i,(i-1)%7]=U1
W=np.kron(M7,M7); V=W*W
# fixed bug (i): adjacency indicator A1_ind=A1/U1
A1_ind=(M7-np.eye(7))/U1
Aadj=np.kron(A1_ind,np.ones((7,7)))+np.kron(np.ones((7,7)),A1_ind)
WA=W*Aadj  # W*(adjacency count a(x,y))
u=np.ones(49)/49.0
# fixed bug(ii)/validate true face: uniform solves W u=m1; B=nullspace(W)
p0=u
face_res=float(np.max(np.abs(W@p0-m)))
zsum=float(np.max(np.abs(np.ones(49)@null_space(W)))) if False else None
B=null_space(W); print('W p0-m1 residual',face_res,'B',B.shape,'sum B col max',float(np.max(np.abs(B.sum(axis=0)))),flush=True)
assert face_res<1e-12
keys=[()]+[(j,) for j in range(24)]+[(j,k) for j in range(24) for k in range(j,24)]+[(a,b,c) for a in range(24) for b in range(a,24) for c in range(b,24)]
kidx={k:i for i,k in enumerate(keys)}; print('monomials',len(keys),flush=True)
L=np.zeros(len(keys))
# target with corrected Tcoef: TA=WA (indicator), Tcoef=LN/m
Tcoef=LN/m; Mmat=WA
L[0]+=1-math.log(C0)-Tcoef*float(u@Mmat@u)
g=2*Tcoef*(u@Mmat@B)
for j in range(24): L[kidx[(j,)]]-=g[j]
Qm=Tcoef*(B.T@Mmat@B)
for j in range(24):
 L[kidx[(j,j)]]-=Qm[j,j]
 for k in range(j+1,24): L[kidx[(j,k)]]-=2*Qm[j,k]
# cubic C_full / (m^2 C0) using V=W*W
G0=V@(u*u); G1=V@(2*u[:,None]*B); G2=np.einsum('xy,yi,yj->xij',V,B,B,optimize=True)
Cconst=float(u@G0); CL=np.einsum('x,xi->i',u,G1)+np.einsum('xi,x->i',B,G0)
CQ=np.einsum('x,xij->ij',u,G2)+np.einsum('xi,xj->ij',B,G1)
C3=np.zeros((24,24,24))
for x in range(49):
 bx=B[x]; g2=G2[x]
 for a in range(24): C3[a,a,a]+=bx[a]*g2[a,a]
 for a in range(24):
  for b in range(a+1,24):
   C3[a,a,b]+=bx[b]*g2[a,a]+2*bx[a]*g2[a,b]
   C3[a,b,b]+=bx[a]*g2[b,b]+2*bx[b]*g2[a,b]
   for c in range(b+1,24): C3[a,b,c]+=2*(bx[a]*g2[b,c]+bx[b]*g2[a,c]+bx[c]*g2[a,b])
fac=1.0/(m*m*C0)
L[0]-=fac*Cconst
for j in range(24): L[kidx[(j,)]]-=fac*CL[j]
for j in range(24):
 L[kidx[(j,j)]]-=fac*CQ[j,j]
 for k in range(j+1,24): L[kidx[(j,k)]]-=fac*2*CQ[j,k]
for a in range(24):
 for b in range(a,24):
  for c in range(b,24): L[kidx[(a,b,c)]]-=fac*C3[a,b,c]
# direct evaluation true L
def direct(z):
 p=u+B@z; C=float(np.sum((p**2)*(p@V.T)))/(m*m); T=float(p@(WA@p))*LN/m
 return 1-math.log(C0)-C/C0-T
def polyval(z):
 val=L[0]
 for k,i in kidx.items():
  if not k: continue
  pr=1.0
  for j in k: pr*=z[j]
  val+=L[i]*pr
 return val
rng=np.random.default_rng(3); checks=[]
for t in range(5):
 z=rng.normal(size=24)*0.05; checks.append(abs(polyval(z)-direct(z)))
print('poly check max',max(checks),'L coeff range',L.min(),L.max(),'L0',L[0],flush=True)
# validate true P2 values
u1=U1; den=5-u1-u1*u1; a=1/den;b=(1-u1)/den;c=(1+u1-u1*u1)/den; p1=np.zeros(7);p1[[0,1,2,3,5]]=[a,b,b,a,c]
p1sq=np.kron(p1,p1)
print('L uniform2 direct',direct(np.zeros(24)),'expected .959181065',flush=True)
# build A sparse (same order as w2)
nvar=50*25*26//2; A=lil_matrix((len(keys),nvar),dtype=np.float64); col=0
for blk in range(50):
 mult=[((),1.0)] if blk==0 else [((),float(u[blk-1]))]+[((j,),float(B[blk-1,j])) for j in range(24) if B[blk-1,j]!=0]
 for r in range(25):
  kr=() if r==0 else (r-1,)
  for c2 in range(r,25):
   kc=() if c2==0 else (c2-1,); prod=tuple(sorted(kr+kc)); coef=1.0 if r==c2 else 2.0
   for mk,mv in mult:
    key=tuple(sorted(prod+mk))
    if len(key)<=3: A[kidx[key],col]+=coef*mv
   col+=1
assert col==nvar
A=A.tocsr(); save_npz(OUT/'A_sos_trueP2.npz',A); np.save(OUT/'Lcoeff_trueP2.npy',L)
out={'P2_face_dim':24,'p_vars':49,'p0':'uniform 1/49 (verified W p0=m1)','face_residual':face_res,'sos_blocks':50,'block_size':25,'gram_variables':nvar,'poly_constraints':int(len(keys)),'A_nnz':int(A.nnz),'ansatz':'L=sigma0+sum_i p_i sigma_i; sigma_i=m^T G_i m, G_i PSD 25x25, m=[1,z]; degree<=3 identity','L_coeff_range':[float(L.min()),float(L.max())],'L_const':float(L[0]),'poly_direct_check_max':float(max(checks)),'true_values_to_validate':{'uniform2':0.9591810653232387,'p1sq':0.3843055793624143,'p2':0.16168445631181136,'w4_support23_vertex':0.159996678354}}
# cvxpy
import cvxpy as cp
tri=np.triu_indices(25)
Gs=[cp.Variable((25,25),symmetric=True) for _ in range(50)]
xvec=cp.hstack([G[tri] for G in Gs])
constraints=[A@xvec==L]+[G>>0 for G in Gs]
prob=cp.Problem(cp.Minimize(0),constraints)
def run(solver,kwargs):
 t0=time.time()
 try:
  val=prob.solve(solver=solver,**kwargs)
  rec={'solver':solver,'status':str(prob.status),'value':None if val is None else float(val),'seconds':round(time.time()-t0,1)}
  if Gs[0].value is not None:
   Gm=[np.array(G.value) for G in Gs]; rec['min_eig_blocks']=float(min(np.linalg.eigvalsh((M+M.T)/2).min() for M in Gm)); rec['max_abs_gram']=float(max(np.max(np.abs(M)) for M in Gm)); rec['identity_residual']=float(np.max(np.abs(A@np.concatenate([M[tri] for M in Gm])-L)))
   np.savez(OUT/f'sos_grams_{solver}.npz',**{f'G{i}':Gm[i] for i in range(50)})
  return rec
 except Exception as e:
  return {'solver':solver,'error':repr(e),'seconds':round(time.time()-t0,1)}
# CLARABEL moderate then SCS
out['solver_CLARABEL']=run('CLARABEL',{'max_iter':500,'tol_gap_abs':1e-8,'tol_gap_rel':1e-8,'tol_feas':1e-8})
print('CLARABEL',out['solver_CLARABEL'],flush=True)
if out['solver_CLARABEL'].get('status') not in ('optimal','optimal_inaccurate'):
 out['solver_SCS']=run('SCS',{'eps_abs':1e-7,'eps_rel':1e-7,'max_iters':100000})
 print('SCS',out['solver_SCS'],flush=True)
with open(OUT/'01_corrected_sos_p2.json','w') as f: json.dump(out,f,indent=2)
print('DONE')
