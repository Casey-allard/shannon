#!/usr/bin/env python3
r"""Phase23: quadratic-module SOS SDP for L_C0*(z)>=0 on P2 (dim24).
p=u+Bz; ansatz L = sigma0(z) + sum_{i=0}^{48} p_i(z) sigma_i(z), all sigma SOS
quadratic (Gram 25x25 PSD), monomial basis [1,z_0..z_23].  Builds polynomial identity
over monomials z^alpha degree<=3 (2925 constraints)."""
import itertools, json, math, sys, time
from pathlib import Path
import numpy as np
from scipy.linalg import null_space
from scipy.sparse import lil_matrix
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/"outputs"; OUT.mkdir(exist_ok=True)
P=7; U1=1/(2*math.cos(math.pi/7)); TH=7/(1+2*U1); m=TH**(-2); C0=0.40488174868787347; LN=math.log(1/U1)
M7=np.zeros((7,7))
for i in range(7): M7[i,i]=1.0; M7[i,(i+1)%7]=U1; M7[i,(i-1)%7]=U1
W=np.kron(M7,M7); W2=W*W; A1=M7-np.eye(7)
Aadj=np.kron(A1,np.ones((7,7)))+np.kron(np.ones((7,7)),A1); WA=W*Aadj
u=np.ones(49)/49.0
B=null_space(W); print('B',B.shape,flush=True)
# monomial index keys: sorted tuples of variable indices, degree<=3
keys=[()]+[(j,) for j in range(24)]+[(j,k) for j in range(24) for k in range(j,24)]+[(a,b,c) for a in range(24) for b in range(a,24) for c in range(b,24)]
kidx={k:i for i,k in enumerate(keys)}; print('monomials',len(keys),flush=True)
L=np.zeros(len(keys))
# constant and target quadratic
Tcoef=LN/m
Mmat=WA
L[0]+=1-math.log(C0)-Tcoef*float(u@Mmat@u)
g=2*Tcoef*(u@Mmat@B); 
for j in range(24): L[kidx[(j,)]]-=g[j]
Qm=Tcoef*(B.T@Mmat@B)
for j in range(24):
 L[kidx[(j,j)]]-=Qm[j,j]
 for k in range(j+1,24): L[kidx[(j,k)]]-=2*Qm[j,k]
# cubic C_num/m^2/C0
G0=W2@(u*u); G1=W2@(2*u[:,None]*B)
# G2_x = sum_y W2_xy B_y B_y^T; shape49,24,24
G2=np.einsum('xy,yi,yj->xij',W2,B,B,optimize=True)
Cconst=float(u@G0)
CL=np.einsum('x,xi->i',u,G1)+np.einsum('xi,x->i',B,G0)
CQ=np.einsum('x,xij->ij',u,G2)
CQ+=np.einsum('xi,xj->ij',B,G1)
# cubic arrays
C3=np.zeros((24,24,24))
# use formulas per x
for x in range(49):
 bx=B[x]; g2=G2[x]
 # equal
 for a in range(24): C3[a,a,a]+=bx[a]*g2[a,a]
 # pattern a,a,b / a,b,b
 for a in range(24):
  for b in range(a+1,24):
   C3[a,a,b]+=bx[b]*g2[a,a]+2*bx[a]*g2[a,b]
   C3[a,b,b]+=bx[a]*g2[b,b]+2*bx[b]*g2[a,b]
   for c in range(b+1,24):
    C3[a,b,c]+=2*(bx[a]*g2[b,c]+bx[b]*g2[a,c]+bx[c]*g2[a,b])
fac=1.0/(m*m*C0)
L[0]-=fac*Cconst
for j in range(24): L[kidx[(j,)]]-=fac*CL[j]
for j in range(24):
 L[kidx[(j,j)]]-=fac*CQ[j,j]
 for k in range(j+1,24): L[kidx[(j,k)]]-=fac*2*CQ[j,k]
for a in range(24):
 for b in range(a,24):
  for c in range(b,24): L[kidx[(a,b,c)]]-=fac*C3[a,b,c]
# verify against direct evaluation at random z
def direct(z):
 p=u+B@z; C=float(np.sum((p**2)*(p@W2.T)))/m**2; T=float(p@(WA@p))*LN/m
 return 1-math.log(C0)-C/C0-T
# evaluate coeff polynomial at z (keys tuple)
def polyval(z):
 val=L[0]
 for k,i in kidx.items():
  if not k: continue
  pr=1.0
  for j in k: pr*=z[j]
  val+=L[i]*pr
 return val
rng=np.random.default_rng(3)
for t in range(3):
 z=rng.normal(size=24)*0.05; print('poly check',polyval(z),direct(z),abs(polyval(z)-direct(z)),flush=True)
print('L coeff range',L.min(),L.max(),flush=True)
# Build sparse map from Gram variables to polynomial coeffs.
# Blocks b=0..49: b=0 multiplier 1; b>=1 multiplier p_{b-1}(z)=u_i+B_i.z.
nvar=50*25*26//2
A=lil_matrix((len(keys),nvar),dtype=np.float64)
def add_term(col,key,val):
 if val!=0: A[kidx[key],col]+=val
col=0
for b in range(50):
 mult=[((),1.0)] if b==0 else [((),float(u[b-1]))]+[((j,),float(B[b-1,j])) for j in range(24) if B[b-1,j]!=0]
 for a in range(25):
  ka=() if a==0 else (a-1,)
  for c in range(a,25):
   kc=() if c==0 else (c-1,)
   prod=tuple(sorted(ka+kc)); coef=1.0 if a==c else 2.0
   for mk,mv in mult:
    key=tuple(sorted(prod+mk))
    if len(key)<=3: add_term(col,key,coef*mv)
   col+=1
assert col==nvar
print('A nnz',A.nnz,'shape',A.shape,flush=True)
A=A.tocsr()
# save L,A for optional later
np.save(OUT/'Lcoeff.npy',L); from scipy.sparse import save_npz; save_npz(OUT/'A_sos.npz',A)
# build cvxpy SDP
import cvxpy as cp
X=cp.Variable(nvar); # careful: using vector variable then constraints? Build PSD blocks via separate variables easier
# Rebuild mapping: block b uses vars index offset; create G_b symmetric 25x25 PSD and concatenate upper-tri entries in same order.
offset=0; blocks=[]; entries=[]
for b in range(50):
 G=cp.Variable((25,25),symmetric=True); blocks.append(G)
 idxs=[]
 for a in range(25):
  for c in range(a,25):
   entries.append(G[a,c]); idxs.append(offset); offset+=1
# entries list corresponds column order
Acsr=A.tocsc()
# Build cvxpy equality expressions rows only for nonzero rows? all 2925 rows with some zero coeff likely; create all.
constraints=[]
# To speed, compute row mat; sum entries[col]*coeff; cvxpy expression using data arrays
rows=Acsr.tocsr()
for r in range(rows.shape[0]):
 s=rows.indptr[r]; e=rows.indptr[r+1]
 if s==e: continue
 expr=0
 for pos in range(s,e): expr=expr+rows.data[pos]*entries[rows.indices[pos]]
 constraints.append(expr==L[r])
print('constraints',len(constraints),'blocks',len(blocks),flush=True)
prob=cp.Problem(cp.Minimize(0),constraints+[G>>0 for G in blocks])
out={'P2_face_dim':24,'p_vars':49,'sos_blocks':50,'block_size':25,'gram_variables':nvar,'poly_constraints':int(rows.shape[0]),'A_nnz':int(A.nnz),
     'ansatz':'L=sigma0+sum_{i=0}^{48} p_i sigma_i; sigma SOS quadratic in z (basin 25 monomials [1,z]); quadratic module level1',
     'L_coeff_range':[float(L.min()),float(L.max())],'L_const':float(L[0])}
for solver in ['CLARABEL','SCS']:
 try:
  t0=time.time(); val=prob.solve(solver=solver)
  rec={'solver':solver,'status':str(prob.status),'value':None if val is None else float(val),'seconds':round(time.time()-t0,1)}
  if prob.status in ('optimal','optimal_inaccurate'):
   eigmin=1e9; maxres=0
   for b,G in enumerate(blocks):
    Gv=np.array(G.value); ev=np.linalg.eigvalsh((Gv+Gv.T)/2); eigmin=min(eigmin,float(ev.min()))
   rec['min_eig_blocks']=float(eigmin); rec['max_abs_gram']=float(max(np.max(np.abs(G.value)) for G in blocks))
   np.savez(OUT/f'sos_grams_{solver}.npz',**{f'G{b}':np.array(G.value) for b,G in enumerate(blocks)})
  out['solver_'+solver]=rec; print('solver',rec,flush=True)
 except Exception as exc:
  out['solver_'+solver]={'error':repr(exc)}; print('err',solver,repr(exc),flush=True)
with open(OUT/'01_sos_p2.json','w') as f: json.dump(out,f,indent=2)
print('DONE')
