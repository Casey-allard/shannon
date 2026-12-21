#!/usr/bin/env python3
r"""Phase24: corrected P2 quadratic-module SOS SDP. Fix target A1 indicator and true face p0.
L=sigma0+sum p_i sigma_i; 50 blocks25x25; solve SCS (then optionally CLARABEL)."""
import itertools, json, math, sys, time
from pathlib import Path
import numpy as np
from scipy.linalg import null_space
from scipy.sparse import lil_matrix, csr_matrix, save_npz
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/"outputs"; OUT.mkdir(exist_ok=True)
P=7; U1=1/(2*math.cos(math.pi/7)); TH=7/(1+2*U1); m=TH**(-2); C0=0.40488174868787347; LN=math.log(1/U1)
M7=np.zeros((7,7))
for i in range(7): M7[i,i]=1.0; M7[i,(i+1)%7]=U1; M7[i,(i-1)%7]=U1
W=np.kron(M7,M7); W2=W*W
A1=(M7-np.eye(7))/U1   # adjacency indicator (0/1)
Aadj=np.kron(A1,np.ones((7,7)))+np.kron(np.ones((7,7)),A1)
WA=W*Aadj
# true p0 solving W p = m 1, sum p=1
Aug=np.vstack([W,np.ones((1,49))]); rhs=np.r_[m*np.ones(49),1.0]
p0,resid,rank,sv=np.linalg.lstsq(Aug,rhs,rcond=None)
print('p0 solve residual',np.linalg.norm(Aug@p0-rhs),'p0 range',p0.min(),p0.max(),'max |p0-u|',np.max(np.abs(p0-1/49)),flush=True)
B=null_space(W); print('B',B.shape,flush=True)
def stats(p):
    p=np.asarray(p,float); C=float(np.sum((p**2)*(p@W2.T)))/m**2; T=float(p@(WA@p))*LN/m
    return {'C_full':C,'target':T,'R_full':-math.log(C)-T,'L_C0':1-math.log(C0)-C/C0-T}
# validate true known P2 values
u=np.ones(49)/49
den=5-U1-U1*U1; aa=1/den; bb=(1-U1)/den; cc=(1+U1-U1*U1)/den
p1=np.zeros(7); p1[[0,1,2,3,5]]=[aa,bb,bb,aa,cc]; p12=np.kron(p1,p1)
d=json.load(open(HERE.parents[3]/"phase0/pod_e_entropy/members/c7-e-w1/outputs/n2_minimizers.json"))
p2=None
for row in d:
    if abs(row['s']-U1)<1e-12: p2=np.array(row['p'],float); break
known={'uniform':u,'p1^2':p12,'n2min':p2}
out={'target_fix':'A1 adjacency indicator=(M-I)/u1; Tcoef=ln(1/u1)/m; p0 solved Wp=m1,sum1; B=nullspace(W)'}
for nm,p in known.items(): out[nm]=stats(p); print(nm,out[nm],flush=True)
# L polynomial coefficients in z, p=p0+Bz
keys=[()]+[(j,) for j in range(24)]+[(j,k) for j in range(24) for k in range(j,24)]+[(a,b,c) for a in range(24) for b in range(a,24) for c in range(b,24)]
kidx={k:i for i,k in enumerate(keys)}; L=np.zeros(len(keys)); Tcoef=LN/m; Mmat=WA
L[0]+=1-math.log(C0)-Tcoef*float(p0@Mmat@p0)
g=2*Tcoef*(p0@Mmat@B)
for j in range(24): L[kidx[(j,)]]-=g[j]
Qm=Tcoef*(B.T@Mmat@B)
for j in range(24):
    L[kidx[(j,j)]]-=Qm[j,j]
    for k in range(j+1,24): L[kidx[(j,k)]]-=2*Qm[j,k]
G0=W2@(p0*p0); G1=W2@(2*p0[:,None]*B); G2=np.einsum('xy,yi,yj->xij',W2,B,B,optimize=True)
Cconst=float(p0@G0); CL=np.einsum('x,xi->i',p0,G1)+np.einsum('xi,x->i',B,G0); CQ=np.einsum('x,xij->ij',p0,G2)+np.einsum('xi,xj->ij',B,G1)
C3=np.zeros((24,24,24))
for x in range(49):
    bx=B[x]; g2=G2[x]
    for a in range(24): C3[a,a,a]+=bx[a]*g2[a,a]
    for a in range(24):
        for b in range(a+1,24):
            C3[a,a,b]+=bx[b]*g2[a,a]+2*bx[a]*g2[a,b]
            C3[a,b,b]+=bx[a]*g2[b,b]+2*bx[b]*g2[a,b]
            for c in range(b+1,24): C3[a,b,c]+=2*(bx[a]*g2[b,c]+bx[b]*g2[a,c]+bx[c]*g2[a,b])
fac=1.0/(m*m*C0); L[0]-=fac*Cconst
for j in range(24): L[kidx[(j,)]]-=fac*CL[j]
for j in range(24):
    L[kidx[(j,j)]]-=fac*CQ[j,j]
    for k in range(j+1,24): L[kidx[(j,k)]]-=fac*2*CQ[j,k]
for a in range(24):
    for b in range(a,24):
        for c in range(b,24): L[kidx[(a,b,c)]]-=fac*C3[a,b,c]
def polyval(z):
    val=L[0]
    for k,i in kidx.items():
        if not k: continue
        pr=1.0
        for j in k: pr*=z[j]
        val+=L[i]*pr
    return val
def direct(z):
    p=p0+B@z; st=stats(p); return st['L_C0']
rng=np.random.default_rng(4); diffs=[]
for _ in range(3):
    z=rng.normal(size=24)*0.03; diffs.append(abs(polyval(z)-direct(z)))
print('poly validation diffs',diffs,'L range',L.min(),L.max(),flush=True)
np.save(OUT/'Lcoeff_corrected.npy',L)
# A map (same structure as phase23)
nvar=16250; A=lil_matrix((len(keys),nvar),dtype=np.float64); col=0
for b in range(50):
    mult=[((),1.0)] if b==0 else [((),float(p0[b-1]))]+[((j,),float(B[b-1,j])) for j in range(24) if B[b-1,j]!=0]
    for a in range(25):
        ka=() if a==0 else (a-1,)
        for c in range(a,25):
            kc=() if c==0 else (c-1,); prod=tuple(sorted(ka+kc)); coef=1.0 if a==c else 2.0
            for mk,mv in mult:
                key=tuple(sorted(prod+mk))
                if len(key)<=3: A[kidx[key],col]+=coef*mv
            col+=1
assert col==nvar
A=csr_matrix(A); save_npz(OUT/'A_sos_corrected.npz',A); print('A nnz',A.nnz,flush=True)
out['sdp_sizes']={'blocks':50,'block_size':25,'gram_variables':16250,'poly_constraints':len(keys),'A_nnz':int(A.nnz),'L_coeff_range':[float(L.min()),float(L.max())],'L_const':float(L[0]),'poly_validation_maxdiff':float(max(diffs))}
with open(OUT/'01_corrected_values.json','w') as f: json.dump(out,f,indent=2)
# cvxpy SDP
import cvxpy as cp
blocks=[cp.Variable((25,25),symmetric=True) for _ in range(50)]
entries=[]; offset=0
for G in blocks:
    for a in range(25):
        for c in range(a,25): entries.append(G[a,c]); offset+=1
assert offset==nvar
rows=A.tocsr(); cons=[]
for r in range(rows.shape[0]):
    s=rows.indptr[r]; e=rows.indptr[r+1]
    if s==e: continue
    expr=sum((rows.data[pos]*entries[rows.indices[pos]] for pos in range(s,e)), 0.0)
    cons.append(expr==float(L[r]))
print('built constraints',len(cons),flush=True)
prob=cp.Problem(cp.Minimize(0), cons+[G>>0 for G in blocks])
res={}
for solver,kw in [('SCS',{'eps':1e-5,'max_iters':30000,'verbose':False})]:
    t0=time.time()
    try:
        val=prob.solve(solver=solver,**kw)
        rec={'status':str(prob.status),'value':None if val is None else float(val),'seconds':round(time.time()-t0,1)}
        if prob.status in ('optimal','optimal_inaccurate'):
            eigs=[]; maxgram=0
            for G in blocks:
                Gv=np.asarray(G.value); eigs.append(float(np.linalg.eigvalsh((Gv+Gv.T)/2).min())); maxgram=max(maxgram,float(np.max(np.abs(Gv))))
            rec['min_eig_blocks']=float(min(eigs)); rec['max_abs_gram']=maxgram
            np.savez(OUT/'gram_blocks_SCS.npz',**{f'G{b}':np.asarray(G.value) for b,G in enumerate(blocks)})
            # residual of polynomial identity
            vec=np.array([np.asarray(G.value)[a,c] if a==c else 0 for G in blocks for a in range(25) for c in range(a,25)]) if False else None
        res[solver]=rec; print('solver',rec,flush=True)
    except Exception as exc:
        res[solver]={'error':repr(exc)}; print('ERR',solver,repr(exc),flush=True)
out['solver_results']=res
out['seconds']=round(time.time()-t0,1)
with open(OUT/'01_corrected_values.json','w') as f: json.dump(out,f,indent=2)
print('DONE',out['seconds'])
