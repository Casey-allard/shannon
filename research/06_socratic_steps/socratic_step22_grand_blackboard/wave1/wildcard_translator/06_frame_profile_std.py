import importlib.util, io, contextlib, math
import numpy as np
from scipy.optimize import minimize
HERE="/home/callard/shannon/research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/coding_hierarchy"
spec=importlib.util.spec_from_file_location("g2", HERE+"/04_n2_graph.py")
buf=io.StringIO()
with contextlib.redirect_stdout(buf):
    g2=importlib.util.module_from_spec(spec); spec.loader.exec_module(g2)
G,GNAMES,GR,HI,H_idx,gens,Wm,ell0=g2.G,g2.GNAMES,g2.GR,g2.HI,g2.H_idx,g2.gens,g2.Wm,g2.ell0
BR=g2.m.BR
smin=0.3887395330; dE=2

def hom_basis_ortho(Ename, gn):
    Em=HI[Ename]; dE_=Em[0].shape[0]; dV=GR[gn][0].shape[0]
    Vh=[GR[gn][i] for i in H_idx]
    Tb=g2.hom_basis_gen(Em,Vh,dE_,dV,list(range(len(H_idx))))
    Q=[]
    for T in Tb:
        M=T.copy()
        for q in Q: M = M - q*np.trace(q.conj().T@M)/dE_
        n=np.sqrt(np.trace(M.conj().T@M).real/dE_)
        if n>1e-9: Q.append(M/n)
    return Q

def phi_map(Bs, c, u):
    out=np.zeros(Bs[0].shape[0],complex)
    for ci,B in zip(c,Bs): out=out+ci*(B@u)
    return out

def Tops(Ename):
    Em=HI[Ename]; dE_=Em[0].shape[0]
    om=[gn for gn in GNAMES if BR[Ename][gn]>0]
    Bs={gn:hom_basis_ortho(Ename,gn) for gn in om}
    dims={gn:len(Bs[gn]) for gn in om}
    edges=[]
    for w in om:
        WtV=[np.kron(Wm[i],GR[w][i]) for i in range(len(G))]
        for v in om:
            md=g2.char_hom_dim(GNAMES.index(v), GNAMES.index(w))
            if md==0: continue
            Cs=g2.orthonormal_isometric_intertwiners(GR[v], WtV, gens, GR[v][0].shape[0], 4*GR[w][0].shape[0])
            for C in Cs: edges.append((w,v,C))
    Ts=[]
    for (w,v,C) in edges:
        Bw=Bs[w]; Bv=Bs[v]; mw=len(Bw); mv=len(Bv)
        T=np.zeros((mv,mw),complex)
        for i in range(mw):
            for uj in range(dE_):
                u=np.zeros(dE_,complex); u[uj]=1
                lhs=C.conj().T @ np.kron(ell0, phi_map(Bw, np.eye(mw)[i], u))
                cols=np.stack([phi_map(Bv,np.eye(mv)[j],u) for j in range(mv)],axis=1)
                a,_,_,_=np.linalg.lstsq(cols,lhs,rcond=None)
                T[:,i]+=a/dE_
        Ts.append(T)
    return om, dims, edges, Ts

om,dims,edges,Ts=Tops('std')
print('std om n=',len(om)); print('dims',dims)
print('n edges',len(edges))
D=np.array([GR[g][0].shape[0] for g in om],float)
mi=np.array([dims[g] for g in om])
# row contraction check: sum_e T*T = I
Row=[np.zeros((dims[g],dims[g]),complex) for g in om]
for (w,v,C),T in zip(edges,Ts):
    i=om.index(w); Row[i]+=T.conj().T@T
print('row contr err', max(np.abs(r-np.eye(dims[om[i]])).max() for i,r in enumerate(Row)))
# norms summary
print('sum |T|^2 per row trace:',np.round([np.trace(r).real for r in Row],3))
print('max |T|', max(np.abs(T).max() for T in Ts))
# flatten vector indices
offs=np.concatenate([[0],np.cumsum(mi)]); N=offs[-1]; print('N',N)
# map from om index -> slice
sl={g:(offs[i],offs[i+1]) for i,g in enumerate(om)}
def slices(v):
    return {g:v[sl[g][0]:sl[g][1]] for g in om}
def lam_of(v):
    vs=slices(v); b=np.zeros(len(edges),complex)
    for k,(w,ww,C) in enumerate(edges):
        b[k]=np.vdot(Ts[k]@vs[w], vs[ww])
    # lambda = ||b||^2
    return float(np.sum(np.abs(b)**2)), b
rng=np.random.default_rng(0)
best=(0,0,0,None); bestlam=0
for trial in range(200):
    v=rng.normal(size=N); v=v/np.linalg.norm(v)
    for it in range(200):
        vs=slices(v); b=np.zeros(len(edges),complex)
        for k,(w,ww,C) in enumerate(edges): b[k]=np.vdot(Ts[k]@vs[w], vs[ww])
        lam=float(np.sum(np.abs(b)**2))
        # v_new[ww] = sum_{e->ww} b_e T_e v_w / sqrt(lam)
        vnew=np.zeros(N,complex)
        for k,(w,ww,C) in enumerate(edges): vnew[sl[ww][0]:sl[ww][1]]+=b[k]*(Ts[k]@vs[w])
        nv=np.linalg.norm(vnew)
        if nv<1e-14: break
        vnew=vnew/nv
        if np.linalg.norm(vnew-v)<1e-10: v=vnew; break
        v=vnew
    lam,b=lam_of(v)
    q=np.array([np.sum(np.abs(slices(v)[g])**2) for g in om])
    Delta=float(np.sum(q**2/D))
    val=(lam-smin)*Delta
    if val>best[0]: best=(val,lam,Delta,v.copy())
    if lam>bestlam: bestlam=lam
print('best (lam-s)Delta=%.8f lam=%.6f Delta=%.6f ; bestlam=%.6f'%(best[0],best[1],best[2],bestlam))
print('best (lam-s)*Delta =', best[0], '-> m=1 valid iff >0; lam<=s means no valid m=1 frame certificate (Thm 6.4 needs lambda>s)')
# optimize via scipy from best v
def neg(x):
    v=np.array(x[:N])+1j*np.array(x[N:]) if False else None
    return None
