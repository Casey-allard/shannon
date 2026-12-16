
"""Round 3: build the symmetry-reduced Tracial_NC SDP (B_n isotypic blocks) and solve with Clarabel.
Usage: python r3_sdp_min.py n [--solve]
"""
import numpy as np, itertools, os, sys, json, time
from scipy import sparse
import clarabel

HERE = os.path.dirname(os.path.abspath(__file__))

def svec_pairs(m):
    pairs=[]
    for j in range(m):
        for i in range(j+1): pairs.append((i,j))
    return pairs

def svec_of(C, pairs):
    out=np.empty(len(pairs))
    for k,(i,j) in enumerate(pairs):
        out[k]=C[i,j]*(1.0 if i==j else np.sqrt(2.0))
    return out

def load_iso(n, X):
    z=np.load(os.path.join(HERE,'r3_iso_n%d_%s.npz'%(n,X)))
    meta=z['meta']; out={}
    for row in meta:
        lam=int(round(row[0])); d=int(round(row[1])); m=int(round(row[2]))
        out[lam]=(d,m,z['E_%d'%lam])
    return out, meta

def orbit_data(n):
    V=list(itertools.product(range(7), repeat=n)); zero=(0,)*n
    def isadj(d): return d!=zero and all(c in (0,1,6) for c in d)
    A=[x for x in V if not isadj(x)]; m=len(A); apos={x:i for i,x in enumerate(A)}
    cansp=[tuple(sorted(min(c,(7-c)%7) for c in x)) for x in A]
    uq=sorted(set(cansp)); uid={c:i for i,c in enumerate(uq)}
    zero_orb=uid[tuple([0]*n)]
    orb_of_point=np.array([uid[c] for c in cansp])
    nz=[o for o in range(len(uq)) if o!=zero_orb]
    orb2var={o:1+k for k,o in enumerate(nz)}; orb2var[zero_orb]=0
    nr2=len(nz)
    Aa=np.array(A,dtype=np.int64); X=Aa[:,None,:]; Y=Aa[None,:,:]
    t0=np.zeros((1,1,n),dtype=np.int64); best=None
    for perm in itertools.permutations(range(3)):
        ts=[t0,X,Y]
        u=(ts[perm[1]]-ts[perm[0]])%7; v=(ts[perm[2]]-ts[perm[0]])%7
        c1=u*7+v; c2=((7-u)%7)*7+((7-v)%7)
        cs=np.sort(np.minimum(c1,c2),axis=-1)
        key=np.zeros(cs.shape[:-1],dtype=np.int64)
        for i in range(n): key=key*49+cs[...,i]
        best=key if best is None else np.minimum(best,key)
    d=(Y-X)%7
    isadj_arr=((d==0)|(d==1)|(d==6)).all(axis=-1) & (d!=0).any(axis=-1)
    allowed=~isadj_arr
    flat=np.nonzero(allowed.ravel())[0]; keys=best.ravel()[flat]
    uniq,inv=np.unique(keys,return_inverse=True); ntri=len(uniq)
    order=np.argsort(inv,kind='stable'); invs=inv[order]; flat_sorted=flat[order]
    starts=np.searchsorted(invs,np.arange(ntri)); ends=np.searchsorted(invs,np.arange(ntri),side='right')
    rep=flat_sorted[starts]; rx=(rep//m).astype(np.int64); ry=(rep%m).astype(np.int64)
    eqs=[]
    for v in range(ntri):
        x=A[rx[v]]; y=A[ry[v]]
        if x==zero or y==zero or x==y:
            t = y if x==zero else x
            tgt = 0 if t==zero else orb2var[int(orb_of_point[apos[t]])]
            eqs.append((1+nr2+v, tgt))
    # d-orbit mapping: for each d in V: variable index or -1 for adjacent, 0 for d=0
    dvars=np.full(7**n,-1,dtype=np.int64)
    # V enumeration order = itertools.product(range(7),repeat=n) -> linear index = sum d_i 7^(n-1-i)
    def code(x):
        c=0
        for i in range(n): c=c*7+x[i]
        return c
    ds_of_var={v:[] for v in range(1,1+nr2)}
    for idx,dv in enumerate(V):
        if dv==zero: dvars[idx]=0; continue
        if isadj(dv): continue
        cd=tuple(sorted(min(c,(7-c)%7) for c in dv)); o=uid[cd]; var=orb2var[o]; dvars[idx]=var
        ds_of_var[var].append(idx)
    return dict(V=V,A=A,m=m,apos=apos,nr2=nr2,ntri=ntri,nvar=1+nr2+ntri,
                orb_of_point=orb_of_point,orb2var=orb2var,zero_orb=zero_orb,
                flat_sorted=flat_sorted,starts=starts,ends=ends,rx=rx,ry=ry,eqs=eqs,
                dvars=dvars,ds_of_var=ds_of_var)

def build_blocks(n, od, verbose=True):
    nvar=od['nvar']; ntri=od['ntri']; nr2=od['nr2']; m_=od['m']
    isoA,_=load_iso(n,'A'); isoX,_=load_iso(n,'X0')
    F=od['flat_sorted']; S=od['starts']; En=od['ends']
    blocks=[]; t0=time.time()
    for lam,(d,m,E) in isoA.items():
        pairs=svec_pairs(m); ms=len(pairs); B=np.zeros((ms,nvar))
        for v in range(ntri):
            idx=F[S[v]:En[v]]; ii=idx//m_; jj=idx%m_
            C=E[ii].T@E[jj]; B[:,1+nr2+v]=svec_of(C,pairs)
        blocks.append(dict(kind='M',lam=lam,d=d,m=m,B=B,bconst=np.zeros(ms)))
        if verbose: print('M lam %2d m %2d ms %4d  %.1fs'%(lam,m,ms,time.time()-t0),flush=True)
    V=od['V']; vpos={x:i for i,x in enumerate(V)}
    mapA=np.array([1+vpos[x] for x in od['A']],dtype=np.int64)
    for lam,(d,m,E0) in isoX.items():
        pairs=svec_pairs(m); ms=len(pairs); B=np.zeros((ms,nvar))
        a0=E0[0]; Fv=E0[1:]
        s=Fv.sum(axis=0)
        C_rho1=-np.outer(a0,a0)+np.outer(a0,s)+np.outer(s,a0)+Fv.T@Fv
        a1=E0[1]; C_rho1-=np.outer(a0,a1)+np.outer(a1,a0)   # L0x at zero vertex: subtract rho2(0)=rho1
        B[:,0]=svec_of(C_rho1,pairs)
        bconst=svec_of(np.outer(a0,a0),pairs)
        F3=Fv.reshape((7,)*n+(m,))
        Fh=np.fft.fftn(F3,axes=tuple(range(n))).reshape(7**n,m)
        G=np.einsum('xi,xj->xij',Fh.conj(),Fh)
        Ccorr=np.fft.ifftn(G.reshape((7,)*n+(m,m)),axes=tuple(range(n))).reshape(7**n,m,m).real
        for var in range(1,1+nr2):
            dl=od['ds_of_var'][var]
            C_o=Ccorr[dl].sum(axis=0)
            so=E0[mapA[[od['apos'][V[j]] for j in dl]]].sum(axis=0)
            B[:,var]=svec_of(-np.outer(a0,so)-np.outer(so,a0)+C_o,pairs)
        EA=E0[mapA]
        for v in range(ntri):
            idx=F[S[v]:En[v]]; ii=idx//m_; jj=idx%m_
            C=EA[ii].T@EA[jj]; B[:,1+nr2+v]=svec_of(-C,pairs)
        blocks.append(dict(kind='L',lam=lam,d=d,m=m,B=B,bconst=bconst))
        if verbose: print('L lam %2d m %2d ms %4d  %.1fs'%(lam,m,ms,time.time()-t0),flush=True)
    return blocks

def solve_sdp(n, od, blocks, verbose=True, timeout=0):
    nvar=od['nvar']; nr2=od['nr2']
    A_rows=[]; b_rows=[]
    # equality rows: vareq - target = 0
    if od['eqs']:
        ne=len(od['eqs']); E=np.zeros((ne,nvar))
        for k,(v,t) in enumerate(od['eqs']): E[k,v]+=1; E[k,t]-=1
        A_rows.append(E); b_rows.append(np.zeros(ne))
    # nonneg rows: s = rho2_i (vars 1..nr2)  -> A row = -e_i -> s=b-Ax = x_i
    if nr2:
        Nn=np.zeros((nr2,nvar)); Nn[np.arange(nr2),1+np.arange(nr2)]=-1.0
        A_rows.append(Nn); b_rows.append(np.zeros(nr2))
    for bl in blocks:
        A_rows.append(-bl['B']); b_rows.append(bl['bconst'])
    A=np.vstack(A_rows); b=np.concatenate(b_rows)
    if verbose: print('A shape',A.shape,'nnz',np.count_nonzero(A),flush=True)
    Acsc=sparse.csc_matrix(A)
    q=np.zeros(nvar); q[0]=-float(7**n)
    P=sparse.csc_matrix((nvar,nvar))
    cones=[clarabel.ZeroConeT(len(od['eqs'])), clarabel.NonnegativeConeT(nr2)]
    cones += [clarabel.PSDTriangleConeT(bl['m']) for bl in blocks]
    st=clarabel.DefaultSettings()
    st.verbose=verbose
    st.max_iter=500
    solver=clarabel.DefaultSolver(P,q,Acsc,b,cones,st)
    t0=time.time(); sol=solver.solve(); dt=time.time()-t0
    return dict(sol=sol, dt=dt, nvar=nvar, nrow=A.shape[0])

if __name__=='__main__':
    n=int(sys.argv[1]); do_solve=('--solve' in sys.argv)
    t0=time.time()
    od=orbit_data(n); print('n',n,'ntri',od['ntri'],'nr2',od['nr2'],'nvar',od['nvar'],'neq',len(od['eqs']),'%.1fs'%(time.time()-t0),flush=True)
    blocks=build_blocks(n,od)
    if do_solve:
        res=solve_sdp(n,od,blocks)
        sol=res['sol']; print('status',sol.status,'val',7**n*sol.x[0],'time',res['dt'])
        import pickle
        np.save(os.path.join(HERE,'r3_blocks_n%d.npy'%n), np.array([1]))
        # save solution summary
        json.dump({'n':n,'status':str(sol.status),'value':float(7**n*sol.x[0]),'rho1':float(sol.x[0]),'time':res['dt']},
                  open(os.path.join(HERE,'r3_sdp_n%d_result.json'%n),'w'))
    else:
        print('built only')
