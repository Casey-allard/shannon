
"""Round 3: build the symmetry-reduced Tracial_NC SDP (B_n isotypic blocks) and solve with Clarabel."""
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
    # rho2 orbits on A\{0}
    cansp=[tuple(sorted(abs(c) for c in x)) for x in A]
    uq=sorted(set(cansp)); uid={c:i for i,c in enumerate(uq)}
    zero_orb=uid[tuple([0]*n)]
    orb_of_point=np.array([uid[c] for c in cansp])
    nz=[o for o in range(len(uq)) if o!=zero_orb]
    orb2var={o:1+k for k,o in enumerate(nz)}; orb2var[zero_orb]=0
    nr2=len(nz)
    # triple orbits (S3 x B_n canonicalisation; identical to r2_orbit_count2)
    Aa=np.array(A,dtype=np.int64)
    X=Aa[:,None,:]; Y=Aa[None,:,:]
    t0=np.zeros((1,1,n),dtype=np.int64)
    best=None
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
    flat=np.nonzero(allowed.ravel())[0]
    keys=best.ravel()[flat]
    uniq,inv=np.unique(keys,return_inverse=True)
    ntri=len(uniq)
    order=np.argsort(inv,kind='stable'); invs=inv[order]; flat_sorted=flat[order]
    starts=np.searchsorted(invs,np.arange(ntri)); ends=np.searchsorted(invs,np.arange(ntri),side='right')
    rep=flat_sorted[starts]; rx=(rep//m).astype(np.int64); ry=(rep%m).astype(np.int64)
    # boundary equalities
    eqs=[]
    for v in range(ntri):
        x=A[rx[v]]; y=A[ry[v]]
        if x==zero or y==zero or x==y:
            t = y if x==zero else x   # if y==zero -> x ; if x==y -> x
            tgt = 0 if t==zero else orb2var[int(orb_of_point[apos[t]])]
            eqs.append((1+nr2+v, tgt))
    return dict(V=V,A=A,m=m,apos=apos,nr2=nr2,ntri=ntri,ntri_orb=ntri,
                nvar=1+nr2+ntri, orb_of_point=orb_of_point, orb2var=orb2var,
                zero_orb=zero_orb, Aa=Aa, flat_sorted=flat_sorted, starts=starts, ends=ends,
                rx=rx, ry=ry, eqs=eqs)

def build_blocks(n, od, verbose=True):
    """Returns rows list: (kind, lam, d, m, Bcoef (msvec x nvar), bconst (msvec)), and total rows."""
    nvar=od['nvar']; ntri=od['ntri']; nr2=od['nr2']
    isoA, metaA = load_iso(n,'A'); isoX, metaX = load_iso(n,'X0')
    F = od['flat_sorted']; S=od['starts']; E_=od['ends']
    blocks=[]; t0=time.time()
    # ---- M blocks (on A) ----
    for lam,(d,m,E) in isoA.items():
        pairs=svec_pairs(m); ms=len(pairs)
        B=np.zeros((ms,nvar))
        for v in range(ntri):
            idx=F[S[v]:E_[v]]; ii=idx//od['m']; jj=idx%od['m']
            C=E[ii].T @ E[jj]
            B[:,1+nr2+v]=svec_of(C,pairs)
        blocks.append(('M',lam,d,m,B,np.zeros(ms)))
        if verbose: print('M block lam',lam,'m',m,'done %.1fs'%(time.time()-t0),flush=True)
    # ---- L blocks (on X0) ----
    # map A indices to X0 indices: X0 = [zero]+V ; V list order = itertools.product(range(7),repeat=n)
    V=od['V']; vpos={x:i for i,x in enumerate(V)}
    mapA=np.array([1+vpos[x] for x in od['A']],dtype=np.int64)
    for lam,(d,m,E0) in isoX.items():
        pairs=svec_pairs(m); ms=len(pairs)
        B=np.zeros((ms,nvar)); bconst=np.zeros(ms)
        a0=E0[0]; Fv=E0[1:]
        s=Fv.sum(axis=0)
        C_rho1 = -np.outer(a0,a0)+np.outer(a0,s)+np.outer(s,a0)+Fv.T@Fv
        B[:,0]=svec_of(C_rho1,pairs)
        # constant from L00 = 1
        C_const=np.outer(a0,a0); bconst=svec_of(C_const,pairs)
        # rho2 via FFT correlation
        F3=Fv.reshape((7,)*n+(m,))
        Fh=np.fft.fftn(F3,axes=tuple(range(n))).reshape(7**n,m)
        G=np.einsum('xi,xj->xij',Fh.conj(),Fh)
        Ccorr=np.fft.ifftn(G.reshape((7,)*n+(m,m)),axes=tuple(range(n))).reshape(7**n,m,m).real
        # orbit map for d = x-y
        for o in range(len(od['orb2var'])):
            if o==od['zero_orb']: continue
            var=od['orb2var'][o]
            # points in this orbit
            pts=np.nonzero(od['orb_of_point']==o)[0]
            so=Fv[pts].sum(axis=0)   # note: pts index A -> X0 index mapA
            # careful: Fv indexed over V order, not A order!
            # use proper X0 indices
            so=E0[mapA[pts]].sum(axis=0)
            dlist=np.nonzero(np.array([0]))[0]
            # sum correlation over d with canon(d) orbit == o
            # build canon for all d
            # do it efficiently: precompute orbit id per d
            if o==0: continue
        # (recomputed below more directly)
        # Build d-orbit map once (could be outside lambda; but fine)
        # NOTE: we'll replace the above loop by precomputed d_orb
        # ...
        blocks.append(('L',lam,d,m,B,bconst))
    return blocks
