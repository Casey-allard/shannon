
"""Round 3: B_n isotypic-basis construction + validation at n=2,3,4."""
import numpy as np, json, itertools, time, os
from collections import defaultdict

HERE = os.path.dirname(os.path.abspath(__file__))

def bn_elements(n):
    return [(p,s) for p in itertools.permutations(range(n)) for s in itertools.product([1,-1], repeat=n)]

def cycle_type(g,n):
    p,s=g; seen=[False]*n; pos=[]; neg=[]
    for i in range(n):
        if not seen[i]:
            l=0; prod=1; j=i
            while not seen[j]:
                seen[j]=True; l+=1; prod*=s[j]; j=p[j]
            (pos if prod==1 else neg).append(l)
    return (tuple(sorted(pos)), tuple(sorted(neg)))

def load_chars(n):
    return json.load(open(os.path.join(HERE,'r3_bn_chars_n%d.json'%n)))

def point_set(n, Xname):
    V=list(itertools.product(range(7), repeat=n)); zero=(0,)*n
    def adj(d): return d!=zero and all(c in (0,1,6) for c in d)
    if Xname=='A': return [x for x in V if not adj(x)]
    if Xname=='V': return V
    if Xname=='X0': return [zero]+V
    raise ValueError

def build_perm(n, Xlist, els):
    N=len(Xlist); X=np.array(Xlist,dtype=np.int64)
    code=np.zeros(N,dtype=np.int64)
    for i in range(n): code=code*7+X[:,i]
    pos={int(c):i for i,c in enumerate(code)}
    perms=[]
    for g in els:
        p,s=g
        gx=(X[:,list(p)]*np.array(s))%7
        c=np.zeros(N,dtype=np.int64)
        for i in range(n): c=c*7+gx[:,i]
        perms.append(np.array([pos[int(t)] for t in c],dtype=np.int64))
    return np.array(perms), np.array([np.argsort(p) for p in perms])

def perm_char(n, Xlist, els):
    def fix(g,x):
        p,s=g
        return tuple((s[i]*x[p[i]])%7 for i in range(n))==x
    return np.array([sum(1 for x in Xlist if fix(g,x)) for g in els],dtype=float)

def build_iso(n, Xname, rngseed=0, verbose=True):
    d=load_chars(n); els=bn_elements(n); G=len(els)
    ds=np.array(d['ds']); chis=np.array(d['chis_real'])
    def normkey(t): return (tuple(t[0]),tuple(t[1]))
    ti={normkey(t):i for i,t in enumerate(d['types'])}
    cl_of=np.array([ti[cycle_type(g,n)] for g in els])
    if Xname=='X0':
        V=point_set(n,'V'); N=1+len(V)
        pv,iv=build_perm(n,V,els)
        perms=np.zeros((G,N),dtype=np.int64); perms[:,0]=0; perms[:,1:]=1+pv
        invs=np.zeros((G,N),dtype=np.int64); invs[:,0]=0; invs[:,1:]=1+iv
        pch=1.0+perm_char(n,V,els)
    else:
        Xlist=point_set(n,Xname); N=len(Xlist)
        perms,invs=build_perm(n,Xlist,els)
        pch=perm_char(n,Xlist,els)
    ms=np.array([(chis[l,cl_of]*pch).sum()/G for l in range(len(ds))])
    assert np.allclose(ms,np.round(ms),atol=1e-6), ms
    ms=np.round(ms).astype(int)
    rng=np.random.default_rng(rngseed)
    out={'n':n,'X':Xname,'N':N,'items':[]}
    t0=time.time()
    # generators: swap(0,1) and sign flip 0
    p=list(range(n)); p[0],p[1]=p[1],p[0]
    gswap=els.index((tuple(p),(1,)*n))
    ss=[1]*n; ss[0]=-1
    gflip=els.index((tuple(range(n)),tuple(ss)))
    gens=[gswap,gflip]
    if n>=3:
        p2=list(range(n)); p2[1],p2[2]=p2[2],p2[1]
        gens.append(els.index((tuple(p2),(1,)*n)))
    for l in range(len(ds)):
        dl=int(round(ds[l])); ml=int(ms[l]); D=dl*ml
        if ml==0: continue
        chi=chis[l,cl_of]
        def Papply(V):
            Y=np.zeros_like(V)
            for gi in range(G):
                Y += chi[gi]*V[invs[gi]]
            return (dl/G)*Y
        k=min(N,D+8)
        Qr=rng.standard_normal((N,k))
        for it in range(4):
            Qr,_=np.linalg.qr(Papply(Qr))
        Q=Qr[:,:D]
        res=np.linalg.norm(Papply(Q)-Q)/max(1,np.linalg.norm(Q))
        if dl==1:
            # commutant is all symmetric matrices on W_lambda: any orthonormal basis works
            E=Q.copy(); block_err=0.0; orth_err=0.0
            out['items'].append({'lam':l,'d':dl,'m':ml,'E':E.astype(np.float64),
                  'proj_res':float(res),'block_err':0.0,'orth_err':0.0})
            if verbose: print('n=%d X=%s lam=%2d d=%d m=%2d D=%3d proj_res=%.1e (d=1 shortcut) (%.1fs)'%(n,Xname,l,dl,ml,D,res,time.time()-t0),flush=True)
            continue
        r=int(np.ceil(ml/dl))+2
        ok=False
        for trial in range(6):
            T=np.zeros((D,D))
            for rep in range(r):
                q=rng.standard_normal(D); y=Q@q
                Y=np.empty((N,G))
                for gi in range(G): Y[:,gi]=y[invs[gi]]
                W=Q.T@Y; T+=W@W.T
            ev,evec=np.linalg.eigh(T)
            order=np.argsort(ev); ev=ev[order]; evec=evec[:,order]
            groups=[]; start=0
            for i in range(1,len(ev)+1):
                if i==len(ev) or abs(ev[i]-ev[start])>max(1e-7,1e-5*abs(ev[start])):
                    groups.append((start,i)); start=i
            if len(groups)==ml and all(e-s==dl for s,e in groups): ok=True; break
        if not ok:
            raise RuntimeError('twirl clustering failed l=%d dl=%d ml=%d groups=%s'%(l,dl,ml,[e-s for s,e in groups]))
        Wj=[evec[:,s:e] for s,e in groups]
        Rg=[Q.T@Q[invs[g]] for g in gens]
        U=[np.eye(dl)]
        A1=[Wj[0].T@Rg[g]@Wj[0] for g in range(len(gens))]
        for j in range(1,ml):
            Aj=[Wj[j].T@Rg[g]@Wj[j] for g in range(len(gens))]
            rows=[]
            for g in range(len(gens)):
                rows.append(np.kron(np.eye(dl),Aj[g]) - np.kron(A1[g].T,np.eye(dl)))
            M=np.vstack(rows)
            u,sv,vt=np.linalg.svd(M)
            Uj=vt[-1].reshape((dl,dl),order='F')
            w,ss2,vt2=np.linalg.svd(Uj); Uj=w@vt2
            U.append(Uj)
        V=np.zeros((D,D))
        for j in range(ml):
            V[:,j*dl:(j+1)*dl]=Wj[j]@U[j]
        errs=[]
        for g in range(len(gens)):
            B=V.T@Rg[g]@V
            Bblk=B[0:dl,0:dl]
            errs.append(np.linalg.norm(B-np.kron(np.eye(ml),Bblk))/max(1,np.linalg.norm(B)))
        H=Q@V; E=H[:,::dl]
        ort=float(np.linalg.norm(H.T@H-np.eye(D)))
        out['items'].append({'lam':l,'d':dl,'m':ml,'E':E.astype(np.float64),
              'proj_res':float(res),'block_err':float(max(errs)),'orth_err':ort})
        if verbose: print('n=%d X=%s lam=%2d d=%d m=%2d D=%3d proj_res=%.1e block_err=%.1e orth=%.1e (%.1fs)'%(
              n,Xname,l,dl,ml,D,res,max(errs),ort,time.time()-t0),flush=True)
    return out

if __name__=='__main__':
    import sys
    ns=[int(a) for a in sys.argv[1:]] or [2,3,4]
    for n in ns:
        for Xname in ('A','X0'):
            out=build_iso(n,Xname)
            np.savez(os.path.join(HERE,'r3_iso_n%d_%s.npz'%(n,Xname)),
                     **{('E_%d'%it['lam']):it['E'] for it in out['items']},
                     meta=np.array([(it['lam'],it['d'],it['m'],it['proj_res'],it['block_err'],it['orth_err']) for it in out['items']]))
            print('saved',n,Xname,len(out['items']),'blocks',flush=True)
