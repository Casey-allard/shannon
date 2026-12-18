"""w3_run_cell.py d k [--mode] : multistart mixed-LM search for one (d,k); saves best p."""
import sys, os, json, time, math
import numpy as np
import w3_search as ws, w3_mixed as wm

RES=os.path.join(os.path.dirname(os.path.abspath(__file__)),'results')
os.makedirs(RES,exist_ok=True)

def save_cell(d,k,best_psi,p,extra=None):
    np.save(os.path.join(RES,f'w3_best_{d}_{k}.npy'), p)
    rec=dict(d=d,k=k,psi=float(best_psi),root=float(best_psi**(1.0/d)), extra=extra or {})
    json.dump(rec, open(os.path.join(RES,f'w3_best_{d}_{k}.json'),'w'), indent=1)

def load_cell(d,k):
    f=os.path.join(RES,f'w3_best_{d}_{k}.npy')
    if os.path.exists(f): return np.load(f)
    return None

def evaluate(p,d,k,beta=1.0):
    E=wm.energy(p,d,k,beta)
    g=wm.apply_mixed(p.reshape((7,)*d),d,k,beta).reshape(-1)
    return 1.0/E, float(E-g.min())

def tensor_init(d,k,a,b,c,e):
    """p = p_(a,b) (x) p_(c,e), with a+c=d, b+e=k. Requires files saved."""
    pa=load_cell(a,b); pc=load_cell(c,e)
    if pa is None or pc is None: return None
    # axes order: first d-k L axes then k Q axes. We need concat order: L axes of block1 then L axes of block2 ...
    # simplest: treat block1 as a C7^a system with (a-b) L and b Q; block2 as c with c-e L, e Q.
    # We must reorder so that total L axes (d-k) come first. Blocks: block1 L (a-b), block2 L (c-e), block1 Q (b), block2 Q (e).
    P=pa.reshape((7,)*a); Qc=pc.reshape((7,)*c)
    # transpose block1 axes: L then Q same as original already (first a-b L, last b Q)
    # block2 same. So: reshape to (L1,Q1,L2,Q2) then move Q1 after L2.
    # reorder: axes order = L1 (a-b), L2 (c-e), Q1 (b), Q2 (e)
    T=P.reshape((7,)*(a-b)+(7,)*b)
    U=Qc.reshape((7,)*(c-e)+(7,)*e)
    # combine: np.tensordot? we want outer product reordered:
    X=np.multiply.outer(T,U)  # axes: L1,Q1,L2,Q2
    # permute to L1,L2,Q1,Q2
    perm=list(range(a-b))+list(range(a,a+c-e))+list(range(a-b,a))+list(range(a+c-e,a+c))
    X=np.transpose(X,perm)
    return X.reshape(-1)

def run(d,k,do_blur=True,do_rand=0,nrand=None,seed=0,max_iter=2500,tensor_specs=None,verbose=True):
    rng=np.random.default_rng(seed)
    words=ws.load_words()
    inits=[]
    _prev=load_cell(d,k)
    if _prev is not None: inits.append(('prev', _prev))
    if do_blur:
        import itertools
        nc=len(list(itertools.combinations(range(d),k)))
        for ci in range(nc):
            inits.append(('blur%d'%ci, ws.blurred_init(np.array(words[d]),d,k,ci,blur=0.04)))
    if tensor_specs:
        for sp in tensor_specs:
            q=tensor_init(d,k,*sp)
            if q is not None: inits.append(('tensor'+str(sp), q))
    for t in range(do_rand):
        inits.append(('dir%d'%t, ws.dirichlet_init(d,0.3,rng)))
    if nrand:
        for m in nrand:
            for t in range(3):
                inits.append((f'sp{m}_{t}', ws.sparse_init(d,m,rng)))
    best=(0.0,None,'none')
    t0=time.time()
    for name,p0 in inits:
        p,E,kkt=ws.local_solve(p0,d,k)
        psi=1.0/E
        if verbose: print('   init',name,'psi %.9f'%psi,'kkt %.2e'%kkt, flush=True)
        if psi>best[0]: best=(psi,p,'%s; kkt=%g'%(name,kkt))
    # polish best a bit more via kkt_polish
    q,E,kkt=ws.local_solve(best[1],d,k)
    if 1/E>best[0]: best=(1/E,q,'post')
    save_cell(d,k,best[0],best[1],extra=dict(source=best[2],time=time.time()-t0))
    print('BEST d=%d k=%d psi=%.9f root=%.9f (%.1fs)'%(d,k,best[0],best[0]**(1.0/d),time.time()-t0), flush=True)
    return best

if __name__=='__main__':
    d=int(sys.argv[1]); k=int(sys.argv[2])
    do_rand=int(sys.argv[3]) if len(sys.argv)>3 else 0
    run(d,k,do_rand=do_rand)
