"""w3_extra.py d k n_dir n_sparse [seed]: additional multistart for one cell; updates best files."""
import sys, os, json, time
import numpy as np
import w3_search as ws, w3_mixed as wm, w3_run_cell as rc

def load_best(d,k):
    f=os.path.join(rc.RES,f'w3_best_{d}_{k}.npz')
    if os.path.exists(f):
        z=np.load(f); return float(z['psi']), z['p']
    # also npy/json from earlier
    p=rc.load_cell(d,k)
    if p is not None:
        psi,_=rc.evaluate(p,d,k); return psi,p
    return 0.0, None

def save_best(d,k,psi,p,source):
    np.savez(os.path.join(rc.RES,f'w3_best_{d}_{k}.npz'), psi=psi, p=p)
    np.save(os.path.join(rc.RES,f'w3_best_{d}_{k}.npy'), p)
    json.dump(dict(d=d,k=k,psi=float(psi),root=float(psi**(1.0/d)),source=source),
              open(os.path.join(rc.RES,f'w3_best_{d}_{k}.json'),'w'), indent=1)

def main():
    d=int(sys.argv[1]); k=int(sys.argv[2]); nd=int(sys.argv[3]); ns=int(sys.argv[4])
    seed=int(sys.argv[5]) if len(sys.argv)>5 else 0
    rng=np.random.default_rng(seed)
    best, bp = load_best(d,k)
    t0=time.time()
    for t in range(nd):
        p0=ws.dirichlet_init(d,0.3,rng)
        p,E,kkt=ws.local_solve(p0,d,k)
        if 1/E>best: best=1/E; bp=p; print('new best dir',t,best,flush=True)
    for t in range(ns):
        m=rng.integers(15, min(7**d, 400))
        p0=ws.sparse_init(d,int(m),rng)
        p,E,kkt=ws.local_solve(p0,d,k)
        if 1/E>best: best=1/E; bp=p; print('new best sparse',t,m,best,flush=True)
    save_best(d,k,best,bp,'extra nd=%d ns=%d seed=%d'%(nd,ns,seed))
    print('FINAL d=%d k=%d psi=%.9f root=%.9f (%.1fs)'%(d,k,best,best**(1.0/d),time.time()-t0))

if __name__=='__main__':
    main()
