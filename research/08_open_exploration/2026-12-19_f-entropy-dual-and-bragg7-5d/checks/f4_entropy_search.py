#!/usr/bin/env python3
"""F4 endpoint entropy: seeds, parallel random LP vertices, power-4 and SLSQP."""
import itertools, json, math, time
from pathlib import Path
import numpy as np
from scipy.optimize import linprog, minimize
from multiprocessing import Pool

HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[3]
OUT=HERE/'f4_entropy_search_results.json'
THETA=7*math.cos(math.pi/7)/(1+math.cos(math.pi/7))
LOGTH=math.log(THETA)


def setup4():
    xs=np.array(list(itertools.product(range(7),repeat=4)),dtype=int)
    H=[-2,-1,0,1,2]; reps=[]; seen=set()
    for f in itertools.product(H,repeat=4):
        if not any(f) or f in seen: continue
        reps.append(f); seen.add(f); seen.add(tuple(-x for x in f))
    tr=np.exp(2j*np.pi*(xs@np.array(reps).T)/7)
    A=np.vstack([tr.real.T, tr.imag.T, np.ones((1,len(xs)))])
    b=np.zeros(len(A)); b[-1]=1.0
    return A,b,xs,reps

A=b=xs=None
def _init_worker(A0,b0,xs0):
    global A,b,xs
    A=A0; b=b0; xs=xs0

def _rand_vertex(seed):
    rng=np.random.default_rng(seed); c=rng.normal(size=len(xs))
    r=linprog(-c,A_eq=A,b_eq=b,bounds=(0,None),method='highs')
    if not r.success: return None
    return r.x

def ent(p):
    q=p[p>0]; return float(-np.sum(q*np.log(q)))

def main():
    global A,b,xs
    A,b,xs,reps=setup4(); print('A',A.shape,flush=True)
    p1=np.load(HERE/'seed_p1_minH.npy').reshape(7)
    p2=np.load(HERE/'seed_p2_minH.npy').reshape(7,7)
    seeds={'p2tensor2':np.kron(p2,p2).ravel(),'p1tensor4':np.kron(np.kron(p1,p1),np.kron(p1,p1)).ravel()}
    f3=json.loads((ROOT/'research/08_open_exploration/2026-12-18_bragg6-f1f3-dual/checks/f3_entropy_search_results.json').read_text())
    p3=np.zeros(7**3)
    for s,v in zip(f3['best_p'],f3['best_values']): p3[s[0]*49+s[1]*7+s[2]]=v
    seeds['p3tensorp1']=np.kron(p3,p1).ravel()
    print('seed', {k:(ent(v),ent(v)/4-LOGTH) for k,v in seeds.items()},flush=True)
    rec={'seed_entropy':{k:ent(v) for k,v in seeds.items()}, 'seed_delta':{k:ent(v)/4-LOGTH for k,v in seeds.items()}, 'theta':THETA}
    bestH=ent(seeds['p2tensor2']); bestp=seeds['p2tensor2'].copy(); print('start bestH',bestH,flush=True)
    # parallel random LP vertices
    nrand=64; t0=time.time()
    with Pool(32, initializer=_init_worker, initargs=(A,b,xs)) as pool:
        res=pool.map(_rand_vertex, range(50000,50000+nrand))
    rv=[]; print('rand time',time.time()-t0,flush=True)
    for p in res:
        if p is None: continue
        h=ent(p); rv.append((h,p))
        if h<bestH: bestH,bestp=h,p.copy()
    print('random done',len(rv),'bestH',bestH,'delta',bestH/4-LOGTH,flush=True)
    rec['random_n']=len(rv); rec['random_bestH']=min([h for h,_ in rv]) if rv else None
    # store top random entropy witnesses (optional include as metadata)
    rv.sort(key=lambda x:x[0]);
    rec['random_toph']=[float(h) for h,_ in rv[:5]]

    # power-4 ascent from top random seeds and tensor seeds
    def power4(p):
        for it in range(20):
            q=linprog(-(np.maximum(p,1e-12)**3),A_eq=A,b_eq=b,bounds=(0,None),method='highs')
            if not q.success: break
            q=q.x
            if np.max(np.abs(q-p))<1e-12: break
            p=q
        return p
    # sequential polishes (avoid oversubscription); use best few random seeds
    seeds_list=[seeds['p2tensor2'],seeds['p3tensorp1']] + [p for _,p in rv[:2]]
    extra=[]
    for j,s in enumerate(seeds_list):
        p=power4(s); h=ent(p); extra.append(h)
        print('power4',j,h,h/4-LOGTH,flush=True)
        if h<bestH: bestH,bestp=h,p.copy()
    rec['power4_H']=extra

    # SLSQP on the best (or on p2^2 separately)
    def slsqp(p,maxiter=120):
        fun=lambda x: float(-np.sum(x[x>0]*np.log(x[x>0])))
        jac=lambda x: -np.log(np.maximum(x,1e-15))-1
        cons={'type':'eq','fun':lambda x:A@x-b,'jac':lambda x:A}
        r=minimize(fun,p,jac=jac,method='SLSQP',bounds=[(0,1)]*len(p),constraints=[cons],options={'maxiter':maxiter,'ftol':1e-12})
        q=np.maximum(r.x,0); q/=q.sum(); return q,r
    for j,s in [(0,seeds['p2tensor2'])]:
        try:
            q,rr=slsqp(s); h=ent(q)
            print('slsqp',j,h,h/4-LOGTH,rr.success,flush=True)
            rec.setdefault('slsqp',[]).append({'j':j,'H':h,'delta':h/4-LOGTH,'success':bool(rr.success),'nit':int(rr.nit)})
            if h<bestH: bestH,bestp=h,q.copy()
        except Exception as e: print('slsqp err',e,flush=True)

    rec.update({'best_H':bestH,'best_delta':bestH/4-LOGTH,'best_support':int(np.sum(bestp>1e-12)),
                'best_residual':float(np.max(np.abs(A@bestp-b))),'best_norm2':float(bestp@bestp)})
    idx=np.where(bestp>1e-12)[0]
    rec['best_p']=[[int(i//343),int((i//49)%7),int((i//7)%7),int(i%7)] for i in idx]
    rec['best_values']=[float(v) for v in bestp[idx]]
    OUT.write_text(json.dumps(rec,indent=1)+'\n')
    print('BEST',bestH,rec['best_delta'],'support',rec['best_support'],flush=True)

if __name__=='__main__': main()
