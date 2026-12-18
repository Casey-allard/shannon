import numpy as np, json, itertools, math, time
from scipy.optimize import linear_sum_assignment
import importlib.util
spec=importlib.util.spec_from_file_location('h','r3_holo_d2_all.py'); h=importlib.util.module_from_spec(spec); spec.loader.exec_module(h)

def sinkhorn(mask, iters=500, tol=1e-11):
    W=mask.astype(float); a=mask.shape[0]
    for _ in range(iters):
        rs=W.sum(1,keepdims=True)
        if np.any(rs<1e-15): return None
        W=W/rs; cs=W.sum(0,keepdims=True)
        if np.any(cs<1e-15): return None
        W=W/cs
        if max(np.max(np.abs(W.sum(1)-1)),np.max(np.abs(W.sum(0)-1)))<tol: break
    err=max(np.max(np.abs(W.sum(1)-1)),np.max(np.abs(W.sum(0)-1)))
    if err>1e-6: return None
    return W

def analyze(code, a, d, name, trials):
    C=[tuple(int(x) for x in w) for w in code]
    res=[]
    for ax in range(d):
        t0=time.time()
        Y,ap=h.bags_for_vec(C,ax,d); masks=h.legal_masks(Y,a)
        # sinkhorn mixture
        Ss=[]; ok=True
        for r in range(7):
            S=sinkhorn(masks[r])
            if S is None: ok=False; break
            Ss.append(S)
        if ok:
            K=np.eye(a)
            for S in Ss: K=K@S
            Ksym=0.5*(K+K.T); lam=float(np.min(np.linalg.eigvalsh(Ksym))); spec_lb=0.5*(1+lam)
        else: lam=spec_lb=None
        # random loop search with the extended atlas
        best,lens,bp=h.random_loop_search(masks,a,trials,seed=100*ax+7)
        # dom cochain UB for the sinkhorn K: sigma_dom: +1 on C_{r+1}, -1 on C_r, +1 elsewhere
        dom_ub=None
        if ok:
            # layer-0 cochain: C_0 = codewords with letter 0 at axis; C_1 similarly
            c0=set(); c1=set()
            for w in C:
                if w[ax]==0: c0.add(tuple(x for i,x in enumerate(w) if i!=ax))
                if w[ax]==1: c1.add(tuple(x for i,x in enumerate(w) if i!=ax))
            s=np.ones(a)
            for i,y in enumerate(Y[0]):
                if y in c0: s[i]=-1.0
                elif y in c1: s[i]=1.0
            dom_ub=float(0.5+0.5*(s@K@s)/a)
        res.append(dict(axis=ax,bagsizes=[len(y) for y in Y], best_odd=best, gamma_loop_lb=best/a, cyclens=lens,
                        sinkhorn_spec_lb=spec_lb, sinkhorn_lam_min=lam, dom_cochain_ub=dom_ub, secs=round(time.time()-t0,1)))
        print(f'{name} ax{ax}: best_odd={best} loop_lb={best/a:.4f} spec_lb={spec_lb} dom_ub={dom_ub} t={time.time()-t0:.1f}s', flush=True)
    return res

if __name__=='__main__':
    c7_3=np.array([[0,1,1],[0,4,2],[0,4,4],[0,6,0],[0,6,5],[1,1,4],[1,1,6],[1,3,0],[1,6,3],[2,1,2],[2,3,3],[2,3,5],[2,5,6],[2,6,1],[3,0,4],[3,0,6],[3,2,0],[3,4,1],[3,5,4],[4,0,2],[4,2,5],[4,3,3],[4,4,6],[5,0,5],[5,1,0],[5,3,1],[5,5,2],[5,5,4],[5,6,0],[6,0,3],[6,2,3],[6,2,5],[6,4,6]],dtype=np.int16)
    j4=json.load(open('/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal/euler_d4_108.json')); d4=np.array(j4['vertices'],dtype=np.int16)
    j5=json.load(open('/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage5/track1b_q3/baseR5_data.json')); d5=np.array([[(v//(7**k))%7 for k in range(5)] for v in j5['I_tandon']],dtype=np.int16)
    out={}
    out['d3_33']=analyze(c7_3.tolist(),10,3,'d3_33',300)
    out['d4_108']=analyze(d4.tolist(),33,4,'d4_108',800)
    out['d5_367']=analyze(d5.tolist(),108,5,'d5_367',200)
    json.dump(out, open('r3_holonomy_mixture.json','w'), indent=1)
    print('saved')
