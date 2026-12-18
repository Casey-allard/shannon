import numpy as np, json, itertools, math, time
from scipy.optimize import linear_sum_assignment
import importlib.util
spec=importlib.util.spec_from_file_location('h','r3_holo_d2_all.py'); h=importlib.util.module_from_spec(spec); spec.loader.exec_module(h)

def rand_avg_kernel(masks, a, R, rng):
    Ss=[]
    for r in range(7):
        M=masks[r]; acc=np.zeros((a,a))
        for _ in range(R):
            p=h.sample_legal_perm(M, rng)
            for i,j in enumerate(p): acc[i,j]+=1.0/R
        Ss.append(acc)
    K=np.eye(a)
    for S in Ss: K=K@S
    return K

def analyze(code,a,d,name,R=200):
    C=[tuple(int(x) for x in w) for w in code]; rng=np.random.default_rng(1234+d)
    res=[]
    for ax in range(d):
        t0=time.time()
        Y,ap=h.bags_for_vec(C,ax,d); masks=h.legal_masks(Y,a)
        K=rand_avg_kernel(masks,a,R,rng)
        Ksym=0.5*(K+K.T); lam=float(np.min(np.linalg.eigvalsh(Ksym))); spec_lb=0.5*(1+lam)
        # dom cochain: layer 0: -1 on C_0, +1 on C_1, +1 elsewhere
        c0=set(); c1=set()
        for w in C:
            if w[ax]==0: c0.add(tuple(x for i,x in enumerate(w) if i!=ax))
            if w[ax]==1: c1.add(tuple(x for i,x in enumerate(w) if i!=ax))
        s=np.ones(a)
        for i,y in enumerate(Y[0]):
            if y in c0: s[i]=-1.0
        dom=float(0.5+0.5*(s@K@s)/a)
        # diagonal entry max (min over sigma <= value at -s etc); also compute gamma lower via eigen bound only
        res.append(dict(axis=ax, spec_lb=spec_lb, lam_min=lam, dom_ub=dom, bagsizes=[len(y) for y in Y]))
        print(f'{name} ax{ax}: spec_lb={spec_lb:.5f} lam={lam:.5f} dom_ub={dom:.5f} bags={[len(y) for y in Y]} t={time.time()-t0:.1f}s', flush=True)
    return res

if __name__=='__main__':
    c7_3=np.array([[0,1,1],[0,4,2],[0,4,4],[0,6,0],[0,6,5],[1,1,4],[1,1,6],[1,3,0],[1,6,3],[2,1,2],[2,3,3],[2,3,5],[2,5,6],[2,6,1],[3,0,4],[3,0,6],[3,2,0],[3,4,1],[3,5,4],[4,0,2],[4,2,5],[4,3,3],[4,4,6],[5,0,5],[5,1,0],[5,3,1],[5,5,2],[5,5,4],[5,6,0],[6,0,3],[6,2,3],[6,2,5],[6,4,6]],dtype=np.int16)
    j4=json.load(open('/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal/euler_d4_108.json')); d4=np.array(j4['vertices'],dtype=np.int16)
    j5=json.load(open('/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage5/track1b_q3/baseR5_data.json')); d5=np.array([[(v//(7**k))%7 for k in range(5)] for v in j5['I_tandon']],dtype=np.int16)
    out={}
    out['d3_33']=analyze(c7_3.tolist(),10,3,'d3_33',R=200)
    out['d4_108']=analyze(d4.tolist(),33,4,'d4_108',R=200)
    out['d5_367']=analyze(d5.tolist(),108,5,'d5_367',R=60)
    json.dump(out, open('r3_holonomy_mixture_randavg.json','w'), indent=1)
    print('saved')
