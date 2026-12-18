import numpy as np, json, itertools, time
import importlib.util
spec=importlib.util.spec_from_file_location('h','r3_holo_d2_all.py'); h=importlib.util.module_from_spec(spec); spec.loader.exec_module(h)
spec2=importlib.util.spec_from_file_location('m','r3_holo_mixture_randavg.py'); m=importlib.util.module_from_spec(spec2); spec2.loader.exec_module(m)

def min_sigma(K, restarts=200, seed=0):
    a=K.shape[0]; Ks=0.5*(K+K.T); rng=np.random.default_rng(seed)
    best=1e9
    for t in range(restarts):
        s=rng.choice([-1.0,1.0],size=a)
        h=Ks@s; val=float(s@h); dg=np.diag(Ks)
        for _ in range(20000):
            d=-4.0*(s*h-dg)
            i=int(np.argmin(d))
            if d[i] >= -1e-12: break
            so=s[i]; s[i]=-so; val+=d[i]; h=h-2.0*so*Ks[:,i]
        if val<best: best=val
    return best

if __name__=='__main__':
    c7_3=np.array([[0,1,1],[0,4,2],[0,4,4],[0,6,0],[0,6,5],[1,1,4],[1,1,6],[1,3,0],[1,6,3],[2,1,2],[2,3,3],[2,3,5],[2,5,6],[2,6,1],[3,0,4],[3,0,6],[3,2,0],[3,4,1],[3,5,4],[4,0,2],[4,2,5],[4,3,3],[4,4,6],[5,0,5],[5,1,0],[5,3,1],[5,5,2],[5,5,4],[5,6,0],[6,0,3],[6,2,3],[6,2,5],[6,4,6]],dtype=np.int16)
    j4=json.load(open('/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal/euler_d4_108.json')); d4=np.array(j4['vertices'],dtype=np.int16)
    j5=json.load(open('/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage5/track1b_q3/baseR5_data.json')); d5=np.array([[(v//(7**k))%7 for k in range(5)] for v in j5['I_tandon']],dtype=np.int16)
    codes=[('d3_33',c7_3.tolist(),10,3,200),('d4_108',d4.tolist(),33,4,200),('d5_367',d5.tolist(),108,5,60)]
    out={}
    for name,code,a,d,R in codes:
        C=[tuple(int(x) for x in w) for w in code]; rng=np.random.default_rng(77)
        rr=[]
        for ax in range(d):
            Y,ap=h.bags_for_vec(C,ax,d); masks=h.legal_masks(Y,a)
            K=m.rand_avg_kernel(masks,a,R,rng)
            spec_lb=0.5*(1+float(np.min(np.linalg.eigvalsh(0.5*(K+K.T)))))
            ms=min_sigma(K,restarts=60,seed=ax)
            gamma=0.5+0.5*ms/a
            rr.append(dict(axis=ax,spec_lb=spec_lb,min_sigma=ms,gamma_lb=gamma))
            print(f'{name} ax{ax}: spec_lb {spec_lb:.5f} min_sigma {ms:.4f} gamma_lb {gamma:.5f}', flush=True)
        out[name]=rr
    json.dump(out, open('r3_holonomy_gamma_qubo.json','w'), indent=1)
    print('saved')