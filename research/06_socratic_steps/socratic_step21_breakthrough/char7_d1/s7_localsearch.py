
import numpy as np, itertools, time
q=7
# reuse build/nullspace/rank from s4 by exec
src=open('/home/callard/shannon/research/06_socratic_steps/socratic_step21_breakthrough/char7_d1/s4_filtration.py').read()
exec(src.split("rng=np.random.default_rng(7)")[0])

rng=np.random.default_rng(11)

def circ_matrix(f,n):
    verts=np.array(list(itertools.product(range(q),repeat=n)),dtype=np.int64)
    d=(verts[:,None,:]-verts[None,:,:])%q
    flat=np.ravel_multi_index(d.reshape(-1,n).T,[q]*n)
    return f[flat].reshape(q**n,q**n)

for n in [2,3]:
    N,badidx,T,deg=build(n)
    C=np.zeros((len(badidx),N),dtype=np.int64)
    for j,b in enumerate(badidx): C[j,b]=1
    F0=nullspace_mod(C,7)
    Mk=(T[deg<6]@F0.T)%7
    ns=nullspace_mod(Mk,7)
    print("n",n,"dim k>=6 subspace",ns.shape[0],flush=True)
    Fsub=(ns@F0)%7
    # local search: coords co -> f = co @ Fsub ; require f[0]!=0
    def rank_of(co):
        f=(co@Fsub)%7
        if f[0]==0: return None
        f=(f*pow(int(f[0]),5,7))%7
        return rank_mod(circ_matrix(f,n),7)
    # 8 random restarts: sample random co, then coordinate descent
    best=10**9
    t0=time.time()
    for restart in range(8):
        co=rng.integers(0,7,size=ns.shape[0])
        r0=rank_of(co)
        # hill climb: try changing one coordinate at a time to all 6 other values
        cur=r0; improved=True
        it=0
        while improved and it<200:
            improved=False; it+=1
            order=rng.permutation(ns.shape[0])
            for j in order:
                old=co[j]
                for v in range(7):
                    if v==old: continue
                    co[j]=v
                    r=rank_of(co)
                    if r is not None and r<cur:
                        cur=r; improved=True; old=v
                        break
                co[j]=old if not improved else old  # placeholder
                if improved: break
            # recompute cur properly
        # simpler: random restarter: random perturbations
        best=min(best,cur)
        print("n",n,"restart",restart,"rank",cur,"best",best,"time",round(time.time()-t0,1),flush=True)
        if best<= (5 if n==2 else 100): pass
    print("n",n,"best local-search rank",best,flush=True)
