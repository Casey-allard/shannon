import importlib.util, sys, time, itertools
import numpy as np
def load_mod(name,path):
    spec=importlib.util.spec_from_file_location(name,path); m=importlib.util.module_from_spec(spec); spec.loader.exec_module(m); return m
ev=load_mod('ev4','candidates/P2-W10-004_graphdep_omega_power_hole_lp/evaluate.py')
rng=np.random.default_rng(1)
best=None
t0=time.time(); tested=0
for n in (6,7,8):
    for trial in range(120):
        p=rng.uniform(0.25,0.75)
        A=np.zeros((n,n),dtype=bool)
        for i in range(n):
            for j in range(i+1,n):
                if rng.random()<p: A[i,j]=A[j,i]=True
        # must contain a C5 or C7 hole to be interesting
        if n>=5 and not ev.enumerate_induced_cycles(A,5) and not (n>=7 and ev.enumerate_induced_cycles(A,7)):
            continue
        al=ev.alpha_exact(A)
        v=ev.solve_lp(A,ev.clique_weight,ev.hole_weight,need_alpha=True)
        tested+=1
        if v < al-1e-9:
            print("FOUND n",n,"trial",trial,"alpha",al,"phi",v,"deficit",al-v)
            print("adj matrix:")
            for row in A.astype(int): print("".join(map(str,row)))
            best=(n,v,al); break
    if best: break
print("tested",tested,"time",time.time()-t0,"best",best)
