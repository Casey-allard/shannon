import numpy as np, time, sys, json
sys.path.insert(0,'.')
from explore_submult import strong, q_multi, cycle, complement, path, petersen, T

def circ(n, dists):
    A=np.zeros((n,n),dtype=bool)
    for d in dists:
        for i in range(n):
            A[i,(i+d)%n]=True; A[(i+d)%n,i]=True
    return A
def frac(p,q):
    return circ(p,[d for d in range(1,p//2+1) if d<q])

lib={}
lib["C5"]=cycle(5); lib["C7"]=cycle(7); lib["Cbar7"]=complement(cycle(7)); lib["C9"]=cycle(9)
lib["Cbar9"]=complement(cycle(9)); lib["C11"]=cycle(11); lib["Cbar11"]=complement(cycle(11))
lib["Pet"]=petersen(); lib["CbarPet"]=complement(petersen())
lib["P6"]=path(6); lib["C4"]=cycle(4); lib["K4"]=(~np.eye(4,dtype=bool))
for p,q in [(10,3),(13,4),(14,4),(17,5),(11,3),(18,5),(8,2),(10,2),(12,3),(9,2)]:
    lib[f"E_{p}/{q}"]=frac(p,q)
    lib[f"barE_{p}/{q}"]=complement(frac(p,q))
# small circulants on 7,8,9 with connection sets
for n in [7,8,9,10,11]:
    for S in [[1],[1,2],[1,3],[1,2,3],[1,2,4]]:
        if max(S)<n/2:
            lib[f"circ{n}_{''.join(map(str,S))}"]=circ(n,S)
rng=np.random.default_rng(7)
lib["R8a"]=((rng.random((8,8))<0.4)&(rng.random((8,8))<0.4)); lib["R8a"]=np.triu(lib["R8a"],1); lib["R8a"]=lib["R8a"]|lib["R8a"].T
lib["R9a"]=np.triu(rng.random((9,9))<0.45,1); lib["R9a"]=lib["R9a"]|lib["R9a"].T
out={}
t0=time.time()
for name,A in lib.items():
    A=A.astype(bool); n=A.shape[0]
    M=np.eye(n)+T*A.astype(float)
    q,x=q_multi(M,n_starts=200,iters=6000,seed=11)
    out[name]={"n":n,"edges":int(A.sum()//2),"q":q,"phi":1/q,"support":int((x>1e-6).sum())}
    print(f"{name:14s} n={n:2d} e={int(A.sum()//2):3d} q={q:.12f} phi={1/q:.9f} supp={(x>1e-6).sum()}",flush=True)
print("elapsed",round(time.time()-t0,1))
json.dump(out,open("structured_q.json","w"),indent=2)
