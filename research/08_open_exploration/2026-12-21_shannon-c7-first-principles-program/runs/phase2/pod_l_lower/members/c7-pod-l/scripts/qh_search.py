"""Lead: Q_H construction + randomized greedy/local search for alpha(Q_H^2)."""
import numpy as np, random, json, sys, time
p=7
B3=[(x,y,z) for x in (-1,0,1) for y in (-1,0,1) for z in (-1,0,1) if (x,y,z)!=(0,0,0)]
def quotient_rep(v,H): 
    v0=v[0]%7; return ((v[1]-v0*H[1])%7,(v[2]-v0*H[2])%7)
def conn_set(H):
    S=set(quotient_rep(x,H) for x in B3); return sorted(S)
def build_adj(S):
    idx={(u,v):u*7+v for u in range(7) for v in range(7)}
    A=np.zeros((49,49),dtype=np.int8)
    for u in range(7):
        for v in range(7):
            i=idx[(u,v)]
            for du,dv in S: A[i,idx[((u+du)%7,(v+dv)%7)]]=1
    return A
def strong_square_conn(S):
    S0=[(0,0)]+list(S)
    # differences of strong product adjacency from 0: all pairs (a,b) with a in S0, b in S0, not both 0
    T=set()
    for a in S0:
        for b in S0:
            if a==(0,0) and b==(0,0): continue
            T.add((a[0],a[1],b[0],b[1]))
    return sorted(T)

def greedy_mis(n, T, rng, trials=4000):
    # vertices Z7^n encoded as tuple; work with list of available vertices and candidate count
    # T symmetric nonzero set of forbidden differences
    Tset=set(T)
    verts=[]
    import itertools
    for v in itertools.product(range(7), repeat=n):
        verts.append(v)
    best=[]
    for tr in range(trials):
        avail=set(verts)
        chosen=[]
        while avail:
            # pick vertex maximizing degree in remaining conflict graph? compute greedy min-degree
            v=min(avail, key=lambda x: sum(1 for d in Tset if tuple((x[k]+d[k])%7 for k in range(n)) in avail))
            chosen.append(v)
            # remove v and its neighbors (x + T) from avail
            avail.discard(v)
            for d in Tset:
                avail.discard(tuple((v[k]+d[k])%7 for k in range(n)))
        if len(chosen)>len(best):
            best=chosen
            print("trial",tr,"best",len(best),flush=True)
            with open('outputs/qh2_search.json','w') as f: json.dump({"best":len(best),"set":[list(v) for v in best]},f)
    return best

if __name__=="__main__":
    H=(1,2,3)
    S=conn_set(H)
    A=build_adj(S)
    print("S size",len(S),"deg",A.sum(0)[0],"alpha check not here")
    T=strong_square_conn(S)
    print("T size",len(T))
    # search on Z7^4
    rng=random.Random(0)
    t=time.time()
    best=greedy_mis(4,T,rng,trials=int(sys.argv[1]) if len(sys.argv)>1 else 60)
    print("best size",len(best),"time",round(time.time()-t,1))
