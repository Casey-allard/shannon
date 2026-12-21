"""Fast bitset randomized greedy / local search for independent sets in Q_H^2 (Z7^4 Cayley)."""
import random, json, sys, time, itertools
p=7
B3=[(x,y,z) for x in (-1,0,1) for y in (-1,0,1) for z in (-1,0,1) if (x,y,z)!=(0,0,0)]
def quotient_rep(v,H):
    v0=v[0]%7; return ((v[1]-v0*H[1])%7,(v[2]-v0*H[2])%7)
def conn_set(H): return sorted(set(quotient_rep(x,H) for x in B3))
def strong_square_conn(S):
    S0=[(0,0)]+list(S); T=set()
    for a in S0:
        for b in S0:
            if a==(0,0) and b==(0,0): continue
            T.add((a[0],a[1],b[0],b[1]))
    return sorted(T)
def encode(c): return c[0]*343+c[1]*49+c[2]*7+c[3]
def decode(i):
    a=i//343; r=i%343; b=r//49; r%=49; c=r//7; d=r%7; return (a,b,c,d)

def build_adj_bits(T, n=2401):
    # adjacency bitmask (open neighborhood) for each vertex
    adj=[]
    # Precompute shifts for each d by encoding? just loop
    for v in range(2401):
        x=decode(v); m=0
        for d in T:
            w=((x[0]+d[0])%7)*343+((x[1]+d[1])%7)*49+((x[2]+d[2])%7)*7+((x[3]+d[3])%7)
            m |= 1<<w
        adj.append(m)
    return adj

def greedy(adj, rng):
    n=len(adj); avail=(1<<n)-1; chosen=[]
    while avail:
        # pick random available
        # list all set bits
        bits=[]; a=avail
        while a:
            lsb=a&-a; bits.append(lsb.bit_length()-1); a^=lsb
        v=rng.choice(bits)
        chosen.append(v)
        avail &= ~(adj[v] | (1<<v))
    return chosen

def greedy_min_deg(adj, rng, noise=0.0):
    n=len(adj); avail=(1<<n)-1; chosen=[]
    while avail:
        # sample random subset maybe; compute degree among avail for vertices
        bestv=None; bestscore=-1e18
        a=avail; cnt=0
        # evaluate all vertices? expensive but do random sample of available bits
        bits=[]; aa=avail
        while aa:
            lsb=aa&-aa; bits.append(lsb.bit_length()-1); aa^=lsb
        sample=bits if len(bits)<=300 else rng.sample(bits,300)
        for v in sample:
            deg=(adj[v]&avail).bit_count()
            # UCB style random tie
            score=-deg+rng.random()*noise
            if score>bestscore: bestscore=score; bestv=v
        v=bestv
        chosen.append(v); avail &= ~(adj[v] | (1<<v))
    return chosen

def main(trials=300, seed=1):
    H=(1,2,3); S=conn_set(H); T=strong_square_conn(S)
    assert len(T)==728
    t=time.time(); adj=build_adj_bits(T); print("built adj",round(time.time()-t,1),flush=True)
    rng=random.Random(seed); best=[]
    for tr in range(trials):
        if tr%3==0: ch=greedy(adj,rng)
        else: ch=greedy_min_deg(adj,rng,noise=rng.choice([0.0,0.5,1.0,2.0]))
        if len(ch)>len(best):
            best=ch
            print("trial",tr,"best",len(best),flush=True)
            with open('outputs/qh2_fast_best.json','w') as f:
                json.dump({"size":len(best),"set":[[*decode(v)] for v in best],"H":list(H)},f)
    print("final best",len(best),"time",round(time.time()-t,1))
if __name__=="__main__":
    main(int(sys.argv[1]) if len(sys.argv)>1 else 200, int(sys.argv[2]) if len(sys.argv)>2 else 1)
