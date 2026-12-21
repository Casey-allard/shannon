"""Validate d6 B&B max independent set against brute force on random small graphs."""
import os, random, json
import probe_d6 as lib
HERE=os.path.dirname(os.path.abspath(__file__))

def brute(coords):
    m=len(coords); best=0
    for mask in range(1<<m):
        cs=[i for i in range(m) if (mask>>i)&1]
        if len(cs)<=best: continue
        ok=True
        for a in range(len(cs)):
            for b in range(a+1,len(cs)):
                if lib.conflicts(coords[cs[a]],coords[cs[b]]): ok=False;break
            if not ok: break
        if ok: best=len(cs)
    return best

rng=random.Random(20261220)
n_tests=0
for trial in range(25):
    m=rng.randint(1,11)
    coords=[tuple(rng.randrange(7) for _ in range(6)) for _ in range(m)]
    # include clustered coords to get dense conflict graphs sometimes
    if trial%2==0:
        base=[rng.randrange(7) for _ in range(6)]
        coords=[tuple((base[k]+rng.choice((-1,0,1)))%7 for k in range(6)) for _ in range(m)]
    a,_,timed=lib.make_mis_solver(coords,time_limit=10.0)
    b=brute(coords)
    assert not timed and a==b, (trial,a,b,coords)
    n_tests+=1
print("selftest passed:",n_tests,"random graphs, B&B == brute force")
# also validate d6_milp on one small instance
import d6_milp
coords=[tuple(rng.randrange(7) for _ in range(6)) for _ in range(10)]
a,_,exact,msg=d6_milp.alpha_milp(coords,time_limit=10.0)
b=brute(coords)
print("milp small test alpha",a,"brute",b,"exact",exact)
assert exact and a==b
print("MILP selftest passed")
