import time, itertools

n=7
V=[(a,b) for a in range(7) for b in range(7)]
idx={v:i for i,v in enumerate(V)}
N=49
adj=[0]*N
for i,(a,b) in enumerate(V):
    for j,(c,d) in enumerate(V):
        if i==j: continue
        da=(c-a)%7; db=(d-b)%7
        if da in (0,1,6) and db in (0,1,6): adj[i]|=1<<j

sets_by_size={k:[] for k in range(11)}
def rec(allowed, cur, size):
    if allowed==0:
        sets_by_size[size].append(cur); return
    lsb=allowed&-allowed; v=lsb.bit_length()-1
    rec(allowed^lsb, cur, size)
    rec(allowed & ~lsb & ~adj[v], cur|lsb, size+1)
t0=time.time()
rec((1<<N)-1, 0, 0)
print('enum time', round(time.time()-t0,2), flush=True)
for k in range(11): print(k, len(sets_by_size[k]), flush=True)
assert all(len(set(sets_by_size[k]))==len(sets_by_size[k]) for k in range(11))

indices=[{m:i for i,m in enumerate(sets_by_size[k])} for k in range(11)]

def boundary_ids(mask, k):
    ids=[]
    m=mask
    while m:
        lsb=m&-m
        ids.append(indices[k][mask^lsb])
        m^=lsb
    return ids

def rank_mod2(k):
    t=time.time()
    nrows=len(sets_by_size[k]); ncols=len(sets_by_size[k+1])
    basis={}
    rank=0
    for cidx in range(ncols):
        mask=sets_by_size[k+1][cidx]
        ids=boundary_ids(mask, k)
        v=0
        for r in ids: v|=1<<r
        while v:
            lsb=v&-v; r=lsb.bit_length()-1
            b=basis.get(r)
            if b is None:
                basis[r]=v; rank+=1; break
            v^=b
    dt=time.time()-t
    print('k',k,'nrows',nrows,'ncols',ncols,'rank',rank,'time',round(dt,2),'basis',len(basis), flush=True)
    return rank

for k in range(1,10):
    rank_mod2(k)
print('DONE', flush=True)
