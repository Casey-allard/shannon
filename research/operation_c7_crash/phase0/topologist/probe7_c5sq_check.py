import time
n=5
V=[(a,b) for a in range(n) for b in range(n)]
N=25
adj=[0]*N
for i,(a,b) in enumerate(V):
    for j,(c,d) in enumerate(V):
        if i==j: continue
        da=(c-a)%n; db=(d-b)%n
        if da in (0,1,n-1) and db in (0,1,n-1): adj[i]|=1<<j
sets_by_size={k:[] for k in range(7)}
def rec(allowed, cur, size):
    if allowed==0:
        sets_by_size[size].append(cur); return
    lsb=allowed&-allowed; v=lsb.bit_length()-1
    rec(allowed^lsb, cur, size)
    rec(allowed & ~lsb & ~adj[v], cur|lsb, size+1)
rec((1<<N)-1,0,0)
print([len(sets_by_size[k]) for k in range(7)])
indices=[{m:i for i,m in enumerate(sets_by_size[k])} for k in range(7)]
def rank_mod2(k):
    basis={}; rank=0
    for mask in sets_by_size[k+1]:
        v=0; m=mask
        while m:
            lsb=m&-m; v|=1<<indices[k][mask^lsb]; m^=lsb
        while v:
            lsb=v&-v; r=lsb.bit_length()-1
            b=basis.get(r)
            if b is None: basis[r]=v; rank+=1; break
            v^=b
    print('r',k,rank)
    return rank
rs={k:rank_mod2(k) for k in range(1,5)}
for k in range(1,5):
    print('beta',k, len(sets_by_size[k+1])-rs[k]-rs.get(k+1,0))
