import itertools, time
from collections import Counter, defaultdict

def line_indep(g):
    for k in range(1,7):
        if tuple((k*x)%7 for x in g) in B3: return False
    return True

B3=set(itertools.product([0,1,6], repeat=3))-{(0,0,0)}

def quotient_adj(g):
    # canonical coset ids by first occurrence
    coset_of={}
    reps=[]
    for x in itertools.product(range(7), repeat=3):
        if x in coset_of: continue
        cid=len(reps); reps.append(x)
        for k in range(7):
            coset_of[tuple((x[i]+k*g[i])%7 for i in range(3))]=cid
    adj=[0]*49
    for cid,rep in enumerate(reps):
        m=0
        for d in B3:
            y=tuple((rep[i]+d[i])%7 for i in range(3))
            cj=coset_of[y]
            if cj!=cid: m|=1<<cj
        adj[cid]=m
    return adj

def poly_up_to(adj, maxsize):
    N=len(adj)
    cnt=[0]*(maxsize+1)
    # Use recursion with branch ordering: not important
    def rec(allowed, size):
        if allowed==0:
            cnt[size]+=1; return
        lsb=allowed&-allowed; v=lsb.bit_length()-1
        rec(allowed^lsb, size)
        if size<maxsize:
            rec(allowed & ~lsb & ~adj[v], size+1)
    rec((1<<N)-1, 0)
    return cnt

def canon_dir(g):
    for x in g:
        if x!=0:
            inv=pow(x,-1,7); return tuple((y*inv)%7 for y in g)

dirs=set()
for g in itertools.product(range(7), repeat=3):
    if g!=(0,0,0): dirs.add(canon_dir(g))
dirs=sorted(dirs)
print('num directions', len(dirs))
t0=time.time()
res={}
for i,gd in enumerate(dirs):
    adj=quotient_adj(gd)
    cnt=poly_up_to(adj,4)
    # L = sum_{k>=1} (-1)^(7k-1) cnt[k] = cnt1 - cnt2 + cnt3 - cnt4
    L=cnt[1]-cnt[2]+cnt[3]-cnt[4]
    res[gd]= (line_indep(gd), tuple(cnt), L)
print('time', time.time()-t0)
print('L distribution:', Counter(v[2] for v in res.values()))
print('good count:', sum(1 for v in res.values() if v[0]))
for gd,v in sorted(res.items(), key=lambda kv:(-kv[1][2], kv[0])):
    print(gd, 'good' if v[0] else 'bad', v[1], v[2])
