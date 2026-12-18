import itertools, sys
sys.setrecursionlimit(10000)

def vec_add(a,b): return tuple((x+y)%7 for x,y in zip(a,b))
def vec_sub(a,b): return tuple((x-y)%7 for x,y in zip(a,b))

B3 = set(itertools.product([0,1,6], repeat=3)) - {(0,0,0)}
print('|B3|', len(B3))

def line_independent(g):
    # g in Z7^3 nonzero; returns True if cyclic line <g> is independent
    for k in range(1,7):
        v=tuple((k*x)%7 for x in g)
        if v in B3: return False
    return True

def quotient_graph(g):
    # find a nonzero coordinate of g, use linear functional phi(e_i)=1 for that coordinate; 
    # coset canonical: subtract x_i*g from x
    pivot = next(i for i,x in enumerate(g) if x!=0)
    inv=pow(g[pivot],-1,7)
    # canonical rep in quotient: map x -> x - x[pivot]*inv*g, then read the other coordinates via a complement basis
    # simpler: enumerate cosets directly
    coset_of={}
    reps=[]
    for x in itertools.product(range(7), repeat=3):
        if x in coset_of: continue
        cid=len(reps); reps.append(x)
        for k in range(7):
            y=tuple((x[i]+k*g[i])%7 for i in range(3))
            coset_of[y]=cid
    assert len(reps)==49
    # adjacency: cosets i,j adjacent if some x in coset_i, y in coset_j have x-y in B3
    D=set()
    for d in B3:
        D.add(coset_of[d])
    # Cayley graph on quotient group: but we have coset ids from reps; build adjacency by checking B3 translates
    adj=[set() for _ in range(49)]
    for cid, rep in enumerate(reps):
        for d in B3:
            y=vec_add(rep,d)
            cj=coset_of[y]
            if cj!=cid: adj[cid].add(cj)
    return adj

def independence_poly_up_to(adj, maxsize):
    N=len(adj)
    # count independent sets by size (<= maxsize) via recursive include/exclude with bitsets
    adjbits=[0]*N
    for i in range(N):
        for j in adj[i]: adjbits[i]|=1<<j
    count=[0]*(maxsize+1)
    # recursive
    def rec(allowed, size):
        if size>maxsize: return
        if allowed==0:
            count[size]+=1; return
        lsb=allowed&-allowed; v=lsb.bit_length()-1
        rec(allowed^lsb, size)
        rec(allowed & ~lsb & ~adjbits[v], size+1)
    rec((1<<N)-1, 0)
    return count

g=(1,2,3)
print('line indep?', line_independent(g))
adj=quotient_graph(g)
print('degs', sorted(set(len(a) for a in adj)))
cnt=independence_poly_up_to(adj, 4)
print('counts by #lines k=0..4:', cnt)
L=sum(((-1)**(7*k-1))*cnt[k] for k in range(1,5))
print('L(g)=', L)
# also compute for all g in a projective direction set: take all 342 nonzero g, group by direction (first nonzero normalized to 1)
dirs={}
for g in itertools.product(range(7), repeat=3):
    if g==(0,0,0): continue
    # canonical direction: first nonzero -> 1
    for i,x in enumerate(g):
        if x!=0:
            inv=pow(x,-1,7); can=tuple((y*inv)%7 for y in g); break
    dirs.setdefault(can, []).append(g)
print('num directions', len(dirs))
