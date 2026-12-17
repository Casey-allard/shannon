import itertools, json
from collections import Counter, defaultdict

def build(n):
    V = [(a,b) for a in range(n) for b in range(n)]
    idx = {v:i for i,v in enumerate(V)}
    N=len(V)
    adj=[0]*N
    for i,(a,b) in enumerate(V):
        for j,(c,d) in enumerate(V):
            if i==j: continue
            da=(c-a)%n; db=(d-b)%n
            if da in (0,1,n-1) and db in (0,1,n-1): adj[i]|=1<<j
    return V, idx, adj

def is_indep_mask(mask, adj):
    m=mask
    while m:
        lsb=m&-m; v=lsb.bit_length()-1
        if adj[v] & mask: return False
        m^=lsb
    return True

def orbit_partition(n, g, V, idx):
    # orbits of translation by g on Z_n^2
    seen=set(); orbits=[]
    for v in V:
        if v in seen: continue
        orb=[]; cur=v
        while cur not in seen:
            seen.add(cur); orb.append(cur)
            cur=((cur[0]+g[0])%n, (cur[1]+g[1])%n)
        orbits.append(orb)
    return orbits

def L_value(n, g, V, idx, adj):
    orbs = orbit_partition(n,g,V,idx)
    orbit_masks=[sum(1<<idx[v] for v in o) for o in orbs]
    # check each orbit independent
    good=[i for i,om in enumerate(orbit_masks) if is_indep_mask(om, adj)]
    # conflict graph among good orbits
    conflicts={i:set() for i in good}
    for ai,i in enumerate(good):
        for j in good[ai+1:]:
            if not is_indep_mask(orbit_masks[i]|orbit_masks[j], adj):
                conflicts[i].add(j); conflicts[j].add(i)
    # enumerate independent sets of conflict graph (<=7 vertices)
    total=0
    def rec(k, chosen, allowed):
        nonlocal total
        if k==len(good):
            if chosen:
                size=sum(len(orbs[good[i]]) for i in chosen)
                total += (-1)**(size-1)
            return
        i=good[k]
        rec(k+1, chosen, allowed)
        if i in allowed:
            rec(k+1, chosen+[i], allowed - conflicts[i])
    rec(0,[],set(good))
    return total, len(good), len(orbs)

for n in (5,7):
    V, idx, adj = build(n)
    print('=== n', n)
    vals=defaultdict(list)
    for a in range(n):
        for b in range(n):
            g=(a,b)
            L,ng,no = L_value(n,g,V,idx,adj)
            if g==(0,0):
                print('identity L(1) =', L)
            else:
                vals[L].append(g)
    for L,gs in vals.items():
        print('L=',L,'count',len(gs),'sample',gs[:3])
    # character decomposition for n
    from cmath import exp, pi
    if n==7:
        # characters chi_u(g)=exp(2pi i (u.g)/7)
        tr={}
        for a in range(n):
            for b in range(n):
                g=(a,b)
                L,_,_=L_value(n,g,V,idx,adj)
                tr[g]=1-L   # trace on H_3 (assuming H_1=0; n=7 case)
        # decompose tr over 49 characters
        mult={}
        for u in range(n):
            for v in range(n):
                z=sum(tr[(a,b)]*exp(-2j*pi*(u*a+v*b)/n) for a in range(n) for b in range(n))/ (n*n)
                m=round(z.real)
                assert abs(z-m)<1e-6, (u,v,z)
                mult[(u,v)]=m
        print('character multiplicities on H_3:')
        from collections import Counter as C
        print(C(mult.values()))
        for k,m in sorted(mult.items()):
            print(k,m)
        print('sum mult =', sum(mult.values()))
