"""Exact search over all transpositions of one three-note phrase."""
from itertools import product, combinations_with_replacement

if not __debug__:
    raise RuntimeError('Assertions required')

V=list(product(range(7),repeat=3))
ternary=list(product([-1,0,1],repeat=3))


def graph(direction):
    bad={tuple((s*i+a)%7 for i,a in zip(direction,t))
         for s in (0,2,3,4,5) for t in ternary}
    if any(all((s*i)%7 in (0,1,6) for i in direction) for s in (2,3)):
        return None
    return [sum(1<<j for j,y in enumerate(V)
                if tuple((a-b)%7 for a,b in zip(x,y)) not in bad) for x in V]


def search(adj, mask, k):
    if k==0:
        return []
    if mask.bit_count()<k:
        return None
    left=mask
    order=[]
    c=0
    # Greedily color compatibility. Each prefix uses at most c colors.
    while left:
        pool=left
        c+=1
        while pool:
            b=pool&-pool
            i=b.bit_length()-1
            pool^=b
            pool&=~adj[i]
            left^=b
            order.append((c,i))
    for c,i in reversed(order):
        if c<k:
            return None
        res=search(adj,mask&adj[i],k-1)
        if res is not None:
            return [i]+res
        mask^=1<<i
    return None


def verify(direction,base):
    for a,b in product(range(7),repeat=2):
        if (a-b)%7 in (1,6):
            continue
        for x,y in product(base,repeat=2):
            if a==b and x==y:
                continue
            assert any((v-w+(a-b)*s)%7 in (2,3,4,5)
                       for v,w,s in zip(x,y,direction))


def main():
    valid=0
    for direction in combinations_with_replacement(range(4),3):
        adj=graph(direction)
        if adj is None:
            continue
        valid+=1
        # Equal open neighborhoods cannot be joined. Retain one of each.
        reps=sum(1<<i for i in {v:i for i,v in enumerate(adj)}.values())
        mask=adj[0]&reps
        goal=7 if direction==(0,2,3) else 9 if direction[0]==2 else 10
        assert search(adj,mask,goal) is None
        x=search(adj,mask,goal-1)
        assert x is not None
        base=[V[i] for i in [0]+x]
        verify(direction,base)
        print(direction,goal,base)
    assert valid==13
    assert 55496**5*10000**2 < 2295**2*100000**5
    assert 7**5*10000**6*100**3 > 14590**6*1203**3
    print('PASS 13 admissible directions, no eleven. Degree base exceeds 12.03.')


if __name__=='__main__':
    main()
