"""Exclude size 24 on the square of the 23-difference melody board."""
from itertools import combinations_with_replacement, product

if not __debug__:
    raise RuntimeError('Assertions required')

V = list(product(range(7), repeat=2))
B = [(0,1), (1,-1), (1,1)]


def move(x,y,k=1):
    return tuple((a+k*b)%7 for a,b in zip(x,y))


def near(x,y):
    i,j = [min(t,7-t) for t in move(x,y,-1)]
    return i<=2 and i+j<=3


def edges(S):
    return [sum(1<<j for j,x in enumerate(S) if x!=y and near(x,y)) for y in S]


def possible(A,B,masks):
    if not masks:
        return True
    i = min(masks,key=lambda t:masks[t].bit_count())
    choices = masks[i]
    while choices:
        bit = choices & -choices
        choices ^= bit
        j = bit.bit_length()-1
        new = {k: m & ~bit & (~B[j] if (A[i]>>k)&1 else -1)
               for k,m in masks.items() if k!=i}
        if 0 not in new.values() and possible(A,B,new):
            return True
    return False


def supports():
    col = dict.fromkeys(V,0)
    for offsets in product(range(7),repeat=3):
        x = (0,0)
        for b,k in zip(B,offsets):
            x = move(x,b,k)
        col[x] += (-1)**sum(offsets)
    cols = [[col[move(v,x,-1)] for v in V] for x in V]
    for ids in combinations_with_replacement(range(49),3):
        a,b,c,d = [cols[i] for i in (0,*ids)]
        num = [4-w-x-y-z for w,x,y,z in zip(a,b,c,d)]
        if all(t>=0 and t%8==0 for t in num):
            assert set(num)=={0,8} and sum(num)==24*8
            yield [v for v,t in zip(V,num) if t]


sets = list(supports())
assert len(sets)==6
for A,Bmatrix in product(map(edges,sets),repeat=2):
    assert not possible(A,Bmatrix,dict.fromkeys(range(24),2**24-1))
print('PASS six normalized supports, all 36 bijection tests excluded')
