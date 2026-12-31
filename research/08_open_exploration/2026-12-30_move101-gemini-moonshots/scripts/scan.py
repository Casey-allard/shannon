"""Enumerate saturated input assignments to the BINOMIAL square.
All final spectral upper tests use integer fraction-free elimination.
"""
from itertools import product
if not __debug__:
    raise ValueError("Assertions required")

cells = "03 11 24 32 40 60 30 51 26 52 16 53 05 44 45 65 56".split()
V = [tuple(map(int, c)) for c in cells]
adj = [{j for j,q in enumerate(V) if i!=j and
        all((x-y)%7 in (0,1,6) for x,y in zip(p,q))}
       for i,p in enumerate(V)]
assert [i for i,e in enumerate(adj) if not e] == list(range(4))


def color(c):
    if len(c)==13:
        yield [c[j] for j in range(4,17)]
        return
    v = max((j for j in range(4,17) if j not in c),
            key=lambda j:len(adj[j]&c.keys()))
    prev = adj[v]&c.keys()
    assert prev
    for a in range(7):
        if all((a-c[j])%7 in (1,6) for j in prev):
            yield from color(c | {v:a})


def below(M, num, den):
    A = [[(num if i==j else 0)-den*x for j,x in enumerate(row)]
         for i,row in enumerate(M)]
    last = 1
    for k in range(8):
        pivot = A[k][k]
        if pivot<=0:
            return False
        for i in range(k+1,8):
            row=A[i]
            z=row[k]
            for j in range(k+1,8):
                row[j]=(row[j]*pivot-z*A[k][j])//last
        last=pivot
    return True


def scan(num, den):
    n=0
    colors=list(color({4:0,6:1}))
    assert 6 in adj[4]
    assert colors == [[i//2 for i in range(13)]]
    assert all((colors[0][i-4]-colors[0][j-4])%7 in (1,6)
               for i in range(4,17) for j in adj[i])
    print("normalized colorings", len(colors), flush=True)
    for col,axis,sign,r in product(colors,(0,1),(1,-1),range(7)):
        dest = [1+(sign*p[axis]+r)%7 for p in V]
        M=[[0]*8 for _ in range(8)]
        for i in range(1,8):
            M[i][0]=1
        for i,j in zip(col,dest[4:]):
            M[1+i][j]+=1
        for choice in product(range(8),repeat=4):
            for i,j in zip(choice,dest):
                M[i][j]+=1
                if i:
                    M[1+i%7][j]+=1
            n+=1
            if not below(M,num,den):
                print("candidate",n,col,axis,sign,r,choice,M,flush=True)
                raise AssertionError("spectral test failed")
            for i,j in zip(choice,dest):
                M[i][j]-=1
                if i:
                    M[1+i%7][j]-=1
    assert n == 114688
    print("strictly below",num,den,"tested",n,flush=True)


if __name__=="__main__":
    scan(316424794, 100000000)
