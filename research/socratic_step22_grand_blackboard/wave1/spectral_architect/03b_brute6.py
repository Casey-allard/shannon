import itertools, json
import importlib.util, sys
spec=importlib.util.spec_from_file_location("m","03_minrank.py")
# avoid running main: copy funcs by exec of prefix? simpler: reimplement quick

def cyc_dist(a,b):
    d=(a-b)%5; return min(d,5-d)

def class_graph(n, counts):
    letters=[]
    for i,c in enumerate(counts): letters += [i]*c
    words=sorted(set(itertools.permutations(letters)))
    N=len(words); nonedge=set()
    for i in range(N):
        for j in range(i+1,N):
            if not all(cyc_dist(words[i][t], words[j][t])<=1 for t in range(n)):
                nonedge.add((i,j))
    E=[(i,j) for i in range(N) for j in range(i+1,N) if (i,j) not in nonedge]
    return words, sorted(nonedge), E

def rank_mod(M,p):
    A=[[x%p for x in r] for r in M]; n=len(A); m=len(A[0]); r=0
    for c in range(m):
        piv=next((i for i in range(r,n) if A[i][c]%p), None)
        if piv is None: continue
        A[r],A[piv]=A[piv],A[r]; inv=pow(A[r][c],p-2,p)
        A[r]=[(x*inv)%p for x in A[r]]
        for i in range(n):
            if i!=r and A[i][c]%p:
                f=A[i][c]; A[i]=[(A[i][j]-f*A[r][j])%p for j in range(m)]
        r+=1
    return r

def brute(N, nonedge, E, p):
    free=[(i,i) for i in range(N)]+E; nf=len(free); best=N+1; cnt=0
    for ass in itertools.product(range(p), repeat=nf):
        M=[[0]*N for _ in range(N)]
        for (i,j),v in zip(free,ass): M[i][j]=v; M[j][i]=v
        if any(M[i][i]%p==0 for i in range(N)): continue
        r=rank_mod(M,p); cnt+=1
        if r<best: best=r
    return best,cnt

for c in ([0,0,1,1,1],[0,1,0,1,1],[1,0,0,1,1],[1,0,1,0,1]):
    words,nonedge,E=class_graph(3,c)
    print("type",c,"N",len(words),"E",len(E))
    for p in (2,3):
        b,cnt=brute(len(words),nonedge,E,p)
        print("   p",p,"minrank",b,"(tests",cnt,")")
