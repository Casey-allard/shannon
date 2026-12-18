"""03: Haemers/minrank of the n=2,3 type-class graphs T_P of C5^{\boxtimes n}."""
import itertools, json, math
import numpy as np
import scipy.linalg as sla

def cyc_dist(a,b):
    d=(a-b)%5; return min(d,5-d)

def class_graph(n, counts):
    letters=[]
    for i,c in enumerate(counts): letters += [i]*c
    words=sorted(set(itertools.permutations(letters)))
    N=len(words)
    nonedge=set()
    for i in range(N):
        for j in range(i+1,N):
            if not all(cyc_dist(words[i][t], words[j][t])<=1 for t in range(n)):
                nonedge.add((i,j))
    E=[(i,j) for i in range(N) for j in range(i+1,N) if (i,j) not in nonedge]
    return words, sorted(nonedge), E

def rank_mod(M, p):
    A=[[x%p for x in row] for row in M]; n=len(A); m=len(A[0]) if n else 0
    r=0
    for c in range(m):
        piv=None
        for i in range(r,n):
            if A[i][c]%p: piv=i; break
        if piv is None: continue
        A[r],A[piv]=A[piv],A[r]
        inv=pow(A[r][c], p-2, p)
        A[r]=[(x*inv)%p for x in A[r]]
        for i in range(n):
            if i!=r and A[i][c]%p:
                f=A[i][c]
                A[i]=[(A[i][j]-f*A[r][j])%p for j in range(m)]
        r+=1
        if r==n: break
    return r

def brute_minrank_p(N, nonedge, E, p):
    free=[(i,i) for i in range(N)]+E
    nf=len(free); best=None
    for ass in itertools.product(range(p), repeat=nf):
        M=[[0]*N for _ in range(N)]
        for (i,j),v in zip(free,ass): M[i][j]=v; M[j][i]=v
        if any(M[i][i]%p==0 for i in range(N)): continue
        r=rank_mod(M,p)
        if best is None or r<best: best=r
    return best

def minrank_random(N, nonedge, E, tries=2000):
    rng=np.random.default_rng(1)
    for r in range(1,N+1):
        for _ in range(tries):
            U=rng.normal(size=(N,r))
            rows=[]
            for (i,j) in nonedge:
                a=np.zeros(N*r); a[j*r:(j+1)*r]=U[i]; rows.append(a)
                b=np.zeros(N*r); b[i*r:(i+1)*r]=U[j]; rows.append(b)
            A=np.array(rows) if rows else np.zeros((0,N*r))
            ns=sla.null_space(A) if A.size else np.eye(N*r)
            if ns.shape[1]==0: continue
            c=rng.normal(size=ns.shape[1]); v=(c@ns.T).reshape(N,r)
            M=U@v.T
            if np.all(np.abs(np.diag(M))>1e-8):
                return r
    return None

def alpha_brute(adj):
    N=len(adj); best=0
    def rec(cand,size):
        nonlocal best
        if size+cand.bit_count()<=best: return
        if cand==0: best=max(best,size); return
        v=(cand&-cand).bit_length()-1
        rec(cand & ~(1<<v), size)
        nb=0
        for u in range(N):
            if adj[v][u]: nb|=1<<u
        rec(cand & ~(1<<v) & ~nb, size+1)
    rec((1<<N)-1,0); return best

def sig(N, E):
    adj=[[False]*N for _ in range(N)]
    for a,b in E: adj[a][b]=adj[b][a]=True
    best=None
    for perm in itertools.permutations(range(N)):
        s=tuple(tuple(perm[j] for j in range(N) if adj[perm[i]][j]) for i in range(N))
        if best is None or s<best: best=s
    return best

res={}
for n in (2,3):
    rows=[]
    for c in itertools.product(range(n+1), repeat=5):
        if sum(c)!=n: continue
        words, nonedge, E=class_graph(n,c); N=len(words)
        rows.append(dict(counts=list(c), N=N, sig=str(sig(N,E))))
    from collections import defaultdict
    groups=defaultdict(list)
    for r in rows: groups[r["sig"]].append(r["counts"])
    out=[]
    for sg, cs in groups.items():
        rep=cs[0]; words,nonedge,E=class_graph(n,rep); N=len(words)
        adj=[[False]*N for _ in range(N)]
        for a,b in E: adj[a][b]=adj[b][a]=True
        al=alpha_brute(adj)
        rec=dict(n=n, counts=rep, N=N, E=E, alpha=al, group_size=len(cs), all_counts=cs)
        if N<=3:
            rec["H_F2"]=brute_minrank_p(N, nonedge, E, 2)
            rec["H_F3"]=brute_minrank_p(N, nonedge, E, 3)
        if N<=6:
            rec["H_Q_rand"]=minrank_random(N, nonedge, E, tries=400)
        out.append(rec)
        print(n, rep, "N",N,"E",len(E),"alpha",al, "H2",rec.get("H_F2"),"H3",rec.get("H_F3"),"HQ",rec.get("H_Q_rand"), flush=True)
    res[n]=out

with open("results/03_minrank_typeclasses.json","w") as f: json.dump(res,f,indent=1)
