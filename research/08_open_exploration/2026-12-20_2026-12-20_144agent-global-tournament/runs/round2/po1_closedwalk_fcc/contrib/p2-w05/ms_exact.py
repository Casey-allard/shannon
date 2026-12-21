from fractions import Fraction
import itertools

def path(n):
    E=set()
    for i in range(n-1): E.add((i,i+1)); E.add((i+1,i))
    return E
def solve_linear(M,rhs):
    n=len(M)
    aug=[[Fraction(M[i][j]) for j in range(n)]+[Fraction(rhs[i])] for i in range(n)]
    for col in range(n):
        piv=None
        for k in range(col,n):
            if aug[k][col]!=0: piv=k; break
        if piv is None: return None
        aug[col],aug[piv]=aug[piv],aug[col]
        pv=aug[col][col]
        aug[col]=[x/pv for x in aug[col]]
        for k in range(n):
            if k!=col and aug[k][col]!=0:
                f=aug[k][col]
                aug[k]=[aug[k][j]-f*aug[col][j] for j in range(n+1)]
    return [aug[i][n] for i in range(n)]
def inv(M):
    n=len(M)
    cols=[]
    for j in range(n):
        e=[0]*n; e[j]=1
        cols.append(solve_linear(M,e))
    if any(c is None for c in cols): return None
    return [[cols[j][i] for j in range(n)] for i in range(n)]

def q_subset(n,E,S,t=Fraction(4,7)):
    k=len(S)
    M=[[Fraction(1) if i==j else (t if (S[i],S[j]) in E else Fraction(0)) for j in range(k)] for i in range(k)]
    Mi=inv(M)
    if Mi is None: return None
    y=[sum(Mi[i][j] for j in range(k)) for i in range(k)]
    Ssum=sum(y)
    if Ssum==0: return None
    x=[yi/Ssum for yi in y]
    if any(xi<0 for xi in x): return None
    # stationarity Mx = (1/Ssum) 1; q=1/Ssum
    return Fraction(1,1)/Ssum, x

def q_global(n,E,t=Fraction(4,7)):
    best=None; bestinfo=None
    for k in range(1,n+1):
        for S in itertools.combinations(range(n),k):
            r=q_subset(n,E,S,t)
            if r is None: continue
            q,x=r
            if best is None or q<best:
                best=q; bestinfo=(S,x)
    return best,bestinfo

for n in [3,6]:
    E=path(n)
    q,info=q_global(n,E)
    print('n',n,'global q=',q,float(q),'phi=',1/q,float(1/q) if False else '', 'support',info[0],'x',[str(x) for x in info[1]])
    # print all interior feasible candidates sorted
    cands=[]
    for k in range(1,n+1):
        for S in itertools.combinations(range(n),k):
            r=q_subset(n,E,S)
            if r:
                cands.append((r[0],S))
    cands.sort()
    print('top candidates',[(str(qq),S) for qq,S in cands[:8]])
