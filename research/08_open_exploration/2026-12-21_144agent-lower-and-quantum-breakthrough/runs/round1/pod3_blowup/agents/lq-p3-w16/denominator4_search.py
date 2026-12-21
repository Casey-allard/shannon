import itertools, time

def rref_bases(n,k,p=7):
    # yields tuple of k rows (length n)
    for piv in itertools.combinations(range(n),k):
        nonp=[j for j in range(n) if j not in piv]
        # free positions: for row i, nonpivot cols > piv[i]
        free=[(i,j) for i in range(k) for j in nonp if j>piv[i]]
        for vals in itertools.product(range(p), repeat=len(free)):
            M=[[0]*n for _ in range(k)]
            for i,c in enumerate(piv): M[i][c]=1
            for (i,j),v in zip(free,vals): M[i][j]=v
            yield [tuple(r) for r in M]

def in_set_small(v):
    # |v_i|<=1 cyclic mod 7
    return all(x in (0,1,6) for x in v)

def linear_combo(M, coeffs, p=7):
    d=len(M[0]); out=[]
    for j in range(d):
        s=0
        for a,row in zip(coeffs,M): s+=a*row[j]
        out.append(s%p)
    return tuple(out)

def gmask(w):
    # bit i set if w_i not in {0,1,6}
    m=0
    for i,x in enumerate(w):
        if x not in (0,1,6): m|=1<<i
    return m

def subspaces_of_F2(n,k):
    # all k-dim subspaces as frozenset masks (nonzero elements bitmasks), return bitmask over 2^n
    # generate RREF over F2
    res=[]
    for piv in itertools.combinations(range(n),k):
        nonp=[j for j in range(n) if j not in piv]
        free=[(i,j) for i in range(k) for j in nonp if j>piv[i]]
        for vals in itertools.product((0,1), repeat=len(free)):
            rows=[0]*k
            for i,c in enumerate(piv): rows[i]|=1<<c
            for (i,j),v in zip(free,vals):
                if v: rows[i]|=1<<j
            # span: all xor combos
            elems=set()
            for coeff in range(1<<k):
                x=0
                for i in range(k):
                    if coeff>>i &1: x^=rows[i]
                elems.add(x)
            elems.discard(0)
            mask=0
            for x in elems: mask|=1<<x
            res.append(mask)
    return res

t0=time.time()
n=5
sub3=subspaces_of_F2(n,3)
print('subspaces dim3 of F2^5:',len(sub3),'gen time',time.time()-t0,flush=True)
cnt=0; avoid=0; found=[]
F5=list(itertools.product(range(7),repeat=5))
# precompute magnitude-2 words set? 
for M in rref_bases(5,2):
    cnt+=1
    # compute 48 nonzero combos
    words=[]
    bad=False
    for a,b in itertools.product(range(7),repeat=2):
        if a==0 and b==0: continue
        w=linear_combo(M,(a,b))
        if in_set_small(w): bad=True; break
        words.append(w)
    if bad: continue
    avoid+=1
    F=set(gmask(w) for w in words)
    F.discard(0)
    Fmask=0
    for x in F: Fmask|=1<<x
    hit=[s for s in sub3 if (s & Fmask)==0]
    if hit:
        found.append((M,len(F),len(hit)))
        print('FOUND dim2 code M=',M,'|F|=',len(F),'hits',len(hit),flush=True)
print('total dim2 subspaces',cnt,'avoiding',avoid,'found candidates',len(found),'time',time.time()-t0)
