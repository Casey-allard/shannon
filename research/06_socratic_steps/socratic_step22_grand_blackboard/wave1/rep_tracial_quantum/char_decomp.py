
import itertools, numpy as np
from collections import defaultdict

def bn_elements(n):
    els=[]
    for p in itertools.permutations(range(n)):
        for s in itertools.product([1,-1], repeat=n):
            els.append((p,s))
    return els

def mul(g,h,n):
    # g: x_i -> s_i x_{p(i)} ; apply g after h? define action: (g.x)_i = s_i x[p[i]]
    p,s=g; q,t=h
    # (g.h).x_i = s_i (h.x)_{p_i} = s_i t_{p_i} x_{q_{p_i}}
    pp=tuple(q[p[i]] for i in range(n))
    ss=tuple(s[i]*t[p[i]] for i in range(n))
    return (pp,ss)

def cycle_type(g,n):
    p,s=g
    seen=[False]*n; pos=[]; neg=[]
    for i in range(n):
        if not seen[i]:
            l=0; prod=1; j=i
            while not seen[j]:
                seen[j]=True; l+=1; prod*=s[j]; j=p[j]
            (pos if prod==1 else neg).append(l)
    return tuple(sorted(pos)), tuple(sorted(neg))

def class_data(n):
    els=bn_elements(n)
    classes=defaultdict(list)
    for g in els: classes[cycle_type(g,n)].append(g)
    types=sorted(classes.keys())
    return els,types,classes

for n in (3,4):
    els,types,classes=class_data(n)
    print("n",n,"|G|",len(els),"#classes",len(types))
    # multiplication: build class algebra structure (not necessarily needed): get multiplication matrices in class basis by summing over products
    idx={t:i for i,t in enumerate(types)}
    # order elements so we can index
    el_index={g:i for i,g in enumerate(els)}
    # multiplication by class sum C_j on el basis: need to compute C_j * g for all g -> counts in class
    # then matrix M_j on class space: e_i -> C_j e_i (class sums) via structure constants N
    mult=np.zeros((len(types),len(types),len(types)))
    # compute structure constants: N_{i,j}^k = # pairs (a in C_i,b in C_j) with ab in C_k / |C_i|
    # brute force: for rep of class i, multiply by all b in class j, count resulting classes
    for i,t in enumerate(types):
        rep=classes[t][0]
        for j,u in enumerate(types):
            cnt=defaultdict(int)
            for b in classes[u]:
                cnt[cycle_type(mul(rep,b,n),n)]+=1
            for kk,c in cnt.items():
                mult[i,j,idx[kk]]=c
    # check commutation of multiplication matrices: M_j[k,i]=N_{i,j}^k
    Ms=[np.array([[mult[i,j,k] for i in range(len(types))] for k in range(len(types))],dtype=float) for j in range(len(types))]
    # simultaneous diagonalize: sum random combos
    rng=np.random.default_rng(0)
    R=sum(rng.normal()*M for M in Ms)
    w,V=np.linalg.eig(R)
    # check V diagonalizes all Ms
    err=max(np.max(np.abs(M@V - V*np.diag(np.diag(V.T@M@V)) )) for M in Ms)
    # R not symmetric; use V to get eigenvalues omega
    Vm=np.linalg.inv(V)
    omegas=[]; 
    # For each j: diag entries of V^-1 M_j V (should be diag)
    diagM=[np.diag(Vm@M@V) for M in Ms]
    # omega_lambda(C_j)
    ws=np.array(diagM).T  # [lambda, j] eigen of class sum
    sizes=np.array([len(classes[t]) for t in types])
    # d^2 = |G| / sum_j |w|^2/|C_j| ... check formula
    dd=np.abs(ws)**2/sizes
    d2=len(els)/dd.sum(axis=1)
    ds=np.sqrt(np.round(d2.real,6))
    print("  dims:",sorted(np.round(ds).astype(int).tolist()),"sum d^2",np.round(ds**2).sum())
    chis=ws*ds[:,None]/sizes[None,:]
    # permutation character on V and A for each class: fix count of a rep
    def isadj(x): return all(abs(c)<=1 for c in x) and any(c!=0 for c in x)
    V=list(itertools.product(range(-3,4), repeat=n))
    A=[x for x in V if not isadj(x)]
    def char_X(t, X):
        rep=classes[t][0]; p,s=rep
        cnt=0
        for x in X:
            y=tuple(s[i]*x[p[i]] for i in range(n))
            if y==x: cnt+=1
        return cnt
    for name,X in (("V",V),("A",A)):
        chiperm=np.array([char_X(t,X) for t in types])
        ms=(sizes*chiperm*chis).sum(axis=1)/len(els)
        print("  ",name,"multiplicities by irrep:",[(int(round(float(ds[i]))),round(float(np.real(ms[i])),2)) for i in range(len(types)) if np.real(ms[i])>0.01])
        print("   check sum m*d =", (ms*ds).sum(), "expected", len(X))
