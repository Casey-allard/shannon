#!/usr/bin/env python3
r"""D-trie/prefix DP for uniform K^perp of hitting subspace K<=F7^n, n<=12.
D=K^perp cap {0,+-1}^n; weights W_d=U1^{wt(d)}/Z; sequential collisions."""
import itertools,math,functools
import numpy as np
P=7; U1=1/(2*math.cos(math.pi/7)); LN=math.log(1/U1)
@functools.lru_cache(maxsize=None)
def phi_round(Cr):
    C=min(1.0,max(1.0/7.0,float(Cr))); best=float('inf')
    for m in range(1,8):
        if abs(C-1.0/m)<1e-12: best=min(best,math.log(m))
        if m==1: continue
        for k in range(1,m):
            pp=k/m; var=C/m-1.0/(m*m)
            if var<-1e-14: continue
            var=max(0.0,var); d=math.sqrt(var/(pp*(1.0-pp))); b=1.0/m+(1.0-pp)*d; a=1.0/m-pp*d
            if a<-1e-12 or b<-1e-12: continue
            a=max(a,0.0); b=max(b,0.0); H=-(k*b*math.log(b) if b>0 else 0.0)
            if a>0: H-=((m-k)*a*math.log(a))
            best=min(best,H)
    return best
def phi(C): return phi_round(round(float(C),11))
def eval_D(D):
    n=len(D[0]); weights=[U1**sum(1 for x in d if x!=0) for d in D]; Z=sum(weights); r=[w/Z for w in weights]
    EC=[0.0]*n; Eneg=[0.0]*n; Ephi=[0.0]*n
    for i in range(n):
        groups={}
        for d,w in zip(D,r):
            key=(d[:i],d[i]); groups[key]=groups.get(key,0.0)+w
        prefs=set(k[0] for k in groups)
        for pref in prefs:
            mass=sum(v for (pp,a),v in groups.items() if pp==pref)
            if mass<=0: continue
            C=sum((v/mass)**2 for (pp,a),v in groups.items() if pp==pref)
            EC[i]+=mass*C; Eneg[i]+=mass*(-math.log(C)); Ephi[i]+=mass*phi(C)
    target=sum(w*sum(1 for x in d if x!=0) for d,w in zip(D,weights))/Z*LN
    return {'n':n,'Dsize':len(D),'EC':EC,'E_neg':Eneg,'E_phi':Ephi,'target':target,'R_J':float(-sum(math.log(c) for c in EC)-target),'R2':float(sum(Eneg)-target),'R_phi':float(sum(Ephi)-target)}
def hitting(rows,n):
    k=len(rows)
    for coeffs in itertools.product(range(P),repeat=k):
        if not any(coeffs): continue
        v=[sum(coeffs[a]*rows[a][i] for a in range(k))%P for i in range(n)]
        if not any(x in (3,4) for x in v): return False
    return True
def D_kernel(rows,n):
    """rows basis of K<=F7^n; return D=K^perp cap {0,+-1}^n."""
    Dn=list(itertools.product([0,1,6],repeat=n)); out=[]
    for d in Dn:
        if all(sum(r[i]*d[i] for i in range(n))%P==0 for r in rows): out.append(d)
    return out
def rank_mod(rows,n):
    A=[list(r) for r in rows]; m=len(A); col=0; rank=0
    for col in range(n):
        piv=None
        for r in range(rank,m):
            if A[r][col]%P: piv=r; break
        if piv is None: continue
        A[rank],A[piv]=A[piv],A[rank]; inv=pow(A[rank][col],-1,P); A[rank]=[(x*inv)%P for x in A[rank]]
        for r in range(m):
            if r!=rank and A[r][col]%P:
                fac=A[r][col]%P; A[r]=[(A[r][i]-fac*A[rank][i])%P for i in range(n)]
        rank+=1
        if rank==m: break
    return rank
def free_coords(rows,n):
    # return pivot columns p (len k) where submatrix rows x coords invertible, and free coords
    k=len(rows)
    for cols in itertools.combinations(range(n),k):
        M=[[rows[r][c] for c in cols] for r in range(k)]
        # determinant/rank
        if rank_mod(M,k)==k: return list(cols),[i for i in range(n) if i not in cols]
    raise ValueError('no pivot')
