"""Attempts at new non-additive monotone multiplicative functionals; exact
counterexamples where axioms fail.  Diagnostics only where floats are used."""
import sys; sys.dont_write_bytecode=True
import os,json,itertools,math
import numpy as np
from fractions import Fraction as F
HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,HERE)
OUT=os.path.join(HERE,'..','outputs')

def entropy_bits(sv):
    lam=np.asarray(sv,dtype=float)**2; tot=lam.sum()
    if tot<=0: return 0.0
    lam=lam[lam>1e-14*tot]/tot
    return float(-(lam*np.log2(lam)).sum())

def flatten_sv(T, mode=0):
    # T numpy (n,n,n)
    n=T.shape[0]
    M=np.moveaxis(T,mode,0).reshape(n,-1)
    return np.linalg.svd(M,compute_uv=False)

def H_ent(T): return float(2.0**entropy_bits(flatten_sv(T,0)))

def main():
    rng=np.random.default_rng(20261221)
    out={}
    # ---------------- 1. flattening entropy fails monotonicity ----------------
    found=None
    for trial in range(4000):
        n=3
        T=rng.normal(size=(n,n,n))
        # random restriction maps A,B,C of sizes m x n, m in {1,2,3}
        m=2
        A=rng.normal(size=(m,n)); B=rng.normal(size=(m,n)); C=rng.normal(size=(m,n))
        X=np.einsum('ia,jb,kc,ijk->abc',A,B,C,T) if False else np.einsum('ia,jb,kc,abc->ijk',A,B,C,T) if False else None
        # build X correctly: X_{abc}=sum_{ijk} A_{ai}B_{bj}C_{ck}T_{ijk}
        X=np.einsum('ai,bj,ck,ijk->abc',A,B,C,T)
        hT=H_ent(T); hX=H_ent(X)
        if hX>hT*(1+1e-6)+1e-9:
            found={'n':n,'m':m,'trial':trial,'entropy_T_bits':entropy_bits(flatten_sv(T,0)),'entropy_X_bits':entropy_bits(flatten_sv(X,0)),
                   'H_ent_T':hT,'H_ent_X':hX,'T':T.tolist(),'A':A.tolist(),'B':B.tolist(),'C':C.tolist(),
                   'note':'H_ent=2^{Schmidt entropy of mode-1 flattening}; restriction X=(A x B x C)T increases it, violating M1'}
            break
    out['flattening_entropy_counterexample']=found
    print('entropy counterexample',found is not None, found if found else '',flush=True)

    # ---------------- 2. analytic rank over F_2 fails normalization ----------------
    # For T in F_2^{2x2x2}: T(x)=sum T_{ijk} x_i x_j x_k; bias=E_x (-1)^{T(x)}.
    def bias2(tensors):
        # tensors: list of entry arrays; compute over F_2^3 x 2^3 x 2^3? evaluate polynomial in 6? Wait x in F_2^3? For 3-tensor dim2, argument x in (F_2^2)^3 => 64 points.
        tot=0; N=0
        for x in itertools.product(range(2),repeat=6):
            xa=x[:2]; xb=x[2:4]; xc=x[4:]
            val=0
            for t in tensors:
                # t dict (i,j,k)->0/1
                s=0
                for (i,j,k),v in t.items():
                    if v and xa[i] and xb[j] and xc[k]: s+=v
                val+=s
            tot+= -1 if val%2 else 1; N+=1
        return tot/N
    unit2={(0,0,0):1,(1,1,1):1}
    b=bias2([unit2])
    out['analytic_rank_F2']={'bias_unit2':b,'analytic_rank_ar':-math.log2(abs(b)),'H_unit2_target':2,
                             'violates_M3':(-math.log2(abs(b))<2),
                             'note':'bias over (F_2^2)^3=64 points; ar(<2>)=-log2|bias|=%.6f < 2 so M3 fails'%(-math.log2(abs(b)))}
    print('analytic F2 bias',b,'ar',-math.log2(abs(b)),flush=True)

    # ---------------- 3. Koszul-normalised candidate tests ----------------
    def koszul_matrix_mod(T,p,mode=0):
        # T numpy object/int shape (n,n,n)
        T=np.moveaxis(np.asarray(T,dtype=object),mode,0)
        n=T.shape[0]
        def rank_mod_local(M,p):
            # use simple mod p elimination
            A=[[int(x)%p for x in row] for row in M]
            r=0
            for col in range(len(A[0]) if A else 0):
                pr=None
                for i in range(r,len(A)):
                    if A[i][col]%p: pr=i;break
                if pr is None: continue
                A[r],A[pr]=A[pr],A[r]
                inv=pow(A[r][col]%p,p-2,p)
                A[r]=[(x*inv)%p for x in A[r]]
                for i in range(len(A)):
                    if i!=r and A[i][col]%p:
                        f=A[i][col]%p
                        A[i]=[(A[i][j]-f*A[r][j])%p for j in range(len(A[r]))]
                r+=1
                if r==len(A): break
            return r
        best=0; ranks={}
        for pp in range(0,n-1):
            subs_p=list(itertools.combinations(range(n),pp)); subs_p1=list(itertools.combinations(range(n),pp+1))
            ip1={s:i for i,s in enumerate(subs_p1)}
            ncols=len(subs_p)*n; nrows=len(subs_p1)*n
            M=[[0]*ncols for _ in range(nrows)]
            for iI,I in enumerate(subs_p):
                Iset=set(I)
                for b in range(n):
                    col=iI*n+b
                    for a in range(n):
                        if a in Iset: continue
                        J=tuple(sorted(I+(a,))); sign=-1 if (sum(1 for t in I if t>a)%2) else 1
                        r0=ip1[J]*n
                        for c in range(n):
                            v=T[a][b][c]
                            if v!=0: M[r0+c][col]+=sign*int(v)
            rk=rank_mod_local(M,p)
            ranks[str(pp)]=rk
            best=max(best,int(math.ceil(rk/math.comb(n-1,pp))))
        return best,ranks
    def make_tensor(entries,n=2):
        T=np.zeros((n,n,n),dtype=object)
        for t,v in entries.items(): T[t]=v
        return T
    W=make_tensor({(0,1,1):1,(1,0,1):1,(1,1,0):1})
    GHZ2=make_tensor({(0,0,0):1,(1,1,1):1})
    simple=make_tensor({(0,0,0):1})
    randt=make_tensor({(i,j,k):int(rng.integers(0,3)) for i in range(2) for j in range(2) for k in range(2)})
    def tensor_product(T,S):
        n=T.shape[0]; m=S.shape[0]
        R=np.zeros((n*m,n*m,n*m),dtype=object)
        for i,j,k in itertools.product(range(n),repeat=3):
            for a,b,c in itertools.product(range(m),repeat=3):
                R[i*m+a,j*m+b,k*m+c]=T[i,j,k]*S[a,b,c]
        return R
    tests={}
    for nm,T in [('simple',simple),('GHZ2',GHZ2),('W',W),('rand',randt)]:
        for p in (2,3,5):
            lb,ranks=koszul_matrix_mod(T,p)
            tests.setdefault(nm,{})[str(p)]={'ratio_max':lb,'ranks':ranks}
    # multiplicativity test H(T tensor S) <= H(T)H(S) using max-ratio
    pairs={}
    for p in (2,3):
        for nm1,T in [('simple',simple),('GHZ2',GHZ2),('W',W),('rand',randt)]:
            for nm2,S in [('simple',simple),('GHZ2',GHZ2),('W',W),('rand',randt)]:
                TS=tensor_product(T,S)
                v1,_=koszul_matrix_mod(T,p); v2,_=koszul_matrix_mod(S,p); v12,ranks12=koszul_matrix_mod(TS,p)
                pairs[f'{nm1}x{nm2}_p{p}']={'H_T':v1,'H_S':v2,'H_TS':v12,'submultiplicative_ok':v12<=v1*v2}
                if v12>v1*v2:
                    print('KOSZUL M2 FAIL',p,nm1,nm2,v12,v1,v2,flush=True)
    out['koszul_tests']={'single':tests,'products':pairs}
    # M1 monotonicity test: restriction random 2->2 invertible maps; compare max ratio
    failm1=None
    for trial in range(30):
        T1=make_tensor({(i,j,k):int(rng.integers(0,3)) for i in range(2) for j in range(2) for k in range(2)})
        A=[[int(x) for x in rng.integers(0,3,size=2)] for _ in range(2)]
        B=[[int(x) for x in rng.integers(0,3,size=2)] for _ in range(2)]
        C=[[int(x) for x in rng.integers(0,3,size=2)] for _ in range(2)]
        X=np.zeros((2,2,2),dtype=object)
        for i,j,k in itertools.product(range(2),repeat=3):
            s=0
            for a,b,c in itertools.product(range(2),repeat=3):
                s+=A[i][a]*B[j][b]*C[k][c]*int(T1[a,b,c])
            X[i,j,k]=s
        for p in (2,3,5):
            vT,_=koszul_matrix_mod(T1,p); vX,_=koszul_matrix_mod(X,p)
            if vX>vT:
                failm1={'trial':trial,'p':p,'H_T':vT,'H_X':vX,'note':'Koszul-ratio candidate increases under restriction'}
                break
        if failm1: break
    out['koszul_monotonicity_fail']=failm1
    print('koszul m1 fail',failm1,flush=True)
    with open(os.path.join(OUT,'functionals_probe.json'),'w') as fh:
        json.dump(out,fh,indent=1,default=str)
    print('wrote functionals_probe.json')
if __name__=='__main__': main()
