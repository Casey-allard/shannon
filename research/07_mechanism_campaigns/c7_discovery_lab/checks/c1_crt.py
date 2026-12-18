#!/usr/bin/env python3
# CRT / rational reconstruction of C1=P/Q over Q from modular samples (modulus-parameterized).
import numpy as np, pathlib, time, math, pickle
import sympy as sp
import c1_modular as cm
HERE=pathlib.Path(__file__).resolve().parent
PRIMES=[]
_q=1000000007
while len(PRIMES)<60:
    PRIMES.append(_q); _q=int(sp.nextprime(_q))
TARGET={'S21':54,'S20':38}

def rows_for_p(xs,ys,T,p):
    xs=np.asarray(xs,dtype=np.int64)%p; ys=np.asarray(ys,dtype=np.int64)%p; N=len(xs)
    M=np.empty((N,2*(T+1)),dtype=np.int64); xp=np.ones(N,dtype=np.int64)
    for j in range(T+1):
        M[:,j]=xp; M[:,T+1+j]=(-ys*xp)%p; xp=(xp*xs)%p
    return M

def rank_mod_p(A,p):
    A=A.copy()%p; nr,nc=A.shape; r=0
    for c in range(nc):
        nz=np.flatnonzero(A[r:,c])
        if nz.size==0: continue
        pv=r+int(nz[0])
        if pv!=r: A[[r,pv]]=A[[pv,r]]
        inv=pow(int(A[r,c]),p-2,p); A[r]=(A[r]*inv)%p
        if r+1<nr:
            f=A[r+1:,c].copy(); A[r+1:]=(A[r+1:]-f[:,None]*A[r][None,:])%p
        r+=1
        if r==nr: break
    return r

def nullspace_mod_p(A,p):
    A=A.copy()%p; nr,nc=A.shape; piv=[]; r=0
    for c in range(nc):
        nz=np.flatnonzero(A[r:,c])
        if nz.size==0: continue
        pv=r+int(nz[0]); A[[r,pv]]=A[[pv,r]]; inv=pow(int(A[r,c]),p-2,p); A[r]=(A[r]*inv)%p
        for rr in range(nr):
            if rr!=r and A[rr,c]:
                f=int(A[rr,c]); A[rr]=(A[rr]-f*A[r])%p
        piv.append(c); r+=1
        if r==nr: break
    freeset=set(piv); free=[c for c in range(nc) if c not in freeset]; basis=[]
    for fc in free:
        v=np.zeros(nc,dtype=np.int64); v[fc]=1
        for ii in range(len(piv)-1,-1,-1):
            c=piv[ii]
            s=0
            for jj in range(c+1,nc): s=(s+int(A[ii,jj])*int(v[jj]))%p
            v[c]=(-s)%p
        basis.append(v)
    return basis

def polyeval_p(coefs,x,p):
    acc=0
    for a in reversed(coefs): acc=(acc*int(x)+int(a))%p
    return acc

def get_vector(S,nm,p,T):
    xs=[]; ys=[]
    for sx in list(range(1,201))+list(range(201,251)):
        y=cm.c1_mod(S,sx,p)
        if y is not None: xs.append(sx); ys.append(y)
    xin=xs[:199]; yin=ys[:199]
    M=rows_for_p(xin,yin,T,p); r=rank_mod_p(M,p)
    if M.shape[1]-r<=0: return None,('no null',int(r),len(xin),len(xs))
    bas=nullspace_mod_p(M,p); v=bas[0].copy()
    qlead=int(v[T+1+T])
    if qlead==0: return None,('qlead0',len(bas))
    v=(v*pow(qlead,p-2,p))%p
    ok=True
    for i in range(199,len(xs)):
        if (polyeval_p(v[:T+1],xs[i],p)-ys[i]*polyeval_p(v[T+1:],xs[i],p))%p: ok=False; break
    return v,(len(xin),len(xs),int(r),len(bas),ok)

def crt_step(res,M,a,p):
    return [r + M * (((int(a[i])-r)%p) * pow(M%p,p-2,p)%p) for i,r in enumerate(res)], M*p

def rat_recon(a,M):
    a%=M
    if a==0: return (0,1)
    B=math.isqrt(M//2); r0,r1=M,a; t0,t1=0,1
    while r1>B:
        q,r0,r1=r0//r1,r1,r0%r1; t0,t1=t1,t0-q*t1
    if r1==0: return None
    num,den=r1,t1
    if den<0: num=-num; den=-den
    if den==0 or abs(num)>B or math.gcd(num,den)!=1: return None
    if (num*pow(den,-1,M))%M != a%M: return None
    return (num,den)

if __name__=='__main__':
    for p in PRIMES: print('prime?',p,sp.isprime(p),flush=True)
    for nm,S in [('S21',cm.S21),('S20',cm.S20)]:
        T=TARGET[nm]; res=[]; M=1; done=False
        for p in PRIMES:
            t0=time.time(); v,meta=get_vector(S,nm,p,T); print(nm,'p',p,'meta',meta,'time',round(time.time()-t0,1),flush=True)
            if v is None: continue
            if not res: res=[int(a) for a in v]; M=p
            else: res,M=crt_step(res,M,v,p)
            rec=[rat_recon(int(r),M) for r in res]; allrec=all(x is not None for x in rec)
            print(' Mbits',M.bit_length(),'allrec',allrec,flush=True)
            if allrec:
                pickle.dump({'T':T,'res':res,'M':M,'rec':rec},open(HERE/f'c1_crt_{nm}.pkl','wb')); print(' SAVED',nm,flush=True); done=True; break
        if not done: print('NOT reconstructed',nm,flush=True)