import numpy as np, math
u1=1/(2*math.cos(math.pi/7))
A=np.zeros((7,7))
for i in range(7): A[i,(i+1)%7]=1; A[i,(i-1)%7]=1
def f_and_derivs(p,s,n):
    # f(s)=p^T W_s^{otimes n}p via tensor contractions
    W=np.eye(7)+s*A
    q=p.reshape((7,)*n); out=q.copy()
    for ax in range(n):
        out=np.tensordot(W,out,axes=([1],[ax])); out=np.moveaxis(out,0,ax)
    f=float(np.sum(q*out))
    # derivative: sum over j: replace axis j W->A
    fp=0.0; fpp=0.0
    for j in range(n):
        out=q.copy()
        for ax in range(n):
            M=A if ax==j else W
            out=np.tensordot(M,out,axes=([1],[ax])); out=np.moveaxis(out,0,ax)
        fp+=float(np.sum(q*out))
    for j in range(n):
        for k in range(n):
            if j==k: continue
            out=q.copy()
            for ax in range(n):
                M=A if ax in (j,k) else W
                out=np.tensordot(M,out,axes=([1],[ax])); out=np.moveaxis(out,0,ax)
            fpp+=float(np.sum(q*out))
    return f,fp,fpp

sg=np.linspace(u1,1,12)
rng=np.random.default_rng(0)
bad=0; cnt=0
for trial in range(200):
    n=2 if trial<150 else 3
    d=7**n
    if trial<50: p=rng.dirichlet(np.ones(d))
    elif trial<100: p=rng.dirichlet(np.ones(d)*0.1)
    else: p=rng.dirichlet(np.ones(d)*5)
    viol=False
    for s in sg:
        f,fp,fpp=f_and_derivs(p,s,n)
        if fpp*f - fp*fp > 1e-12*max(1,fp*fp):
            viol=True; break
    cnt+=1
    if viol: bad+=1; print('non-logconc p found trial',trial,'n',n,'at s',s,'crit',fpp*f-fp*fp,flush=True)
print('p-logconc tests:',cnt,'bad:',bad)

