import numpy as np, math, json

u1 = 1/(2*math.cos(math.pi/7)); th = 7*math.cos(math.pi/7)/(1+math.cos(math.pi/7))
A = np.zeros((7,7))
for i in range(7): A[i,(i+1)%7]=1; A[i,(i-1)%7]=1
def Wrod(s): return np.eye(7)+s*A
def ent(p):
    q=p[p>0]; return float(-(q*np.log(q)).sum())
def applyW(p,s,n):
    q=p.reshape((7,)*n); W=Wrod(s)
    for ax in range(n):
        q=np.tensordot(W,q,axes=([1],[ax])); q=np.moveaxis(q,0,ax)
    return q.ravel()

z=np.load('../../phase1/itgap-proof/minimizers_grid.npz')
out={}
ss=[u1,0.56,0.58,0.60,0.62]
for n in [1,2,3,4]:
    rows=[]
    for s in ss:
        p=z['p%d_%.6f'%(n,s)]; v=z['v%d_%.6f'%(n,s)]
        m,H,D,lam,viol=[float(x) for x in v]
        Wp=applyW(p,s,n); m2=float(p@Wp)
        c0=float((p*p).sum()); eta=(m-c0)/m
        # degree-h coefficients via interpolation using T(t) at t=0..n
        # T(t)=p^T (I+tA)^{otimes n} p = sum_h c_h t^h
        # use W=tA => apply operator; evaluate via direct construction for n<=2 maybe; do n+1 points
        ts=np.arange(n+1,dtype=float)
        vals=[]
        for t in ts:
            M=np.eye(7)+t*A
            q=p.reshape((7,)*n)
            for ax in range(n):
                q=np.tensordot(M,q,axes=([1],[ax])); q=np.moveaxis(q,0,ax)
            vals.append(float(p@q.ravel()))
        cs=np.polyfit(ts,vals,n) if n>0 else np.array([vals[0]])
        cs=cs[::-1]  # ascending
        # h>=1 weighted average by s^h c_h
        tot=sum(s**h*cs[h] for h in range(n+1))
        lam2=sum(h*s**h*cs[h] for h in range(n+1))/(n*tot)
        # Fourier bias
        F=np.fft.fftn(p.reshape((7,)*n))
        ab=np.abs(F).ravel(); ab[0]=0
        bias=float(ab.max())
        idx=int(ab.argmax())
        # atomwise saturation
        u=p/m
        sat=float(max(0.0, u.max()))
        # pointwise-saturation bound: f={1/m}
        N=1.0/m; f=N-math.floor(N)
        satbound=(f*math.log(1/f)/N)/n if f>0 else 0.0
        # sum p log(m/p)
        q=p[p>0]
        Hplus=float((q*np.log(m/q)).sum())
        rows.append(dict(s=float(s),m=m2,H=H,Delta=D,Lambda=lam,lam_check=lam2,
                         eta=float(eta),eta_over_n=float(eta/n),Delta_minus_eta_n=float(D-eta/n),
                         supp=int((p>1e-12).sum()), c0=c0, bias=bias, bias_argmax=idx,
                         pmax_over_m=float(p.max()/m), satbound=satbound, Hplus=Hplus,
                         poly_c=[float(x) for x in cs]))
        print(f'n={n} s={s:.6f} D={D:.6f} eta/n={eta/n:.6f} D-eta/n={D-eta/n:.6f} supp={int((p>1e-12).sum())} bias={bias:.4f} pmax/m={p.max()/m:.4f} satb={satbound:.4f}', flush=True)
    out[n]=rows
json.dump(out, open('probe1_results.json','w'), indent=1)

