import numpy as np
from scipy.optimize import linprog, minimize
exec(open('proto4.py').read().split("if __name__=='__main__':")[0])

def solve(n,A,u,v,wd=1.0,w0scale=1.0,nstarts=6,maxit=40):
    classes=dist_classes(n,A); p=len(classes)
    bfree=[i for i,(k,isedge) in enumerate(classes) if isedge]; nv=2+len(bfree)
    u0=u*w0scale; v0=v*w0scale
    def basis(x):
        coef=np.zeros(nv)
        coef[0]+=sum(u0*(x[0]**3*x[i]+x[0]*x[i]**3)+v0*x[0]**2*x[i]**2 for i in range(1,n+1))
        coef[1]+=wd*sum(x[i]**4 for i in range(1,n+1))
        for t,idx in enumerate(bfree):
            k=classes[idx][0]; s=0.0
            for i in range(1,n+1):
                for j in range(i+1,n+1):
                    kk=min((j-i)%n,(i-j)%n); kk=kk if kk<=n//2 else n-kk
                    if kk==k: s+= u*(x[i]**3*x[j]+x[i]*x[j]**3)+v*x[i]**2*x[j]**2
            coef[2+t]+=s
        return x[0]**4,coef
    cuts=[]
    for it in range(maxit):
        A_ub=[];b_ub=[]
        for x in cuts:
            const,coef=basis(x); A_ub.append(-coef); b_ub.append(const)
        res=linprog(np.array([2.0,1.0]+[0.0]*len(bfree)),A_ub=np.array(A_ub) if A_ub else None,b_ub=np.array(b_ub) if b_ub else None,
                    bounds=[(-30,30),(-30,30)]+[(-50,50)]*len(bfree),method='highs')
        if not res.success: return ('LPfail',None)
        vv=res.x; c=-(2*vv[0]+vv[1])
        def f(x):
            const,coef=basis(x); return const+coef@vv
        minval,mx=min_quartic(f,n+1,nstarts=nstarts,seed=it)
        if minval>=-1e-7:
            sat=max(abs(vv[2+t]) for t in range(len(bfree))) if bfree else 0
            return ('ok',float(c),it+1,sat,minval)
        cuts.append(mx)
    return ('maxit',None)

if __name__=='__main__':
    graphs=[('C5',cycle(5)),('C7',cycle(7)),('C7b',complement(cycle(7)))]
    for u,v in [(1,1),(1,0.5),(1,0),(1,-1),(1,-2),(1,-2.5),(1,-3),(2,1),(0.5,1)]:
        line=[]
        for nm,A in graphs:
            st=solve(A.shape[0],A,u,v)
            if st[0]=='ok':
                c=st[1]; line.append(f'{nm}: c={c:.5f} phi={1/c:.4f} it={st[2]} sat={st[3]:.1f}')
            else: line.append(f'{nm}: {st[0]}')
        print(f'u={u} v={v} | '+' | '.join(line),flush=True)
