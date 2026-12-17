import itertools, numpy as np, math
e1=2*math.cos(2*math.pi/7); e2=2*math.cos(4*math.pi/7)
zeta=np.exp(2j*np.pi/7)
def comps(M):
    for x in itertools.combinations(range(M+6),6):
        # weak composition from cut points
        xs=(-1,)+x+(M+6,)
        yield tuple(xs[i+1]-xs[i]-1 for i in range(7))
def eval_profile(n):
    M=sum(n); z=sum(n[a]*zeta**a for a in range(7))
    vals=[abs(z)**2]
    z2=sum(n[a]*zeta**((2*a)%7) for a in range(7)); z4=sum(n[a]*zeta**((4*a)%7) for a in range(7))
    Nhat={0:M*M}
    for r,zz in zip((1,2,4),(z,z2,z4)):
        Nhat[r]=abs(zz)**2; Nhat[7-r]=abs(zz)**2
    a=[sum(Nhat.get(xi,0)*zeta**(-xi*d) for xi in range(7))/(7*M) for d in range(7)]
    return a
for M in range(1,7):
    cnt=0; ex=None
    for n in comps(M):
        a=eval_profile(n)
        if abs(a[0]-1)<1e-9 and all(abs(a[d])<1e-9 for d in (1,6)) and min(a)>=-1e-9 and max(a)<=1+1e-9:
            cnt+=1; ex=n; break
    print("M",M,"feasible?",cnt>0, ex)