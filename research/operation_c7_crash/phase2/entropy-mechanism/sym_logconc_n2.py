import sympy as sp
import numpy as np, math, time
s=sp.symbols('s')
A=sp.zeros(7,7)
for i in range(7): A[i,(i+1)%7]=1; A[i,(i-1)%7]=1
W=sp.eye(7)+s*A
M=sp.Matrix(49,49, lambda i,j: W[i//7,j//7]*W[i%7,j%7])
S56=[0,4,5,7,9,16,17,18,20,22,23,24,27,31,33,35,36,40,44,45,48]
S58=[0,4,5,7,9,16,17,18,20,22,23,24,27,31,33,35,36,40,44,45]
u1=1/(2*math.cos(math.pi/7))
for name,S in [('S56',S56),('S58',S58)]:
    t0=time.time()
    WS=M.extract(S,S); ones=sp.ones(len(S),1)
    D=sp.cancel((ones.T*WS.inv()*ones)[0])
    num,den=sp.fraction(D)
    print(name,'time',round(time.time()-t0,2),'deg num/den',sp.degree(num,s),sp.degree(den,s),flush=True)
    # L=log m=-log D; L'' = (D'^2 - D D'')/D^2
    Q=sp.expand(sp.diff(num,s)**2*den - num*sp.diff(num,s,2)*den - 2*sp.diff(num,s)*num*sp.diff(den,s) + num*sp.diff(den,s,2)*num + num*sp.diff(den,s)**2*num/num)
    # better: compute simplify via cancel: L'' = -D''/D + (D'/D)^2 = (D'^2 - D D'')/D^2
    QQ=sp.cancel(sp.diff(D,s)**2 - D*sp.diff(D,s,2))
    Qn,Qd=sp.fraction(QQ)
    print('  Q deg',sp.degree(Qn,s),sp.degree(Qd,s),flush=True)
    P=sp.Poly(Qn,s); c=np.array([float(x) for x in P.all_coeffs()])
    roots=np.roots(c)
    realr=sorted([float(x.real) for x in roots if abs(x.imag)<1e-6])
    inwin=[round(x,6) for x in realr if u1<=x<=0.6]
    print('  real roots in [u1,.6]:',inwin,flush=True)
    # signs at sample points
    for ss in [u1,0.56,0.5635,0.58,0.60]:
        v=P.eval(ss) if hasattr(P,'eval') else None
        print('   s %.6f Qn sign %s'%(ss, np.sign(float(Qn.subs(s,sp.Float(str(ss)))))),flush=True)
    # also check sign on dense grid
    import numpy as np
    xs=np.linspace(u1,0.6,2001); vs=np.array([float(Qn.subs(s,sp.Float(str(x)))) for x in xs[::50]])
    print('  min Qn at grid sample',vs.min(),'all pos?',bool((vs>0).all()),flush=True)

