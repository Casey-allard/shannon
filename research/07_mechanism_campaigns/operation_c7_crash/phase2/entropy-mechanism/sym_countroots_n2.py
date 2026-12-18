import sympy as sp, math, numpy as np
s=sp.symbols('s')
A=sp.zeros(7,7)
for i in range(7): A[i,(i+1)%7]=1; A[i,(i-1)%7]=1
W=sp.eye(7)+s*A
M=sp.Matrix(49,49, lambda i,j: W[i//7,j//7]*W[i%7,j%7])
S56=[0,4,5,7,9,16,17,18,20,22,23,24,27,31,33,35,36,40,44,45,48]
S58=[0,4,5,7,9,16,17,18,20,22,23,24,27,31,33,35,36,40,44,45]
u1=1/(2*math.cos(math.pi/7))
for name,S in [('S56',S56),('S58',S58)]:
    WS=M.extract(S,S); ones=sp.ones(len(S),1)
    D=sp.cancel((ones.T*WS.inv()*ones)[0])
    Q=sp.cancel(sp.diff(D,s)**2 - D*sp.diff(D,s,2))
    Qn,Qd=sp.fraction(Q)
    P=sp.Poly(Qn,s)
    # exact count roots in [u1, .6]
    a=sp.Rational(1,1)*sp.Float(str(u1),30); b=sp.Float('0.6',30)
    try:
        print(name,'count_roots (Qn) in (u1,.6):', sp.Poly(Qn,s).count_roots(a,b))
    except Exception as e: print('err',e)
    # also count roots of numerator on [0,1] to see
    print(name,'roots in (0,1):', sp.Poly(Qn,s).count_roots(0,1), ' total real:', sp.Poly(Qn,s).count_roots())
    # m'' numerator: m=1/D, m''= (2D'^2 - D D'')/D^3
    Q2=sp.cancel(2*sp.diff(D,s)**2 - D*sp.diff(D,s,2))
    Q2n,Q2d=sp.fraction(Q2)
    print(name,'concavity numerator count roots in (u1,.6):', sp.Poly(Q2n,s).count_roots(a,b))
    print(name,'sign m'' sample:', [int(sp.sign(sp.N(Q2.subs(s,sp.Float(str(x),30)),20))) for x in [u1,0.56,0.58,0.6]])

