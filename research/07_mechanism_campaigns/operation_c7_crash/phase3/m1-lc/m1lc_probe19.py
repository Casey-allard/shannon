import sympy as sp, math, time
s=sp.symbols('s')
A=sp.zeros(7,7)
for i in range(7): A[i,(i+1)%7]=1; A[i,(i-1)%7]=1
W=sp.eye(7)+s*A
M=sp.Matrix(49,49, lambda i,j: W[i//7,j//7]*W[i%7,j%7])
# a-matrix
import numpy as np
digits=np.array([np.unravel_index(i,(7,7)) for i in range(49)])
an=np.zeros((49,49),dtype=int)
for i in range(49):
    for j in range(49):
        d=np.abs(digits[i]-digits[j]); d=np.minimum(d,7-d); an[i,j]=np.sum(d==1)
aM=sp.Matrix(49,49, lambda i,j: an[i,j]*M[i,j])
a2M=sp.Matrix(49,49, lambda i,j: an[i,j]**2*M[i,j])
S56=[0,4,5,7,9,16,17,18,20,22,23,24,27,31,33,35,36,40,44,45,48]
S58=[0,4,5,7,9,16,17,18,20,22,23,24,27,31,33,35,36,40,44,45]
u1=1/(2*math.cos(math.pi/7))
for name,S in [('S56',S56),('S58',S58)]:
    t0=time.time()
    WS=M.extract(S,S); v=WS.inv()*sp.ones(len(S),1)
    D=sp.cancel((sp.ones(1,len(S))*v)[0])
    print(name,'inv done',round(time.time()-t0,1),flush=True)
    vv=v
    aMS=aM.extract(S,S); a2MS=a2M.extract(S,S)
    h=aMS*vv   # h on S: (aM)v
    Ds=sp.cancel(D)
    # p on S = v/D; E = p^T (aM) p = v^T(aM v)/D^2
    aMv=aMS*vv
    E=sp.cancel((vv.T*aMv)[0]/D**2)
    E2=sp.cancel((vv.T*(a2MS*vv))[0]/D**2)
    VE=sp.cancel(E2-E**2-E)
    u=sp.Matrix([h[i]-E for i in range(len(S))])
    varh=sp.cancel(sum(vv[i]*u[i]*u[i] for i in range(len(S)))/D)
    F=sp.cancel(2*varh-VE)
    fn,fd=sp.fraction(F)
    print(name,'F num deg',sp.degree(fn,s),'den deg',sp.degree(fd,s),flush=True)
    fnp=sp.Poly(fn,s)
    try:
        cnt=fnp.count_roots(sp.Float(str(u1),30),sp.Float('0.6',30))
        print('  real roots in (u1,.6):',cnt,flush=True)
    except Exception as e:
        print('count_roots err',e,flush=True)
    for ss in [u1,0.56,0.58,0.6]:
        print('   s %.5f  F:%s'%(ss, sp.nsimplify(0) if False else float(F.subs(s,sp.Float(str(ss),30)))),flush=True)
    print('  time',round(time.time()-t0,1),flush=True)