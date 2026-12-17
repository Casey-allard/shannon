import numpy as np, math
np.set_printoptions(precision=8, suppress=True)
u1=1/(2*math.cos(math.pi/7)); sstar=0.5635461759667169
S56=[0,4,5,7,9,16,17,18,20,22,23,24,27,31,33,35,36,40,44,45,48]
S58=[0,4,5,7,9,16,17,18,20,22,23,24,27,31,33,35,36,40,44,45]
A=np.zeros((7,7))
for i in range(7): A[i,(i+1)%7]=1; A[i,(i-1)%7]=1

def p2(s,S):
    W1=np.eye(7)+s*A; WW=np.kron(W1,W1); WS=WW[np.ix_(S,S)]
    u=np.linalg.solve(WS,np.ones(len(S))); m=1/u.sum(); p=np.zeros(49); p[S]=m*u
    return p.reshape(7,7), m

for s,S in [(u1,S56),(0.58,S58),(0.6,S58)]:
    P,m=p2(s,S); marg=P.sum(1); W1=np.eye(7)+s*A
    val=marg@W1@marg
    # compare n=1 global m via supports
    import itertools
    best=None
    for r in range(1,8):
        for SS in itertools.combinations(range(7),r):
            if 0 not in SS: continue
            Ws=W1[np.ix_(SS,SS)]
            try: uu=np.linalg.solve(Ws,np.ones(r))
            except: continue
            if uu.sum()<=0: continue
            mm=1/uu.sum(); pp=mm*uu
            if pp.min()<-1e-12: continue
            if (W1[:,SS]@pp).min()<mm-1e-9: continue
            if best is None or mm<best: best=mm
    print('s=%.4f m(n=1)=%.8f marg value=%.8f  diff %.2e  (marg min %.4f)'%(s,best,val,val-best,marg.min()))
