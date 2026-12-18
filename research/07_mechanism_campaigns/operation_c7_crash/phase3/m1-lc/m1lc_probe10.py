import numpy as np, math, itertools
np.set_printoptions(precision=8, suppress=True)
u1=1/(2*math.cos(math.pi/7)); sstar=0.5635461759667169
S56=[0,4,5,7,9,16,17,18,20,22,23,24,27,31,33,35,36,40,44,45,48]
S58=[0,4,5,7,9,16,17,18,20,22,23,24,27,31,33,35,36,40,44,45]
A=np.zeros((7,7))
for i in range(7): A[i,(i+1)%7]=1; A[i,(i-1)%7]=1

def best_n1(s):
    W1=np.eye(7)+s*A
    best=None; res=[]
    for r in range(1,8):
        for SS in itertools.combinations(range(7),r):
            if 0 not in SS: continue
            Ws=W1[np.ix_(SS,SS)]
            try: uu=np.linalg.solve(Ws,np.ones(r))
            except: continue
            if uu.sum()<=0: continue
            mm=1/uu.sum(); pp=np.zeros(7); pp[list(SS)]=mm*uu
            if pp.min()<-1e-12: continue
            if (W1@pp).min()<mm-1e-9: continue
            res.append((mm,SS,pp))
            if best is None or mm<best: best=mm
    return best,res

for s,S in [(0.58,S58),(0.60,S58)]:
    W1=np.eye(7)+s*A; WW=np.kron(W1,W1); WS=WW[np.ix_(S,S)]
    u=np.linalg.solve(WS,np.ones(len(S))); m2=1/u.sum(); p2=np.zeros(49); p2[S]=m2*u
    m1,res=best_n1(s)
    print('\ns=%.4f m1=%.8f  count n1 opt supports=%d'%(s,m1,len(res)))
    for mm,SS,pp in res:
        print('  supp',SS,'vals',np.round(pp[list(SS)],5),'m',mm)
    mm,SS,p1=res[0]
    p3=np.kron(p1,p2)  # index convention: coord0 = p1 index, then 49 for p2
    W3=np.kron(W1,WW)
    Wp=W3@p3; val=float(p3@Wp); mprod=m1*m2
    print('  p1 x p2: value %.10f m1*m2 %.10f  min(Wp)-val %.4e  minWp %.6f'%(val,mprod,Wp.min()-val,Wp.min()))
    # count negative dual
    print('  argmin slack', np.argsort(Wp-val)[:8], np.round(np.sort(Wp-val)[:8],6))
