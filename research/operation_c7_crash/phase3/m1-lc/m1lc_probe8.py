import numpy as np, math
np.set_printoptions(precision=6, suppress=True, linewidth=200)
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
    P,m=p2(s,S)
    print('\n=== s=%.4f m=%.6f ==='%(s,m))
    print('row marginals:',P.sum(1)); print('col marginals:',P.sum(0))
    sv=np.linalg.svd(P,compute_uv=False); print('SVD:',sv)
    # rotated coords
    pts=[]
    for i in range(7):
        for j in range(7):
            if P[i,j]>1e-15: pts.append((i,j))
    rot={}
    for (i,j) in pts:
        u=(i+3*j)%7; v=(3*i-j)%7
        rot[(u,v)]=P[i,j]
    print('support in rotated coords (u,v):',sorted(rot.keys()))
    # check if support is e.g. {u in U, v in V} product
    Us=sorted(set(u for u,v in rot)); Vs=sorted(set(v for u,v in rot))
    print('U',Us,'V',Vs,'|U||V|',len(Us)*len(Vs),'support',len(rot))
    # maybe union of few rectangles
    print('values by rotated coord:')
    for (u,v) in sorted(rot): print(' (%d,%d): %.6f'%(u,v,rot[(u,v)]), end=';')
    print()
    # row of P for x=0
    print('P row0:',P[0]); print('P col0:',P[:,0])
