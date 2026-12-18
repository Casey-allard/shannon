import numpy as np, math, json
u1=1/(2*math.cos(math.pi/7))
A=np.zeros((7,7))
for i in range(7): A[i,(i+1)%7]=1; A[i,(i-1)%7]=1
def Wmat(s):
    W=np.eye(7)+s*A
    return np.kron(W,W)
def applyW(p,s):
    q=p.reshape(7,7); W=np.eye(7)+s*A
    q2=W@q@W.T
    return q2.ravel()

rows=json.load(open('p2_fine_grid.json'))
# get support at s=.58 (index) 
i58=min(range(len(rows)), key=lambda i: abs(rows[i]['s']-0.58))
S58=rows[i58]['supplist']; print('S58',len(S58),S58)
i56=min(range(len(rows)), key=lambda i: abs(rows[i]['s']-0.56))
S56=rows[i56]['supplist']; print('S56',len(S56),S56)
print('diff', set(S56)-set(S58), set(S58)-set(S56))

def support_formula(S, s):
    W=Wmat(s); WS=W[np.ix_(S,S)]
    u=np.linalg.solve(WS,np.ones(len(S)))
    m=1.0/u.sum()
    p=np.zeros(49); p[S]=m*u
    return p,m

for name,S in [('S58',S58),('S56',S56)]:
    print('===',name)
    for s in [u1,0.56,0.565,0.58,0.59,0.6]:
        p,m=support_formula(S,s)
        # primal value
        val=p@Wmat(s)@p
        # dual feasibility over complement
        Wp=Wmat(s)@p
        comp=[x for x in range(49) if x not in S]
        dualmin=Wp[comp].min() if comp else float('inf')
        print('s %.6f m %.10f val %.10f u_min %.3e dualmin-m %.3e'%(s,m,val,p[S].min(), dualmin-m))

