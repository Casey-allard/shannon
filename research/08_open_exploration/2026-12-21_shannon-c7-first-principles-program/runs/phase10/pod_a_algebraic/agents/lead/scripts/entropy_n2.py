"""n=2 multistart softmax L-BFGS for m_2(s), entropy gap c=(H-L_2)/2, compare m_1^2, collisions."""
import numpy as np, json, os, math
from scipy.optimize import minimize
HERE=os.path.dirname(os.path.abspath(__file__)); OUT=os.path.join(HERE,'..','outputs'); os.makedirs(OUT,exist_ok=True)
u1=1/(2*math.cos(math.pi/7)); th=7*math.cos(math.pi/7)/(1+math.cos(math.pi/7))
A=np.zeros((7,7))
for i in range(7): A[i,(i+1)%7]=A[i,(i-1)%7]=1
rng=np.random.default_rng(20)
def softmax(x):
    x=x-x.max(); e=np.exp(x); return e/e.sum()
def optimize(s,starts=60,seedp=None):
    W=np.eye(7)+s*A; M=np.kron(W,W)
    def fg(x):
        p=softmax(x); Mp=M@p; val=float(p@Mp)
        g=2*p*(Mp-val)
        return val,g
    best=9e9; bp=None
    xs=[np.zeros(49)]
    if seedp is not None:
        pp=np.kron(seedp,seedp); xs.append(np.log(np.maximum(pp,1e-12)))
        xs.append(np.log(np.maximum(pp,1e-12))+0.1*rng.normal(size=49))
    for t in range(starts):
        sc=rng.choice([0.5,1.5,4.0])
        xs.append(rng.normal(0,sc,49))
    for x in xs:
        r=minimize(fg,x,jac=True,method='L-BFGS-B',options={'maxiter':800,'ftol':1e-15,'gtol':1e-11})
        p=softmax(r.x); val=float(p@M@p)
        if val<best: best=val; bp=p
    return best,bp
if __name__=='__main__':
    out={'u1':u1,'table':[]}
    # n=1 p at .6 approximate from prior run? recompute n1 quickly
    for s in [u1,0.556,0.57,0.58,0.59,0.6]:
        # n1
        W=np.eye(7)+s*A
        def fg1(x):
            p=softmax(x); Wp=W@p; val=float(p@Wp); return val,2*p*(Wp-val)
        best1=9e9; bp1=None
        for x in [np.zeros(7)]+[rng.normal(0,rng.choice([.2,1.,3.]),7) for _ in range(80)]:
            r=minimize(fg1,x,jac=True,method='L-BFGS-B',options={'maxiter':400,'ftol':1e-15})
            p=softmax(r.x); val=float(p@W@p)
            if val<best1: best1=val; bp1=p
        m2,p2=optimize(s,starts=60,seedp=bp1)
        L1=-math.log(best1); L2=-math.log(m2); H=-float(np.sum(p2*np.log(np.maximum(p2,1e-300))))
        norm2=float(np.sum(p2*p2)); qx=norm2/m2
        row={'s':s,'m1':best1,'m2':m2,'m1sq':best1*best1,'L1':L1,'L2':L2,'H':H,'c_per_n':(H-L2)/2,'gap17':H-(17/16)*L2,'norm2':norm2,'qx':qx,'p2_top':sorted([float(v) for v in p2],reverse=True)[:10]}
        out['table'].append(row)
        print(f"s={s:.6f} m1={best1:.9f} m2={m2:.9f} m1^2={best1**2:.9f} L2={L2:.6f} H={H:.6f} c/n={(H-L2)/2:.6f} gap17={row['gap17']:+.6f} norm2={norm2:.6f} qx={qx:.6f}",flush=True)
        print('  top',np.round(sorted(p2,reverse=True)[:8],3),flush=True)
    with open(os.path.join(OUT,'entropy_n2.json'),'w') as f: json.dump(out,f,indent=2)
