"""n=1 global minimizers of p^T W_s p over simplex for s in [u1,3/5]: multistart, entropy gap c=H-L_1 and collision."""
import numpy as np, json, os, math
from scipy.optimize import minimize
HERE=os.path.dirname(os.path.abspath(__file__)); OUT=os.path.join(HERE,'..','outputs'); os.makedirs(OUT,exist_ok=True)
u1=1/(2*math.cos(math.pi/7)); th=7*math.cos(math.pi/7)/(1+math.cos(math.pi/7)); lnth=math.log(th)
A=np.zeros((7,7))
for i in range(7): A[i,(i+1)%7]=A[i,(i-1)%7]=1
rng=np.random.default_rng(10)
def softmax(x):
    x=x-x.max(); e=np.exp(x); return e/e.sum()
def optimize(s,starts=200):
    W=np.eye(7)+s*A
    def f(x):
        p=softmax(x); return float(p@W@p)
    def fg(x):
        p=softmax(x); Wp=W@p; val=float(p@Wp)
        # d/dx_i: p_i[(Wp)_i - val] *2? F=p^T W p; dF/dx = 2 p * (Wp - F)
        g=2*p*(Wp-val); return val,g
    best=9e9; bp=None
    xs=[np.zeros(7)]
    for t in range(starts): xs.append(rng.normal(0,rng.choice([0.2,1.0,3.0]),7))
    for x in xs:
        r=minimize(fg,x,jac=True,method='L-BFGS-B',options={'maxiter':500,'ftol':1e-15,'gtol':1e-12})
        p=softmax(r.x); val=float(p@W@p)
        if val<best: best=val; bp=p
    return best,bp
out={'u1':u1,'theta':th,'table':[]}
for s in [u1,0.556,0.56,0.57,0.58,0.59,0.6]:
    m,p=optimize(s,starts=150)
    L=-math.log(m); H=-float(np.sum(p*np.log(np.maximum(p,1e-300))))
    q=p*p/m; qx=float(q.max()); H2=-math.log(float(np.sum(p*p)))
    # Lambda for n1: q_xy=p_xp_y W_xy/m; a=adjacent indicator; E[a]=sum_{x~y} q
    W=np.eye(7)+s*A
    qq=p[:,None]*p[None,:]*W/m
    Ea=float(np.sum(qq[A>0]))
    Iq=L-Ea*math.log(1/s)
    row={'s':s,'m':m,'p':p.tolist(),'H':H,'L':L,'c':H-L,'c_per_n':H-L,'H_minus_17_16L':H-(17/16)*L,'norm2':float(np.sum(p*p)),'qx':qx,'H2':H2,'H2_minus_17_16L':H2-(17/16)*L,'Ea':Ea,'Iq':Iq,'ratio':(H-L)/Iq if Iq>0 else None}
    out['table'].append(row)
    print(f"s={s:.6f} m={m:.9f} H={H:.6f} L={L:.6f} c={H-L:.6f} gap17={row['H_minus_17_16L']:+.6f} qx={qx:.6f} H2gap={row['H2_minus_17_16L']:+.6f} Ea={Ea:.4f} Iq={Iq:.6f} ratio={row['ratio']}",flush=True)
    print('   p',np.round(p,4),flush=True)
with open(os.path.join(OUT,'entropy_n1.json'),'w') as f: json.dump(out,f,indent=2)
