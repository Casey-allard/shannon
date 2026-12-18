
import itertools, numpy as np
from scipy.optimize import linprog

def md(d): return (d[0]%7, d[1]%7)
V=[(i,j) for i in range(7) for j in range(7)]
D=set(md(d) for d in itertools.product([-1,0,1],repeat=2) if d!=(0,0))
def neg(d): return ((-d[0])%7,(-d[1])%7)
pairs=[]; seen=set()
for d in V:
    if d in seen: continue
    o={d,neg(d)}; seen|=o; pairs.append(min(o))
idx={d:i for i,d in enumerate(pairs)}
print('num pair vars', len(pairs))
print('D size',len(D), sorted(D))
Aeq=[]; beq=[]
row=np.zeros(len(pairs)); row[0]=1; Aeq.append(row); beq.append(1.0)
for d in sorted(D):
    if d==neg(d): continue
    r=np.zeros(len(pairs)); r[idx[min(d,neg(d))]]=1; Aeq.append(r); beq.append(0.0)
Aeq=np.array(Aeq); beq=np.array(beq)
print('eq shape',Aeq.shape)
Aub=[]; bub=[]
for xi in V:
    r=np.zeros(len(pairs)); r[0]=1.0
    for i,p in enumerate(pairs[1:],1):
        r[i]=2*np.cos(2*np.pi*(xi[0]*p[0]+xi[1]*p[1])/7)
    Aub.append(-r); bub.append(0.0)
Aub=np.array(Aub); bub=np.array(bub)
c=np.zeros(len(pairs)); c[0]=1.0
for i,p in enumerate(pairs[1:],1): c[i]=2.0
res=linprog(-c, A_ub=Aub, b_ub=bub, A_eq=Aeq, b_eq=beq, bounds=[(0,None)]*len(pairs), method='highs')
print(res.status,res.message)
print('optimum', -res.fun)
a=res.x
for i,p in enumerate(pairs): print(p, '%.8f'%a[i])
print('active fourier count', np.sum(np.abs(res.ineqlin.residual)<1e-7))
print('dual support')
for i,s in enumerate(res.ineqlin.marginals):
    if abs(s)>1e-8: print(V[i], s)
print('slack of fourier')
for i,s in enumerate(res.ineqlin.residual):
    if abs(s)>1e-7: print(V[i], s)
print('sum a', a[0]+2*a[1:].sum())