
import numpy as np, itertools, math, time, sys
from scipy.optimize import linprog

def setup(m, n):
    c = math.cos(math.pi/m); u1 = 1/(2*c); th = m*c/(1+c); stop = (m-1)//2
    what = np.array([1+2*u1*math.cos(2*math.pi*k/m) for k in range(m)])
    rho = th*what/m
    grid = np.array(list(itertools.product(range(m), repeat=n)))
    cls = np.minimum(grid, m-grid)
    R = rho[grid]
    W = np.zeros(len(grid))
    for j in range(n):
        others = np.prod(np.delete(R, j, axis=1), axis=1) if n > 1 else np.ones(len(grid))
        W += (cls[:, j] == stop) * others
    act = [i for i in range(len(grid)) if np.all(cls[i] != stop) and np.any(grid[i] != 0)]
    seen=set(); rows=[]
    for i in act:
        key = tuple(grid[i]); neg = tuple((-grid[i]) % m)
        if neg in seen: continue
        seen.add(key)
        ph = 2*np.pi*(grid @ grid[i])/m
        rows.append(np.cos(ph)); rows.append(np.sin(ph))
    rows.append(np.ones(len(grid)))
    Aeq = np.array(rows); beq = np.zeros(len(rows)); beq[-1] = 1
    return dict(m=m, n=n, u1=u1, th=th, W=W.reshape((m,)*n), Aeq=Aeq, beq=beq, N=len(grid))

def Q(S, p):
    ph = np.fft.fftn(p.reshape((S['m'],)*S['n']))
    return float(np.sum(np.abs(ph)**2 * S['W'])) / S['n']
def grad(S, p):
    m, n = S['m'], S['n']
    ph = np.fft.fftn(p.reshape((m,)*n))
    return (2.0/n) * m**n * np.real(np.fft.ifftn(S['W']*ph)).ravel()
def lp_max(S, cvec):
    r = linprog(-cvec, A_eq=S['Aeq'], b_eq=S['beq'], bounds=(0, None), method='highs')
    return r.x if r.status == 0 else None

p2=np.load("p2star.npy").reshape(7,7)
S=setup(7,4)
p0=np.kron(p2.ravel(),p2.ravel())
print("seed Q", Q(S,p0), "Lam",0.52604754-0.4739525*Q(S,p0), flush=True)
for it in range(12):
    t=time.time(); g=grad(S,p0); p1=lp_max(S,g); dt=time.time()-t
    if p1 is None: print("lp fail"); break
    q1=Q(S,p1)
    print(f"it {it} lp {dt:.1f}s Q={q1:.6f} Lam={0.52604754-0.4739525*q1:.6f} supp={(p1>1e-9).sum()}", flush=True)
    if q1<=Q(S,p0)+1e-13: break
    p0=p1
    np.save("p4_best.npy",p0)
print("done", flush=True)
