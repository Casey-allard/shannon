
import numpy as np, itertools, math, sys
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
def ascend(S, p, iters=100):
    q=Q(S,p)
    for it in range(iters):
        p2=lp_max(S, grad(S,p)+1e-13*np.random.default_rng(it).normal(size=S['N']))
        if p2 is None: break
        q2=Q(S,p2)
        if q2<=q+1e-13: break
        p,q=p2,q2
    return p,q

if __name__=="__main__":
    p2=np.load("p2star.npy").reshape(7,7); p1=np.load("q1_p1.npy").reshape(7)
    which=sys.argv[1] if len(sys.argv)>1 else "3"
    if which=="3":
        S=setup(7,3); rng=np.random.default_rng(303)
        seeds=[np.kron(p2.ravel(),p1.ravel()), np.kron(p1,np.kron(p1,p1)).ravel()]
        # also shifted/rotated variants: permute coords
        base=np.kron(p2.ravel(),p1.ravel()).reshape(7,7,7)
        for perm in itertools.permutations(range(3)):
            seeds.append(np.transpose(base,perm).ravel())
        for _ in range(40): seeds.append(lp_max(S,rng.normal(size=S['N'])))
        best=(-1,None)
        for i,s in enumerate(seeds):
            q0=Q(S,s)
            if q0>best[0]: best=(q0,s.copy()); print("seed best",q0)
            for t in (0.0, 0.05, 0.15):
                p0=s if t==0 else (1-t)*s+t*lp_max(S,rng.normal(size=S['N']))
                p,q=ascend(S,p0)
                if q>best[0]:
                    best=(q,p.copy()); print(f"n3 new best Q={q:.6f} Lam={0.52604754-0.4739525*q:.6f} supp={(p>1e-9).sum()}",flush=True)
        np.save("p3_best.npy",best[1]); print("FINAL n3",best[0], 0.52604754-0.4739525*best[0])
    if which=="4":
        S=setup(7,4); rng=np.random.default_rng(404)
        seeds=[np.kron(p2.ravel(),p2.ravel())]
        for _ in range(20): seeds.append(lp_max(S,rng.normal(size=S['N'])))
        best=(-1,None)
        for i,s in enumerate(seeds):
            q0=Q(S,s)
            if q0>best[0]: best=(q0,s.copy()); print("seed best",q0)
            for t in (0.0,0.05):
                p0=s if t==0 else (1-t)*s+t*lp_max(S,rng.normal(size=S['N']))
                p,q=ascend(S,p0,iters=60)
                if q>best[0]:
                    best=(q,p.copy()); print(f"n4 new best Q={q:.6f} Lam={0.52604754-0.4739525*q:.6f} supp={(p>1e-9).sum()}",flush=True)
        np.save("p4_best.npy",best[1]); print("FINAL n4",best[0], 0.52604754-0.4739525*best[0])
