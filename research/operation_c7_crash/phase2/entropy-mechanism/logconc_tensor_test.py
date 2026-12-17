import numpy as np, math, sys

def ent(p):
    q=p[p>0]; return float(-(q*np.log(q)).sum())
def proj_simplex(v):
    u=np.sort(v)[::-1]; css=np.cumsum(u); rho=np.nonzero(u*np.arange(1,len(u)+1)>(css-1))[0][-1]
    theta=(css[rho]-1)/(rho+1); return np.maximum(v-theta,0)
def minquad(W,p,iters=20000):
    eta=1.0/(2*np.abs(W).sum(axis=1).max()); y=p.copy(); t=1.0; p=p.copy()
    for it in range(iters):
        gy=W@y; pn=proj_simplex(y-eta*(2*gy)); tn=(1+math.sqrt(1+4*t*t))/2
        yn=pn+((t-1)/tn)*(pn-p)
        if np.abs(pn-y).max()<1e-13: p=pn; break
        p=pn; y=yn; t=tn
    return p,it

def m_of(W,starts,seed=0):
    rng=np.random.default_rng(seed); best=None
    for p0 in starts:
        p,_=minquad(W,p0)
        val=float(p@(W@p))
        if best is None or val<best[0]: best=(val,p)
    return best

def graph_adj(n,edges):
    G=np.zeros((n,n))
    for i,j in edges: G[i,j]=G[j,i]=1
    return G

def krons(W,n):
    out=W
    for _ in range(n-1): out=np.kron(out,W)
    return out

# K3 disjoint K1, n=2
G=graph_adj(4,[(0,1),(1,2),(0,2)])
W2=krons(np.eye(4)+G,2)
sg=np.linspace(0.01,0.99,31)
rng=np.random.default_rng(0)
starts=[np.ones(16)/16]+[rng.dirichlet(np.ones(16)) for _ in range(8)]
vals=[]; ps=[]
for s in sg:
    W=np.eye(16)+s*(W2-np.eye(16))  # careful: W_s^{⊗2} = (I+sA)^{⊗2}, not I+s A^{⊗2}
    # build directly:
    Ws=np.kron(np.eye(4)+s*G, np.eye(4)+s*G)
    m,p=m_of(Ws, starts+([ps[-1]] if ps else []), seed=int(s*1000))
    vals.append(m); ps.append(p)
vals=np.array(vals); lv=np.log(vals)
dv=np.diff(lv)/np.diff(sg)
inc=np.diff(dv)
print('K3+K1 n=2 logconc? max slope inc', inc.max(), 'at', sg[np.argmax(inc)+1])
print('m vals', np.round(vals,4))

