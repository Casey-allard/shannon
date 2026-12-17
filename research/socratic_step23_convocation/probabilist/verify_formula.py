
import numpy as np, itertools, math
p2=np.load("p2star.npy").reshape(7,7); p1=np.load("q1_p1.npy").reshape(7)
u1=1/(2*math.cos(math.pi/7)); th=7*math.cos(math.pi/7)/(1+math.cos(math.pi/7))

def Tmat(v):
    T=np.zeros((7,7))
    for x in range(7):
        for y in range(7): T[x,y]=v[(x-y)%7]
    return T

def w1(s):
    w=np.zeros(7); w[0]=1
    for d in (1,6): w[d]=s
    return w
def w1p():
    w=np.zeros(7)
    for d in (1,6): w[d]=1
    return w

def energy(n,p,s):
    K=np.array([[1.0]]); T=Tmat(w1(s))
    for _ in range(n): K=np.kron(K,T)
    return float(p.ravel()@K@p.ravel())

def denergy(n,p):
    T=Tmat(w1(u1)); Tp=Tmat(w1p())
    tot=0.0
    for j in range(n):
        K=np.array([[1.0]])
        for k in range(n): K=np.kron(K, Tp if k==j else T)
        tot+=float(p.ravel()@K@p.ravel())
    return tot

for n,p in [(1,p1),(2,p2)]:
    m=energy(n,p,u1); dm=denergy(n,p); Lam=u1*dm/(n*m)
    print("n",n,"m",m,"target",th**(-n),"m'",dm,"Lambda",Lam)
    ph=np.fft.fftn(p.reshape((7,)*n))
    W=w1(u1)
    grid=np.array(list(itertools.product(range(7),repeat=n)))
    cls=np.minimum(grid,7-grid)
    Qdoc=0.0
    for i,g in enumerate(grid):
        if (cls[i]==3).sum()==1:
            j=int(np.where(cls[i]==3)[0][0])
            prod=1.0
            for k in range(n):
                if k!=j: prod*=W[g[k]]
            Qdoc+=prod*abs(ph[tuple(g)])**2
    Qdoc/=n
    print("  Q (record convention)",Qdoc, " predicted Lambda",2*u1*th/7-(th/7)*Qdoc)
    print("  check 2u1*th/7=",2*u1*th/7, "th/7=",th/7)
print("p2 stats: sum",p2.sum(),"||p||^2",(p2**2).sum(),"H",-(p2[p2>0]*np.log(p2[p2>0])).sum(), "log(49)",math.log(49))
print("p2 marginals rows:",p2.sum(0).round(4),"cols:",p2.sum(1).round(4))
print("p2 support", np.argwhere(p2>1e-9).tolist())
