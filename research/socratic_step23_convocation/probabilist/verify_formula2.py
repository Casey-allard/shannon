
import numpy as np, itertools, math
p2=np.load("p2star.npy").reshape(7,7); p1=np.load("q1_p1.npy").reshape(7)
u1=1/(2*math.cos(math.pi/7)); th=7*math.cos(math.pi/7)/(1+math.cos(math.pi/7))
what=np.array([1+2*u1*math.cos(2*math.pi*k/7) for k in range(7)])
print("what",what)
for n,p in [(1,p1),(2,p2)]:
    ph=np.fft.fftn(p.reshape((7,)*n))
    grid=np.array(list(itertools.product(range(7),repeat=n)))
    cls=np.minimum(grid,7-grid)
    S=0.0
    for i,g in enumerate(grid):
        if (cls[i]==3).sum()==1:
            j=int(np.where(cls[i]==3)[0][0])
            prod=1.0
            for k in range(n):
                if k!=j: prod*=what[g[k]]
            S+=prod*abs(ph[tuple(g)])**2
    S/=n
    print("n",n,"S_weighted=",S," (th/7)^n S=",(th/7)**n*S, " Lambda_pred=",2*u1*th/7-(th/7)**n*S)
