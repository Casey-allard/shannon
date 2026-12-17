import numpy as np
from scipy.optimize import least_squares

n=7
adj=np.zeros((n,n),dtype=int)
for i in range(n):
    adj[i,(i+1)%n]=1; adj[i,(i-1)%n]=1
nonedge=[(i,j) for i in range(n) for j in range(i+1,n) if adj[i,j]==0]
print("nonedges",len(nonedge))

def sph(a,b):
    return np.stack([np.sin(a)*np.cos(b), np.sin(a)*np.sin(b), np.cos(a)],1)

def resid(x,t,mode):
    a=x[:n]; b=x[n:2*n]
    u=sph(a,b)
    if mode=="21":
        M=u@u.T-(1+t)*np.outer(u[:,2],u[:,2])
    elif mode=="12":
        M=2*np.outer(u[:,0],u[:,0])-u@u.T
    r=np.array([M[i,j] for i,j in nonedge])
    return r

rng=np.random.default_rng(0)
best={}
for mode in ["21","12"]:
    for t in ([0.2,0.5,0.8,1.0,1.25] if mode=="21" else [0.5,1.0,1.5,2.0]):
        bestres=1e9
        for trial in range(400):
            x0=rng.uniform(0,2*np.pi,2*n)
            try:
                sol=least_squares(resid,x0,args=(t,mode),max_nfev=3000,gtol=1e-14,ftol=1e-14,xtol=1e-14)
            except Exception:
                continue
            res=np.max(np.abs(sol.fun))
            if res<bestres: bestres=res; bestx=sol.x
        u=sph(bestx[:n],bestx[n:2*n])
        if mode=="21":
            diag=np.sum(u[:,:2]**2,1)-t*u[:,2]**2
        else:
            diag=u[:,0]**2-u[:,1]**2-u[:,2]**2
        print(mode,"t",t,"maxres",bestres,"diag",np.round(diag,4),"ratio",(2+t)/np.min(np.abs(diag)) if np.min(np.abs(diag))>1e-9 else None)
    print()
