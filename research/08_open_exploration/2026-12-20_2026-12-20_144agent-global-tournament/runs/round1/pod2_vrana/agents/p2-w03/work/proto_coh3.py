import math, numpy as np, time, itertools, warnings
warnings.filterwarnings('ignore')
from scipy.spatial import HalfspaceIntersection
import gutil as gl
theta7=7*math.cos(math.pi/7)/(1+math.cos(math.pi/7))
lam=0.02
def phi_lam(name):
    th={'C5':math.sqrt(5),'C7':theta7,'Cbar7':7/theta7}[name]
    n={'C5':5,'C7':7,'Cbar7':7}[name]
    return th**(1-2*lam)*n**lam
r={k:1/phi_lam(k) for k in ['C5','C7','Cbar7']}
def cone_vertices(A, name):
    n=A.shape[0]; rows=[]; rhs=[]
    for I in [tuple(c) for c in gl.maximal_cliques(gl.complement(A))]:
        row=np.zeros(n); row[list(I)]=1; rows.append(row); rhs.append(1.0)
    for K in gl.maximal_cliques(A):
        row=np.zeros(n); row[list(K)]=1; rows.append(row); rhs.append(len(K)*r[name])
    for k in [5,7]:
        if k>n: continue
        for S in itertools.combinations(range(n),k):
            sub=A[np.ix_(S,S)]
            if np.all(sub.sum(axis=1)==2):
                seen=set(); comps=0
                for v in range(k):
                    if v in seen: continue
                    comps+=1; stack=[v]; seen.add(v)
                    while stack:
                        u=stack.pop()
                        for w in range(k):
                            if sub[u,w] and w not in seen: seen.add(w); stack.append(w)
                if comps==1:
                    row=np.zeros(n); row[list(S)]=1; rows.append(row); rhs.append(k*r[name])
    rows=np.array(rows); rhs=np.array(rhs)
    hs=np.hstack([rows,-rhs[:,None]])
    inter=HalfspaceIntersection(hs,np.full(n,1e-4))
    V=np.unique(np.round(inter.intersections,10),axis=0)
    V=V[np.all(V>=-1e-8,axis=1)]
    V=V[np.all(V@rows.T<=rhs+1e-7,axis=1)]
    return V
G={'C5':gl.cycle(5),'C7':gl.cycle(7),'Cbar7':gl.complement(gl.cycle(7))}
VS={k:cone_vertices(G[k],k) for k in G}
for k in VS: print(k,'verts',len(VS[k]),flush=True)
def check(gn,hn):
    vg=VS[gn]; vh=VS[hn]; P=gl.strong_product(G[gn],G[hn]); nH=G[hn].shape[0]
    MIS=gl.maximal_cliques(gl.complement(P))
    print('check',gn,hn,'MIS',len(MIS),flush=True)
    t=time.time(); worst=0.0; best=None
    # precompute pairs for each MIS
    for cnt,I in enumerate(MIS):
        arr=np.array(I); ii=arr//nH; jj=arr%nH
        A=vg[:,ii]; B=vh[:,jj]
        S=A@B.T
        m=float(S.max())
        if m>worst:
            worst=m
            if m>1+1e-7:
                ij=np.unravel_index(np.argmax(S),S.shape)
                best=(I,vg[ij[0]],vh[ij[1]])
                print('VIOLATION',m,'I',I); print(' v',vg[ij[0]]); print(' w',vh[ij[1]]); break
        if cnt%30000==0 and cnt: print('  ',cnt,'worst',worst,'t',round(time.time()-t,1),flush=True)
    print('RESULT',gn,hn,'worst',worst,'t',round(time.time()-t,1),'best',best is not None,flush=True)
check('C7','Cbar7')
check('Cbar7','Cbar7')
check('C7','C7')
