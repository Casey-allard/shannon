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
    # STAB(G)^circ constraints from maximal independent sets of G
    MIS=[tuple(c) for c in gl.maximal_cliques(gl.complement(A))]
    for I in MIS:
        row=np.zeros(n); row[list(I)]=1; rows.append(row); rhs.append(1.0)
    # maximal cliques K: sum <= |K| r
    for K in gl.maximal_cliques(A):
        row=np.zeros(n); row[list(K)]=1; rows.append(row); rhs.append(len(K)*r[name])
    # induced odd holes (length >=5): enumerate simple cycles? for n<=7 easy
    # find all induced subgraphs that are odd cycles: brute force subsets of size 5,7
    for k in [5,7]:
        if k>n: continue
        for S in itertools.combinations(range(n),k):
            sub=A[np.ix_(S,S)]
            if np.all(sub.sum(axis=1)==2):
                # check connected (cycle) - for k 5,7 2-regular subgraph
                # count components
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
    hs=np.hstack([rows, -rhs[:,None]])
    x0=np.full(n, 1e-4)
    inter=HalfspaceIntersection(hs, x0)
    V=np.unique(np.round(inter.intersections,10),axis=0)
    V=V[np.all(V>=-1e-8,axis=1)]
    V=V[np.all(V@rows.T<=rhs+1e-7,axis=1)]
    return V, rows, rhs

def maxviol(Gn,Hn,Pn):
    Gname=Gn if isinstance(Gn,str) else None
    G={'C5':gl.cycle(5),'C7':gl.cycle(7),'Cbar7':gl.complement(gl.cycle(7))}
    VG,_,_=cone_vertices(G[Gn],Gn); VH,_,_=cone_vertices(G[Hn],Hn)
    print(Gn,Hn,'verts',len(VG),len(VH),flush=True)
    P={('C5','C5'):gl.strong_product(G['C5'],G['C5']),
       ('C5','C7'):gl.strong_product(G['C5'],G['C7']),
       ('C5','Cbar7'):gl.strong_product(G['C5'],G['Cbar7']),
       ('C7','C7'):gl.strong_product(G['C7'],G['C7']),
       ('C7','Cbar7'):gl.strong_product(G['C7'],G['Cbar7'])}[ (Gn,Hn) if (Gn,Hn) in [('C5','C5'),('C5','C7'),('C5','Cbar7'),('C7','C7'),('C7','Cbar7')] else (Hn,Gn)]
    nG=G[Gn].shape[0]; nH=G[Hn].shape[0]
    # vectorized: for each MIS I, build matrix mask
    t=time.time(); worst=0.0; bestI=None; bestvw=None
    MIS=gl.maximal_cliques(gl.complement(P))
    print(' MIS(P)',len(MIS),flush=True)
    # precompute index pairs lists
    for cnt,I in enumerate(MIS):
        mask=np.zeros((nG,nH))
        for v in I: mask[v//nH, v%nH]=1
        # score matrix over vertices: VG @ mask @ VH.T
        S=VG@mask@VH.T
        m=float(S.max())
        if m>worst:
            worst=m; ij=np.unravel_index(np.argmax(S),S.shape); bestvw=(VG[ij[0]],VH[ij[1]]); bestI=I
            if worst>1+1e-7:
                print('VIOLATION',worst,'I',bestI); print('v',bestvw[0]); print('w',bestvw[1]); break
        if cnt%20000==0 and cnt>0:
            print('  scanned',cnt,'worst',worst,'time',round(time.time()-t,1),flush=True)
    print('RESULT',Gn,Hn,'worst',worst,'time',round(time.time()-t,1),flush=True)
    return worst,bestI,bestvw

if __name__=='__main__':
    for gn,hn in [('C5','C7'),('C5','Cbar7')]:
        maxviol(gn,hn,None)
