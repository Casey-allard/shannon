import numpy as np, itertools, math, sys, time, warnings
warnings.filterwarnings('ignore')
from explore_lp import G, ConeLP, w_of
import graphlib as gl
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import lil_matrix

def max_indep_weight(P, weights):
    n=P.shape[0]; edges=gl.edge_list(P)
    M=lil_matrix((len(edges),n))
    for k,(i,j) in enumerate(edges): M[k,i]=1; M[k,j]=1
    res=milp(-weights,integrality=np.ones(n),bounds=Bounds(0,1),constraints=LinearConstraint(M.tocsr(),-np.inf,1.0))
    return -res.fun, res.x

def get_best(gn,hn,ntrials=250):
    Cg=ConeLP(G[gn]); Ch=ConeLP(G[hn])
    VG=Cg.vertices(ntrials); VH=Ch.vertices(ntrials)
    P=gl.strong_product(G[gn],G[hn]); nB=G[hn].shape[0]
    MIS=gl.maximal_cliques(gl.complement(P))
    worst=0; best=None
    for I in MIS:
        arr=np.array(I); ii=arr//nB; jj=arr%nB
        S=VG[:,ii]@VH[:,jj].T
        m=float(S.max())
        if m>worst:
            ij=np.unravel_index(np.argmax(S),S.shape)
            worst=m; best=(I,VG[ij[0]],VH[ij[1]])
    print('===',gn,hn,'worst',worst,'verts',len(VG),len(VH))
    print(' I',best[0]); print(' b',np.round(best[1],9)); print(' c',np.round(best[2],9))
    print(' b sums on MIS?')
    return best

for gn,hn in [('C7','C7'),('P3','P3'),('P3','C7'),('P6','P6')]:
    get_best(gn,hn,ntrials=120)
