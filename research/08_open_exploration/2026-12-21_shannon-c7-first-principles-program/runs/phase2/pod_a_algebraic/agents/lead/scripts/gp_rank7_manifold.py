"""Explore rank<=7 d=2 representations of C7 via factored M=U V^T (U,V 14x7 real),
solve the 140 affine fitting constraints, and look at pseudo-determinants/singular values."""
import numpy as np, json, os, math
from scipy.optimize import least_squares
HERE=os.path.dirname(os.path.abspath(__file__)); OUT=os.path.join(HERE,'..','outputs'); os.makedirs(OUT,exist_ok=True)
N=7
NONEDGES=[(a,b) for a in range(N) for b in range(a+1,N) if min((b-a)%7, 7-((b-a)%7)) in (2,3)]  # all unordered nonedges (cyclic distance 2 or 3)
# include all unordered nonadjacent pairs: cyclic distance 2 or 3 (since distance in {1,2,3}; nonadjacent d=2,3)
def unpack(z):
    U=z[:98].reshape(14,7); V=z[98:].reshape(14,7)
    return U,V
def pack(U,V): return np.concatenate([U.ravel(),V.ravel()])

def constraints(z):
    U=z[:98].reshape(14,7); V=z[98:].reshape(14,7)
    out=[]
    # diagonal blocks U_a V_a^T = I2
    for a in range(7):
        Ba=U[2*a:2*a+2]@V[2*a:2*a+2].T
        out.extend((Ba-np.eye(2)).ravel())
    for a,b in NONEDGES:
        out.extend((U[2*a:2*a+2]@V[2*b:2*b+2].T).ravel())
        out.extend((U[2*b:2*b+2]@V[2*a:2*a+2].T).ravel())
    return np.array(out)

def jac(z):
    U=z[:98].reshape(14,7); V=z[98:].reshape(14,7)
    m=len(constraints(z)); J=np.zeros((m,196))
    r=0
    def add_block(a,b,scale=1.0):
        nonlocal r
        # derivative of U_a V_b^T wrt U_a rows and V_b rows
        for i in range(2):
            for j in range(2):
                # wrt U[a*2+i, k] = V[b*2+j, k]
                for k in range(7):
                    J[r, (2*a+i)*7+k]+=scale*V[2*b+j,k]
                    J[r, 98+(2*b+j)*7+k]+=scale*U[2*a+i,k]
                r+=1
    for a in range(7):
        add_block(a,a)
    for a,b in NONEDGES:
        add_block(a,b); add_block(b,a)
    return J

# build N7 and a rank-7 factorization U,V with U V^T = N7 (symmetric PSD)
N7=np.zeros((14,14))
for i in range(7):
    N7[2*i,2*((i+1)%7)+1]=1.0
    N7[2*((i+1)%7)+1,2*i]=1.0
N7+=np.eye(14)
ev,evec=np.linalg.eigh(N7)
idx=np.argsort(ev)[::-1][:7]
U0=evec[:,idx]*np.sqrt(ev[idx])[None,:]
V0=U0.copy()
z=pack(U0,V0)
c=constraints(z); print('initial constraint max',np.max(np.abs(c)))
U,V=unpack(z)
# nullspace of Jacobian
J0=jac(z)
u,s,vt=np.linalg.svd(J0)
null=vt[np.sum(s>1e-7):] if False else vt[140:]
print('constraint rank',np.linalg.matrix_rank(J0, tol=1e-8),'null dim',null.shape[0])

def M_of(z):
    U,V=unpack(z); return U@V.T

def svals(M):
    return np.linalg.svd(M,compute_uv=False)

rng=np.random.default_rng(0)
results=[]
proj_cache=[]
# generate nullspace directions orthogonal to gauge? just random null vectors and step/project
for trial in range(120):
    d=null[rng.integers(null.shape[0])]
    # randomly mix a few null directions
    w=rng.normal(size=null.shape[0]); d=w@null
    d=d/np.linalg.norm(d)
    step=rng.choice([1e-3,3e-3,1e-2,3e-2,1e-1,0.3])
    zt=z+step*d
    try:
        sol=least_squares(constraints, zt, jac=jac, method='trf', max_nfev=60, ftol=1e-13, xtol=1e-13, gtol=1e-13)
        if np.max(np.abs(constraints(sol.x)))<1e-7:
            M=M_of(sol.x); sv=svals(M)
            # check affine constraints of M directly (diag I2, nonedges zero)
            sv=np.sort(sv)[::-1]
            nz=sv[sv>1e-9]
            # pseudo-determinant of rank-7 part
            if len(nz)>=7:
                P=float(np.prod(nz[:7]))
                g005=float((np.sum(sv**0.05))/2.0)
                results.append({'trial':trial,'step':float(step),'rank_est':int(np.sum(sv>1e-8)),
                                'svals':[float(x) for x in sv], 'pseudodet_first7':P, 'G_p_.05':g005})
                if len(results)<=6: print('trial',trial,'rank',np.sum(sv>1e-8),'sv',np.round(sv[:9],4),'P',P,'G.05',g005,flush=True)
    except Exception as e:
        pass
print('solutions found',len(results))
if results:
    best=min(results,key=lambda r:r['G_p_.05'])
    print('BEST G_p(.05)',best)
    Ps=[r['pseudodet_first7'] for r in results]
    print('pseudodet min/max',min(Ps),max(Ps))
    with open(os.path.join(OUT,'gp_rank7_manifold.json'),'w') as f: json.dump({'n_solutions':len(results),'best_Gp_0.05':best,'pseudodet_min':min(Ps),'pseudodet_max':max(Ps),'results':results[:30]},f,indent=1)
