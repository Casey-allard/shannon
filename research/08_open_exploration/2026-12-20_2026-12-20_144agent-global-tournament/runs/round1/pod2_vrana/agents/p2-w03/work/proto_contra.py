import math, itertools, time, json, warnings
warnings.filterwarnings('ignore')
import numpy as np
from scipy.optimize import linprog, milp, LinearConstraint, Bounds
from scipy.sparse import lil_matrix
import gutil as gl

def alpha_milp(A):
    n=A.shape[0]; edges=gl.edge_list(A)
    if not edges: return n
    M=lil_matrix((len(edges),n))
    for k,(i,j) in enumerate(edges): M[k,i]=1; M[k,j]=1
    res=milp(-np.ones(n),integrality=np.ones(n),bounds=Bounds(0,1),constraints=LinearConstraint(M.tocsr(),-np.inf,1))
    return int(round(-res.fun))

G={'K2':gl.clique_graph(2),'P6':gl.path(6),'C5':gl.cycle(5),'C7':gl.cycle(7),'Cbar7':gl.complement(gl.cycle(7)),'C9':gl.cycle(9),'Pet':gl.petersen()}
theta={}; alpha={}
for k,A in G.items():
    theta[k]=gl.theta_sdp(A); alpha[k]=alpha_milp(A)
    print(k,'n',A.shape[0],'alpha',alpha[k],'theta',round(theta[k],6),flush=True)

def r_of(name,lam):
    n=G[name].shape[0]
    return 1.0/max(float(alpha[name]), theta[name]**(1-2*lam)*n**lam)

def all_homs(A,B,limit=4000):
    # hom A -> B
    n=A.shape[0]; m=B.shape[0]
    order=sorted(range(n), key=lambda i:-int(A[i].sum()))
    res=[]; assign=[-1]*n
    def rec(k):
        if len(res)>=limit: return
        if k==n: res.append(tuple(assign)); return
        v=order[k]
        cand=list(range(m))
        for u in range(n):
            if A[v,u] and assign[u]>=0:
                cand=[w for w in cand if B[w,assign[u]]]
                if not cand: return
        for w in cand:
            assign[v]=w; rec(k+1); assign[v]=-1
            if len(res)>=limit: return
    rec(0)
    return res

def cone_rows(name,lam):
    """rows a, rhs: constraints a.b<=rhs of C(name)."""
    A=G[name]; n=A.shape[0]; rr=r_of(name,lam)
    rows=[]; rhs=[]
    # STAB(G)^circ: maximal independent sets of G (= maximal cliques of complement)
    for I in gl.maximal_cliques(gl.complement(A)):
        row=np.zeros(n); row[list(I)]=1.0; rows.append(row); rhs.append(1.0)
    # maximal cliques K: sum<=|K|r
    for K in gl.maximal_cliques(A):
        row=np.zeros(n); row[list(K)]=1.0; rows.append(row); rhs.append(len(K)*rr)
    # induced odd holes
    for k in [5,7,9]:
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
                    row=np.zeros(n); row[list(S)]=1.0; rows.append(row); rhs.append(k*rr)
    return np.array(rows), np.array(rhs), rr

def test_contra(lam):
    print('=== lambda',lam,'===')
    cones={k:cone_rows(k,lam) for k in G}
    for k in G: print(' cone',k,'rows',len(cones[k][0]),'r',round(cones[k][2],6))
    violations=[]
    for Hn in G:
        for Gn in G:
            if Hn==Gn: continue
            # H <= G requires hom \bar H -> \bar G
            dom=gl.complement(G[Hn]); cod=gl.complement(G[Gn])
            hs=all_homs(dom,cod,limit=3000)
            if not hs: continue
            rowsG,rhsG,_=cones[Gn]
            rowsH,rhsH,_=cones[Hn]
            nH=G[Hn].shape[0]; nG=G[Gn].shape[0]
            # maximize rowsH[i] . (a o psi) over a in C(G): c_w = sum_{v:psi(v)=w} rowsH[i,v]
            for psi in hs[:50]:
                for i,row in enumerate(rowsH):
                    c=np.zeros(nG)
                    for v in range(nH): c[psi[v]]+=row[v]
                    res=linprog(-c, A_ub=rowsG, b_ub=rhsG, bounds=[(0,None)]*nG, method='highs')
                    if -res.fun > rhsH[i]+1e-7:
                        violations.append((Hn,Gn,i,float(-res.fun),float(rhsH[i]),psi,res.x.tolist()))
                        break
                if violations and violations[-1][0]==Hn and violations[-1][1]==Gn: break
    print('num violation pairs',len(violations))
    for v in violations[:10]:
        print(' VIOL H<=G',v[0],'<=',v[1],'constraint idx',v[2],'max',v[3],'> rhs',v[4],'psi',v[5])
        print('   attained a=',np.round(v[6],6))
    return violations

vl=test_contra(0.02)
