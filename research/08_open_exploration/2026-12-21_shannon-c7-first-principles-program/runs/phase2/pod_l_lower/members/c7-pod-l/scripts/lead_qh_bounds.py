"""Lead phase2 consolidated checks for Q_H: construction, GL isomorphism, spectrum, alpha, omega,
Delsarte LP bound, Schrijver theta', Lovasz theta SDP, theta(Q_H^2) orbit-LP reference."""
import json, numpy as np, warnings, itertools
from scipy.optimize import milp, LinearConstraint, Bounds, linprog
import scipy.sparse as sp
import cvxpy as cp

B3=[(x,y,z) for x in (-1,0,1) for y in (-1,0,1) for z in (-1,0,1) if (x,y,z)!=(0,0,0)]
LINES=[(1,2,3),(1,2,4),(1,3,2),(1,3,5),(1,4,2),(1,4,5),(1,5,3),(1,5,4)]
def qrep(v,H):
    v0=v[0]%7; return ((v[1]-v0*H[1])%7,(v[2]-v0*H[2])%7)
def conn(H): return sorted(set(qrep(x,H) for x in B3))
def adj_from_S(S):
    G=[(a,b) for a in range(7) for b in range(7)]; idx={g:i for i,g in enumerate(G)}
    A=np.zeros((49,49),dtype=int)
    for i,g in enumerate(G):
        for s in S: A[i,idx[((g[0]+s[0])%7,(g[1]+s[1])%7)]]=1
    return A,G,idx
out={}
S=conn((1,2,3)); A,G,idx=adj_from_S(S); Sset=set(S)
out["S_size"]=len(S); out["degree"]=int(A.sum(1)[0]); out["edges"]=int(A.sum()//2)
out["triangles"]=int(np.trace(A@A@A)//6)
# spectrum
ev=np.linalg.eigvalsh(A.astype(float)); vals=[]
for x in ev:
    if not vals or abs(x-vals[-1][0])>1e-6: vals.append([float(x),1])
    else: vals[-1][1]+=1
out["spectrum"]=[(round(v,9),m) for v,m in vals]
# GL equivalence check
Gls=[(a,b,c,d) for a in range(7) for b in range(7) for c in range(7) for d in range(7) if (a*d-b*c)%7]
def apply(M,S):
    a,b,c,d=M; return {( (a*x+b*y)%7, (c*x+d*y)%7) for x,y in S}
base=set(S); eq={}; stab=[]
for H in LINES:
    SH=set(conn(H)); found=None
    for M in Gls:
        if apply(M,base)==SH: found=M; break
    eq[str(H)]=found
for M in Gls:
    if apply(M,base)==base: stab.append(M)
out["GL_equivalent_all8"]=all(v is not None for v in eq.values()); out["GL_maps"]=eq; out["stabilizer_order"]=len(stab)
# alpha and omega via MILP
def max_indep(edges):
    rows=[];cols=[];data=[]
    for r,(i,j) in enumerate(edges): rows+=[r,r];cols+=[i,j];data+=[1.,1.]
    M=sp.csr_matrix((data,(rows,cols)),shape=(len(edges),49))
    res=milp(c=-np.ones(49),integrality=np.ones(49),bounds=Bounds(0,1),constraints=LinearConstraint(M,-np.inf,np.ones(len(edges))),options={"time_limit":120})
    return (int(round(-res.fun)) if res.fun is not None else None), int(res.status)
E=[(i,j) for i in range(49) for j in range(i+1,49) if A[i,j]==1]
EC=[(i,j) for i in range(49) for j in range(i+1,49) if A[i,j]==0]
out["alpha_MILP"]=max_indep(E); out["omega_MILP"]=max_indep(EC)
# Delsarte LP (translation scheme): a_0=1, a_g>=0 allowed diff (nonedges), Fourier ahat>=0, maximize |C|=1+sum mult*a_pair
allowed=[g for g in G if g!=(0,0) and g not in Sset]
pairs=[]; mult=[]; seen=set()
for g in allowed:
    ng=((-g[0])%7,(-g[1])%7)
    if g in seen: continue
    if ng==g: pairs.append((g,None)); mult.append(1); seen.add(g)
    else: pairs.append((g,ng)); mult.append(2); seen.add(g); seen.add(ng)
chars=[(a,b) for a in range(7) for b in range(7)]
Aub=[]; bub=[]
for a in chars:
    row=[]
    for (g,ng) in pairs:
        c=np.cos(2*np.pi*(a[0]*g[0]+a[1]*g[1])/7); row.append(c if ng is None else 2*c)
    Aub.append([-v for v in row]); bub.append(1.0)
res=linprog([-m for m in mult],A_ub=np.array(Aub),b_ub=np.array(bub),bounds=[(0,None)]*len(pairs),method='highs')
out["delsarte_LP_bound"]=float(1-res.fun) if res.fun is not None else None
out["theta_Q_exact_float"]=3.3176672073940954**3/7
# Schrijver theta' and theta SDP
def theta_sdp(n,edges,nonneg=False):
    X=cp.Variable((n,n),symmetric=True); cons=[X>>0,cp.trace(X)==1]
    for a,b in edges: cons.append(X[a,b]==0)
    if nonneg: cons.append(X>=0)
    pr=cp.Problem(cp.Maximize(cp.sum(X)),cons)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore"); pr.solve(solver='CLARABEL',tol_gap_abs=1e-10,tol_gap_rel=1e-10,tol_feas=1e-10,max_iter=2000)
    return float(pr.value) if pr.value is not None else None, pr.status
out["theta_SDP"]=theta_sdp(49,E,False)
out["theta_prime_SDP"]=theta_sdp(49,E,True)
out["fractional_clique_cover_bound"]=49/out["omega_MILP"][0]
with open('outputs/lead_qh_bounds.json','w') as f: json.dump(out,f,indent=1)
for k,v in out.items():
    if k!="GL_maps": print(k,":",v)
