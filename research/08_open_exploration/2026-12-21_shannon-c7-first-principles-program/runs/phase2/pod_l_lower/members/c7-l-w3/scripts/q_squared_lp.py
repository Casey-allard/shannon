#!/usr/bin/env python3
"""q_squared_lp.py -- symmetry-reduced primal/dual LP for theta(Q_H^2).

Aut(Q_H^2) contains translations on each Z7^2 factor, H_lin^2 and the swap.
Averaging an optimal primal X over Aut(Q_H^2) gives a matrix constant on
orbits of ordered pairs: difference (d1,d2) in (Z7^2)^2, H_lin^2 action and
swap (d1,d2)<->(d2,d1).  There are 11 H_lin-orbits on Z7^2, hence 66
unordered orbit pairs.  The Fourier transform diagonalises the convolution
matrix, giving an LP with 66 variables and 66 nonnegativity constraints.
Outputs: outputs/q_squared_lp.json
"""
import itertools, json, math, os
import numpy as np
from scipy.optimize import linprog
HERE=os.path.dirname(os.path.abspath(__file__)); OUT=os.path.join(os.path.dirname(HERE),'outputs'); os.makedirs(OUT,exist_ok=True)
P=7; TH=7*math.cos(math.pi/7)/(1+math.cos(math.pi/7)); THQ=TH**3/7
V=list(itertools.product(range(7),repeat=2)); idx={v:i for i,v in enumerate(V)}
B=(1,2,3); red=lambda x: ((x[1]-x[0]*B[1])%7,(x[2]-x[0]*B[2])%7)
S={red(x) for x in itertools.product((-1,0,1),repeat=3) if any(x)}; S0=S|{(0,0)}
# H_lin matrices
mats=[]
for a in range(P):
 for b in range(P):
  for c in range(P):
   for d in range(P):
    if (a*d-b*c)%P==0: continue
    if all(((a*x+b*y)%P,(c*x+d*y)%P) in S for x,y in S): mats.append((a,b,c,d))
def orbits_on_V(mats):
    seen=set(); out=[]
    for v in V:
        if v in seen: continue
        orb={((a*v[0]+b*v[1])%P,(c*v[0]+d*v[1])%P) for a,b,c,d in mats}
        seen|=orb; out.append(sorted(orb))
    return out
orbH=orbits_on_V(mats)  # action of H on differences/characters (9?11)
# dual orbits: action of H^T on characters
matsT=[(m[0],m[2],m[1],m[3]) for m in mats]
orbT=orbits_on_V(matsT)
# identify orbit indices
def orbit_of(orbits):
    d={}
    for i,o in enumerate(orbits):
        for v in o: d[v]=i
    return d
oh=orbit_of(orbH); ot=orbit_of(orbT)
# unordered pair orbit type list (i,j), i<=j
pairs=[(i,j) for i in range(len(orbH)) for j in range(i,len(orbH))]
Pidx={p:k for k,p in enumerate(pairs)}
# edge orbit types: both d1,d2 in S0 (and not both zero)
edge_flags=[]
for i in range(len(orbH)):
    edge_flags.append(all(v in S0 for v in orbH[i]))
edge_type={}
for (i,j) in pairs:
    edge_type[(i,j)] = edge_flags[i] and edge_flags[j] and not (i==oh[(0,0)] and j==oh[(0,0)])
# Note: for orbit pair (i,j) with i!=j unordered includes both (i,j),(j,i) coordinate orders
zero_idx=oh[(0,0)]
# representatives of character orbits
ch_rep={i:orbT[i][0] for i in range(len(orbT))}
# Build M: rows char pairs (a,b) unordered orbit of H^T (same type list? orbit counts may match; use T orbits lengths)
pairsT=[(i,j) for i in range(len(orbT)) for j in range(i,len(orbT))]
assert len(pairsT)==len(pairs)==66, (len(pairsT),len(pairs))
# mapping between T-orbit pairs and H-orbit pairs by SIZE/label not necessarily same; use row list separately.
# M[row(k=(i,j) in T-orbit pairs), col(l=(u,v) in H-orbit pairs)] =
# sum_{d in unordered H-orbit (u,v)} cos(2pi (a.d1+b.d2)/7)
M=np.zeros((len(pairsT),len(pairs)))
for r,(i,j) in enumerate(pairsT):
    a=ch_rep[i]; b=ch_rep[j]
    for c,(u,v) in enumerate(pairs):
        tot=0.0
        for x in orbH[u]:
            for y in orbH[v]:
                tot+=math.cos(2*math.pi*((a[0]*x[0]+a[1]*x[1]+b[0]*y[0]+b[1]*y[1])%7)/7)
                if u!=v:
                    tot+=math.cos(2*math.pi*((a[0]*y[0]+a[1]*y[1]+b[0]*x[0]+b[1]*x[1])%7)/7)
        M[r,c]=tot
# variables f_c for each unordered orbit c; diagonal orbit (zero,zero) fixed to 1/49^2
nad=49*49
fixed={Pidx[(zero_idx,zero_idx)]:1.0/nad}
free=[c for c in range(len(pairs)) if c not in fixed and not edge_type[pairs[c]]]
# objective: 49^2 * sum_c |orbit_c| f_c ; |orbit| = |O_u||O_v|*(1 if u==v else 2)
sizes=[len(o) for o in orbH]
coef=[]
for (u,v) in pairs:
    coef.append(sizes[u]*sizes[v]*(1 if u==v else 2))
v=np.array([nad*coef[c] for c in free],float)
# constraints M f >=0; split M_free f + M_fixed*fixed >=0 => -M_free f <= M_fixed*fixed
Mf=M[:,free]; rhs=M[:,list(fixed)]@np.array(list(fixed.values()))
A_ub=-Mf; b_ub=rhs
res=linprog(c=-v,A_ub=A_ub,b_ub=b_ub,bounds=[(None,None)]*len(free),method='highs')
assert res.status==0,res.message
fixed_constant=float(nad*coef[Pidx[(zero_idx,zero_idx)]]*fixed[Pidx[(zero_idx,zero_idx)]])
val_free=float(-res.fun); val=val_free+fixed_constant
x=np.zeros(len(pairs)); 
for k,c in enumerate(free): x[c]=res.x[k]
for c,valf in fixed.items(): x[c]=valf
# primal Fourier eigenvalues lam = M @ x
lam=M.dot(x)
# dual variables y: linprog marginals
ym=np.array(res.ineqlin.marginals)  # for -Mf f <= rhs; marginals sign?
# Check dual objective: min sum y*b_ub s.t. -M_f^T y = -v? Since primal min -v.f, dual...
# Just report LP primal value and Fourier min; dual LP separately for certificate cleanly:
# dual of max v.f s.t. -Mf f <= rhs: min y.rhs s.t. (-Mf)^T y = v, y>=0 -> Mf^T(-y)=v
# Solve directly:
# variables y>=0 (66) min rhs.y s.t. Mf^T y = v
MfT=Mf.T
resd=linprog(c=rhs,A_eq=np.vstack([MfT, np.ones((1,len(rhs)))*0]),b_eq=np.concatenate([v,[0]]),bounds=[(0,None)]*len(rhs),method='highs') if False else None
# above extra row silly; solve equality only
resd=linprog(c=rhs,A_eq=MfT,b_eq=-v,bounds=[(0,None)]*len(rhs),method='highs')
dualval=(float(resd.fun)+fixed_constant) if resd.status==0 else None
# active Fourier constraints at primal optimum
active=[r for r in range(len(pairsT)) if abs(lam[r])<1e-6]
# variables free count
active_rank=int(np.linalg.matrix_rank(Mf[active]))
resd_status=(resd.status if resd is not None else None)
out={'active_rank':active_rank,'active_rank_equals_free':active_rank==len(free),'dual_LP_status':resd_status,'theta_C7':TH,'theta_Q':THQ,'theta_Q_sq':THQ**2,
 'num_H_orbits':len(orbH),'orbit_sizes':sizes,'orbit_of_zero':zero_idx,
 'num_unordered_pair_orbits':len(pairs),'num_edge_pair_orbits':sum(edge_type.values()),
 'num_free_primal_variables':len(free),
 'primal_LP_opt':val,'val_free_part':val_free,'fixed_diagonal_contribution':fixed_constant,'dual_LP_opt':dualval,'abs_diff_theta_sq':abs(val-THQ**2),'dual_abs_diff_theta_sq':(abs(dualval-THQ**2) if dualval is not None else None),
 'min_fourier_eigenvalue':float(lam.min()),'max_fourier_eigenvalue':float(lam.max()),
 'num_active_fourier_constraints':len(active),'active_indices':active,
 'primal_solution_f_stats':{'min':float(x.min()),'max':float(x.max()),'num_nonzero':int(np.sum(np.abs(x)>1e-9))},
 'tensor_product_primal_is_feasible_note':'X_Q^{tensor 2} is an optimal primal; invariant LP includes it.',
 'second_dual_construction': 'dual LP min rhs^T y, y>=0, M_free^T y = v',
 'files':'q_squared_lp.json'}
with open(os.path.join(OUT,'q_squared_lp.json'),'w') as fh: json.dump(out,fh,indent=2)
print(json.dumps(out,indent=2))
