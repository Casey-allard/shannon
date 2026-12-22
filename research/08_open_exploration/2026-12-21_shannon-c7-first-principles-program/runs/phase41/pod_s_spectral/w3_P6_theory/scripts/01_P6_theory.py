#!/usr/bin/env python3
"""Phase 41: P6 face geometry, rank, vertices (crystal coset coverage), KKT and random-objective theory."""
import itertools,json,math,os,numpy as np
HERE=os.path.dirname(os.path.dirname(os.path.abspath(__file__)));OUT=os.path.join(HERE,'outputs');os.makedirs(OUT,exist_ok=True)
P=7
# all 7 n6 hitting orbit reps (rows w_i=(v1_i,v2_i)) from Phase27 w2
rowslist=[[[0,1],[0,2],[0,3],[1,0],[2,0],[3,0]],[[0,1],[0,2],[0,3],[1,0],[2,0],[3,1]],[[0,1],[0,2],[0,3],[1,0],[2,1],[3,1]],[[0,1],[0,2],[0,3],[1,0],[2,1],[3,2]],[[0,1],[0,2],[0,3],[1,0],[2,1],[3,4]],[[0,1],[0,2],[1,0],[1,2],[2,5],[3,3]],[[0,1],[0,2],[1,0],[1,3],[2,0],[3,6]]]
P6pts=[x for x in itertools.product(range(7),repeat=6) if all(c in (0,1,2,5,6) for c in x)]
def nullspace_mod(K):
 r=K.shape[0];M=K.copy()%7;piv=[];row=0
 for col in range(6):
  sel=None
  for i in range(row,r):
   if M[i,col]%7:sel=i;break
  if sel is None:continue
  M[[row,sel]]=M[[sel,row]];inv=pow(int(M[row,col])%7,-1,7);M[row]=M[row]*inv%7
  for i in range(r):
   if i!=row and M[i,col]%7:M[i]=(M[i]-M[i,col]*M[row])%7
  piv.append(col);row+=1
  if row==r:break
 free=[c for c in range(6) if c not in piv];basis=[]
 for fc in free:
  v=np.zeros(6,dtype=int);v[fc]=1
  for i,pcol in enumerate(piv):v[pcol]=(-M[i,fc])%7
  basis.append(v)
 return np.array(basis)
checks=[]
P6arr=np.array(P6pts)
for oi,rows in enumerate(rowslist):
 K=np.array([[r[0] for r in rows],[r[1] for r in rows]])
 Hmat=nullspace_mod(K)
 synd=set(map(tuple,((P6arr@Hmat.T)%7).tolist()))
 bad=[a for a in itertools.product(range(7),repeat=2) if a!=(0,0) and not any(int((a@K)[j])%7 in (3,4) for j in range(6))]
 checks.append({'orbit':oi,'rows':rows,'cosets_total':7**4,'cosets_hit_P6':len(synd),'K_plus_P6_all':len(synd)==7**4,'hitting_bad':len(bad),'crystal_support':7**4})
out={'P6':{'N':7**6,'rank_W6':5**6,'affine_dim':7**6-5**6,'support_bound_generic_vertex':5**6,'sum_implied':'1^T W6 p=(7/theta)^6 sum p = theta^-6*7^6=(7/theta)^6 => sum p=1 from W6p=theta^-6 1','known_crystal_support':7**4},
 'coset_vertex_checks':checks,
 'vertex_proof':'p uniform on H=Kperp (support2401). q supported H with Wq=0 => Fourier q supported zero eigen A6, and q supported H => qhat constant on K-cosets. qhat(0)=0 (lambda0>0), so zero on entire zero coset K. If every nonzero K-coset intersects P6={0,+-1,+-2}^6 where W eigen nonzero, qhat=0 on all cosets => q=0. Hence W restricted to columns H injective and p is an extreme point/vertex of full P6. Checked K+P6=F7^6 for all7 hitting orbit reps (cosets hit2401/2401); GL2/coordinate signs/perms preserve, exhaustiveness of7 orbits from Phase27 => all n6 crystals are vertices.',
 'known_values':{'lead_K6':{'R2':0.190253473026,'Rphi':0.328820050558,'RJ':-0.020822570100,'D':13,'note':'lead baseline R2 .190 not .030747; lead K6 rows v1=(1,1,2,4,6,4),v2=(5,3,2,1,5,6)'},
    'Kstar_orbit5_canonical_order':{'R2':0.030747107975,'Rphi':0.328194578473,'RJ':-0.020398119960,'D':11},
    'global_n6_R2_min_separate':{'R2':0.021955432225,'note':'orbit5 some ordering; Rphi at that point .312163109 not .296847'},
    'global_n6_Rphi_min_separate':{'Rphi':0.296847404346,'note':'orbit1 some ordering; R2 there .047651994 not .021955'},
    'flag':'lead baseline .030747108/.296847404 pairs K* R2 with global Rphi-min at another orbit/order; they are separate minima, not simultaneous.'},
 'random_objective_vertex':{'generic_support':'generic nondegenerate vertex has |supp|=rank(W6)=15625 (basic feasible support bound); random Gaussian objective selects a generic vertex a.s.; crystals support2401 are highly degenerate vertices with 115248 active zeros vs generic102024 zeros.',
   'crystal_normal_cone':'p=uniform H optimal for maximize c.p iff exists y=W6 lambda in range(W6)=ker(W6)^perp with y_j=c_j on H and c_j<=y_j off H (plus sum multiplier if used; sum redundant). Equivalent c lies in a full-dimensional but narrow normal cone cut by115248 inequalities; probability under random c is solid angle, expected tiny/possibly positive; random objectives mostly return non-crystal support15625 vertices.',
   'sampling_implication':'Random LP vertices are not uniform over all vertices and unlikely to hit degenerate 2401-support crystals; targeted c inside normal cone (or structured objectives aligned with K) needed to sample known crystals; generic vertices may have larger D/R2/Rphi; no guarantee/observed bound yet (w2/w4).'},
 'mixtures_local':{'P6_convex':'convex combinations of vertices remain P6; nonlinear R2/Rphi can in principle dip interior (Phase37/38 n9 pairs showed interior humps only); no convexity theorem.',
   'local_moves':'face moves change support/columns; KKT at vertex: reduced costs; edge directions d in kerW with d outside support>=0; adjacent vertices via ratio test; may explore non-crystal vertices/edges.',
   'barriers':'no all-n proof; random vertex distribution/coverage unknown; barG/G3/finite-state crystal-specific.'}}
with open(os.path.join(OUT,'01_P6_theory.json'),'w') as f:json.dump(out,f,indent=2)
print('checks all',all(x['K_plus_P6_all'] for x in checks),'bad',[(x['orbit'],x['hitting_bad']) for x in checks]);print('rank',out['P6'])
