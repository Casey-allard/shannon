#!/usr/bin/env python3
"""fiber_bound_and_20set.py -- proof certificate for alpha(Q^2)<=24 and 20-set defects.

(1) Row-fibre/clique-cover upper bound:
    For independent S in Q^2=Q strong Q, row fibres S_x={y:(x,y) in S}
    are independent in Q; for every clique C of Q, U_C=union_{x in C} S_x is
    independent in Q (if x=x' or x~x' and y~y' would give a conflict in Q^2;
    for x!=x' in C they are adjacent and no cross related pair can occur).
    Hence sum_{x in C}|S_x|<=alpha(Q)=4.
    Averaging all |Aut(Q)|=294 images of a maximum clique C (size8) gives a
    fractional clique cover with each vertex covered 48=294*8/49 times.
    Weight 1/48 on each image: total weight 294/48=49/8, so
    |S| <= (49/8)*4 = 122.5/... =24.5, integer => alpha(Q^2)<=24.
(2) Verify 20-set from phase2 (q2_ils points), translate one point to 0,
    check independence, 19 points in G'=Q^2[Nbar(0)], defects delta, phi.
Outputs: outputs/fiber_bound_and_20set.json
"""
import itertools, json, math, os
import numpy as np
from scipy.optimize import linprog
HERE=os.path.dirname(os.path.abspath(__file__)); OUT=os.path.join(os.path.dirname(HERE),'outputs'); os.makedirs(OUT,exist_ok=True)
P=7; TH=7*math.cos(math.pi/7)/(1+math.cos(math.pi/7)); THQ=TH**3/7
B=(1,2,3); red=lambda x: ((x[1]-x[0]*B[1])%P,(x[2]-x[0]*B[2])%P)
S={red(x) for x in itertools.product((-1,0,1),repeat=3) if any(x)}; S0=S|{(0,0)}
V=list(itertools.product(range(7),repeat=2)); idx={v:i for i,v in enumerate(V)}; N=49
def relQ(u,v): return ((u[0]-v[0])%P,(u[1]-v[1])%P) in S0
# H linear stabilizer
mats=[]
for a in range(7):
 for b in range(7):
  for c in range(7):
   for d in range(7):
    if (a*d-b*c)%7==0: continue
    if all(((a*x+b*y)%7,(c*x+d*y)%7) in S for x,y in S): mats.append((a,b,c,d))
assert len(mats)==6
# clique witness8 from phase2 w5 q_maps.json (verify)
C=[(0,4),(0,5),(1,0),(1,1),(2,0),(2,1),(6,4),(6,5)]
assert all(relQ(u,v) for u,v in itertools.combinations(C,2))
assert all(relQ(u,u) for u in C)
# Aut images A x + t
images=[]
for A in mats:
 for t in V:
  img=frozenset(((A[0]*x+A[1]*y+t[0])%7,(A[2]*x+A[3]*y+t[1])%7) for x,y in C)
  images.append(img)
# verify each image is clique and count coverage
cov={v:0 for v in V}
for im in images:
 for v in im: cov[v]+=1
assert all(c==48 for c in cov.values()), set(cov.values())
assert all(all(relQ(u,v) for u,v in itertools.combinations(im,2)) for im in images)
# alpha(Q)=4 verified/known exact: independent set counts from phase2; max clique=8.
# ---- 20-set from phase2 w1 q2_ils.json (points)
pts=[[[1,0],[4,4]],[[3,3],[2,4]],[[4,3],[0,3]],[[6,3],[2,6]],[[1,6],[6,5]],[[6,6],[5,3]],[[0,4],[4,0]],[[3,0],[4,4]],[[2,5],[4,0]],[[2,2],[0,3]],[[6,6],[3,2]],[[3,0],[6,5]],[[1,4],[2,6]],[[0,2],[6,1]],[[5,1],[6,1]],[[5,1],[1,1]],[[1,2],[1,1]],[[4,5],[5,3]],[[5,4],[2,4]],[[3,5],[3,2]]]
pts=[( (a[0],a[1]), (b[0],b[1]) ) for a,b in pts]
assert len(pts)==20
def conflict_pairs(S):
    bad=[]
    for i in range(len(S)):
        for j in range(i+1,len(S)):
            (a,b)=S[i]; (c,d)=S[j]
            if relQ(a,c) and relQ(b,d): bad.append((i,j))
    return bad
assert conflict_pairs(pts)==[]
# translate by first point
p0=pts[0]; translated=[(((a[0]-p0[0][0])%7,(a[1]-p0[0][1])%7),((b[0]-p0[1][0])%7,(b[1]-p0[1][1])%7)) for a,b in pts]
assert (translated[0][0],translated[0][1])==((0,0),(0,0))
# others in G'?
inGp=sum(1 for a,b in translated[1:] if not(a in S0 and b in S0))
# ---- Q dual w (recompute LP quickly)
chars=V
Amat=np.array([[math.cos(2*math.pi*((a[0]*s[0]+a[1]*s[1])%7)/7) for s in sorted(S)] for a in chars])
A_ub=np.hstack([-Amat,-np.ones((N,1))]); b=np.zeros(N); b[0]=-49.0
cvec=np.zeros(len(S)+1); cvec[-1]=1
res=linprog(cvec,A_ub=A_ub,b_ub=b,bounds=[(None,None)]*(len(S)+1),method='highs'); assert res.status==0
y=res.x[:-1]; t=float(res.x[-1]); w=Amat.dot(y)+t
# phi for 20-set in Q^2: sum positive mu |hat|^2 /(49^2*|S|), mu=w(a1)w(a2)
posw=[i for i in range(N) if w[i]>1e-7]
def ft2(Sset,a1,a2):
    aa=chars[a1]; bb=chars[a2]
    return sum(np.exp(-2j*math.pi*((aa[0]*v[0][0]+aa[1]*v[0][1]+bb[0]*v[1][0]+bb[1]*v[1][1])%7)/7.0) for v in Sset)
tot=0.0; wd=0.0
for a1 in posw:
    for a2 in posw:
        if a1==0 and a2==0: continue
        val=abs(ft2(translated,a1,a2))**2
        tot+=val
        mu2=w[a1]*w[a2]-(49.0**2 if (a1==0 and a2==0) else 0.0)
        wd+=mu2*val/(49.0**2)
phi=tot/(49.0**2*20)
delta=1-20/THQ**2
# bounds use mu_max1=25.2707441, mu_min1=2.227515...
mu_pos=[float(w[i]) for i in range(N) if i!=0 and w[i]>1e-7]
mu_max2=49.0*max(mu_pos); mu_min2=min(mu_pos)**2
out={
 'theta_Q':THQ,'theta_Q_sq':THQ**2,
 'alpha_Q_known_exact':4,'clique_witness':C,'clique_size':8,
 'aut_order':294,'num_clique_images_with_multiplicity':len(images),'coverage_per_vertex':48,
 'fractional_clique_cover_total_weight':294/48,'fractional_clique_cover_exact':'49/8=6.125',
 'row_fibre_derivation':'for each clique C of Q, union of row fibres S_x is independent in Q => sum_{x in C}|S_x|<=alpha(Q)=4; weighted sum over 294 clique images/48 gives |S|<=4*(294/48)=24.5, integer => alpha(Q^2)<=24',
 'alpha_Q2_upper':24,'alpha_Q2_lower':20,'alpha_Q2_interval':[20,24],
 'alpha_Gprime_interval':[19,23],
 'twenty_set':{'independent_verified':True,'size':20,'translated_to_contain_origin':True,
   'others_nonadjacent_to_origin':inGp,'in_Gprime_count':inGp,
   'delta_2':delta,'phi_2':phi,
   'phi_2_bounds':[THQ**2*delta/mu_max2, THQ**2*delta/mu_min2],
   'weighted_defect_lhs':wd,'weighted_defect_rhs':20*(THQ**2-20),'weighted_defect_abs_err':abs(wd-20*(THQ**2-20))},
 'note':'The 20-set lies in G\' after translation; alpha(G\')>=19. The fibre bound gives alpha(Q^2)<=24, improving phase2 [20,27] to [20,24] and alpha(G\')<=23.'
}
with open(os.path.join(OUT,'fiber_bound_and_20set.json'),'w') as fh: json.dump(out,fh,indent=2)
print(json.dumps({k:v for k,v in out.items() if k!='clique_witness'},indent=2))
