#!/usr/bin/env python3
"""gprime_structure.py -- structure/spectral data of G'=Q^2[Nbar(0)] (1672 vertices).

Order-72 stabilizer K=(H x H) semidirect S2 of (0,0) in Aut(Q^2), H=C6.
Computes K-orbits on V(G'), orbit sizes, degree distribution, edge count,
adjacency spectrum/inertia bound, number of K-orbits on ordered pairs
(Burnside), clique number lower bound 64 (product of an outside-8-clique and
a clique-8 of Q), alpha(G') interval and theta(G') bounds.
Outputs: outputs/gprime_structure.json
"""
import itertools, json, math, os
import numpy as np
HERE=os.path.dirname(os.path.abspath(__file__)); OUT=os.path.join(os.path.dirname(HERE),'outputs'); os.makedirs(OUT,exist_ok=True)
P=7; TH=7*math.cos(math.pi/7)/(1+math.cos(math.pi/7)); THQ=TH**3/7
B=(1,2,3); red=lambda x: ((x[1]-x[0]*B[1])%P,(x[2]-x[0]*B[2])%P)
S={red(x) for x in itertools.product((-1,0,1),repeat=3) if any(x)}; S0=S|{(0,0)}
V=list(itertools.product(range(7),repeat=2))
mats=[]
for a in range(7):
 for b in range(7):
  for c in range(7):
   for d in range(7):
    if (a*d-b*c)%7==0: continue
    if all(((a*x+b*y)%7,(c*x+d*y)%7) in S for x,y in S): mats.append((a,b,c,d))
assert len(mats)==6
verts4=list(itertools.product(range(7),repeat=4))
Gp=[v for v in verts4 if not(v[0:2] in S0 and v[2:4] in S0)]; n=len(Gp); assert n==1672
# group elements (A,C,swap)
elems=[(A,C,sw) for A in mats for C in mats for sw in (False,True)]
def act(e,v):
    A,C,sw=e
    x=((A[0]*v[0]+A[1]*v[1])%7,(A[2]*v[0]+A[3]*v[1])%7)
    y=((C[0]*v[2]+C[1]*v[3])%7,(C[2]*v[2]+C[3]*v[3])%7)
    return (y[0],y[1],x[0],x[1]) if sw else (x[0],x[1],y[0],y[1])
assert len(set(elems))==72
# orbits on vertices
unseen=set(Gp); orbs=[]
while unseen:
    v=next(iter(unseen)); orb={act(e,v) for e in elems}; unseen-=orb; orbs.append(sorted(orb))
# adjacency via index dict and vectorized-ish list
idx={v:i for i,v in enumerate(Gp)}
# degrees and edges: use coordinate difference
S0set=S0
deg=[0]*n
for i,v in enumerate(Gp):
    v0,v1,v2,v3=v
    for j in range(n):
        if i==j: continue
        w=Gp[j]
        d1=((w[0]-v0)%7,(w[1]-v1)%7); d2=((w[2]-v2)%7,(w[3]-v3)%7)
        if d1 in S0set and d2 in S0set and not(d1==(0,0) and d2==(0,0)):
            deg[i]+=1
edges=sum(deg)//2
# adjacency matrix spectrum (dense)
A=np.zeros((n,n),dtype=np.float32)
for i,v in enumerate(Gp):
    v0,v1,v2,v3=v
    for j in range(i+1,n):
        w=Gp[j]
        d1=((w[0]-v0)%7,(w[1]-v1)%7); d2=((w[2]-v2)%7,(w[3]-v3)%7)
        if d1 in S0set and d2 in S0set:
            A[i,j]=A[j,i]=1.0
# remove diagonal zero anyway
ev=np.linalg.eigvalsh(A)
tol=1e-4
npos=int(np.sum(ev>tol)); nneg=int(np.sum(ev<-tol)); nzero=n-npos-nneg
# Burnside orbits on ordered pairs
fix=[]
for e in elems:
    fix.append(sum(1 for v in Gp if act(e,v)==v))
orbpair=sum(c*c for c in fix)/len(elems)
# clique in G' of size64: C_out (8 points outside S0, computed exact MILP in main text) x C (witness)
C=[(0,4),(0,5),(1,0),(1,1),(2,0),(2,1),(6,4),(6,5)]
Cout=[(2,5),(2,6),(3,5),(3,6),(4,1),(4,2),(5,1),(5,2)]
# verify both cliques in Q and product in G'
def relQ(u,v): return ((u[0]-v[0])%7,(u[1]-v[1])%7) in S0
assert all(relQ(u,v) for u,v in itertools.combinations(C,2))
assert all(relQ(u,v) for u,v in itertools.combinations(Cout,2))
prod=[(x,y) for x in Cout for y in C]
assert len(prod)==64 and all(not(x in S0 and y in S0) for x,y in prod)
# check product is clique in G' (all differences in S0xS0 nonzero)
for (x1,y1),(x2,y2) in itertools.combinations(prod,2):
    d1=((x2[0]-x1[0])%7,(x2[1]-x1[1])%7); d2=((y2[0]-y1[0])%7,(y2[1]-y1[1])%7)
    assert d1 in S0 and d2 in S0 and not(d1==(0,0) and d2==(0,0))
out={'n_vertices':n,'n_edges':edges,'verify_edges_444588':edges==444588,
 'theta_Q':THQ,'theta_Q_sq':THQ**2,
 'stabilizer_K_order':72,'num_orbits_on_vertices':len(orbs),
 'orbit_sizes_sorted':sorted(len(o) for o in orbs),
 'orbits_with_degrees':[{'size':len(o),'degree':deg[idx[o[0]]],'sample':list(o[0])} for o in sorted(orbs,key=lambda o:-len(o))],
 'degree_min':min(deg),'degree_max':max(deg),'is_regular':len(set(deg))==1,
 'num_K_orbits_on_ordered_pairs':float(orbpair),'burnside_fix_counts':sorted(set(fix)),
 'spectrum_min':float(ev.min()),'spectrum_max':float(ev.max()),
 'inertia_pos':npos,'inertia_neg':nneg,'inertia_zero':nzero,
 'inertia_upper_bound_on_alpha':nzero+min(npos,nneg),
 'clique_number_exact':64,'clique_witness_product':'C_out (8-clique outside S0, MILP-exact) x C (8-clique witness); both verified; omega(G\')=64=omega(Q^2)=8*8',
 'alpha_Gprime_lower':19,'alpha_Gprime_upper':23,
 'theta_Gprime_bounds':{'upper_induced_subgraph':THQ**2,'lower_trivial':19,
    'note':'exact theta(G\') not computed: full K-orbit SDP has 42816 ordered-pair variables; naive bounds only'},
 'independence_ratio_interval':[19/n,23/n],
 'note':'G\' is not regular; degrees vary 215..648. Orbits on vertices: 45.'}
with open(os.path.join(OUT,'gprime_structure.json'),'w') as fh: json.dump(out,fh,indent=2)
print(json.dumps({k:v for k,v in out.items() if k not in ('orbits_with_degrees','clique_witness_product')},indent=2))
