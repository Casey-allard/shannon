#!/usr/bin/env python3
"""Phase 20 / w4: symmetry group cycle index and monomial-orbit reduction."""
import itertools,json,math,pathlib,time
import numpy as np
ROOT=pathlib.Path(__file__).resolve().parent.parent
OUT=ROOT/'outputs'/'01_symmetry_orbits.json'
P=7;D=6
verts=np.array(list(itertools.product(range(P),repeat=3)),dtype=int)
weights=np.array([49,7,1])
perms=list(itertools.permutations(range(3)))
signs=list(itertools.product((1,-1),repeat=3))
group=[]
for perm in perms:
    for sg in signs:
        group.append((perm,sg))
print('coord group',len(group),'total',len(group)*343,flush=True)

def cycle_type(perm_array):
    N=len(perm_array); seen=np.zeros(N,dtype=bool); cyc=[]
    for i in range(N):
        if not seen[i]:
            j=i;l=0
            while not seen[j]:
                seen[j]=True;l+=1;j=perm_array[j]
            cyc.append(l)
    return tuple(sorted(cyc))

types={}
t0=time.time()
for perm,sg in group:
    # g(x)_i = sg[i] * x[perm[i]]? perm applied to coords
    gx=verts[:,perm]*np.array(sg)[None,:]
    gx%=P
    gidx=gx@weights
    for tx in range(P):
      for ty in range(P):
       for tz in range(P):
        tarr=np.array([tx,ty,tz]); arr=((gx+tarr)%P)@weights
        ct=cycle_type(arr)
        types[ct]=types.get(ct,0)+1
print('unique cycle types',len(types),'wall',time.time()-t0,flush=True)

def fixed_monomials(ct,D):
    dp=[0]*(D+1);dp[0]=1
    for l in ct:
        if l>D: continue
        # multiply by 1/(1-t^l): for total degree ascending -> unbounded
        for d in range(l,D+1):
            dp[d]+=dp[d-l]
    return dp

# subgroup translations (only t): cycle types identity and 49 cycles length7
trans_orbits={}
# for degree<7: identity C(342+d,d), nonid0 (since cycle7 no fixed monomial degree<7); orbit count=#monomials/343? wait Burnside avg=(coeff_id+342*coeff_7)/343; coeff_id=C(342+d,d); coeff_7=0 for d<7
for d in range(D+1):
    mono=math.comb(342+d,d)
    trans_orbits[d]=(1 if d==0 else mono//343) if d<7 else None

orbits={}; dsum=0
for d in range(D+1):
    total=0
    for ct,mult in types.items():
        coef=fixed_monomials(ct,d)[d]
        total+=mult*coef
    assert total%(len(group)*343)==0,(d,total)
    orbits[d]=total//(len(group)*343)
    dsum+=orbits[d]
out={'group':{'translations':343,'coordinate_hyperoctahedral':48,'total_order':len(group)*343,
              'description':'F7^3 translations x (C2^3 semidirect S3) signed coordinate perms; subgroup of graph automorphism group; preserves P3 face and Q'},
     'degree':'monomials in 343 coordinate variables p_x',
     'unique_cycle_types':len(types),'cycle_type_multiplicities':{'|'.join(map(str,k)):v for k,v in sorted(types.items(),key=lambda kv:-kv[1])},
     'monomial_count_unconstrained_degree_d':{d:math.comb(342+d,d) for d in range(D+1)},
     'translation_orbits_degree_d':{d:trans_orbits[d] for d in range(D+1)},
     'full_group_orbits_degree_d':{d:orbits[d] for d in range(D+1)},
     'full_group_orbits_cumulative_degree_le_d':{d:sum(orbits[k] for k in range(d+1)) for d in range(D+1)},
     'wall_seconds':time.time()-t0,
     'note':'Ambient monomial counts before imposing 125 independent affine face constraints W3p=M1 (cubic Q restricted to dim218 face); orbit reduction gives upper bound on certificate dimension; affine ideal further reduces.'}
OUT.write_text(json.dumps(out,indent=2)+'\n')
print(json.dumps({k:out[k] for k in ('unique_cycle_types','monomial_count_unconstrained_degree_d','translation_orbits_degree_d','full_group_orbits_degree_d','full_group_orbits_cumulative_degree_le_d','wall_seconds')},indent=2))
print('wrote',OUT)
