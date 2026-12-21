#!/usr/bin/env python3
"""Independent audit of Phase8/9 Pod L histogram claims using read-only phase8 lead files."""
import os,sys,json,itertools,collections
HERE=os.path.dirname(os.path.abspath(__file__)); OUT=os.path.join(HERE,'..','outputs')
ROOT=os.path.normpath(os.path.join(HERE,'..','..','..','..','..'))
P8=os.path.join(ROOT,'runs','phase8','pod_l_lower','members','c7-pod-l')
sys.path.insert(0,os.path.join(P8,'scripts'))
import build_cuts
S,V,idx,maxc,cliques,perms=build_cuts.build()
out={'input':'phase8 lead known_union_all.json/fixedW_a*.json read-only'}
reps=json.load(open(os.path.join(P8,'outputs','known_union_all.json')))['reps']
out['known_count']=len(reps); out['a_distribution_known']=dict(sorted(collections.Counter(m.count(2) for m in reps).items()))
out['known_sum22']=all(sum(m)==22 for m in reps); out['known_entries_0_1_2']=all(set(m)<=set([0,1,2]) for m in reps)
out['known_clique_ok']=all(all(sum(m[i] for i in C)<=4 for C in cliques) for m in reps)
stab=[p for p in perms if p[0]==0]
out['aut_order']=len(perms); out['stab0_order']=len(stab)
# verify perms are bijections and fix? order only count
out['perms_bijective']=all(sorted(p)==list(range(49)) for p in perms)
# independently enumerate Stab0 orbits of W={0}+subset via canonical min image
def canonW(W):
    W=set(W); return min(tuple(sorted(p[i] for i in W)) for p in stab)
for a in [1,2,3]:
    r=json.load(open(os.path.join(P8,'outputs',f'fixedW_a{a}.json')))
    repsW=[tuple(x['W']) for x in r]
    statuses=dict(collections.Counter(x.get('status') for x in r))
    # enumerate all a-subsets containing0 up to Stab0; compare canonical set
    allcanon=set()
    for sub in itertools.combinations(range(1,49),a-1):
        allcanon.add(canonW((0,)+sub))
    repcanon=set(canonW(W) for W in repsW)
    # orbit size distribution of W under stab
    orbitsizes=collections.Counter()
    for W in repsW:
        orbitsizes[len({tuple(sorted(p[i] for i in W)) for p in stab})]+=1
    out[f'a{a}']={'entries':len(r),'statuses':statuses,'W_sizes':dict(collections.Counter(len(W) for W in repsW)),'W_distinct':len(set(repsW)),'all_contain0':all(0 in W for W in repsW),'independently_enumerated_stab0_orbits':len(allcanon),'rep_canonical_set_equals_all':repcanon==allcanon,'orbit_size_distribution_of_repW':dict(orbitsizes),'all_have_m_field':all('m' in x for x in r),'all_infeasible':all(x.get('status')=='HighsModelStatus.kInfeasible' for x in r)}
json.dump(out,open(os.path.join(OUT,'audit_hist.json'),'w'),indent=1)
print(json.dumps({k:v for k,v in out.items() if not k.startswith('a') or k=='a1'},indent=1)[:2000])
