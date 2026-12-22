#!/usr/bin/env python3
"""Phase 35: baseline conditional support types/trie states; finite-state and KKT support-strata assessment."""
import itertools,json,math,os,numpy as np
HERE=os.path.dirname(os.path.dirname(os.path.abspath(__file__)));OUT=os.path.join(HERE,'outputs');os.makedirs(OUT,exist_ok=True)
P=7;U=1/(2*math.cos(math.pi/7));TH=7/(1+2*U);L3=math.log(3)
K=np.array([[4,5,0,2,5,1,1,0,0],[5,3,4,5,5,6,6,1,1],[0,0,0,0,0,0,1,2,3]])
D9=np.array(list(itertools.product((0,1,6),repeat=9)));mask=np.all((D9@K.T)%P==0,axis=1);ds=D9[mask];a=np.sum(ds!=0,axis=1);w=(U**a);Z=w.sum()

def subtype(symbols):
    # symbols subset of {6(-1),0(center),1(+1)}
    S=set(int(s) for s in symbols); sz=len(S)
    if sz==1:return 'size1:{0}'
    if sz==3:return 'size3:{-1,0,1}'
    if sz==2:
        pos={(-1 if s==6 else s) for s in S}
        if 0 in pos:return 'size2:adjacent_center_end'
        return 'size2:distance2_endpoints'
    return 'empty'

levels=[];type_counts={}
for lev in range(9):
    groups={}
    for idx,d in enumerate(ds):groups.setdefault(tuple(d[:lev].tolist()),[]).append(idx)
    recs=[]
    for ids in groups.values():
        W=sum(w[i] for i in ids);sub={}
        for i in ids:sub.setdefault(int(ds[i,lev]),0.0);sub[int(ds[i,lev])]+=w[i]
        C=sum((v/W)**2 for v in sub.values());probs=sorted((v/W for v in sub.values()),reverse=True)
        recs.append({'mass':W/Z,'s':len(sub),'type':subtype(sub.keys()),'C':C,'probs':probs})
    types={}
    for r in recs:
        t=r['type'];types.setdefault(t,{'count':0,'mass':0.0,'Cvals':[]});types[t]['count']+=1;types[t]['mass']+=r['mass'];types[t]['Cvals'].append(r['C'])
    Cunique=sorted(set(round(r['C'],12) for r in recs))
    levels.append({'level':lev+1,'num_prefix_states':len(recs),'support_type_counts':types,'unique_C_values':Cunique,'num_unique_C':len(Cunique),'max_support':max(r['s'] for r in recs),'unique_prob_patterns_approx':len(set(tuple(round(x,10) for x in r['probs']) for r in recs))})
    for t,v in types.items():type_counts[t]=type_counts.get(t,0)+v['count']
out={'baseline':{'D':len(ds),'prefix_states_by_level':[l['num_prefix_states'] for l in levels],'support_type_totals':type_counts,'levels':levels},
     'possible_centered_support_subset_types':['size1:{0}','size2:adjacent_center_end (reflection same)','size2:distance2_endpoints','size3:{-1,0,1}'],
     'state_descriptor':'At prefix u, state=(support_type S_i(u), normalized conditional symbol probabilities p(u,sigma)) equivalently subtree weight polynomial ratios W_{u,sigma}/W_u; u1 fixed algebraic; for fixed n, each subtree weight is integer polynomial in u1 of degree<=suffix length with coeff bounded by #D (<=3^suffix), so finitely many states.',
     'state_count_bounds':'For suffix length m, possible weight polys have degree<=m total coefficient<=3^m; crude number <=(3^m+1)^(m+1); prefix nodes<=min(3^i,7^rank); across all crystals more; grows exponentially in n. Baseline n9 states/level=[1,3,7,11,23,23,39,39,39]; unique C values per level=[1,2,3,3,1,3,1,1,1]; unique probability patterns (rounded) per level=' + str([l['unique_prob_patterns_approx'] for l in levels]),
     'known_minimizer_supports':{'p1_n1':5,'p2_n2':21,'H_n3':49,'p1^3_n3':125,'p1xp2_n3':105,'p_outer_n6':16807,'HxH_n6':2401,'n9_hitting_crystal':117649,'n12_crystal':7**8,'n18_crystal':7**12},
     'kkt_support_strata':{'faces':'P_n={p>=0,Wp=theta^-n1}; face strata indexed by active zero coordinates (support subset). Potential strata up to2^(7^n); observed supports span 5 to7^(2n/3); uniform hitting crystals support117649 at n9,7^12 at n18.',
                          'relation':'p support determines q difference support D=supp(p)-supp(p) cap D_n; conditional supports S_i(u) are subsets of {x_i-1,x_i,x_i+1} (<=3 symbols) in the q difference trie. KKT active zeros on p do not fix conditional probability ratios/C_i; same support type can have varied C_i (baseline unique C up to3 per level).',
                          'barrier':'KKT/active-set local conditions are per-stratum; global positivity needs all strata and quantitative probability/moment bounds; support-type abstraction alone cannot distinguish deterministic vs uniform probabilities (gaps 0 vs ln s).'},
     'assessment':'Finite-state/DP can in principle compute worst-case barG/R2 for fixed n by enumerating reachable subtree weight-polynomial states across allowed D/K, but state set is finite only per n and grows exponentially (mass/moment patterns crystal-dependent); across all n no uniform finite automaton or bounded state count is known. KKT active-set strata also grow exponentially. No all-n certificate from this abstraction; possible route needs universal bounds on support-class masses/moments or a small invariant state space, neither proved.'}
with open(os.path.join(OUT,'01_finite_state.json'),'w') as f:json.dump(out,f,indent=2)
print('states/level',out['baseline']['prefix_states_by_level'])
print('type totals',type_counts)
for l in levels:print('lev',l['level'],'states',l['num_prefix_states'],'uniqueC',l['num_unique_C'],'types',{k:(v['count'],round(v['mass'],4)) for k,v in l['support_type_counts'].items()})
