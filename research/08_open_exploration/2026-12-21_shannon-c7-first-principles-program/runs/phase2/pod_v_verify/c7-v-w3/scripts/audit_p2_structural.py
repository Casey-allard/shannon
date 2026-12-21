#!/usr/bin/env python3
"""Audit w5 Phase-2 all-T coordinate-sealed strata claim (exactly 11 of 16) and
w4 77-escape MILP audit claims."""
import sys,os,json,itertools
from fractions import Fraction as F
HERE=os.path.dirname(os.path.abspath(__file__))
ROOT=os.path.normpath(os.path.join(HERE,'..','..','..','..','..'))
P1=os.path.join(ROOT,'runs','phase1','pod_t_tensor','agents')
P2=os.path.join(ROOT,'runs','phase2','pod_t_tensor','agents')
sys.path.insert(0,os.path.join(P1,'c7-t-w3','scripts'))
import p1_candidates as PC
cands=PC.get_candidates()
d13=json.load(open(os.path.join(P1,'c7-t-w3','outputs','p1_d4_certificates.json')))
inv=json.load(open(os.path.join(P1,'c7-t-w2','outputs','phase1_invariants.json')))
supports={}
for name,c in d13['candidates'].items():
    if c.get('exact_D4_certificate') and name in cands:
        Tfull,_=cands[name]
        supports[name]=frozenset((i,j,k) for i in range(7) for j in range(7) for k in range(7) if Tfull[i][j][k]!=0)
for fam in ['357','367','567']:
    name=f'T_O20_extraheavy_allones_{fam}'
    S=frozenset([(v,v,v) for v in range(7)]+[tuple(t) for t in inv[fam]['O20_extraheavy']])
    supports[name]=S
diag=set((v,v,v) for v in range(7))
res={}
for name,L in supports.items():
    sealed_W=[]
    for W in itertools.combinations(range(7),4):
        bad=[t for t in L if t not in diag and all(x in W for x in t)]
        if not bad: sealed_W.append(W)
    res[name]={'support_size':len(L),'nnz_offdiag':len([t for t in L if t not in diag]),
               'coordinate_sealed':bool(sealed_W),'W_examples':[list(w) for w in sealed_W[:5]]}
print('total supports',len(supports),'coordinate-sealed',sum(1 for v in res.values() if v['coordinate_sealed']))
for name,v in res.items(): print(name,v['coordinate_sealed'],v['nnz_offdiag'],v['W_examples'][:2])
# escapes77 verification
e=json.load(open(os.path.join(P2,'c7-t-w4','outputs','escape77_milp.json')))
# inspect keys
print('escape77 keys',list(e.keys())[:20] if isinstance(e,dict) else type(e))
# hyperedges from w4 hitting77 / phase1 enum
w77=json.load(open(os.path.join(P1,'c7-t-w4','outputs','enum77_F357.json')))
hyps=set()
for D in w77['feasible_D']:
    E=frozenset(tuple(t) for t in D if not(t[0]==t[1]==t[2]))
    if E: hyps.add(E)
print('hyperedges',len(hyps))
supps=[]
if isinstance(e,dict):
    for k,v in e.items():
        if isinstance(v,list) and v and isinstance(v[0],list) and len(v[0])==3: supps.append(v)
        elif isinstance(v,dict):
            for kk,vv in v.items():
                if isinstance(vv,list) and vv and isinstance(vv[0],list) and len(vv[0])==3: supps.append(vv)
elif isinstance(e,list):
    for v in e:
        if isinstance(v,dict):
            for key in ('O','support'):
                if key in v: supps.append(v[key]); break
        elif isinstance(v,list): supps.append(v)
print('found support lists',len(supps))
escape=0; maximal=0; sizes={}
for s in supps:
    S=set(tuple(t) for t in s); sizes[len(S)]=sizes.get(len(S),0)+1
    esc=not any(set(E)<=S for E in hyps)
    # maximal: adding any offdiag triple not in S creates a hyperedge subset
    OFF=[tuple(t) for t in itertools.product(range(7),repeat=3) if t not in diag and t in {tuple(x) for D in w77['support'] for x in []}] if False else None
print('sizes',sizes)
out={'supports':res,'num_coordinate_sealed':sum(1 for v in res.values() if v['coordinate_sealed']),'n_77_escape_supports_found':len(supps),'sizes_77':sizes}
json.dump(out,open(os.path.join(HERE,'..','outputs','audit_p2_structural.json'),'w'),indent=1)
