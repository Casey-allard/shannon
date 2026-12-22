#!/usr/bin/env python3
r"""Phase35: extract n9 baseline trie prefix nodes, support types; compute size/type
G2 envelopes vs actual gaps."""
import itertools,json,math,sys
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/'outputs'; OUT.mkdir(exist_ok=True)
sys.path.insert(0,str(HERE.parents[3]/'phase29/pod_s_spectral/w2_n12_shears/scripts')); import trie_lib as T
P=7; U=T.U1; LN=T.LN
rows=[[4,5,0,2,5,1,1,0,0],[5,3,4,5,5,6,6,1,1],[0,0,0,0,0,0,1,2,3]]
D=T.D_kernel(rows,9); Z=sum(U**sum(1 for x in d if x!=0) for d in D)
r={d:U**sum(1 for x in d if x!=0)/Z for d in D}
# canonical support subset modulo negation: digits in {0,1,6}; neg maps 1<->6
def negset(S): return tuple(sorted(((-a)%P) for a in S))
def can_type(S): return min(tuple(sorted(S)),negset(S))
def G2(mu,v,L):
    if v<=1e-18: return 0.0,{'kind':'v0'}
    best=None; info=None
    if L-mu>1e-15:
        a=mu-v/(L-mu); pL=(mu-a)/(L-a) if L-a>0 else 0
        if a>=-1e-12 and -1e-12<=pL<=1+1e-12:
            a=max(a,0.0); pL=min(1,max(0,pL)); M=(1-pL)*math.exp(-a)+pL*math.exp(-L); g=mu+math.log(M)
            if best is None or g<best: best=g; info={'kind':'a,L','a':a,'pL':pL,'M':M}
    if mu>1e-15:
        b=mu+v/mu; pb=mu/b if b>0 else 0
        if b<=L+1e-12 and 0<=pb<=1+1e-12:
            b=min(b,L); pb=min(1,max(0,pb)); M=(1-pb)+pb*math.exp(-b); g=mu+math.log(M)
            if best is None or g<best: best=g; info={'kind':'0,b','b':b,'pb':pb,'M':M}
    if best is None: raise ValueError((mu,v,L))
    return best,info
def moments(nodes):
    a=sum(z['mass'] for z in nodes)
    mu=sum(z['mass']*z['Y'] for z in nodes)/a
    v=sum(z['mass']*(z['Y']-mu)**2 for z in nodes)/a
    EC=sum(z['mass']*z['C'] for z in nodes)/a
    return a,mu,v,EC
levels=[]; out={}
for i in range(9):
    groups={}
    for d,w in r.items():
        pref=d[:i]; digit=d[i]; gd=groups.setdefault(pref,{}); gd[digit]=gd.get(digit,0.0)+w
    nodes=[]
    for pref,dg in groups.items():
        Ppref=sum(dg.values()); probs=sorted([(v/Ppref) for v in dg.values()],reverse=True)
        C=sum(p*p for p in probs); Y=-math.log(C); S=tuple(sorted(dg.keys()))
        nodes.append({'level':i,'pref':pref,'mass':Ppref,'support':S,'probs':probs,'C':C,'Y':Y,'n':len(S)})
    # actual
    a,mu,v,EC=moments(nodes); gact=mu+math.log(EC)
    # size groups
    bg=0.0; size_info={}
    for s in sorted(set(z['n'] for z in nodes)):
        ns=[z for z in nodes if z['n']==s]; aT,muT,vT,ECT=moments(ns); L=math.log(s)
        GT,info=G2(muT,vT,L); bg+=aT*math.exp(GT-muT)
        size_info[s]={'a':aT,'mu':muT,'var':vT,'EC':ECT,'G':GT,'info':info,'Cvals':sorted(set(round(z['C'],12) for z in ns))}
    barG=mu+math.log(bg)
    # support subset modulo negation groups
    tgroups={}
    for z in nodes: tgroups.setdefault(can_type(z['support']),[]).append(z)
    bt=0.0; type_info={}
    for tp,ns in sorted(tgroups.items()):
        aT,muT,vT,ECT=moments(ns); L=math.log(len(tp))
        GT,info=G2(muT,vT,L); bt+=aT*math.exp(GT-muT)
        type_info[str(tp)]={'a':aT,'mu':muT,'var':vT,'EC':ECT,'G':GT,'info':info,'Cvals':sorted(set(round(z['C'],12) for z in ns)),'n_nodes':len(ns)}
    barGT=mu+math.log(bt)
    levels.append({'i':i,'actual_gap':gact,'mu':mu,'EC':EC,'var':v,'n_nodes':len(nodes),'size_groups':size_info,'barG_size':barG,'barG_size_minus_actual':barG-gact,'type_groups':type_info,'barG_type':barGT,'barG_type_minus_actual':barGT-gact,'nodes':nodes})
    print('level',i,'actual gap',gact,'EC',EC,'barG_size',barG,'barG_type',barGT,'nodes',len(nodes),'sizes', {s:len([z for z in nodes if z['n']==s]) for s in sorted(set(z['n'] for z in nodes))},'types',list(type_info.keys()),flush=True)
sum_actual=sum(z['actual_gap'] for z in levels); sum_size=sum(z['barG_size'] for z in levels); sum_type=sum(z['barG_type'] for z in levels)
out={'levels':levels,'sums':{'sum_actual_gaps':sum_actual,'sum_barG_size':sum_size,'sum_barG_type':sum_type,'sum_barG_size_plus_RJ':sum_size-0.020822570099732207,'sum_barG_type_plus_RJ':sum_type-0.020822570099732207,'residual_size':sum_actual-sum_size,'residual_type':sum_actual-sum_type}}
json.dump(out,open(OUT/'01_type_envelope.json','w'),indent=2)
print('SUMS',out['sums'])
