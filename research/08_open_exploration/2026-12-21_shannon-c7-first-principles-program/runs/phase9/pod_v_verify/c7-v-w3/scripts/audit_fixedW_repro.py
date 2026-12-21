#!/usr/bin/env python3
"""Independent reproduction of Phase8/9 Pod L fixed-W binary MILPs for a=1,2,3.
Uses read-only lead build_cuts for Q/cliques/Aut; recomputes W stabilizer orbits and cuts independently.
Solves 49-binary u MILP: u_i=1 on W, sum u=22-a, clique sum_C u <=4-|W cap C|, no-good cuts for known same-a images with W support.
"""
import os,sys,json,itertools,time,collections
import numpy as np, highspy
HERE=os.path.dirname(os.path.abspath(__file__)); OUT=os.path.join(HERE,'..','outputs')
ROOT=os.path.normpath(os.path.join(HERE,'..','..','..','..','..'))
P8=os.path.join(ROOT,'runs','phase8','pod_l_lower','members','c7-pod-l')
sys.path.insert(0,os.path.join(P8,'scripts')); import build_cuts
S,V,idx,maxc,cliques,perms=build_cuts.build()
reps=json.load(open(os.path.join(P8,'outputs','known_union_all.json')))['reps']
stab=[p for p in perms if p[0]==0]
def image(m,p):
    im=[0]*49
    for i in range(49): im[p[i]]=m[i]
    return im
def orbit_members(m):
    return {tuple(image(m,p)) for p in perms}
def w_orbits(a):
    if a==1: return [(0,)]
    seen=set(); out=[]
    for sub in itertools.combinations(range(1,49),a-1):
        W=tuple(sorted((0,)+sub))
        if W in seen: continue
        orb={tuple(sorted(p[i] for i in W)) for p in stab}; seen|=orb; out.append(W)
    return out
res={}
for a in [1,2,3]:
    reps_by_a=[m for m in reps if m.count(2)==a]
    # precompute known image supports and W supports for this a
    known=[]  # (u support tuple, w support tuple)
    for m in reps_by_a:
        for im in orbit_members(m):
            W=tuple(i for i in range(49) if im[i]==2)
            U=tuple(i for i in range(49) if im[i]>=1)
            known.append((U,W))
    Ws=w_orbits(a); rows=[]
    for W in Ws:
        Wset=set(W)
        cuts={U for (U,Wk) in known if Wk==W}
        h=highspy.Highs(); h.setOptionValue('output_flag',False); h.setOptionValue('mip_rel_gap',0.0); h.setOptionValue('threads',1)
        for i in range(49): h.addVariable(lb=0.0,ub=1.0,obj=0.0,type=highspy.HighsVarType.kInteger)
        def addrow(inds,vals,lb,ub): h.addRow(float(lb),float(ub),len(inds),np.array(inds,dtype=np.int32),np.array(vals,dtype=float))
        for C in cliques: addrow(C,[1.0]*len(C),-highspy.kHighsInf,4.0-len(Wset & set(C)))
        addrow(list(range(49)),[1.0]*49,22.0-a,22.0-a)
        for i in W: h.changeColBounds(i,1.0,1.0)
        for U in cuts: addrow(list(U),[1.0]*len(U),-highspy.kHighsInf,len(U)-1.0)
        h.setOptionValue('time_limit',25.0); t=time.time(); h.run(); st=str(h.getModelStatus())
        rows.append({'W':list(W),'cuts':len(cuts),'status':st,'elapsed':round(time.time()-t,2)})
        if 'Infeasible' not in st: print('NONINF',a,W,st,flush=True)
    res[f'a{a}']={'W_orbits':len(Ws),'statuses':dict(collections.Counter(r['status'] for r in rows)),'all_infeasible':all(r['status']=='HighsModelStatus.kInfeasible' for r in rows),'elapsed_sum':round(sum(r['elapsed'] for r in rows),1),'max_time':max(r['elapsed'] for r in rows),'rows':rows}
    print('a',a,'done',res[f'a{a}']['W_orbits'],res[f'a{a}']['statuses'],'time',res[f'a{a}']['elapsed_sum'],flush=True)
json.dump(res,open(os.path.join(OUT,'audit_fixedW_repro.json'),'w'),indent=1)
