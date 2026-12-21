#!/usr/bin/env python3
"""Independent reproduction of w3 max-twos MILP: maximize a=sum w_i over binary u,w,
w_i<=u_i, m_i=u_i+w_i in{0,1,2}, sum m=22, clique sums sum_C m<=4 for all1379 cliques of Q."""
import os,sys,json,time,collections
import numpy as np, highspy
HERE=os.path.dirname(os.path.abspath(__file__)); OUT=os.path.join(HERE,'..','outputs')
ROOT=os.path.normpath(os.path.join(HERE,'..','..','..','..','..'))
sys.path.insert(0,os.path.join(ROOT,'runs','phase8','pod_l_lower','members','c7-pod-l','scripts')); import build_cuts
S,V,idx,maxc,cliques,perms=build_cuts.build()
h=highspy.Highs(); h.setOptionValue('output_flag',False); h.setOptionValue('time_limit',300.0); h.setOptionValue('mip_rel_gap',0.0); h.setOptionValue('threads',1)
for i in range(98): h.addVariable(lb=0.0,ub=1.0,obj=(-1.0 if i>=49 else 0.0),type=highspy.HighsVarType.kInteger)
def addrow(inds,vals,lb,ub): h.addRow(float(lb),float(ub),len(inds),np.array(inds,dtype=np.int32),np.array(vals,dtype=float))
for C in cliques: addrow(C+[49+i for i in C],[1.0]*(2*len(C)),-highspy.kHighsInf,4.0)
for i in range(49): addrow([i,49+i],[-1.0,1.0],-highspy.kHighsInf,0.0)
addrow(list(range(98)),[1.0]*98,22.0,22.0)
t0=time.time(); h.run(); st=str(h.getModelStatus()); dt=time.time()-t0
vals=h.getSolution().col_value if h.getSolution().col_value is not None else None
out={'cliques':len(cliques),'status':st,'time_sec':dt,'vals_len':None if vals is None else len(vals)}
if vals is not None and len(vals)==98:
    u=[int(round(vals[i])) for i in range(49)]; w=[int(round(vals[49+i])) for i in range(49)]; m=[u[i]+w[i] for i in range(49)]
    out['max_a']=sum(w); out['witness_m']=m; out['witness_counts']=dict(collections.Counter(m)); out['witness_sum']=sum(m); out['witness_clique_ok']=all(sum(m[v] for v in C)<=4 for C in cliques); out['w_le_u']=all(w[i]<=u[i] for i in range(49)); out['valid']=out['witness_sum']==22 and out['witness_clique_ok'] and out['w_le_u'] and all(x in (0,1,2) for x in m)
    out['a_ge4_infeasible_if_optimal']= ('Optimal' in st and out['max_a']<=3 and out['valid'])
json.dump(out,open(os.path.join(OUT,'audit_max_a_repro.json'),'w'),indent=1)
print('status',st,'time',round(dt,1),'max_a',out.get('max_a'),'valid',out.get('valid'),'witness_counts',out.get('witness_counts'),flush=True)
