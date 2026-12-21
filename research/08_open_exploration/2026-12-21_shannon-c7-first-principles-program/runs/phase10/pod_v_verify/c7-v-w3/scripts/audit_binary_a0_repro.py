#!/usr/bin/env python3
"""Independent reproduction of w1 phase9 a=0 binary normalized MILP:
u binary, sum=22, u0=1,u1=0, 1379 clique sums<=4, exact assignment cuts sum_{i in S'}u<=21
for all known binary orbit images with u0=1,u1=0. If kInfeasible + all other a excluded => alpha(Q^2)=21."""
import os,sys,json,time
import numpy as np, highspy
HERE=os.path.dirname(os.path.abspath(__file__)); OUT=os.path.join(HERE,'..','outputs')
ROOT=os.path.normpath(os.path.join(HERE,'..','..','..','..','..'))
sys.path.insert(0,os.path.join(ROOT,'runs','phase8','pod_l_lower','members','c7-pod-l','scripts')); import build_cuts
S,V,idx,maxc,cliques,perms=build_cuts.build()
reps=json.load(open(os.path.join(ROOT,'runs','phase8','pod_l_lower','members','c7-pod-l','outputs','known_union_all.json')))['reps']
binary=[m for m in reps if all(v in (0,1) for v in m) and sum(m)==22]
imgs=set()
for m in binary:
    for p in perms:
        # image[m][p[i]]=m[i] equivalent to im[j]=m[p^{-1}(j)]; using p as index is inverse; group closed
        im=tuple(m[p[i]] for i in range(49))
        if im[0]==1 and im[1]==0: imgs.add(im)
print('binary known orbits',len(binary),'normalized distinct images',len(imgs),flush=True)
h=highspy.Highs(); h.setOptionValue('output_flag',True); h.setOptionValue('log_to_console',True)
h.setOptionValue('time_limit',420.0); h.setOptionValue('threads',8); h.setOptionValue('parallel','on'); h.setOptionValue('mip_rel_gap',0.0); h.setOptionValue('mip_heuristic_effort',0.0); h.setOptionValue('mip_detect_symmetry',True); h.setOptionValue('presolve','on')
h.addVars(49,np.zeros(49),np.ones(49))
for i in range(49): h.changeColIntegrality(i,highspy.HighsVarType.kInteger)
h.changeColBounds(0,1.0,1.0); h.changeColBounds(1,0.0,0.0)
def addrow(ind,val,ub): h.addRow(-highspy.kHighsInf,float(ub),len(ind),np.array(ind,dtype=np.int32),np.array(val,dtype=float))
for C in cliques: addrow(C,[1.0]*len(C),4.0)
h.addRow(22.0,22.0,49,np.arange(49,dtype=np.int32),np.ones(49))
for im in imgs:
    ind=[i for i,v in enumerate(im) if v==1]; addrow(ind,[1.0]*len(ind),21.0)
print('rows',h.getNumRow(),'vars',h.getNumCol(),'cuts',len(imgs),flush=True)
t0=time.time(); h.run(); dt=time.time()-t0; st=str(h.getModelStatus()); info=h.getInfo(); sol=h.getSolution(); hasx=(sol.value_valid and sol.col_value is not None)
out={'binary_known_orbits':len(binary),'normalized_distinct_images':len(imgs),'rows':h.getNumRow(),'cuts':len(imgs),'status':st,'time_sec':dt,'nodes':int(info.mip_node_count),'primal_status':int(info.primal_solution_status),'dual_status':int(info.dual_solution_status),'has_x':bool(hasx)}
if hasx:
    x=[int(round(v)) for v in sol.col_value]; out['m']=x; out['sum']=sum(x); out['valid_clique']=all(sum(x[i] for i in C)<=4 for C in cliques)
json.dump(out,open(os.path.join(OUT,'audit_binary_a0_repro.json'),'w'),indent=1)
print('STATUS',st,'time',round(dt,1),'nodes',out['nodes'],'hasx',hasx,flush=True)
