import sys,time,json
import numpy as np
sys.path.insert(0,'../w1_many_eval/scripts')
import m_mixture_lib as mm
_orig_null=mm.p.rref_null
def _null(M):
 M=np.asarray(M); b=_orig_null(M)
 if b.ndim==1: return np.zeros((0,M.shape[1]),dtype=int)
 return b
mm.p.rref_null=_null
C={
'C0':[[4,5,0,2,5,1,1,0,0],[5,3,4,5,5,6,6,1,1],[0,0,0,0,0,0,1,2,3]],
'C1':[[6,4,4,4,2,1,3,6,0],[6,6,1,4,2,2,0,3,4],[0,0,0,0,0,0,1,2,3]],
'C2':[[1,1,2,4,6,4,0,0,0],[5,3,2,1,5,6,0,0,0],[0,0,0,0,0,0,1,2,3]],
'C3':[[0,2,3,1,1,0,0,0,0],[1,5,3,2,0,2,0,0,0],[0,0,0,0,0,0,1,2,3]],
'C4':[[4,5,0,2,5,1,1,3,4],[5,3,4,5,5,6,5,3,1],[0,0,0,0,0,0,1,2,3]]}
infos=[mm.crystal_info(np.array(v,dtype=int)) for v in C.values()]
print('infos done',flush=True)
t=time.time(); prep=mm.prepare_m(infos); print('prep', {k:v for k,v in prep.items() if k!='rows'}, 'wall',time.time()-t,flush=True)
json.dump({'prep':{k:v for k,v in prep.items() if k!='rows'},'wall':time.time()-t},open('outputs/known_m_prep.json','w'))
for name,w in [('equal',[.2]*5),('C0heavy',[.7,.1,.05,.05,.1]),('C0C1',[.5,.5,0,0,0])]:
 t=time.time(); st=mm.eval_m(prep,w); print(name,'sec',time.time()-t,'R2',st['R2'],'Rphi',st['R_phi'],'RJ',st['R_J'],'Rfull',st['R_full'],'Ea',st['E_a'],'target',st['target'],flush=True)
 json.dump({'name':name,'weights':w,'stats':st,'sec':time.time()-t},open('outputs/known_m_'+name+'.json','w'))
