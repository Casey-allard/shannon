
import numpy as np, sys
sys.path.insert(0,'/home/callard/shannon/research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/rep_tracial_quantum')
import r3_sdp_min as S
n=2; od=S.orbit_data(n)
print('sum len ds_of_var',sum(len(v) for v in od['ds_of_var'].values()),'expected',len(od['A'])-1)
for v in range(1,1+od['nr2']): print(v,len(od['ds_of_var'][v]), od['ds_of_var'][v][:5])
print('dvars counts',np.bincount(od['dvars'][od['dvars']>=0],minlength=1+od['nr2']))
