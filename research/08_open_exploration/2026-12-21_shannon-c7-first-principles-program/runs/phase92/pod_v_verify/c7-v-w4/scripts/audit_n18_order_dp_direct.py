#!/usr/bin/env python3
"""Independent direct full-trie evaluation of n18 D2069 at order-DP optima found by PodS w1/w2."""
import os,sys,json,time
from decimal import Decimal,getcontext
CR=os.path.abspath(os.path.join(os.path.dirname(__file__),'../../../../..')); MY=os.path.dirname(os.path.dirname(os.path.abspath(__file__))); sys.path.insert(0,CR+'/runs/phase86/pod_e_entropy/members/c7-e-w5/scripts'); import audit_lib as A
K18=[[1,0,0,0,0,0,1,0,4,0,0,0,3,5,2,1,0,0],[0,1,0,0,0,0,3,0,0,0,0,3,2,0,0,6,0,0],[0,0,1,0,2,0,0,0,0,0,0,2,0,3,0,0,0,0],[0,0,0,1,0,0,0,5,0,0,3,0,0,0,0,0,0,5],[0,0,0,0,0,1,0,0,0,0,0,0,0,0,5,0,5,3],[0,0,0,0,0,0,0,0,0,1,0,3,0,0,0,5,0,0]]
D=A.build_D_mitm(K18); t0=time.time(); orders={'identity':list(range(18)),'phi_suffix_reversed':list(range(9))+list(reversed(range(9,18))),'R2_opt':[3,10,1,6,5,7,0,8,14,4,2,9,11,12,13,15,16,17],'RJ_opt':[3,10,5,7,1,6,2,13,4,14,0,8,9,11,12,15,16,17]}
out={'phase':92,'D':len(D),'rank':A.rank_mod7(K18),'orders':{},'seconds':None}
for nm,o in orders.items():
 fs=A.trie_float(D,order=o); out['orders'][nm]={'order':o,'float':{k:float(fs[k]) for k in ('Z','Ea','target','H','C_full','lnZ','R_phi','R2','R_J','R_full','HminusL')}}
 print('ORDER',nm,o); print(' float',{k:round(float(fs[k]),14) for k in ('R_phi','R2','R_J','R_full','Ea','target','C_full','Z','HminusL')},flush=True)
# DP reported:
w1=json.load(open(CR+'/runs/phase92/pod_s_spectral/w1_n18_exact_order_dp/outputs/order_dp.log')) if False else None
target=out['orders']['identity']['float']['target']
out['comparisons']={'target_float':target,'phi_opt_cost_w1_log':'4.5652226746674396','phi_opt_cost_w2':'4.56522267466749','R2_opt_cost_w1_log':'3.8801554444900104','R2_opt_cost_w2':'3.880155444490026','RJ_opt_cost_w1_log':'3.7782025303361424','RJ_opt_cost_w2':'3.778202530335929'}
for nm in orders:
 f=out['orders'][nm]['float']; out['comparisons'][nm+'_direct_plus_target']={k:float(f[k]+target) for k in ('R_phi','R2','R_J')}
# Compare Rphi of all orders; R2/J secondary tradeoffs
idf=out['orders']['identity']['float']
for nm in ('phi_suffix_reversed','R2_opt','RJ_opt'):
 f=out['orders'][nm]['float']; out['comparisons'][nm+'_delta_vs_identity']={k:f[k]-idf[k] for k in ('R_phi','R2','R_J','R_full','Ea','target','C_full','Z','HminusL')}
 print('DELTA',nm,out['comparisons'][nm+'_delta_vs_identity'],flush=True)
out['seconds']=time.time()-t0; json.dump(out,open(MY+'/outputs/audit_phase92_n18_order_direct_clean.json','w'),indent=2); print('DONE',out['seconds'])
