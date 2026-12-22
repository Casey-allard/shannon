#!/usr/bin/env python3
import sys,json,os
from decimal import Decimal, getcontext
CR=os.path.abspath(os.path.join(os.path.dirname(__file__),"../../../../.."))
sys.path.insert(0, CR+"/runs/phase85/pod_e_entropy/members/c7-e-w1/scripts")
import n15_lib85 as L
Kbase=[[1,0,0,3,4,0,0,1,0,0,2,0,1,0,0],[0,1,0,2,0,0,0,3,0,0,0,0,6,0,3],[0,0,1,0,0,0,2,0,0,0,0,5,0,3,0],[0,0,0,0,0,1,0,0,5,0,5,3,0,0,0],[0,0,0,0,0,0,0,0,0,1,0,0,5,0,3]]
Kcand=[[1,0,0,3,4,0,0,1,0,0,2,0,1,0,0],[0,1,0,2,0,0,0,3,0,0,0,0,6,0,3],[0,0,1,0,0,0,5,0,0,0,0,2,0,4,0],[0,0,0,0,0,1,0,0,5,0,5,3,0,0,0],[0,0,0,0,0,0,0,0,0,1,0,0,5,0,3]]
out={}
for name,K in [('baseline',Kbase),('candidate_col2_v294',Kcand)]:
 for prec in (80,100):
  getcontext().prec=prec+12
  ds=L.decimal_stats(K,prec=prec)
  d={k:(str(v) if isinstance(v,Decimal) else v) for k,v in ds.items() if k not in ('EC','EC2','Elog','Ephi')}
  d['R_phi_dec100']=L.dec_to_str(ds['R_phi'],digits=90)
  out[(name,prec)]=d
  print(name,'prec',prec,'R_phi',d['R_phi_dec100'],'R2',d.get('R2'),'RJ',d.get('R_J'),'Rfull',d.get('R_full'),'D',d.get('D_size'),'piv',d.get('pivots'))
B=Decimal(out[('baseline',100)]['R_phi_dec100']); C=Decimal(out[('candidate_col2_v294',100)]['R_phi_dec100'])
print('CAND_MINUS_BASE_DEC=',C-B,'CAND_STRICTLY_LOWER=',C<B,'diff_float=',float(C-B))
json.dump({'baseline':{str(k):v for k,v in out[('baseline',100)].items()},'candidate':{str(k):v for k,v in out[('candidate_col2_v294',100)].items()},'delta_Decimal':str(C-B),'candidate_strictly_lower_Decimal':bool(C<B)},open(CR+'/runs/phase85/pod_v_verify/c7-v-w4/outputs/audit_phase85_candidate_decimal_clean.json','w'),indent=2,default=str)
