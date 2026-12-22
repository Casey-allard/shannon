#!/usr/bin/env python3
"""Independent Phase90 n27=n18 D2069 (+) K_ORDER n9 D47 audit (c7-v-w4).
Full blockdiag rank/pivots; factor full brutes; Cartesian D27 size97243, hist conv,digest; trie_float; exact additive sums from w5 n18 Decimal180 + my K_ORDER Decimal230."""
import os,sys,json,time
from decimal import Decimal,getcontext
import numpy as np
CR=os.path.abspath(os.path.join(os.path.dirname(__file__),'../../../../..')); MY=os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0,CR+'/runs/phase86/pod_e_entropy/members/c7-e-w5/scripts'); import audit_lib as A
K18=[[1,0,0,0,0,0,1,0,4,0,0,0,3,5,2,1,0,0],[0,1,0,0,0,0,3,0,0,0,0,3,2,0,0,6,0,0],[0,0,1,0,2,0,0,0,0,0,0,2,0,3,0,0,0,0],[0,0,0,1,0,0,0,5,0,0,3,0,0,0,0,0,0,5],[0,0,0,0,0,1,0,0,0,0,0,0,0,0,5,0,5,3],[0,0,0,0,0,0,0,0,0,1,0,3,0,0,0,5,0,0]]
K9=[[1,4,0,5,0,6,1,6,4],[0,0,1,0,0,1,0,3,5],[0,0,0,0,1,4,2,4,6]]
K27=[r+[0]*9 for r in K18]+[[0]*18+r for r in K9]
Kr,piv=A.rref_mod7(K27); h18=A.hitting_brute(K18); h9=A.hitting_brute(K9); D18=A.build_D_mitm(K18); D9=A.build_D_mitm(K9)
h18d={int(k):int(v) for k,v in A.weight_hist(D18).items()}; h9d={int(k):int(v) for k,v in A.weight_hist(D9).items()}
D27=np.asarray([np.concatenate([a,b]) for a in D18 for b in D9],dtype=np.int8)
h27={}; conv={}
for i,a in h18d.items():
 for j,b in h9d.items(): conv[i+j]=conv.get(i+j,0)+a*b
for r in D27:
 w=int((r!=0).sum()); h27[w]=h27.get(w,0)+1
fs=A.trie_float(D27); digest=A.D_digest_lex(D27)
fw=json.load(open(CR+'/runs/phase90/pod_e_entropy/members/c7-e-w5/outputs/ptc_phase90_factor_decimals.json')); d18=fw['n18']['decimal']; d9=json.load(open(CR+'/runs/phase88/pod_v_verify/c7-v-w4/outputs/audit_phase88_parentK_equiv_clean.json'))['parentK']['Decimal230']
getcontext().prec=250; keys=('R_phi','R2','R_J','R_full','Ea','target'); sums={k:str(+sum((Decimal(d18[k]),Decimal(d9[k])),Decimal(0))) for k in keys}; sums['C_full']=str(+Decimal(d18['C_full'])*Decimal(d9['C_full'])); sums['Z']=str(+Decimal(d18['Z'])*Decimal(d9['Z'])); sums['HminusL']=str(+Decimal(d18['HminusL'])+Decimal(d9['HminusL']))
out={'K27_rank':A.rank_mod7(K27),'pivots':piv,'K_rref_equals':Kr==K27,'factor_hits_bad':[h18['bad_nonzero'],h9['bad_nonzero']],'hit_theorem_nonzero':7**9-1,'D':len(D27),'D_factors':[len(D18),len(D9)],'hist':{str(k):v for k,v in h27.items()},'hist_sum':sum(h27.values()),'hist_conv_equal':h27==conv,'D_digest_lex':digest,'float_trie':{k:fs[k] for k in ('D_size','Z','Ea','target','C_full','R_phi','R2','R_J','R_full','HminusL')},'exact_additive_sums':sums}
if __name__=='__main__':
 print(json.dumps({k:out[k] for k in out if k not in ('hist','float_trie','exact_additive_sums')},indent=1)); print('hist_sum',out['hist_sum'],'conv_equal',out['hist_conv_equal']); print('float',out['float_trie']); print('exact',sums['R_phi'][:190])
