import json,os,itertools,numpy as np
from decimal import Decimal,getcontext
from collections import Counter
getcontext().prec=250
D0='/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase95'; W=os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
w2=json.load(open(D0+'/pod_e_entropy/members/c7-e-w2/submission.json')); w5=json.load(open(D0+'/pod_e_entropy/members/c7-e-w5/submission.json')); FN={}; exec(open(os.path.join(os.path.dirname(os.path.abspath(__file__)),'verify_lib_ref.py')).read().split("from collections import Counter")[0],FN); rref=FN['rref'];
# factor D distributions for cross-check (canonical phases91 factors)
K15=[[1,0,0,3,4,0,0,1,0,0,2,0,1,0,0],[0,1,0,2,0,0,0,3,0,0,0,0,6,0,3],[0,0,1,0,0,0,2,0,0,0,0,5,0,3,0],[0,0,0,0,0,1,0,0,5,0,5,3,0,0,0],[0,0,0,0,0,0,0,0,0,1,0,0,5,0,3]]
K18=[[1,0,0,0,0,0,1,0,4,0,0,0,3,5,2,1,0,0],[0,1,0,0,0,0,3,0,0,0,0,3,2,0,0,6,0,0],[0,0,1,0,2,0,0,0,0,0,0,2,0,3,0,0,0,0],[0,0,0,1,0,0,0,5,0,0,3,0,0,0,0,0,0,5],[0,0,0,0,0,1,0,0,0,0,0,0,0,0,5,0,5,3],[0,0,0,0,0,0,0,0,0,1,0,3,0,0,0,5,0,0]]
K21=[[1,0,0,0,0,0,1,0,0,0,0,0,0,0,5,0,1,0,4,3,2],[0,1,0,0,0,0,3,0,0,0,0,0,0,0,0,0,6,3,0,2,0],[0,0,1,0,0,0,0,0,2,0,5,0,0,4,0,1,0,0,0,0,5],[0,0,0,1,0,2,0,0,0,0,0,0,0,0,3,0,0,2,0,0,0],[0,0,0,0,1,0,0,0,0,5,0,0,4,0,0,5,6,1,0,0,0],[0,0,0,0,0,0,0,1,4,0,0,0,0,1,0,2,0,0,0,0,0],[0,0,0,0,0,0,0,0,0,0,0,1,0,0,0,0,5,3,0,0,0]]
def counts(K,j):
 D=np.array(FN['mitm_D'](K)); col=D[:,j]; return {'size':len(D),'zero':int(np.sum(col==0)),'plus':int(np.sum(col==1)),'minus':int(np.sum(col==6))}
chk={'D15_j8':counts(K15,8),'D18_j16':counts(K18,16),'D21_j10':counts(K21,10)}
D30=np.load('/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase94/pod_v_verify/c7-v-w5/outputs/candidate_n30_D.npy'); col=D30[:,22]; chk['D30new_j22']={'size':len(D30),'zero':int(np.sum(col==0)),'plus':int(np.sum(col==1)),'minus':int(np.sum(col==6))}; print('factor D distributions',chk)
# w5 candidates mapping and w2 K_new audit
w5c={c['n']:c for c in w5['single_column_candidates']}; out={'factor_D_count_checks':chk,'candidates':{}}
for r in w2['new_records']:
 n=r['n']; K=r['K_new']; R,piv,rank=rref(K); Krows=[[int(x) for x in row] for row in K]; c=w5c[n]; print('n',n,'A',r['A'],'B',r['B'],'j',r['j'],'rank',rank,piv,'w2 rank',r['rank'],r['pivots'],'D_w2',r['D_size'],'D_w5',c['D'])
 assert rank==r['rank']==c['rank'] and piv==r['pivots']==c['pivots'] and r['D_size']==c['D'] and len(K)==rank and len(K[0])==n
 rphi=Decimal(c['R_phi_decimal230']); delta=Decimal(c['delta']) if 'delta' in c else None
 print('  w5 Rphi230',c['R_phi_decimal230']); print('  w2 Rphi prefix matches',str(r['Rphi_decimal'])[:35],'same?',c['R_phi_decimal230'].startswith(str(r['Rphi_decimal'])[:40])); print('  w5 keys',list(c.keys())); out['candidates'][str(n)]={'w2':{k:r.get(k) for k in ['n','A','B','j','nA','nB','rA','rB','rank','expected_rank','pivots','U_col','tA','counts','coset_sizes','D_size','D_formula','Rphi_decimal','Rphi_float','gain_float','baseline_decimal','current_record','gap_to_current','rank_ok','hit_by_factor']},'w5':{k:c.get(k) for k in ['n','A','B','j','rank','pivots','D','D_formula','matrix_sha16_rref','R_phi_decimal230','R2_decimal230','delta_vs_current','delta']},'independent':{'rank':rank,'pivots':piv,'D_rows_hit_theorem':r['D_size'],'K_new_len':[len(K),len(K[0])]}}
json.dump(out,open(W+'/outputs/independent_phase95_eight_candidates_audit.json','w'),indent=1,default=str); print('wrote audit')
