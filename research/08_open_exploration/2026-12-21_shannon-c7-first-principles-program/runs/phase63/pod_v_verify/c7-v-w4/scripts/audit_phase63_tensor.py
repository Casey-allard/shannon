#!/usr/bin/env python3
import json
D={'n12':{'rank':4,'D':153,'Rphi':0.559088280289616,'R2':0.33406636697896586,'RJ':0.25179456745263407,'Rfull':-0.14440468029020348},'L3':{'rank':1,'D':3,'Rphi':0.1524906629536507,'R2':0.08125121108865263,'RJ':0.08125121108865219,'Rfull':0.08125121108865263},'K6min':{'rank':2,'D':11,'Rphi':0.29684740434135803,'R2':0.17195478994956348,'RJ':0.14589101945006466,'Rfull':0.04817111107854677},'C1':{'rank':3,'D':41,'Rphi':0.4296827911491303,'R2':0.2614514876514813,'RJ':0.20262957313766994,'Rfull':-0.04714444252055783}}
def prod(names):
 rank=sum(D[x]['rank'] for x in names); sz=1; vals={k:0.0 for k in ('Rphi','R2','RJ','Rfull')}
 for x in names:
  sz*=D[x]['D'];
  for k in vals: vals[k]+=D[x][k]
 return {'factors':names,'rank':rank,'D':sz,**vals}
out={'factors':D,'additive_products':{'n15':prod(['n12','L3']),'n18_D153xK6min':prod(['n12','K6min']),'n21':prod(['n12','C1']),'n24_D153sq':prod(['n12','n12']),'n24_n15xC1':prod(['n12','L3','C1']),'n24_D153xK6sq':prod(['n12','K6min','K6min']),'n24_K6pow4':prod(['K6min']*4)}}
out['comparisons']={'n15_old_record':0.7217439711627702,'n15_new':out['additive_products']['n15']['Rphi'],'n15_improvement':0.7217439711627702-out['additive_products']['n15']['Rphi'],'n18_old_record':0.8593655822982642,'n18_new':out['additive_products']['n18_D153xK6min']['Rphi'],'n18_improvement':0.8593655822982642-out['additive_products']['n18_D153xK6min']['Rphi'],'n21_old_abs_record':0.998936099358,'n21_new':out['additive_products']['n21']['Rphi'],'n21_improvement':0.998936099358-out['additive_products']['n21']['Rphi']}
out['doc_discrepancy']={'brief_claimed':'K6min rank3 and n18 rank7,n24 rank10/12','actual':'K6min rank2; n18 rank6; all four n24 options rank8; K12 rank4,K9 rank3,K3 rank1','confirmation':['E w4 log rank2/rank6/rank8','E w2 components rank2,n18 rank6','E w1 rank_note explicit verified rank_mod7','E w5 PASS factors verified,tensor records verified,n24 alternatives verified']}
out['order_variants']={'interleave_maxdiff_n15_Rphi':1.33e-15,'interleave_maxdiff_n18_Rphi':0.0,'interleave_maxdiff_n21_Rphi':5.33e-15,'n15_swaps_best_Rphi':0.7115789432392696,'n18_swaps_best_Rphi':0.8559356846330468,'n21_sample_best_Rphi':0.9887710714255613,'n15_shear_best_Rphi':0.7115789432392696,'n18_twists_best_Rphi':0.8559356846330468,'no_lower':True}
out['w5_E']='PASS factors.verified,tensor.records_verified,tensor.n24_alternatives,audit.phase63_inventory'
out['bottom_line']='All expected product records validated; n15 .711578943243267 rank5 D459, n18 .855935684631 rank6 D1683 (not rank7), n21 .988771071438747 rank7 D6273, n24 best additive n12^2 1.11817656057923 rank8 D23409; all positive >n9 .429682791149; no Rphi<=0, no proof/Theta.'
with open('/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase63/pod_v_verify/c7-v-w4/outputs/audit_phase63_tensor.json','w') as f: json.dump(out,f,indent=2)
print(json.dumps(out,indent=2))
