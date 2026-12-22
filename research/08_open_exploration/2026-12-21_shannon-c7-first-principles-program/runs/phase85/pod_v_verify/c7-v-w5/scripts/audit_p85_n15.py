import numpy as np,itertools,math,json,os
exec(open(os.path.join(os.path.dirname(os.path.abspath(__file__)),'verify_lib_ref.py')).read().split("from collections import Counter")[0])
from collections import Counter
K15=[[1,0,0,3,4,0,0,1,0,0,2,0,1,0,0],[0,1,0,2,0,0,0,3,0,0,0,0,6,0,3],[0,0,1,0,0,0,2,0,0,0,0,5,0,3,0],[0,0,0,0,0,1,0,0,5,0,5,3,0,0,0],[0,0,0,0,0,0,0,0,0,1,0,0,5,0,3]]
R0='/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase85'
out={}
def audit(lab,K,rep={}):
 R,piv,rank=rref(K); rr,total,bad=brutehit(K); DD=mitm_D(K); m=trie_metrics(K,DD); hist=dict(sorted(Counter(int(np.sum(d!=0)) for d in DD).items())); print('===',lab,'reported',rep,'rank',rank,'piv',piv,'brute',total,'bad',bad,'D',len(DD),'hist sum',sum(hist.values())); print('metrics',{k:m[k] for k in ['Z','Ea','target','Cfull','R2','Rphi','RJ','Rfull','HminusL']}); print('hist',hist)
 out[lab]={'K':K,'reported':rep,'rank':rank,'pivots':piv,'brute_nonzero':total,'hitting_bad':bad,'D':len(DD),'hist':hist,'metrics':m}
audit('baseline_D563',K15)
w4=json.load(open(R0+'/pod_s_spectral/w4_independent_n15/outputs/02_n15_deep_sa.json')); a=w4['archive_top10'][0]; audit('w4_order_rswap27_archive0',a['K'],{'Rphi':a.get('R_phi'),'R2':a.get('R2'),'prov':a.get('prov')})
w2=json.load(open(R0+'/pod_s_spectral/w2_n15_order/outputs/02_summary.json')); perm=w2['all120_fiveblocks']['block0_4']['best_R2_perm']; Kord=[[r[perm[j]] for j in range(15)] for r in K15]; audit('w2_bestR2_order_block0',Kord,{'perm':perm,'Rphi':w2['all120_fiveblocks']['block0_4']['Rphi_at_bestR2'],'R2':w2['all120_fiveblocks']['block0_4']['best_R2']})
json.dump(out,open(os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),'outputs','independent_phase85_n15_audit.json'),'w'),indent=1)
