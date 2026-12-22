import numpy as np,itertools,math,json,os
exec(open(os.path.join(os.path.dirname(os.path.abspath(__file__)),'verify_lib_ref.py')).read().split("from collections import Counter")[0])
from collections import Counter
R0='/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase88'
Krep=[[1,0,0,5,5,4,4,0,4],[0,1,0,0,0,2,0,0,3],[0,0,1,0,4,4,0,5,2]]
Kw1=[[1,0,0,2,5,3,4,4,0],[0,1,0,0,0,3,5,0,0],[0,0,1,0,3,6,3,0,2]]
w2=json.load(open(R0+'/pod_s_spectral/w2_n9new_exhaustive/outputs/02_summary.json')); w4=json.load(open(R0+'/pod_s_spectral/w4_independent_n9new/outputs/01_n9new_deep_search.json'))
cands=[('rep_key4d73_RREF',Krep),('w1_variant',Kw1),('w2_bestRphi_orderSA100',w2['best_validated']['K_rows']),('w4_archive0_single',w4['archive_top10'][0]['K']),('w4_archive1_single',w4['archive_top10'][1]['K'])]
out={}
def audit(lab,K,rep={}):
 R,piv,rank=rref(K); rr,total,bad=brutehit(K); DD=mitm_D(K); m=trie_metrics(K,DD); hist=dict(sorted(Counter(int(np.sum(d!=0)) for d in DD).items())); print('===',lab,'reported',rep,'rank',rank,'piv',piv,'brute',total,'bad',bad,'D',len(DD),'hist sum',sum(hist.values())); print('metrics',{k:m[k] for k in ['Z','Ea','target','Cfull','R2','Rphi','RJ','Rfull','HminusL']}); print('hist',hist)
 out[lab]={'K':K,'reported':rep,'rank':rank,'pivots':piv,'brute_nonzero':total,'hitting_bad':bad,'D':len(DD),'hist':hist,'metrics':m}
for lab,K in cands:
 rep={}
 if lab=='w2_bestRphi_orderSA100': rep={'Rphi':w2['best_Rphi'].get('Rphi'),'prob':w2['best_Rphi'].get('cat'),'perm':w2['best_Rphi'].get('perm')}
 if lab.startswith('w4_archive'): rep={'prov':w4['archive_top10'][int(lab.split('archive')[1][0])].get('prov'),'Rphi':w4['archive_top10'][int(lab.split('archive')[1][0])].get('R_phi')}
 audit(lab,K,rep)
p=w2['best_R2']['perm']; Kord=[[r[p[j]] for j in range(9)] for r in Krep]; audit('w2_bestR2_order_swap36',Kord,{'perm':p,'Rphi':w2['best_R2'].get('Rphi'),'R2':w2['best_R2'].get('R2'),'RJ':w2['best_R2'].get('RJ')})
json.dump(out,open(os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),'outputs','independent_phase88_n9_audit.json'),'w'),indent=1)
