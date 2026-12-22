#!/usr/bin/env python3
import sys,json,time
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent));from own_n18new_eval import rref,D_mitm,stats;from own_eval_generic_phase75 import brute_hitting_chunked
root='/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program';P=Path('outputs');F=json.load(open(root+'/runs/phase79/pod_v_verify/c7-v-w1/outputs/own_factors_phase79.json'));K18=F['n18_D2069']['K'];K9=json.load(open(root+'/runs/phase88/pod_e_entropy/PHASE88_RESULTS.json'))['new_records']['n9_order_optimized_record']['K']
out={}
for name in ['minus','plus']:
 W=json.load(open(root+'/runs/phase93/pod_e_entropy/members/c7-e-w3/outputs/candidate_F1_w2star_%s.json'%name))['W'];K=[r+[0]*9 for r in K18]+[W[i]+K9[i] for i in range(3)];R,piv=rref(K);print(name,'RREF==K',R==K,'rank',len(R),'piv',piv,flush=True);t=time.time();D=D_mitm(K);print(' D',len(D),'Dsec',round(time.time()-t,2),flush=True);st=stats(D,27);print(' float',{k:st[k] for k in ['R_phi','R2','RJ','Rfull','Z','Ea','target','Cfull']},flush=True);t=time.time();hit=brute_hitting_chunked(R);print(' hit',hit,'sec',round(time.time()-t,2),flush=True);out[name]={'W':W,'K':K,'RREF_equals_K':R==K,'rank':len(R),'pivots':piv,'D':len(D),'float_stats':{k:st[k] for k in ['R_phi','R2','RJ','Rfull','Z','Ea','target','Cfull']},'hit':hit}
json.dump(out,open(P/'own_F1_candidates_phase93.json','w'),indent=1)
