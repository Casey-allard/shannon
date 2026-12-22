#!/usr/bin/env python3
import sys,json,time
from decimal import Decimal,getcontext
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent));from own_n18new_eval import D_mitm,rref,hitfull,stats;from own_exact_n21_phase87 import exact_stats_D
getcontext().prec=240
root='/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program';P=Path('outputs');F=json.load(open(root+'/runs/phase79/pod_v_verify/c7-v-w1/outputs/own_factors_phase79.json'));K0=F['n18_D2069']['K'];f89=json.load(open(P/'own_factors_additive_phase89.json'));base18=f89['factors_exact']['n18'];n27base=json.load(open(P/'own_baseline_n27_phase90.json'))['exact_additive'];n9=f89['factors_exact']['n9']
v=[2,1,2,0,0,4];j=11;K=[r[:] for r in K0]
for i in range(6):K[i][j]=v[i]
R,piv=rref(K);bad,total=hitfull(K);D=D_mitm(K);print('RREF==K',R==K,'rank',len(R),'piv',piv,'hit',bad,total,'D',len(D),flush=True);t=time.time();ex=exact_stats_D(D,18);print('exact wall',round(time.time()-t,2),flush=True)
print('base18 Rphi',base18['R_phi']);print('new18 Rphi',ex['R_phi']);diff={k:str(Decimal(ex[k])-Decimal(base18[k])) for k in ['R_phi','R2','RJ','Rfull','Ea','target','Cfull']};print('diff',diff,flush=True)
new27={k:str(Decimal(ex[k])+Decimal(n9[k])) for k in ['R_phi','R2','RJ','Rfull','Ea','target']};new27['Cfull']=str(Decimal(ex['Cfull'])*Decimal(n9['Cfull']));new27['Z']=str(Decimal(ex['Z'])*Decimal(n9['Z']));new27['HminusL']=str(Decimal(new27['Z']).ln());print('new27 diff vs base', {k:str(Decimal(new27[k])-Decimal(n27base[k])) for k in ['R_phi','R2','RJ','Rfull','Ea','target','Cfull','Z']},flush=True)
out={'candidate':{'j':j,'v':v,'K':K,'RREF_equals_K':R==K,'rank':len(R),'pivots':piv,'hit':[bad,total],'D':len(D)},'exact18':{k:ex[k] for k in ['R_phi','R2','RJ','Rfull','Ea','target','Cfull','Z','HminusL']},'baseline18':base18,'diff18':diff,'new27_additive_exact':new27,'baseline27':n27base,'diff27':{k:str(Decimal(new27[k])-Decimal(n27base[k])) for k in ['R_phi','R2','RJ','Rfull','Ea','target','Cfull','Z','HminusL']},'strict_lower18':Decimal(ex['R_phi'])<Decimal(base18['R_phi'])};json.dump(out,open(P/'own_n18_candidate_exact_phase93.json','w'),indent=1)
