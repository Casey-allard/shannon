#!/usr/bin/env python3
"""Exact Decimal230 direct evaluation of PodE w2 closure-DP optimal order vs current n21 baseline; permutes full D vectors, computes exact stats."""
import sys,pickle,json,time
from decimal import Decimal,getcontext
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent));from own_exact_n21_phase87 import exact_stats_D
getcontext().prec=230
root='/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program';P=Path('outputs');D=pickle.load(open(root+'/runs/phase81/pod_v_verify/c7-v-w1/outputs/own_Dsets_phase81.pkl','rb'))['D21'];base=json.load(open(P/'own_baseline_n21_phase87.json'))
order=[0,1,2,3,4,5,6,7,10,20,8,9,12,13,15,11,14,16,17,18,19]
Dp=[(tuple(d[j] for j in order),w,t) for d,w,t in D];t=time.time();ex=exact_stats_D(Dp,21);print('wall',round(time.time()-t,2),flush=True)
keys=['R_phi','R2','RJ','Rfull','Ea','target','Cfull'];out={'order':order,'exact_Decimal230_order':{k:ex[k] for k in keys},'exact_Decimal230_identity':{k:base[k] for k in keys},'differences_order_minus_identity':{k:str(Decimal(ex[k])-Decimal(base[k])) for k in keys},'raw_decimal_diff_sign_only_rounding':Decimal(ex['R_phi'])<Decimal(base['R_phi']),'verified_new_record':False,'strict_lower_Rphi':False,'classification':'ROUNDING TIE to baseline through230 printed digits; diff −6E−229 is ≤1 ulp precision-limited rounding noise, sign/magnitude vary with precision; NOT a strict lower/verified improvement/new record.'}
for k in keys:print(k,'order',ex[k][:120],'diff vs id',out['differences_order_minus_identity'][k][:70])
print('strict_lower',out['strict_lower_Rphi']);json.dump(out,open(P/'own_dp_closed_order_exact_phase92.json','w'),indent=1)
