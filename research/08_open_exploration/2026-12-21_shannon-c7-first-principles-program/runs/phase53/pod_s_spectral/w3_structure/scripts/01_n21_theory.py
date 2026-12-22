#!/usr/bin/env python3
"""Phase 53: n21 additive/shear theory from n18 records; gains, per-symbol Rphi, D/preimage formula."""
import json,math,os
OUT=os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),'outputs');os.makedirs(OUT,exist_ok=True)
# values
D141={'Rphi':0.5692533082091198,'R2':0.341589235681,'D':141,'Rfull':-0.047301849339}
H3={'Rphi':0.1524906629536501,'R2':0.08125121108865319,'D':3,'Rfull':0.08125121108865319}
n9phi={'Rphi':0.429682791149129,'R2':0.2614514876514804,'D':41,'Rfull':-0.047144442520558}
n6min={'Rphi':0.296847404346,'R2':0.047651994,'D':11,'Rfull':0.048171111079}
n18best={'Rphi':0.8593655822778619,'R2':0.5229029753030008,'D':1681,'Rfull':-0.094288885041116}
n18D141={'Rphi':0.8661007125431222,'R2':0.513544025631,'D':1551,'Rfull':0.000869261739274}
n18split={'Rphi':0.8742346341164224,'R2':0.504091657858,'D':1269,'Rfull':0.1152005728380332}
def prod(a,b):
 return {'Rphi':a['Rphi']+b['Rphi'],'R2':a['R2']+b['R2'],'D':a['D']*b['D'],'Rfull':a.get('Rfull',0)+b.get('Rfull',0),'per_symbol':(a['Rphi']+b['Rphi'])/(a['D']*0+1)} # per_symbol fixed below
cands={
 'n18best_x_H3':(n18best,H3),
 'n18D141_x_H3':(n18D141,H3),
 'n18split_x_H3':(n18split,H3),
 'D141_x_n9bestRphi':(D141,n9phi),
 'D141_x_H3_x_n9bestRphi? n15+n6':(D141,H3),
}
out={'additive_n21':{},'per_symbol':{},'gain_vs_n18best':{}}
for nm,(a,b) in cands.items():
 rp=a['Rphi']+b['Rphi'];r2=a['R2']+b['R2'];D=a['D']*b['D'];rf=a.get('Rfull',0)+b.get('Rfull',0);n=21 if nm!='D141_x_H3_x_n9bestRphi? n15+n6' else 21
 out['additive_n21'][nm]={'Rphi':rp,'R2':r2,'D':D,'Rfull':rf,'per_symbol_Rphi':rp/n,'gain_needed_vs_n18best':rp-n18best['Rphi'],'pct_reduction_vs_n18best':100*(rp-n18best['Rphi'])/rp if rp else None,'gain_needed_vs_D141':rp-D141['Rphi'],'pct_reduction_vs_D141':100*(rp-D141['Rphi'])/rp if rp else None}
# correct n15+n6 candidate
out['additive_n21'].pop('D141_x_H3_x_n9bestRphi? n15+n6',None)
out['per_symbol']={'n9bestRphi':n9phi['Rphi']/9,'D141':D141['Rphi']/12,'n18best':n18best['Rphi']/18,'n18D141':n18D141['Rphi']/18,'n18split':n18split['Rphi']/18}
out['preimage_formula']={'D21(s)':'D21(s)={(d18,0):d18 in D18} union {(d18,+v):f(d18)=-s} union {(d18,-v):f(d18)=s}, f=d18.K18 rows in F7^6, s=v.phi in K18*=F7^6, 117649 shears.','n9phi2_groups':'K18=K9bestRphi xor K9bestRphi; f=(d9a.K9a rows,d9b.K9b rows); D9all groups343 counts39..64,f0=41; count(sA,sB)=countA(sA)countB(sB); D21=1681+2*count(s), minimum 1681+2*39^2=4723, maximum9873; s0 D=3*1681=5043.','D141xK6min_groups':'f=(d12.K12 rows(4),d6.K6 rows(2)); D18base1551=141*11; groups factor; generic D21 much >4653; s0 D=3*1551=4653.'}
out['Rphi_ge_R2']='proved pointwise phi(C)>=-lnC; equality iff all conditional laws uniform on support C=1/m; all baselines strict.'
with open(os.path.join(OUT,'01_n21_theory.json'),'w') as f:json.dump(out,f,indent=2)
print(json.dumps(out['additive_n21'],indent=1));print(out['per_symbol'])
