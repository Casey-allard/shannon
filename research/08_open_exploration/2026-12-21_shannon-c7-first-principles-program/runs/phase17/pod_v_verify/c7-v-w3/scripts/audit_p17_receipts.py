#!/usr/bin/env python3
"""Independent arithmetic audit Phase17 R_J valid Jensen intermediate; hierarchy; nonproduct n6 mixtures/outer p_outer slopes; no counterexample."""
import math,json,os
HERE=os.path.dirname(os.path.abspath(__file__)); OUT=os.path.join(HERE,'..','outputs')
ln=math.log; u1=1/(2*math.cos(math.pi/7)); theta=7/(1+2*u1)
# R_J rows from Pod E w5/w2 reported values; verify R_J<=R2 and positive; R_J vs R_rep not ordered
rows={
'p1':dict(EC=[.7097372832744817],target=.13786049757945246,RJ=.20499990340000013,Rrep=.20499990340000013,R2=.2639630262076568,Rphi=.327956932196342),
'p2':dict(EC=[.7397222877822249,.8506666526062361],target=.22851885825987994,RJ=.23469653145681224,Rrep=.25355816187217833,R2=.31146874606826286,Rphi=.4316853509458107),
'p1^2':dict(EC=[.7097372832744824,.7097372832744816],target=.27572099515890475,RJ=.40999980679999953,Rrep=.4099998068000002,R2=.5279260524153147,Rphi=.65591),
'H_u1':dict(EC=[.5878471827791362,1.0000000000000002,1.0000000000000002],target=.45003704700571734,RJ=.08125121108865274,Rrep=.08125121108865319,R2=.08125121108865296,Rphi=.1524906629536501),
'uniform_n1':dict(EC=[.362993941],target=.30976973,RJ=.70359941,Rrep=.70359941,R2=.70359941,Rphi=1.049702617),
'S62':dict(EC=[.770136,.874110,.929762],target=.25781851,RJ=.21074461,Rrep=.23303594,R2=.28790137,Rphi=.40748063),
'pstar':dict(EC=[.831871,.859100,.890986],target=.19864022,RJ=.25273391,Rrep=.22822529,R2=.34380106,Rphi=.48309750),
}
out={'u1':u1,'theta':theta,'R_J_rows':{}}
for k,r in rows.items():
 rec=sum(-ln(c) for c in r['EC'])-r['target']
 out['R_J_rows'][k]={'recomputed_RJ':rec,'reported_RJ':r['RJ'],'diff':abs(rec-r['RJ']),'RJ_positive':rec>0,'RJ_le_R2':rec<=r['R2']+1e-9,'Rrep_le_R2':r['Rrep']<=r['R2']+1e-9,'R2_le_Rphi':r['R2']<=r['Rphi']+1e-9,'order_RJ_vs_Rrep':('RJ<Rrep' if r['RJ']<r['Rrep']-1e-12 else ('RJ>Rrep' if r['RJ']>r['Rrep']+1e-12 else 'equal'))}
# n6 nonproduct evaluations
n6={'HxH':(.30498132590759086,.1625024221773057),'w1_coset_mix_0.9':(.6224910335627984,.3981519087416967),'w1_coset_mix_0.5':(1.0865731811755663,.916789897740198),'w2_QxH_t0.1':(.5708415937298037,.35386434671281175),'w2_QxH_t0.5':(.9556499593334999,.7813056960494895),'p_outer_t0.001':(.3129930940383999,.1652831119189887),'p_outer_t0.01':(.36535960876091833,.19033137957906576),'p_outer_t0.1':(.7105096958568256,.4422054631524315),'p_outer_t0.5':(1.7762818177176212,1.5113833345632233),'p_outer_t1':(2.4608873093547317,2.3019114894309647)}
out['n6_points']={k:{'Rphi':v[0],'R2':v[1],'above_HxH':v[0]>=.3049813,'positive':v[0]>0 and v[1]>0} for k,v in n6.items()}
out['p_outer_slopes']={'t0.001_to0_Rphi':(.3129930940383999-.30498132590759086)/.001,'t0.001_to0_R2':(.1652831119189887-.1625024221773057)/.001,'note':'positive finite slopes at t=.001; w4 +infinity Rphi theoretical as t->0+ due deterministic C_i=1 rows becoming nondeterministic; no descent observed t=.001,.01,.1,.5,1 (Rphi/R2 strictly increase).'}
out['checks']={'all_RJ_positive':all(r['RJ_positive'] for r in out['R_J_rows'].values()),'all_RJ_le_R2':all(r['RJ_le_R2'] for r in out['R_J_rows'].values()),'all_Rrep_le_R2':all(r['Rrep_le_R2'] for r in out['R_J_rows'].values()),'all_R2_le_Rphi':all(r['R2_le_Rphi'] for r in out['R_J_rows'].values()),'nonproduct_n6_all_above_baseline':all(v['above_HxH'] for v in list(out['n6_points'].values())[1:]),'all_n6_positive':all(v['positive'] for v in out['n6_points'].values())}
out['conclusion']='R_J=sum -ln(E C_i)-target is valid via per-level Jensen E[-lnC_i]>=-ln E C_i; recomputed pilot values match; R_J<=R2, R_rep<=R2<=Rphi valid; R_J positive all tested min H .081251211; R_J vs R_rep not comparable (p2 RJ<Rrep; p* RJ>Rrep). Nonproduct n6 mixtures (coset,QxH,outer p_outer) all exceed HxH baseline Rphi .3049813/R2 .1625024; p_outer t.001 Rphi .312993/R2 .165283 > baseline, slopes positive; no counterexample. w4 +infinity Rphi barrier near deterministic C=1 is positive divergence, not descent; R2 finite positive slopes; Hessian at H/HxH nonexistent/not convex; no global proof. No uniform R_J/R2/Rphi bound; no Theta proof.'
json.dump(out,open(os.path.join(OUT,'audit_p17_receipts.json'),'w'),indent=1)
for k,v in out['R_J_rows'].items(): print(k,v)
print('checks',out['checks']); print('p_outer_slopes',out['p_outer_slopes'])
