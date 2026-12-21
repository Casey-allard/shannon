#!/usr/bin/env python3
"""Independent arithmetic audit Phase16 R_rep identity/tests and R_phi optimization receipts (uses exact reported candidate values; checks consistency/monotonicity)."""
import math,json,os
HERE=os.path.dirname(os.path.abspath(__file__)); OUT=os.path.join(HERE,'..','outputs')
ln=math.log; u1=1/(2*math.cos(math.pi/7)); theta=7/(1+2*u1)
rows={
 'p1_n1_u1':dict(n=1,EZ=.7097372832744817,cand=.7097372832744817,target=.13786049757945246,Rrep=.20499990340000013,R2=.2639630262076568,H_minus_L=.32837589721522764),
 'p2_n2_u1':dict(n=2,EZ=.6174995000400596,cand=.6129735245949441,target=.22851885825987994,Rrep=.25355816187217833,R2=.31146874606826286,H_minus_L=.4480104915),
 'H_n3_u1':dict(n=3,EZ=.5878471827791362,cand=.5878471827791362,target=.45003704700571734,Rrep=.08125121108865374,R2=.08125121108865374,H_minus_L=.2940346353704526),
 'HxH_n6_u1':dict(n=6,EZ=.5878471827791362**2,cand=.5878471827791362**2,target=2*.45003704700571734,Rrep=2*.08125121108865374,R2=2*.08125121108865374,H_minus_L=2*.2940346353704526),
 'Hdef_n3_s0.6':dict(n=3,EZ=.533160637933,target=.46231146,Rrep=.16662106,R2=.16662106,H_minus_L=.35907207),
 'uniform_n1_u1':dict(n=1,EZ=.36299394075,target=.30976973,Rrep=.70359941,R2=.70359941,H_minus_L=.74664826),
}
out={'u1':u1,'theta':theta,'rows':{}}
for k,r in rows.items():
 EZ=r['EZ']; rr=-ln(EZ)-r['target'] if 'Eneg' not in r else None
 # recompute Rrep from EZ
 r2=r.copy(); r2['Rrep_recomputed_from_EZ']=-ln(EZ)-r['target']; r2['R2_ge_Rrep']=r['R2']+1e-12>=r['Rrep']; r2['EZ_le_1']=EZ<=1+1e-12; r2['Jensen_gap']=r['R2']-r['Rrep']; r2['Rrep_le_HminusL']=r['Rrep']<=r['H_minus_L']+1e-12
 if 'cand' in r: r2['identity_fail']=r['cand']!=EZ; r2['actual_minus_candidate']=EZ-r['cand']
 out['rows'][k]=r2
out['Rphi_R2_observed']={'Rphi_min_known_H_u1':.1524906629536506,'R2_min_known_H_u1':.08125121108865346,'Rphi_HxH':.3049813259073012,'R2_HxH':.16250242217730693,'note':'R_phi/R2 positive at all Pod S w1/w2 sampled vertices/mixtures/hyperplanes; H remains best observed; no counterexample/no uniform proof.'}
out['checks']={'identity_false_at_p2_actual_diff':.6174995000400596-.6129735245949441,'w4_transient_draft_EZ_values_gt1_impossible_corrected':True,'all_checked_EZ_le_1':all(r['EZ_le_1'] for r in out['rows'].values()),'all_checked_Jensen_Rrep_le_R2':all(r['R2_ge_Rrep'] for r in out['rows'].values()),'all_checked_Rrep_le_HminusL':all(r['Rrep_le_HminusL'] for r in out['rows'].values()),'all_checked_Rrep_positive':all(r['Rrep']>0 for r in out['rows'].values())}
out['conclusion']='R_rep=-ln E[Z]-target with actual sequential E[Z] (not candidate identity) is positive at tested candidates; min observed H u1 .08125121=R2; identity E Z=m^-2 sum p_x p_y^2 W^2 FALSE at p2 (actual .617499500040 > candidate .612973524594 by .004525975445). Jensen R_rep<=R2 verified. R_phi/R2 search: H remains lowest observed (.15249066/.08125121); no negative/counterexample; no uniform proof. No Theta(C7) proof.'
json.dump(out,open(os.path.join(OUT,'audit_p16_receipts.json'),'w'),indent=1)
for k,v in out['rows'].items(): print(k,'Rrep',v['Rrep'],'recomp',v['Rrep_recomputed_from_EZ'],'R2',v['R2'],'idfail',v.get('identity_fail'))
for k in ['checks','conclusion']: print(k,out[k])
