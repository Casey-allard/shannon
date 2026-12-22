#!/usr/bin/env python3
"""Phase99/w4: independent gain/penalty inequalities for rank>=2/multi-coset maps and n63 outer-A thresholds."""
import json,pathlib,time
ROOT=pathlib.Path(__file__).resolve().parent.parent
P97=ROOT.parents[2]/'phase97/pod_e_entropy/members/c7-e-w1/outputs'
P98=ROOT.parents[2]/'phase98/pod_e_entropy/members/c7-e-w1/resume_outputs'
OUT=ROOT/'outputs'/'01_general_bound_audit.json';t0=time.time();gamma=0.04507545880914533;pstar=0.5260475418008435
alt=json.loads((P97/'05_alt_cosets_spectra.json').read_text());mu21=json.loads((P98/'01_mu_n21.json').read_text())
out={'gamma21':gamma,'pstar':pstar,'coset_inequalities':{},'n63_outer_variants':{},'coverage':{}}
for name,nA in [('21',21),('12',12)]:
    tab=alt[name];R0=tab['R0'];delta=tab['delta'];mu=tab.get('loss_min_outside_span') or tab.get('loss_min');mu=abs(float(mu)) if mu is not None else None
    Rmin=R0-delta;req_gain=delta*pstar;ratio=(mu/delta) if mu and delta else None
    out['coset_inequalities']['A'+name]={'n':nA,'R0':R0,'Rmin':Rmin,'delta':delta,'mu_outside_min_loss':mu,'mu_over_delta':ratio,'pstar':pstar,'required_gain_for_gamma':req_gain,'Q_minus_ratio_O_threshold':pstar,'inequality':'E[R_A(Uy)] >= R0 - delta*Q + mu*O where Q=Pr(Uy in ±t*), O=Pr(Uy not in {0,±t*}), P0=Pr(Uy=0). Beat gamma requires delta*Q - mu*O > delta*pstar, i.e. Q - (mu/delta)*O > pstar. Also Q+O=1-P0<=1, so O=0 requires P0<1-pstar; any O>0 costs ratio*O extra Q.'}
# n42/n63 exact known data
R42_0=1.893499825435037;R42min=mu21['R42_min'];delta42=mu21['delta42'];R21_0=0.9468978101681191;R21min=0.946302473908208;delta21=0.000595336259905821
p21=0.4968534945908336
# pmax n42new from Phase96 closure/nested: coordinate best pnz after n42 nested? Phase96 02 n45 uses n24; Phase97 w1 maybe pmax n42. use closure 05_nested_closure row n42 pmax
cl=json.loads((ROOT.parents[2]/'phase96/pod_e_entropy/members/c7-e-w1/outputs/05_nested_closure.json').read_text());pm={r['n']:r['pmax'] for r in cl['closure']};p42=pm.get(42,0.5256725652747727)
target_R63=gamma*63
variants={}
# 1 current nested A21 outer on B=n42new
for vname,R in [('current_nested_A21_on_Bn42new',R42_0+R21_0-delta21*p42),('A42min_outer_on_Bn21_singlecol',R21_0+R42_0-delta42*p21),('ideal_both_min_sum',R42min+R21min)]:
    variants[vname]={'R':R,'R_over_63':R/63,'below_gamma':R<target_R63,'delta_vs_target':R-target_R63}
# required masses
base0=R42_0+R21_0
req_total=base0-target_R63
req_after_Bmin=base0-delta42-target_R63
variants['thresholds']={'baseline_R42_0_plus_R21_0':base0,'target_R63':target_R63,'required_total_gain':req_total,'delta21_max_single_outer':delta21,'impossible_single_A21_outer_on_Bbaseline':req_total>delta21,'delta42_max_B_coset_reduction':delta42,'required_gain_after_full_B_coset':req_after_Bmin,'p_outer_required_if_B_full_min':req_after_Bmin/delta21,'pmax_n21_source':p21,'pmax_n42new_source':p42}
out['n63_outer_variants']=variants
out['coverage']={'completed':'independent gain/penalty inequality derivation for rank>=2/multi-coset maps; thresholds Q,O,P0; n63 structured outer-A variants/thresholds using Phase97/98 exact coset min data','not_completed':'independent exhaustive search of explicit rank>=2/multi-coset U maps on B=n21,n24new,n30new not run in this window; no explicit n63 rank2 candidate constructed/validated; Phase98 peer reports rank1/multi-col/random rank2 all negative and rank>=2 Hmax bound negative, n63 only ideal bound; our audit agrees no verified candidate below gamma','no_candidate_found':True,'wall':time.time()-t0}
OUT.write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=1)[:5000]);print('wrote',OUT)
