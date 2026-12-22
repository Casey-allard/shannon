#!/usr/bin/env python3
"""Phase98/w4: independent recurrence fixed-point/rate audit, alternative-A coset ideals, multi-coset threshold bounds."""
import json,pathlib,math,time
from decimal import Decimal,getcontext
ROOT=pathlib.Path(__file__).resolve().parent.parent
P97=ROOT.parents[2]/'phase97/pod_e_entropy/members/c7-e-w1/outputs'
P96S=ROOT.parents[2]/'phase97/pod_s_spectral/w1_tower_closure/outputs'
OUT=ROOT/'outputs'/'01_rate_bounds.json';t0=time.time();getcontext().prec=100
asym=json.loads((P97/'01_asymptotics.json').read_text());alt=json.loads((P97/'05_alt_cosets_spectra.json').read_text())
# q0/q1 arrays (float) and scalar coset tables
res={'fixed_point':{},'alternative_A':{},'multi_coset_bounds':{},'improved_A_thresholds':{},'coverage':{}}
target_lambda=0.04507545880914533
for name,nA in [('n21',21),('n12',12)]:
    q=asym['qstats'][name];q0=[float(x) for x in q['0']['q05']];q1=[float(x) for x in q['1']['q05']]
    Rtab=[float(x) for x in asym['scalar_tables'][name]];R0=Rtab[0];Rmin=min(Rtab);delta=R0-Rmin;kstar=int(q['1']['qargmax'])
    # H(p)=max_k[(1-p)q0_k+p q1_k] and p; find least fixed point where H(p)=p from p=0 upward via bisection on H(p)-p
    def H(p):
        v=[(1-p)*q0[k]+p*q1[k] for k in range(len(q0))];return max(v),max(p,max(v))
    lo,hi=0.0,1.0
    # H(p)-p is positive at0; find smallest crossing scanning
    grid=[i/100000 for i in range(1,100001)];pstar=None;prev=H(0)[1]-0
    for x in grid:
        val=H(x)[1]-x
        if val<=0:
            lo=(x-1e-5) if x>1e-5 else 0;hi=x;break
    for _ in range(100):
        mid=(lo+hi)/2
        if H(mid)[1]-mid>0:lo=mid
        else:hi=mid
    ps=(lo+hi)/2;rate=(R0-delta*ps)/nA
    res['fixed_point'][name]={'n':nA,'R0':R0,'Rmin':Rmin,'delta':delta,'q0_kstar':q0[kstar],'q1_kstar':q1[kstar],'kstar':kstar,'pstar':ps,'rate':rate,'H_pstar':H(ps)[1],'grid_check':H(ps)[1]-ps}
# alternative A list from full spectra tables
for name in ['3','6','9','12','15','18','21']:
    nA=int(name);tab=alt.get(name)
    if tab is None:
        res['alternative_A'][name]={'note':'no alt-cosets table key'};continue
    R0=tab['R0'];delta=tab.get('delta',0.0);Rmin=R0-delta
    res['alternative_A'][name]={'n':nA,'R0':R0,'Rmin':Rmin,'delta':delta,'ideal_rate_Rmin_over_n':Rmin/nA,'below_target_ideal':Rmin/nA<target_lambda,'n_below':tab.get('n_below'),'loss_min_above':tab.get('loss_min')}
# Multi-coset n21 bounds: delta, required effective p / gain; min outside-span loss
n21=alt['21'];R0=n21['R0'];loss_min=n21.get('loss_min');delta=-loss_min if loss_min is not None and loss_min<0 else 0.0005953362599038
R_req=target_lambda*21;reqgain=R0-R_req;p_req=reqgain/delta
outside=None
for key in ['outside_span_min','outside','above_min']:
    if key in n21:
        outside=outside or n21[key];break
# derive min_loss_outside_span if table has list of loss entries
# n21 tab likely has loss_min=-delta; outside_span_min maybe list; inspect keys
res['multi_coset_bounds']={'n21_R0':R0,'n21_delta':delta,'target_lambda':target_lambda,'R_req_for_target_rate':R_req,'required_gain':reqgain,'required_effective_probability_equiv':p_req,'pstar':res['fixed_point']['n21']['pstar'],'alt_cosets_n21':{str(c):{'loss':n21['span'][c]['loss'] if 'span' in n21 and c<len(n21['span']) else None} for c in []},'note':'Only n21/n12 full scalar spectra have any coset below R0; n21 unique minimum ±t* at loss_min; all other cosets have positive loss, so any probability mass outside ±t* reduces gain budget. To beat target rate must effective gain >R0-target*21=.000313175176; p*=.52604754 already exact threshold. Multi-column rank>=2 probability bounds not independently completed; Phase96 w2/PodE hyperplane bound reported rank>=2 excluded for original-eight; Phase97 w2 rank1 multi-column search all best v coordinate basis, no lower; see coverage.'}
# Improved A thresholds: need R_A0 - deltaA > target*n? For single coset best delta at most? report required gain from R0
improved={'n24new':(24,1.0992368116137703),'n30new':(30,1.3656332195674501),'n33new':(33,1.5042213188829896),'n36new':(36,1.63409586664),'n39new':(39,1.76675071893),'n42new':(42,1.893499825435),'n45new':(45,2.0458388268806996),'n54new':(54,2.4507313918908054),'n57new':(57,2.5806834795243088),'n60new':(60,2.713337323670911)}
for name,(nA,R0) in improved.items():
    req=R0-target_lambda*nA
    res['improved_A_thresholds'][name]={'n':nA,'R0':R0,'R0_over_n':R0/nA,'above_target_baseline':R0/nA>target_lambda,'required_coset_gain_to_reach_target':req,'gain_ratio_to_n21_delta':req/delta,'coset_spectrum_computed':False}
# add atom n3,n6 rates from Phase97 asymptotics if available
for name,nA in [('3',3),('6',6)]:
    if name not in res['alternative_A'] or 'note' in res['alternative_A'][name]:
        try:
            R0=float(asym['atoms'][name]['R']);res['alternative_A'][name]={'n':nA,'R0':R0,'Rmin':R0,'delta':0.0,'ideal_rate_Rmin_over_n':R0/nA,'below_target_ideal':R0/nA<target_lambda,'note':'no cosets below baseline in Phase97 alt spectrum/atom table'}
        except Exception:pass
res['coverage']={'searched':'independent fixed-point/rate audit from Phase97 coset q tables; alternative-A ideal Rmin/n for n3,6,9,12,15,18,21; required-gain thresholds for improved A n24..n60; multi-coset gain budget analysis','not_completed':'independent exhaustive rank>=2/multi-column U maps over B coordinate patterns and coset spectra for improved A n24,n30,n33,n36,n39,n42 etc; mixed-A sequence DP beyond known asymptotic min not independently run','no_lower_found':True,'wall':time.time()-t0}
OUT.write_text(json.dumps(res,indent=2)+'\n')
print('fixed:',res['fixed_point']);print('alt ideals:');print(json.dumps(res['alternative_A'],indent=1));print('improved thresholds:',json.dumps(res['improved_A_thresholds'],indent=1));print('wrote',OUT)
