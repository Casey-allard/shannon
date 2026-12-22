#!/usr/bin/env python3
"""Latest Phase-69: PodE w2 running n18 winners; own validated; chain of superseded records."""
import json,os
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1];RUNS=ROOT.parents[2];E=RUNS/'phase69/pod_e_entropy/members/c7-e-w2/outputs';W1=RUNS/'phase69/pod_e_entropy/members/c7-e-w1/outputs'
load=lambda p:json.load(open(p))
best=load(ROOT/'outputs/new_candidate_pode_w2_w0_latest2.json');w3=load(ROOT/'outputs/new_candidate_pode_w2_w3_state_latest.json');w0=load(ROOT/'outputs/new_candidate_pode_w2_w0_state_latest.json');w8=load(ROOT/'outputs/new_candidate_pode_w2_w8_latest.json');w0b=load(ROOT/'outputs/new_candidate_pode_w2_w0_state.json');w8m=load(ROOT/'outputs/new_candidate_pode_w2_w8_state.json');base=load(ROOT/'outputs/own_baselines_phase69.json')['n18_canonical'];states={}
for fn in sorted(os.listdir(E)):
 if fn.startswith('w') and fn.endswith('_state.json'):
  d=load(E/fn);b=d.get('best',{});states[fn]={'mtime':os.path.getmtime(E/fn),'R_phi':b.get('R_phi'),'D':b.get('D'),'pivots':b.get('pivots'),'complete':d.get('complete'),'wall':d.get('wall')}
w1=[]
for fn in ['pilot_checkpoint.json','01a_checkpoint.json','01b_checkpoint.json']:
 p=W1/fn
 if p.is_file():
  d=load(p);b=d.get('best',{});w1.append({'file':fn,'R_phi':b.get('R_phi'),'D':b.get('D'),'counts':d.get('counts'),'cum_wall_s':d.get('cum_wall_s'),'best_history':[(x.get('R_phi'),x.get('D')) for x in d.get('best_history',[])]})
out={};out['script']='scripts/audit_latest_pode_phase69.py';out['phase']=69
def entry(o):return {'own_exact':o['R_phi'],'reported':o.get('reported_Rphi'),'D':o['D'],'rank':o['rank'],'pivots':o['pivots'],'hitting_bad':o['hitting_bad'],'hitting_nonzero':o['hitting_nonzero'],'R2':o['R2'],'RJ':o['RJ'],'Rfull':o['Rfull'],'Z':o['Z'],'Ea':o['Ea'],'target':o['target'],'Cfull':o['Cfull'],'K':o['K'],'EC':o['EC']}
out['current_new_n18_record']=entry(best);out['current_new_n18_record'].update({'old_final_n18':base['stats']['R_phi'],'improvement_vs_old':base['stats']['R_phi']-best['R_phi'],'above_n9':0.429682791149,'Rphi_le0':False,'note':'**NEWEST GENUINE n18 RECORD from PodE w2 running evolution: own full RREF/brute117648/MITM/trie exact .820161275867171 (all states/best_known reported .8201612758671692,diff1.8e−15),D2069,rank6,pivots[0,1,2,3,5,9],hitbad0/117648,R2 .5210033463093402>0,RJ .371584236498411,Rfull−.3661345472349433,Z5.83694656835274,Ea6.359843424194515,target3.7450739710074648,Cfull.034083583811130296. Beats final baseline .8399756190046443 by .0198143431374733; still POSITIVE far above n9 .429682791149 by .390478484718; no Rphi≤0/counterexample.**'})
out['superseded_intermediates']={'w3_822680':entry(w3),'w0_w1_w2_w8_823466':entry(w0),'w8_826431':entry(w8),'w0_826775':entry(w0b),'w8_832375':entry(w8m)}
for k,v in out['superseded_intermediates'].items():v['superseded']=True
out['state_snapshot']={'states':states,'best_known':load(E/'best_known.json').get('R_phi'),'note':'At latest poll all w0/w1/w2/w3/w8/w9 states report best .8201612758671692 D2069 piv[0,1,2,3,5,9], walls176–207s, complete False; best_known mtime00:18:17 .8201612758671692 D2069. PodE w2 still updating at snapshot; monitor further lower.'}
out['pode_w1_n15_running']={'checkpoints':w1,'note':'PodE w1 now running n15 deep search: pilot/01a/01b checkpoints best .6874849560509868 D563 (baseline tie), cumulative walls and counts shown; no lower n15 candidate yet.'}
out['n15_status']='No lower n15 candidate; final .6874849560509926 D563 remains best. PodS corrected deep runs/probes baseline tie/worse; early D539 runs stale retired; PodE w1 running n15 best baseline tie.'
out['verdict']='**LATEST PHASE69 GENUINE NEW n18 RECORD: own exact .820161275867171 (reported .8201612758671692),D2069,rank6,pivots[0,1,2,3,5,9],hitbad0/117648,R2 .5210033463093402>0,RJ .371584236498411,Rfull−.3661345472349433,Z5.83694656835274,Ea6.359843424194515,target3.7450739710074648,Cfull.034083583811130296; beats final n18 baseline .8399756190046443 by .0198143431374733; still POSITIVE far above n9 .429682791149. Superseded valid intermediates: w3 .822680755807808 D2091; w0/w1/w2/w8 .8234663952427348 D2069; .8264314925980618 D2101; .826775006192928 D2101; .8323759466868799 D2099. All positive/R2 positive; no Rphi≤0/counterexample. PodE w2 states still updating/incomplete at poll,best .8201612758671692 D2069; monitor. PodE w1 running n15 best baseline .6874849560509868 D563 tie; no lower n15. Finite stochastic search not global proof/no all-n positivity/no Θ; corridor unchanged3.2588407547461085≤Θ(C7)≤θ(C7)=3.3176672073940954;R2 positivity dead finite;Rphi actual positive sole live/unproved;alpha(C7^4)=108 never upper.**'
(ROOT/'outputs'/'latest_pode_phase69_audit.json').write_text(json.dumps(out,indent=1)+'\n');print('written',len(json.dumps(out)))
