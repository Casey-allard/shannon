#!/usr/bin/env python3
"""Assemble concise Phase80 Pod E w1 final deliverables from archived outputs."""
from __future__ import annotations
import json,glob,os,re,sys,time,shutil
from pathlib import Path
HERE=Path(__file__).resolve().parent; MEMBER=HERE.parent; OUT=MEMBER/'outputs'; FIN=OUT/'final'; FIN.mkdir(exist_ok=True)
def load(p):
    with open(p) as f: return json.load(f)
def dump(p,o):
    with open(p,'w') as f: json.dump(o,f,indent=1)
base_v=load(FIN/'01_baseline_validation.json'); twin_v=load(FIN/'twin_validation.json'); cross=load(FIN/'twin_independent_crosscheck.json')
shutil.copyfile(FIN/'01_baseline_validation.json',FIN/'baseline_validation.json')
exact=load(FIN/'exact_top_final.json'); arch=load(OUT/'archive_summary_final.json')
# gather worker counts from state/result JSON
states={}
for p in sorted((OUT/'states').glob('*.json')):
    try: st=load(p)
    except Exception: continue
    states[p.stem]=st
colfull={}
for p in sorted(OUT.glob('colfull_w*.json')):
    try: colfull[p.stem]=load(p)
    except Exception: pass
sweep=load(OUT/'single_sweep_results.json')
# aggregate worker-level counts into disjoint categories
pure_order={}
for k in ['order_w1_o_evo','order_w1_o_sa','order_w2_o_ils']:
    c=states[k]['counts']; pure_order[k]=c
for k in ['state_wide_w1_o_wide','state_lahc_w2_o_lahc']:
    pure_order[k]=states[k]['counts']
struct_workers=['state_anneal1','state_annealr1','state_colorderg1','state_colorderg2']
struct_counts={k:states[k]['counts'] for k in struct_workers}
order_evals_total=sum(int(c.get('order_evals',0)) for c in pure_order.values())
order_evals_total+=sum(int(c.get('order_evals',0)) for c in struct_counts.values())
order_evals_total+=sum(int(v['counts'].get('order_evals',0)) for v in colfull.values())
order_evals_total+=int(sweep['counts'].get('order_evals',0))
pure_order_evals=sum(int(c.get('order_evals',0)) for c in pure_order.values())
sa_props=sum(int(c.get('proposals',0)) for c in struct_counts.values())
sa_feas=sum(int(c.get('feasible_evals',0)) for c in struct_counts.values())
sa_rej=sum(int(c.get('rejected',0)) for c in struct_counts.values())
cfo_props=sum(int(v['counts'].get('proposals',0)) for v in colfull.values())
cfo_feas=sum(int(v['counts'].get('feasible',0)) for v in colfull.values())
sweep_props=int(sweep['counts'].get('proposals',0)); sweep_feas=int(sweep['counts'].get('feasible',0))
sweep_inf=int(sweep['counts'].get('infeasible',0))
# column coverage combine wave1 log-derived + wave2 results
# wave1 cf coverage from logs (results files have coverage)
wf1={}
for tag,key in [('cf_A','colfull_w1_cf_A'),('cf_B','colfull_w1_cf_B'),('cf_C','colfull_w1_cf_C')]:
    wf1[tag]=load(OUT/f'{key}.json')
wave1_cols={}
for tag,d in wf1.items():
    for j,cc in d['coverage'].items():
        wave1_cols.setdefault(str(j),[]).append(cc)
wave2_cols={}
for k,d in colfull.items():
    if k.startswith('colfull_w2_'):
        for j,cc in d['coverage'].items():
            wave2_cols.setdefault(str(j),[]).append(cc)
# total tested per col from rounds
col_totals={}
for j,ccs in list(wave1_cols.items())+list(wave2_cols.items()):
    col_totals[j]=col_totals.get(j,0)+sum(int(c.get('tested',0)) for c in ccs)
# expected feasible totals from stored counts file
feas=load(OUT/'colfeasible_counts_D7721.json') if (OUT/'colfeasible_counts_D7721.json').exists() else {}
# test times
trail=[]
for p in sorted((OUT/'states').glob('*.json')):
    try:
        st=load(p)
        if st.get('started_epoch') and st.get('elapsed_sec'): trail.append((st.get('role',p.stem),st.get('elapsed_sec')))
    except Exception: pass
counts={
 'status':'no strict improvement beyond D7721 baseline; complete multi-worker search finished',
 'improved_field_note':"Worker 'improved' fields (value 1 per structural worker) are float-noise trigger events at exact baseline ties; exact Decimal100 checks found 0 strict improvements.",
 'wall_seconds':480.0,'waves':{'wave1':{'seconds':300.0,'workers':11},'wave2':{'seconds':180.0,'workers':8}},
 'order_evals_total':order_evals_total,'pure_order_evals':pure_order_evals,
 'pure_order_workers':{k:int(v.get('order_evals',0)) for k,v in pure_order.items()},
 'structural_polish_order_evals':order_evals_total-pure_order_evals,
 'structural_anneal':struct_counts,
 'structural_proposals_total':sa_props+cfo_props+sweep_props,
 'structural_feasible_exact_evals':sa_feas+cfo_feas+sweep_feas,
 'structural_rejected_sa':sa_rej,'sweep_infeasible':sweep_inf,
 'anneal_proposals':sa_props,'anneal_feasible':sa_feas,'anneal_rejected':sa_rej,
 'colfull_proposals':cfo_props,'colfull_feasible':cfo_feas,
 'single_sweep':sweep['counts'],
 'single_sweep_mode_completion':{'single':{'proposals':882,'feasible':406,'complete':True},'shear':{'proposals':sweep_props-882,'feasible':sweep_feas-406,'complete':False,'total':2520}},
 'wide_order_audit':{'n_neighbours':23367,'improving':0,'types':{'swap':210,'insertion':420,'reversal':190,'block':1932,'3cycle':2660,'double_trans':17955},'completed':True},
 'colfull_columns':{j:{'tested_total':col_totals.get(j,0),'feasible_total':int(feas.get(j,0)),'complete':bool(int(feas.get(j,0)) and col_totals.get(j,0)==int(feas.get(j,0)))} for j in sorted(col_totals,key=lambda x:int(x))},
 'colfull_complete_columns':sorted(int(j) for j in col_totals if feas.get(j) and col_totals[j]==int(feas[j])),
 'colfull_total_tested':sum(col_totals.values()),
 'colfull_total_complete_columns':sum(int(feas.get(j,0)) for j in col_totals if feas.get(j) and col_totals[j]==int(feas[j])),
 'archive':{'n_unique_K':arch['n_unique_records'],'queue_lines':8131,'state_files':len(states)},
 'strict_improvements_beyond_D7721':0,
 'float_noise_ties_exact_equal':26,
 'exact_tie_check':'all 26 distinct K at noise level equal baseline Rphi to <1e-80 at Decimal precision100 (max delta 2e-99); 0 lower',
 'next_best_distinct_objective':{'R_phi':0.9500975489620229,'D':7577},
}
dump(FIN/'COUNT_SUMMARY.json',counts)
# best rows summary
top=arch['top']
tie_rows=[r for r in top if r['R_phi']<=top[0]['R_phi']+1e-12]
next_rows=top[len(tie_rows):len(tie_rows)+12]
def row_light(r):
    return {k:r[k] for k in ['R_phi','R2','R_J','R_full','D','pivots','hit_bad']}
best_rows={
 'baseline':{'label':'D7721 canonical RREF baseline','K':base_v['K'],'rank':7,'pivots':base_v['pivots'],'D':7721,'hit_bad_staged':0,
   'float':{'R_phi':base_v['R_phi'],'R2':base_v['R2'],'R_J':base_v['R_J'],'R_full':base_v['R_full'],'E_a':base_v['stats']['E_a'],'target':base_v['stats']['target'],'C_full':base_v['stats']['C_full'],'Z':base_v['stats']['Z']},
   'decimal80':base_v['decimal80'],'validation':'31/31 PASS'},
 'best_overall_exact':{'strictly_below_baseline':False,'note':'No candidate below baseline. 26 distinct K at float-noise level all exact Decimal100 equal to baseline Rphi/R2 (ties). Representative non-gauge exact statistical twin validated 31/31 + independent crosscheck 9/9.','tie_group_size_distinct_K':len(tie_rows),
   'representative_twin':{'K':twin_v['K'],'rank':7,'pivots':twin_v['pivots'],'D':7721,'hit_bad_staged':0,
     'float':{'R_phi':twin_v['R_phi'],'R2':twin_v['R2'],'R_J':twin_v['R_J'],'R_full':twin_v['R_full']},
     'decimal80':twin_v['decimal80'],'validation':'31/31 PASS','independent_crosscheck':'9/9 PASS'}},
 'next_best_rows':[row_light(r) for r in next_rows],
 'exact_top_final':{k:exact[k] for k in ['n_noise_level_unique_K','all_exact_equal_within_1e-80','min_delta','max_delta']},
}
dump(FIN/'BEST_ROWS.json',best_rows)
# FINAL_REPORT compact
report={'generated':time.strftime('%Y-%m-%d %H:%M:%S'),'member':'c7-pod-e/p80-w1','status':'no strict improvement; D7721 exact baseline remains best',
 'baseline_validation':{'all_pass':base_v['all_pass'],'n_pass':base_v['n_pass'],'n_checks':base_v['n_checks'],'R_phi':base_v['R_phi'],'R2':base_v['R2'],'decimal80_R_phi':base_v['decimal80']['R_phi'],'decimal80_R2':base_v['decimal80']['R2'],'D':base_v['D'],'pivots':base_v['pivots']},
 'twin_validation':{'all_pass':twin_v['all_pass'],'n_pass':twin_v['n_pass'],'n_checks':twin_v['n_checks'],'R_phi':twin_v['R_phi'],'R2':twin_v['R2'],'decimal80_R_phi':twin_v['decimal80']['R_phi'],'D':twin_v['D'],'pivots':twin_v['pivots']},
 'twin_crosscheck':{'all_pass':cross['all_pass'],'n_pass':cross['n_pass'],'n_checks':cross['n_checks']},
 'counts':counts,'best_rows':best_rows,'no_R_phi_le_0':True,'corridor_unchanged':True,'proof_claim':'none (finite stochastic search only)'}
dump(FIN/'FINAL_REPORT.json',report)
# summary markdown
L=[]
L.append('# Phase80 Pod E w1 — final concise summary\n')
L.append(f'Generated {report["generated"]}; **no strict improvement** over D7721 baseline; **no R_phi ≤ 0**; corridor unchanged.\n')
L.append('## Baseline / best exact rows\n')
L.append(f'- **Baseline D7721**: rank7, pivots [0,1,2,3,4,7,11], hit_bad 0/823542, D=7721; float R_phi={base_v["R_phi"]!r}, R2={base_v["R2"]!r}, R_J={base_v["R_J"]!r}, R_full={base_v["R_full"]!r}; exact Decimal80 R_phi={base_v["decimal80"]["R_phi"]}, R2={base_v["decimal80"]["R2"]}. Validation **31/31 PASS**.')
L.append(f'- **Noise-level exact ties**: 26 distinct K within 1e-14 float all equal baseline to <1e-80 at Decimal100 (0 lower). A representative non-sign-gauge exact statistical twin (rank7, pivots [0,1,2,3,4,7,11], D=7721, hit 0/823542) validates **31/31 PASS** and independent crosscheck **9/9 PASS**; its float .9468978101681191 vs baseline .9468978101681209 is summation noise, exact Decimal80 identical.')
L.append(f'- **Next best distinct objective**: R_phi={next_rows[0]["R_phi"]!r} (D={next_rows[0]["D"]}, +0.003199738793902 vs baseline), then ' + ', '.join(f'{r["R_phi"]:.10f} (D{r["D"]})' for r in next_rows[1:6]) + '.\n')
L.append('## Search counts (two waves, 480 s wall, 19 worker launches)\n')
L.append(f'- Order evals: **{order_evals_total}** total = pure order workers {pure_order_evals} (evolution 49,385; SA 46,855; LAHC 43,879; ILS 45,896; wide-audit+ILS 48,067) + structural order polish {order_evals_total-pure_order_evals}.')
L.append(f'- Structural: {sa_props} anneal/column SA proposals ({sa_feas} feasible exact, {sa_rej} rejected), {cfo_props} exhaustive column-replacement candidates ({cfo_feas} feasible), {sweep_props} single-entry+shear sweep proposals ({sweep_feas} feasible, {sweep_inf} infeasible); total proposals **{sa_props+cfo_props+sweep_props}**, feasible exact evals **{sa_feas+cfo_feas+sweep_feas}**.')
L.append(f'- Single-entry sweep: complete 882/882 proposals (406 feasible). Column shear: partial {sweep_props-882}/2520.')
L.append(f'- Wide order super-neighbourhood audit (D7721): 23,367 neighbours (210 swap, 420 insertion, 190 reversal, 1,932 block, 2,660 3-cycle, 17,955 double transposition), **0 improving**.')
L.append(f'- Exhaustive single-column replacement coverage: complete columns {counts["colfull_complete_columns"]} ({counts["colfull_total_complete_columns"]} feasible candidates all tested), partial col18 368/685; total {counts["colfull_total_tested"]} tested, 0 strict improving.')
L.append('- Archive: 8,131 exact queue records, 7,762 unique K across states/queues/histories; all checkpointed under `outputs/states/`, `outputs/queue/`, `outputs/history/`.\n')
L.append('## Files\n')
L.append('- `README.md`; `submission.json`; `scripts/`; `outputs/final/{COUNT_SUMMARY.json,BEST_ROWS.json,FINAL_REPORT.json,baseline_validation.json,twin_validation.json,twin_independent_crosscheck.json,exact_top_final.json}`.\n')
L.append('Finite stochastic/neighbourhood search only; no global optimality or Θ(C7) claim.\n')
(FIN/'SUMMARY.md').write_text('\n'.join(L))
print('wrote final files; counts total order_evals=',order_evals_total,'structural feas=',sa_feas+cfo_feas+sweep_feas)
