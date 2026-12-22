#!/usr/bin/env python3
"""Write submission.json/md from outputs."""
import json
from pathlib import Path
OUT=Path(__file__).resolve().parent.parent/'outputs'
s=json.loads((OUT/'09_final_summary.json').read_text())
cl=json.loads((OUT/'05_nested_closure.json').read_text())
rc=json.loads((OUT/'06_nested_candidates.json').read_text())
pw=json.loads((OUT/'07_pairwise_generalU.json').read_text())
ver=json.loads((OUT/'08_verify_formula.json').read_text())
key={}
for n in ['45','54','57','60','63','66','69','72','300']:
    e=cl['exact'][n]; r=[x for x in cl['improved'] if str(x['n'])==n][0]
    key[n]=dict(R_phi=e['Rphi'],R_phi_float=e['Rphi_float'],pmax=e['pmax'],
                delta_vs_phase95=r['delta_vs_old'],old_phase95=r['R_old'],comp=r['comp'])
sub=dict(phase=96,pod='pod_e_entropy',member='c7-e-w1',status='FINALIZED',
 headline=('Core multi-column/rank1 search negative around all eight Phase95 records; '
           'nested F2 mixing positive: 9 actual nested candidates exact-validated and '
           'Pareto closure improves 84 lengths (all multiples of3 45..300 except 48,51).'),
 corridor_unchanged=True,
 core_search=dict(
   exact_small=dict(bs=list(s['exact_small_rank1']),result='best rank1 gain = single-column delta*pnz_best for all'),
   exact_relaxed=dict(bs=list(s['exact_small_relaxed']),
                      result='max_a S(a)=pnz_best for n3,n6,n9,n12,n15 both A => no U of any rank beats record'),
   sa_ils_large={k:dict(nout=v['nout'],d_eff=v['d_eff'],N=v['N'],pnz_best=v['pnz_best'],
                        actual_F=v['actual_F'],actual_improves=v['actual_improves'],
                        relaxed_Smax=v['relaxed_Smax'],relaxed_leq_pnz=v['relaxed_leq_pnz'],
                        P1_max=v['P1_max']) for k,v in s['sa_ils_large'].items()},
   pairwise_generalU=[dict(A=c['Aname'],B=c['Bname'],nout=c['nout'],
                           pairwise_R=c['pairwise']['R'],pairwise_improves=c['pairwise']['improves'],
                           generalU_R=c['generalU']['R'],generalU_improves=c['generalU']['improves'])
                      for c in pw['cases']],
   notes=['P1_max slightly > pnz for n24/n27 but penalized relaxed S_max = pnz_best',
          'seeds new96xxxx; pairwise targets {0,+-t,+-2t,+-3t, lowest-loss}; general-U SA on W (rA x d_eff)']),
 nested=dict(single_column_candidates=len(rc['receipts']),
   best_single_column={str(x['n']):dict(A=x['A'],B_tag=x['B_tag'],B_j=x['B_j'],
                            pnz=x['pnz'],Rphi_pred=x['Rphi_pred']) for x in s['nested_single_column']},
   exact_receipts=[dict(n=r['n'],A_outer=r['A_outer'],B_source=r['B_source'],
                        best_j=r['best_j'],rank=r['rank'],D_size=r['D_size'],
                        D_formula=r['D_formula'],R_phi_exact=r['exact']['R_phi'],
                        R2_exact=r['exact']['R2'],R_full_exact=r['exact']['R_full']) for r in rc['receipts']],
   closure=dict(n_improved=s['closure']['n_improved'],exact_ok=s['closure']['exact_ok'],
                improved_lengths=s['closure']['improved_lengths'],key_records=key)),
 verification={k:v for k,v in ver['checks'].items() if k!='Z21_selected'},
 artifacts=dict(outputs=sorted(p.name for p in OUT.iterdir()),scripts=sorted(p.name for p in Path(__file__).resolve().parent.iterdir())),
 honesty='No global Theta claim; EOH out of scope; R_J null in fast nested receipt (w5 separate audit PASS134/134).')
Path(OUT.parent/'submission.json').write_text(json.dumps(sub,indent=1))
lines=['# Phase96 c7-e-w1 submission','','**Status:** FINALIZED','','## Result','',
 '- **Core search negative:** no multi-column/rank1/pairwise/rank>=2 U beats any of the eight Phase95 records or secondary A=n21,B=n12. Exhaustive over F7^d_eff for B=n3,n6,n9,n12,n15 proves no U of any rank can (S_max=pnz_best); SA/ILS for B=n18,n21,n24,n27,n30new finds actual optimum=single-column and relaxed S_max=pnz_best; pairwise/general-U SA finds no lower.',
 '- **Nested F2 mixing positive:** improved Phase95 records usable as source B: K=[[U,K_A],[K_B\',0]], A=n21/n12 hitting. 9 actual nested candidates (n45,n54x2,n57,n60,n63,n66,n69,n72) with full K rows/RREF/rank/D formula/exact Decimal Rphi,R2,Rfull in outputs/06_nested_candidates.json.',
 '- **Closure:** additive + nested F2 single-column Pareto DP up to 300 improves 84 lengths: every multiple of 3 in [45,300] except 48,51; exact Decimal Rphi for all 84 in outputs/05_nested_closure.json.','',
 '## Key exact records','']
for n,v in key.items():
    lines.append(f'- n{n}: `{v["R_phi"][:110]}` (delta vs Phase95 {v["delta_vs_phase95"]}; comp {v["comp"]})')
lines += ['','## Verification','',
 '- hitting n12 bad_nonzero=0 / 2400; n21 bad_nonzero=0 / 823542.',
 '- Z_A spread over all 2401 n12 cosets 3.1e-15; over 22 selected n21 cosets 3.6e-15.',
 '- explicit-D vs mixture: Phase95 n24 diff 6.8e-14; nested toy A=n12 into B=n24_new D=3,415,259 diff 1.35e-11.','',
 '## Evidence files','']
for p in ['README.md','submission.json','outputs/01_exact_small.json','outputs/02_nested_coord.json','outputs/03_sa_ils.json','outputs/04_exact_relaxed.json','outputs/05_nested_closure.json','outputs/06_nested_candidates.json','outputs/07_pairwise_generalU.json','outputs/08_verify_formula.json','outputs/09_final_summary.json']:
    lines.append(f'- `{p}`')
lines += ['','Corridor unchanged; no global Theta(C7) claim; EOH out of scope.','']
Path(OUT.parent/'submission.md').write_text('\n'.join(lines))
print('submission updated',len(json.dumps(sub)))
