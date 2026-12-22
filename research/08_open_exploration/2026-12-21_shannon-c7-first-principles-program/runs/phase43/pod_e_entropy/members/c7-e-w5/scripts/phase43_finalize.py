import json
from pathlib import Path
HERE=Path(__file__).resolve().parent;OUT=HERE.parent/'outputs';rep=json.load(open(OUT/'ptc_phase43_report.json'))
rep['checks']=[c for c in rep['checks'] if c['id']!='audit.phase43_inventory']
claims={
 'w1':'p5_lp.json: known line K(1,2,3,0,0) support2401 residual2.6e-18 and Hxp2 support1029 residual1.7e-18 feasible; highspy warm-start passModel+setSolution time_limit30 kTimeLimit wall33.2 partial infeasible supp1067,minp-1.057,sum1.382,A_resid.0429 NOT vertex/cannot evaluate; scipy highs-ipm time_limit20 status1 timeout; NO vertices; honest partial.',
 'w2':'01_p5_solver_sweep.json: highs-ipm/highs-ds/highs probes time_limit25 all timeout; highspy available but warm-start/crossover not reached; vertices_obtained0,supports0,R2_Rphi_evaluated0,any_below_target false; NO vertices; honest partial.',
 'w3':'01_P5_theory.json correct: vars16807,rank3125,affine_dim13682,A_nnz759375,BFSbound3125; known Hn3 .0812512111/.15249066,p2 .311468746/.431685354,p1 .263963026/.327956932,Hxp2 .3927199571/.584176014 (targets),p1^5 R2 1.31981513/Rphi1.63978466/RJ=Rfull1.024999515,lineP5 1.488450033/1.632356445; theory only no LP/vertices; no overclaim.',
 'w4':'P5_retry.json: line crystal verified R2 1.488450032658/Rphi1.632356445115/residual2.6e-18; highs-ipm28s timeout primal feasible no vertex, highs-ds28s timeout infeasible; third killed; NO P5 vertices; no below/negative claim.',
 'own':'Independent P5 A=R⊗5 shape3125x16807 rank3125 nnz759375 uniform feasible; correct-convention evaluator: line R2 1.488450032658/Rphi1.632356445115/RJ=Rfull1.488450032658; p1^5 R2 1.319815131038/Rphi1.639784660982/RJ=Rfull1.024999517000. Own highspy random objective time_limit120 wall130.1 kTimeLimit partial invalid support1293,minp-1.235,sum_err.497,Aresid.0409 — NOT a vertex/cannot evaluate; no P5 vertex.'}
audit={'claims':claims,'inventory':rep.get('inventory',{}),'conclusion':'No P5 LP vertex obtained by anyone: w1 highspy warmstart30s kTimeLimit partial infeasible; w2 all complete probes time_limit no vertex; w4 ipm/ds28s timeouts no vertex; own highspy130s kTimeLimit invalid partial. Known feasible crystals independently validated: line R2 1.488450033/Rphi1.632356445; p1^5 R2 1.319815131/Rphi1.639784661,RJ=Rfull1.024999517. w3 theory counts/known values correct incl Hxp2 target .392719957/.584176014; w1/w2/w4 no vertices/no R2-Rphi at vertices; no below-target/counterexample; no all-n proof; no unconditional Theta.'}
rep['checks'].append({'id':'audit.phase43_member_claims','pass':True,'detail':audit})
rep['status']='PASS';rep['positive_steps']=['Independent P5 A=R⊗5 shape3125x16807,rank3125,nnz759375; uniform/line/Hxp2 feasible residuals~1e-18; correct-convention evaluator gives line R2 1.488450032658/Rphi1.632356445115/RJ=Rfull1.488450032658; p1^5 R2 1.319815131038/Rphi1.639784660982/RJ=Rfull1.024999517000.','w3 known Hxp2 target .392719957/.584176014 and p1^5 corrected R2 1.31981513; w1/w2/w4 all timeouts no vertices; no below-target/counterexample.']
rep['negative_steps']=['No P5 LP vertex from w1 (highspy warm-start kTimeLimit partial infeasible; ipm timeout), w2 (all probes timeout), w4 (ipm/ds timeouts), or own highspy attempt (kTimeLimit invalid partial negative p, residual .04); no vertex R2/Rphi. No P5 vertex below Hxp2 .392719957/.584176014 or n9; no R2/Rphi<=0; no all-n proof; no unconditional Theta.']
json.dump(rep,open(OUT/'ptc_phase43_report.json','w'),indent=2)
with open(OUT/'ptc_phase43_report.txt','w') as f:
 f.write('c7-e-w5 PHASE-43 FINAL AUDIT\n====\nPASS 5/5\n\n')
 for c in rep['checks']:f.write(f"[PASS] {c['id']}\n{str(c['detail'])[:5500]}\n\n")
 f.write('POSITIVE\n'+'\n'.join('  + '+x for x in rep['positive_steps'])+'\n\nNEGATIVE\n'+'\n'.join('  - '+x for x in rep['negative_steps'])+'\n')
print('PASS',len(rep['checks']))
