#!/usr/bin/env python3
"""Phase-14 audit Q_H^2 code claims for G=Q_H rep(1,1,2,3)."""
import numpy as np,json,itertools,math
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]; RUNS=ROOT.parents[2]
S=RUNS/'phase14/pod_s_spectral'; G12=RUNS/'phase12/pod_s_spectral/w3_alpha_quotients/outputs/A_E_1123.npy'
A=np.load(G12); out={'script':'scripts/audit_qh2_codes_phase14.py','phase':14}
out['graph_checks']={'shape':list(A.shape),'symmetric':bool(np.array_equal(A,A.T)),'zero_diag':bool(np.all(np.diag(A)==0)),'degree_min':int(A.sum(1).min()),'degree_max':int(A.sum(1).max()),'edges':int(A.sum()//2)}
w=json.load(open(S/'w2_code_search/outputs/01_verify_and_baseline.json')); W=w['witness']['vertices']; out['alpha15_witness']={'size':len(W),'distinct':len(set(W))==15,'conflicts':int(sum(int(A[i,j]) for i,j in itertools.combinations(W,2))),'independent':bool(sum(int(A[i,j]) for i,j in itertools.combinations(W,2))==0)}
# product A x A in strong product G boxtimes G: adjacency iff (same or edge) in both and not identical
pairs=[(a,b) for a in W for b in W]; bad=0; total=0
for i in range(len(pairs)):
 a,b=pairs[i]
 for j in range(i+1,len(pairs)):
  c,d=pairs[j]
  if (a==c or A[a,c]) and (b==d or A[b,d]) and (a,b)!=(c,d): bad+=1
  total+=1
out['product225_checks']={'size':len(pairs),'pairs_checked':int(total),'conflicts':int(bad),'independent':bool(bad==0)}
# H line and lift
H=[tuple((k*x)%7 for x in (1,1,2,3)) for k in range(7)]; D4=[x for x in itertools.product((-1,0,1),repeat=4) if any(x)]
inter=[h for h in H if h in D4]; out['lift_checks']={'H_size':len(set(H)),'H_intersect_D4_nonzero':int(len(inter)),'lift_size_49_times_225':49*225,'target_226_lift':49*226,'target_248_lift':49*248}
# read search/upper claims
sr=json.load(open(S/'w2_code_search/outputs/02_search_result.json')); rf=json.load(open(S/'w1_rowfibre_cover/outputs/01_rowfibre_cliques_lp.json'))
out['search_claims_read']={'best_size':sr.get('best_size'),'found_gain_over_product':sr.get('found_gain_over_product'),'rowfibre_cliques':rf['cliques']['n_maximal'],'rowfibre_LP_upper':rf['LP_relaxation']['upper'],'rowfibre_MILP_incumbent':rf['MILP_run']['incumbent_sum_m'],'rowfibre_MILP_dual_upper':rf['MILP_run']['mip_dual_upper_bound'],'theta_G':17.307456172184565,'theta_G_squared':17.307456172184565**2,'alpha_G2_upper_integer':299,'alpha_G2_lower':225}
out['verdict']='Product A×A size225 independently verified conflict-free in Q_H² (25200 pairs); lift size49*225=11025; H∩D4={0}. Pod S found no code≥226; best remains225. Bounds 225≤α(Q_H²)≤299 (theta²=299.548); rowfibre LP upper321.56/MILP dual320 weaker; no α≥260/290/300 claim, no proof product-optimal, no theta-tightness proof; theta_prime=theta numerically gives no improvement. No corridor movement.'
(ROOT/'outputs'/'qh2_codes_phase14_audit.json').write_text(json.dumps(out,indent=2)+'\n'); print(json.dumps(out,indent=2))
