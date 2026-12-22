#!/usr/bin/env python3
"""Phase 40: strategy analysis of systematic n21 covering search; Phase39 residual/pool evidence."""
import json,math,os
HERE=os.path.dirname(os.path.dirname(os.path.abspath(__file__)));OUT=os.path.join(HERE,'outputs');os.makedirs(OUT,exist_ok=True)
R39=os.path.abspath(os.path.join(HERE,'..','..','..','phase39','pod_s_spectral'))
with open(os.path.join(R39,'w1_general_covers','outputs','01_explore_greedy.json')) as f:w1=json.load(f)
with open(os.path.join(R39,'w4_random_greedy','outputs','01_greedy_cover.json')) as f:w4=json.load(f)
seq1=w1['residual_counts']; seq4=[t['history'][-1]['uncovered'] if t.get('history') else None for t in w4['greedy_trials']]
# coverage increments
def inc(seq):
 prev=78124;out=[]
 for x in seq:out.append(prev-x);prev=x
 return out
# single coordinate column coverage on D7\{0}: values a_i such that lambda*a_i in{3,4}
# for lambda nonzero: exactly 2 values out of5 -> 2*5^6
single_coord=2*5**6
out={'universe':78124,'first_column_theory_max_coordinate':single_coord,
 'w1_residual':seq1,'w1_increments':inc(seq1),'w1_pool':w1.get('pool_size'),'w1_first_loss_vs_max':single_coord-inc(seq1)[0],
 'w4_trial_residuals':seq4,'w4_greedy_trials_detail':[{'seed':t.get('seed'),'residual':t.get('residual_bad'),'history_len':len(t.get('history',[]))} for t in w4['greedy_trials']],
 'w4_local_best_residual':w4.get('local_best_residual'),'w4_pool_notes':'250 random +80 sparse candidates per step',
 'analysis':{
  'pool_size_effect':'w1 pool12000 (8000 dense random +4000 sparse support1-4) reaches residual0 after14; w4 pool~330 (250 random+80 sparse) gets stuck222. Large diverse pool is critical because greedy needs high-marginal columns at late small-residual stages; random small pool misses them.',
  'first_step_gap':'Coordinate/scalar columns cover31250 of78124 (2/5) first; w1 achieves31250. w4 first covers25000 (loss6250); early loss propagates to residual222. Pool must include coordinate and sparse columns (and sign classes c~-c).',
  'greedy_rule':'exact max new coverage on current uncovered set; deterministic tie first in w1; recommend tie-break toward sparse/structured columns, random tie among near-top for restarts; residual sequence w1 [46874,15624,9374,3124,1874,624,374,124,74,24,14,4,2,0] shows two-stage decay; late residual 24,14,4,2,0 needs pool columns covering exact tiny subsets.',
  'local_moves':'w4 single-entry/column-replacement stuck222; need multi-column swaps, backtracking/restarts/large pool, weighted set cover/SAT, or seed with structured/direct-sum/shear columns; greedy success shows no inherent obstruction at14 columns.',
  'R2_order':'D size/Rfull/target invariant under column perm; R2/Rphi/RJ prefix-order dependent. w1 general cover D9533, R2=1.082318,Rphi=1.594581 vs direct sum D2187,R2=.568758 and shears/direct products .05-.094; larger/sparser D and lack of shear-aligned prefix concentration raise entropy metrics. Low-R2 target .05 or less requires structured D (small/sparse) and favorable prefix order; random greedy covers likely D thousands and R2>1. General cover may still be optimized by column order or biased toward sparse columns, but no evidence low R2 from random systematic covers.',
  'candidates':['Enrich pool with all support1 columns (6*7=42 scalars, mod sign 21), support2-3 sparse, direct-sum columns 2e_i,3e_i and sheared/block-columns from known n18/n12/n15 crystals; fill dense random up to 10k-50k.',
                'Greedy exact coverage with sparse tie-break; 100s restarts with fresh random pools; early check first step covers31250.',
                'Backtracking/local search: after14 stuck residual r, replace one/two columns, choose best candidate pool covering residual; simulated annealing objective residual+size/weights; if near residual small use exact set cover on residual.',
                'Once hitting cover found, optimize column order for R2/Rphi and use D-size/prefix-collision proxies to select low-R2 covers; compare to block/shear crystals.',
                'Symmetry: sign c~-c; column permutations for order; GL7 row ops leave K; scaling lambda!=+-1 not hitting-preserving. Direct sum [I|2I,3I] and shear columns as structured seeds.']},
 'bounds_obstructions':['Greedy has no guarantee; set cover tight; small pool can stall at hundreds residual.','D size/R2 relation not formal; low R2 observed only for structured shears (D39/41/33 etc) or block products; random systematic D9533 huge.','No all-n proof; no finite-only Theta claim.']}
with open(os.path.join(OUT,'01_strategy.json'),'w') as f:json.dump(out,f,indent=2)
print('w1 inc',inc(seq1));print('w4 residual',seq4,'local',w4.get('local_best_residual'));print('first theory',single_coord)
