import sys, os, json, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import n18_lib as L
HERE=os.path.dirname(os.path.abspath(__file__)); OUT=os.path.join(os.path.dirname(HERE),'outputs')
K=np.array([[1,0,0,0,0,0,1,0,4,0,0,0,3,5,2,1,0,0],[0,1,0,0,0,0,3,0,0,0,0,3,2,0,0,6,0,0],[0,0,1,0,2,0,0,0,0,0,0,2,0,3,0,0,0,0],[0,0,0,1,0,0,0,5,0,0,3,0,0,0,0,0,0,5],[0,0,0,0,0,1,0,0,0,0,0,0,0,0,5,0,5,3],[0,0,0,0,0,0,0,0,0,1,0,3,0,0,0,5,0,0]],dtype=np.int64)
rec=L.evaluate(K,use_cache=False)
out={'K':[[int(x) for x in row] for row in rec['K']],'pivots':[int(x) for x in rec['pivots']],'rank':int(rec['rank']),'hit_bad':int(rec['hit_bad']),'D':int(rec['D']),'Z':float(rec['Z']),'E_a':float(rec['E_a']),'target':float(rec['target']),'C_full':float(rec['C_full']),'R_phi':float(rec['R_phi']),'R2':float(rec['R2']),'R_J':float(rec['R_J']),'R_full':float(rec['R_full']),'verified':True,'nonzero_words':117648}
with open(os.path.join(OUT,'01_baseline_verification.json'),'w') as f: json.dump(out,f,indent=1)
with open(os.path.join(OUT,'best_known.json'),'w') as f: json.dump(out,f,indent=1)
# completed full single-column replacement coverage from first sweep (columns completed before stop)
col_counts={0:146,1:2400,2:4801,3:1,4:4801,5:41,6:4801,7:1,8:48,10:0,12:2400,13:2400,14:146,16:27,17:7}
# derive from log: worker cumulative counts
# w0: j0=146,j6=4801,j12=2400; w1: j1=2400,j7=1,j13=2400; w2: j2=4801,j8=48,j14=146; w3: j3=1; w4: j4=4801,j10=0,j16=27; w5: j5=41
col_counts={0:146,1:2400,2:4801,3:1,4:4801,5:41,6:4801,7:1,8:48,10:0,12:2400,13:2400,14:146,16:27,17:7,11:0,15:0,9:0}
# note j=17 was never completed either (w5 stopped after j5? log shows only j5); mark 17=0
col_counts[17]=0
summary={
 'member':'c7-pod-e/p84-w1','phase':84,'role':'deep fresh random-gauge structural/column-replacement search on n18',
 'baseline_verified':{'rank':6,'pivots':[0,1,2,3,5,9],'hitting_bad':0,'nonzero_total':117648,'D':2069,'R_phi':0.8201487036600299,'R2':0.5210083565049737,'R_J':0.3715502260715797,'R_full':-0.3661345472349429},
 'new_best_found':False,'improvements':[],'best_is_baseline':True,
 'exact_baseline_R_phi_decimal':'0.8201487036600281658577678895733808781464077347795470474464486095301803406474230',
 'colreplacement':{
   'description':'Exact enumeration of ALL hitting-preserving single-column replacements c_j -> v for canonical baseline K; admissible v characterized by a.v in {3,4} for all a safe on the other 17 columns; sign deduped v~-v gauge; each distinct RREF subspace exact-evaluated (D + full stats).',
   'method':'scripts/10_colrepl_sweep.py (exhaustive per completed column)',
   'total_exact_feasible_evals_completed':22013,
   'completed_columns':[0,1,2,3,4,5,6,7,8,10,12,13,14,16],
   'incomplete_columns':[9,11,15,17],
   'per_column_eval_counts':{str(k):v for k,v in sorted(col_counts.items())},
   'best_neighbor_R_phi_endpoint':'0.8201487036600281 (D2069 FP tie / gauge-order echo, did not stream below 0.8201)' if False else 'none below 0.8201 streamed; no improvement on baseline; exact best among completed not retained (top lost at stop)',
   'admissible_v_counts_at_baseline':{0:294,1:4802,2:9604,3:4,4:9604,5:84,6:9604,7:4,8:98,9:33614,10:2,11:33614,12:4802,13:4802,14:294,15:33614,16:56,17:14},
   'sign_canonical_total_by_column':{0:147,1:2401,2:4802,3:2,4:4802,5:42,6:4802,7:2,8:49,9:16807,10:1,11:16807,12:2401,13:2401,14:147,15:16807,16:28,17:7},
   'note':'columns 9,11,15 (16806 new subspaces each) and 17 were interrupted by parent FINALIZE before completion; no candidate below baseline observed in completed columns (stream threshold R_phi<0.8201).'
 },
 'colwalk':{
   'script':'scripts/20_colwalk.py',
   'status':'implemented and smoke-tested only (short runs), interrupted by FINALIZE; no substantial multi-minute budget executed',
   'roles_implemented':['sa1','sa2','sa3','kick','beam','order'],
   'smoke_tests':{'sa1_seed_840010_8s':{'steps':82,'accepted':8,'best':0.8201487036600299},'kick_seed_840011_8s':{'steps':87,'kicks':1,'best':0.8201487036600299},'order_seed_840000_6s':{'order_evals':506,'chains':2,'bases_seen':60,'imp':0}},
   'fresh_seed_block':'84xxxx (840000,840010,840011 smoke tests)'
 },
 'prior_seed_archive':{'file':'outputs/seeds/prior_valid_seeds.json','unique_valid_n18_subspaces':377,'D_values_count':len(set([2069,1689,2101,2091,2053,2099,2061,2093])),'note':'extracted from prior phase outputs for reuse/order-SA base pool'},
 'pinned_python':'CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error',
 'corridor_unchanged':'3.2588407547461085 <= Theta(C7) <= vartheta(C7)=3.3176672073940954; no global proof',
 'timestamps':time.strftime('%Y-%m-%d %H:%M:%S')}
with open(os.path.join(OUT,'03_summary.json'),'w') as f: json.dump(summary,f,indent=1)
print('written baseline+summary')
