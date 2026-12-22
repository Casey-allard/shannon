import json,os,numpy as np
from pathlib import Path
getcontext=None
R=Path('/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program'); W=Path(__file__).resolve().parents[1]; FN={}; exec(open(W/'scripts/verify_lib_ref.py').read().split("from collections import Counter")[0],FN); rref=FN['rref']
def rank(A): return rref(np.asarray(A,dtype=np.int64).tolist())[2] if len(A) else 0
D21=np.load(R/'runs/phase96/pod_e_entropy/members/c7-e-w2/work/D_21.npz'); D21=D21['D'].astype(np.int64); D24=np.load(R/'runs/phase96/pod_e_entropy/members/c7-e-w2/work/D_24new.npz'); D24=D24['D'].astype(np.int64); D30=np.load(R/'runs/phase94/pod_e_entropy/members/c7-e-w1/work/Dnew.npy').astype(np.int64)
K21=[[1,0,0,0,0,0,1,0,0,0,0,0,0,0,5,0,1,0,4,3,2],[0,1,0,0,0,0,3,0,0,0,0,0,0,0,0,0,6,3,0,2,0],[0,0,1,0,0,0,0,0,2,0,5,0,0,4,0,1,0,0,0,0,5],[0,0,0,1,0,2,0,0,0,0,0,0,0,0,3,0,0,2,0,0,0],[0,0,0,0,1,0,0,0,0,5,0,0,4,0,0,5,6,1,0,0,0],[0,0,0,0,0,0,0,1,4,0,0,0,0,1,0,2,0,0,0,0,0],[0,0,0,0,0,0,0,0,0,0,0,1,0,0,0,0,5,3,0,0,0]]
w95=json.load(open(R/'runs/phase95/pod_e_entropy/members/c7-e-w5/submission.json')); K24=np.array([c for c in w95['single_column_candidates'] if c['n']==24][0]['K_new_rows'],dtype=np.int64); K30=np.array(json.load(open(R/'runs/phase94/pod_e_entropy/members/c7-e-w1/outputs/03_candidate_new_best.json'))['candidate_rows'],dtype=np.int64)
wit=json.load(open(R/'runs/phase100/pod_v_verify/c7-v-w1/outputs/own_early_literal_HB_counterexamples_phase100.json'))
out={'B':{},'thresholds':{}}
for nm,D,K,a in [('n21',D21,K21,wit['n21']['witness_a_mod7']),('n24new',D24,K24,wit['n24new']['witness_a_mod7']),('n30new',D30,K30,wit['n30new']['witness_a_mod7'])]:
 a=np.array(a,dtype=np.int64)%7; ad=np.array(D,dtype=np.int64)%7; uniq=len({r.tobytes() for r in ad.astype(np.int8)}); kern=int(np.sum((ad@np.array(K,dtype=np.int64).T)%7!=0)); z=int(np.sum((ad@a)%7!=0)); rD=rank(ad); rK=rank(K); rKa=rank(np.vstack([K,a])); out['B'][nm]={'D':len(D),'unique':uniq,'kernel_nonzero':kern,'span_rank_D':rD,'rank_K':rK,'kernel_dim':D.shape[1]-rK,'support_deficiency':D.shape[1]-rK-rD,'witness_a':a.tolist(),'witness_D_nonzero':z,'witness_in_rowspace_K':not (rKa>rK),'P0_witness':1.0 if z==0 else 1-z/len(D)}; print(nm,out['B'][nm])
# thresholds
delta21=0.9468978101681138-0.946302473908208; mu21=1.0027838771917956-0.9468978101681138; p=0.5260475418008436
Bmax=delta21*(1-p)/(delta21+mu21); out['thresholds']={'delta21':delta21,'mu21_outside_min_loss':mu21,'pstar':p,'Bmax':Bmax,'H_critical_no_beat':1-Bmax,'H_sufficient_stricter_mu_over_delta_plus_mu':mu21/(delta21+mu21),'explanation':'Hyperplane case: if a=betaU nonzero on W=span D, outside event a!=0 forces target outside span(t*) bad with loss>=mu; gain<=delta(1-O)-mu O<delta p* iff O>Bmax=delta(1-p*)/(delta+mu); equivalent H=P(a=0)<1-Bmax=.9950043542222073. Literal H_B over all a notin rowspace K is1 because annihilator(W) nonempty; restrict to a nonzero on W.'}
print('thresholds',out['thresholds'])
json.dump(out,open(W/'outputs/independent_phase100_bounds.json','w'),indent=1)
