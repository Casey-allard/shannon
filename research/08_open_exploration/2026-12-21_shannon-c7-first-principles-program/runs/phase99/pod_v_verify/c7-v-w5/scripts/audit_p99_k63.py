import json,os,numpy as np
from pathlib import Path
R=Path('/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program'); W=Path(__file__).resolve().parents[1]; FN={}; exec(open(W/'scripts/verify_lib_ref.py').read().split("from collections import Counter")[0],FN)
n=json.load(open(R/'runs/phase96/pod_v_verify/c7-v-w5/outputs/independent_phase96_nested_candidates.json')); K=np.array(n['nested']['63']['K'],dtype=np.int64); Rf,piv,rank=FN['rref'](K.tolist()); print('K63 actual rank',rank,'piv',piv,'len',K.shape,'D',n['nested']['63']['D'],'w5prev piv?'); 
# also check K63 row structure U col? print nonzero in top left before outer K21
print('top-left U nonzero entries',[(i,j,int(K[i,j])) for i in range(7) for j in range(42) if K[i,j]!=0])
out={'actual_K63_from_phase96_independent_authoritative':n['nested']['63']['D'],'RREF_rank':rank,'pivots':piv,'shape':list(K.shape),'top_left_U_nonzero':[(i,j,int(K[i,j])) for i in range(7) for j in range(42) if K[i,j]!=0],'hitting':'K63 rows [[U,K21],[K42new,0]], U col34=-t*; K21 and K42new hitting factor theorem bad0 -> rank21 every nonzero coefficient tuple hitsbad0 (Phase96 actual nested audit); no new Phase99 candidate exists to materialize.','note':'n63 current code actual rank21; structured coset min is not a code record; no state changes.'}
json.dump(out,open(W/'outputs/independent_phase99_k63_code_audit.json','w'),indent=1)
# fix our n63 rate JSON blockdiag fields accurately
p=W/'outputs/independent_phase99_n63_rate.json'; d=json.load(open(p)); from decimal import Decimal,getcontext; getcontext().prec=80
R0=Decimal(d['R0_exact']); gamma=Decimal(d['gamma21']); pstar=Decimal(d['H63_fixed_pstar']) if 'H63_fixed_pstar' in d else Decimal(str(d['H63_fixed_pstar']))
# d key is H63_fixed_pstar? check
if 'H63_fixed_pstar' not in d:
 pstar=Decimal(str(d.get('H63_fixed_pstar',d.get('H63_fixed_pstar')))) if False else Decimal('0.52604754180084351532382738598965980407686699685761751725992123971346079495581361')
Rbd=Decimal('2.8392069630890404'); deltabd=R0-Rbd
d['blockdiag_ideal_Rmin']=str(Rbd); d['blockdiag_ideal_Rmin_over_63']=str(Rbd/63); d['blockdiag_total_delta']=str(deltabd); d['blockdiag_rate_at_pstar']=str((R0-deltabd*pstar)/63); d['blockdiag_required_p']=str((R0-Decimal(63)*gamma)/deltabd); d['blockdiag_note']='ideal simultaneous low R42 and R21 cosets; effective rate at p* still above gamma; required p .54064>p*';
json.dump(d,open(p,'w'),indent=1); print('fixed rate JSON',d['blockdiag_ideal_Rmin_over_63'],d['blockdiag_rate_at_pstar'],d['blockdiag_required_p'])
