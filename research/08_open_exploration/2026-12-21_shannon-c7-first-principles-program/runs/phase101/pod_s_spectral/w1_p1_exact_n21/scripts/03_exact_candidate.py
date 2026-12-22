import json,os,sys,math
from decimal import Decimal,getcontext
import numpy as np
HERE=os.path.dirname(os.path.abspath(__file__)); OUT=os.path.join(os.path.dirname(HERE),'outputs'); root='/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs'
sys.path.insert(0,os.path.join(root,'phase95/pod_e_entropy/members/c7-e-w1/scripts')); import lib94_copy as L
getcontext().prec=180; u,ln,pi=L.dec_consts(180)
z=np.load(os.path.join(root,'phase96/pod_e_entropy/members/c7-e-w2/work/D_21.npz')); D=z['D']; wt=z['wt'].astype(int); hist=np.bincount(wt,minlength=22); uw=[u**w for w in range(22)]; Z=sum((Decimal(int(c))*uw[w] for w,c in enumerate(hist) if c),Decimal(0)); sel=D[:,10]!=0; num=sum((Decimal(int(c))*uw[w] for w,c in enumerate(np.bincount(wt[sel],minlength=22)) if c),Decimal(0)); P1=num/Z
ct=json.load(open(os.path.join(root,'phase95/pod_e_entropy/members/c7-e-w1/outputs/06_decimal_candidates.json')))['coset_tokens']; R0=Decimal(ct['n21_0']['R_phi']); Rmin=Decimal(ct['n21_t']['R_phi']); delta=R0-Rmin; cost=R0-delta*P1; pstar=Decimal('0.5260475418008436'); Effstar=R0-delta*pstar
print('exact P1 str',str(P1)[:100]); print('pstar-P1',str(pstar-P1)[:50]); print('exact cost coordinate',str(cost)[:80]); print('Effstar',str(Effstar)[:80]); print('cost-Effstar',str(cost-Effstar)[:50])
out={'coordinate_j10':{'P1_exact':str(P1),'P1_float':float(P1),'Z_exact':str(Z),'cost_exact':str(cost),'Effstar_exact':str(Effstar),'cost_minus_Effstar':str(cost-Effstar),'pstar_minus_P1':str(pstar-P1)},'R0_token':ct['n21_0']['R_phi'],'Rmin_token':ct['n21_t']['R_phi'],'pstar':str(pstar)}
json.dump(out,open(os.path.join(OUT,'03_exact_candidate.json'),'w'),indent=1); print('saved')
