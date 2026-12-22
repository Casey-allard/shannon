#!/usr/bin/env python3
r"""Phase43 P5 LP via highspy direct model: try solver strategies; evaluate vertices with
pn_lib fixed (safe digits_n copy)."""
import json,math,sys,time
from pathlib import Path
import numpy as np
import highspy
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/'outputs'; OUT.mkdir(exist_ok=True)
root=Path('/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase43')
p42=Path('/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase42/pod_s_spectral/w1_P4P5_setup/scripts')
sys.path.insert(0,str(p42)); import pn_lib as L
_orig_digits=L.digits_n
def safe_digits(idx,n):
    return _orig_digits(np.array(idx,dtype=int,copy=True),n)
L.digits_n=safe_digits
P=7; TH=L.TH; U1=L.U1; n=5
A=L.build_A(n); AC=A.tocsc(); b=(TH**(-n))*np.ones(A.shape[0]); N=A.shape[1]; m=A.shape[0]
print('A',A.shape,'nnz',A.nnz,flush=True)
# validate known line
p0=L.hitting_line_p([1,2,3,0,0]); r0=L.eval_pn(p0,n); print('known line',r0['R2'],r0['R_phi'],'support',r0['support'],flush=True)
out={'setup':{'A_shape':list(A.shape),'nnz':int(A.nnz),'b_value':float(TH**(-n))},'known_line':{k:r0[k] for k in ['support','R2','R_phi','R_J','R_full']},'attempts':[],'vertices':[]}
def make_model(cvec):
    h=highspy.Highs(); h.setOptionValue('output_flag',False)
    lp=highspy.HighsLp(); lp.num_col_=N; lp.num_row_=m
    lp.col_cost_=np.asarray(cvec,dtype=float); lp.col_lower_=np.zeros(N); lp.col_upper_=np.full(N,highspy.kHighsInf)
    lp.row_lower_=b; lp.row_upper_=b
    lp.a_matrix_.format_=highspy.MatrixFormat.kColwise
    lp.a_matrix_.start_=AC.indptr.astype(np.int32); lp.a_matrix_.index_=AC.indices.astype(np.int32); lp.a_matrix_.value_=AC.data
    lp.a_matrix_.num_col_=N; lp.a_matrix_.num_row_=m
    h.passModel(lp); return h
rng=np.random.default_rng(20261243)
# strategies list: (label, options dict, objective kind)
strategies=[
 ('default_dual_t60',{'presolve':'on','time_limit':45.0},'gaussian'),
 ('ipm_presolve_on_t60',{'presolve':'on','solver':'ipm','time_limit':45.0},'gaussian'),
 ('simplex_dual_presolve_off_t45',{'presolve':'off','time_limit':45.0},'gaussian'),
 ('ipm_presolve_off_t45',{'presolve':'off','solver':'ipm','time_limit':45.0},'gaussian'),
]
t00=time.time()
for label,opts,kind in strategies:
    if time.time()-t00>150: print('global time budget reached',flush=True); break
    c=rng.standard_normal(N); cnorm=c/np.linalg.norm(c)
    ts=time.time()
    try:
        h=make_model(cnorm)
        for k,v in opts.items(): h.setOptionValue(k,v)
        h.run(); status=h.getModelStatus(); sol=h.getSolution(); p=np.array(sol.col_value,dtype=float); pn=float(np.max(np.abs(A@p-b))) if p.size else None
        dt=round(time.time()-ts,2)
        info=h.getInfo(); nit=info.simplex_iteration_count; ipm_it=info.ipm_iteration_count
        succ=(status==highspy.HighsModelStatus.kOptimal)
        rec={'label':label,'options':opts,'kind':kind,'model_status':str(status),'success':bool(succ),'seconds':dt,'nit_simplex':int(nit),'nit_ipm':int(ipm_it),'A_resid':pn}
        print('ATTEMPT',label,'status',status,'succ',succ,'sec',dt,'nit',nit,ipm_it,flush=True)
        if p.size and np.max(np.abs(p))>0:
            pp=np.maximum(p,0.0); supp=pp>1e-11; rec.update({'sum':float(pp.sum()),'minp':float(pp.min()),'maxp':float(pp.max()),'support_count':int(supp.sum())})
            if succ and rec['A_resid']<1e-7:
                rr=L.eval_pn(pp,n); rec.update({'R2':rr['R2'],'R_phi':rr['R_phi'],'R_J':rr['R_J'],'R_full':rr['R_full'],'E_a':rr['E_a'],'target':rr['target'],'support_indices':[int(i) for i in np.where(supp)[0][:300]]})
                np.save(OUT/f'p5_vertex_{len(out["vertices"])}.npy',pp); out['vertices'].append({'label':label,'s':rec.get('support_count'),'R2':rr['R2'],'R_phi':rr['R_phi'],'R_J':rr['R_J'],'R_full':rr['R_full'],'A_resid':pn,'options':opts,'seconds':dt})
                print(' VERTEX EVAL R2',rr['R2'],'Rphi',rr['R_phi'],'support',rec['support_count'],'sum',pp.sum(),'res',pn,flush=True)
        out['attempts'].append(rec)
    except Exception as e:
        rec={'label':label,'options':opts,'error':repr(e),'seconds':round(time.time()-ts,2)}; print('ATTEMPT ERR',label,repr(e),flush=True); out['attempts'].append(rec)
    json.dump(out,open(OUT/'01_highspy_P5.json','w'),indent=2)
json.dump(out,open(OUT/'01_highspy_P5.json','w'),indent=2); print('DONE',flush=True)
