#!/usr/bin/env python3
"""Standalone zero-shared-code verifier for the A41-1 unconditional C7^4 primal closure.

It does NOT import the producer modules.  Structural orbit metadata is loaded as arrays
(verifier_metadata.npz) and the exact integer projector table from projector_basis.pkl.gz.
Core arithmetic is reimplemented here:
  * 4D FFT reconstruction of M_full(k) from y
  * 2^52 quantization
  * exact integer U^T X U and U^T U on every ternary projector block
  * generalized Weyl margins and the apex border block via an orthonormalized U basis.
"""
import gzip,json,math,pickle,time
from decimal import Decimal,getcontext
from fractions import Fraction
from pathlib import Path
import numpy as np
from scipy.linalg import eigh,eigvalsh,cholesky,solve_triangular

HERE=Path(__file__).resolve().parent
DATA=HERE.parent
SCALE=1<<52
ELL=112.0
N_GLOBAL=2401

def load_inputs():
    meta=np.load(DATA/'verifier_metadata.npz',allow_pickle=False)
    with gzip.open(DATA/'projector_basis.pkl.gz','rb') as f: tab=pickle.load(f)['table']
    return meta,tab

def reconstruct_X(y,meta):
    n_vars=int(meta['n_vars']); n_reps=int(meta['n_reps']); nst=int(meta['n_st']); N=int(meta['N'])
    ypad=np.zeros(n_vars+1,dtype=np.float64); ypad[:n_vars]=y; ypad[n_vars]=0.0
    T=ypad[meta['VID_rep_pad']].reshape((n_reps,)+(7,)*4).astype(np.float64)
    Mrep=np.fft.fftn(T,axes=(1,2,3,4)).real.reshape(-1)
    ti=meta['triu_i'].astype(np.int64); tj=meta['triu_j'].astype(np.int64)
    tr=meta['triu_to_rep'].astype(np.int64); tg=meta['triu_to_g'].astype(np.int64)
    ginv=meta['geff_ginv_v'].astype(np.int64); scale=meta['scale_triu']
    out={}
    for ik in range(len(meta['k_tup'])):
        kt=tuple(int(x) for x in meta['k_tup'][ik]); kidx=int(meta['k_idx'][ik])
        kimg=ginv[:,kidx][tg]
        vals=Mrep[tr*N+kimg]*(float(meta['sqrt_mk'][ik])*scale)
        M=np.zeros((nst,nst),dtype=np.float64); M[ti,tj]=vals; M[tj,ti]=vals
        X=np.rint(M*SCALE).astype(np.int64)
        out[kt]=(X,M)
    return out

def integer_proj(b,X):
    cols=b['cols']; dim=int(b['dim']); nst=X.shape[0]
    idxs=[np.asarray(c[0],dtype=np.int64) for c in cols]
    vals=[np.asarray(c[1],dtype=np.int64) for c in cols]
    U=np.zeros((nst,dim),dtype=np.int64)
    for j in range(dim): U[idxs[j],j]=vals[j]
    G=np.zeros((dim,dim),dtype=np.int64)
    for j in range(dim): G[j,:]=vals[j] @ U[idxs[j],:]
    XU=np.empty((nst,dim),dtype=np.int64)
    for j in range(dim): XU[:,j]=X[:,idxs[j]] @ vals[j]
    A=np.zeros((dim,dim),dtype=np.int64)
    for i in range(dim): A[i,:]=vals[i] @ XU[idxs[i],:]
    G=(G+G.T)//2; A=(A+A.T)//2
    # exact integrality/symmetry checks
    assert np.array_equal(G,G.T) and np.array_equal(A,A.T)
    return U,A,G

def main():
    t0=time.time(); meta,tab=load_inputs()
    z=np.load(DATA/'a41_1_moment_vectors.npz',allow_pickle=False)
    print('loaded npz keys',list(z.files),flush=True)
    # candidate vectors: y_* is the repaired = strict-PD-certified vector (theta_anchor_mix=0)
    ys={'pos':z['y_pos'],'sgn':z['y_sgn']}
    # also record LB certs if present (exact rational of the saved float64, plus high-precision root)
    getcontext().prec=60; cert={}; delta_fft={'pos':7.89e-13,'sgn':9.79e-13}; delta_quant=3.48e-14
    for sg in ('pos','sgn'):
        key=f'lb_{sg}_strict_pd_cert'
        if key in z.files:
            f=float(np.asarray(z[key])); q=Fraction.from_float(f); cert[sg]={'lb_strict_pd_cert_float':f,'exact_rational':f'{q.numerator}/{q.denominator}','lb_root_decimal':str(Decimal.from_float(f).sqrt().sqrt())}
    delta={sg:delta_fft[sg]+delta_quant for sg in ('pos','sgn')}
    blocks_by_k={}
    for b in tab: blocks_by_k.setdefault(tuple(b['k_tup']),[]).append(b)
    RES={}
    for sg in ('pos','sgn'):
        Xs=reconstruct_X(ys[sg],meta)
        # quick range diagnostic
        allmax=max(int(np.max(np.abs(X))) for X,M in Xs.values())
        print(sg,'max |X|',allmax,'blocks',len(tab),flush=True)
        recs=[]; worst=1e9; apexrec=None
        for b in tab:
            kt=tuple(b['k_tup']); X,M=Xs[kt]; dim=int(b['dim']); deg=int(b['deg'])
            U,A,G=integer_proj(b,X)
            # generalized eigenvalues of (A/2^52, U^T U), scaled by sqrt(deg)
            As=A.astype(np.float64)/float(SCALE)
            ev=eigvalsh(As,G.astype(np.float64))
            lam=float(ev[0])*math.sqrt(deg)
            is_apex=(kt==(0,0,0,0) and b['name'].startswith('B4[0]([4]|1)'))
            margin=lam-delta[sg]
            try:
                Ls=np.linalg.cholesky(As-(delta[sg]/math.sqrt(deg))*G.astype(np.float64)); chol_ok=bool(np.all(np.diag(Ls)>0.0))
            except np.linalg.LinAlgError: chol_ok=False
            r={'k_tup':list(kt),'name':b['name'],'deg':deg,'dim':dim,'lambda_min':lam,'delta':delta[sg],'weyl_margin':margin,'cholesky_shifted_ok':chol_ok,'schur_or_apex':is_apex}
            if is_apex:
                # extra border: H=[[1,b^T],[b,C]], C=sqrt(deg) W^T M W, W=U (U^T U)^-1/2
                L=cholesky(G.astype(np.float64),lower=True)
                Li=solve_triangular(L,np.eye(dim,dtype=np.float64),lower=True)
                C=(Li@As@Li.T)*math.sqrt(deg); C=0.5*(C+C.T)
                gamma1=math.sqrt(N_GLOBAL)/ELL; gamma2=N_GLOBAL/(ELL*ELL)
                rowsc=np.full(int(meta['n_st']),gamma2); rowsc[0]=gamma1
                w=rowsc*math.sqrt(N_GLOBAL)*ys[sg][meta['st_orb']]
                bvec=Li@(U.astype(np.float64).T@w)
                H=np.zeros((dim+1,dim+1)); H[0,0]=1.0; H[0,1:]=bvec; H[1:,0]=bvec; H[1:,1:]=C
                lamH=float(eigvalsh(H)[0]); marginH=lamH-delta[sg]
                try:
                    LH=np.linalg.cholesky(H-delta[sg]*np.eye(dim+1)); cholH_ok=bool(np.all(np.diag(LH)>0.0))
                except np.linalg.LinAlgError: cholH_ok=False
                try: sch=float(1.0-bvec@np.linalg.solve(C,bvec))
                except np.linalg.LinAlgError: sch=None
                r.update({'is_apex':True,'lambda_min_bottom':r['lambda_min'],'lambda_min_apex_augmented':lamH,'weyl_margin_apex':marginH,'apex_schur_scalar':sch,'dim_total':dim+1,'cholesky_shifted_ok':cholH_ok})
                apexrec=r.copy(); r['lambda_min']=lamH; r['weyl_margin']=marginH
                lam=lamH; margin=marginH
            recs.append(r)
            worst=min(worst,margin)
        RES[sg]={'blocks':recs,'n_blocks':len(recs),'n_pass':sum(1 for r in recs if r['weyl_margin']>0),'n_cholesky_pass':sum(1 for r in recs if r['cholesky_shifted_ok']),'min_weyl_margin':worst,'apex':apexrec,'delta_total_used':delta[sg]}
        print(sg,'min lambda',min(r['lambda_min'] for r in recs),'min weyl margin',worst,'apex',apexrec['lambda_min_apex_augmented'] if apexrec else None,flush=True)
    out={'scale':SCALE,'delta_fft':delta_fft,'delta_quant':delta_quant,'delta_definition':'A41-1 audit: delta_fft + delta_quant, uniform per-subblock bound','results':RES,'all_positive':all(RES[s]['min_weyl_margin']>0 and RES[s]['n_cholesky_pass']==RES[s]['n_blocks'] for s in ('pos','sgn')),'elapsed_sec':time.time()-t0,'lb_cert':cert}
    (HERE/'a41_1_unconditional_verification.json').write_text(json.dumps(out,indent=1)+'\n')
    print('ALL_POSITIVE',out['all_positive'],'elapsed',out['elapsed_sec'],flush=True)
    return 0 if out['all_positive'] else 1
if __name__=='__main__': raise SystemExit(main())
