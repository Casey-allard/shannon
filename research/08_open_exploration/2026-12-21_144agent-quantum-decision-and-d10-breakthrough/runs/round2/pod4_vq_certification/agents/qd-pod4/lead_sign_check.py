#!/usr/bin/env python3
"""Lead qd-pod4: independent sign check of exported VQ PSD rows and eigen evaluation at Round-1 SCS candidate."""
import json, os
import numpy as np, scipy.sparse as sp
ROOT='/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough'
M=os.path.join(ROOT,'runs/round2/pod1_quantum_upper_vq/model')
R1=os.path.join(ROOT,'runs/round1/pod1_quantum_upper/agents/qd-pod1/outputs')
def load(fn):
    z=np.load(os.path.join(M,fn)); sh=tuple(int(x) for x in z['shape'])
    cls=sp.csr_matrix if len(z['indptr'])==sh[0]+1 else sp.csc_matrix
    return cls((z['data'],z['indices'],z['indptr']),shape=sh)
Ar=load('VQ_full_Apsd_rowmajor.npz'); old=19496
V=np.load(os.path.join(M,'VQ_blocks_rowmajor.npz'))
Rstack=np.vstack([V[f'R{k}'].astype(np.float64) for k in range(10)])
vq=Ar[old:].toarray()
d_plus=np.max(np.abs(vq-Rstack)); d_minus=np.max(np.abs(vq+Rstack))
out={'vq_rows':vq.shape,'max_abs_diff_to_plus_Rstack':float(d_plus),'max_abs_diff_to_minus_Rstack':float(d_minus),
     'export_equals_plus_R':bool(d_plus==0.0),'export_equals_minus_R':bool(d_minus==0.0)}
# old A convention check: A_old row for M2_triv constant row 3444? b=1 there; slack=b-Ax should be diag of M2 matrix, positive.
# evaluate R_k x_old eigen spectra
rm=np.load(os.path.join(R1,'reduction_map.npz'))
Told=sp.csc_matrix((rm['T_data'],rm['T_indices'],rm['T_indptr']),shape=tuple(rm['T_shape']))
x=np.asarray(Told@np.load(os.path.join(R1,'scs_probe_x.npz'))['x']).ravel()
dims=[84,40,24,12,48,24,48,24,96,48]
off=0; eigs={}
for k,d in enumerate(dims):
    cnt=d*(d+1)//2
    v=Rstack[off:off+cnt]@x
    Mat=np.zeros((d,d)); rr=0
    for i in range(d):
        for j in range(i,d):
            val=v[rr]/np.sqrt(2.0) if i!=j else v[rr]
            Mat[i,j]=val; Mat[j,i]=val; rr+=1
    ev=np.linalg.eigvalsh(Mat); eigs[f'VQ_{k}']={'min':float(ev[0]),'max':float(ev[-1]),'trace':float(np.trace(Mat))}
    off+=cnt
out['old_scs_x_p']=float(x[0]); out['K_V_eigs_at_old_x']=eigs
out['min_eig_K_V']=min(v['min'] for v in eigs.values()); out['max_eig_K_V']=max(v['max'] for v in eigs.values())
out['exported_slack_min_eig_if_plus_R']=-out['max_eig_K_V']
out['note']='Export rows = +Rstack with b=0 => conic slack s=b-Ax=-R x=-svec(K_V(x)) has min eig -max_eig(K_V) at x_old = -2.6737; intended valid constraint K_V>=0 needs A=-Rstack.'
with open('lead_sign_check.json','w') as fh: json.dump(out,fh,indent=2)
print(json.dumps(out,indent=1)[:2500])
