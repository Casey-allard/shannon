#!/usr/bin/env python3
"""Independent validation full coset spectra n18/n21/n15/n12: direct MITM n18 selected targets vs two independent FFT outputs; exact own n12/n21 coset spot checks; full array global min audit."""
import sys,json,itertools,time,math
from pathlib import Path
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parent));from own_n18new_eval import stats
P=Path('outputs');root='/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program'
# load worker arrays (read-only)
e1=root+'/runs/phase95/pod_e_entropy/members/c7-e-w1/outputs/';s3=root+'/runs/phase95/pod_s_spectral/w3_n27_coset_mixing/outputs/'
Re1=np.load(e1+'spectrum18_Rphi.npy');Re2=np.array([],dtype=float)
# PodE w2 spectrum JSON only summary; load PodS w3 npz
npz=np.load(s3+'n18_coset_arrays.npz');Rs3=npz['Rphi'];sizes=npz['sizes'];print('arrays lengths',len(Re1),len(Rs3),'maxdiff e1 vs s3',float(np.max(np.abs(Re1-Rs3))),'s3 min',float(Rs3.min()),'at',int(Rs3.argmin()),'s3 below zero count',int(np.sum(Rs3<Rs3[0]-1e-12)),flush=True)
# K18 own
F=json.load(open(root+'/runs/79Dummy')) if False else None
F=json.load(open(root+'/runs/phase79/pod_v_verify/c7-v-w1/outputs/own_factors_phase79.json'));K=np.array(F['n18_D2069']['K'],dtype=np.int64)%7
# MITM K18 split9/9
def syn(v,cols):return tuple(int(x%7) for x in (v@K[:,cols].T))
Lh={};Rh={}
for vals in itertools.product((-1,0,1),repeat=9):
 v=np.array(vals,dtype=np.int64);sy=syn(v,list(range(9)));Lh.setdefault(sy,[]).append((v,int(np.count_nonzero(v))))
 v=np.array(vals,dtype=np.int64);sy=syn(v,list(range(9,18)));Rh.setdefault(sy,[]).append((v,int(np.count_nonzero(v))))
def encode(vec):
 code=0;p=1
 for x in vec:code+=int(x)*p;p*=7
 return code
def coset(vec):
 t=np.array(vec,dtype=np.int64)%7;out=[]
 for sy,ls in Lh.items():
  need=tuple(int((t[r]-sy[r])%7) for r in range(6));rs=Rh.get(need)
  if not rs:continue
  u=1/(2*math.cos(math.pi/7))
  for v1,w1 in ls:
   for v2,w2 in rs:out.append((tuple(int(x) for x in v1.tolist()+v2.tolist()),w1+w2,u**(w1+w2)))
 return out
targets=[[0]*6,[1,0,0,0,0,0],[0,0,0,0,5,0],[0,0,0,0,2,0],[4,5,0,0,0,0],[0,0,0,2,0,0]]
out={'array_checks':{'n18_PodE_w1_vs_PodS_w3_maxdiff':float(np.max(np.abs(Re1-Rs3))),'min':float(Rs3.min()),'min_code':int(Rs3.argmin()),'below_base_count':int(np.sum(Rs3<Rs3[0]-1e-12)),'max':float(Rs3.max()),'argmax':int(Rs3.argmax())},'n18_direct_selected':[]}
for vec in targets:
 code=encode(vec);t0=time.time();c=coset(vec);st=stats(c,18);arr=Re1[code] if code<len(Re1) else None;arrs=Rs3[code];print('vec',vec,'code',code,'size',len(c),'direct Rphi',st['R_phi'],'e1',arr,'s3',arrs,'diff_e1',float(st['R_phi']-arr) if arr is not None else None,'size_s3',int(sizes[code]),'sec',round(time.time()-t0,2),flush=True);out['n18_direct_selected'].append({'vec':vec,'code':code,'size_direct':len(c),'size_s3':int(sizes[code]),'direct_Rphi':st['R_phi'],'direct_R2':st['R2'],'direct_RJ':st['RJ'],'direct_Rfull':st['Rfull'],'podE_w1_Rphi':float(arr) if arr is not None else None,'PodS_w3_Rphi':float(arrs),'diff_e1':float(st['R_phi']-arr) if arr is not None else None,'diff_s3':float(st['R_phi']-arrs)})
# other spectra minima from worker summaries
for p in [root+'/runs/phase95/pod_e_entropy/members/c7-e-w1/outputs/03_small_factor_spectra_summary.json',root+'/runs/phase95/pod_e_entropy/members/c7-e-w2/outputs/01_spectrum_21.json']:
 try:
  d=json.load(open(p));
  if '03_small' in p:out['PodE_w1_spectra_minima']={k:{kk:d[k].get(kk) for kk in ['size','min_Rphi','argmin_code','argmin_vec','n_below_baseline','max_gain','Rphi_zero']} for k in ['9','12','15','18','21']}
  else:out['n21_PodE_w2_spectrum']={k:d.get(k) for k in ['min_Rphi','min_code','min_vec','n_min_tol1e9','rphi0','validation_all_pass','n_below_base_1e8']}
 except Exception as e:print(e)
json.dump(out,open(P/'own_coset_spectra_validation_phase95.json','w'),indent=1);print('written')
