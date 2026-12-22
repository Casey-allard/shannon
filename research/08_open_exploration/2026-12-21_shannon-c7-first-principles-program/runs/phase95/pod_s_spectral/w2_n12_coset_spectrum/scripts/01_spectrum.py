#!/usr/bin/env python3
r"""Phase95 full exact n12 D153 coset spectrum over all7^4=2401 syndromes."""
import itertools,json,math,sys,time,functools
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/'outputs'; OUT.mkdir(exist_ok=True)
root=Path('/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs')
sys.path.insert(0,str(root/'phase29/pod_s_spectral/w2_n12_shears/scripts')); import trie_lib as T
P=7; U1=T.U1; LN=T.LN
@functools.lru_cache(maxsize=None)
def phic(Cr): return T.phi(Cr)
def ev(D,w,n=12):
 w=np.asarray(w,float); w=w/w.sum(); ml=len(w); gid=np.zeros(ml,dtype=np.int64); EC=[];Eneg=[];Ephi=[]
 for i in range(n):
  pair=gid*7+D[:,i]; up,g=np.unique(pair,return_inverse=True); nold=int(gid.max())+1 if ml else 0; mp=np.bincount(gid,weights=w,minlength=nold); mq=np.bincount(g,weights=w,minlength=len(up)); op=up//7; grp=(mq/np.maximum(mp[op],1e-300))**2; C=np.clip(np.bincount(op,weights=grp,minlength=nold),1/7,1); EC.append(float(np.sum(mp*C))); Eneg.append(float(np.sum(mp*(-np.log(C))))); ph=np.array([phic(round(float(c),11)) for c in C]); Ephi.append(float(np.sum(mp*ph))); gid=g
 target=float(np.sum(w*np.sum(D!=0,axis=1))*LN); return {'D':ml,'R2':float(np.sum(Eneg)-target),'Rphi':float(np.sum(Ephi)-target),'RJ':-float(np.sum(np.log(EC)))-target,'Rfull':-math.log(float(np.sum(w*w)))-target,'Ea':target/LN,'target':target,'Cfull':float(np.sum(w*w)),'EC':EC}
d=json.load(open(root/'phase91/pod_s_spectral/w1_factor_audit/outputs/01_factor_audit.json')); K12=np.array(d['n12current_D153']['K_rows'],dtype=np.int64); print('K12 rows',K12.tolist(),flush=True)
t0=time.time(); T12=np.array(list(itertools.product([0,1,6],repeat=12)),dtype=np.int8); wt=np.sum(T12!=0,axis=1).astype(np.int16)
S=(T12.astype(np.int16)@K12.T.astype(np.int16))%7; key=S[:,0].astype(np.int64)+7*S[:,1]+49*S[:,2]+343*S[:,3]
hist=np.bincount(key*13+wt,minlength=2401*13).reshape(2401,13).astype(np.int64)
order=np.argsort(key,kind='stable'); counts=np.bincount(key,minlength=2401); starts=np.zeros(2401,dtype=np.int64); starts[1:]=np.cumsum(counts)[:-1]
print('table built sec',round(time.time()-t0,2),'counts sum',counts.sum(),'hist sum',hist.sum(),flush=True)
R=np.zeros(2401); sizes=counts.copy(); ECs=[]; t0e=time.time()
for s in range(2401):
 rows=T12[order[starts[s]:starts[s]+counts[s]]]; w=U1**np.sum(rows!=0,axis=1); rr=ev(rows,w,12); R[s]=rr['Rphi']
 if s==0: base_s0=rr; print('s=0 size',len(rows),'Rphi',rr['Rphi'],'R2',rr['R2'],'RJ',rr['RJ'],'sec',round(time.time()-t0e,2),flush=True)
 if s%200==0: print('coset',s,'sec',round(time.time()-t0e,1),flush=True)
print('spectrum done',round(time.time()-t0e,2),'min',R.min(),'max',R.max(),flush=True)
# encode/decode t digits
def dec(code):
 t=code; ds=[]
 for _ in range(4): ds.append(t%7); t//=7
 return ds
def enc(t): return int(t[0]+7*t[1]+49*t[2]+343*t[3])
# baseline t=0 exact verification against direct D12
base_direct=ev(T12[np.all((T12@K12.T)%7==0,axis=1)],U1**np.sum(T12[np.all((T12@K12.T)%7==0,axis=1)]!=0,axis=1),12)
# sign symmetry pairs
sig_eq=0; sig_diffmax=0
for s in range(2401):
 t=dec(s); tn=[(-x)%7 for x in t]; sn=enc(tn); dd=abs(R[s]-R[sn]); sig_eq+= (dd<1e-11); sig_diffmax=max(sig_diffmax,dd)
# histogram signatures multiplicity
pat_keys={}
for s in range(2401):
 pat=tuple(int(x) for x in hist[s]); pat_keys.setdefault(pat,[]).append(s)
# Rphi value classes rounded 1e-9
val_classes={}
for s in range(2401): val_classes.setdefault(round(float(R[s]),10),[]).append(s)
bester=sorted(range(2401),key=lambda s:R[s]); worst=sorted(range(2401),key=lambda s:-R[s])
def rec(s): return {'tcode':int(s),'t_digits':dec(s),'size':int(counts[s]),'Rphi_coset':float(R[s]),'weight_hist':[int(x) for x in hist[s]]}
out={'K12_rows':K12.tolist(),'baseline_t0':{'size':int(counts[0]),'Rphi':float(R[0]),'weight_hist':[int(x) for x in hist[0]],'direct_D_Rphi':float(base_direct['Rphi']),'direct_D_R2':float(base_direct['R2']),'direct_D_RJ':float(base_direct['RJ']),'direct_D_size':int(base_direct['D'])},'total_cosets':2401,'total_ternary_rows':int(counts.sum()),'size_min':int(counts.min()),'size_max':int(counts.max()),'size_sum':int(counts.sum()),'Rphi_min':float(R.min()),'Rphi_max':float(R.max()),'Rphi_mean_unweighted':float(R.mean()),'Rphi_std_unweighted':float(R.std()),'sign_symmetry_pairs_equal':int(sig_eq),'sign_symmetry_maxdiff':float(sig_diffmax),'hist_signature_count':len(pat_keys),'weight_pattern_signatures_top':[{'multiplicity':len(v),'hist':[int(x) for x in k],'example_t':dec(v[0])} for k,v in sorted(pat_keys.items(),key=lambda kv:-len(kv[1]))[:20]],'Rphi_value_classes_count':len(val_classes),'Rphi_value_class_multiplicities_top':[{'multiplicity':len(v),'Rphi_rounded':k,'example_t':dec(v[0])} for k,v in sorted(val_classes.items(),key=lambda kv:-len(kv[1]))[:20]],'best20':[rec(s) for s in bester[:20]],'worst20':[rec(s) for s in worst[:20]],'spectrum':[ {'tcode':int(s),'t_digits':dec(s),'size':int(counts[s]),'Rphi_coset':float(R[s]),'weight_hist':[int(x) for x in hist[s]]} for s in range(2401)],'seconds':round(time.time()-t0,1)}
json.dump(out,open(OUT/'01_n12_coset_spectrum.json','w'),indent=2); print('saved sec',out['seconds'],'min',out['Rphi_min'],'max',out['Rphi_max'],'hist_sigs',len(pat_keys),'val_classes',len(val_classes),'sign_equal',sig_eq,flush=True)
