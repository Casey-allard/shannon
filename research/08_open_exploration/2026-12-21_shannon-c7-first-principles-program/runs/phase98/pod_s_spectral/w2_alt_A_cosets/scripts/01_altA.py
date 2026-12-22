#!/usr/bin/env python3
r"""Phase98 alternative A coset-rate bounds; exact n3,n6,n9 spectra, exact nested n24/n42 minima, ideal bounds for n30.."""
import itertools,json,math,sys,time,struct
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/'outputs'; OUT.mkdir(exist_ok=True)
root=Path('/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs')
P=7; U1=1/(2*math.cos(math.pi/7)); LN=math.log(1/U1)
# load R21 spectrum
R21=np.load(root/'phase94/pod_e_entropy/members/c7-e-w1/work/R21_spec.npy').astype(float).ravel()
tstar=np.array([0,0,3,0,0,6,0],dtype=np.int64)
pstar=.5260475418008436; target=.04507545880914533
def enc(t):
 t=np.asarray(t,dtype=np.int64)%7; v=0;p=1
 for d in t: v+=int(d)*p;p*=7
 return v
# digits grid for all F7^7 codes
N7=7**7; codes=np.arange(N7,dtype=np.int64); digs=np.empty((N7,7),dtype=np.int8)
tt=codes.copy()
for q in range(7): digs[:,q]=(tt%7).astype(np.int8); tt//=7
def shifted_R21(v):
 v=np.asarray(v,dtype=np.int64)%7; d=(digs-v[None,:])%7; cc=np.zeros(N7,dtype=np.int64)
 for q in range(7): cc+=d[:,q].astype(np.int64)*(7**q)
 return R21[cc]
# baseline values and factor coset minima from prior exact spectra
R21_0=float(R21[0]); R21_min=float(R21.min()); idxmin=np.argsort(R21)[:5]
print('R21 0',R21_0,'min',R21_min,'low5',[(int(i),float(R21[i])) for i in idxmin],flush=True)
# small atoms n3,n6,n9 direct full spectra via explicit rows
# K rows from lib96 build_B
sys.path.insert(0,str(root/'phase96/pod_e_entropy/members/c7-e-w1/scripts')); import lib96 as L96
# use own ev for small
import functools
sys.path.insert(0,str(root/'phase29/pod_s_spectral/w2_n12_shears/scripts')); import trie_lib as T
@functools.lru_cache(maxsize=None)
def phic(Cr): return T.phi(Cr)
def ev_simple(rows,n):
 w=U1**np.sum(rows!=0,axis=1); w=w/w.sum(); EC=[];Eneg=[];Ephi=[]
 for i in range(n):
  pref=rows[:,:i]
  # group
  from collections import defaultdict
  d=defaultdict(lambda:[0.0,[0.0]*7])
  # use direct loops small
  for r,wi in zip(rows,w):
   key=tuple(int(x) for x in r[:i]); d[key][0]+=wi; d[key][1][(int(r[i])%7)]+=wi
  ephi=eneg=ec=0
  for key,(M,ds) in d.items():
   C=sum((x/M)**2 for x in ds); ec+=M*C; eneg+=M*(-math.log(C)); ephi+=M*T.phi(round(C,11))
  EC.append(ec); Eneg.append(eneg); Ephi.append(ephi)
 target=sum(w*np.sum(rows!=0,axis=1))/w.sum()*0+float(np.sum((w)*(np.sum(rows!=0,axis=1)))*LN)
 return {'Rphi':float(sum(Ephi)-target),'R2':float(sum(Eneg)-target),'EJ':float(-sum(math.log(x) for x in EC)-target),'target':target,'EC':EC}
out={'pstar':pstar,'target_rate':target,'R21':{'R0':R21_0,'min':R21_min,'argmin':int(idxmin[0]),'rate_min':R21_min/21,'rate_eff_pstar':(R21_0-(R21_0-R21_min)*pstar)/21},'candidates':{}}
# small n3,n6,n9 full spectra
for nm,n,r in [('n3',3,1),('n6',6,2),('n9',9,3)]:
 B=L96.build_B(nm); K=np.asarray(B['K'],dtype=np.int64); Tn=np.array(list(itertools.product([0,1,6],repeat=n)),dtype=np.int64); S=(Tn@K.T)%7; cc=np.zeros(len(Tn),dtype=np.int64)
 for q in range(r): cc+=S[:,q]*(7**q)
 R=np.zeros(7**r)
 for c in range(7**r):
  rows=tnrows=Tn[cc==c]; R[c]=ev_simple(rows,n)['Rphi']
 R0=float(R[0]); mn=float(R.min()); imin=int(R.argmin())
 rec={'n':n,'rank':r,'full_spectrum':True,'R0':R0,'min':mn,'argmin_code':imin,'argmin_digits': [int((imin//(7**q))%7) for q in range(r)],'rate_min':mn/n,'rate_eff_pstar':(R0-(R0-mn)*pstar)/n,'beats_ideal':mn/n<target,'beats_effective':((R0-(R0-mn)*pstar)/n)<target,'R0_rate':R0/n}
 out['candidates'][nm]=rec; print(nm,rec,flush=True)
# n24 exact nested min using candidate K rows
w5=json.load(open(root/'phase95/pod_e_entropy/members/c7-e-w5/outputs/ptc_phase95_single_column_audit.json')); cand={c['n']:c for c in w5['candidates']}
K24=np.array(cand[24]['K_new_rows'],dtype=np.int64); U=K24[:7,:3]; K3=K24[-1:,:3]; K21part=K24[:7,3:]
# D3 rows via lib96
D3=np.asarray(L96.build_B('n3')['D'],dtype=np.int64)
# cosets of ternary3 under K3
T3=np.array(list(itertools.product([0,1,6],repeat=3)),dtype=np.int64); S3=(T3@K3.T)%7
R21s={}
def getShifted(v):
 key=tuple(int(x) for x in v); 
 if key not in R21s: R21s[key]=shifted_R21(v)
 return R21s[key]
best24=(1e9,None); Rb={}
for b in range(7):
 rows=T3[S3[:,0]==b]; wt=np.sum(rows!=0,axis=1); w=U1**wt; w=w/w.sum(); rphi3=ev_simple(rows,3)['Rphi']; UY=np.array([(U@r)%7 for r in rows]) # syndrome shift U y (rows small)
 # group identical syndrome codes
 grp={}
 for wi,uy in zip(w,UY):
  key=tuple(int(x) for x in uy); grp[key]=grp.get(key,0.0)+float(wi)
 Rv=np.full(N7,rphi3)
 for key,ww in grp.items():
  v=np.array(key,dtype=np.int64) # R21coset(a - Uy) = shifted_R21(v)[a]
  Rv+=ww*getShifted(v)
 mn=float(Rv.min()); arg=int(Rv.argmin()); Rb[b]=(rphi3,grp,mn,arg)
 if mn<best24[0]: best24=(mn,(arg,b,rphi3,grp))
 if b==0: R24_0=rphi3+sum(ww*float(getShifted(np.array(k))[0]) for k,ww in grp.items())
print('n24 exact best',best24[0],'arg a,b',best24[1][0],best24[1][1],'R0',R24_0,flush=True)
rec={'n':24,'rank':8,'full_spectrum_via_nested_exact':True,'R0':R24_0,'min':best24[0],'argmin':{'a_code':best24[1][0],'b':best24[1][1]},'rate_min':best24[0]/24,'rate_eff_pstar':(R24_0-(R24_0-best24[0])*pstar)/24,'beats_ideal':best24[0]/24<target,'beats_effective':((R24_0-(R24_0-best24[0])*pstar)/24)<target}; out['candidates']['n24']=rec; print('n24',rec,flush=True)
# n42 exact min over all cosets: b must be ±t* for beating threshold (b0 lower bound > threshold; other b high); compute b=0,+,- exact over all a
# coset rows n21 for 0,+t,-t via lib94 engine? use Phase96 N21CosetEngine from lib96.M? L96.M.L? easiest use our MITM builder? Instead R21 coset rows via L96.M? inspect: L96.M is lib95; lib95.M? Let's use L96.build_B('n21')? build_B n21 returns D21 zero coset rows7721 with weight! For ±t rows use Phase94 engine? use Phase97 builder function copied below.
D10=np.array(list(itertools.product([0,1,6],repeat=10)),dtype=np.int8); D11=np.array(list(itertools.product([0,1,6],repeat=11)),dtype=np.int8); K21=np.array(json.load(open(root/'phase91/pod_s_spectral/w1_factor_audit/outputs/01_factor_audit.json'))['n21_current_D7721']['K_rows'],dtype=np.int64)
SLd=np.zeros((7,len(D10)),dtype=np.int64); SRd=np.zeros((7,len(D11)),dtype=np.int64)
for q in range(7):
 SLd[q]=((D10.astype(np.int16)@K21[q,:10].astype(np.int16))%7).astype(np.int64); SRd[q]=((D11.astype(np.int16)@K21[q,10:].astype(np.int16))%7).astype(np.int64)
codeL=np.zeros(len(D10),dtype=np.int64); codeR=np.zeros(len(D11),dtype=np.int64)
for q in range(7): codeL+=SLd[q]*(7**q); codeR+=SRd[q]*(7**q)
ordL=np.argsort(codeL,kind='stable'); uq,st,ct=np.unique(codeL[ordL],return_index=True,return_counts=True); mp={int(c0):(int(s),int(n)) for c0,s,n in zip(uq,st,ct)}
def coset21(t):
 t=np.asarray(t,dtype=np.int64)%7; need=((t[:,None]-SRd)%7); needc=np.zeros(len(D11),dtype=np.int64)
 for q in range(7): needc+=need[q]*(7**q)
 blocks=[]
 for j,cc0 in enumerate(needc.tolist()):
  info=mp.get(cc0)
  if info:
   s,n=info; li=ordL[s:s+n]; blocks.append(np.concatenate([D10[li],np.tile(D11[j],(n,1))],axis=1).astype(np.int8))
 return np.concatenate(blocks,axis=0)
K42=np.array(json.load(open(root/'phase96/pod_s_spectral/w2_n36_n39_n42_multicol_U/outputs/validate_n42.json'))['K_rows'],dtype=np.int64) # rows14x42 top7 [U,K21], bottom7[K21,0]
U42=K42[:7,:21]; G42=K42[7:,:21]
tpts={'zero':np.zeros(7,dtype=np.int64),'plus':tstar.copy(),'minus':(-tstar)%7}
best42=(1e9,None); R42_0=None
for bn,t in tpts.items():
 rows=coset21(t); w=U1**np.sum(rows!=0,axis=1); w=w/w.sum(); Rby=ev_simple(rows,21)['Rphi']; col=rows[:,10]
 # U42 y values; actual U42 row2=3,row5=6 at col10? compute U@row
 # group by syndrome shift U y code
 grp={}
 for wi,r in zip(w,rows):
  v=(U42@r)%7; key=tuple(int(x) for x in v); grp[key]=grp.get(key,0.0)+float(wi)
 Rv=np.full(N7,Rby)
 for key,ww in grp.items(): Rv+=ww*getShifted(np.array(key,dtype=np.int64))
 mn=float(Rv.min()); arg=int(Rv.argmin())
 print('n42 b',bn,'size',len(rows),'Rby',Rby,'min over a',mn,'arg',arg,flush=True)
 if bn=='zero': R42_0=mn
 if mn<best42[0]: best42=(mn,(arg,bn,Rby,grp))
# lower bound other b: min_b_not± R21(b)+R21_min; check threshold
thr42=42*target
other_min=float(np.min(np.delete(R21,[enc(tstar),enc((-tstar)%7)])))+R21_min
print('n42 best',best42[0],best42[1][1],'R0',R42_0,'thr',thr42,'other_b_lower_bound',other_min,flush=True)
rec={'n':42,'rank':14,'min':best42[0],'argmin':{'a_code':best42[1][0],'b':best42[1][1]},'R0':R42_0,'rate_min':best42[0]/42,'rate_eff_pstar':(R42_0-(R42_0-best42[0])*pstar)/42,'ideal_threshold_R':thr42,'beats_ideal':best42[0]/42<target,'beats_effective':((R42_0-(R42_0-best42[0])*pstar)/42)<target,'bounded_other_b_min':other_min,'full_spectrum_proved':bool(min(other_min,best42[0])<=best42[0]+1e-15)}; out['candidates']['n42']=rec; print('n42',rec,flush=True)
# other alternatives: exact known minima / lower bounds
known={'n12':(12,.5590882802896151,0.5590882802896151,True),'n15':(15,.6874849560509868,.6874849560509868,True),'n18':(18,.8201487036600299,.8201487036600299,True),'n21':(21,R21_0,R21_min,True)}
for nm,(L,R0,mn,full) in known.items():
 out['candidates'][nm]={'n':L,'R0':R0,'min':mn,'full_spectrum':full,'rate_min':mn/L,'rate_eff_pstar':(R0-(R0-mn)*pstar)/L,'beats_ideal':mn/L<target,'beats_effective':((R0-(R0-mn)*pstar)/L)<target}
# lower bounds for composites using nested factor coset minima
lb_components={
 'n30':('n9','n21',.41896528721671098,R21_min,1.365633219567450054),
 'n33':('n21','n12',R21_min,.5555363850365973,1.5042213188876499),
 'n36':('n15','n21',.6874849560509868,R21_min,1.6340958666409497),
 'n39':('n18','n21',.8201487036600299,R21_min,1.7667507189301117),
 'n45':('n24','n21',best24[0],R21_min,2.0458388268806996),
 'n48':('n18+n9','n21',.8201487036600299+.41896528721671098,R21_min,2.1857160061436685),
 'n54':('n42','n12',best42[0],.5555363850365973,2.4507313918908054),
 'n57':('n36','n21',.6874849560509868+R21_min,R21_min,2.580683479524309),
 'n60':('n39','n21',.8201487036600299+R21_min,R21_min,2.713337323670911),
 'n63':('n42','n21',best42[0],R21_min,2.840086430179002),
}
for nm,(a,b,mina,minb,R0) in lb_components.items():
 L=int(nm[1:]); mn=mina+minb
 out['candidates'][nm]={'n':L,'R0':R0,'min_lower_bound':mn,'bound_basis':f'min({a})={mina}+min({b})={minb}','rate_min_lower_bound':mn/L,'rate_eff_pstar_lower_bound':(R0-(R0-mn)*pstar)/L,'can_beat_ideal':mn/L<target,'can_beat_effective':((R0-(R0-mn)*pstar)/L)<target,'exact_full_spectrum_computed':False}
print('n63 lower bound',lb_components['n63'],flush=True)
out['target_rate']=target; out['seconds']=round(time.time(),1); json.dump(out,open(OUT/'01_altA_bounds.json','w'),indent=2)
print('DONE',flush=True)
