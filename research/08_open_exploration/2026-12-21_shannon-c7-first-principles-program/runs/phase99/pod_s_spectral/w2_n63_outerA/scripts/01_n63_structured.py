#!/usr/bin/env python3
r"""Phase99 n63 outer-A structured coset minima via exact nested F2 formula, witnesses, Decimal audit."""
import itertools,json,math,sys,time,functools
from pathlib import Path
from decimal import Decimal,getcontext
import numpy as np
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/'outputs'; OUT.mkdir(exist_ok=True)
root=Path('/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs')
sys.path.insert(0,str(root/'phase29/pod_s_spectral/w2_n12_shears/scripts')); import trie_lib as T
P=7; U1=T.U1; LN=T.LN
@functools.lru_cache(maxsize=None)
def phic(Cr): return T.phi(Cr)
def ev(D,w,n):
 w=np.asarray(w,float); w=w/w.sum(); ml=len(w); gid=np.zeros(ml,dtype=np.int64); EC=[];Eneg=[];Ephi=[]
 for i in range(n):
  pair=gid*7+D[:,i]; up,g=np.unique(pair,return_inverse=True); nold=int(gid.max())+1 if ml else 0; mp=np.bincount(gid,weights=w,minlength=nold); mq=np.bincount(g,weights=w,minlength=len(up)); op=up//7; grp=(mq/np.maximum(mp[op],1e-300))**2; C=np.clip(np.bincount(op,weights=grp,minlength=nold),1/7,1); EC.append(float(np.sum(mp*C))); Eneg.append(float(np.sum(mp*(-np.log(C))))); ph=np.array([phic(round(float(c),11)) for c in C]); Ephi.append(float(np.sum(mp*ph))); gid=g
 target=float(np.sum(w*np.sum(D!=0,axis=1))*LN); return {'D':ml,'R2':float(np.sum(Eneg)-target),'Rphi':float(np.sum(Ephi)-target),'RJ':-float(np.sum(np.log(EC)))-target,'Rfull':-math.log(float(np.sum(w*w)))-target,'Ea':target/LN,'target':target,'Cfull':float(np.sum(w*w)),'EC':EC}
# load spectrum and K
R21=np.load(root/'phase94/pod_e_entropy/members/c7-e-w1/work/R21_spec.npy').astype(float).ravel(); tstar=np.array([0,0,3,0,0,6,0],dtype=np.int64)
K21=np.array(json.load(open(root/'phase91/pod_s_spectral/w1_factor_audit/outputs/01_factor_audit.json'))['n21_current_D7721']['K_rows'],dtype=np.int64)
K42=np.array(json.load(open(root/'phase96/pod_s_spectral/w2_n36_n39_n42_multicol_U/outputs/validate_n42.json'))['K_rows'],dtype=np.int64)
# K63 current A=n21 outer B=n42: rows top7 [U,K21], bottom14 [K42,0], U outer -tstar e34^T (matches Phase96 06 nested)
K63=np.zeros((21,63),dtype=np.int64); K63[:7,:42]=0; K63[:7,34]=(-tstar)%7; K63[:7,42:]=K21; K63[7:,:42]=K42
Kbd=np.zeros((21,63),dtype=np.int64); Kbd[:14,:42]=K42; Kbd[14:,42:]=K21
print('ranks K63',T.rank_mod(K63.tolist(),63),'Kbd',T.rank_mod(Kbd.tolist(),63),flush=True)
def enc(t):
 t=np.asarray(t,dtype=np.int64)%7; v=0;p=1
 for d in t: v+=int(d)*p;p*=7
 return v
N7=7**7; codegrid=np.arange(N7,dtype=np.int64); digs=np.empty((N7,7),dtype=np.int8); tt=codegrid.copy()
for q in range(7): digs[:,q]=(tt%7).astype(np.int8); tt//=7
def shifted(v):
 v=np.asarray(v,dtype=np.int64)%7; d=(digs-v[None,:])%7; cc=np.zeros(N7,dtype=np.int64)
 for q in range(7): cc+=d[:,q].astype(np.int64)*(7**q)
 return R21[cc]
# build coset21 rows for t=0,tstar,-tstar via MITM
D10=np.array(list(itertools.product([0,1,6],repeat=10)),dtype=np.int8); D11=np.array(list(itertools.product([0,1,6],repeat=11)),dtype=np.int8)
SLd=np.zeros((7,len(D10)),dtype=np.int64); SRd=np.zeros((7,len(D11)),dtype=np.int64)
for q in range(7): SLd[q]=((D10.astype(np.int16)@K21[q,:10].astype(np.int16))%7).astype(np.int64); SRd[q]=((D11.astype(np.int16)@K21[q,10:].astype(np.int16))%7).astype(np.int64)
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
# coset data 0,+,- n21
cos={}
for nm,t in [('zero',np.zeros(7,dtype=np.int64)),('plus',tstar),('minus',(-tstar)%7)]:
 rows=coset21(t); w=U1**np.sum(rows!=0,axis=1); w=w/w.sum(); rr=ev(rows,w,21); cos[nm]={'t':t.tolist(),'rows':rows,'p':w,'stats':rr,'code':int(enc(t))}
 # coordinate q at each k (for coord10 and13)
 q={}
 for k in [10,13]:
  q[k]=[float(w[np.mod(rows[:,k],7)==val].sum()) for val in range(7)]
 cos[nm]['q']=q
 print('coset',nm,'size',len(rows),'Rphi',rr['Rphi'],'q10',q[10],'q13',q[13],flush=True)
# R21 coset values
R210=cos['zero']['stats']['Rphi']; R21min=cos['plus']['stats']['Rphi']
# Compute R42 cosets for a42=0,b42 in 0,+,- via nested formula from K42: y1 in coset b42; y2 in coset -U42 y1, U42 at y1 coord10=tstar
# q1 for y1 coordinate10; q2 for y2 coordinate13 under syndrome -val*tstar
# need q for coset y2 syndrome: val(y1_10)=0->zero; 1->-tstar (minus); 6->+tstar (plus)
R42vals={}
for bn in ['zero','plus','minus']:
 q1=cos[bn]['q'][10]; # q1[val]
 # K21 y2 syndrome a42 - U42 y1 = 0 - tstar*val (val 0,1,6); map val0 zero,1 minus,6 plus
 qdist=np.zeros(7)
 for val,pv in enumerate(q1):
  if pv==0: continue
  s=(-int(val)*tstar)%7; key='zero' if np.all(s==0) else ('plus' if np.array_equal(s,tstar) else 'minus')
  q2=cos[key]['q'][13]
  for v2 in range(7): qdist[v2]+=pv*q2[v2]
 # R42coset = Rphi of y2 coset averaged? R42 syndrome (top a42=0,bottom b42): y1 coset b42 Rphi + Σ_y1? Wait Rphi of y=(y1,y2) coset in K42 = Rphi K21coset(b42) (y1) + Σ_y1 p R21coset(top syndrome for y2). Top syndrome K21 y2=a42-U42 y1=-val*tstar; values zero or±tstar; average.
 rby=R21 # placeholder
 R42val=cos[bn]['stats']['Rphi'] + q1[0]*R21min + (q1[1]+q1[6])*R21min # Wait y2 cosets for val±1 are ∓tstar both R21min; val0 coset0 Rphi=R210? Not min! Correct:
 R42val=cos[bn]['stats']['Rphi'] + q1[0]*R210 + (q1[1]+q1[6])*R21min
 R42vals[bn]={'Rphi':R42val,'q34':qdist.tolist(),'q1_10':q1}
 print('R42 coset a=0,b',bn,'Rphi',R42val,'q34',qdist.tolist(),flush=True)
R42_0=R42vals['zero']['Rphi']; R42_min=min(R42vals['plus']['Rphi'],R42vals['minus']['Rphi'])
print('R42_0',R42_0,'R42_min',R42_min,flush=True)
# n63 current nested K63 coset R63(a,b)=R42(b)+Σ_y p_b(y)R21(a - U y) where U=-tstar e34 -> x syndrome=a + tstar*y34? K63 top syndrome a=U y+K21 x, so K21 x=a-U y=a+tstar*y34.
# Wait for blockdiag Kbd coset (b,a) R= R42(b)+R21(a).
results={}
for bn in ['zero','plus','minus']:
 q34=np.array(R42vals[bn]['q34']); R42b=R42vals[bn]['Rphi']
 # val y34=0,1,6(-1): x syndrome a + tstar*val
 # vector over a: sum_val q34[val]* R21(a + val*tstar)
 # build shifted arrays for val0,1,6
 Rv=np.zeros(N7)
 for val in [0,1,6]:
  pv=q34[val]
  if pv==0: continue
  # syndrome a + val*tstar -> R21[(a) - (-val*tstar)]
  Rv+=pv*shifted((-int(val)*tstar)%7)
 # R63 = R42b + Rv? Careful Rv arrays are R21coset(a + val*t*); yes
 Rv=R42b+Rv
 mn=float(Rv.min()); arg=int(Rv.argmin())
 results[bn]={'R42_b':R42b,'q34':q34.tolist(),'R63_min_over_a':mn,'arg_a_code':arg,'arg_a_digits':[int((arg//(7**q))%7) for q in range(7)],'R63_at_a0':float(Rv[0])}
 print('n63 nested b',bn,'R63 min',mn,'arg a',arg,'R63 a0',float(Rv[0]),flush=True)
R63cur0=R42_0 + sum(R42vals['zero']['q34'][v]*(R21[0] if v==0 else R21[int(enc((-int(v)*tstar)%7))]) for v in [0,1,6])
# Actually R63 zero syndrome should current record 2.840086430179; check via direct formula: coset b=zero y in D42 baseline; H17 y34 distribution q34 from above; x coset a0? For zero syndrome a=0,b=0; x syndrome = tstar*y34; R=Σ_y p_y R21coset(tstar*y34)=q0*R21(0)+q±*R21(t*); plus R42_0.
print('R63cur0 computed',R63cur0,'expected 2.840086430179',flush=True)
# blockdiag coset min exact R42min+R21min
Rbd0=R42_0+R210; Rbdmin=R42_min+R21min
# witness construction blockdiag: y42 in K42 coset low (a42=0,b42='minus' if min); x21 in K21 coset t*; verify
lowkey='minus' if R42vals['minus']['Rphi']<=R42vals['plus']['Rphi'] else 'plus'
# construct y1 in coset K21 lowkey? K42 syndrome a42=0,b42=t_bottom where b42='minus' means K21 y1=-tstar; choose y1=first row of coset minus; y2 in coset -U42 y1 (U42=K42 top U=t* at col10); choose row from corresponding coset
y1=cos['minus']['rows'][0].astype(np.int64); val10=int(y1[10])%7; syn2=(-val10*tstar)%7; key2='zero' if np.all(syn2==0) else ('plus' if np.array_equal(syn2,tstar) else 'minus'); y2=cos[key2]['rows'][0].astype(np.int64)
y42=np.concatenate([y1,y2]); x21=cos['plus']['rows'][0].astype(np.int64)
rowbd=np.concatenate([y42,x21]); syn_bd=(Kbd@rowbd)%7; print('witness Kbd syndrome',syn_bd.tolist(),'expected top K42 part (a42,b42)=0,minus and K21 part=t*',flush=True)
# K42 check
syn42=(K42@y42)%7; print('witness K42 syndrome',syn42.tolist(),'expected zeros except bottom b42=-t*',flush=True)
# Decimal audit
getcontext().prec=80; gamma=Decimal('0.04507545880914533'); pstar=Decimal('0.5260475418008436')
D=Decimal
def ds(x): return D(repr(float(x)))
R63cur=ds(R63cur0); Rbd0d=ds(Rbd0); Rbdmind=ds(Rbdmin); R42low_f=min(results[k]['R63_min_over_a'] for k in results); R42low=D(repr(R42low_f))
out={'ranks':{'K63_current':21,'Kbd':21},'R21':{'R0':R210,'min':R21min},'R42_structured':R42vals,'R42_0':R42_0,'R42_min':R42_min,'n63_current':{'R0_direct_formula':R63cur0,'expected_record':2.8400864301790016,'structured_b':results},'blockdiag':{'R0':Rbd0,'Rmin_achievable':Rbdmin,'delta':Rbd0-Rbdmin,'Rmin_effective_at_pstar':float((Rbd0d-(Rbd0d-Rbdmind)*pstar)),'eff_rate_pstar':float((Rbd0d-(Rbd0d-Rbdmind)*pstar)/D(63)),'required_p_to_beat_gamma':float((Rbd0d-D(63)*gamma)/(Rbd0d-Rbdmind))},'current_nested_best_structured':{'Rmin_structured':float(R42low_f),'delta_from_R0':float(R63cur-R42low),'eff_rate_pstar_at_structured_min':float((R63cur-(R63cur-R42low)*pstar)/D(63)),'required_p_to_beat_gamma':float((R63cur-D(63)*gamma)/(R63cur-R42low))},'gamma':str(gamma),'pstar':str(pstar),'witness':{'Kbd_rows':Kbd.tolist(),'row_bd':rowbd.tolist(),'Kbd_syndrome':syn_bd.tolist(),'y42':y42.tolist(),'K42_syndrome':syn42.tolist(),'x21':x21.tolist()},'pstar_pmax_note':'p*=.5260475418008436 (current maximum coordinate pmax used in rate); required p for blockdiag min .54064 >p*; required p for structured nested min see field','seconds':0}
out['seconds']=round(time.time(),2); json.dump(out,open(OUT/'01_n63_structured.json','w'),indent=2); print('SUMMARY',{k:out[k] for k in ['blockdiag','current_nested_best_structured','gamma','pstar']},flush=True)
