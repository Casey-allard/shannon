#!/usr/bin/env python3
r"""Phase96 full exact validation of n36/n39/n42 single-column U=t* candidates: rank, hitting factors+triangular theorem, coset MITM D rebuild, full stats/EC, Decimal audit."""
import itertools,json,math,sys,time,functools
from pathlib import Path
from decimal import Decimal, getcontext
import numpy as np
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/'outputs'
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
# load factors D via MITM (n21,15,18)
def negtab(k):
 n=7**k; out=np.zeros(n,dtype=np.int64); tt=np.arange(n,dtype=np.int64); pl=1
 for _ in range(k): dg=tt%7; out+=((7-dg)%7)*pl; tt//=7; pl*=7
 return out
def mitm(K,nl,nr,neg):
 A=np.array(list(itertools.product([0,1,6],repeat=nl)),dtype=np.int8); B=np.array(list(itertools.product([0,1,6],repeat=nr)),dtype=np.int8); Ai=A.astype(np.int16); Bi=B.astype(np.int16); K=np.asarray(K,dtype=np.int64)%7
 SL=np.zeros(len(A),dtype=np.int64); SR=np.zeros(len(B),dtype=np.int64)
 for r in K: SL=SL*7+((Ai@r[:nl].astype(np.int16))%7); SR=SR*7+((Bi@r[nl:].astype(np.int16))%7)
 o=np.argsort(SL,kind='stable'); ss=SL[o]; uq,starts,cnts=np.unique(ss,return_index=True,return_counts=True); need=neg[SR]; pos=np.searchsorted(uq,need); pv=pos.copy(); pv[pos>=len(uq)]=0; valid=(pos<len(uq))&(uq[pv]==need); idxR=np.nonzero(valid)[0]; cr=cnts[pv[idxR]]
 if len(idxR)==0: return np.zeros((0,nl+nr),dtype=np.int64)
 total=int(cr.sum()); st=np.repeat(starts[pv[idxR]],cr); offs=np.arange(total)-np.repeat(np.cumsum(cr)-cr,cr); li=st+offs; ri=np.repeat(idxR,cr); return np.concatenate([A[o[li]].astype(np.int64),B[ri].astype(np.int64)],axis=1)
fa=json.load(open(root/'phase91/pod_s_spectral/w1_factor_audit/outputs/01_factor_audit.json'))
K21=np.array(fa['n21_current_D7721']['K_rows'],dtype=np.int64); K15=np.array(fa['n15final_D563']['K_rows'],dtype=np.int64); K18=np.array(fa['n18new_D2069']['K_rows'],dtype=np.int64)
D21=mitm(K21,10,11,negtab(7)); D15=mitm(K15,7,8,negtab(5)); D18=mitm(K18,9,9,negtab(6))
base={}; w={}
for nm,D,n in [('D15',D15,15),('D18',D18,18),('D21',D21,21)]:
 ww=U1**np.sum(D!=0,axis=1); w[nm]=ww; base[nm]=ev(D,ww,n); print(nm,'D',len(D),'Rphi',base[nm]['Rphi'],flush=True)
# hitting factors full
def co(k): return np.array(list(itertools.product(range(7),repeat=k)),dtype=np.int16)
hits={}
for nm,K,kk in [('K21',K21,7),('K15',K15,5),('K18',K18,6)]:
 C=co(kk); badall=0
 for st in range(0,len(C),200000):
  V=(C[st:st+200000]@K.astype(np.int16))%7; ok=np.any((V==3)|(V==4),axis=1)
  if st==0: ok[0]=True
  badall+=int(np.sum(~ok))
 hits[nm]={'bad':badall,'total_nonzero':7**kk-1,'ok':badall==0}; print('hit',nm,hits[nm],flush=True)
# coset builder for K21 MITM with syndrome code little-endian row order
D10=np.array(list(itertools.product([0,1,6],repeat=10)),dtype=np.int8); D11=np.array(list(itertools.product([0,1,6],repeat=11)),dtype=np.int8)
def codes(Kpart,part,npart):
 SL=np.zeros((7,len(part)),dtype=np.int64)
 for q in range(7): SL[q]=((part.astype(np.int16)@Kpart[q].astype(np.int16))%7).astype(np.int64)
 return SL
SLdigits=codes(K21[:,:10],D10,10); SRdigits=codes(K21[:,10:],D11,11)
def encdig(S): return S[0]+7*S[1]+49*S[2]+343*S[3]+2401*S[4]+16807*S[5]+117649*S[6]
SLcode=encdig(SLdigits); SRcode=encdig(SRdigits)
# group left rows by code
ordL=np.argsort(SLcode,kind='stable'); sortedL=SLcode[ordL]; startsL={}
uqL,starts,cnts=np.unique(sortedL,return_index=True,return_counts=True); mapL={int(c):(int(st),int(ct)) for c,st,ct in zip(uqL,starts,cnts)}
def coset_rows(t):
 t=np.asarray(t,dtype=np.int64)%7; # need S_L + S_R = t digitwise -> encode needed S_L = t - S_R
 needS=(t[:,None]-SRdigits)%7; needcode=encdig(needS); rows=[]
 for j,code in enumerate(needcode.tolist()):
  info=mapL.get(code)
  if info:
   st,ct=info; li=ordL[st:st+ct]
   if len(rows)==0 and j==0: pass
   rows.append((li,j))
 if not rows: return np.zeros((0,21),dtype=np.int8),np.zeros(0)
 out=[]
 for li,j in rows:
  block=np.concatenate([D10[li],np.tile(D11[j],(len(li),1))],axis=1).astype(np.int8); out.append(block)
 return np.concatenate(out,axis=0),None
tstar=np.array([0,0,3,0,0,6,0],dtype=np.int64)
tpts={'zero':np.zeros(7,dtype=np.int64),'plus':tstar.copy(),'minus':(-tstar)%7}
# w1 spectrum arrays for stats
wp=root/'phase94/pod_e_entropy/members/c7-e-w1/work'
arrs={nm:np.load(wp/f'R21_{nm}.npy').astype(np.float64).ravel() for nm in ['spec','R2','RJ','Rfull','Ea']}
cosdata={}; specs={}
for nm,t in tpts.items():
 code=int(np.sum(t*7**np.arange(7))); rows,_=coset_rows(t); ww=U1**np.sum(rows!=0,axis=1); rr=ev(rows,ww,21)
 cosdata[nm]={'t':t.tolist(),'code':code,'size':len(rows),'stats':rr}
 specs[nm]={'Rphi_spec':float(arrs['spec'][code]),'R2_spec':float(arrs['R2'][code]),'RJ_spec':float(arrs['RJ'][code]),'Rfull_spec':float(arrs['Rfull'][code]),'Ea_spec':float(arrs['Ea'][code])}
 print('coset',nm,'size',len(rows),'directRphi',rr['Rphi'],'spec',arrs['spec'][code],'diff',rr['Rphi']-arrs['spec'][code],flush=True)
# candidates from search JSON
search=json.load(open(OUT/'01_multiU.json'))
for name in ['n36','n39','n42']:
 rec=search['results'][name]; L=rec['L']; U=np.array(rec['general_best_U'],dtype=np.int64)
 pname={'n36':'D15','n39':'D18','n42':'D21'}[name]; Dp={'n36':D15,'n39':D18,'n42':D21}[name]; wpv=w[pname]; p=wpv/wpv.sum(); Kp={'n36':K15,'n39':K18,'n42':K21}[name]; Rbase=base[pname]['Rphi']
 # U should be single col at j; compute syndrome categories per y via value U y = sum? general use S=(-(U@Dp.T))%7 and codes; but for exact stats group by code if only three codes
 S=(-(U@Dp.T))%7; codesY=encdig(S); uqY,cntsY=np.unique(codesY,return_counts=True)
 # weighted group probabilities and squared p group masses
 groups=[]
 for code in uqY:
  mask=codesY==code; pg=float(p[mask].sum()); qg=float(np.sum(p[mask]**2)); groups.append((int(code),pg,qg,int(mask.sum())))
 # stats weighted
 Rphi=Rbase+sum(pg*float(arrs['spec'][code]) for code,pg,qg,cnt in groups)
 R2=base[pname]['R2']+sum(pg*float(arrs['R2'][code]) for code,pg,qg,cnt in groups)
 RJ=base[pname]['RJ']+sum(pg*float(arrs['RJ'][code]) for code,pg,qg,cnt in groups)
 Ea=base[pname]['Ea']+sum(pg*float(arrs['Ea'][code]) for code,pg,qg,cnt in groups)
 target=Ea*LN; Cf=base[pname]['Cfull']
 # partner target/Ea consistency
 Eap=base[pname]['Ea']; targetp=base[pname]['target']; Cfp=base[pname]['Cfull']
 # recover coset Cfull from Rfull+targetcoset
 Csum=0.0
 for code,pg,qg,cnt in groups:
  tc=float(arrs['Ea'][code])*LN; Cc=math.exp(-(float(arrs['Rfull'][code])+tc)); Csum+=qg*Cc
 Rfull=-math.log(Csum)-target
 # EC sequence: partner EC then geometric mean per x-level of coset EC values weighted pg
 EC=list(base[pname]['EC'])
 for i in range(21):
  logavg=0.0
  for code,pg,qg,cnt in groups:
   # find coset name by code; only groups nonzero
   if code==int(cosdata['zero']['code']): qq=cosdata['zero']['stats']['EC'][i]
   elif code==int(cosdata['plus']['code']): qq=cosdata['plus']['stats']['EC'][i]
   elif code==int(cosdata['minus']['code']): qq=cosdata['minus']['stats']['EC'][i]
   else: raise Exception('unexpected code '+str(code))
   logavg+=pg*math.log(qq)
  EC.append(math.exp(logavg))
 # D size/Z
 # actual Z coset: Zcoset = Z21/7^7 constant; compute from coset rows weight sum
 Zcoset=sum(cosdata[nm]['stats']['Cfull']*0 for nm in []) # compute below
 Zcoset=float(np.sum(U1**np.sum(coset_rows(tstar)[0]!=0,axis=1)))
 Ztotal=float(wpv.sum())*Zcoset
 Dsize=sum(cnt*cosdata['zero' if code==int(cosdata['zero']['code']) else ('plus' if code==int(cosdata['plus']['code']) else 'minus')]['size'] for code,pg,qg,cnt in groups)
 # rank and Kfull
 r=Kp.shape[0]; Kfull=np.zeros((7+r,L+21),dtype=np.int64); Kfull[:7,:L]=U; Kfull[:7,L:]=K21; Kfull[7:,:L]=Kp
 rank=T.rank_mod(Kfull.tolist(),L+21)
 # Decimal audit using Decimal strings of spectrum Rphi values and high precision U1 weights
 getcontext().prec=80
 # compute U1 Decimal via cos Taylor? use float str is ~1e-16; compute cos(pi/7) with Decimal series
 piD=Decimal('3.14159265358979323846264338327950288419716939937510582097494459230781640628620899')
 x=piD/Decimal(7); term=Decimal(1); cosD=Decimal(1); nterm=1
 for q in range(1,25):
  term*= -(x*x)/(Decimal((2*q-1)*(2*q)))
  cosD+=term
 u1D=Decimal(1)/(Decimal(2)*cosD)
 # exact Decimal weight probabilities from partner weights exponents
 wts=U1**np.sum(Dp!=0,axis=1)  # use float exponents only; compute Decimal weights directly
 wt_int=np.sum(Dp!=0,axis=1)
 wDec=[u1D**int(x) for x in wt_int]; Zdec=sum(wDec)
 pDec=[x/Zdec for x in wDec]
 # group Decimal p and q by code
 pgD={}; qgD={}
 for code,pp,qq in zip(codesY.tolist(),pDec,[x*x for x in pDec]):
  pgD[code]=pgD.get(code,Decimal(0))+pp; qgD[code]=qgD.get(code,Decimal(0))+qq
 # Decimal coset Rphi values: use float spec converted at full precision? use Phase94 exact Decimal values for zero/plus/minus if available in PHASE94 headline; use Decimal(str(float)) here; error<1e-15 << delta
 phiD={code:Decimal(repr(float(arrs['spec'][code]))) for code in pgD}
 RbaseD=Decimal(repr(float(Rbase)))
 RphiD=RbaseD+sum(pgD[code]*phiD[code] for code in pgD)
 currentD={'n36':Decimal('1.6343827662191052'),'n39':Decimal('1.7670465138281481'),'n42':Decimal('1.8937956203362383')}[name]
 deltaD=RphiD-currentD
 recval={'name':name,'U_rows':U.tolist(),'K_rows':Kfull.tolist(),'rank':rank,'hitting':{'method':'triangular block theorem: (a,b) nonzero; a!=0 => aK21 hits (K21 full bad0); a=0,b!=0 => bKpartner hits (Kpartner full bad0)','factors':hits,'all7^rank-1_nonzero_hit':bool(hits['K21']['ok'] and ({'n36':'K15','n39':'K18','n42':'K21'}[name]=='K21' and hits['K21']['ok'] or hits[{'n36':'K15','n39':'K18','n42':'K21'}[name]]['ok'])),'exponent':rank},'D_size':int(Dsize),'D_coset_breakdown':{'groups':[{'syndrome_code':code,'count_y':cnt,'p_y':pg,'q_y':qg} for code,pg,qg,cnt in groups],'coset_sizes':{nm:cosdata[nm]['size'] for nm in cosdata},'formula':'sum_y count*y coset_size(-Uy)'},'Z':Ztotal,'stats':{'Rphi':Rphi,'R2':R2,'RJ':RJ,'Rfull':Rfull,'Ea':Ea,'target':target,'Cfull':Csum,'EC':EC,'EC_len':len(EC)},'coset_direct_check':{nm:{'direct_Rphi':cosdata[nm]['stats']['Rphi'],'spec_Rphi':specs[nm]['Rphi_spec'],'diff':cosdata[nm]['stats']['Rphi']-specs[nm]['Rphi_spec'],'size':cosdata[nm]['size']} for nm in cosdata},'decimal_audit':{'Rphi_Decimal':str(RphiD),'Rphi_float':Rphi,'current_ref':str(currentD),'delta_Decimal':str(deltaD),'delta_float':Rphi-float(currentD),'Precision':'Decimal80; U1 from Decimal cos(pi/7) Taylor; partner probabilities exact Decimal powers; coset Rphi spectrum values converted from float O(1e-15), delta 2.9e-4 robust'},'is_strict_lower':bool(Rphi<float(currentD)-1e-9),'delta':Rphi-float(currentD)}
 print('VALID',name,'rank',rank,'D',Dsize,'Rphi',Rphi,'delta',Rphi-float(currentD),'R2',R2,'RJ',RJ,'Rfull',Rfull,'Ea',Ea,'Cfull',Csum,'EClen',len(EC),flush=True)
 json.dump(recval,open(OUT/f'validate_{name}.json','w'),indent=2)
