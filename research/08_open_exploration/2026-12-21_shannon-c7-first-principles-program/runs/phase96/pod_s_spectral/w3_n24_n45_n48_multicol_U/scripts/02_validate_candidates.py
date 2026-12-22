#!/usr/bin/env python3
"""Phase 96: exact validation of rank1 F2 candidates n24/n45/n48 using n21 coset formula, direct n24 D, EC combine, Decimal."""
import importlib.util,itertools,json,math,os,time,sys,numpy as np
from decimal import Decimal, getcontext
HERE=os.path.dirname(os.path.dirname(os.path.abspath(__file__)));OUT=os.path.join(HERE,'outputs');ROOT=os.path.abspath(os.path.join(HERE,'..','..','..','..'))
spec=importlib.util.spec_from_file_location('n21lib',os.path.join(ROOT,'runs/phase72/pod_e_entropy/members/c7-e-w1/scripts/n21_lib.py'));lib=importlib.util.module_from_spec(spec);spec.loader.exec_module(lib)
spec18=importlib.util.spec_from_file_location('n18lib',os.path.join(ROOT,'runs/phase69/pod_e_entropy/members/c7-e-w2/scripts/n18_lib.py'));lib18=importlib.util.module_from_spec(spec18);spec18.loader.exec_module(lib18)
specn30=importlib.util.spec_from_file_location('n30lib',os.path.join(ROOT,'runs/phase94/pod_e_entropy/members/c7-e-w1/scripts/n30_lib.py'));lib30=importlib.util.module_from_spec(specn30);specn30.loader.exec_module(lib30)
U=lib.U1;LN=lib.LN1U;P=7;ln7=math.log(7)
K21=np.array([[1,0,0,0,0,0,1,0,0,0,0,0,0,0,5,0,1,0,4,3,5],[0,1,0,0,0,0,3,0,0,0,0,0,0,0,0,0,6,3,0,2,0],[0,0,1,0,0,0,0,0,2,0,5,0,0,4,0,6,0,0,0,0,2],[0,0,0,1,0,2,0,0,0,0,0,0,0,0,3,0,0,2,0,0,0],[0,0,0,0,1,0,0,0,0,2,0,0,4,0,0,2,6,1,0,0,0],[0,0,0,0,0,0,0,1,4,0,0,0,0,1,0,5,0,0,0,0,0],[0,0,0,0,0,0,0,0,0,0,0,1,0,0,0,0,5,3,0,0,0]],dtype=np.int64)
K18=np.array(json.load(open(os.path.join(ROOT,'runs/phase79/pod_s_spectral/w2_n36_n39/outputs/01_lifts.json')))['factors']['n18new']['K_rows'],dtype=np.int64)
K9=np.array([[1,4,0,5,0,6,1,3,1],[0,0,1,0,0,3,0,2,6],[0,0,0,0,1,3,5,6,4]],dtype=np.int64)
K3=np.array([[1,2,3]],dtype=np.int64);tstar=np.array([0,0,3,0,0,6,0],dtype=np.int64)
D21,wt21=lib.buildD(K21);D18,wt18=lib18.buildD(K18)
D3all=np.array(list(itertools.product((0,1,6),repeat=3)),dtype=np.int8);D3=D3all[np.all((D3all@K3.T)%7==0,axis=1)];wt3=np.sum(D3!=0,axis=1).astype(np.int8)
D9all=np.array(list(itertools.product((0,1,6),repeat=9)),dtype=np.int8);D9=D9all[np.all((D9all@K9.T)%7==0,axis=1)];wt9=np.sum(D9!=0,axis=1).astype(np.int8)
def product(Da,wa,Db,wb):return np.hstack([np.repeat(Da,len(Db),axis=0),np.tile(Db,(len(Da),1))]).astype(np.uint8),(wa[:,None].astype(np.int16)+wb[None,:].astype(np.int16)).reshape(-1).astype(np.uint8)
D24,wt24=product(D21,wt21,D3,wt3);D27,wt27=product(D18,wt18,D9,wt9)
def stats(D,wt,n):
 w=U**wt.astype(float);Z=float(w.sum());r=w/Z;Ea=float(np.sum(r*wt));target=Ea*LN;Cfull=float(np.sum(r*r));Dc=np.ascontiguousarray(D);idx=np.argsort(Dc.view(np.dtype((np.void,n))).ravel(),kind='stable');Ds=Dc[idx];wk=r[idx];EC=np.zeros(n);EC2=np.zeros(n);Eneg=np.zeros(n);Ephi=np.zeros(n);diff=np.zeros(len(Ds)-1,dtype=bool);prev=np.array([0],dtype=np.int64)
 for i in range(n):
  diff|=(Ds[1:,i]!=Ds[:-1,i]);ch=np.r_[0,1+np.flatnonzero(diff)];cw=np.add.reduceat(wk,ch)
  if i==0:gm=np.array([1.0]);pi=np.zeros(len(cw),dtype=np.int64)
  else:gm=np.add.reduceat(wk,prev);pi=np.searchsorted(prev,ch,side='right')-1
  C=np.bincount(pi,weights=cw*cw,minlength=len(gm))/(gm*gm);EC[i]=float(np.sum(gm*C));EC2[i]=float(np.sum(gm*C*C));Eneg[i]=float(np.sum(gm*(-np.log(C))));Ephi[i]=float(np.sum(gm*lib.phi_fast(C)));prev=ch
 return {k:(v.tolist() if hasattr(v,'tolist') else v) for k,v in {'D':len(D),'Z':Z,'Ea':Ea,'target':target,'Cfull':Cfull,'EC':EC,'EC2':EC2,'Elog':Eneg,'Ephi':Ephi,'Rphi':float(Ephi.sum()-target),'R2':float(Eneg.sum()-target),'RJ':float(-np.sum(np.log(EC))-target),'Rfull':float(-math.log(Cfull)-target)}.items()}
# n21 coset retrieval via MITM
D10=lib._D10;D11=lib._D11;W10=lib._W10;W11=lib._W11;POW7_7=lib._POW7_7
Kf=K21.astype(np.float32)%7
synL=np.rint(D10.astype(np.float32)@Kf[:,:10].T).astype(np.int32)%7;keyL=(synL*POW7_7).sum(axis=1);oL=np.argsort(keyL,kind='stable');ksL=keyL[oL]
synR=np.rint(D11.astype(np.float32)@Kf[:,10:].T).astype(np.int32)%7;keyR=((7-synR)%7*POW7_7).sum(axis=1);oR=np.argsort(keyR,kind='stable');ksR=keyR[oR]
def coset21(t):
 t=np.asarray(t,dtype=np.int64)%7;need=(synL-t[None,:])%7;nk=(need*POW7_7).sum(axis=1);lo=np.searchsorted(ksR,nk,'left');hi=np.searchsorted(ksR,nk,'right');cnt=hi-lo;tot=int(cnt.sum())
 if tot==0:return np.zeros((0,21),dtype=np.uint8),np.zeros(0,dtype=np.uint8)
 rep=np.repeat(np.arange(len(nk)),cnt);cum=np.cumsum(cnt)-cnt;within=np.arange(tot)-np.repeat(cum,cnt);iL=rep;iR=oR[lo[rep]+within];D=np.hstack([D10[iL],D11[iR]]).astype(np.uint8);wt=(W10[iL].astype(np.int16)+W11[iR].astype(np.int16)).astype(np.uint8);return D,wt
t0=time.time();Dp,wtp=coset21(tstar);Dm,wtm=coset21((-tstar)%7);print('cosets sizes',len(Dp),len(Dm),'sec',round(time.time()-t0,2),flush=True)
st0=stats(D21,wt21,21);stp=stats(Dp,wtp,21);stm=stats(Dm,wtm,21)
st3=stats(D3,wt3,3);st24=stats(D24,wt24,24);st27=stats(D27,wt27,27)
print('coset Zs',st0['Z'],stp['Z'],stm['Z'],'Rphi',st0['Rphi'],stp['Rphi'],stm['Rphi'],flush=True)
# helper combine F2 for a candidate B with category weights p0,pp,pm and base stats
def combine(baseB,p0,pp,pm):
 # digits: y_j=1 -> t=-t* (stm); y_j=6 -> t=+t* (stp); y_j=0 ->t0
 EC=np.concatenate([np.array(baseB['EC']),p0*np.array(st0['EC'])+pp*np.array(stm['EC'])+pm*np.array(stp['EC'])])
 Elog=np.concatenate([np.array(baseB['Elog']),p0*np.array(st0['Elog'])+pp*np.array(stm['Elog'])+pm*np.array(stp['Elog'])])
 Ephi=np.concatenate([np.array(baseB['Ephi']),p0*np.array(st0['Ephi'])+pp*np.array(stm['Ephi'])+pm*np.array(stp['Ephi'])])
 Ea=baseB['Ea']+p0*st0['Ea']+pp*stm['Ea']+pm*stp['Ea'];target=Ea*LN
 Cfull=p0*p0*st0['Cfull']+pp*pp*stm['Cfull']+pm*pm*stp['Cfull']
 Z=baseB['Z']*(p0*st0['Z']+pp*stm['Z']+pm*stp['Z'])
 return {'D':None,'Z':Z,'Ea':Ea,'target':target,'Cfull':Cfull,'EC':EC.tolist(),'Elog':Elog.tolist(),'Ephi':Ephi.tolist(),'Rphi':float(Ephi.sum()-target),'R2':float(Elog.sum()-target),'RJ':float(-np.sum(np.log(EC))-target),'Rfull':float(-math.log(Cfull)-target)}
def cat_weights(D,wt,j):
 w=U**wt.astype(float);Z=float(w.sum());d=D[:,j];p0=float(w[d==0].sum()/Z);pp=float(w[d==1].sum()/Z);pm=float(w[d==6].sum()/Z);return p0,pp,pm
# n24 direct: B D3, U col0=t*; categories D3 col0
p0,pp,pm=cat_weights(D3,wt3,0);comb24=combine(st3,p0,pp,pm);print('n24 combine',comb24['Rphi'],comb24['R2'],comb24['RJ'],comb24['Rfull'],'weights',p0,pp,pm,flush=True)
# build direct D24new from cosets: y=0 row D21; y digit col0=1 -> coset -t*; digit6 ->coset +t*
parts=[];wts=[]
for i in range(len(D3)):
 y=D3[i];t=(-(tstar*y[0]))%7;X,wx=coset21(t);m=len(X);Dp_new=np.empty((m,24),dtype=np.uint8);Dp_new[:,:3]=y[None,:];Dp_new[:,3:]=X;parts.append(Dp_new);wts.append(wx.astype(np.int16)+int(wt3[i]))
D24new=np.concatenate(parts);wt24new=np.concatenate(wts).astype(np.int16);st24new=stats(D24new,wt24new,24);print('n24 direct D',len(D24new),st24new['Rphi'],st24new['R2'],st24new['RJ'],st24new['Rfull'],'diff combine',st24new['Rphi']-comb24['Rphi'],flush=True)
# n45 B D24, w col10
p0,pp,pm=cat_weights(D24,wt24,10);comb45=combine(st24,p0,pp,pm)
# n48 B D27 w col16
p0b,ppb,pmb=cat_weights(D27,wt27,16);comb48=combine(st27,p0b,ppb,pmb)
print('n45 combine',comb45['Rphi'],comb45['R2'],comb45['RJ'],comb45['Rfull'],'weights',p0,pp,pm,flush=True)
print('n48 combine',comb48['Rphi'],comb48['R2'],comb48['RJ'],comb48['Rfull'],'weights',p0b,ppb,pmb,flush=True)
# explicit K rows, rank/pivots
def Kmat(tab,part,rankA=7):
 rB=len(part);nB=len(part[0]);Umat=np.zeros((7,nB),dtype=np.int64)
 for j,w in enumerate(tab):
  if w:Umat[:,j]=(w*1)%7*tstar%7
 top=np.hstack([Umat,K21]);bot=np.hstack([np.array(part,dtype=np.int64),np.zeros((rB,21),dtype=np.int64)]);return np.vstack([top,bot])
def rref(M):
 M=np.array(M,dtype=np.int64)%7;nr,nc=M.shape;r=0;piv=[]
 for c in range(nc):
  pr=next((i for i in range(r,nr) if M[i,c]),None)
  if pr is None:continue
  if pr!=r:M[[r,pr]]=M[[pr,r]]
  inv=pow(int(M[r,c]),5,7);M[r]=M[r]*inv%7
  for i in range(nr):
   if i!=r and M[i,c]:M[i]=(M[i]-int(M[i,c])*M[r])%7
  piv.append(c);r+=1
  if r==nr:break
 return M,piv
K24cur=np.vstack([np.hstack([K21,np.zeros((7,3),dtype=np.int64)]),np.array([[0]*21+[1,2,3]],dtype=np.int64)])
K27cur=np.vstack([np.hstack([K18,np.zeros((6,9),dtype=np.int64)]),np.hstack([np.zeros((3,18),dtype=np.int64),K9])])
w24=[1,0,0];K24new=Kmat(w24,K3);
w45=[0]*24;w45[10]=1;K45new=Kmat(w45,K24cur)
w48=[0]*27;w48[16]=1;K48new=Kmat(w48,K27cur)
for nm,KK in [('n24',K24new),('n45',K45new),('n48',K48new)]:
 R,piv=rref(KK);print(nm,'shape',KK.shape,'rank',len(piv),'piv',piv,flush=True)
# D sizes expected
def cnts(D,j):
 vals=[0,0,0];return [int(np.sum(D[:,j]==v)) for v in (0,1,6)]
c3=cnts(D3,0);c24=cnts(D24,10);c27=cnts(D27,16);print('counts',c3,c24,c27,flush=True)
D24size=sum(c*[7721,7517,7517][k] for k,c in enumerate(c3));D45size=sum(c*[7721,7517,7517][k] for k,c in enumerate(c24));D48size=sum(c*[7721,7517,7517][k] for k,c in enumerate(c27));print('D sizes expected',D24size,D45size,D48size,flush=True)
# Decimal exact
getcontext().prec=130
u1,ln1u,pi=lib30.dec_consts(125) # likely returns Decimal
# inspect return order via try
# ---- Decimal exact ---- 
getcontext().prec=135
u1,ln1u,pi=lib30.dec_consts(125)
comp={nm:json.load(open(os.path.join(ROOT,'runs/phase94/pod_e_entropy/members/c7-e-w1/outputs/05_comp_%s.json'%nm))) for nm in ['zero','plus','minus']}
R21zero=Decimal(comp['zero']['R_phi']);R21plus=Decimal(comp['plus']['R_phi']);R21minus=Decimal(comp['minus']['R_phi'])
D3s=np.where(D3==6,-1,D3).astype(np.int8);r3d=lib30.decimal_stats_D(D3s,wt3.astype(np.int16),n=3,prec=120);R3base=r3d['R_phi']
cur95=json.load(open(os.path.join(ROOT,'runs/phase95/pod_v_verify/c7-v-w2/outputs/current_records_phase95_exact.json')))
R27base=Decimal(cur95['n27']['Rphi']);R48current=Decimal(cur95['n48']['Rphi'])
def exact_cat(D,wt,j,prec=120):
 W=[u1**int(w) for w in wt.tolist()];Z=sum(W,Decimal(0));s=[Decimal(0),Decimal(0),Decimal(0)]
 for k,r in enumerate(D[:,j].tolist()):
  if r==0:s[0]+=W[k]
  elif r==1:s[1]+=W[k]
  elif r==6:s[2]+=W[k]
 return s[0]/Z,s[1]/Z,s[2]/Z
p0_24,pp_24,pm_24=exact_cat(D3,wt3,0);p0_45,pp_45,pm_45=exact_cat(D24,wt24,10);p0_48,pp_48,pm_48=exact_cat(D27,wt27,16)
def exact_new(RB,p0,pp,pm):return RB+p0*R21zero+pp*R21minus+pm*R21plus
R24base=R21zero+R3base;R45current=2*R21zero+R3base
R24new=exact_new(R3base,p0_24,pp_24,pm_24)
R45new=exact_new(R24base,p0_45,pp_45,pm_45)
R48new=exact_new(R27base,p0_48,pp_48,pm_48)
print('Decimal R3',R3base)
print('Decimal candidates n24',R24new,'delta',R24base-R24new,flush=True)
print('Decimal candidates n45',R45new,'delta',R45current-R45new,flush=True)
print('Decimal candidates n48',R48new,'delta_current95',R48current-R48new,flush=True)
# save
out={'candidates':{'n24':{'w':w24,'U_cols':{0:tstar.tolist()},'K_rows':K24new.tolist(),'rank':8,'pivots':rref(K24new)[1],'D':len(D24new),'Rphi':comb24['Rphi'],'R2':comb24['R2'],'RJ':comb24['RJ'],'Rfull':comb24['Rfull'],'Z':comb24['Z'],'Ea':comb24['Ea'],'target':comb24['target'],'Cfull':comb24['Cfull'],'EC_levels':comb24['EC'],'current_Rphi':R24base and float(R24base),'gain':float(R24base-R24new),'decimal_Rphi':str(R24new),'decimal_current':str(R24base),'decimal_delta':str(R24base-R24new),'direct_D_check_diff':float(st24new['Rphi']-comb24['Rphi'])},'n45':{'w':w45,'K_rows':K45new.tolist(),'rank':15,'pivots':rref(K45new)[1],'D':D45size,'Rphi':comb45['Rphi'],'R2':comb45['R2'],'RJ':comb45['RJ'],'Rfull':comb45['Rfull'],'Z':comb45['Z'],'Ea':comb45['Ea'],'target':comb45['target'],'Cfull':comb45['Cfull'],'EC_levels':comb45['EC'],'gain':float(R45current-R45new),'decimal_Rphi':str(R45new),'decimal_current':str(R45current),'decimal_delta':str(R45current-R45new)},'n48':{'w':w48,'K_rows':K48new.tolist(),'rank':16,'pivots':rref(K48new)[1],'D':D48size,'Rphi':comb48['Rphi'],'R2':comb48['R2'],'RJ':comb48['RJ'],'Rfull':comb48['Rfull'],'Z':comb48['Z'],'Ea':comb48['Ea'],'target':comb48['target'],'Cfull':comb48['Cfull'],'EC_levels':comb48['EC'],'gain':float(R48current-R48new),'decimal_Rphi':str(R48new),'decimal_current95':str(R48current),'decimal_delta':str(R48current-R48new)}},'factors':{'D3':{'D':len(D3),'Rphi':st3['Rphi']},'D24':{'D':len(D24),'Rphi':st24['Rphi']},'D27':{'D':len(D27),'Rphi':st27['Rphi']}},'cosets':{'t0':{'D':len(D21),'Z':st0['Z'],'Rphi':st0['Rphi']},'tplus':{'D':len(Dp),'Z':stp['Z'],'Rphi':stp['Rphi']},'tminus':{'D':len(Dm),'Z':stm['Z'],'Rphi':stm['Rphi']}},'hitting':'triangular block theorem: rows alpha(top7),beta(bottom): codeword B-part=beta K_B+alpha U, A-part=alpha K21. alpha!=0 => alpha K21 hits (K21 bad0); alpha=0,beta!=0 => beta K_B hits (K_B=D3/D24/D27 factors hit0). Therefore bad0 over all 7^rank-1 nonzero for rank8/15/16.','D_size_formula':'sum_y |coset21(-Uy)|; sizes t0=7721,t±=7517; counts D3/D24/D27 column categories -> exact D sizes','method':'rank1 U=t*⊗w; exact coset formula Rphi=R_Bbase+sum p_B R21coset; full EC concat B base + weighted A coset EC; Z/Ea/Cfull weighted exact; direct n24 D rebuilt; n45/n48 huge D sizes exact coset breakdown; Decimal120 exact.'}
json.dump(out,open(os.path.join(OUT,'02_validation.json'),'w'),indent=1)
print('VALIDATION SAVED',flush=True)
