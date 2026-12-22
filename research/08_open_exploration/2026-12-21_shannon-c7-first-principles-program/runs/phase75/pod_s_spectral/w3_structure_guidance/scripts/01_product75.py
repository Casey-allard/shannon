#!/usr/bin/env python3
"""Phase 75: n21new D7633 structure, n24=M⊕L3 direct product verification, additive landscape/bounds."""
import importlib.util,itertools,json,math,os,time,numpy as np
HERE=os.path.dirname(os.path.dirname(os.path.abspath(__file__)));OUT=os.path.join(HERE,'outputs');os.makedirs(OUT,exist_ok=True)
ROOT=os.path.abspath(os.path.join(HERE,'..','..','..','..'))
path=os.path.join(ROOT,'runs/phase72/pod_e_entropy/members/c7-e-w1/scripts/n21_lib.py');spec=importlib.util.spec_from_file_location('n21lib',path);lib=importlib.util.module_from_spec(spec);spec.loader.exec_module(lib)
P=7;U=lib.U1;LN=lib.LN1U;ln7=math.log(7)
K=np.array([[1,0,0,0,0,0,0,1,0,0,4,0,2,0,1,5,0,0,0,3,0],[0,1,0,0,0,0,0,3,0,0,0,0,0,0,6,0,0,0,3,2,0],[0,0,1,0,0,0,0,0,0,0,0,3,5,0,0,0,0,5,0,0,0],[0,0,0,1,0,0,0,0,4,3,0,4,0,0,6,0,2,0,6,0,1],[0,0,0,0,1,0,2,0,0,0,0,0,0,0,0,3,0,0,2,0,0],[0,0,0,0,0,1,0,0,2,0,0,2,0,0,0,0,0,0,0,0,4],[0,0,0,0,0,0,0,0,0,0,0,0,0,1,5,0,0,0,3,0,0]],dtype=np.int64)
rec=lib.evaluate(K,use_cache=False);print('base',{k:rec[k] for k in ['D','Z','E_a','target','C_full','R_phi','R2','R_J','R_full','hit_bad','pivots']},flush=True)
D,wt=lib.buildD(rec['K']);n=21
# generic overflow-free lexsort stats for n up to 24
def stats(D,wt,n,order=None,phi_fast=True):
 ds=D[:,order] if order is not None else D;w=U**wt.astype(float);Z=float(w.sum());r=w/Z;Ea=float(np.sum(r*wt));target=Ea*LN;Cfull=float(np.sum(r*r));idx=np.lexsort(ds.T[::-1]);Ds=ds[idx];wk=r[idx];EC=np.zeros(n);EC2=np.zeros(n);Eneg=np.zeros(n);Ephi=np.zeros(n);Epnz=np.zeros(n);diff=np.zeros(len(Ds)-1,dtype=bool);prev=np.array([0],dtype=np.int64)
 for i in range(n):
  diff|=(Ds[1:,i]!=Ds[:-1,i]);ch=np.r_[0,1+np.flatnonzero(diff)];cw=np.add.reduceat(wk,ch)
  if i==0:gm=np.array([1.0]);pi=np.zeros(len(cw),dtype=np.int64)
  else:gm=np.add.reduceat(wk,prev);pi=np.searchsorted(prev,ch,side='right')-1
  C=np.bincount(pi,weights=cw*cw,minlength=len(gm))/(gm*gm);EC[i]=float(np.sum(gm*C));EC2[i]=float(np.sum(gm*C*C));Eneg[i]=float(np.sum(gm*(-np.log(C))));Ephi[i]=float(np.sum(gm*(lib.phi_fast(C) if phi_fast else lib.phi7_vec(C))))
  cwnz=np.add.reduceat(wk*(Ds[:,i]!=0),ch);Epnz[i]=float(np.sum(np.bincount(pi,weights=cwnz,minlength=len(gm))));prev=ch
 h=Ephi-Epnz*LN
 return {'D':len(ds),'Z':Z,'Ea':Ea,'target':target,'Cfull':Cfull,'EC':EC,'EC2':EC2,'Elog':Eneg,'Ephi':Ephi,'Epnz':Epnz,'h':h,'gap':Ephi-Eneg,'Rphi':float(Ephi.sum()-target),'R2':float(Eneg.sum()-target),'RJ':float(-np.sum(np.log(EC))-target),'Rfull':float(-math.log(Cfull)-target)}
ex=stats(D,wt,21);print('EC',ex['EC']);print('Elog',ex['Elog']);print('Ephi',ex['Ephi']);print('gap',ex['gap'],'sum',ex['gap'].sum());print('h',ex['h'],'sum',ex['h'].sum());print('Epnz',ex['Epnz']);print('sumEC',ex['EC'].sum(),'sumEC2',ex['EC2'].sum(),'sumElog',ex['Elog'].sum(),'sumEphi',ex['Ephi'].sum())
beta=[-0.942052341731368,-0.9785199086074096,2.8857124840418833,-1.943660142410515];sumln=-float(ex['Elog'].sum());margin=float(beta[0]*21+beta[1]*sumln+beta[2]*float(ex['EC'].sum())+beta[3]*float(ex['EC2'].sum())-rec['target']);print('sumln',sumln,'b* margin',margin)
Iq=(21-7)*ln7-math.log(rec['Z'])-rec['target'];print('Iq',Iq,'ratio',Iq/rec['R_phi'])
# ranks & sign stabilizer pivot logic
def rank7(M):
 M=np.array(M,dtype=int)%7;r=0
 for c in range(M.shape[1]):
  p=next((i for i in range(r,M.shape[0]) if M[i,c]%7),None)
  if p is None:continue
  M[[r,p]]=M[[p,r]];inv=pow(int(M[r,c]),-1,7);M[r]=M[r]*inv%7
  for i in range(M.shape[0]):
   if i!=r and M[i,c]%7:M[i]=(M[i]-M[i,c]*M[r])%7
  r+=1
 return r
RK=np.array(rec['K'],dtype=np.int64);piv=rec['pivots'];free=[c for c in range(21) if c not in piv];ranks={'rank':7,'A9':rank7(RK[:,:9]),'B12':rank7(RK[:,9:]),'A10':rank7(RK[:,:10]),'B11':rank7(RK[:,10:])};print('ranks',ranks,'piv',piv,'free',free)
stab=0
for mask in range(1<<7):
 ep=[-1 if (mask>>i)&1 else 1 for i in range(7)];eps=[None]*21
 for i,c in enumerate(piv):eps[c]=ep[i]
 ok=True
 for j in free:
  vals=[ep[rr] for rr in range(7) if RK[rr,j]%7]
  if vals:
   if len(set(vals))>1:ok=False;break
   eps[j]=vals[0]
 if not ok:continue
 A=np.diag(ep)%7
 if np.array_equal((A@RK)%7,(RK*np.array(eps))%7):stab+=1
print('sign stab',stab,'orbit',(1<<21)//stab)
# L stats
D3all=np.array(list(itertools.product((0,1,6),repeat=3)),dtype=np.int8);Lrow=np.array([[1,2,3]],dtype=np.int64);DL=D3all[np.all((D3all@Lrow.T)%7==0,axis=1)];wtL=np.sum(DL!=0,axis=1).astype(np.int8);stL=stats(DL,wtL,3,phi_fast=False);print('L',{k:stL[k] for k in ['D','Z','Ea','target','Cfull','Rphi','R2','RJ','Rfull']})
# product D24 = D21 x D_L (first21 then3)
D24=np.hstack([np.repeat(D,3,axis=0),np.tile(DL,(len(D),1))]).astype(np.int8);wt24=(wt[:,None].astype(int)+wtL[None,:].astype(int)).reshape(-1).astype(np.int8)
t0=time.time();st24=stats(D24,wt24,24);print('n24',{k:st24[k] for k in ['D','Z','Ea','target','Cfull','Rphi','R2','RJ','Rfull']},'sec',time.time()-t0,flush=True)
print('addcheck Rphi',st24['Rphi']-(rec['R_phi']+stL['Rphi']),'R2',st24['R2']-(rec['R2']+stL['R2']))
# EC concat comparison
print('EC concat diff',np.max(np.abs(st24['EC']-np.r_[ex['EC'],stL['EC']])))
# additive factors actual values
N={'name':'N=n18new','n':18,'Rphi':0.8201487036600299,'R2':0.5210083565049737,'D':2069,'per':0.045563816870}
M={'name':'M=n21new','n':21,'Rphi':rec['R_phi'],'R2':rec['R2'],'D':len(D),'per':rec['R_phi']/21}
Lf={'name':'L=H3','n':3,'Rphi':stL['Rphi'],'R2':stL['R2'],'D':3,'per':stL['Rphi']/3}
F={'name':'F=n6min','n':6,'Rphi':0.2968474043413578,'R2':0.17195478994956304,'D':11,'per':0.2968474043413578/6}
C={'name':'C=n9C1','n':9,'Rphi':0.429682791149131,'R2':0.2614514876514813,'D':41,'per':0.429682791149131/9}
B={'name':'B=n15final','n':15,'Rphi':0.6874849560509868,'R2':0.425035448063415,'D':563,'per':0.6874849560509868/15}
A={'name':'A=n12new','n':12,'Rphi':0.5590882802896164,'R2':0.3340663669789663,'D':153,'per':0.5590882802896164/12}
def prod(a,b):
 return {'name':a['name']+'+'+b['name'],'n':a['n']+b['n'],'D':a['D']*b['D'],'Rphi':a['Rphi']+b['Rphi'],'R2':a['R2']+b['R2'],'per':(a['Rphi']+b['Rphi'])/(a['n']+b['n'])}
variants={'n24_M_L':prod(M,Lf),'n27_M_F':prod(M,F),'n30_M_C':prod(M,C),'n42_M2':{'name':'M+M','n':42,'D':M['D']**2,'Rphi':2*M['Rphi'],'R2':2*M['R2'],'per':2*M['Rphi']/42}}
print('variants',variants)
# b* margins known factors: N .767503866191,F .296565517517,L .152485126292; M computed margin; n24=M+L
print('n24 b*margin additive',margin+0.15248512629195493)
out={'K':rec['K'],'pivots':piv,'free_cols':free,'ranks':ranks,'base':{k:rec[k] for k in ['D','Z','E_a','target','C_full','R_phi','R2','R_J','R_full','hit_bad']},'extra':{'EC':ex['EC'].tolist(),'EC2':ex['EC2'].tolist(),'Elog':ex['Elog'].tolist(),'Ephi':ex['Ephi'].tolist(),'Epnz':ex['Epnz'].tolist(),'h':ex['h'].tolist(),'gap':ex['gap'].tolist(),'sumln':sumln,'bstar_margin':margin,'Iq':Iq,'Iq_ratio':Iq/rec['R_phi']},'sign_stab':stab,'sign_orbit':(1<<21)//stab,'L_stats':{k:(v.tolist() if hasattr(v,'tolist') else v) for k,v in stL.items() if k in ['D','Z','Ea','target','Cfull','Rphi','R2','RJ','Rfull','EC','Elog','Ephi','h']},'n24_direct':{k:(v.tolist() if hasattr(v,'tolist') else v) for k,v in st24.items()},'variants':variants,'n24_bstar_margin_additive':margin+0.15248512629195493,'old_n24':{'Rphi':1.1169961080013877,'D':22759,'R2':.6929631464545368}}
with open(os.path.join(OUT,'01_product75.json'),'w') as f:json.dump(out,f,indent=2)
print('done')
