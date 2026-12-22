#!/usr/bin/env python3
"""Phase 71: n18 D2069 D2069 structure via n18_lib, EC/Elog/Ephi/EC2/Epnz/h/gap, b* margin, sign stabilizer, local single-entry probe."""
import importlib.util,itertools,json,math,os,time,numpy as np
HERE=os.path.dirname(os.path.dirname(os.path.abspath(__file__)));OUT=os.path.join(HERE,'outputs');os.makedirs(OUT,exist_ok=True)
ROOT=os.path.abspath(os.path.join(HERE,'..','..','..','..'))
path=os.path.join(ROOT,'runs/phase69/pod_e_entropy/members/c7-e-w2/scripts/n18_lib.py')
spec=importlib.util.spec_from_file_location('n18lib',path);lib=importlib.util.module_from_spec(spec);spec.loader.exec_module(lib)
P=7;U=lib.U1;LN=lib.LN1U;ln7=math.log(7)
K=np.array([[1,0,0,0,0,0,1,0,4,0,0,0,3,5,2,1,0,0],[0,1,0,0,0,0,3,0,0,0,0,3,2,0,0,6,0,0],[0,0,1,0,2,0,0,0,0,0,0,2,0,3,0,0,0,0],[0,0,0,1,0,0,0,5,0,0,3,0,0,0,0,0,0,5],[0,0,0,0,0,1,0,0,0,0,0,0,0,0,5,0,5,3],[0,0,0,0,0,0,0,0,0,1,0,3,0,0,0,5,0,0]],dtype=np.int64)
piv=[0,1,2,3,5,9];free=[c for c in range(18) if c not in piv];print('piv',piv,'free',free)
rec=lib.evaluate(K);print('base',{k:rec[k] for k in ['D','Z','E_a','target','R_phi','R2','R_J','R_full','C_full']},flush=True)
D,wt=lib.buildD(rec['K']);w=lib.U_POW[wt.astype(np.int64)];Z=float(w.sum());r=w/Z;n=18
# compute extra EC2, Epnz via same keys/grouping as lib.stats_from_D
pows=(7**np.arange(n-1,-1,-1)).astype(np.int64);keys_all=D[:,:n].astype(np.int64)@pows;order=np.argsort(keys_all,kind='stable');keys=keys_all[order];wk=r[order]
EC=np.array(rec['EC']);Elog=np.array(rec['Eneg']);Ephi=np.array(rec['Ephi']);EC2=np.zeros(n);Epnz=np.zeros(n)
for i in range(n):
 div_child=int(7**(n-1-i));cc=keys//div_child;ch_start=np.flatnonzero(np.r_[True,cc[1:]!=cc[:-1]]);cw=np.add.reduceat(wk,ch_start)
 if i==0:
  gm=np.array([1.0]);parent_idx=np.zeros(len(cw),dtype=np.int64)
 else:
  div_parent=int(7**(n-i));pc=keys//div_parent;pstart=np.flatnonzero(np.r_[True,pc[1:]!=pc[:-1]]);gm=np.add.reduceat(wk,pstart);parent_idx=np.searchsorted(pstart,ch_start,side='right')-1
 sumsq=np.bincount(parent_idx,weights=cw*cw,minlength=len(gm));C=sumsq/(gm*gm);EC2[i]=float(np.sum(gm*C*C))
 # symbol digit at level i = cc % 7 ; mass nonzero
 sym=cc[ch_start]%7;massnz=np.bincount(parent_idx,weights=cw*(sym!=0),minlength=len(gm));Epnz[i]=float(np.sum(massnz))
# Epnz formula for i>0: sum gm * massnz/gm = sum massnz =1? Wait Epnz expectation conditional mass; should sum over parents gm * (massnz/gm)=sum massnz. For i=0 gm=1,massnz=1-p0 = nonzero probability. So Epnz array = sum massnz each level total nonzero probability. Our expression for len(gm)==1 same sum; for >1 sum gm*(massnz/gm)=sum massnz. correct.
# h = Ephi - Epnz*LN
Ephi=np.array(rec['Ephi']);Elog=np.array(rec['Eneg']);h=Ephi-Epnz*LN
Ephi=np.array(Ephi);Elog=np.array(Elog);gap=Ephi-Elog
print('EC',EC);print('Elog',Elog);print('Ephi',Ephi);print('gap',gap,'sum',sum(gap));print('Epnz',Epnz);print('h',h,'sum',sum(h));print('sumElog',sum(Elog),'sumEphi',sum(Ephi))
# b* margin
beta=[-0.942052341731368,-0.9785199086074096,2.8857124840418833,-1.943660142410515]
sumln=-float(np.sum(Elog));margin=float(beta[0]*18+beta[1]*sumln+beta[2]*sum(EC)+beta[3]*sum(EC2)-rec['target']);print('sumln',sumln,'margin',margin)
Iq=(18-6)*ln7-rec['Z'] if False else (18-6)*ln7-math.log(rec['Z'])-rec['target'];print('Iq',Iq,'ratio',Iq/rec['R_phi'])
# sign stabilizer: K diag(eps)=A K; A on pivot cols = diag(eps_piv) (K pivot=I); condition row r col j: eps_piv[r]*K[r,j]=K[r,j]*eps_j
stab=[]
for mask in range(1<<6):
 ep=[-1 if (mask>>i)&1 else 1 for i in range(6)]
 eps=[None]*18
 for i,c in enumerate(piv):eps[c]=ep[i]
 ok=True
 for j in free:
  vals=[]
  for r in range(6):
   if K[r,j]%7:
    # K[r,j]*(eps_j-ep[r])=0 mod7 => eps_j=ep[r] as integers ±
    vals.append(ep[r])
  if not vals:continue
  if len(set(vals))>1:ok=False;break
  eps[j]=vals[0]
 if not ok:continue
 # verify all entries mod7
 A=np.diag(ep)%7;lhs=(A@K)%7;rhs=(K*np.array(eps))%7
 if np.array_equal(lhs,rhs):stab.append(tuple(eps))
print('sign stabilizer',len(stab),'orbit',(1<<18)//len(stab),'stabilizers',stab[:4])
# local single-entry probe 60, mutation free entries only; use lib.evaluate on mutated K
rng=np.random.default_rng(71);valid=[];t0=time.time()
for it in range(60):
 KK=K.copy();j=int(rng.choice(free));i=int(rng.integers(0,6));old=int(KK[i,j]);new=int(rng.choice([x for x in range(7) if x!=old]));KK[i,j]=new
 bad=lib.hitting_bad(KK);rr={'trial':it,'entry':[i,j],'old':old,'new':new,'hitting_bad':bad}
 if bad==0:
  try:tr=lib.evaluate(KK,use_cache=False)
  except Exception as e:tr=None
  if tr is not None:
   rr.update({'D':tr['D'],'Rphi':tr['R_phi'],'R2':tr['R2'],'Rfull':tr['R_full']});valid.append(rr);print('VALID',it,i,j,old,'->',new,'D',tr['D'],'Rphi',tr['R_phi'],'R2',tr['R2'],flush=True)
 else:print('invalid',it,'bad',bad,flush=True)
 if time.time()-t0>80:break
out={'base':{k:rec[k] for k in ['D','Z','E_a','target','R_phi','R2','R_J','R_full','C_full']},'extra':{'EC':EC.tolist(),'Elog':Elog.tolist(),'Ephi':Ephi.tolist(),'EC2':EC2.tolist(),'Epnz':Epnz.tolist(),'gap':gap.tolist(),'h':h.tolist(),'sumln':sumln,'bstar_margin':margin,'Iq':Iq,'Iq_ratio':Iq/rec['R_phi']},'sign_stabilizer_count':len(stab),'sign_orbit':(1<<18)//len(stab),'sign_stabilizers':[list(x) for x in stab],'mutations_tried':it+1,'valid_count':len(valid),'valid_mutations':valid,'seconds':round(time.time()-t0,2)}
with open(os.path.join(OUT,'01_n18_probe.json'),'w') as f:json.dump(out,f,indent=2)
print('done valid',len(valid),'tried',it+1,'sec',out['seconds'])
