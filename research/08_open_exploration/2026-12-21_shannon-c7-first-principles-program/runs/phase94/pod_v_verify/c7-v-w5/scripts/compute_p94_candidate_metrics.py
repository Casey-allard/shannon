import numpy as np,os,sys,json,time
from decimal import Decimal,getcontext
from collections import Counter
D88='/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase88/pod_v_verify/c7-v-w5'; prefix=open(D88+'/scripts/audit_p88_kopt_decimal_propagation.py').read(); prefix=prefix[:prefix.index('K21=')]
exec(prefix) # defines phi_dec, then reset precision
getcontext().prec=240
c=Decimal('0.900968867902419126236102319507445051165919162131857150053562423199432420427939')
for _ in range(14):
 f=8*c**3-4*c**2-4*c+1; fp=24*c**2-8*c-4; c=c-f/fp
u=Decimal(1)/(2*c); ln1u=(2*c).ln()
W=os.path.dirname(os.path.dirname(os.path.abspath(__file__))); D=np.load(W+'/outputs/candidate_n30_D.npy'); print('loaded D',D.shape,'prec',getcontext().prec,flush=True)
n=D.shape[1]; wt=np.sum(D!=0,axis=1).astype(np.int64); cw=Counter(map(int,wt)); ws=sorted(cw); powu={w:u**w for w in ws}; Z=sum((Decimal(cw[w])*powu[w] for w in ws),Decimal(0)); qw={w:powu[w]/Z for w in ws}; Ea=sum((Decimal(cw[w])*w*qw[w] for w in ws),Decimal(0)); target=Ea*ln1u; Cfull=sum((Decimal(cw[w])*qw[w]*qw[w] for w in ws),Decimal(0)); Rfull=-Cfull.ln()-target; HminusL=Z.ln(); qarr=[qw[int(w)] for w in wt]
print('Z',Z,'Ea',Ea,'target',target,'Cfull',Cfull,'Rfull',Rfull,'HminusL',HminusL,'distinct weights',len(ws),flush=True)
EC=[]; El=[]; Ep=[]; code=np.zeros(len(D),dtype=np.int64); t0=time.time(); done_singleton=False
for i in range(n):
 if done_singleton: EC.append(Decimal(1)); El.append(Decimal(0)); Ep.append(Decimal(0)); continue
 uq,inv,cnt=np.unique(code,return_inverse=True,return_counts=True); ng=len(uq)
 if ng==len(D):
  EC.append(Decimal(1)); El.append(Decimal(0)); Ep.append(Decimal(0)); code=code*7+D[:,i].astype(np.int64); done_singleton=True; print('level',i,'ALL SINGLETON',round(time.time()-t0,2),flush=True); continue
 nonmask=cnt[inv]>1; nnon=int(np.sum(~nonmask)); single_mass=sum((Decimal(int(np.sum(~nonmask & (wt==w))))*qw[w] for w in ws),Decimal(0))
 # aggregate rows of non-singleton groups sorted by inv
 idx=np.nonzero(nonmask)[0]; order=idx[np.argsort(inv[idx],kind='stable')]; gids=inv[order]; digs=D[order,i]; ec=Decimal(0); en=Decimal(0); ep=Decimal(0); st=0; L=len(order)
 for k in range(L+1):
  if k==L or gids[k]!=gids[st]:
   # process group st:k-1
   m0=Decimal(0); m1=Decimal(0); m6=Decimal(0)
   for z in range(st,k):
    dg=digs[z]; q=qarr[int(order[z])]
    if dg==0: m0+=q
    elif dg==1: m1+=q
    else: m6+=q
   gm=m0+m1+m2 if False else m0+m1+m6; C=(m0*m0+m1*m1+m6*m6)/(gm*gm)
   ec+=gm*C
   if (m0>0)+(m1>0)+(m6>0)>1:
    en+=gm*(-C.ln()); ep+=gm*phi_dec(C)
   st=k
 ec+=single_mass; EC.append(ec); El.append(en); Ep.append(ep); print('level',i,'groups',ng,'non-single',int(np.sum(cnt>1)),'rows_non',L,'sec',round(time.time()-t0,2),flush=True)
 code=code*7+D[:,i].astype(np.int64)
R2=sum(El,Decimal(0))-target; Rphi=sum(Ep,Decimal(0))-target; RJ=-sum((x.ln() for x in EC),Decimal(0))-target
print('FINAL DEC240',flush=True)
for k,v in [('Z',Z),('Ea',Ea),('target',target),('Cfull',Cfull),('R2',R2),('Rphi',Rphi),('RJ',RJ),('Rfull',Rfull),('HminusL',HminusL)]: print(k,str(v),flush=True)
out={'prec':240,'Z':str(Z),'Ea':str(Ea),'target':str(target),'Cfull':str(Cfull),'R2':str(R2),'Rphi':str(Rphi),'RJ':str(RJ),'Rfull':str(Rfull),'HminusL':str(HminusL),'EC':[str(x) for x in EC],'Elog':[str(x) for x in El],'Ephi':[str(x) for x in Ep],'hist':{str(k):v for k,v in sorted(cw.items())},'seconds':time.time()-t0}
json.dump(out,open(W+'/outputs/independent_phase94_candidate_decimal240.json','w'),indent=1)
