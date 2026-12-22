import numpy as np,os,sys,json,time,itertools
from decimal import Decimal,getcontext
from collections import Counter
D0='/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs'; W=os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
FN={}; exec(open(os.path.join(os.path.dirname(os.path.abspath(__file__)),'verify_lib_ref.py')).read().split("from collections import Counter")[0],FN)
Dprefix=open(D0+'/phase88/pod_v_verify/c7-v-w5/scripts/audit_p88_kopt_decimal_propagation.py').read(); prefix=Dprefix[:Dprefix.index('K21=')]; exec(prefix); getcontext().prec=240
c=Decimal('0.900968867902419126236102319507445051165919162131857150053562423199432420427939')
for _ in range(14):
 f=8*c**3-4*c**2-4*c+1; fp=24*c*c-8*c-4; c=c-f/fp
u=Decimal(1)/(2*c); ln1u=(2*c).ln()
K12=[[1,0,0,0,2,2,0,0,0,3,0,0],[0,1,0,0,0,0,2,5,4,0,0,4],[0,0,1,0,0,0,4,0,5,0,0,0],[0,0,0,1,0,4,6,5,6,0,2,0]]
K21=[[1,0,0,0,0,0,1,0,0,0,0,0,0,0,5,0,1,0,4,3,2],[0,1,0,0,0,0,3,0,0,0,0,0,0,0,0,0,6,3,0,2,0],[0,0,1,0,0,0,0,0,2,0,5,0,0,4,0,1,0,0,0,0,5],[0,0,0,1,0,2,0,0,0,0,0,0,0,0,3,0,0,2,0,0,0],[0,0,0,0,1,0,0,0,0,5,0,0,4,0,0,5,6,1,0,0,0],[0,0,0,0,0,0,0,1,4,0,0,0,0,1,0,2,0,0,0,0,0],[0,0,0,0,0,0,0,0,0,0,0,1,0,0,0,0,5,3,0,0,0]]
# F2 candidate U single-column best tcode686 j10 c1: U[3,10]=2
U=np.zeros((4,21),dtype=np.int64); U[3,10]=2
K33=np.block([[U,np.array(K12,dtype=np.int64)],[np.array(K21,dtype=np.int64),np.zeros((7,12),dtype=np.int64)]])%7
R,piv,rank=FN['rref'](K33.tolist()); print('K33 rank',rank,'piv',piv,flush=True)
# cosets of K12 among ternary x length12
vals=(0,1,6); X=np.array(list(itertools.product(vals,repeat=12)),dtype=np.int8); syn=np.array([np.array(K12,dtype=np.int64)]); S=(X.astype(np.int64)@np.array(K12,dtype=np.int64).T)%7
targets={'0':(0,0,0,0),'p':(0,0,0,5),'m':(0,0,0,2)}; Xc={}; print('ternary X',X.shape,flush=True)
for lab,t in targets.items():
 mask=np.all(S==np.array(t,dtype=np.int64),axis=1); Xc[lab]=X[mask]; print('coset',lab,'t',t,'size',len(Xc[lab]),'hist',dict(sorted(Counter(int(np.sum(x!=0)) for x in Xc[lab]).items())),flush=True)
D21=FN['mitm_D'](K21); print('D21',len(D21),flush=True); Y21=np.array(D21,dtype=np.int8)
# build D33 rows B-first y21 first then x12 grouped by y[10]
parts=[]; counts={}
for yval,lab in [(0,'0'),(1,'p'),(6,'m')]:
 Yg=Y21[Y21[:,10]==yval]; Xg=Xc[lab]; counts[lab]=len(Yg); Yr=np.repeat(Yg,len(Xg),axis=0); Xr=np.tile(Xg,(len(Yg),1)); parts.append(np.concatenate([Yr,Xr],axis=1)); print('group',lab,'ycount',len(Yg),'rows',len(Yg)*len(Xg),flush=True)
D33=np.concatenate(parts,axis=0); print('D33 rows',len(D33),'counts',counts,flush=True); prod=(D33.astype(np.int64)@K33.T)%7; print('kernel nonzero entries',int(np.sum(prod!=0)),flush=True)
hist=dict(sorted(Counter(int(np.sum(r!=0)) for r in D33).items())); print('hist sum',sum(hist.values()),'hist',hist,flush=True)
# factor brutes + hitting theorem
for lab,K in [('K12',K12),('K21',K21)]:
 rr,tot,bad=FN['brutehit'](K); print('factor',lab,'rank',rr,'nonzero',tot,'bad',bad,flush=True); assert bad==0
print('N33 nonzero coeff theorem',7**rank-1,'bad0',flush=True)
# Decimal exact structured trie
wt_y=np.sum(Y21!=0,axis=1).astype(int); powu={k:u**k for k in range(0,34)}
print('coset weight stats Decimal',flush=True); cos={}
for lab in ['0','p','m']:
 Xg=Xc[lab]; wx=np.sum(Xg!=0,axis=1).astype(int); uw=np.array([powu[int(k)] for k in wx],dtype=object); Zc=sum(uw,Decimal(0)); Z2c=sum((Decimal(int(k))*powu[int(k)]**2 for k in Counter(map(int,wx)).items()),Decimal(0)) if False else sum((powu[int(w)]**2 for w in wx),Decimal(0)); Zwt=sum((Decimal(int(k))*powu[int(k)] for k in wx),Decimal(0)); cos[lab]={'rows':Xg,'Zc':Zc,'Z2c':Z2c,'Zwt':Zwt,'wx':wx,'uw':uw}; print(lab,'Zc',str(Zc)[:50],'Z2c',str(Z2c)[:50],flush=True)
# y weights W_y and marginal trie over y21
labarr=np.array(['0' if v==0 else ('p' if v==1 else 'm') for v in Y21[:,10]],dtype=object); Wy=np.array([powu[int(wt_y[i])]*cos[labarr[i]]['Zc'] for i in range(len(Y21))],dtype=object); Z=sum(Wy,Decimal(0)); HminusL=Z.ln(); p_y=[w/Z for w in Wy]; Ea=sum((p_y[i]*(Decimal(int(wt_y[i]))+cos[labarr[i]]['Zwt']/cos[labarr[i]]['Zc']) for i in range(len(Y21))),Decimal(0)); target=Ea*ln1u; Cfull=sum((powu[int(wt_y[i])]**2*cos[labarr[i]]['Z2c'] for i in range(len(Y21))),Decimal(0))/(Z*Z); Rfull=-Cfull.ln()-target
# generic decimal grouped trie function for rows matrix int and Decimal weights q (normalized or arbitrary; compute conditional contributions Ephi/Elog/EC levels)
def dec_levels(Dm,q):
 N=len(Dm); n=Dm.shape[1]; Ephi=Decimal(0); Elog=Decimal(0); EC=[]; order_sorted=[]
 for i in range(n):
  groups={}
  for r in range(N):
   key=tuple(int(v) for v in Dm[r,:i]); d=int(Dm[r,i]); qq=q[r]
   if key not in groups: groups[key]={}
   groups[key][d]=groups[key].get(d,Decimal(0))+qq
  ep=Decimal(0); el=Decimal(0); ec=Decimal(0)
  for key,mp in groups.items():
   tot=sum(mp.values(),Decimal(0)); C=sum((v*v for v in mp.values()),Decimal(0))/(tot*tot); ec+=tot*C
   if len(mp)>1:
    ep+=tot*phi_dec(C); el+=tot*(-C.ln())
  Ephi+=ep; Elog+=el; EC.append(ec)
 return Ephi,Elog,EC
t=time.time(); Ephi_y,Elog_y,EC_y=dec_levels(Y21,p_y); print('y trie levels sec',round(time.time()-t,2),'Ephi_y',str(Ephi_y)[:50],flush=True)
coslev={}
for lab in ['0','p','m']:
 q=[w/cos[lab]['Zc'] for w in cos[lab]['uw']]; ep,el,ec=dec_levels(Xc[lab],q); coslev[lab]=(ep,el,ec); print('coset',lab,'Ephi',str(ep)[:50],'Elog',str(el)[:50],flush=True)
# suffix weighted by p_y
Ephi_x=sum((p_y[i]*coslev[labarr[i]][0] for i in range(len(Y21))),Decimal(0)); Elog_x=sum((p_y[i]*coslev[labarr[i]][1] for i in range(len(Y21))),Decimal(0)); EC_x=[sum((p_y[i]*coslev[labarr[i]][2][l] for i in range(len(Y21))),Decimal(0)) for l in range(12)]
Rphi=Ephi_y+Ephi_x-target; R2=Elog_y+Elog_x-target; RJ=-sum((x.ln() for x in EC_y),Decimal(0))-sum((x.ln() for x in EC_x),Decimal(0))-target; print('ACTUAL DEC240:',flush=True)
for k,v in [('Z',Z),('Ea',Ea),('target',target),('Cfull',Cfull),('R2',R2),('Rphi',Rphi),('RJ',RJ),('Rfull',Rfull),('HminusL',HminusL)]: print(k,str(v),flush=True)
json.dump({'candidate':'n33 F2 n12xn21 U[3,10]=2 tcode686 single-col best','K33':K33.tolist(),'U':U.tolist(),'rank':rank,'pivots':piv,'D':len(D33),'hist':hist,'counts':counts,'kernel_nonzero':int(np.sum(prod!=0)),'coset_sizes':{l:len(v) for l,v in Xc.items()},'decimal240':{'Z':str(Z),'Ea':str(Ea),'target':str(target),'Cfull':str(Cfull),'R2':str(R2),'Rphi':str(Rphi),'RJ':str(RJ),'Rfull':str(Rfull),'HminusL':str(HminusL),'Ephi_y':str(Ephi_y),'Ephi_x':str(Ephi_x),'Elog_y':str(Elog_y),'Elog_x':str(Elog_x)},'hitting_theorem':{'rank':rank,'nonzero_total':7**rank-1,'bad_theorem':0,'factors':{'K12':{'total':2400,'bad':0},'K21':{'total':823542,'bad':0}},'proof':'rows [[U,K12],[K21,0]], column vector (y,x); coeff(a_x top4,a_y bottom7); x=a_xK12. If a_x!=0 K12 factor brute bad0 gives symbol3/4 in x12 block; if a_x=0 then a_y!=0 K21 factor brute bad0 gives symbol3/4 in y21 block. Thus every nonzero F7^11 coefficient hits → all7^11-1=1977326742 bad0.'}},open(W+'/outputs/independent_phase95_n33_candidate.json','w'),indent=1)
