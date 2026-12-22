#!/usr/bin/env python3
"""Phase 89: compute/verify additive n51=n21^2⊕n9(Kopt,D47) and n54=n21^2⊕n12(D153)."""
import importlib.util,itertools,json,math,os,time,numpy as np
HERE=os.path.dirname(os.path.dirname(os.path.abspath(__file__)));OUT=os.path.join(HERE,'outputs');os.makedirs(OUT,exist_ok=True);ROOT=os.path.abspath(os.path.join(HERE,'..','..','..','..'))
path=os.path.join(ROOT,'runs/phase72/pod_e_entropy/members/c7-e-w1/scripts/n21_lib.py');spec=importlib.util.spec_from_file_location('n21lib',path);lib=importlib.util.module_from_spec(spec);spec.loader.exec_module(lib)
U=lib.U1;LN=lib.LN1U;P=7
K21=np.array([[1,0,0,0,0,0,1,0,0,0,0,0,0,0,5,0,1,0,4,3,5],[0,1,0,0,0,0,3,0,0,0,0,0,0,0,0,0,6,3,0,2,0],[0,0,1,0,0,0,0,0,2,0,5,0,0,4,0,6,0,0,0,0,2],[0,0,0,1,0,2,0,0,0,0,0,0,0,0,3,0,0,2,0,0,0],[0,0,0,0,1,0,0,0,0,2,0,0,4,0,0,2,6,1,0,0,0],[0,0,0,0,0,0,0,1,4,0,0,0,0,1,0,5,0,0,0,0,0],[0,0,0,0,0,0,0,0,0,0,0,1,0,0,0,0,5,3,0,0,0]],dtype=np.int64)
K9=np.array([[1,4,0,5,0,6,1,3,1],[0,0,1,0,0,3,0,2,6],[0,0,0,0,1,3,5,6,4]],dtype=np.int64)
K12=np.array([[1,0,0,0,2,2,0,0,0,3,0,0],[0,1,0,0,0,0,2,5,4,0,0,4],[0,0,1,0,0,0,4,0,5,0,0,0],[0,0,0,1,0,4,6,5,6,0,2,0]],dtype=np.int64)
def stats(D,wt,n):
 w=U**wt.astype(float);Z=float(w.sum());r=w/Z;Ea=float(np.sum(r*wt));target=Ea*LN;Cfull=float(np.sum(r*r));Dc=np.ascontiguousarray(D);idx=np.argsort(Dc.view(np.dtype((np.void,n))).ravel(),kind='stable');Ds=Dc[idx];wk=r[idx];EC=np.zeros(n);EC2=np.zeros(n);Eneg=np.zeros(n);Ephi=np.zeros(n);diff=np.zeros(len(Ds)-1,dtype=bool);prev=np.array([0],dtype=np.int64)
 for i in range(n):
  diff|=(Ds[1:,i]!=Ds[:-1,i]);ch=np.r_[0,1+np.flatnonzero(diff)];cw=np.add.reduceat(wk,ch)
  if i==0:gm=np.array([1.0]);pi=np.zeros(len(cw),dtype=np.int64)
  else:gm=np.add.reduceat(wk,prev);pi=np.searchsorted(prev,ch,side='right')-1
  C=np.bincount(pi,weights=cw*cw,minlength=len(gm))/(gm*gm);EC[i]=float(np.sum(gm*C));EC2[i]=float(np.sum(gm*C*C));Eneg[i]=float(np.sum(gm*(-np.log(C))));Ephi[i]=float(np.sum(gm*lib.phi_fast(C)));prev=ch
 return {'D':len(D),'Z':Z,'Ea':Ea,'target':target,'Cfull':Cfull,'EC':EC,'EC2':EC2,'Elog':Eneg,'Ephi':Ephi,'Rphi':float(Ephi.sum()-target),'R2':float(Eneg.sum()-target),'RJ':float(-np.sum(np.log(EC))-target),'Rfull':float(-math.log(Cfull)-target)}
def signed(k):D=np.array(list(itertools.product((0,1,6),repeat=k)),dtype=np.int8);return D,(D!=0).sum(axis=1).astype(np.int8)
def buildDgen(K):
 M=np.asarray(K,dtype=np.float32)%7;r,n=M.shape;s=n//2;Dl,wl=signed(s);Dr,wr=signed(n-s);POW=(7**np.arange(r-1,-1,-1)).astype(np.int32);sl=np.rint(Dl.astype(np.float32)@M[:,:s].T).astype(np.int32)%7;kl=(sl*POW).sum(axis=1);sr=np.rint(Dr.astype(np.float32)@M[:,s:].T).astype(np.int32)%7;kr=((7-sr)%7*POW).sum(axis=1);ol=np.argsort(kl,kind='stable');orr=np.argsort(kr,kind='stable');ksl=kl[ol];ksr=kr[orr];common=np.intersect1d(ksl,ksr);li0=np.searchsorted(ksl,common,'left');li1=np.searchsorted(ksl,common,'right');ri0=np.searchsorted(ksr,common,'left');ri1=np.searchsorted(ksr,common,'right');na=(li1-li0).astype(np.int64);nb=(ri1-ri0).astype(np.int64);counts=na*nb;tot=int(counts.sum());grp=np.repeat(np.arange(len(common)),counts);starts=np.cumsum(counts)-counts;pos=np.arange(tot,dtype=np.int64)-np.repeat(starts,counts);nbg=nb[grp];ai=ol[li0[grp]+pos//nbg];bi=orr[ri0[grp]+pos%nbg];D=np.hstack([Dl[ai],Dr[bi]]).astype(np.uint8);wt=(wl[ai].astype(np.int16)+wr[bi].astype(np.int16)).astype(np.uint8);return D,wt
def hitgen(K):
 Kf=np.asarray(K,dtype=np.float32)%7;r=K.shape[0];CO=np.array(list(itertools.product(range(7),repeat=r)),dtype=np.int8);CO=CO[np.any(CO!=0,axis=1)];V=np.rint(CO.astype(np.float32)@Kf).astype(np.int32)%7;return int(np.sum(~np.any((V==3)|(V==4),axis=1)))
# factors
rec21=lib.evaluate(K21,use_cache=False);D21,wt21=lib.buildD(rec21['K']);st21=stats(D21,wt21,21)
D9,wt9=buildDgen(K9);st9=stats(D9,wt9,9);D12,wt12=buildDgen(K12);st12=stats(D12,wt12,12)
print('n21',{k:st21[k] for k in ['D','Z','Ea','target','Cfull','Rphi','R2','RJ','Rfull']},'hit',rec21['hit_bad'],flush=True)
print('n9 Kopt',{k:st9[k] for k in ['D','Z','Ea','target','Cfull','Rphi','R2','RJ','Rfull']},'hit',hitgen(K9),flush=True)
print('n12',{k:st12[k] for k in ['D','Z','Ea','target','Cfull','Rphi','R2','RJ','Rfull']},'hit',hitgen(K12),flush=True)
# direct M21 x D9 (n30) and M21 x D12 (n33)
t0=time.time();D30=np.hstack([np.repeat(D21,len(D9),axis=0),np.tile(D9,(len(D21),1))]).astype(np.uint8);wt30=(wt21[:,None].astype(np.int16)+wt9[None,:].astype(np.int16)).reshape(-1).astype(np.uint8);st30=stats(D30,wt30,30);print('direct n30 M+n9 D',st30['D'],{k:st30[k] for k in ['Z','Ea','target','Cfull','Rphi','R2','RJ','Rfull']},'sec',round(time.time()-t0,2),flush=True)
t0=time.time();D33=np.hstack([np.repeat(D21,len(D12),axis=0),np.tile(D12,(len(D21),1))]).astype(np.uint8);wt33=(wt21[:,None].astype(np.int16)+wt12[None,:].astype(np.int16)).reshape(-1).astype(np.uint8);st33=stats(D33,wt33,33);print('direct n33 M+n12 D',st33['D'],{k:st33[k] for k in ['Z','Ea','target','Cfull','Rphi','R2','RJ','Rfull']},'sec',round(time.time()-t0,2),flush=True)
# additive M2, n51, n54
def add(parts):
 n=sum(p['n'] for p in parts);rank=sum(p['rank'] for p in parts);D=1
 for p in parts:D*=p['D']
 Rphi=sum(p['Rphi'] for p in parts);R2=sum(p['R2'] for p in parts);RJ=sum(p['RJ'] for p in parts);Rfull=sum(p['Rfull'] for p in parts);Ea=sum(p['Ea'] for p in parts);target=sum(p['target'] for p in parts);Cfull=1;Z=1
 for p in parts:Cfull*=p['Cfull'];Z*=p['Z']
 return {'n':n,'rank':rank,'D':D,'Z':Z,'Rphi':Rphi,'R2':R2,'RJ':RJ,'Rfull':Rfull,'Ea':Ea,'target':target,'Cfull':Cfull,'gap':Rphi-R2,'per_symbol':Rphi/n}
M={'n':21,'rank':7,'D':st21['D'],'Z':st21['Z'],'Rphi':st21['Rphi'],'R2':st21['R2'],'RJ':st21['RJ'],'Rfull':st21['Rfull'],'Ea':st21['Ea'],'target':st21['target'],'Cfull':st21['Cfull']}
N9={'n':9,'rank':3,'D':st9['D'],'Z':st9['Z'],'Rphi':st9['Rphi'],'R2':st9['R2'],'RJ':st9['RJ'],'Rfull':st9['Rfull'],'Ea':st9['Ea'],'target':st9['target'],'Cfull':st9['Cfull']}
N12={'n':12,'rank':4,'D':st12['D'],'Z':st12['Z'],'Rphi':st12['Rphi'],'R2':st12['R2'],'RJ':st12['RJ'],'Rfull':st12['Rfull'],'Ea':st12['Ea'],'target':st12['target'],'Cfull':st12['Cfull']}
M2=add([M,M]);n51=add([M,M,N9]);n54=add([M,M,N12]);n30add=add([M,N9]);n33add=add([M,N12])
print('M2',M2);print('n51',n51);print('n54',n54,flush=True)
print('direct additivity diffs n30',st30['Rphi']-n30add['Rphi'],st30['R2']-n30add['R2'],'n33',st33['Rphi']-n33add['Rphi'],st33['R2']-n33add['R2'],flush=True)
# margins additive
beta=[-0.942052341731368,-0.9785199086074096,2.8857124840418833,-1.943660142410515]
def margin(st):return float(beta[0]*st['D']*0+beta[0]*len(st['EC'])+beta[1]*(-st['Elog'].sum())+beta[2]*st['EC'].sum()+beta[3]*st['EC2'].sum()-st['target'])
m21=margin(st21);m9=margin(st9);m12=margin(st12);print('margins factors',m21,m9,m12,'M2',2*m21,'n51',2*m21+m9,'n54',2*m21+m12,flush=True)
# Iq additive
ln7=math.log(7);iq=lambda st: (len(st['EC'])-int(round((len(st['EC'])-math.log2(st['D'])/math.log2(3))*0))) if False else 0
def Im(st,r):return (len(st['EC'])-r)*ln7-math.log(st['Z'])-st['target']
i21=Im(st21,7);i9=Im(st9,3);i12=Im(st12,4);print('Iq factors',i21,i9,i12,'M2',2*i21,'n51',2*i21+i9,'n54',2*i21+i12,'ratios', (2*i21)/M2['Rphi'],(2*i21+i9)/n51['Rphi'],(2*i21+i12)/n54['Rphi'],flush=True)
# read Phase79 M2 reference
p79=os.path.join(ROOT,'runs/phase79/pod_s_spectral/w3_n42_n45_n48/outputs/01_products79.json');ref=json.load(open(p79))['products']['n42'];print('Phase79 M2 ref',{k:ref.get(k) for k in ['D','rank','Rphi','R2','RJ','Rfull','Ea','target','Cfull','Z','gap','per_symbol']},flush=True)
out={'factors':{'n21':{k:(v.tolist() if hasattr(v,'tolist') else v) for k,v in st21.items()},'n9':{k:(v.tolist() if hasattr(v,'tolist') else v) for k,v in st9.items()},'n12':{k:(v.tolist() if hasattr(v,'tolist') else v) for k,v in st12.items()}},'hitting_factors':{'n21':rec21['hit_bad'],'n9':hitgen(K9),'n12':hitgen(K12)},'direct':{'n30_M_n9':{k:(v.tolist() if hasattr(v,'tolist') else v) for k,v in st30.items()},'n33_M_n12':{k:(v.tolist() if hasattr(v,'tolist') else v) for k,v in st33.items()}},'M2':M2,'n51':n51,'n54':n54,'margins':{'n21':m21,'n9':m9,'n12':m12,'M2':2*m21,'n51':2*m21+m9,'n54':2*m21+m12},'Iq':{'n21':i21,'n9':i9,'n12':i12,'M2':2*i21,'n51':2*i21+i9,'n54':2*i21+i12,'ratio_n51':(2*i21+i9)/n51['Rphi'],'ratio_n54':(2*i21+i12)/n54['Rphi']},'phase79_M2_ref':ref,'method':'direct MITM/trie factors n21,n9,n12; direct Cartesian product stats n30=M+n9 (D362,887) and n33=M+n12(D1,181,313); M2/n51/n54 D too large for direct, exact additive theorem+product hitting theorem factors bad0; EC/Elog/Ephi concat, sums/products as listed.'}
with open(os.path.join(OUT,'01_n51_n54.json'),'w') as f:json.dump(out,f,indent=2)
print('done')
