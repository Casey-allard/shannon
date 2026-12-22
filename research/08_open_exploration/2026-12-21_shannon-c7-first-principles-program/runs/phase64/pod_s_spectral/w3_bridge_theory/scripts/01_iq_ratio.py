#!/usr/bin/env python3
"""Phase 64: compute Iq, Iq/Rphi for known crystals; structural bounds."""
import itertools,json,math,os,numpy as np
OUT=os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),'outputs');os.makedirs(OUT,exist_ok=True)
P=7;ln7=math.log(7);U=1/(2*math.cos(math.pi/7));LN=math.log(1/U)
def base_stats(rows,n):
 K=np.array(rows,dtype=np.int64);Dall=np.array(list(itertools.product((0,1,6),repeat=n)),dtype=np.int16);mask=np.all((Dall@K.T)%7==0,axis=1);D=Dall[mask];w=U**np.sum(D!=0,axis=1).astype(float);Z=float(w.sum());pr=w/Z;a=np.sum(D!=0,axis=1);Ea=float(np.sum(pr*a));target=Ea*LN;Hp=float(-np.sum(pr*np.log(pr)));return {'n':n,'D':len(D),'Z':Z,'logZ':math.log(Z),'Ea':Ea,'target':target,'Hp':Hp}
def rank7(M):
 M=np.array(M,dtype=int)%7;r=0
 for c in range(M.shape[1]):
  piv=next((i for i in range(r,M.shape[0]) if M[i,c]%7),None)
  if piv is None:continue
  M[[r,piv]]=M[[piv,r]];inv=pow(int(M[r,c]),-1,7);M[r]=M[r]*inv%7
  for i in range(M.shape[0]):
   if i!=r and M[i,c]%7:M[i]=(M[i]-M[i,c]*M[r])%7
  r+=1
 return r
K9_0=[[4,5,0,2,5,1,1,0,0],[5,3,4,5,5,6,6,1,1],[0,0,0,0,0,0,1,2,3]]
K9_1=[[6,4,4,4,2,1,3,6,0],[6,6,1,4,2,2,0,3,4],[0,0,0,0,0,0,1,2,3]]
K6=[[0,2,0,6,4,0],[2,2,6,0,2,4]]
recs={}
# n9
for nm,K,target,Rphi,R2 in [('n9_C0',K9_0,1.6495478150368093,0.5164315747914952,0.006290758767102),('n9_C1bestRphi',K9_1,1.7084599282760002,0.42968279113892316,0.2614514876514804)]:
 st=base_stats(K,9);rank=rank7(K);logM=(9-rank)*ln7;Iq=logM-st['logZ']-target
 recs[nm]={'n':9,'rank':rank,'logM':logM,'Z':st['Z'],'logZ':st['logZ'],'target':target,'Rphi':Rphi,'R2':R2,'Iq':Iq,'ratio':Iq/Rphi,'Hp':st['Hp'],'Hp_expected':logM+st['Hp']} # H(p) q=delta is logM, H(Y|X)=Hp
st6=base_stats(K6,6);rank6=rank7(K6);logM6=(6-rank6)*ln7;Iq6=logM6-st6['logZ']-float(np.sum((U**np.sum(np.array(list(itertools.product((0,1,6),repeat=6)),dtype=np.int16)!=0,axis=1)).astype(float)) * 0) # placeholder
# recompute target from stats
# Iq6 = logM6 - logZ6 - target6; target6=Ea*LN from base_stats target
Iq6=logM6-st6['logZ']-st6['target']
recs['n6_K6r_minRphi']={'n':6,'rank':rank6,'logM':logM6,'Z':st6['Z'],'logZ':st6['logZ'],'target':st6['target'],'Rphi':0.296847404346,'R2':0.17195478995,'Iq':Iq6,'ratio':Iq6/0.296847404346,'Hp':st6['Hp'],'Hp_expected':logM6+st6['Hp']}
print('base stats n9/n6',recs)
# n12/n15/n18/n21 direct records known
lnZ12=math.log(3.2418318034649185);Iq12=lambda target:8*ln7-lnZ12-target
new={'n':12,'rank':4,'target':2.372549157898806,'Rphi':0.5590882802896164,'R2':0.3340663669789663,'D':153}
new['logM']=8*ln7;new['logZ']=lnZ12;new['Iq']=new['logM']-lnZ12-new['target'];new['ratio']=new['Iq']/new['Rphi'];recs['n12_D153v2']=new
for nm,Rphi,R2,target in [('n12_D153old',0.565016543052443,0.3432971489908172,2.3758887122106733),('n12_D141perm',0.5692533082091198,0.3415892356811647,2.2449099777066657),('n12_D141id',0.5738991436263476,0.3485998723510422,2.2449099777066657),('n12_D149neg',0.6582381080606776,-0.01231490227476506,2.315123286148564),('n12_D171',0.638258822395037,0.013283064285296131,2.4308904905821866)]:
 rec={'n':12,'rank':4,'logM':8*ln7,'logZ':lnZ12,'target':target,'Rphi':Rphi,'R2':R2,'Iq':Iq12(target),'ratio':Iq12(target)/Rphi};recs[nm]=rec
# H3
H3={'n':3,'rank':1,'logM':2*ln7,'logZ':math.log(1+2*U**3),'target':0.450037047374,'Rphi':0.1524906629536501,'R2':0.08125121108865319};H3['Iq']=H3['logM']-H3['logZ']-H3['target'];H3['ratio']=H3['Iq']/H3['Rphi'];recs['H3']=H3
# n15 new+H3
rec={'n':15,'rank':5,'logM':10*ln7,'logZ':lnZ12+H3['logZ'],'target':new['target']+H3['target'],'Rphi':new['Rphi']+H3['Rphi'],'R2':new['R2']+H3['R2']};rec['Iq']=new['Iq']+H3['Iq'];rec['ratio']=rec['Iq']/rec['Rphi'];recs['n15_new_H3']=rec
# n18 new+n6
rec={'n':18,'rank':6,'logM':12*ln7,'logZ':lnZ12+recs['n6_K6r_minRphi']['logZ'],'target':new['target']+recs['n6_K6r_minRphi']['target'],'Rphi':new['Rphi']+0.296847404346,'R2':new['R2']+0.17195478995};rec['Iq']=new['Iq']+Iq6;rec['ratio']=rec['Iq']/rec['Rphi'];recs['n18_new_n6']=rec
# n21 new+n9C1
rec={'n':21,'rank':7,'logM':14*ln7,'logZ':lnZ12+recs['n9_C1bestRphi']['logZ'],'target':new['target']+recs['n9_C1bestRphi']['target'],'Rphi':new['Rphi']+recs['n9_C1bestRphi']['Rphi'],'R2':new['R2']+recs['n9_C1bestRphi']['R2']};rec['Iq']=new['Iq']+recs['n9_C1bestRphi']['Iq'];rec['ratio']=rec['Iq']/rec['Rphi'];recs['n21_new_n9']=rec
out={'records':recs,'max_ratio':max((r['ratio'],nm) for nm,r in recs.items()),'bounds':{}}
out['bounds']={
 'pointwise':'H(row)>=phi(C)>= -ln C; Rphi=sum Ephi-target; H(Y|X)=sum E H(row)>=Rphi+target; Iq=H(p)-H(Y|X)<=H(p)-target-Rphi; with H(p)<=n ln7: Iq+Rphi<=n ln7-target<=n ln7.',
 'ratio_given_Rphi':'Iq/Rphi <=(H(p)-target)/Rphi -1 <= n ln7/Rphi -1; if Rphi>=c n then ratio<=ln7/c -1 (minus target/n).',
 'rank_bound':'H(p)=logM+H(q)=(n-rank)ln7+H(q), H(q)<=log343=3ln7; uniform pure coset H(q)=0: Iq<= (n-rank)ln7-target-Rphi, ratio<=( (n-rank)ln7-target)/Rphi-1. For n12 rank4 target2.3725 Rphi.55909 this bound=22.60 vs actual21.50.',
 'needed_all_n':'To prove Iq<=C Rphi for fixed families need lower bound Rphi in terms of n/H(q)/G=sum E[H(row)-phi(C)]: H(p)-target-G <=(C+1)Rphi, i.e. (n-rank)ln7+H(q)-target-G <=(C+1)Rphi. Pure vertices H(q)=0,G small; mixtures add H(q)<=3ln7 but generally increase Rphi/G. Rphi>=c n would suffice with C<=ln7/c-1 (and no Hq term); if only Rphi>=c>0 constant, C grows with n unless rank n−rank grows? logM grows n; no all-n.'}
out['gap_G_new']={'Hp':recs['n12_D153v2']['logM']+0,'target':new['target'],'Rphi':new['Rphi'],'Iq':new['Iq'],'G=Hp-target-Rphi-Iq':recs['n12_D153v2']['logM']-new['target']-new['Rphi']-new['Iq']}
with open(os.path.join(OUT,'01_iq_ratio.json'),'w') as f:json.dump(out,f,indent=2)
print('records ratios');[print(nm,round(r['Iq'],4),round(r['ratio'],4)) for nm,r in recs.items()];print('max',out['max_ratio']);print('gapG',out['gap_G_new'])
