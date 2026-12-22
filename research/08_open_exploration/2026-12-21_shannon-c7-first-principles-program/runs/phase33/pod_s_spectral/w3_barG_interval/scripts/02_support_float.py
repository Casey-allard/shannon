#!/usr/bin/env python3
"""Float64 independent enumeration of n9 baseline support classes/atoms and barG (validation; not interval cert)."""
import itertools,json,math,os,numpy as np
HERE=os.path.dirname(os.path.dirname(os.path.abspath(__file__)));OUT=os.path.join(HERE,'outputs')
P=7;U=1/(2*math.cos(math.pi/7));TH=7/(1+2*U);LN=math.log(1/U);L3=math.log(3)
K=np.array([[4,5,0,2,5,1,1,0,0],[5,3,4,5,5,6,6,1,1],[0,0,0,0,0,0,1,2,3]])
D9=np.array(list(itertools.product((0,1,6),repeat=9)));mask=np.all((D9@K.T)%P==0,axis=1);ds=D9[mask];a=np.sum(ds!=0,axis=1);w=(U**a);Z=w.sum()
def G(mu,v,L):
 if v<=0:return 0.0
 d=L-mu;return math.log((d*d*math.exp(v/d)+v*math.exp(-d))/(d*d+v))
levels=[];sumbar=0;sumg=0;sumneg=0;Ea=float((a*w).sum()/Z)
for lev in range(9):
 groups={}
 for idx,d in enumerate(ds):groups.setdefault(tuple(d[:lev].tolist()),[]).append(idx)
 recs=[]
 for ids in groups.values():
  W=sum(w[i] for i in ids);sub={}
  for i in ids:sub.setdefault(int(ds[i,lev]),0.0);sub[int(ds[i,lev])]+=w[i]
  C=sum((v/W)**2 for v in sub.values());Y=-math.log(C);recs.append({'w':W,'s':len(sub),'C':C,'Y':Y})
 mu=sum(r['w']/Z*r['Y'] for r in recs);EC=sum(r['w']/Z*r['C'] for r in recs);g=mu+math.log(EC);sumg+=g;sumneg+=-math.log(EC)
 terms=0;classes={}
 for s in (1,2,3):
  cls=[r for r in recs if r['s']==s]
  if not cls:continue
  Wc=sum(r['w'] for r in cls);mass=Wc/Z;mus=sum(r['w']*r['Y'] for r in cls)/Wc;ey2=sum(r['w']*r['Y']**2 for r in cls)/Wc;v=max(0.0,ey2-mus*mus);Gs=0.0 if s==1 else G(mus,v,math.log(s))
  terms+=mass*math.exp(Gs-mus);classes[str(s)]={'mass':mass,'mu':mus,'var':v,'G':Gs,'atoms':sorted(set((round(r['C'],12),round(r['Y'],12)) for r in cls))}
 bar=mu+math.log(terms);sumbar+=bar
 levels.append({'level':lev+1,'mu':mu,'EC':EC,'g':g,'barG':bar,'classes':classes,'barG_le_g':bool(bar<=g+1e-12)})
target=Ea*LN;RJ=sumneg-target;R2=sumg-target
out={'D_size':len(ds),'Kperp_size':7**6,'Ea':Ea,'target':target,'sum_barG':sumbar,'sum_g':sumg,'RJ':RJ,'R2':R2,'RJ_plus_sumG':RJ+sumbar,'c':(RJ+sumbar)/9,'levels':levels,'note':'float64 validation only; no interval certificate completed'}
with open(os.path.join(OUT,'02_support_float.json'),'w') as fh: json.dump(out,fh,indent=2)
print('D',len(ds),'sum_barG',sumbar,'sumg',sumg,'RJ+',RJ+sumbar,'c',(RJ+sumbar)/9)
for l in levels:print(l['level'],'barG',l['barG'],'g',l['g'],'classes',{k:(round(v['mass'],9),round(v['mu'],9),round(v['var'],12),round(v['G'],12)) for k,v in l['classes'].items()})
