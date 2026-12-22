#!/usr/bin/env python3
r"""Enumerate 2D hitting planes K<=F7^6 via signed row multisets modulo GL2; compute K^perp values."""
import itertools, json, math, time
from pathlib import Path
import numpy as np
P=7; U1=1/(2*math.cos(math.pi/7)); TH=7/(1+2*U1); m=TH**(-6); C0=0.40488174868787347; LN=math.log(1/U1); Hsize=7**4
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/"outputs"; OUT.mkdir(exist_ok=True)
# row types: zero + 24 nonzero sign-pairs canonical first nonzero in 1,2,3
types=[(0,0)]
for x in range(P):
 for y in range(P):
  if x==0 and y==0: continue
  first=next(z for z in (x,y) if z); 
  if first in (1,2,3): types.append((x,y))
assert len(types)==25
# coverage mask per type over t in F7^2\{0}
tlist=[(a,b) for a in range(P) for b in range(P) if (a,b)!=(0,0)]
masks=[]
for (x,y) in types:
 mask=0
 for i,(a,b) in enumerate(tlist):
  if (x*a+y*b)%P in (3,4): mask|=1<<i
 masks.append(mask)
ALL=(1<<48)-1
# GL2 matrices and type action maps
gl=[]
for a,b,c,d in itertools.product(range(P),repeat=4):
 if (a*d-b*c)%P!=0: gl.append((a,b,c,d))
print('GL2',len(gl),flush=True)
typemap={(0,0):0}
for i,(x,y) in enumerate(types):
 if i==0: continue
 typemap[(x,y)]=i; typemap[((-x)%P,(-y)%P)]=i
def act(tp,A):
 a,b,c,d=A; x,y=types[tp]; u=(a*x+b*y)%P; v=(c*x+d*y)%P
 return typemap[(u,v)]
# precompute action matrices (2016x25) maybe memory 50k fine
import numpy as np
Actions=np.empty((len(gl),25),dtype=np.int16)
for gi,A in enumerate(gl):
 for t in range(25): Actions[gi,t]=act(t,A)
# enumerate hitting multisets
combos=list(itertools.combinations_with_replacement(range(25),6))
print('combos',len(combos),flush=True)
hits=[]
for c in combos:
 mask=0
 for t in c:
  mask|=masks[t]
  if mask==ALL: break
 if mask==ALL: hits.append(c)
print('hitting multisets',len(hits),flush=True)
# group hits into GL2 orbits
hitset=set(hits); visited=set(); orbits=[]
for c in hits:
 if c in visited: continue
 # orbit under all GL2 on types
 orb=set()
 for gi in range(len(gl)):
  tr=tuple(sorted(int(x) for x in Actions[gi,list(c)]))
  orb.add(tr)
 for o in orb: visited.add(o)
 rep=min(orb); orbits.append((rep,len(orb),len(orb & hitset)))
print('GL2 orbits',len(orbits),'orbit size range',min(o[1] for o in orbits),max(o[1] for o in orbits),'total hits covered',sum(o[2] for o in orbits),flush=True)
# compute D6.. values for each orbit
D6=list(itertools.product([0,1,6],repeat=6))
def eval_plane(rep):
 rows=[types[t] for t in rep]
 v1=[r[0] for r in rows]; v2=[r[1] for r in rows]
 Ns=[0]*7; Hcount=0
 for d in D6:
  if sum(v1[i]*d[i] for i in range(6))%P==0 and sum(v2[i]*d[i] for i in range(6))%P==0:
   Ns[sum(1 for x in d if x!=0)]+=1; Hcount+=1
 # H size check via linear algebra rank of rows: always7^4
 S2=sum(Ns[a]*U1**(2*a) for a in range(7)); S1=sum(Ns[a]*a*U1**a for a in range(7))
 C=S2/(Hsize**2*m*m); T=(LN/m)*S1/Hsize; R=-math.log(C)-T; L=1-math.log(C0)-C/C0-T; Eadj=T/LN
 return {'rep_rows':[list(r) for r in rows],'Ns':Ns,'Hcount':Hcount,'E_adj':Eadj,'C_full':C,'target':T,'R_full':R,'L_C0':L}
res=[]
for rep,osz,hcount in orbits:
 rec=eval_plane(rep); rec.update({'orbit_size_GL2':osz,'orbit_hitting_multisets':hcount}); res.append(rec)
# lead pair
v1=[1,1,2,4,6,4]; v2=[5,3,2,1,5,6]
lead_types=tuple(sorted(typemap[(x,y)] for x,y in zip(v1,v2)))
lead_eval=eval_plane(lead_types)
out={'n_types':25,'combos':len(combos),'hitting_multisets':len(hits),'GL2_orbits':len(orbits),'D6':729,'Hsize_expected':Hsize,
     'lead_pair':{'rows':[list(x) for x in zip(v1,v2)],'types':list(lead_types),'eval':lead_eval},
     'orbits':res}
res_sorted=sorted(res,key=lambda r:r['R_full'])
out['min_R_full']=res_sorted[0]; out['max_R_full']=res_sorted[-1]
out['min_E_adj']=min(res,key=lambda r:r['E_adj']); out['max_E_adj']=max(res,key=lambda r:r['E_adj'])
out['n_Rfull_negative']=sum(1 for r in res if r['R_full']<0)
with open(OUT/'01_plane_orbits.json','w') as f: json.dump(out,f,indent=2)
print('LEAD eval',lead_eval)
print('R_full range',min(r['R_full'] for r in res),max(r['R_full'] for r in res),'n neg',out['n_Rfull_negative'],'minE',out['min_E_adj']['E_adj'],'maxE',out['max_E_adj']['E_adj'])
print('minRfull rep',res_sorted[0]['rep_rows'],res_sorted[0]['C_full'],res_sorted[0]['E_adj'],res_sorted[0]['R_full'])
