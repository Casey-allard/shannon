#!/usr/bin/env python3
"""Phase 54 corrected LP: need sum E[C^2] too, not (E C)^2. Recompute EC2 by trie for base crystals; products additive."""
import itertools,json,math,os,time,numpy as np
from scipy.optimize import linprog
HERE=os.path.dirname(os.path.dirname(os.path.abspath(__file__)));OUT=os.path.join(HERE,'outputs');os.makedirs(OUT,exist_ok=True)
ROOT=os.path.abspath(os.path.join(HERE,'..','..','..','..'))
P=7;U=1/(2*math.cos(math.pi/7));LN=math.log(1/U)
def phi(C):
 C=max(1/7,min(1,C));best=1e9
 for m in range(1,8):
  if abs(C-1/m)<1e-12:best=min(best,math.log(m))
  if m==1:continue
  for k in range(1,m):
   var=C/m-1/(m*m)
   if var<-1e-14:continue
   d=math.sqrt(max(0,var)/(k/m*(1-k/m)));bb=1/m+(1-k/m)*d;aa=1/m-(k/m)*d
   if aa<-1e-12 or bb<-1e-12:continue
   aa=max(0,aa);bb=max(0,bb);H=0
   if bb>0:H-=k*bb*math.log(bb)
   if aa>0:H-=(m-k)*aa*math.log(aa)
   best=min(best,H)
 return best
def calc(rows,n,order=None):
 rows=np.array(rows,dtype=np.int64);Dall=np.array(list(itertools.product((0,1,6),repeat=n)),dtype=np.int16);mask=np.all((Dall@rows.T)%7==0,axis=1);D=Dall[mask];wt=np.sum(D!=0,axis=1);w=U**wt.astype(float);Z=float(w.sum());
 if order is not None:D=D[:,order]
 pr=w/Z;EC=np.zeros(n);EC2=np.zeros(n);Elog=np.zeros(n);Ephi=np.zeros(n)
 def rec(ids,l):
  by={}
  for i in ids:by.setdefault(int(D[i,l]),[]).append(i)
  tot=sum(float(pr[i]) for i in ids);Cc=sum((sum(float(pr[i]) for i in arr)/tot)**2 for arr in by.values());EC[l]+=tot*Cc;EC2[l]+=tot*Cc*Cc;Elog[l]+=tot*(-math.log(Cc));Ephi[l]+=tot*phi(Cc)
  if l+1<n:
   for arr in by.values():rec(arr,l+1)
 rec(list(range(len(D))),0)
 return {'EC':EC.tolist(),'EC2':EC2.tolist(),'Elog':Elog.tolist(),'Ephi':Ephi.tolist(),'D':len(D),'R2':float(Elog.sum()-np.sum(pr*np.sum(D!=0,axis=1))*LN),'Rphi':float(Ephi.sum()-np.sum(pr*np.sum(D!=0,axis=1))*LN)}
# base n9
K0=[[4,5,0,2,5,1,1,0,0],[5,3,4,5,5,6,6,1,1],[0,0,0,0,0,0,1,2,3]]
K1=[[6,4,4,4,2,1,3,6,0],[6,6,1,4,2,2,0,3,4],[0,0,0,0,0,0,1,2,3]]
C0=calc(K0,9);C1=calc(K1,9);print('C0',C0['D'],C0['R2'],sum(C0['EC']),sum(C0['EC2']));print('C1',C1['D'],C1['R2'],sum(C1['EC']),sum(C1['EC2']))
K141=[[6,4,4,0,0,3,1,4,0,2,0,6],[6,6,1,0,0,0,2,4,4,2,0,3],[0,0,0,0,0,1,0,0,3,0,0,2],[2,2,4,1,2,2,1,2,4,0,3,6]]
D141id=calc(K141,12);D141pm=calc(K141,12,[0,1,8,4,5,3,6,7,2,9,10,11]);print('D141',D141id['D'],D141id['R2'],sum(D141id['EC']),sum(D141id['EC2']))
KD171=[[4,5,0,5,2,1,1,3,4,4,0,0],[5,3,4,5,5,6,5,3,1,2,0,0],[0,0,0,0,0,0,1,2,3,2,0,0],[0,0,0,0,0,0,5,0,0,1,2,3]]
KD149=[[4,5,0,5,2,1,1,3,4,4,0,0],[5,3,4,5,5,6,5,3,1,2,0,0],[0,0,0,0,0,0,1,2,3,2,0,0],[0,0,0,0,0,0,5,5,0,1,2,3]]
D171=calc(KD171,12);D149=calc(KD149,12);print('D171',D171['D'],D171['R2'],sum(D171['EC']),sum(D171['EC2']));print('D149',D149['D'],D149['R2'],sum(D149['EC']),sum(D149['EC2']))
H3EC=[0.5878471827791363,1.0,1.0];H3EC2=[H3EC[0]**2,1.0,1.0]
# load metrics for target/Rphi
def load(p):
 with open(p) as f:return json.load(f)
ph48=load(os.path.join(ROOT,'runs/48'.replace('48','phase48') if False else 'runs/phase48/pod_s_spectral/w3_simplex_theory/outputs/01_simplex_theory.json'))
ph50=load(os.path.join(ROOT,'runs/phase50/pod_s_spectral/w3_Rphi_structure/outputs/01_d141_structure.json'))
ph46=load(os.path.join(ROOT,'runs/phase46/pod_s_spectral/w3_structure/outputs/02_counterexample.json'))
ph51=load(os.path.join(ROOT,'runs/phase51/pod_s_spectral/w3_structure/outputs/01_n15_probe.json'))
ph52=load(os.path.join(ROOT,'runs/phase52/pod_s_spectral/w3_structure/outputs/01_n18_probe.json'))
crystals={}
def add(nm,EC,EC2,target,R2,Rphi):
 EC=np.array(EC,float);EC2=np.array(EC2,float);n=len(EC)
 crystals[nm]={'EC':EC.tolist(),'EC2':EC2.tolist(),'n':n,'target':float(target),'R2':float(R2),'Rphi':float(Rphi),'sumln':-(float(target)+float(R2)),'sumC':float(EC.sum()),'sumC2':float(EC2.sum())}
add('C0_n9_bestR2',C0['EC'],C0['EC2'],ph48['planes']['C0']['vertex']['target'],ph48['planes']['C0']['vertex']['R2'],ph48['planes']['C0']['vertex']['R_phi'])
add('C1_n9_bestRphi',C1['EC'],C1['EC2'],ph48['planes']['C1']['vertex']['target'],ph48['planes']['C1']['vertex']['R2'],ph48['planes']['C1']['vertex']['R_phi'])
add('D141_identity',D141id['EC'],D141id['EC2'],ph50['identity_order']['target'],ph50['identity_order']['R2'],ph50['identity_order']['R_phi'])
add('D141_perm',D141pm['EC'],D141pm['EC2'],ph50['perm_order']['target'],ph50['perm_order']['R2'],ph50['perm_order']['R_phi'])
add('D171',D171['EC'],D171['EC2'],ph46['D171']['stats']['target'],ph46['D171']['stats']['R2'],ph46['D171']['stats']['R_phi'])
add('D149_negative_R2',D149['EC'],D149['EC2'],ph46['D149_negative_double_edit']['stats']['target'],ph46['D149_negative_double_edit']['stats']['R2'],ph46['D149_negative_double_edit']['stats']['R_phi'])
n15=ph51['split_s0']['metrics'];add('n15_split',D141pm['EC']+H3EC,D141pm['EC2']+H3EC2,n15['target'],n15['R2'],n15['R_phi'])
n18sp=ph52['s0']['metrics'];add('n18_split',D141pm['EC']+H3EC+H3EC,D141pm['EC2']+H3EC2+H3EC2,n18sp['target'],n18sp['R2'],n18sp['R_phi'])
add('n18_n9phi2',C1['EC']+C1['EC'],C1['EC2']+C1['EC2'],2*ph48['planes']['C1']['vertex']['target'],2*ph48['planes']['C1']['vertex']['R2'],2*ph48['planes']['C1']['vertex']['R_phi'])
add('n21_D141_n9phi',D141pm['EC']+C1['EC'],D141pm['EC2']+C1['EC2'],ph50['perm_order']['target']+ph48['planes']['C1']['vertex']['target'],ph50['perm_order']['R2']+ph48['planes']['C1']['vertex']['R2'],ph50['perm_order']['R_phi']+ph48['planes']['C1']['vertex']['R_phi'])
H3t=ph48['planes']['C1']['vertex']['target'] # placeholder
# H3 metrics known
H3target=0.450037047374;H3R2=0.081251211089;H3Rphi=0.152490662954
add('n21_n9phi2_H3',C1['EC']+C1['EC']+H3EC,C1['EC2']+C1['EC2']+H3EC2,2*ph48['planes']['C1']['vertex']['target']+H3target,2*ph48['planes']['C1']['vertex']['R2']+H3R2,2*ph48['planes']['C1']['vertex']['R_phi']+H3Rphi)
# grids and LP
grid=np.linspace(1/3,1,1601);gridfull=np.linspace(1/7,1,2401);phig=np.array([phi(float(x)) for x in grid]);phif=np.array([phi(float(x)) for x in gridfull]);feat=lambda C:[1.0,math.log(C),C,C*C]
def fit(names,g,pv,safety=1e-10):
 A=[];bb=[]
 for x,v in zip(g,pv):A.append(feat(float(x))+[0.0]);bb.append(float(v)-safety)
 for nm in names:
  c=crystals[nm];gg=[c['n'],c['sumln'],c['sumC'],c['sumC2']];A.append([-x for x in gg]+[1.0]);bb.append(-c['target'])
 res=linprog([0,0,0,0,-1],A_ub=np.array(A),b_ub=np.array(bb),bounds=[(None,None)]*5,method='highs')
 if not res.success:return {'success':False,'message':res.message}
 b=res.x[:4];rho=res.x[4]
 return {'success':True,'rho':float(rho),'beta':b.tolist(),'coef_original':{'a0':float(b[0]+b[2]),'a1':float(-b[1]),'a2':float(-b[2]),'a3':float(b[3])},'margins':{nm:float(b[0]*c['n']+b[1]*c['sumln']+b[2]*c['sumC']+b[3]*c['sumC2']-c['target']) for nm,c in crystals.items()}}
names=list(crystals);out={};t0=time.time()
out['all_support3']=fit(names,grid,phig);print('all',out['all_support3']['rho'],out['all_support3']['beta'],flush=True)
out['no_negativeR2']=fit([n for n in names if n!='D149_negative_R2'],grid,phig);print('noneg',out['no_negativeR2']['rho'],flush=True)
out['all_full7']=fit(names,gridfull,phif);print('full7',out['all_full7']['rho'],out['all_full7']['beta'],flush=True)
g2=np.linspace(0.5,1,1201);p2=np.array([phi(float(x)) for x in g2]);out['support2_all']=fit(names,g2,p2);print('s2',out['support2_all']['rho'],flush=True)
out['per_crystal']={nm:fit([nm],grid,phig).get('rho') for nm in names}
# naive with proper feature expectation
def marg(coef):
 return {nm:float(coef[0]*c['n']+coef[1]*c['sumln']+coef[2]*c['sumC']+coef[3]*c['sumC2']-c['target']) for nm,c in crystals.items()}
out['naive']={'R2(-lnC)':marg([0,-1,0,0]),'1-C':marg([1,0,-1,0]),'C^2':marg([0,0,0,1]),'lnC':marg([0,1,0,0]),'C':marg([0,0,1,0]),'1':marg([1,0,0,0])}
phf=np.array([phi(float(x)) for x in gridfull])
for k,r in out.items():
 if isinstance(r,dict) and 'beta' in r:
  b=r['beta'];vals=np.array([b[0]+b[1]*math.log(float(x))+b[2]*float(x)+b[3]*float(x)**2 for x in gridfull]);r['max_violation_full7']=float(np.max(vals-phf))
out['crystals']={nm:{k:v for k,v in c.items() if k not in ['EC','EC2']} for nm,c in crystals.items()};out['EC2_arrays']={nm:c['EC2'] for nm,c in crystals.items()};out['seconds']=round(time.time()-t0,2)
with open(os.path.join(OUT,'02_lp_correct.json'),'w') as f:json.dump(out,f,indent=2)
print('per',out['per_crystal']);print('done',out['seconds'])
