import numpy as np,math,json,os,itertools
W=os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
ROOT=os.path.abspath(os.path.join(W,'..','..'))
base=os.path.join(ROOT,'pod_s_spectral','w1_P4P5_setup','outputs')
u=1/(2*math.cos(math.pi/7)); theta=7/(1+2*u); ln=math.log(1/u); N=7**4
Dlist=list(itertools.product([0,1,6],repeat=4)); wts=np.array([sum(1 for x in d if x!=0) for d in Dlist]); WD=np.array([u**int(w) for w in wts])
digits=np.array([[(i//(7**(3-j)))%7 for j in range(4)] for i in range(N)],dtype=int)
idx=np.array([sum(int((digits[i,j]+Dlist[k][j])%7)*7**(3-j) for j in range(4)) for i in range(N) for k in range(len(Dlist))],dtype=int).reshape(N,len(Dlist))
def phi(C):
 C=min(1.0,max(1/7.0,float(C))); best=float('inf')
 for mm in range(1,8):
  if abs(C-1/mm)<1e-12: best=min(best,math.log(mm))
  if mm==1: continue
  for k in range(1,mm):
   pp=k/mm; var=C/mm-1/(mm*mm)
   if var<-1e-14: continue
   var=max(0.0,var); d=math.sqrt(var/(pp*(1-pp))); b=1/mm+(1-pp)*d; a=1/mm-pp*d
   if a<-1e-12 or b<-1e-12: continue
   a=max(a,0.0); b=max(b,0.0); H=-(k*b*math.log(b) if b>0 else 0.0)
   if a>0: H-=(mm-k)*a*math.log(a)
   best=min(best,H)
 return best
out={}
for fn in ['vertex_n4_0_gaussian.npy','vertex_n4_1_sparse.npy']:
 p=np.load(os.path.join(base,fn)).astype(float); supp=np.where(p>1e-12)[0]; print(fn,'len',len(p),'sum',p.sum(),'min',p.min(),'max',p.max(),'supp',len(supp),'top',p[0],p[:5])
 # direct conditional P_i(s|prefix) using actual p on F7^4: q(y|x)=p(y)W(x,y)/m; for y=x+d; m=theta^-4
 m=theta**(-4); EC=np.zeros(4); Eneg=np.zeros(4); Ephi=np.zeros(4); Ea=0.0; Cfull=0.0
 for x in supp:
  d=idx[x]; py=p[d]; mask=py>1e-300
  if not np.any(mask): continue
  w=WD[mask]; q=py[mask]*w/m; tot=q.sum(); q=q/tot
  # verify shift weight sum = Z0=N theta^-4
  Ea+=p[x]*float(np.sum(q*wts[mask])); Cfull+=p[x]*float(np.sum(q*q))
  ydig=digits[d[mask]]; pref=np.zeros((len(q),4),dtype=int)
  for i in range(4):
   pref[:,i]=(ydig[:,:i] @ (7**np.arange(i-1,-1,-1))).astype(int) if i>0 else 0
   groups={}
   for j in range(len(q)):
    key=(int(pref[j,i]),int(ydig[j,i])); groups[key]=groups.get(key,0.0)+float(q[j])
   ec=en=ep=0.0
   for i2 in range(4):
    if i2!=i: continue
    pass
   # recompute groups by prefix only
   gp={}
   for j in range(len(q)): gp.setdefault(int(pref[j,i]),{}); gp[int(pref[j,i])][int(ydig[j,i])]=gp[int(pref[j,i])].get(int(ydig[j,i]),0.0)+float(q[j])
   for mp in gp.values():
    probs=np.array(list(mp.values())); t=float(probs.sum()); C=float(np.sum((probs/t)**2)); ec+=t*C; en+=t*(-math.log(C)); ep+=t*phi(C)
   EC[i]+=p[x]*ec; Eneg[i]+=p[x]*en; Ephi[i]+=p[x]*ep
 target=Ea*ln
 out[fn]={'support':int(len(supp)),'sum':float(p.sum()),'E_a':float(Ea),'m':m,'Z0_expected':N*theta**(-4),'target':float(target),'C_full':float(Cfull),'EC':EC.tolist(),'R2':float(Eneg.sum()-target),'R_phi':float(Ephi.sum()-target),'R_J':float(-np.log(EC).sum()-target),'R_full':float(-math.log(Cfull)-target)}
 print(json.dumps(out[fn],indent=1))
open(os.path.join(W,'outputs','independent_p4_vertices.json'),'w').write(json.dumps(out,indent=1))
