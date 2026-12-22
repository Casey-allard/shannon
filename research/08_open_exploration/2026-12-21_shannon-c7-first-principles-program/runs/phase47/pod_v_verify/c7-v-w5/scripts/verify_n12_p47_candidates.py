import numpy as np, itertools, math, json, os
W=os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
ROOT=os.path.abspath(os.path.join(W,'..','..'))
u=1/(2*math.cos(math.pi/7)); ln=math.log(1/u)
lead=json.load(open(os.path.join(ROOT,'pod_v_verify','lead','n12_exactorder_candidates_p47_reaudit.json')))
offs=np.array(list(itertools.product([6,0,1],repeat=12)),dtype=np.int16); offs[offs==6]=-1; wts=np.array([sum(1 for x in d if x!=0) for d in offs]); Wbase=np.array([u**int(w) for w in wts])
def rref(M):
 M=M.copy()%7; rows,cols=M.shape; r=0
 for c in range(cols):
  f=None
  for i in range(r,rows):
   if M[i,c]%7: f=i; break
  if f is None: continue
  M[[r,f]]=M[[f,r]]; inv=pow(int(M[r,c]),-1,7); M[r]=(M[r]*inv)%7
  for i in range(rows):
   if i!=r and M[i,c]%7: M[i]=(M[i]-M[i,c]*M[r])%7
  r+=1
  if r==rows: break
 return r
def phi(C):
 C=min(1.0,max(1/7.0,float(C))); best=float('inf')
 for mm in range(1,8):
  if abs(C-1/mm)<1e-12: best=min(best,math.log(mm))
  if mm==1: continue
  for k in range(1,mm):
   pp=k/mm; var=C/mm-1/(mm*mm)
   if var<-1e-14: continue
   var=max(0.0,var); d=math.sqrt(var/(pp*(1-pp))); bb=1/mm+(1-pp)*d; aa=1/mm-pp*d
   if aa<-1e-12 or bb<-1e-12: continue
   aa=max(aa,0.0); bb=max(bb,0.0); H=-(k*bb*math.log(bb) if bb>0 else 0.0)
   if aa>0: H-=(mm-k)*aa*math.log(aa)
   best=min(best,H)
 return best
out={}
for idx,item in enumerate(lead):
 K=np.array(item['K_perm'],dtype=int)%7; rk=rref(K); coeff=np.array([c for c in itertools.product(range(7),repeat=4) if any(c)]); V=(coeff@K)%7; bad=int(np.sum(~np.any((V==3)|(V==4),axis=1)))
 codes=(offs%7)@K.T%7; mask=np.all(codes==0,axis=1); DD=offs[mask]; wt=wts[mask]; ww=Wbase[mask]; Z=ww.sum(); p=ww/Z; Ea=float((p*wt).sum()); target=Ea*ln
 EC=[]; Eneg=0.0; Ephi=0.0
 for i in range(12):
  groups={}
  for j,d in enumerate(DD):
   key=tuple(d[:i]); sym=int(d[i]); gg=groups.setdefault(key,{}); gg[sym]=gg.get(sym,0.0)+float(p[j])
  ec=en=ep=0.0
  for key,mp in groups.items():
   mass=sum(mp.values()); C=sum((v/mass)**2 for v in mp.values()); ec+=mass*C; en+=mass*(-math.log(C)); ep+=mass*phi(C)
  EC.append(ec); Eneg+=en; Ephi+=ep
 Cfull=float((p*p).sum()); R2=Eneg-target; Rphi=Ephi-target; RJ=-sum(math.log(x) for x in EC)-target; Rfull=-math.log(Cfull)-target
 rec={'label':item['witness'],'K':K.tolist(),'rank':int(rk),'num_codewords':2401,'hitting_bad':bad,'D_size':int(mask.sum()),'Z':float(Z),'Ea':Ea,'target':target,'C_full':Cfull,'EC':EC,'Eneg':Eneg,'Ephi':Ephi,'R2':R2,'R_phi':Rphi,'R_J':RJ,'R_full':Rfull,'lead_reported':{'R2':item.get('R2'),'R_phi':item.get('R_phi'),'R_J':item.get('R_J'),'R_full':item.get('R_full'),'D_size':item.get('D_size'),'Ea':item.get('Ea'),'target':item.get('target')}}
 out[str(idx)]=rec; print(json.dumps(rec,indent=1))
with open(os.path.join(W,'outputs','independent_p47_candidates.json'),'w') as f: json.dump(out,f,indent=1)
