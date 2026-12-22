"""01_n21_products.py -- n21 7D hitting direct-sum baselines via product-box D
and translation-invariant prefix-DP stats; hitting verification all 7^7 words.
"""
import itertools,json,math,os,time
import numpy as np
HERE=os.path.dirname(os.path.abspath(__file__)); OUT=os.path.join(os.path.dirname(HERE),'outputs')
P=7; U1=1/(2*math.cos(math.pi/7)); TH=7/(1+2*U1); LN=math.log(1/U1)
lead=np.array([[1,1,2,4,6,4],[5,3,2,1,5,6]],dtype=int)
kstar_orig=np.array([[0,2,3,1,1,0],[1,5,3,2,0,2]],dtype=int)
n9best=np.array([[4,5,0,2,5,1,1,0,0],[5,3,4,5,5,6,6,1,1],[0,0,0,0,0,0,1,2,3]],dtype=int)
n6best=np.array([[0,1,0,1,2,3],[1,2,2,0,5,3]],dtype=int)
L3row=np.array([1,2,3],dtype=int)
n15b=np.array([[2,5,5,1,0,4,0,0,0,0,0,0,0,0,0],[4,1,5,5,6,1,0,0,0,0,0,0,0,0,0],[0,0,0,0,0,0,4,5,0,2,5,1,1,0,0],[0,0,0,0,0,0,5,3,4,5,5,6,6,1,1],[0,0,0,0,0,0,0,0,0,0,0,0,1,2,3]],dtype=int)
n12order=[6,9,7,0,8,3,4,5,2,11,10,1]
def getD(K):
 n=K.shape[1]; grid=np.array(list(itertools.product([0,1,6],repeat=n)),dtype=np.int8); mask=np.all((grid.astype(int)@K.T)%7==0,axis=1); return grid[mask].astype(int)
def cart(Ds):
 out=Ds[0]
 for D in Ds[1:]:
  A=np.repeat(out,len(D),axis=0); B=np.tile(D,(len(out),1)); out=np.hstack([A,B])
 return out
def basis_diag(blocks):
 rows=[]; off=0; n=sum(b.shape[1] for b in blocks)
 for B in blocks:
  k,m=B.shape
  for r in B:
   row=np.zeros(n,dtype=int); row[off:off+m]=r; rows.append(row)
  off+=m
 return np.array(rows,dtype=int)
def phi7(C):
 C=min(1.0,max(1.0/7.0,float(C))); best=float('inf')
 for mm in range(1,8):
  if abs(C-1.0/mm)<1e-12: best=min(best,math.log(mm))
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
def entropy(d):
 d=np.asarray(d); d=d[d>1e-300]; return float(-np.sum(d*np.log(d)))
def stats(D,weights,order,n):
 D=np.asarray(D); o=np.array(order); od=D[:,o]; wt=np.asarray(weights); r=wt/wt.sum(); Ea=float(np.sum(r*np.sum(od!=0,axis=1))); target=Ea*LN
 EC=np.zeros(n); EH=np.zeros(n); Eneg=np.zeros(n); Ephi=np.zeros(n)
 for i in range(n):
  groups={}
  for j in range(len(od)):
   pref=tuple(od[j,:i].tolist()); sym=int(od[j,i]); groups.setdefault(pref,{})
   groups[pref][sym]=groups[pref].get(sym,0.0)+r[j]
  for pref,mp in groups.items():
   probs=np.array(list(mp.values())); tot=float(probs.sum())
   if tot<=0: continue
   dist=probs/tot; C=float(np.sum(dist*dist)); Hq=entropy(dist)
   EC[i]+=tot*C; EH[i]+=tot*Hq; Eneg[i]+=tot*(-math.log(C)); Ephi[i]+=tot*phi7(C)
 Cfull=float(np.sum(r*r)); Rfull=-math.log(Cfull)-target
 return {'E_a':Ea,'target':target,'C_full':Cfull,'R_full':Rfull,'R_J':float(-np.sum(np.log(EC))-target),'R2':float(np.sum(Eneg)-target),'R_phi':float(np.sum(Ephi)-target),'EC':EC.tolist(),'EH':EH.tolist()}
def verify_hitting(B):
 k,n=B.shape; co=np.array(list(itertools.product(range(7),repeat=k)),dtype=np.int8); Kvec=(co.astype(np.int16)@B)%7; zero=np.all(Kvec==0,axis=1); bad=np.sum((~zero)&(~np.any((Kvec==3)|(Kvec==4),axis=1))); interB=np.sum(np.all((Kvec==0)|(Kvec==1)|(Kvec==2)|(Kvec==5)|(Kvec==6),axis=1)); return {'size':int(len(Kvec)),'nonzero':int(np.sum(~zero)),'hitting_bad':int(bad),'K_intersect_B21':int(interB)}
def main():
 t0=time.time(); D9b=getD(n9best); D6best=getD(n6best); D6kso=getD(kstar_orig); L3=getD(L3row.reshape(1,3)); D6b15=getD(np.array([[2,5,5,1,0,4],[4,1,5,5,6,1]],dtype=int)); D15=cart([D6b15,D9b]); D12perm=cart([D6kso,D6kso])[:,n12order]
 # bases n21
 A=basis_diag([n9best,n9best,L3row.reshape(1,3)])
 B=np.zeros((7,21),dtype=int); B[0:4,0:12]=basis_diag([kstar_orig,kstar_orig])[:,n12order]; B[4:7,12:21]=n9best
 C=np.zeros((7,21),dtype=int); C[:5,:15]=n15b; C[5:7,15:21]=n6best
 bases={'AB_n9bestR2_x2_plus_line':A,'C_n12bestR2_plus_n9bestR2':B,'D_n15best_plus_n6bestR2':C,'E_seven_lines':basis_diag([L3row.reshape(1,3)]*7)}
 Ds={'AB_n9bestR2_x2_plus_line':cart([D9b,D9b,L3]),'C_n12bestR2_plus_n9bestR2':cart([D12perm,D9b]),'D_n15best_plus_n6bestR2':cart([D15,D6best]),'E_seven_lines':cart([L3]*7)}
 out={'H_minus_L21':14*math.log(7)-21*math.log(TH),'D_components':{'D9best':len(D9b),'D6bestR2':len(D6best),'D6kstar':len(D6kso),'D3line':len(L3),'D12order':len(D12perm),'D15best':len(D15)},'bases':{}}
 print('H-L21',out['H_minus_L21'],flush=True)
 for name,Bm in bases.items():
  D=Ds[name]; wt=np.array([U1**int(np.sum(d!=0)) for d in D]); n=21; hv=verify_hitting(Bm); base=stats(D,wt,range(n),n); out['bases'][name]={'basis':Bm.tolist(),'D_size':int(len(D)),'verify':hv,'base':base}
  print('BASE',name,'D',len(D),'verify',hv['hitting_bad'],'R2',base['R2'],'Rphi',base['R_phi'],'RJ',base['R_J'],'Rfull',base['R_full'],'t',round(time.time()-t0,2),flush=True)
 out['seconds']=round(time.time()-t0,2)
 with open(os.path.join(OUT,'01_n21_products.json'),'w') as f: json.dump(out,f,indent=1)
 print('wrote',out['seconds'])
if __name__=='__main__': main()
