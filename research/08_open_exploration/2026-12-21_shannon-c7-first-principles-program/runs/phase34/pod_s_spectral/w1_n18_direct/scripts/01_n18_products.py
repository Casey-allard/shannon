"""01_n18_products.py -- n18 6D hitting direct sums: product-box D-trie evaluator,
baseline validation, order/interleaving scans for low-R2 crystals.
"""
import itertools,json,math,os,time
import numpy as np
HERE=os.path.dirname(os.path.abspath(__file__)); OUT=os.path.join(os.path.dirname(HERE),'outputs')
P=7; U1=1/(2*math.cos(math.pi/7)); TH=7/(1+2*U1); LN=math.log(1/U1)
lead=np.array([[1,1,2,4,6,4],[5,3,2,1,5,6]],dtype=int)
kstar_orig=np.array([[0,2,3,1,1,0],[1,5,3,2,0,2]],dtype=int)
n9best=np.array([[4,5,0,2,5,1,1,0,0],[5,3,4,5,5,6,6,1,1],[0,0,0,0,0,0,1,2,3]],dtype=int)
n9rphi=np.array([[6,4,4,4,2,1,3,6,0],[6,6,1,4,2,2,0,3,4],[0,0,0,0,0,0,1,2,3]],dtype=int)
n6best=np.array([[0,1,0,1,2,3],[1,2,2,0,5,3]],dtype=int)
L3row=np.array([1,2,3],dtype=int)
n15b=np.array([[2,5,5,1,0,4,0,0,0,0,0,0,0,0,0],[4,1,5,5,6,1,0,0,0,0,0,0,0,0,0],[0,0,0,0,0,0,4,5,0,2,5,1,1,0,0],[0,0,0,0,0,0,5,3,4,5,5,6,6,1,1],[0,0,0,0,0,0,0,0,0,0,0,0,1,2,3]],dtype=int)
n12order=[6,9,7,0,8,3,4,5,2,11,10,1]
def getD(K):
 n=K.shape[1]; grid=np.array(list(itertools.product([0,1,6],repeat=n)),dtype=np.int8); mask=np.all((grid.astype(int)@K.T)%7==0,axis=1); return grid[mask].astype(int)
def cart(Ds):
 out=Ds[0]
 for D in Ds[1:]:
  na=out.shape[1]; nb=D.shape[1]; A=np.repeat(out,len(D),axis=0); B=np.tile(D,(len(out),1)); out=np.hstack([A,B])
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
 return {'E_a':Ea,'target':target,'C_full':Cfull,'R_full':Rfull,'R_J':float(-np.sum(np.log(EC))-target),'R2':float(np.sum(Eneg)-target),'R_phi':float(np.sum(Ephi)-target),'EC':EC.tolist()}
def verify_hitting(B):
 k,n=B.shape; # enumerate all k-tuples
 co=np.array(list(itertools.product(range(7),repeat=k)),dtype=np.int8)
 Kvec=(co.astype(np.int16)@B)%7
 zero=np.all(Kvec==0,axis=1); bad=np.sum((~zero)&(~np.any((Kvec==3)|(Kvec==4),axis=1))); interB=np.sum(np.all((Kvec==0)|(Kvec==1)|(Kvec==2)|(Kvec==5)|(Kvec==6),axis=1))
 return {'size':int(len(Kvec)),'nonzero':int(np.sum(~zero)),'hitting_bad':int(bad),'K_intersect_B18':int(interB)}
def main():
 t0=time.time()
 # components and verify
 D9b=getD(n9best); D9r=getD(n9rphi); D6lead=getD(lead); D6best=getD(n6best); D6kso=getD(kstar_orig); L3=getD(L3row.reshape(1,3))
 print('D comps',len(D9b),len(D9r),len(D6lead),len(D6best),len(D6kso),len(L3),flush=True)
 # n12 K*⊕K* original product, permuted to R2-min order coordinates
 D6kso_prod=cart([D6kso,D6kso]); D12perm=D6kso_prod[:,n12order]; # new coordinate order identity
 # verify D12 perm equals getD of permuted basis? skip
 D15first6=getD(np.array([[2,5,5,1,0,4],[4,1,5,5,6,1]],dtype=int)); D15=cart([D15first6,D9b]); assert len(D15)==429
 D12_n6=cart([D12perm,D6best]); D15line=cart([D15,D6best*0+L3]) if False else cart([D15,L3])
 bases={}
 bases['n9best_plus_n9best']=basis_diag([n9best,n9best]); bases['n9best_plus_n9rphi']=basis_diag([n9best,n9rphi]); bases['n9rphi_plus_n9rphi']=basis_diag([n9rphi,n9rphi])
 bases['n6bestR2_x3']=basis_diag([n6best,n6best,n6best]); bases['n6lead_x3']=basis_diag([lead,lead,lead]); bases['six_lines']=basis_diag([L3row.reshape(1,3)]*6)
 bases['n12bestR2_plus_n6bestR2']=np.vstack([np.hstack([np.zeros((0,0),dtype=int)]*0)]) if False else None
 # n12 best basis in permuted coordinates: kstar_orig rows with columns order
 B12block=basis_diag([kstar_orig,kstar_orig]); B12perm=B12block[:,n12order] # new cols t=old order[t]
 B12n6=np.zeros((6,18),dtype=int); B12n6[:4,:12]=B12perm; B12n6[4:,:12]=0; B12n6[:4,12:]=0; B12n6[4:,12:]=0
 # add n6 rows in last6: we have 4 rows in first12 + need 2 rows n6 => total6
 B12n6=np.zeros((6,18),dtype=int); B12n6[0:4,0:12]=B12perm; B12n6[4:6,12:18]=n6best
 bases['n12bestR2_plus_n6bestR2']=B12n6
 # n15 best + line: rows from n15b + line last3
 bases['n15best_plus_line']=np.vstack([np.hstack([n15b,np.zeros((5,3),dtype=int)]),np.hstack([np.zeros((1,15),dtype=int),L3row.reshape(1,3)])])
 # D map
 Ds={'n9best_plus_n9best':cart([D9b,D9b]),'n9best_plus_n9rphi':cart([D9b,D9r]),'n9rphi_plus_n9rphi':cart([D9r,D9r]),'n6bestR2_x3':cart([D6best]*3),'n6lead_x3':cart([D6lead]*3),'six_lines':cart([L3]*6),'n12bestR2_plus_n6bestR2':D12_n6,'n15best_plus_line':D15line}
 out={'H_minus_L18':12*math.log(7)-18*math.log(TH),'D_component_sizes':{'D9best':len(D9b),'D9rphi':len(D9r),'D6lead':len(D6lead),'D6bestR2':len(D6best),'D6kstar':len(D6kso),'D3line':len(L3)},'bases':{}}
 print('H-L18',out['H_minus_L18'],flush=True)
 scan_names=['n9best_plus_n9best','n6bestR2_x3','n12bestR2_plus_n6bestR2','n15best_plus_line']
 for name,B in bases.items():
  D=Ds[name]; wt=np.array([U1**int(np.sum(d!=0)) for d in D]); n=18
  hv=verify_hitting(B); base=stats(D,wt,range(n),n); out['bases'][name]={'basis':B.tolist(),'D_size':int(len(D)),'verify':hv,'base':base}
  print('BASE',name,'D',len(D),'verify',hv['hitting_bad'],'R2',base['R2'],'Rphi',base['R_phi'],'RJ',base['R_J'],'Rfull',base['R_full'],'t',round(time.time()-t0,1),flush=True)
  if name in scan_names:
   rng=np.random.default_rng(20261234); best={key:(99,None,None) for key in ['R_J','R2','R_phi']}; nev=0; ts=time.time()
   # random block-preserving interleavings for block sizes depending on name
   if name=='n9best_plus_n9best': blocks=[9,9]; nint=250
   elif name=='n6bestR2_x3': blocks=[6,6,6]; nint=150
   elif name=='n12bestR2_plus_n6bestR2': blocks=[12,6]; nint=150
   else: blocks=[15,3]; nint=100
   for _ in range(nint):
    # random interleave preserving internal block coordinate order
    order=[]
    counts=blocks[:]; total=sum(counts)
    while total>0:
     bi=rng.choice([i for i,c in enumerate(counts) if c>0]); baseidx=sum(blocks[:bi])+ (blocks[bi]-counts[bi]); order.append(baseidx); counts[bi]-=1; total-=1
    st=stats(D,wt,order,n); nev+=1
    for key in ['R_J','R2','R_phi']:
     if st[key]<best[key][0]: best[key]=(st[key],tuple(order),st)
   for _ in range(120):
    order=rng.permutation(n).tolist(); st=stats(D,wt,order,n); nev+=1
    for key in ['R_J','R2','R_phi']:
     if st[key]<best[key][0]: best[key]=(st[key],tuple(order),st)
   # swap hillclimb limited sweeps
   for key in ['R_J','R2','R_phi']:
    for it in range(2):
     improved=False; order=list(best[key][1])
     for i in range(n):
      for j in range(i+1,n):
       o=order.copy(); o[i],o[j]=o[j],o[i]; st=stats(D,wt,o,n); nev+=1
       if st[key]<best[key][0]-1e-13: best[key]=(st[key],tuple(o),st); improved=True
     if not improved: break
   out['bases'][name]['order_scan']={'n_eval':nev,'seconds':round(time.time()-ts,2),'min':{key:{'value':best[key][0],'order':list(best[key][1]),'stats':best[key][2]} for key in best}}
   print(' SCAN',name,'nev',nev,'sec',round(time.time()-ts,1),'min',{k:round(best[k][0],9) for k in best},flush=True)
 out['seconds']=round(time.time()-t0,2)
 with open(os.path.join(OUT,'01_n18_products.json'),'w') as f: json.dump(out,f,indent=1)
 print('wrote',out['seconds'])
if __name__=='__main__': main()
