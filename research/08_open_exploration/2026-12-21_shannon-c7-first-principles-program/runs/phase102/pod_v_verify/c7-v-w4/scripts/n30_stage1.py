import os,json,itertools,time,numpy as np
MY=os.path.dirname(os.path.dirname(os.path.abspath(__file__))); CR=os.path.abspath(os.path.join(os.path.dirname(__file__),'../../../../..')); U=1/(2*np.cos(np.pi/7)); z=np.load(CR+'/runs/phase101/pod_v_verify/c7-v-w4/outputs/prep_n30new.npz'); D=z['D'].astype(np.int64); coords=z['coords'].astype(np.int64)%7; wt=z['wt'].astype(int); w=U**wt.astype(float); Z=float(w.sum()); p=w/Z; print('Z',Z)
line21=np.array([0.9468978101681138,0.946302473908208,1.0258501554244877,1.0709741718441768,1.0709741718441768,1.0258501554244877,0.946302473908208]); delta=line21[0]-line21[1]; pen=line21[2]-line21[0]; pstar=0.5260475418008436; pbadmax=delta*(1-pstar)/(delta+pen)
print('pbadmax',pbadmax)
for ww in range(3,9): print('w',ww,'rows',int((wt==ww).sum()),'rowmass',float(U**ww/Z))
B=z['B']; print('B shape',B.shape,'B weights',[int(np.sum(x!=0)) for x in B])
for wmax in [4,5,6,7]:
 m=wt<=wmax; cols=np.nonzero(coords[m].any(axis=0))[0]; print('wmax',wmax,'rows',int(m.sum()),'coordcols',cols.tolist(),'count',len(cols))
C4=coords[wt<=4]; v5=np.array(list(itertools.product([0,1,6],repeat=5)),dtype=np.int8); Z4=(C4[:,:5]@v5.T)%7; ok=np.all((Z4==0)|(Z4==1)|(Z4==6),axis=0); surv5=v5[ok]; print('v5',len(v5),'surv5',len(surv5),flush=True)
pats5=[]
for vals in itertools.product(range(7),repeat=4):
 bad=sum(1 for x in vals if x in (2,3,4,5))
 if bad<=1: pats5.append(vals)
pats5=np.array(pats5,dtype=np.int64); print('pats5',len(pats5),flush=True)
mask5=wt<=5; C5all=coords[mask5]; m5mass=U**5/Z; maxbad5=int(np.floor((pbadmax+1e-15)/m5mass)); print('rows<=5',int(mask5.sum()),'m5mass',float(m5mass),'maxbad5',maxbad5,flush=True)
surv9=[]
for v5x in surv5:
 base=(C5all[:,:5]@v5x)%7
 Zp=(base[:,None]+C5all[:,5:9]@pats5.T)%7
 bad=np.count_nonzero((Zp>=2)&(Zp<=5),axis=0)
 good=np.nonzero(bad<=maxbad5)[0]
 for gi in good: surv9.append(np.concatenate([v5x,pats5[gi]]))
print('surv9',len(surv9),flush=True)
if len(surv9): print('first',[x.tolist() for x in surv9[:5]])
np.save(MY+'/outputs/n30_surv9.npy',np.array(surv9,dtype=np.int8))
