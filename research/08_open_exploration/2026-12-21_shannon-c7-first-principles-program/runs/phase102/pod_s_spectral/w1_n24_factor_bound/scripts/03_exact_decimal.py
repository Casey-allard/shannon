import json,os,sys,numpy as np
from decimal import Decimal,getcontext
HERE=os.path.dirname(os.path.abspath(__file__)); OUT=os.path.join(os.path.dirname(HERE),'outputs'); root='/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs'
sys.path.insert(0,os.path.join(root,'phase95/pod_e_entropy/members/c7-e-w1/scripts')); import lib94_copy as L
getcontext().prec=180; u,ln,pi=L.dec_consts(180); z=np.load(os.path.join(root,'phase96/pod_e_entropy/members/c7-e-w2/work/D_24new.npz')); D=z['D']; wt=z['wt'].astype(int); hist=np.bincount(wt,minlength=25); uw=[u**w for w in range(25)]; Z=sum((Decimal(int(c))*uw[w] for w,c in enumerate(hist) if c),Decimal(0))
ct=json.load(open(os.path.join(root,'phase95/pod_e_entropy/members/c7-e-w1/outputs/06_decimal_candidates.json')))['coset_tokens']; R0=Decimal(ct['n21_0']['R_phi']); Rmin=Decimal(ct['n21_t']['R_phi']); delta=R0-Rmin; pstar=Decimal('0.5260475418008436'); Effstar=R0-delta*pstar
# coordinates values z=(D@a)%7; use integer mod7; D entries may be 0,1,6; convert mod7; a vector
res={}
for label,a in [('coord_j13',np.array([0]*13+[1]+[0]*10,dtype=np.int64)),('weight2_best_e0_plus_e13',np.array([1]+[0]*12+[1]+[0]*10,dtype=np.int64))]:
 zz=(D.astype(np.int64)%7@a)%7; # zz entries 0..6; but D entries maybe 0,1,6; mod
 histz=np.zeros(7,dtype=np.int64)
 for c in range(7): histz[c]=int(np.sum((wt==0)*0)) if False else 0
 # weighted Decimal per symbol via bincount wt for each c
 P=[]
 for c in range(7):
  hh=np.bincount(wt[zz==c],minlength=25); P.append(sum((Decimal(int(k))*uw[w] for w,k in enumerate(hh) if k),Decimal(0))/Z)
 P1=P[1]+P[6]; cost=sum(P[c]*([R0,None if False else R0,R0,R0,R0,R0,R0][0]) for c in [])
 # lineR exact: c0,c1,c6 known R0,Rmin,Rmin; c2..5 need exact tokens not loaded; for coord cost only P1 nonzero c1,c6
 if label=='coord_j13': cost=P[0]*R0+P1*Rmin
 else:
  # use float lineR for approximate? compute exact cost from R tokens unavailable for c2..5; use float from spectrum converted Decimal from repr maybe
  R=np.load(os.path.join(root,'phase95/pod_e_entropy/members/c7-e-w1/outputs/spectrum_n21_Rphi.npy')).ravel(); tstar=np.array([0,0,3,0,0,6,0]);
  def enc(t): return sum(int(t[i])*7**i for i in range(7))
  lr=[R[enc(((c*tstar)%7))] for c in range(7)]; cost=sum(P[c]*Decimal(repr(float(lr[c]))) for c in range(7))
 res[label]={'P1_exact':str(P1),'P1_float':float(P1),'cost_exact':str(cost),'cost_float':float(cost),'pstar_minus_P1':str(pstar-P1),'cost_minus_Effstar':str(cost-Effstar),'P':[str(x) for x in P]}
 print(label,'P1',str(P1)[:70],'cost',str(cost)[:70],'cost-Effstar',str(cost-Effstar)[:40],flush=True)
out={'Z_exact':str(Z),'pstar':str(pstar),'Effstar':str(Effstar),'R0_token':ct['n21_0']['R_phi'],'Rmin_token':ct['n21_t']['R_phi'],'candidates':res}
json.dump(out,open(os.path.join(OUT,'03_exact_decimal.json'),'w'),indent=1); print('saved')
