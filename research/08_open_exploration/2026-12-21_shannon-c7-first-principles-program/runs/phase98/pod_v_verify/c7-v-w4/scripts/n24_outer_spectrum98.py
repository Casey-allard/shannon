#!/usr/bin/env python3
import os,sys,json,itertools,time
import numpy as np
MY=os.path.dirname(os.path.dirname(os.path.abspath(__file__))); CR=os.path.abspath(os.path.join(os.path.dirname(__file__),'../../../../..'))
R21=np.load(CR+'/runs/phase95/pod_e_entropy/members/c7-e-w1/outputs/spectrum_n21_Rphi.npy').astype(np.float64)
# read exact u
with open(CR+'/runs/phase94/pod_v_verify/c7-v-w4/outputs/_exact94_A0_dec.json') as f: d0=json.load(f); u=float(d0['u'])
# code base7 function
def code(t):
 s=0
 for i,x in enumerate(t): s+=int(x%7)*(7**i)
 return s
tstar=np.array([0,0,3,0,0,6,0],dtype=np.int64)
def shift_index(delta_t):
 # for every target code t -> code((t+delta_t)%7), vectorized digits
 N=7**7; idx=np.zeros(N,dtype=np.int64); rem=np.arange(N,dtype=np.int64)
 tdigs=np.zeros((7,N),dtype=np.int64); r=rem.copy()
 for i in range(7): tdigs[i]=r%7; r//=7
 new=((tdigs+np.array(delta_t,dtype=np.int64)[:,None])%7); pw=7**np.arange(7,dtype=np.int64)
 return (new*pw[:,None]).sum(0).astype(np.int64)
idx_plus=shift_index(tstar); idx_minus=shift_index((-tstar)%7)
# n3 cosets for K3=[1,2,3]
ys=np.array(list(itertools.product([-1,0,1],repeat=3)),dtype=np.int8); syn=(ys@np.array([1,2,3]))%7
sys.path.insert(0,CR+'/runs/phase86/pod_e_entropy/members/c7-e-w5/scripts'); import audit_lib as A
cos={}
for tb in range(7):
 Y=ys[syn==tb]; wt=np.sum(Y!=0,axis=1); w=u**wt.astype(float); p=w/w.sum()
 # Rphi_y via exact trie? normalize distribution rows Y with weights u^wt /Z_B; audit_lib.trie_float gives Rphi of distribution with weights u^wt (normalizes internally)
 fs=A.trie_float(Y); Ry=float(fs['R_phi'])
 # targets for x: t_top + y0? U=-t* col0, target_x=t_top - U y = t_top + y0*t*
 # build arrays shifted: for each y row with y0=+1: R21(t_top+tstar); y0=-1: R21(t_top-tstar); y0=0:R21(t_top)
 arr=np.zeros(len(R21),dtype=np.float64)
 for i in range(len(Y)):
  y0=int(Y[i,0]); base=R21[idx_plus] if y0==1 else (R21[idx_minus] if y0==-1 else R21)
  arr += p[i]*base
 R=Ry+arr
 cos[tb]={'size':len(Y),'Rphi_y':Ry,'R_targ_min':float(R.min()),'drop':float(R.max()*0+R21[0]-R.min()),'argmin':int(R.argmin()),'R_at0':float(R[0]),'w':w.tolist(),'Y':Y.tolist(),'p':p.tolist()}
 # compare zero target expected R24=1.099...
 print('tb',tb,'size',len(Y),'Ry',Ry,'R_at_t_top0',cos[tb]['R_at0'],'minR',cos[tb]['R_targ_min'],'argmin',cos[tb]['argmin'],'drop max?',cos[tb]['drop'],flush=True)
# global min
best=min(cos.items(),key=lambda kv:kv[1]['R_targ_min']); print('BEST tb top',best[0],best[1]['R_targ_min'],'argmin',best[1]['argmin'],'R_A0 n24=1.0992368116','drop',1.0992368116137703-best[1]['R_targ_min'],flush=True)
# compare zero coset target t_top=0,tb=0 should equal n24 Rphi
print('zero R',cos[0]['R_at0'],'expected',1.0992368116137703,'diff',cos[0]['R_at0']-1.0992368116137703)
# thresholds for outer A n24: R0 - gamma21*24 and delta needed with p*=0.526...
R0=1.0992368116137703; g21=.04507545880914533; req=R0-g21*24; pstar=.5260475418008436
out={'phase':98,'outer_A':'n24new rank8','method':'structured coset spectrum from n24new construction outer old A=n21, B=n3; R_A(t_top,t_bottom)=Rphi_n3coset(tb)+sum p_y R21(t_top+y0 t*); full5,764,807 targets computed via full n21 spectrum and shifts','R_A0':R0,'gamma21':g21,'required_drop_to_beat_gamma21_at_pmax1':req,'required_delta_at_pstar':req/pstar,'min_R':best[1]['R_targ_min'],'min_tb':best[0],'min_argtop':best[1]['argmin'],'max_drop':R0-best[1]['R_targ_min'],'cosets':cos}
json.dump(out,open(MY+'/outputs/audit_phase98_n24_outer_spectrum.json','w'),indent=1); print('DONE')
