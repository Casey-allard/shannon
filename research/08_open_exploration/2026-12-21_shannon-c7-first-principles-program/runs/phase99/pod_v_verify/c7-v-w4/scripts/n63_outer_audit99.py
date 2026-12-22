#!/usr/bin/env python3
import os,sys,json,time
from decimal import Decimal,getcontext
import numpy as np
MY=os.path.dirname(os.path.dirname(os.path.abspath(__file__))); CR=os.path.abspath(os.path.join(os.path.dirname(__file__),'../../../../..')); getcontext().prec=80
sys.path.insert(0,CR+'/runs/phase86/pod_e_entropy/members/c7-e-w5/scripts'); import audit_lib as A
# load K matrices and R21 full spectrum
K21=np.array([[1,0,0,0,0,0,1,0,0,0,0,0,0,0,5,0,1,0,4,3,2],[0,1,0,0,0,0,3,0,0,0,0,0,0,0,0,0,6,3,0,2,0],[0,0,1,0,0,0,0,0,2,0,5,0,0,4,0,1,0,0,0,0,5],[0,0,0,1,0,2,0,0,0,0,0,0,0,0,3,0,0,2,0,0,0],[0,0,0,0,1,0,0,0,0,5,0,0,4,0,0,5,6,1,0,0,0],[0,0,0,0,0,0,0,1,4,0,0,0,0,1,0,2,0,0,0,0,0],[0,0,0,0,0,0,0,0,0,0,0,1,0,0,0,0,5,3,0,0,0]],dtype=np.int64)
# Phase95 n42 actual K rows
W95=json.load(open(CR+'/runs/phase95/pod_e_entropy/members/c7-e-w5/submission.json')); K42=np.array([x for x in W95['single_column_candidates'] if x['n']==42][0]['K_new_rows'],dtype=np.int64)
W96=json.load(open(CR+'/runs/phase96/pod_e_entropy/members/c7-e-w5/outputs/ptc_phase96_nested_audit.json')); cand63=[x for x in W96['candidates'] if x['n']==63][0]; K63=np.zeros((21,63),dtype=np.int64); _U=np.zeros((7,42),dtype=np.int64); _U[:,34]=(-np.array([0,0,3,0,0,6,0]))%7; K63[:7,:42]=_U; K63[:7,42:]=K21; K63[7:,:42]=K42; R63_exact=Decimal('2.840086430179001913150929902594562010882634432405082445014439085398930739861532201201848954060943990128551669766057854793317448386584210267104208297155548712275916120096162181809465077971936504731835622293197581864204878669537742589144923319197615278315530470237422'); print('K63 shape',K63.shape,'rank',A.rank_mod7(K63),'piv',cand63['pivots'],'R63exact prefix',str(R63_exact)[:85],flush=True)
# verify factorization K63=[[U,K21],[K42,0]]
Uexp=np.zeros((7,42),dtype=np.int64); tstar=np.array([0,0,3,0,0,6,0],dtype=np.int64); Uexp[:,34]=(-tstar)%7
Kexp=np.zeros((21,63),dtype=np.int64); Kexp[:7,:42]=Uexp; Kexp[:7,42:]=K21; Kexp[7:,:42]=K42
print('K63 matches [[U col34=-t*,K21],[K42,0]]',bool(np.array_equal(K63%7,Kexp%7)),'rank K42',A.rank_mod7(K42),flush=True)
R21=np.load(CR+'/runs/phase95/pod_e_entropy/members/c7-e-w1/outputs/spectrum_n21_Rphi.npy').astype(np.float64)
N7=7**7; codes=np.arange(N7,dtype=np.int64); digs=np.zeros((N7,7),dtype=np.int64); tt=codes.copy()
for q in range(7): digs[:,q]=tt%7; tt//=7
pw=7**np.arange(7,dtype=np.int64)
def shifted(delta):
 dd=(digs-np.asarray(delta,dtype=np.int64)[None,:])%7; return (dd*pw).sum(1).astype(np.int64)
tstar_mod=tstar%7
def coset_code_fn(t): return int(sum(int(x%7)*(7**i) for i,x in enumerate(t)))
R0=float(R21[0]); Rmin=float(R21[coset_code_fn(tstar_mod)]); print('R21 table R0',R0,'Rmin',Rmin,'min',R21.min(),flush=True)
# n21 coset arrays from saved Phase94 candidate D
D30=np.load(CR+'/runs/phase94/pod_v_verify/c7-v-w4/outputs/candidate94_Dnew.npy'); y5=D30[:,5]; X=D30[:,9:]; A21={'0':np.unique(X[y5==0],axis=0),'plus':np.unique(X[y5==1],axis=0),'minus':np.unique(X[y5==-1],axis=0)}
with open(CR+'/runs/phase94/pod_v_verify/c7-v-w4/outputs/_exact94_A0_dec.json') as f: u=float(json.load(f)['u'])
def coset_q(Xg):
 w=u**(Xg!=0).sum(1); Z=w.sum(); Q=np.array([float(w[Xg[:,k]!=0].sum()/Z) for k in range(Xg.shape[1])]); return Q,w/Z
Q={}; W={}
for g in ('0','plus','minus'): Q[g],W[g]=coset_q(A21[g])
# P10 sign probs y10 (coordinate10) in n21 cosets
P10={}
for g in ('0','plus','minus'):
 Xg=A21[g]; w=W[g].sum(); vals=Xg[:,10]; P10[g]=[float(W[g][vals==val].sum()) for val in (0,1,-1)]
print('P10',P10,flush=True)
# sign probs for coord13 in n21 cosets for B0 q34
P13={}
for g in ('0','plus','minus'):
 Xg=A21[g]; vals=Xg[:,13]; P13[g]=[float(W[g][vals==val].sum()) for val in (0,1,-1)]
# R42(s,t) function vectors over all s for t=0,plus,minus (target bottom t; x syndrome s+w t*)
def R42_vec(tname):
 tcode=coset_code_fn(np.zeros(7,dtype=np.int64)) if tname=='0' else (coset_code_fn(tstar_mod) if tname=='plus' else coset_code_fn((-tstar_mod)%7))
 base=float(R21[tcode]); pp=P10[tname]; out=base+pp[0]*R21 + pp[1]*R21[shifted((-1*tstar_mod)%7)] + pp[2]*R21[shifted((1*tstar_mod)%7)]
 # targets s+w*t*: w=+1 index s+t* = shifted(-t*); w=-1 index s-t*=shifted(+t*)
 return out
R42vec={k:R42_vec(k) for k in ('0','plus','minus')}
for k,v in R42vec.items(): print('R42vec t',k,'min',float(v.min()),'arg',int(v.argmin()),'at0',float(v[0]),flush=True)
R42min=min(float(R42vec['plus'].min()),float(R42vec['minus'].min())); R42_0=float(R42vec['0'][0]); print('R42_0',R42_0,'R42_min',R42min,flush=True)
# q34 sign distribution for B0 coset (s=0,t) (needed for outer u optimization and xnew profiles)
def P34_for_t(tname):
 pp=P10[tname]; probs=np.zeros(3) # index sign -1,0,+1 order maybe [minus,zero,plus]
 # x_old target s+w*t*=w*t*: w=0->0,w=+1->plus,w=-1->minus; x coordinate13 sign dist P13[coset]
 for wi,wval in enumerate((0,1,-1)):
  cosname='0' if wval==0 else ('plus' if wval==1 else 'minus')
  probs+=pp[wi]*np.array([P13[cosname][2],P13[cosname][0],P13[cosname][1]]) # [minus,zero,plus]
 return probs
P34={k:P34_for_t(k) for k in ('0','plus','minus')}; print('P34 (minus,zero,plus) by t',P34,flush=True)
def R63_vec(tname):
 # outer x syndrome u + y34*t*? target x=u - U y =u + y34 t*? U=-t* -> y34*y? yes u+y34 t*
 # y34 values order [minus=-1,zero=0,plus=1]; R21 target u + val*t* => shifted index -val*t*
 P34t=P34[tname]; return float(R42vec[tname][0]) + P34t[0]*R21[shifted((1*tstar_mod)%7)] + P34t[1]*R21 + P34t[2]*R21[shifted((-1*tstar_mod)%7)]
# R63 min over u for each t; note this uses B0 s=0 only
R63vecs={k:R63_vec(k) for k in ('0','plus','minus')}
for k,v in R63vecs.items(): mn=float(v.min()); print('R63vec t',k,'min',mn,'arg',int(v.argmin()),'at0',float(v[0]),flush=True)
# current R63 min structured target; global lower-bound threshold: R42(s,t)+R21min >= R63_0? Compare using exact R63_0
R63_0=float(R63_exact); print('R63_0 exact float',R63_0,flush=True)
# For t='0': R42min over s =R21(0)+R21min; bound
bound0=float(R42vec['0'].min())+Rmin; print('bound t0 R42min+R21min',bound0,flush=True)
# For t=plus/minus: find s values where R42vec[t][s]+Rmin < current structured min (candidate possible)
current_structured=min(float(R63vecs[k].min()) for k in ('plus','minus')); print('current_structured_min',current_structured,flush=True)
for k in ('0','plus','minus'):
 vals=R42vec[k]+Rmin; idx=np.flatnonzero(vals<current_structured-1e-15); print('t',k,'n s with lower-bound <currentmin',len(idx),'min s',int(vals.argmin()),'min',float(vals.min()),'examples',idx[:5].tolist(),flush=True)
# min R42 over s and t all rule: t not0± use lower bound R21(t)+R21min+R21min; compute min R21 outside
mask_low=np.ones(N7,dtype=bool)
for t in (np.zeros(7,dtype=np.int64),tstar_mod,(-tstar_mod)%7): mask_low[coset_code_fn(t)]=False
print('min R21 outside {0,±t*}',float(R21[mask_low].min()),' => lower bound R63',float(R21[mask_low].min())+2*Rmin,'vs current',current_structured,flush=True)
# q profiles n63 outer A: zero coset, and low coset target u=0,tB=(s=0,t=plus) (R63 min arg u=0)
# B0 coset s=0,t profile nonzero probs: y block first21 Q[t]; x block last21 mixture over y10 sign P10[t] of n21 coset x coord Q[coset w t*]
def qB_profile(tname):
 pp=P10[tname]; qx=pp[0]*Q['0']+pp[1]*Q['plus']+pp[2]*Q['minus']; return np.concatenate([Q[tname],qx])
qB0=qB_profile('0'); qBlow=qB_profile('plus')
# For n63 zero/low cosets: xnew block last21 mixture over y34 sign P34[tname] of n21 cosets target y34*t*
def qX_profile(tname):
 P=P34[tname]; return P[0]*Q['minus']+P[1]*Q['0']+P[2]*Q['plus'] # y34=-1 target -t* -> coset minus; +1 plus
qA0=np.concatenate([qB0,qX_profile('0')]); qAlow=np.concatenate([qBlow,qX_profile('plus')])
print('qA0 max',float(qA0.max()),'arg',int(qA0.argmax()),'top',sorted(enumerate(qA0),key=lambda x:-x[1])[:5],flush=True); print('qAlow max',float(qAlow.max()),'arg',int(qAlow.argmax()),'top',sorted(enumerate(qAlow),key=lambda x:-x[1])[:5],flush=True)
# fixed point H63(p)=max(p,max_k[(1-p)qA0+p qAlow]) minimal fixed
lo,hi=0.0,1.0
for _ in range(200):
 mid=(lo+hi)/2; G=float(((1-mid)*qA0+mid*qAlow).max())
 if G<=mid: hi=mid
 else: lo=mid
pstar63=hi; delta63=R63_0-current_structured; rate63=(R63_0-delta63*pstar63)/63; gamma=.04507545880914533; required_p=(R63_0-gamma*63)/delta63
print('pstar63',pstar63,'G',float(((1-pstar63)*qA0+pstar63*qAlow).max()),'delta63',delta63,'rate63',rate63,'gamma',gamma,'beats',rate63<gamma,'required_p',required_p,'pstar>required?',pstar63>required_p,flush=True)
# exact Rphi prefix for witness? actual min float compare to exact R63_0 and current structured R63_min numeric receipt
out={'phase':99,'outer_A':'n63new F2 A=n21,B=n42new,j34','K63_shape':list(K63.shape),'K63_rank':A.rank_mod7(K63),'K63_factorization_matches':bool(np.array_equal(K63%7,Kexp%7)),'K42_rank':A.rank_mod7(K42),'R21_R0':R0,'R21_Rmin':Rmin,'R42_0_float':R42_0,'R42_min_float':R42min,'R63_0_float':R63_0,'R63_structured_min_float':current_structured,'arg_min_t':'plus/minus s=0 u=0','delta63_float':delta63,'qA0':qA0.tolist(),'qAlow':qAlow.tolist(),'pstar63_float':pstar63,'G_at':float(((1-pstar63)*qA0+pstar63*qAlow).max()),'rate63_float':rate63,'gamma21':gamma,'beats_gamma21':bool(rate63<gamma),'required_p_float':required_p,'pstar_gt_required':bool(pstar63>required_p),'P10':P10,'P34':{k:v.tolist() for k,v in P34.items()},'R42vec_minima':{k:{'min':float(v.min()),'arg':int(v.argmin()),'at0':float(v[0])} for k,v in R42vec.items()},'R63vec_minima':{k:{'min':float(v.min()),'arg':int(v.argmin()),'at0':float(v[0])} for k,v in R63vecs.items()},'lower_bound_t0':bound0,'lower_bound_other_t':float(R21[mask_low].min())+2*Rmin,'note':'Actual structured global minimum follows from R63>=R42(tB)+R21min: t not0± gives lower bound >current; t=0 bound>current; t=±t* only s where R42(s,t*) below threshold need check; listed s count. H63 fixed point computed from q profiles at zero and low coset; recurrence-only not Theta.'}
json.dump(out,open(MY+'/outputs/audit_phase99_n63_structured_clean.json','w'),indent=2); print('DONE')
