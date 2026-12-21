import json,math,os,sys,itertools
import numpy as np
HERE=os.path.dirname(os.path.abspath(__file__)); OUT=os.path.join(os.path.dirname(HERE),'outputs'); sys.path.insert(0,HERE)
import q_lib as q; import jfull_lib as jf
ROOT='/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon'; CRP=os.path.join(ROOT,'research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program')
def roots(p):
 r=q.stats3(p); A=jf.M**2; C=r['Cfull']; t=r['target']
 # f(C0)=1-lnC0-C/C0-t; roots via bisection on log grid
 def f(x): return 1-math.log(x)-C/x-t
 xs=np.exp(np.linspace(math.log(C*0.05),math.log(3.0),2000)); vals=np.array([f(x) for x in xs]); rr=[]
 for i in range(len(xs)-1):
  if vals[i]*vals[i+1]<0:
   lo,hi=xs[i],xs[i+1]
   for _ in range(80):
    mid=(lo+hi)/2
    if f(lo)*f(mid)<=0: hi=mid
    else: lo=mid
   rr.append((lo+hi)/2)
 return rr
def main():
 u=jf.U1; den=5-u-u*u; a=1/den; b=(1-u)/den; c=(1+u-u*u)/den; p1=np.zeros(7); p1[[0,1,2,3,5]]=[a,b,b,a,c]
 with open(os.path.join(CRP,'runs/phase0/pod_e_entropy/members/c7-e-w1/outputs/n2_minimizers.json')) as f: rows=json.load(f)
 p2=np.array([r['p'] for r in rows if abs(r['s']-u)<1e-12][0],float); p2/=p2.sum()
 Hidx=[x0*49+x1*7+x2 for x0 in range(7) for x1 in range(7) for x2 in range(7) if (x0+2*x1+3*x2)%7==0]; pH=np.zeros(343); pH[Hidx]=1/49
 pts={'H':pH,'p1^3':np.kron(np.kron(p1,p1),p1),'p1xp2':np.kron(p1,p2),'uniform':np.ones(343)/343}
 out={'n3_points':{},'roots_Q_ge_0':{},'n6':{}}
 for nm,p in pts.items():
  r=q.stats3(p); rr=roots(p); out['n3_points'][nm]={**{k:r[k] for k in ['Cfull','target','Rfull','R_J']},'C0_roots_Q_nonneg':rr}; out['roots_Q_ge_0'][nm]=rr
  print(nm,'C',r['Cfull'],'t',r['target'],'Rfull',r['Rfull'],'roots',rr,flush=True)
 # intersection of intervals Q>=0 at known points (choose interval containing each Cfull)
 lo=max(rr[0] for rr in out['roots_Q_ge_0'].values() if len(rr)>=2); hi=min(rr[1] for rr in out['roots_Q_ge_0'].values() if len(rr)>=2)
 out['known_C0_intersection']=[lo,hi]
 print('intersection',lo,hi)
 C_H=q.stats3(pH)['Cfull']; Cstar=(lo+hi)/2
 out['Candidates']={'C_H':C_H,'Cstar_mid':Cstar,'C_at_1':1.0}
 # evaluate Q at C0=C_H and Cstar on known
 for label,C0 in [('C_H',C_H),('Cstar',Cstar)]:
  out[label]={'C0':C0,'n3_Q':{},'n6_Q':{}}
  for nm,p in pts.items(): out[label]['n3_Q'][nm]=q.Q3(p,C0)['Q_over_m2']
  # n6 products
  Hp=pH; out[label]['n6_Q']['HxH']=q.Q6_product(Hp,Hp,C0)['Q_over_m2']; out[label]['n6_Q']['p1^3xH']=q.Q6_product(pts['p1^3'],Hp,C0)['Q_over_m2']; out[label]['n6_Q']['uniform6']=q.Q6_product(np.ones(343)/343,np.ones(343)/343,C0)['Q_over_m2']
  out[label]['n6_Q']['p_outer']=q.Q_outer(C0)['Q_over_m2']
  print(label,C0,out[label]['n3_Q'],out[label]['n6_Q'],flush=True)
 out['outer_stats']=q.outer_stats(); print('outer',out['outer_stats'])
 with open(os.path.join(OUT,'01_eval_Q.json'),'w') as f: json.dump(out,f,indent=1)
 print('wrote')
if __name__=='__main__': main()
