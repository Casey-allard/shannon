#!/usr/bin/env python3
"""Phase-58 w1: all342 coset rays from q=delta0 at C1 n9 Rphi-best plane.
Exact c1_coset.eval_q; high-precision forward finite differences / singular fit;
ray profiles/interior dips; seek below baseline .429682791149 or <=0."""
import sys,os,json,math,time
sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from c1_coset import eval_q
from entropy_lib import OUT
u=1/(2*math.cos(math.pi/7)); ln1u=math.log(1/u)

def ray(g,t):
 q=np.zeros(343); q[0]=1.0-t; q[g]=t; return eval_q(q)
def main():
 t0=time.time(); out={}
 base=eval_q(np.eye(1,343,0)[0]); R0=base['R_phi']; print('baseline',R0,base['R2'],base['R_J'],base['R_full'],flush=True)
 out['baseline']={k:base[k] for k in ['R2','R_phi','R_J','R_full','HminusL','Ea','target','C_full']}
 hlist=[0.02,0.01,0.005,0.0025]
 # derivative raw values at t=2h and h
 ts=sorted(set([2*h for h in hlist]+hlist))
 rays=[]
 for g in range(1,343):
  vals={}
  for t in ts:
   r=ray(g,t); vals[t]=r['R_phi']
  d1={}; d2={}
  for h in hlist:
   d1[h]=(vals[h]-R0)/h; d2[h]=(vals[2*h]-2*vals[h]+R0)/(h*h)
  # fit c,d in D1(h)=c ln(1/h)+(c+d) using small h .01,.005,.0025
  hs=np.array([.01,.005,.0025]); ys=np.array([d1[h] for h in hs]); xs=np.log(1/hs)
  A=np.column_stack([xs,np.ones(len(xs))]); coef=np.linalg.lstsq(A,ys,rcond=None)[0]; c=float(coef[0]); intercept=float(coef[1]); d=intercept-c
  pred=A@coef; resid=float(np.max(np.abs(pred-ys)))
  # predicted D2 from singular c t ln(1/t): -2*c*ln2/h
  predD2={h:float(-2*c*math.log(2)/h) for h in hlist}
  rays.append({'g':g,'Rphi_at':{str(t):float(vals[t]) for t in ts},'D1':{str(h):float(d1[h]) for h in hlist},'D2':{str(h):float(d2[h]) for h in hlist},'c_singular':c,'d':d,'intercept_c_plus_d':intercept,'fit_residual':resid,'pred_D2_from_c':predD2})
 # summaries
 d2_005=[r['D2']['0.005'] for r in rays]; d2_0025=[r['D2']['0.0025'] for r in rays]; d1_0025=[r['D1']['0.0025'] for r in rays]; cs=[r['c_singular'] for r in rays]
 idxmin005=int(np.argmin(d2_005)); idxmin0025=int(np.argmin(d2_0025)); ic=int(np.argmax(cs))
 print('D2(.005) min',min(d2_005),'g',rays[idxmin005]['g'],'max',max(d2_005),'neg count',sum(x<0 for x in d2_005)); print('D2(.0025) min',min(d2_0025),'g',rays[idxmin0025]['g'],'neg count',sum(x<0 for x in d2_0025)); print('c minmax',min(cs),max(cs),'gmaxc',rays[ic]['g'],'D2.005 all negative?',all(x<0 for x in d2_005),flush=True)
 out['deriv_summary']={'hlist':hlist,'n_rays':342,'D2_0.005_min':float(min(d2_005)),'D2_0.005_min_g':rays[idxmin005]['g'],'D2_0.005_max':float(max(d2_005)),'D2_0.005_negative_count':int(sum(x<0 for x in d2_005)),'D2_0.0025_min':float(min(d2_0025)),'D2_0.0025_min_g':rays[idxmin0025]['g'],'D2_0.0025_negative_count':int(sum(x<0 for x in d2_0025)),'D1_0.0025_min':float(min(d1_0025)),'D1_0.0025_max':float(max(d1_0025)),'D1_0.0025_all_positive':bool(all(x>0 for x in d1_0025)),'c_min':float(min(cs)),'c_max':float(max(cs)),'c_max_g':rays[ic]['g'],'c_all_positive':bool(all(x>0 for x in cs)),'mean_c':float(np.mean(cs)),'median_c':float(np.median(cs)),'max_fit_residual':float(max(r['fit_residual'] for r in rays))}
 out['rays_derivs']=rays
 # sample ray table for g=1,2,49,245,342
 out['sample_ray_table']=[r for r in rays if r['g'] in [1,2,49,245,342]]
 # profiles t values including interior; evaluate all342 rays at profile ts
 tprof=[0.01,0.05,0.1,0.2,0.25,0.4,0.5,0.6,0.75,1.0]
 prof=[]; below=0; bestprof=(1e9,None)
 for g in range(1,343):
  vals={}
  for t in tprof:
   r=ray(g,t); vals[t]=r['R_phi']
   if r['R_phi']<R0-1e-12: below+=1
   if r['R_phi']<bestprof[0]: bestprof=(r['R_phi'],(g,t))
  mn=min(vals.values()); mt=min(vals,key=vals.get); rec={'g':g,'Rphi_at':{str(t):float(vals[t]) for t in tprof},'min_Rphi_t_positive':float(mn),'argmin_t':float(mt),'margin_vs_baseline':float(mn-R0)}; prof.append(rec)
 print('profiles done; below baseline count',below,'best profile',bestprof,'time',round(time.time()-t0,1),flush=True)
 out['ray_profile']={'t_values':tprof,'rows':prof,'best_profile_Rphi':float(bestprof[0]),'best_profile_g_t':bestprof[1],'count_below_baseline':int(below),'min_profile_Rphi':float(min(x['min_Rphi_t_positive'] for x in prof)),'max_profile_Rphi':float(max(max(x['Rphi_at'].values()) for x in prof)),'min_margin_vs_baseline':float(min(x['margin_vs_baseline'] for x in prof))}
 out['ray_profile']['count_Rphi_le0']=int(sum(v<=0 for x in prof for v in x['Rphi_at'].values()))
 out['Rphi_gt_baseline_all_profile']=bool(all(x['min_Rphi_t_positive']>R0 for x in prof))
 out['wall']=round(time.time()-t0,2)
 with open(OUT/'c1_ray_derivs.json','w') as f: json.dump(out,f,indent=1)
 print('wrote wall',out['wall'])
if __name__=='__main__': main()
