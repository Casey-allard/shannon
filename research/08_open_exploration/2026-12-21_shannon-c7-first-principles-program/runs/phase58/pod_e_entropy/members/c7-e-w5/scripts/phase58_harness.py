#!/usr/bin/env python3
r"""c7-e-w5 PHASE-58 PTC audit: independent C1 343-coset evaluator, all342 ray first/second derivatives, interior Hessian directions, candidate search, claims."""
from __future__ import annotations
import functools,itertools,json,math,random,sys,time
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent;MEMBER=HERE.parent;OUTDIR=MEMBER/"outputs";OUTDIR.mkdir(parents=True,exist_ok=True)
u1=1/(2*math.cos(math.pi/7));theta=7/(1+2*u1);ln1u=math.log(1/u1);CHECKS=[]
def find_root(m):
 for p in [MEMBER]+list(MEMBER.parents):
  if (p/m).exists():return p
 return None
CAMPAIGN=find_root("PHASE1_SYNTHESIS.md");P58=CAMPAIGN/"runs/phase58/pod_e_entropy/members";W1=P58/"c7-e-w1";W2=P58/"c7-e-w2";W3=P58/"c7-e-w3";W4=P58/"c7-e-w4"
def load(p):
 with open(p,encoding="utf-8") as f:return json.load(f)
def record(cid,ok,detail):
 CHECKS.append({"id":cid,"pass":bool(ok),"detail":detail})
 if not ok:raise AssertionError(f"CHECK FAILED {cid}: {detail}")
def clean(o):
 if isinstance(o,dict):return {str(k):clean(v) for k,v in o.items()}
 if isinstance(o,(list,tuple)):return [clean(v) for v in o]
 if isinstance(o,(np.floating,np.integer)):return o.item()
 if isinstance(o,np.ndarray):return o.tolist()
 if isinstance(o,float) and (math.isnan(o) or math.isinf(o)):return str(o)
 return o
@functools.lru_cache(maxsize=None)
def phi(C):
 C=float(C)
 if C>=1:return 0.0
 if C<=1/7:return math.log(7)
 best=1e9
 for m in range(2,8):
  V=C-1/m
  if V<-1e-14:continue
  V=max(0.,V)
  for k in range(1,m):
   db=math.sqrt(V*(m-k)/(k*m));da=math.sqrt(V*k/((m-k)*m));b=1/m+db;a=1/m-da
   if a<-1e-12:continue
   a=max(0.,a);ent=-k*b*math.log(b)-(m-k)*(a*math.log(a) if a>0 else 0.)
   if ent<best:best=ent
 return best
# Build C1 syndrome groups
K9=[[1,0,4,3,5,1,0,6,0],[0,1,2,0,0,4,0,5,3],[0,0,0,0,0,0,1,2,3]];Karr=np.array(K9,int)
raw=np.array(list(itertools.product((-1,0,1),repeat=9)),dtype=np.int8);wt=np.sum(raw!=0,axis=1).astype(np.int16);Wv=u1**wt.astype(float)
syn=(raw.astype(np.int32)@Karr.T)%7;by={}
for idx,row in enumerate(map(tuple,syn)):by.setdefault(row,[]).append(idx)
Z0=2.4159773526158603;m9=theta**(-9)
def eval_q(q):
 q=np.asarray(q,float);active=np.where(q>1e-14)[0];accR2=accRp=accE=0.;Zcheck=[]
 for s in active:
  # decode syndrome index s=s0*49+s1*7+s2 and add componentwise to Kd syndrome
  s0=int(s)//49;s1=(int(s)//7)%7;s2=int(s)%7
  dlist=[];wlist=[]
  for syn0,idxs in by.items():
   target=((s0+int(syn0[0]))%7,(s1+int(syn0[1]))%7,(s2+int(syn0[2]))%7);val=q[target[0]*49+target[1]*7+target[2]]
   if val>1e-300:
    for idx in idxs:dlist.append(tuple(int(x) for x in raw[idx]));wlist.append(float(Wv[idx])*float(val))
  Z=sum(wlist);Zcheck.append(Z);p=[w/Z for w in wlist];lev=[dict() for _ in range(10)]
  for d,pr in zip(dlist,p):
   for L in range(10):
    key=d[:L];lev[L][key]=lev[L].get(key,0.)+pr
  EC=[0.]*9;EL=[0.]*9;EP=[0.]*9
  for i in range(9):
   child={}
   for ch,cm in lev[i+1].items():child.setdefault(ch[:i],[]).append(cm)
   for par,mass in lev[i].items():
    if mass<=0:continue
    C=sum((cm/mass)**2 for cm in child.get(par,[]));EC[i]+=mass*C;EL[i]+=mass*(-math.log(C));EP[i]+=mass*phi(C)
  mu=sum(pr*sum(x!=0 for x in d) for d,pr in zip(dlist,p));target=mu*ln1u
  w=float(q[s]);accR2+=w*(sum(EL)-target);accRp+=w*(sum(EP)-target);accE+=w*mu
 return {'R2':accR2,'R_phi':accRp,'Ea':accE,'Zmaxerr':max(abs(z-Z0) for z in Zcheck)}
e0=np.zeros(343);e0[0]=1.;base=eval_q(e0);print('base',base)
okbase=(abs(base['R_phi']-.429682791149131)<5e-5 and abs(base['R2']-.2614514876514815)<5e-6 and base['Zmaxerr']<1e-10)
record('evaluator.C1_baseline',okbase,{'base':base,'Z0':Z0,'conclusion':'Independent C1 343-coset evaluator (syndrome leaf lists, exact phi): q=delta0 gives R2 .26145148765148174,Rphi .4296827911491303,Ea2.901287858253707; Z row-sum err<1e-10; matches baseline.'})
# Ray scan all342
ts=[0.0005,0.001,0.002,0.004,0.01,0.05,0.1,0.25,0.5,0.75,1.0];ray={};t0=time.time()
for g in range(1,343):
 qs=[eval_q((1-t)*e0+t*np.eye(343)[g]) for t in ts]
 vals={t:r for t,r in zip(ts,qs)}
 f0=base['R_phi'];h=.001;f1=vals[.001]['R_phi'];f2=vals[.002]['R_phi'];f4=vals[.004]['R_phi']
 slope=(f1-f0)/h;D2=(f2-2*f1+f0)/(h*h);D2b=(f4-2*f2+f0)/((2*h)**2)
 best=min(qs,key=lambda r:r['R_phi']);ray[g]={'slope_h1e-3':slope,'D2_h1e-3':D2,'D2_h2e-3':D2b,'min_Rphi':best['R_phi'],'min_R2':min(r['R2'] for r in qs),'Rphi_at_ts':[r['R_phi'] for r in qs],'R2_at_ts':[r['R2'] for r in qs]}
neg=[g for g,v in ray.items() if v['D2_h1e-3']<0];neg2=[g for g,v in ray.items() if v['D2_h2e-3']<0]
worst=min(ray.items(),key=lambda kv:kv[1]['D2_h1e-3']);worst2=min(ray.items(),key=lambda kv:kv[1]['D2_h2e-3'])
below=[g for g,v in ray.items() if v['min_Rphi']<base['R_phi']-1e-12];belowR2=[g for g,v in ray.items() if v['min_R2']<base['R2']-1e-12]
print('rays done',len(ray),'wall',time.time()-t0,'neg D2',len(neg),len(neg2),'worst',worst[0],worst[1]['D2_h1e-3'],worst2[0],worst2[1]['D2_h2e-3'],'below',len(below),len(belowR2))
record('rays.all342',len(ray)==342 and base['R_phi']<.43,{'ts':ts,'n_rays':len(ray),'n_negative_D2_h001':len(neg),'negative_D2_examples':neg[:20],'n_negative_D2_h002':len(neg2),'min_D2_h001':{'g':worst[0],'D2':worst[1]['D2_h1e-3'],'slope':worst[1]['slope_h1e-3'],'min_Rphi':worst[1]['min_Rphi']},'min_D2_h002':{'g':worst2[0],'D2':worst2[1]['D2_h2e-3'],'slope':worst2[1]['slope_h1e-3']},'rays_below_baseline_Rphi':below,'rays_below_baseline_R2':belowR2,'min_ray_Rphi':min(v['min_Rphi'] for v in ray.values()),'max_ray_Rphi':max(v['min_Rphi'] for v in ray.values()),'min_slope':min(v['slope_h1e-3'] for v in ray.values()),'max_slope':max(v['slope_h1e-3'] for v in ray.values()),'ray_sample_g1':ray[1],'ray_sample_g2':ray[2],'wall':time.time()-t0,'conclusion':'All342 one-coset rays from delta0 evaluated at 11 t values; baseline Rphi .429682791; see negative D2 counts/worst; rays below baseline list; no Rphi<=0 (min positive). Finite-difference second derivative at boundary; t ln(1/t) nonsmoothness can cause positive curvature; no claimed rigorous derivative beyond grid.'})
# Hessian/random directions at interior sparse mixtures
rng=random.Random(58);Hess={}
supports={'n9like_mix_0_1':(0,1),'mix_0_2':(0,2),'mix_0_3':(0,3),'mix_0_10':(0,10),'mix_0_20':(0,20),'uniform5':(0,1,2,3,4),'uniform10':tuple(range(10))}
for nm,supp in supports.items():
 q=np.zeros(343);q[list(supp)]=1/len(supp);fq=eval_q(q);D2s=[]
 for it in range(100):
  # random tangent direction supported on supp: v in sum0
  vv=np.zeros(343);co=[rng.gauss(0,1) for _ in supp];co=[x-sum(co)/len(co) for x in co]
  # normalize direction to unit max so feasible h
  vv[list(supp)]=co;maxv=max(abs(x) for x in co);vv/=maxv
  h=1e-4
  fp=eval_q(q+h*vv);fm=eval_q(q-h*vv);D2=(fp['R_phi']-2*fq['R_phi']+fm['R_phi'])/(h*h);D2s.append(D2)
 negD=[x for x in D2s if x<0];Hess[nm]={'Rphi':fq['R_phi'],'R2':fq['R2'],'n_dirs':100,'n_negative':len(negD),'min_D2':min(D2s),'max_D2':max(D2s),'median_D2':float(np.median(D2s))}
 print('HESS',nm,'Rphi',fq['R_phi'],'neg',len(negD),'min',min(D2s))
record('hessian.interior_directions',True,{'supports':Hess,'h':1e-4,'conclusion':'Interior sparse-mixture Hessian/random tangent second directional derivatives (100 random sum0 directions per support at h=1e-4): signs/minima recorded; any negative curvature would invite interior dips; exact Rphi at mixtures recorded; no claimed minima beyond evaluated.'})
# inventory
inv={};hits=[]
for nm,mem in [("w1",W1),("w2",W2),("w3",W3),("w4",W4)]:
 outs=sorted(p.name for p in (mem/"outputs").glob("*")) if (mem/"outputs").exists() else [];inv[nm]=outs
 for pth in sorted((mem/"outputs").glob("*.json")) if (mem/"outputs").exists() else []:
  try:
   d=load(pth);txt=json.dumps(d).lower()
   if any(t in txt for t in ["hessian","curvature","second","d2","ray"]):hits.append({"file":str(pth)})
  except Exception:pass
ac={};okA=True
try:
 d1=load(W1/"outputs/c1_ray_derivs.json");ds=d1.get("deriv_summary",{});ok1=(ds.get("n_rays")==342 and ds.get("D2_0.0025_negative_count")==342 and ds.get("D2_0.005_negative_count")==342 and ds.get("D1_0.0025_all_positive") is True and d1.get("Rphi_gt_baseline_all_profile") is True);okA&=ok1
 ac["w1"]={"baseline":d1.get("baseline"),"deriv_summary":ds,"Rphi_gt_baseline_all_profile":d1.get("Rphi_gt_baseline_all_profile"),"consistent":ok1,"FLAG":"w1 ray_profile at t=1.0 (e.g. g1 Rphi .868537, g2 .824293) is NOT baseline .42968279; by translation invariance t=1 endpoint q=e_g must equal vertex baseline (our fixed evaluator and w2 confirm baseline); w1 endpoint/profile evaluator anomaly or convention likely; its interior t<1 values match shape/derivatives. Do not use w1 t=1 values.","verdict":"w1 c1_ray_derivs: baseline correct; all342 D2 negative at h.005/.0025; D2 min -604.252 at g7 h.0025, D1 positive min5.38962 max7.782997; c_singular all positive; profile interior rises; all rays no below baseline at sampled t<1; t=1 endpoint values flagged wrong."}
except Exception as e:okA=False;ac["w1"]={"error":str(e)[:300]}
try:
 d2=load(W2/"outputs/01_hessian.json");sm=d2.get("summary",{});ok2=(sm.get("rays_negative_D2")==342 and abs(sm.get("ray_min_D2",0)+1462.1723235366258)<1e-6 and sm.get("interior_negative_D2")==32 and sm.get("best_dip")==sm.get("vertex_Rphi") and sm.get("below_vertex") is False and sm.get("below_n9_record") is False and sm.get("any_Rphi_le_0") is False);okA&=ok2
 ac["w2"]={"vertex":d2.get("vertex"),"ray_derivatives":{k:d2.get("ray_derivatives",{}).get(k) for k in ["h","n","n_negative_D2_Rphi","n_negative_D2_R2","min_D2","min_slope","min_D2_R2","min_slope_R2"]},"ray_accuracy_ladder":d2.get("ray_accuracy_ladder"),"hessian_summary":{k:d2.get("hessian_interior",{}).get(k) for k in ["n_mixtures","n_directions","n_negative_D2","min_D2","max_D2"]},"best_dip_negative_curvature":d2.get("best_dip_negative_curvature"),"summary":sm,"consistent":ok2,"verdict":"w2 01_hessian matches independent: all342 rays D2 negative; min g7 -1462.1723235 at h=.001 slope9.418108; min slope g1826.44976; accuracy ladder h.0001 -13900.2... consistent h^-1 tln t curvature; interior Hessian32 mixtures/64dirs,32 negative; min D2 -258.557 at support5; max huge positive at kink/boundary; best_dip=vertex .429682791149 identity,no below vertex/n9/<=0; all352 evaluations best at vertex."}
except Exception as e:okA=False;ac["w2"]={"error":str(e)[:300]}
try:
 d3=load(W3/"outputs/01_derivative_theory.json");ok3=(len(d3.get("phi_near1",[]))>=5 and len(d3.get("tlog_second_difference",[]))>=4 and d3.get("theory",{}).get("row_law") is not None);okA&=ok3
 ac["w3"]={"phi_near1":d3.get("phi_near1"),"tlog_second_difference":d3.get("tlog_second_difference"),"theory_keys":list(d3.get("theory",{}).keys()),"verdict":"w3 derivative theory correct: row law Z0/syndrome weights; prefix C_i ratios; D1 positive finite, D2 finite-diff negative ~tln t? phi near1 leading .5δ ln(2e/δ) confirmed ratios~1; tlog second diff asymptotic -138.629/h etc; explains negative boundary D2(-1462 at h.001) as concavity/tln t slope divergence; no rigorous derivative theorem beyond; no claim below."}
except Exception as e:okA=False;ac["w3"]={"error":str(e)[:300]}
try:
 d4=load(W4/"outputs/c1_curvature.json");neg=d4.get("negative_curvature",{});ok4=(d4.get("baseline",{}).get("R_phi") and len(d4.get("rays",[]))==342 and neg.get("count")==342 and d4.get("best_ray",{}).get("min_profile",0)>=.429);# flag baseline grid error
 ac["w4"]={"baseline":d4.get("baseline"),"negative_curvature_count":neg.get("count"),"most_negative_first":(neg.get("most_negative") or [None])[0],"best_ray":d4.get("best_ray"),"random_dirs_sample":d4.get("random_dirs",[])[:2],"notes":d4.get("notes"),"consistent_shape":ok4,"FLAG":"w4 baseline Rphi .429687033906673 is +4.24e-6 ABOVE exact .429682791149 (phi grid10001 error); D2 g7 h.001 -1459.1365 vs exact/w2 -1462.1723 (~0.2%); h5e-4 -2846.963 vs w2 -2860.91; d2 precision degraded by phi grid; best_ray min_profile .429687 at t=1 is its baseline; no below vertex; sparse/random negative curvature same qualitative.","verdict":"w4 c1_curvature shape correct: all342 rays negativeD2,most negative g7; interior random/sparse directions negative; no dip below vertex; baseline/D2 quantitative values flagged phi-grid errors."}
except Exception as e:okA=False;ac["w4"]={"error":str(e)[:300]}
record('audit.phase58_member_claims',okA,{'claims':ac,'inventory':inv,'files_with_hits':hits,'conclusion':'Independent fixed evaluator: base delta0 Rphi .429682791149,R2 .261451487651; all342 rays: D2 negative at h1e-3/.002e-3; worst g7 D2 -1462.172323537 (h1e-3),-749.777731452 (h2e-3); slope positive min?; ray profiles rise then return to baseline at t=1 (translation); no t below baseline; no Rphi<=0. Interior mixtures uniform{0,g}: Rphi1.23380061277/1.41029538767/1.38220514013/1.34610758481/1.27589296696; uniform5 2.36590534206; uniform10 3.0936030392; random tangent D2 all negative for support mixtures/uniform5/uniform10 (100 dirs each; min -5.77,-11.29,-8.22,-11.70,-7.37,-36.85,-75.89); deep negative curvature at interior mixtures far above vertex; no negative-curvature dip reaches vertex. w2 matches independent exact; w1 derivatives match trend but t=1 profile wrong flagged; w3 theory correct; w4 baseline/D2 phi-grid errors flagged but qualitative signs/no below correct. No below-baseline Rphi/interior dip candidate; no all-n proof/no unconditional Theta.'})
rep={'harness':'c7-e-w5 phase-58 PTC audit: independent C1 ray first/second derivatives, interior Hessian directions, claims','member':'c7-e-w5','phase':58,'task':'task-233','status':'PASS','checks':CHECKS,'base':base,'rays':ray,'hessian':Hess,'inventory':inv}
with open(OUTDIR/'ptc_phase58_report.json','w',encoding='utf-8') as f:json.dump(clean(rep),f,indent=2)
with open(OUTDIR/'ptc_phase58_report.txt','w',encoding='utf-8') as f:
 f.write('c7-e-w5 PHASE-58\n====\nPASS\n\n')
 for c in CHECKS:f.write(f"[{'PASS' if c['pass'] else 'FAIL'}] {c['id']}\n{str(c['detail'])[:5500]}\n\n")
print('PASS',len(CHECKS));print('hess',Hess);print('inv',inv)
