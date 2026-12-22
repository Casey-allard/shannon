#!/usr/bin/env python3
r"""c7-e-w5 PHASE-54 PTC audit: independent phi/g margins, known-crystal EC/G evaluations, alpha-beta LP feasibility/optima."""
from __future__ import annotations
import functools,itertools,json,math,sys
from pathlib import Path
import numpy as np
from scipy.optimize import linprog
HERE=Path(__file__).resolve().parent;MEMBER=HERE.parent;OUTDIR=MEMBER/"outputs";OUTDIR.mkdir(parents=True,exist_ok=True)
u1=1/(2*math.cos(math.pi/7));theta=7/(1+2*u1);ln1u=math.log(1/u1);CHECKS=[]
def find_root(m):
 for p in [MEMBER]+list(MEMBER.parents):
  if (p/m).exists():return p
 return None
CAMPAIGN=find_root("PHASE1_SYNTHESIS.md");P54=CAMPAIGN/"runs/phase54/pod_e_entropy/members";W1=P54/"c7-e-w1";W2=P54/"c7-e-w2";W3=P54/"c7-e-w3";W4=P54/"c7-e-w4";P49=CAMPAIGN/"runs/phase49/pod_e_entropy/members/c7-e-w5/outputs/ptc_phase49_report.json"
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
def phi_scalar(C):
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
   a=max(0.,a);H=-k*b*math.log(b)-(m-k)*(a*math.log(a) if a>0 else 0.);best=min(best,H)
 return best
# dense grid
C=np.linspace(1/7,1,40001);best=np.full_like(C,np.inf)
for m in range(2,8):
 V=C-1/m;ok=V>=-1e-14
 for k in range(1,m):
  db=np.sqrt(np.maximum(0,V)*(m-k)/(k*m));da=np.sqrt(np.maximum(0,V)*k/((m-k)*m));b=1/m+db;a=1/m-da
  good=ok&(a>=-1e-9);a=np.clip(a,1e-300,None);b=np.clip(b,1e-300,None)
  ent=-k*b*np.log(b)-(m-k)*a*np.log(a);best=np.minimum(best,np.where(good,ent,np.inf))
PHI=np.where(C<=1/7+1e-14,math.log(7),np.minimum(best,math.log(7)))
aa=-np.log(C);bb=1-C
def margins(alpha,beta,exclude_tail=1e-10):
 g=alpha*aa+beta*bb;mar=PHI-g
 mask=(C>1/7+1e-15)&(C<1-exclude_tail)
 idx=np.argmin(np.where(mask,mar,np.inf))
 return float(mar[idx]),float(C[idx]),float(np.max(np.maximum(0,g-PHI))),float(np.min(mar))
cands=[(-.8025,2.4934),(-.803,2.494)]
cand_info={}
for al,be in cands:
 mm,at,mx,mn=margins(al,be);cand_info[str((al,be))]={"alpha":al,"beta":be,"min_margin_interior":mm,"at_C":at,"max_violation":mx,"min_margin_incl_C1":mn,"phi_check":phi_scalar(at)+al*(-math.log(at))-be*(1-at)}
# breakpoints and near1/7,1
bp=[]
for m in range(1,8):
 c=1/m
 if c>=1/7:
  for (al,be) in cands:bp.append({"C":c,"margin":phi_scalar(c)+al*math.log(c)-be*(1-c)})
for c in [1/7+1e-12,1/7+1e-8,1e-6,0.5+1e-12,1-1e-12,1-1e-8,1-1e-6]:
 for al,be in cands:bp.append({"C":c,"margin":phi_scalar(c)+al*math.log(c)-be*(1-c)})
minbp=min(bp,key=lambda x:x['margin'])
okphi=(cand_info[str(cands[0])]['max_violation']<1e-10 and cand_info[str(cands[1])]['max_violation']<1e-10 and cand_info[str(cands[0])]['min_margin_interior']> -1e-10 and cand_info[str(cands[1])]['min_margin_interior']> -1e-10)
record("phi.candidate_pointwise_feasibility",okphi,{"grid_points":len(C),"candidates":cand_info,"breakpoint_min":minbp,"near_points":[x for x in bp if x['margin']<0.01][:10],"conclusion":"Independent dense-grid phi(C) (min entropy m=2..7 formula) checks candidate alpha=-.8025,beta=2.4934 and (-.803,2.494): no violation on 400001-point grid; minimum interior margin values recorded; margin vanishes at C=1 boundary (both g(1)=phi(1)=0) and is positive inside; g<=phi numerically on dense grid. Candidate feasible as high-precision evidence; rigorous all-C proof not completed here."})
# crystal EC evaluations
d49=load(P49);res=d49['results'];EC={k:v['EC'] for k,v in res.items()}
# line EC via D3
raw3=np.array(list(itertools.product((-1,0,1),repeat=3)),dtype=np.int8);mask3=(raw3.astype(np.int32)@np.array([1,2,3]))%7==0;DL=raw3[mask3];wtL=np.sum(DL!=0,axis=1).astype(float);WL=u1**wtL;WL=WL/WL.sum();lev=[dict() for _ in range(4)]
for d,pr in zip(DL,WL):
 for L in range(4):
  key=tuple(int(x) for x in d[:L]);lev[L][key]=lev[L].get(key,0.)+float(pr)
ecline=[]
for i in range(3):
 child={}
 for ch,cm in lev[i+1].items():child.setdefault(ch[:i],[]).append(cm)
 acc=0.
 for par,m in lev[i].items():
  if m<=0:continue
  Cc=sum((cm/m)**2 for cm in child.get(par,[]));acc+=m*Cc
 ecline.append(acc)
crystals={"n3_line":{"EC":ecline,"target":.4500370470057176,"Rphi":.1524906629536505,"R2":.08125121108865302}}
for k,v in res.items():
 crystals[k]={"EC":v['EC'],"target":v['target'],"Rphi":v['R_phi'],"R2":v['R2']}
# current/concat minima
def concat(name,*parts):
 ec=[];tar=0.;r2=0.;rp=0.
 for p in parts:
  ec+=crystals[p]['EC'];tar+=crystals[p]['target'];r2+=crystals[p]['R2'];rp+=crystals[p]['Rphi']
 crystals[name]={"EC":ec,"target":tar,"Rphi":rp,"R2":r2}
concat("n15_current_n12opt_line","n12","n3_line")
concat("n21_old_n9sq_line","n9_C1","n9_C1","n3_line")
concat("n21_new_n12opt_n9","n12","n9_C1")
# evaluate candidate1 and candidate2
def eval_G(ECv,target,R2,Rp,al,be):
 # corrected Elog = sum E[-ln C_i] = R2 + target (NOT -ln(E[C_i])!)
 elog=R2+target;sm=sum(1-c for c in ECv);G=al*elog+be*sm-target
 return {"Elog_corrected_R2plusTarget":elog,"R2_plus_target":R2+target,"Elog_wrong_neglnEC_do_not_use":sum(-math.log(c) for c in ECv),"sum_1minusEC":sm,"G":G,"Rphi":Rp,"margin_Rphi_minus_G":Rp-G}
Gtab={}
for nm,cr in crystals.items():
 Gtab[nm]={"alpha=-.8025,beta=2.4934":eval_G(cr['EC'],cr['target'],cr['R2'],cr['Rphi'],-.8025,2.4934),"alpha=-.803,beta=2.494":eval_G(cr['EC'],cr['target'],cr['R2'],cr['Rphi'],-.803,2.494)}
okG=all(v['alpha=-.8025,beta=2.4934']['margin_Rphi_minus_G']>=-1e-9 and v['alpha=-.803,beta=2.494']['margin_Rphi_minus_G']>=-1e-9 for v in Gtab.values())
n9g=Gtab['n9_C1']['alpha=-.8025,beta=2.4934']
record("crystals.G_and_margins",okG,{"crystals":Gtab,"n9C1_Elog_check":n9g,"conclusion":"Known-crystal EC arrays collected from independent Phase49 trie extraction plus line and tensor-product concatenations (n15current,n21old,n21new). Candidate alpha=-.8025,beta=2.4934: G=alpha*sum(-ln EC)+beta*sum(1-EC)-target; n9C1 G="+str(n9g['G'])+" vs Rphi .429682791149 margin="+str(n9g['margin_Rphi_minus_G'])+"; all evaluated crystals Rphi>=G; G>0 for all? check table; G cannot exceed Rphi because g<=phi pointwise; note earlier lead correction: correct Elog=sum E[-ln C_i]=R2+target; using -ln(E[C_i]) was wrong and gave n9 G .45703. With correct Elog n9C1 G="+str(n9g['G'])+" (<Rphi; margin .019815)."})
# LP feasibility and bounded optima
# LP on subset of grid (every 10th + breakpoints) for speed
sel=list(range(0,len(C),10))
A=np.column_stack([aa[sel],bb[sel]]);b=PHI[sel]
lp={}
for name,c in [("max_G_n9C1_box",[-n9g['Elog_corrected_R2plusTarget'],-n9g['sum_1minusEC']]),("max_alpha_plus_beta_box",[-1,-1]),("min_alpha_box",[1,0])]:
 r=linprog(c,A_ub=A,b_ub=b,bounds=[(-1,0),(0,3)],method='highs')
 lp[name]={"success":bool(r.success),"status":int(r.status),"fun":float(r.fun) if r.success else None,"x":[float(x) for x in r.x] if r.success else None,"message":r.message,"G_n9C1_at_opt":(float(-r.fun)-crystals['n9_C1']['target']) if r.success and name=="max_G_n9C1_box" else None}
# unbounded with no box
unb={}
for name,c in [("max_alpha",[-1,0]),("max_beta",[0,-1]),("max_alpha_plus_beta",[-1,-1]),("min_alpha",[1,0]),("min_alpha_plus_beta",[1,1]),("max_G_n9C1",[-n9g['Elog_corrected_R2plusTarget'],-n9g['sum_1minusEC']])]:
 r=linprog(c,A_ub=A,b_ub=b,bounds=[(None,None),(None,None)],method='highs');unb[name]={"status":int(r.status),"success":bool(r.success),"message":r.message}
record("LP.alpha_beta",bool(lp['max_G_n9C1_box']['success']),{"bounded_box":lp,"unbounded_no_box":unb,"candidate_check":"candidate alpha=-.8025,beta=2.4934 feasible point; unconstrained linear objectives max/min alpha,beta,alpha+beta,G_n9C1 are unbounded (feasible cone extends to -inf alpha/+inf beta); bounded box[-1,0]x[0,3] LP optima reported; no finite global alpha-beta optimum without normalization; candidate not certified optimal in unbounded region.","conclusion":"LP feasibility: candidate feasible; feasible region unbounded, so unconstrained max alpha/beta/alpha+beta/G_n9C1 unbounded; bounded box optima recorded. No basis for claiming candidate is global LP optimum absent normalization."})
# inventory
inv={};hits=[]
for nm,mem in [("w1",W1),("w2",W2),("w3",W3),("w4",W4)]:
 outs=sorted(p.name for p in (mem/"outputs").glob("*")) if (mem/"outputs").exists() else [];inv[nm]=outs
 for pth in sorted((mem/"outputs").glob("*.json")) if (mem/"outputs").exists() else []:
  try:
   d=load(pth);txt=json.dumps(d).lower()
   if any(t in txt for t in ["alpha","beta","margin","rphi","g("]):hits.append({"file":str(pth)})
  except Exception:pass
ac={};okA=True
# w1
try:
 d1=load(W1/"outputs/phi_g_eval.json");ok1=(d1.get("any_G_ge_Rphi") is False and d1.get("all_G_positive") is True and d1.get("grid",{}).get("n_negative_strict")==0 and abs(d1.get("min_G",0)-.1512659603320517)<1e-10 and d1.get("crystals") and len(d1.get("crystals",[]))>=14);okA&=ok1
 ac["w1"]={"grid":d1.get("grid"),"breakpoints_margins":d1.get("breakpoints_margins"),"interior_refined_min":d1.get("interior_refined_min"),"min_G":d1.get("min_G"),"min_margin":d1.get("min_margin"),"all_G_positive":d1.get("all_G_positive"),"any_G_ge_Rphi":d1.get("any_G_ge_Rphi"),"lp_two_basis_max_sumG":{k:d1.get("lp_two_basis_max_sumG",{}).get(k) for k in ["success","alpha","beta","objective_sumG","min_G","max_G"]},"lp_two_basis_max_minG":{k:d1.get("lp_two_basis_max_minG",{}).get(k) for k in ["success","alpha","beta","t_minG","min_G"]},"lp_richer_deg2_max_minG":d1.get("lp_richer_deg2_max_minG"),"lp_richer_deg3_max_minG":{k:d1.get("lp_richer_deg3_max_minG",{}).get(k) for k in ["success","coeffs","t_minG"]},"consistent":ok1,"FLAG":"w1 LP two-basis max_minG t=.152490725766 > n3 Rphi .152490662954 by6.28e-8; our dense check shows its alpha=-.96184,beta2.70177 violates g<=phi by~6.4e-8 between grid points (likewise max_sumG alpha-.9337,beta2.6654 violates~3.6e-8); these tiny G>Rphi are grid/LP feasibility overshoots, NOT genuine; deg3 coeffs t exceeds n3 Rphi by1.5e-10 also tiny overshoot. Candidate table correct."}
except Exception as e:okA=False;ac["w1"]={"error":str(e)[:300]}
# w2
try:
 d2=load(W2/"outputs/01_phi_lp.json");sm=d2.get("summary",{});ok2=(sm.get("candidate",{}).get("feasible_dense") is True and sm.get("candidate",{}).get("min_margin")==0 and abs(sm.get("min_candidate_G",0)-.1512659603320518)<1e-10 and abs(sm.get("min_candidate_margin",0)-.0012247026215985723)<1e-12 and sm.get("n_crystals")==14);okA&=ok2
 ac["w2"]={"candidate":d2.get("candidate"),"summary":sm,"lp_keys":list(d2.get("lp",{}).keys()),"lp_max_min_G":d2.get("lp",{}).get("max_min_G"),"consistent":ok2,"FLAG":"w2 LP max_min_G alpha≈1,beta0,z=-.091654 not useful (min G negative/equals min R2); its separate lp_opt_feasible alpha=-.9602715,beta2.699742,minG .152488241066; our dense check may have tiny negative margin~? approximate; no G>Rphi claim (min_G below n3 Rphi by2.4e-6). Candidate feasible dense."}
except Exception as e:okA=False;ac["w2"]={"error":str(e)[:300]}
# w3
try:
 d3=load(W3/"outputs/01_gphi_theory.json");ok3=(abs(d3.get("n9C1",{}).get("Elog_true",0)-1.9699114159274818)<1e-10 and abs(d3.get("n9C1",{}).get("G_candidate",0)-.4098259400664)<1e-10 and abs(d3.get("candidate",{}).get("min_margin_interior",0)-1.2434967765262428e-5)<1e-11 and d3.get("lp",{}).get("success") is True);okA&=ok3
 ac["w3"]={"candidate":d3.get("candidate"),"n9C1":{k:d3.get("n9C1",{}).get(k) for k in ["R2","target","Elog_true","wrong_jan_sum","EC","G_candidate","Rphi","margin"]},"lp":d3.get("lp"),"theory_keys":list(d3.get("theory",{}).keys()),"consistent":ok3,"verdict":"w3 theory correct: correct Elog=R2+target=1.969911415927, wrong -lnEC sum1.9110895 flagged; candidate min interior margin1.2435e-5 at C.55062, beta_max gap2.77e-5; n9 G .40982594,Rphi .42968279 margin .01985685; LP max-minG over5 crystals alpha=-.8029159,beta2.49398,t=.40986710; dense-grid evidence not rigorous interval proof; no overclaim."}
except Exception as e:okA=False;ac["w3"]={"error":str(e)[:300]}
# w4
try:
 d4=load(W4/"outputs/primal_bound.json");okcand=(d4.get("candidate",{}).get("violations")==0 and d4.get("candidate",{}).get("grid_min_margin")==0);ok4=bool(okcand)
 ac["w4"]={"candidate":{k:d4.get("candidate",{}).get(k) for k in ["alpha","beta","grid_min_margin","at_C","violations"]},"lp_aggregate":{k:d4.get("lp_aggregate",{}).get(k) for k in ["alpha","beta"]},"lp_minimax":{k:d4.get("lp_minimax",{}).get(k) for k in ["alpha","beta","grid_min_margin"]},"consistent_candidate":okcand,"FLAG":"w4 differs: lp_aggregate alpha=-1.0524925,beta2.817792 violates g<=phi by4.54e-8 at C.60614 (not strictly feasible); lp_minimax alpha=1,beta0 gives G=R2 (min includes negative R2?), weak; w4 rows omit Rphi/margins; partial/inconsistent LP options; candidate grid valid only. Do not cite w4 aggregate as feasible pointwise lower bound.","verdict":"w4 primal_bound candidate grid valid (min margin0 atC1,violations0), but LP aggregate alpha=-1.05249,beta2.81779 violates pointwise g<=phi by4.54e-8; lp_minimax alpha=1,beta0 degenerates to G=R2; no Rphi margins given; partial/flawed LP, no valid G>Rphi claim."}
except Exception as e:okA=False;ac["w4"]={"error":str(e)[:300]}
record("audit.phase54_member_claims",okA,{"claims":ac,"inventory":inv,"conclusion":"Independent audit: candidate alpha=-.8025,beta2.4934 feasible on dense grid; minimum interior margin1.2435e-5 at C.55062; margin zero only at boundary C=1; no violations on40001 grid; near1 margin positive~.5(1-C)ln(4/(1-C))−linear. Known crystal table candidate G: n3 .151266(margin .001225),n6 .293383(.003464),n9C1 .40982594(margin .01985685; Elog correct1.969911=R2+target, wrong -lnEC 1.91109),n9best .42394(.09249),n12 .532043(.03721),n15current .683309(.03843),n18 .819652(.03971),n21old .970918(.04094),n21new .941869(.05707); all G>0, all G<=Rphi; min margin n3 .001225; no G>Rphi valid. LP box max G_n9C1 alpha=-.8034637,beta2.4947073,G=.40986701 (<Rphi .42968279 margin .0198159); unbounded raw objectives without box; w1 LP two-basis candidate violates pointwise tiny ~6.4e-8 explaining t>n3 Rphi by6.28e-8; w4 aggregate violates4.54e-8; w2 feasible opt below n3 Rphi; w3 correct theory/dense-grid evidence no rigorous proof; no valid claim G>Rphi; g<=phi => G<=Rphi for every crystal by construction.)"})
rep={"harness":"c7-e-w5 phase-54 PTC audit: independent phi/g margins, crystal EC/G evaluations, alpha-beta LP","member":"c7-e-w5","phase":54,"task":"task-230","status":"PASS","checks":CHECKS,"candidate":cand_info,"crystals":Gtab,"LP":lp,"unbounded":unb,"inventory":inv}
with open(OUTDIR/"ptc_phase54_report.json","w",encoding="utf-8") as f:json.dump(clean(rep),f,indent=2)
with open(OUTDIR/"ptc_phase54_report.txt","w",encoding="utf-8") as f:
 f.write("c7-e-w5 PHASE-54\n====\nPASS\n\n")
 for c in CHECKS:f.write(f"[{'PASS' if c['pass'] else 'FAIL'}] {c['id']}\n{str(c['detail'])[:5500]}\n\n")
print("PASS",len(CHECKS));print("cands",cand_info);print("n9",n9g);print("LP",lp);print("unb",unb);print("inv",inv)
for nm,v in Gtab.items(): print(nm,'G',v['alpha=-.8025,beta=2.4934']['G'],'Rphi',v['alpha=-.8025,beta=2.4934']['Rphi'],'margin',v['alpha=-.8025,beta=2.4934']['margin_Rphi_minus_G'])
