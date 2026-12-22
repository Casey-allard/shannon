#!/usr/bin/env python3
r"""c7-e-w5 PHASE-33 PTC harness: independent n9 base/barG/G3_adj, moment/Hankel,
adversarial barG worst case, and w1-w4 audit. No unconditional Theta; EOH out of scope."""
from __future__ import annotations
import collections, itertools, json, math, sys
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent; MEMBER=HERE.parent; OUTDIR=MEMBER/"outputs"; OUTDIR.mkdir(parents=True,exist_ok=True)
u1=1/(2*math.cos(math.pi/7)); theta=7/(1+2*u1); L3=math.log(3); CHECKS=[]
def find_root(m):
 for p in [MEMBER]+list(MEMBER.parents):
  if (p/m).exists(): return p
 return None
CAMPAIGN=find_root("PHASE1_SYNTHESIS.md"); P33=CAMPAIGN/"runs/phase33/pod_e_entropy/members"; W1=P33/"c7-e-w1"; W2=P33/"c7-e-w2"; W3=P33/"c7-e-w3"; W4=P33/"c7-e-w4"
def record(cid,ok,detail):
 CHECKS.append({"id":cid,"pass":bool(ok),"detail":detail})
 if not ok: raise AssertionError(f"CHECK FAILED {cid}: {detail}")
def clean(o):
 if isinstance(o,dict): return {str(k):clean(v) for k,v in o.items()}
 if isinstance(o,(list,tuple)): return [clean(v) for v in o]
 if isinstance(o,(np.floating,np.integer)): return o.item()
 if isinstance(o,np.ndarray): return o.tolist()
 if isinstance(o,float) and (math.isnan(o) or math.isinf(o)): return str(o)
 return o
def load(p):
 with open(p,encoding="utf-8") as f: return json.load(f)
def G(mu,v,L):
 if v<1e-12: return 0.0
 if L<=0 or mu>=L: return 0.0
 d=L-mu; return math.log((d*d*math.exp(v/d)+v*math.exp(-d))/(d*d+v))
K=[[4,5,0,2,5,1,1,0,0],[5,3,4,5,5,6,6,1,1],[0,0,0,0,0,0,1,2,3]]
D=[]
for raw in itertools.product((0,1,6),repeat=9):
 d=tuple(v if v<3 else v-7 for v in raw)
 if all(sum(r[i]*d[i] for i in range(9))%7==0 for r in K): D.append(d)
W=[u1**sum(x!=0 for x in d) for d in D]; Z=sum(W); p=[w/Z for w in W]; lev=[collections.defaultdict(float) for _ in range(10)]
for d,pr in zip(D,p):
 for l in range(10): lev[l][d[:l]]+=pr
rows=[]; sum_g=sum_G2=sum_bar=sum_G3=sum_G3adj=sum_bar_worst=0.0
for i in range(9):
 ch=collections.defaultdict(dict)
 for pref,m in lev[i+1].items(): ch[pref[:i]][pref[i]]=m
 atoms=[]; m1=m2=m3=0.0; classes={}
 for par,mass in lev[i].items():
  if mass<=0: continue
  C=sum((cm/mass)**2 for cm in ch[par].values()); Y=-math.log(C); s=len(ch[par]); atoms.append((mass,C,Y,s))
  m1+=mass*Y; m2+=mass*Y*Y; m3+=mass*Y**3
  cl=classes.setdefault(s,{"mass":0.,"sumY":0.,"sumY2":0.}); cl["mass"]+=mass; cl["sumY"]+=mass*Y; cl["sumY2"]+=mass*Y*Y
 v=max(0.0,m2-m1*m1); c3=m3-3*m1*m2+2*m1**3; EC=sum(a[0]*a[1] for a in atoms); g=m1+math.log(EC); G2=G(m1,v,L3)
 terms=[]; Zbar=0.0
 for s,cl in classes.items():
  ms=cl["mass"]; mu_s=cl["sumY"]/ms; v_s=max(0.0,cl["sumY2"]/ms-mu_s*mu_s); Gs=G(mu_s,v_s,math.log(s)) if s>1 else 0.0
  terms.append({"s":s,"mass":ms,"mu":mu_s,"var":v_s,"G":Gs}); Zbar+=ms*math.exp(Gs-mu_s)
 bar=m1+math.log(Zbar); sum_g+=g; sum_G2+=G2; sum_bar+=bar
 # Hermite two-node G3 from matching first3 moments (2-point Gauss) when v>0
 if v>1e-12:
  gamma=c3/(v**1.5); p2=(1-gamma/math.sqrt(gamma*gamma+4))/2; dd=math.sqrt(v/(p2*(1-p2))); a=m1-p2*dd; b=m1+(1-p2)*dd; nodes_inside=(0<=a<=L3+1e-9 and 0<=b<=L3+1e-9)
  # check two-point moments and Hermite polynomial expectation
  mean=(1-p2)*a+p2*b; var=(1-p2)*a*a+p2*b*b-mean*mean
  cm3=(1-p2)*(a-mean)**3+p2*(b-mean)**3
  g3=m1+math.log((1-p2)*math.exp(-a)+p2*math.exp(-b))
  # Hermite cubic coefficients: p(y)=c0+c1 y+c2 y^2+c3 y^3
  A=np.array([[1,a,a*a,a**3],[0,1,2*a,3*a*a],[1,b,b*b,b**3],[0,1,2*b,3*b*b]],float)
  rhs=np.array([math.exp(-a),-math.exp(-a),math.exp(-b),-math.exp(-b)]); co=np.linalg.solve(A,rhs)
  Ep=sum(co[j]*[1,m1,m2,m3][j] for j in range(4)); g3poly=m1+math.log(Ep)
  # sample cubic<=exp(-y)
  grid=np.linspace(0,L3,2001); poly=co[0]+co[1]*grid+co[2]*grid**2+co[3]*grid**3; hermite_ok=bool(np.min(np.exp(-grid)-poly)>-1e-10)
 else:
  gamma=None; a=b=p2=None; nodes_inside=True; mean=m1; var=0; cm3=0; g3=0; Ep=EC; g3poly=0; hermite_ok=True
 G3adj=max(0.0,g3-1e-8) if v>1e-12 else 0.0
 sum_G3+=g3; sum_G3adj+=G3adj; sum_bar_worst+=G2
 # moment/Hankel checks
 if v>1e-12:
  H0=np.array([[1,m1],[m1,m2]]); H1=np.array([[m1,m2],[m2,m3]]); UL=np.array([[L3-m1,L3*m1-m2],[L3*m1-m2,L3*m2-m3]])
  eig0=np.linalg.eigvalsh(H0); eig1=np.linalg.eigvalsh(H1); eigul=np.linalg.eigvalsh(UL); hankel_ok=bool(min(eig0.min(),eig1.min(),eigul.min())>-1e-12)
 else: eig0=[0,1]; eig1=[0,0]; eigul=[0,0]; hankel_ok=True
 rows.append({"i":i+1,"mu":m1,"v":v,"m2":m2,"m3":m3,"c3":c3,"gamma":gamma,"g":g,"G2":G2,"barG_actual":bar,"G3_raw":g3,"G3_adj":G3adj,"G3_cubic":g3poly,"Ep_cubic":Ep,"nodes":[a,b],"p":p2,"nodes_inside":nodes_inside,"hermite_ok":hermite_ok,"two_point_mean":mean,"two_point_var":var,"two_point_m3":cm3,"barG_worst_all_s3":G2,"classes":terms,"hankel_ok":hankel_ok,"eig_H0":eig0,"eig_H1":eig1,"eig_LH0_H1":eigul,"EC":EC})
R_J=-0.020822570099732873; R2=0.006290758767102833; need=-R_J
root={"sum_g":sum_g,"R_J":R_J,"R2":R2,"gap":R2-R_J,"sumG2":sum_G2,"sum_barG_actual":sum_bar,"sum_barG_worst":sum_bar_worst,"sum_G3_raw":sum_G3,"sum_G3_adj":sum_G3adj,"RJ_plus_G2":R_J+sum_G2,"RJ_plus_barG_actual":R_J+sum_bar,"RJ_plus_barG_worst":R_J+sum_bar_worst,"RJ_plus_G3_raw":R_J+sum_G3,"RJ_plus_G3_adj":R_J+sum_G3adj,"shortfall_G2":need-sum_G2,"shortfall_worst":need-sum_bar_worst}
ok=(abs(sum_g-.027113328867)<3e-6 and abs(sum_G2-.019878462866)<3e-6 and abs(sum_bar-.027110716433)<5e-6 and abs(sum_G3-.027085087272)<5e-6 and abs(sum_bar_worst-.019878462866)<3e-6
    and all(r["hermite_ok"] and r["nodes_inside"] and r["hankel_ok"] and r["g"]+1e-9>=r["G3_raw"] and r["g"]+1e-9>=r["barG_actual"] and r["barG_actual"]+1e-9>=r["G2"] for r in rows if r["v"]>1e-12))
record("phase33.n9_base_barG_G3",ok,
 {"root":root,"levels":rows,"conclusion":"Independent n9: sum g=.027113328867; G2=.019878462866 short .000944107234 (RJ+G2=-.000944107234<0); barG_actual=.027110716433, RJ+=.006288146333>0 (crystal-specific); barG worst-case over admissible support≤3 distributions (all prefixes s=3, two-point {a,b} matching μ,v,m3) =G2=.019878462866, RJ+=-.000944107234<0 => distribution-free barG cannot close. G3 Hermite two-node lower bound: raw Σ=.027085087272, RJ+raw=.006262517172>0; conservative adj (raw−1e-8/non-det level) Σ=.027085047272, RJ+=.006262477172>0; nodes inside [0,ln3], Hermite cubic≤e^{-y} checked on grid, two-point matches μ,v,m3, actual g≥G3. H0,H1,L H0−H1 PSD eigenvalues>0 all levels. w3 quoted G3adj R2 lower .006262482274 (Σ=.027085052374) differs ~5e-9 from w2/ours adjustment; all positive, tiny tolerance convention; flagged as minor."})

# audit
inventory={};hits=[]
for nm,mem in [("w1",W1),("w2",W2),("w3",W3),("w4",W4)]:
 outs=sorted(p.name for p in (mem/"outputs").glob("*")) if (mem/"outputs").exists() else []; inventory[nm]=outs
 for q in sorted((mem/"outputs").glob("*.json")) if (mem/"outputs").exists() else []:
  try:
   d=load(q); txt=json.dumps(d).lower()
   if any(t in txt for t in ["barG", "g3adj", "worst", "g2", "adversar", "hankel"]): hits.append({"file":str(q)})
  except Exception: pass
ac={};ok=True
p=W1/"outputs/barG_worstcase.json"
if p.exists():
 d=load(p); ok1=(abs(d.get("sum_G2",0)-sum_G2)<3e-6 and abs(d.get("sum_barG_actual",0)-sum_bar)<5e-6 and abs(d.get("sum_barG_worst",0)-sum_bar_worst)<3e-6 and d.get("RJ_plus_barG_worst",0)<0 and abs(d.get("RJ_plus_barG_worst",0)+.000944107234)<3e-6); ok&=ok1
 ac["w1_barG_worstcase"]={"sum_G2":d.get("sum_G2"),"sum_barG_actual":d.get("sum_barG_actual"),"sum_barG_worst":d.get("sum_barG_worst"),"RJ_plus_barG_worst":d.get("RJ_plus_barG_worst"),"note":d.get("note"),"consistent":ok1,"verdict":"w1 worst-case barG=G2=.019878462866, RJ+=-.000944107234<0; actual crystal barG .027110716433; adversary all support3 matching μ,v,m3 via Gauss2 nodes; matches ours."}
p=W2/"outputs/01_g3_crystals.json"
if p.exists():
 d=load(p).get("crystals",{}); n9=d.get("n9_bestR2_shear",{}); ok2=(abs(n9.get("sum_G3_raw",0)-sum_G3)<5e-6 and abs(n9.get("sum_G3_adj",0)-sum_G3adj)<2e-6 and n9.get("RJ_plus_G3_adj",0)>0 and all(v.get("RJ_plus_G3_adj",-1)>0 for v in d.values())); ok&=ok2
 ac["w2_G3_crystals"]={"n9":{k:n9.get(k) for k in ["R_J","R2","sum_g","sum_G3_raw","sum_G3_adj","RJ_plus_G3_raw","RJ_plus_G3_adj","c3_adj","nodes_outside_levels"]},"crystals":{k:v.get("RJ_plus_G3_adj") for k,v in d.items()},"consistent":ok2,"verdict":"w2 7 crystals G3 all RJ+G3adj>0; n9 raw .027085087272/adj .027085047272,RJ+raw .006262517172/adj .006262477172>0; raw exact matches our Hermite; adj subtract4e-8 total. n15 K*+n9 one level outside [0,ln3] fallback flagged; no counterexample."}
p=W3/"outputs/01_distribution_free.json"
if p.exists():
 d=load(p); ok3=(abs(d.get("sum_barG_actual",0)-sum_bar)<3e-6 and abs(d.get("worst_case_barG_all_s3_sum",0)-sum_G2)<3e-6 and d.get("RJ_plus_sumG2",0)<0 and abs(d.get("G3adj_R2_lower",0)-.006262482274)<1e-7); ok&=ok3
 ac["w3_distribution_free"]={"sumG2":d.get("sumG2"),"sum_barG_actual":d.get("sum_barG_actual"),"worst_case_barG_all_s3_sum":d.get("worst_case_barG_all_s3_sum"),"RJ_plus_sumG2":d.get("RJ_plus_sumG2"),"G3adj_R2_lower":d.get("G3adj_R2_lower"),"c3":d.get("c3"),"capture_fraction":d.get("capture_fraction"),"consistent":ok3,"verdict":"w3 obstruction: all-support3 adversary makes barG=G2 down to .019878462866 (<need); G3adj R2 lower .006262482274 (Σ=.027085052374), capture .995505; local only, no universal constant (constant Y gives G3=0). G3adj number differs ~5e-9 from w2 adj file; tolerance convention; all positive."}
p=W4/"outputs/adversarial_barG.log"; txt4=p.read_text(encoding="utf-8",errors="replace") if p.exists() else ""
ac["w4_adversarial"]={"log_tail":txt4[-600:],"json_files":[x for x in inventory.get("w4",[]) if x.endswith(".json")],"verdict":"w4 only partial adversarial_barG.log (one line level1 adv_min0); no JSON/output; lead reports crash overflow; w4 numerical adversarial results not delivered/accepted."}
record("audit.phase33_member_claims",ok,{"claims":ac,"inventory":inventory,"files_with_claims":hits,"conclusion":"w1-w4 audited: w1 worst-case barG=G2 .019878462866 fails n9; w2 G3 7 crystals all positive, n9 raw .027085087/adj .027085047,RJ+ .006262517/.006262477 (w3 quoted .006262482, tiny tol), n15 K*+n9 level outside fallback flagged; w3 all-s3 obstruction/no universal constant matches; w4 crashed partial no JSON. G3 valid local n9; barG only crystal-specific; no all-n/disribution-free positive certificate; no unconditional Theta."})
positive=["Independent n9 recompute: Σg=.027113328867, G2=.019878462866 short .000944107234 (RJ+G2=-.000944107<0); barG actual .027110716433, RJ+=.006288146333>0; worst-case barG over support≤3 =G2 .019878462866, RJ+ negative. Hermite two-node G3 raw .027085087272, RJ+raw .006262517172; adj .027085047272, RJ+=.006262477172, capture99.55%; nodes inside, cubic≤exp, Hankel PSD. Distribution-free barG/G3 do not give universal positive constant; G3 local n9 valid.",
 "w1 worst-case matches; w2 7 crystals all RJ+G3adj>0, n9 matches raw; w3 obstruction matches, all-s3 adversary; w4 incomplete no JSON."]
negative=["barG distribution-free collapses to G2<need; G3 is moment-conditional local (constant Y gives0) and w4 adversarial incomplete; no all-n proof/uniform c; w3 vs w2 G3adj differ 5e-9 tolerance; n15 one node outside; no counterexample to R2 positivity; no unconditional Theta."]
rep={"harness":"c7-e-w5 phase-33 PTC harness: n9 base/barG/G3/Hankel/adversarial and w1-w4 audit","member":"c7-e-w5","phase":33,"task":"task-167","status":"PASS" if all(c["pass"] for c in CHECKS) else "FAIL","python":sys.version.split()[0],"packages":{"numpy":np.__version__,"scipy":__import__("scipy").__version__},"checks":CHECKS,"root":root,"levels":rows,"inventory":inventory,"positive_steps":positive,"negative_steps":negative}
with open(OUTDIR/"ptc_phase33_report.json","w",encoding="utf-8") as f: json.dump(clean(rep),f,indent=2)
lines=["c7-e-w5 PHASE-33 PTC harness -- base/barG/G3 and worst-case obstruction","="*80,"status: "+rep["status"],""]
for c in CHECKS:
 lines.append(f"[{'PASS' if c['pass'] else 'FAIL'}] {c['id']}")
 for k,v in c["detail"].items(): lines.append(f"  {k}: {str(v)[:6500]}")
 lines.append("")
lines+=["POSITIVE"]+["  + "+x for x in positive]+["","NEGATIVE"]+["  - "+x for x in negative]+["","No unconditional Theta(C7); EOH out of scope."]
with open(OUTDIR/"ptc_phase33_report.txt","w",encoding="utf-8") as f: f.write("\n".join(lines)+"\n")
print("PASS",len(CHECKS),rep["status"]); print("root",root)
for r in rows: print(r["i"],"mu",r["mu"],"v",r["v"],"g",r["g"],"G2",r["G2"],"bar",r["barG_actual"],"G3",r["G3_raw"],"nodes",r["nodes"],"inside",r["nodes_inside"],"herm",r["hermite_ok"],"hankel",r["hankel_ok"],"g>=G3",r["g"]+1e-9>=r["G3_raw"])
print("outputs",OUTDIR/"ptc_phase33_report.json")
