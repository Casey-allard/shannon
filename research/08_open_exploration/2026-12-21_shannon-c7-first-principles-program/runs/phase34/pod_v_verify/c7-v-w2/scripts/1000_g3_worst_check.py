import json,math
L=math.log(3)
base="/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase33/pod_e_entropy/members/"
with open(base+"c7-e-w1/outputs/barG_worstcase.json") as f:w=json.load(f)
print("w1 sums: sumG2",w["sum_G2"],"sum_barG_actual",w["sum_barG_actual"],"sum_barG_worst",w["sum_barG_worst"],"RJ",w["R_J"],"R2",w["R2"],"sum_g",w["sum_g"],"RJ+G2",w["RJ_plus_G2"],"RJ+barGactual",w["RJ_plus_barG_actual"],"RJ+barGworst",w["RJ_plus_barG_worst"])
print("adversarial all-support3 rows:")
for r in w["rows"]:
 print(" level",r["level"],"mu",r["mu"],"v",r["var"],"G2",r["G2"],"barGactual",r["barG_actual"],"barGworst",r["barG_worst"],"adv_nodes",r["adversarial_nodes"],"all_s3",r["adversarial_all_support3"],"res",r["quad_residuals"])
# Independent G3 from moments
with open(base+"c7-e-w1/outputs/barG_worstcase.json") as f: wr={r["level"]:r for r in json.load(f)["rows"]}
print("\nG3 Hermite from w1 moments:")
sumraw=0; sumadj=0; sumg=0; RJ=0
for lev,r in wr.items():
 mu=r["mu"]; v=r["var"]; m3=r["m3"]; g=r["g_actual"]; EC=e_g=0
 if v<=1e-18:
  G3=0; gamma=None; p=None; a=b=None; inside=True
 else:
  # central third via m3 -3mu*m2+2mu^3; m2=mu^2+v
  m2=mu*mu+v; k3=m3-3*mu*m2+2*mu**3
  gamma=k3/(v**1.5); p=(1-gamma/math.sqrt(gamma*gamma+4))/2; d=math.sqrt(v/(p*(1-p))); a=mu-p*d; b=mu+(1-p)*d; inside=(a>=-1e-12 and b<=L+1e-12)
  a=max(0,a); b=min(L,b)
  G3=mu+math.log((1-p)*math.exp(-a)+p*math.exp(-b)); gam=gamma
 # verify Hermite q<=e^-y for nodes
 if v>1e-18:
  f=lambda y: math.exp(-y); fp=lambda y:-math.exp(-y)
  # solve cubic Hermite coefficients via divided conditions; use numpy
  import numpy as np
  A=[]; rhs=[]
  for y,der in [(a,0),(b,0)]:
   pass
  # polynomial alpha+beta y+gamma2 y^2+delta y^3 equal e^-y and derivative at a,b
  Amat=np.array([[1,a,a*a,a**3],[0,1,2*a,3*a*a],[1,b,b*b,b**3],[0,1,2*b,3*b*b]],float)
  coef=np.linalg.solve(Amat,np.array([math.exp(-a),-math.exp(-a),math.exp(-b),-math.exp(-b)]))
  ys=np.linspace(0,L,20001); dif=np.exp(-ys)-(coef[0]+coef[1]*ys+coef[2]*ys**2+coef[3]*ys**3)
  minh=float(dif.min())
 else: minh=0; gamma=None
 sumraw+=G3; sumadj+=G3-1e-8 if v>1e-18 else 0; sumg+=g; RJ+=-math.log(EC) if EC else 0
 # need RJ per level? w1 G2 etc; recompute RJ from actual EC? w1 rows lacks EC; use w2
 print(" lev",lev+1,"mu",round(mu,8),"v",round(v,8),"m3",round(m3,8),"gamma",gamma,"nodes",a,b,"inside",inside,"G3",G3,"g_actual",g,"loss",g-G3,"min(e^-y-q)",minh)
print("sumG3_raw_ind",sumraw,"sumG3_adj_uniform1e-8",sumadj,"sumg",sumg,"need -RJ",-(-0.02082257009973376),"RJ+sumadj",-0.02082257009973376+sumadj)
# w2 direct values
with open(base+"c7-e-w2/outputs/01_g3_crystals.json") as f:d=json.load(f)
c=d["crystals"]["n9_bestR2_shear"]
print("w2 n9 raw",c["sum_G3_raw"],"adj",c["sum_G3_adj"],"RJ+adj",c["RJ_plus_G3_adj"],"R2",c["R2"],"gap",c["sum_g"],"c3",c["c3_adj"],"capture R2",c["RJ_plus_G3_adj"]/c["R2"],"capture gap",c["sum_G3_adj"]/c["sum_g"],"raw>gap",c["sum_G3_raw"]>c["sum_g"])
with open(base+"c7-e-w3/outputs/01_distribution_free.json") as f:t=json.load(f)
print("w3 RJ+adj",t["RJ"]+t["G3adj_R2_lower"] if "G3adj_R2_lower" in t else None,"G3adj_R2_lower",t.get("G3adj_R2_lower"),"c3",t.get("c3"),"capture",t.get("capture_fraction"))
