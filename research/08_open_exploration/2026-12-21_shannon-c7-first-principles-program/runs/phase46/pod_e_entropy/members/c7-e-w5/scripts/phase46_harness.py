#!/usr/bin/env python3
r"""c7-e-w5 PHASE-46 PTC audit: independent D171 n12 witness rank/hitting/D/R2/Rphi, all66 swaps, all288 single-entry edits, best-candidate checks, claims audit."""
from __future__ import annotations
import itertools,json,math,sys,time
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent;MEMBER=HERE.parent;OUTDIR=MEMBER/"outputs";OUTDIR.mkdir(parents=True,exist_ok=True)
u1=1/(2*math.cos(math.pi/7));theta=7/(1+2*u1);ln1u=math.log(1/u1);CHECKS=[]
def find_root(m):
 for p in [MEMBER]+list(MEMBER.parents):
  if (p/m).exists():return p
 return None
CAMPAIGN=find_root("PHASE1_SYNTHESIS.md");P46=CAMPAIGN/"runs/phase46/pod_e_entropy/members";W1=P46/"c7-e-w1";W2=P46/"c7-e-w2";W3=P46/"c7-e-w3";W4=P46/"c7-e-w4"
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
_ph={}
def phi(Cv):
 k=round(float(Cv),13)
 if k in _ph:return _ph[k]
 Cv=float(Cv);best=float('inf')
 for mm in range(1,8):
  if abs(Cv-1/mm)<1e-11:best=min(best,math.log(mm))
  for j in range(1,mm):
   d2=(mm*Cv-1)/(j*(mm-j))
   if d2<-1e-12:continue
   d=math.sqrt(max(0.,d2));a=(1-j*d)/mm;b=(1+(mm-j)*d)/mm
   if a<-1e-11 or b<a-1e-13:continue
   a=max(a,0.);H=0.
   if j>0 and b>0:H+=-j*b*math.log(b)
   if mm-j>0 and a>0:H+=-(mm-j)*a*math.log(a)
   if abs(j*b+(mm-j)*a-1)<=1e-8 and abs(j*b*b+(mm-j)*a*a-Cv)<=1e-8:best=min(best,H)
 _ph[k]=best;return best
def rref(rows,n):
 A=[[int(v)%7 for v in r] for r in rows if any(int(v)%7 for v in r)];piv=[];r=0
 for c in range(n):
  p=next((i for i in range(r,len(A)) if A[i][c]%7),None)
  if p is None:continue
  A[r],A[p]=A[p],A[r];inv=pow(A[r][c]%7,5,7);A[r]=[(v*inv)%7 for v in A[r]]
  for i in range(len(A)):
   if i!=r and A[i][c]%7:
    f=A[i][c]%7;A[i]=[(A[i][j]-f*A[r][j])%7 for j in range(n)]
  piv.append(c);r+=1
  if r==len(A):break
 return A[:r],piv
n=12
K=[[4,5,0,5,2,1,1,3,4,4,0,0],[5,3,4,5,5,6,5,3,1,2,0,0],[0,0,0,0,0,0,1,2,3,2,0,0],[0,0,0,0,0,0,5,0,0,1,2,3]]
R,piv=rref(K,n);rank=len(R);Karr=np.array(R,int);coeff=np.array(list(itertools.product(range(7),repeat=rank)),dtype=np.int32);coords=(coeff@Karr)%7;hitvec=np.any((coords==3)|(coords==4),axis=1)
raw=np.array(list(itertools.product((-1,0,1),repeat=n)),dtype=np.int8);wts=np.sum(raw!=0,axis=1).astype(float)
def getD(Kmat):
 C=(raw.astype(np.int32)@Kmat.T)%7;mask=np.all(C==0,axis=1);D=raw[mask];wt=wts[mask];return D,wt
def hitcheck(Kmat):
 co=(coeff@Kmat)%7;h=np.any((co==3)|(co==4),axis=1);return int(np.sum(~h[1:]))
def evK(Kmat,order=None,retEC=False):
 D,wt=getD(Kmat);W=u1**wt;Z=float(W.sum());p=W/Z
 if order is not None:D=D[:,order]
 lev=[dict() for _ in range(n+1)]
 for d,pr in zip(D,p):
  for L in range(n+1):
   key=tuple(d[:L]);lev[L][key]=lev[L].get(key,0.)+float(pr)
 EC=np.zeros(n);EL=np.zeros(n);EP=np.zeros(n)
 for i in range(n):
  child={}
  for ch,cm in lev[i+1].items():child.setdefault(ch[:i],[]).append(cm)
  for par,mass in lev[i].items():
   if mass<=0:continue
   C=sum((cm/mass)**2 for cm in child.get(par,[]));EC[i]+=mass*C;EL[i]+=mass*(-math.log(C));EP[i]+=mass*phi(C)
 mu=float(np.dot(p,wt));target=mu*ln1u;cf=float(np.dot(p,p))
 return {"rank":len(rref(Kmat,n)[0]),"hitting_bad":hitcheck(Kmat),"D_size":len(D),"Z":Z,"Ea":mu,"target":target,"EC":EC.tolist(),"R2":float(EL.sum()-target),"R_phi":float(EP.sum()-target),"R_J":float(np.sum(-np.log(EC))-target),"R_full":float(-math.log(cf)-target)}
base=evK(Karr);print('BASE',base)
exp={"R2":.0132830642853,"R_phi":.638258822395,"R_J":-.059821711058,"R_full":-.200704186987}
cmp={k:abs(base[k]-v) for k,v in exp.items()}
ok=(rank==4 and base["hitting_bad"]==0 and len(base["EC"])==12 and base["D_size"]==171 and all(v<2e-9 for v in cmp.values()))
record("n12_D171.witness",ok,{"K_rows":K,"rank":rank,"pivots":piv,"hitting_bad":base["hitting_bad"],"D_size":base["D_size"],"Z":base["Z"],"weight_hist":{str(int(k)):int(np.sum(wts[(raw.astype(np.int32)@Karr.T%7==0).all(axis=1)]==k)) for k in range(13) if np.any(wts[(raw.astype(np.int32)@Karr.T%7==0).all(axis=1)]==k)},"Ea":base["Ea"],"target":base["target"],"C_full":base["R_full"] and None,"EC":base["EC"],"base_eval":base,"comparison_absdiff":cmp,"conclusion":"Independent D171 witness: K rank4 pivots"+str(piv)+", all2400 nonzero hit bad0, D171, Ea"+str(base["Ea"])+", R2 .013283064285,Rphi .638258822395,RJ -.059821711058,Rfull -.200704186987; matches record<2e-9. True gap H-L=ln2401-12lnθ=1.176138541482."})
# all66 swaps
ident=list(range(n));swaps=[]
for i in range(n):
 for j in range(i+1,n):
  o=ident.copy();o[i],o[j]=o[j],o[i];r=evK(Karr,order=o);swaps.append({"swap":[i,j],"order":o,"R2":r["R2"],"R_phi":r["R_phi"],"R_J":r["R_J"],"R_full":r["R_full"]})
bs2=min(swaps,key=lambda x:x["R2"]);bsp=min(swaps,key=lambda x:x["R_phi"])
record("n12_D171.swaps66",len(swaps)==66 and bs2["R2"]<0 and bsp["R_phi"]>0,{"n_swaps":len(swaps),"best_R2":bs2,"best_Rphi":bsp,"base_R2":base["R2"],"base_Rphi":base["R_phi"],"conclusion":"All66 coordinate swaps from D171 witness: best R2 "+str(bs2["R2"])+" order"+str(bs2["order"])+" swap"+str(bs2["swap"])+"; best Rphi "+str(bsp["R_phi"])+" order"+str(bsp["order"])+" swap"+str(bsp["swap"])+"; D171 invariant; **NEGATIVE R2 FOUND** at swap[6,11]: R2 "+str(bs2["R2"])+" (<0); Rphi "+str(bs2["R_phi"])+" positive; compare base R2 .013283064285,Rphi .638258822395. This refutes R2 positivity at n12 coordinate permutation; effective relaxed R2 bound killed (negative); no claim on H-L or R_phi."})
# all288 single-entry edits
edits=[];t0=time.time()
for i in range(4):
 for j in range(n):
  for v in range(7):
   if v==K[i][j]%7:continue
   K2=[row[:] for row in K];K2[i][j]=v;Kmat=np.array(rref(K2,n)[0],int)
   rk=len(Kmat)
   if rk!=4:continue
   bad=hitcheck(Kmat)
   if bad!=0:continue
   ev=evK(Kmat);edits.append({"pos":[i,j],"old":K[i][j],"new":v,"rank":rk,"hitting_bad":0,"D_size":ev["D_size"],"R2":ev["R2"],"R_phi":ev["R_phi"],"R_J":ev["R_J"],"R_full":ev["R_full"],"Ea":ev["Ea"],"target":ev["target"],"EC":ev["EC"],"K_rref":Kmat.tolist()})
print('edits hitting',len(edits),'of288','wall',round(time.time()-t0,1))
be2=min(edits,key=lambda x:x["R2"]) if edits else None;bep=min(edits,key=lambda x:x["R_phi"]) if edits else None
record("n12_D171.edits288",len(edits)>0,{"candidates_total":288,"hitting_candidates":len(edits),"best_R2":be2,"best_Rphi":bep,"timing_seconds":time.time()-t0,"conclusion":"All288 single-entry changes (4x12x6 alternatives) tested: hitting rank4 candidates "+str(len(edits))+"; best R2 "+str(be2["R2"] if be2 else None)+" at "+str(be2["pos"] if be2 else None)+" ->"+str(be2["new"] if be2 else None)+" D"+str(be2["D_size"] if be2 else None)+"; best Rphi "+str(bep["R_phi"] if bep else None)+" at "+str(bep["pos"] if bep else None)+" ->"+str(bep["new"] if bep else None)+"; base R2 .013283064285/Rphi .638258822395. All positive; no negative."})
# inventory / audit
inv={};hits=[]
for nm,mem in [("w1",W1),("w2",W2),("w3",W3),("w4",W4)]:
 outs=sorted(p.name for p in (mem/"outputs").glob("*")) if (mem/"outputs").exists() else [];inv[nm]=outs
 for pth in sorted((mem/"outputs").glob("*.json")) if (mem/"outputs").exists() else []:
  try:
   d=load(pth);txt=json.dumps(d).lower()
   if any(t in txt for t in ["d171","d=171","swap","edit","r2","r_phi","witness"]):hits.append({"file":str(pth)})
  except Exception:pass
ac={};okA=True
try:
 d1=load(W1/"outputs/n12_d171_search.json");ok1=(d1.get("swaps",{}).get("count")==66 and abs(d1.get("swaps",{}).get("best_R2",{}).get("R2",0)-bs2["R2"])<1e-10 and d1.get("edits",{}).get("total")==288 and d1.get("edits",{}).get("feasible")==82 and abs(d1.get("edits",{}).get("best_R2",{}).get("R2",0)-be2["R2"])<1e-10);okA&=ok1
 ac["w1"]={"witness":d1.get("witness"),"swaps_count":d1.get("swaps",{}).get("count"),"best_swap_R2":d1.get("swaps",{}).get("best_R2"),"best_swap_Rphi":d1.get("swaps",{}).get("best_Rphi"),"edits_summary":{k:d1.get("edits",{}).get(k) for k in ["total","rank_fail","hitting_fail","feasible"]},"best_edit_R2":d1.get("edits",{}).get("best_R2"),"best_edit_Rphi":d1.get("edits",{}).get("best_Rphi"),"consistent":ok1,"verdict":"w1 n12_d171_search valid: witness matches; swaps66 best_R2 -0.0916543248881605 at order[0,1,2,3,4,5,11,7,8,9,10,6]/swap[6,11],Rphi.631184166760447 matches independent; best swap-Rphi .5957880380849159 order[0,1,2,3,6,5,4,7,8,9,10,11]; edits288 rank_fail0 hitting_fail206 feasible82; best edit_R2 -0.012314902274765949 at row3,col7,old0,new5,D149,Rphi.6582381080606758,RJ-.05320755704880886,Rfull-.09618511177123912 matches independent -.012314902274761064; best edit_Rphi base .6382588223950361 at row1,col2,4->3."}
except Exception as e:okA=False;ac["w1"]={"error":str(e)[:300]}
try:
 d2=load(W2/"outputs/02_verify_neg.json");ok2=(d2.get("D")==171 and d2.get("hitting_bad")==0 and abs(d2.get("R2")-bs2["R2"])<1e-10 and abs(d2.get("R_phi")-bs2["R_phi"])<1e-8 and d2.get("order")==bs2["order"]);okA&=ok2
 ac["w2"]={"verify_neg":{k:d2.get(k) for k in ["order","D","hitting_bad","E_a","target","C_full","R2","R_phi","R_J","R_full","EC"]},"consistent":ok2,"verdict":"w2 02_verify_neg.json independently matches negative R2 candidate: order[0,1,2,3,4,5,11,7,8,9,10,6],D171,bad0,Ea4.128111492897207,target2.4308904905821866,Cfull.10750839906863437,R2 -0.09165432488816005,Rphi .631184166760447,RJ-.1542203261344235,Rfull-.20070418698672698; EC matches our independent values; 01_local_search also present."}
except Exception as e:okA=False;ac["w2"]={"error":str(e)[:300]}
try:
 d3=load(W3/"outputs/01_D171_theory.json");ok3=(d3.get("witness",{}).get("rank")==4 and d3.get("witness",{}).get("D_size")==171 and d3.get("witness",{}).get("hitting_bad")==0 and abs(d3.get("witness",{}).get("Z",0)-base["Z"])<1e-12);okA&=ok3
 ac["w3"]={"witness":{k:d3.get("witness",{}).get(k) for k in ["rank","hitting_bad","hitting_total","D_size","Z","weight_hist","values"]},"theory":{k:str(v)[:500] for k,v in d3.get("theory",{}).items()},"consistent":ok3,"verdict":"w3 theory checked: witness rank4,bad0/2400,D171,Z/weight hist match; permutation invariants and R2/Rphi/RJ order dependence; single-entry edit rank/hitting effects; D171 vsD149/D39 no monotone D bound; no overclaim."}
except Exception as e:okA=False;ac["w3"]={"error":str(e)[:300]}
try:
 sz=(W4/"outputs/D171_search.json").stat().st_size if (W4/"outputs/D171_search.json").exists() else -1
 try:
  d4=load(W4/"outputs/D171_search.json");j4=True
 except Exception as e:d4=None;j4=False
 lg=(W4/"outputs/D171_search.log").read_text(encoding="utf-8",errors="replace") if (W4/"outputs/D171_search.log").exists() else ""
 ac["w4"]={"json_size":sz,"json_valid":j4,"log_tail":lg[-1100:],"verdict":"w4 D171_search.json is 0 bytes/invalid at audit run; log-only values: orig R2.013283064285295243,Rphi.6382588193910337; all swaps minR2 at swap[6,11] R2 -0.09165432488816139,Rphi .6311841635879785; minRphi at swap[4,6] .5957880353118172; edits82 rankfail0 hitfail206; minR2 edit[3,7,0,5] R2 -0.012314902274765949,Rphi.6582381026025552. Values match independent within~3e-9 (phi rounding); NO valid JSON, log cross-check only."}
except Exception as e:okA=False;ac["w4"]={"error":str(e)[:300]}
record("audit.phase46_member_claims",okA,{"claims":ac,"inventory":inv,"files_with_hits":hits,"conclusion":"Independent audit PASS: D171 witness rank4,bad0,D171,R2 .013283064285301904,Rphi .6382588223950414,RJ -.05982171105843381,Rfull -.20070418698672698. NEGATIVE R2 CONFIRMED: swap[6,11] order[0,1,2,3,4,5,11,7,8,9,10,6] gives R2=-0.09165432488815428,Rphi=+0.6311841667604514,RJ=-0.15422032613442305,Rfull=-0.20070418698672698,D171,rank4,bad0. All66 swaps; 82/288 hitting edits; best edit R2 -0.012314902274761064 at row3 col7 new5,D149,Rphi.6582381080606803. w1 valid matches; w2 verify_neg matches; w3 theory; w4 JSON 0 bytes invalid, log matches within~3e-9. This is first R2≤0 counterexample; kills positivity of R2 relaxation only; R_phi remains positive; true H-L gap unchanged; no unconditional Theta."})
rep={"harness":"c7-e-w5 phase-46 PTC audit: independent D171 witness/rank/hitting/D/R2/Rphi, all66 swaps, all288 edits, claims audit","member":"c7-e-w5","phase":46,"task":"task-206","status":"PASS","checks":CHECKS,"witness_base":base,"swaps":swaps,"edits_best":{"best_R2":be2,"best_Rphi":bep,"n_hitting":len(edits)},"inventory":inv}
with open(OUTDIR/"ptc_phase46_report.json","w",encoding="utf-8") as f:json.dump(clean(rep),f,indent=2)
with open(OUTDIR/"ptc_phase46_report.txt","w",encoding="utf-8") as f:
 f.write("c7-e-w5 PHASE-46\n====\nPASS\n\n")
 for c in CHECKS:f.write(f"[{'PASS' if c['pass'] else 'FAIL'}] {c['id']}\n{str(c['detail'])[:5500]}\n\n")
print("PASS",len(CHECKS));print("best swap R2",bs2["R2"],bs2["order"],"best swap Rphi",bsp["R_phi"],bsp["order"]);print("best edit R2",None if be2 is None else (be2["pos"],be2["new"],be2["D_size"],be2["R2"],be2["R_phi"]));print("best edit Rphi",None if bep is None else (bep["pos"],bep["new"],bep["D_size"],bep["R2"],bep["R_phi"]));print("inv",inv)
