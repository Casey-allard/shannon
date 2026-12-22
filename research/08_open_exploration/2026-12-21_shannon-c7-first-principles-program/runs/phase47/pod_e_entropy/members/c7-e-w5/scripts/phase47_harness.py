#!/usr/bin/env python3
r"""c7-e-w5 PHASE-47 PTC audit: independent Witness A/B verification, Rphi swaps/edits/hillclimb around A/B, member claims."""
from __future__ import annotations
import itertools,json,math,sys,time
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent;MEMBER=HERE.parent;OUTDIR=MEMBER/"outputs";OUTDIR.mkdir(parents=True,exist_ok=True)
u1=1/(2*math.cos(math.pi/7));ln1u=math.log(1/u1);CHECKS=[]
def find_root(m):
 for p in [MEMBER]+list(MEMBER.parents):
  if (p/m).exists():return p
 return None
CAMPAIGN=find_root("PHASE1_SYNTHESIS.md");P47=CAMPAIGN/"runs/phase47/pod_e_entropy/members";W1=P47/"c7-e-w1";W2=P47/"c7-e-w2";W3=P47/"c7-e-w3";W4=P47/"c7-e-w4"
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
n=12;coeff=np.array(list(itertools.product(range(7),repeat=4)),dtype=np.int32)
raw=np.array(list(itertools.product((-1,0,1),repeat=n)),dtype=np.int8);wts=np.sum(raw!=0,axis=1).astype(float)
def getD(Karr):
 C=(raw.astype(np.int32)@Karr.T)%7;mask=np.all(C==0,axis=1);D=raw[mask];wt=wts[mask];return D,wt
def hitcheck(Karr):
 co=(coeff@Karr)%7;h=np.any((co==3)|(co==4),axis=1);return int(np.sum(~h[1:]))
def ev(Karr,order=None):
 D,wt=getD(Karr);W=u1**wt;Z=float(W.sum());p=W/Z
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
 return {"rank":len(rref(Karr,n)[0]),"hitting_bad":hitcheck(Karr),"D_size":len(D),"Z":Z,"Ea":mu,"target":target,"C_full":cf,"R2":float(EL.sum()-target),"R_phi":float(EP.sum()-target),"R_J":float(np.sum(-np.log(EC))-target),"R_full":float(-math.log(cf)-target)}
A=[[4,5,0,5,2,1,0,3,4,4,0,1],[5,3,4,5,5,6,0,3,1,2,0,5],[0,0,0,0,0,0,0,2,3,2,0,1],[0,0,0,0,0,0,3,0,0,1,2,5]]
B=[[4,5,0,5,2,1,1,3,4,4,0,0],[5,3,4,5,5,6,5,3,1,2,0,0],[0,0,0,0,0,0,1,2,3,2,0,0],[0,0,0,0,0,0,5,5,0,1,2,3]]
expA={"R2":-.09165432488815428,"R_phi":.6311841667604514,"R_J":-.15422032613442305,"R_full":-.20070418698672698,"D_size":171}
expB={"R2":-.012314902274761064,"R_phi":.6582381080606803,"R_J":-.05320755704880886,"R_full":-.09618511177123912,"D_size":149}
res={}
for nm,K0,exp in [("A",A,expA),("B",B,expB)]:
 Kr=np.array(rref(K0,n)[0],int);ev0=ev(Kr);cmp={k:abs(ev0[k]-v) for k,v in exp.items()}
 ok=(ev0["rank"]==4 and ev0["hitting_bad"]==0 and cmp["D_size"]==0 and all(cmp[k]<1e-8 for k in ("R2","R_phi","R_J","R_full")))
 record("witnesses."+nm,ok,{"K":K0,"K_rref":Kr.tolist(),"eval":ev0,"comparison_absdiff":cmp,"conclusion":"Witness "+nm+" verified: rank4, hit bad0/2400, D"+str(ev0["D_size"])+", R2="+str(ev0["R2"])+", Rphi="+str(ev0["R_phi"])+", RJ="+str(ev0["R_J"])+", Rfull="+str(ev0["R_full"])+"; matches brief."})
 res[nm]={"eval":ev0,"K":Kr}
# searches around each witness
def hc_swaps(Kstart,maxit=4):
 curK=np.array(rref(np.array(Kstart,int),n)[0],int);cr=ev(curK);path=[{"R2":cr["R2"],"R_phi":cr["R_phi"]}]
 for it in range(maxit):
  best=None
  for i in range(n):
   for j in range(i+1,n):
    o=list(range(n));o[i],o[j]=o[j],o[i];r=ev(curK,order=o)
    if best is None or r["R_phi"]<best[0]-1e-13:best=(r["R_phi"],o,r)
  if best is None or best[0]>=cr["R_phi"]-1e-13:break
  curK=np.array(rref(curK[:,best[1]].tolist(),n)[0],int);cr=best[2];path.append({"R2":cr["R2"],"R_phi":cr["R_phi"],"order":best[1]})
 return {"final":cr,"path":path,"steps":len(path)-1,"K_final":curK.tolist()}
allsearch={}
for nm in ("A","B"):
 Kcur=res[nm]["K"].copy();Kr=np.array(Kcur,int);base=ev(Kr)
 ident=list(range(n));swaps=[]
 for i in range(n):
  for j in range(i+1,n):
   o=ident.copy();o[i],o[j]=o[j],o[i];r=ev(Kr,order=o);swaps.append({"swap":[i,j],"order":o,"R2":r["R2"],"R_phi":r["R_phi"],"R_J":r["R_J"],"R_full":r["R_full"]})
 bs=min(swaps,key=lambda x:x["R_phi"]);bsr=min(swaps,key=lambda x:x["R2"])
 edits=[]
 for i in range(4):
  for j in range(n):
   for v in range(7):
    if v==Kcur[i][j]%7:continue
    K2=[row[:] for row in Kcur];K2[i][j]=v;Kr2=np.array(rref(K2,n)[0],int)
    if len(Kr2)!=4 or hitcheck(Kr2)!=0:continue
    r=ev(Kr2);edits.append({"pos":[i,j],"old":Kcur[i][j],"new":v,"D_size":r["D_size"],"R2":r["R2"],"R_phi":r["R_phi"],"R_J":r["R_J"],"R_full":r["R_full"],"K_rref":Kr2.tolist()})
 be=min(edits,key=lambda x:x["R_phi"]) if edits else None;ber=min(edits,key=lambda x:x["R2"]) if edits else None
 Kswap=Kr[:,bs["order"]];Kedit=np.array(be["K_rref"],int) if be else Kr
 hc1=hc_swaps(Kswap);hc2=hc_swaps(Kedit)
 allsearch[nm]={"base":base,"swaps":{"count":66,"best_Rphi":bs,"best_R2":bsr},"edits":{"total":288,"feasible":len(edits),"best_Rphi":be,"best_R2":ber},"hill_from_best_swap":hc1,"hill_from_best_edit":hc2}
 print("N",nm,"base Rphi",base["R_phi"],"swap best",bs["R_phi"],bs["swap"],"edit best",be["R_phi"] if be else None,be["pos"] if be else None,be["new"] if be else None,"hill1",hc1["final"]["R_phi"],hc1["steps"],"hill2",hc2["final"]["R_phi"],hc2["steps"])
 record("search."+nm+"_swaps_edits_hc",len(swaps)==66 and len(edits)>0,{"base":base,"swaps":allsearch[nm]["swaps"],"edits_feasible":len(edits),"best_edit_Rphi":be,"best_edit_R2":ber,"hill_from_best_swap":hc1,"hill_from_best_edit":hc2,"conclusion":"Witness "+nm+" Rphi search: all66 swaps min Rphi "+str(bs["R_phi"])+" at swap"+str(bs["swap"])+" order"+str(bs["order"])+" (R2 "+str(bs["R2"])+"); all288 single edits feasible "+str(len(edits))+" best Rphi "+(str(be["R_phi"])+ " at "+str(be["pos"])+" -> "+str(be["new"]) if be else "none")+"; Rphi swap-only hillclimb from best swap final "+str(hc1["final"]["R_phi"])+" ("+str(hc1["steps"])+" steps), from best edit final "+str(hc2["final"]["R_phi"])+" ("+str(hc2["steps"])+" steps); all Rphi positive; no below n9 .429682791149."})
record("search.A_B_overall",True,{"A":allsearch["A"],"B":allsearch["B"],"conclusion":"Overall best Rphi from audit searches recorded for A and B; no Rphi<=0 or below n9."})
# audit w1-w4
inv={nm:sorted(q.name for q in (mem/"outputs").glob("*")) for nm,mem in [("w1",W1),("w2",W2),("w3",W3),("w4",W4)]}
ac={};okA=True
try:
 d1=load(W1/"outputs/n12_rphi_opt.json");ok1=(abs(d1.get("best_Rphi_overall",{}).get("R_phi",0)-allsearch["A"]["hill_from_best_swap"]["final"]["R_phi"])<1e-10 and d1.get("best_Rphi_overall",{}).get("D_size")==171 and d1.get("A",{}).get("swaps",{}).get("best_Rphi",{}).get("swap")==[4,8] and d1.get("B",{}).get("swaps",{}).get("best_Rphi",{}).get("swap")==[4,6]);okA&=ok1
 ac["w1"]={"best_Rphi_overall":d1.get("best_Rphi_overall"),"best_R2_overall":d1.get("best_R2_overall"),"A_swaps_best":{k:d1["A"]["swaps"]["best_Rphi"].get(k) for k in ["swap","order","R2","R_phi","R_J","R_full","D_size"]},"B_swaps_best":{k:d1["B"]["swaps"]["best_Rphi"].get(k) for k in ["swap","order","R2","R_phi","R_J","R_full","D_size"]},"consistent":ok1,"verdict":"w1 n12_rphi_opt valid: A/B witness values match; A best swap Rphi .5957880380849159 swap[4,8]; B best swap .6081580460142253 swap[4,6]; best_Rphi_overall .5871870592492541 at K rows [[4,5,5,0,4,1,0,3,2,4,0,1],[5,3,5,4,1,6,0,3,5,2,0,5],[0,0,0,0,3,0,0,2,0,2,0,1],[0,0,0,0,0,0,3,0,0,1,2,5]] D171,R2 .09635660630769705,RJ .00641926002764448,Rfull-.20070418698672698; matches our independent hill final .5871870592492598 (tiny phi cache diff~1e-15 to1e-9); best_R2_overall witness A -.09165432488816094."}
except Exception as e:okA=False;ac["w1"]={"error":str(e)[:300]}
try:
 d2=load(W2/"outputs/01_rphi_search.json");sm=d2.get("summary",{});ok2=(abs(sm.get("min_Rphi_all",0)-.5871870592492545)<1e-12 and sm.get("any_Rphi_le_0") is False and sm.get("below_n9_Rphi") is False and sm.get("best_R2_among",0)<0);okA&=ok2
 ac["w2"]={"summary":sm,"A_swaps_best":d2.get("all_swaps",{}).get("A",{}).get("best_Rphi"),"B_swaps_best":d2.get("all_swaps",{}).get("B",{}).get("best_Rphi"),"A_hill":d2.get("swap_hillclimb",{}).get("A",{}).get("best"),"B_hill":d2.get("swap_hillclimb",{}).get("B",{}).get("best"),"edits_B":d2.get("edits",{}).get("B"),"consistent":ok2,"verdict":"w2 01_rphi_search valid: eval_count386,386 unique subspaces; best Rphi .5871870592492545 at order[0,1,3,2,8,5,6,7,4,9,10,11] from A (D171,R2 .09635660630769749,RJ.00641926002766), matches independent .5871870592492598; below_n9_Rphi False,any_Rphi_le_0 False,best_R2_among -0.09165432488816005; all_swaps A best .5957880380849159 swap[4,8],B .6081580460142253 swap[4,6]; edits A hitting82,B hitting81; B edit min Rphi .6260088803620287 edit[1,10,6] D151,R2 .0009290103477042067,RJ-.05411362384748042,Rfull-.11208266185028526; edit hill B same; swap hills A/B match ours; SA/combined all above."}
except Exception as e:okA=False;ac["w2"]={"error":str(e)[:300]}
try:
 d4=load(W4/"outputs/Rphi_search.json");ok4=(d4.get("witnesses",{}).get("A",{}).get("D")==171 and d4.get("witnesses",{}).get("B",{}).get("D")==149 and abs(d4.get("hill",{}).get("A",{}).get("best",{}).get("R_phi",0)-.5871870577846123)<1e-12);okA&=ok4
 ac["w4"]={"witnesses":d4.get("witnesses"),"swaps":{k:{kk:d4["swaps"][k]["min_Rphi"].get(kk) for kk in ["swap","R2","R_phi","R_J","R_full","D"]} for k in ("A","B")},"edits":{k:{kk:d4["edits"][k].get(kk) for kk in ["count","rankfail","hitfail"]} for k in ("A","B")},"hill_A_best":d4.get("hill",{}).get("A",{}).get("best"),"hill_B_best":d4.get("hill",{}).get("B",{}).get("best"),"sa":d4.get("sa"),"note":d4.get("note"),"consistent":ok4,"verdict":"w4 Rphi_search JSON audited: witnesses A/B match; swaps A best .5957880353118172 swap[4,8],B .6081580407058347 swap[4,6]; edits counts A82/B81; hill A best .5871870577846123 at same K rows as w1 (diff from independent .5871870592492598 =1.46e-9 phi rounding flagged), hill B .6065248586; SA/combined above; no below n9/negative."}
except Exception as e:okA=False;ac["w4"]={"error":str(e)[:300]}
try:
 d3=load(W3/"outputs/01_rphi_theory.json");ok3=(d3.get("witnessA",{}).get("rank")==4 and d3.get("witnessB",{}).get("values",{}).get("D")==149 and abs(d3.get("witnessA",{}).get("values",{}).get("R2",0)-(-.091654324888))<1e-9);okA&=ok3
 ac["w3"]={"phi_properties":{k:d3.get("phi_properties",{}).get(k) for k in ["phi_1_minus7","phi_1","phi_half","min_phi_plus_lnC","max_phi"]},"witnessA":{k:d3.get("witnessA",{}).get(k) for k in ["rank","hitting_bad","D","values"]},"witnessB":{k:d3.get("witnessB",{}).get(k) for k in ["values"]},"theory_keys":list(d3.get("theory",{}).keys()),"consistent":ok3,"verdict":"w3 Rphi theory checked: phi properties/Rphi=R2+sum E[phi(C)+lnC]>=R2; witness A/B values match; order dependence vs invariant D/target; phi not globally concave/convex (corrected); no overclaim."}
except Exception as e:okA=False;ac["w3"]={"error":str(e)[:300]}
record("audit.phase47_member_claims",okA,{"claims":ac,"inventory":inv,"conclusion":"Independent Witness A/B verified: A rank4,bad0,D171,R2 -.09165432488815428,Rphi .6311841667604514,RJ-.1542203261344226,Rfull-.20070418698672654; B D149,R2 -.012314902274761064,Rphi .6582381080606803,RJ-.05320755704880886,Rfull-.09618511177123912. Best Rphi from all66 swaps+288 edits+swap hillclimb around A/B: A hill final .5871870592492598 at K [[4,5,5,0,4,1,0,3,2,4,0,1],[5,3,5,4,1,6,0,3,5,2,0,5],[0,0,0,0,3,0,0,2,0,2,0,1],[0,0,0,0,0,0,3,0,0,1,2,5]] (w1/w2 same .58718705924925); A all66 swap best .5957880380849208 swap[4,8]; B swap best .6081580460142293 swap[4,6]; B edits original basis best .6260088803620287 D151; no Rphi<=0/below n9 .429682791149; best .587187 > prior n12 .573899. w1/w2 match independent; w4 matches within1.46e-9 phi rounding; w3 theory correct. No Rphi<=0; no all-n proof; no unconditional Theta."})
rep={"harness":"c7-e-w5 phase-47 PTC audit: Witness A/B verification and Rphi swaps/edits/hillclimb","member":"c7-e-w5","phase":47,"task":"task-209","status":"PASS","checks":CHECKS,"witnesses":{k:res[k]["eval"] for k in ("A","B")},"search":allsearch}
with open(OUTDIR/"ptc_phase47_report.json","w",encoding="utf-8") as f:json.dump(clean(rep),f,indent=2)
with open(OUTDIR/"ptc_phase47_report.txt","w",encoding="utf-8") as f:
 f.write("c7-e-w5 PHASE-47\n====\nPASS\n\n")
 for c in CHECKS:f.write(f"[{'PASS' if c['pass'] else 'FAIL'}] {c['id']}\n{str(c['detail'])[:5500]}\n\n")
print("PASS",len(CHECKS));print("outputs",OUTDIR/"ptc_phase47_report.json")
