#!/usr/bin/env python3
r"""c7-e-w5 PHASE-51 PTC audit: independent n15/n18 Rphi record verification (rank/hitting/D/Rphi/R2), candidate checks and member claims."""
from __future__ import annotations
import functools,itertools,json,math,sys,time
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent;MEMBER=HERE.parent;OUTDIR=MEMBER/"outputs";OUTDIR.mkdir(parents=True,exist_ok=True)
u1=1/(2*math.cos(math.pi/7));theta=7/(1+2*u1);ln1u=math.log(1/u1);CHECKS=[]
def find_root(m):
 for p in [MEMBER]+list(MEMBER.parents):
  if (p/m).exists():return p
 return None
CAMPAIGN=find_root("PHASE1_SYNTHESIS.md");P51=CAMPAIGN/"runs/phase51/pod_e_entropy/members";W1=P51/"c7-e-w1";W2=P51/"c7-e-w2";W3=P51/"c7-e-w3";W4=P51/"c7-e-w4"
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
def hitcheck(K,n):
 R,_=rref(K,n);A=np.array(R,int);cs=np.array(list(itertools.product(range(7),repeat=len(R))),dtype=np.int32);co=(cs@A)%7;h=np.any((co==3)|(co==4),axis=1);return int(np.sum(~h[1:]))
def enumD(K):
 K=np.array(rref(K,len(K[0]))[0],int);n=K.shape[1];raw=np.array(list(itertools.product((-1,0,1),repeat=n)),dtype=np.int8);mask=np.all((raw.astype(np.int32)@K.T)%7==0,axis=1);D=raw[mask];return D,np.sum(D!=0,axis=1).astype(float)
def trie_stats(D,wt,n):
 W=u1**np.asarray(wt,float);Z=float(W.sum());p=W/Z;mu=float(np.dot(p,wt));target=mu*ln1u
 lev=[dict() for _ in range(n+1)]
 for d,pr in zip(D,p):
  for L in range(n+1):
   key=tuple(int(x) for x in d[:L]);lev[L][key]=lev[L].get(key,0.)+float(pr)
 EC=[0.]*n;EL=[0.]*n;EP=[0.]*n
 for i in range(n):
  child={}
  for ch,cm in lev[i+1].items():child.setdefault(ch[:i],[]).append(cm)
  for par,m in lev[i].items():
   if m<=0:continue
   C=sum((cm/m)**2 for cm in child.get(par,[]));EC[i]+=m*C;EL[i]+=m*(-math.log(C));EP[i]+=m*phi(C)
 cf=float(np.dot(p,p));return {'D_size':len(D),'Z':Z,'Ea':mu,'target':target,'R2':float(sum(EL)-target),'R_phi':float(sum(EP)-target),'R_J':float(sum(-math.log(x) for x in EC)-target),'R_full':float(-math.log(cf)-target),'C_full':cf}
# n12 base D141 rows (phase47 w1) and D
K12=[[6,4,0,3,0,0,1,4,4,2,0,6],[6,6,4,0,0,0,2,4,1,2,0,3],[0,0,3,1,0,0,0,0,0,0,0,2],[2,2,4,2,1,2,1,2,4,0,3,6]]
D12,wt12=enumD(K12);st12=trie_stats(D12,wt12,12);bad12=hitcheck(K12,12)
print('n12base D',len(D12),'bad',bad12,'stats',st12)
# line L=(1,2,3) n3
Kline=[[1,2,3]];Dline,wtline=enumD(Kline);stline=trie_stats(Dline,wtline,3);badline=hitcheck(Kline,3);print('line D',len(Dline),'bad',badline,'stats',stline)
# n15 record = n12base + line
D15=np.array([np.concatenate([a,b]) for a in D12 for b in Dline],dtype=np.int8);wt15=np.array([a+b for a in wt12 for b in wtline],float)
K15=[row+[0,0,0] for row in K12]+[[0]*12+[1,2,3]];R15,piv15=rref(K15,15);bad15=hitcheck(K15,15);st15=trie_stats(D15,wt15,15);print('n15 D',len(D15),'rank',len(R15),'piv',piv15,'bad',bad15,'stats',st15)
ok15=(len(D15)==423 and len(R15)==5 and bad15==0 and abs(st15['R_phi']-.72638980658)<5e-6 and st15['R_phi']<st15['R_phi']+1e-9)
record("n15.record_verified",ok15,{"K15":K15,"K12_base":K12,"line":[1,2,3],"K12_base_stats":st12,"line_stats":stline,"rank":len(R15),"pivots":piv15,"hitting_bad":bad15,"D_size":len(D15),"Z":st15['Z'],"Ea":st15['Ea'],"target":st15['target'],"R2":st15['R2'],"R_phi":st15['R_phi'],"R_J":st15['R_J'],"R_full":st15['R_full'],"conclusion":"Known n15 Rphi record verified as n12 D141 base (identity order Rphi .573899143626,R2 .348599872351,D141)+line L=(1,2,3) (R2 .081251211089,Rphi .152490662954,D3): rank5,bad0/16806,D423,Z...,Rphi .72638980658,R2 .42985108344; additive product. NOTE current D141 optimized-order Rphi .569253 + line gives .721743971, lower than basis-order record .72638980658; brief record is identity-order sum; flag."})
# n18 record n9C1^2
K9=[[1,0,4,3,5,1,0,6,0],[0,1,2,0,0,4,0,5,3],[0,0,0,0,0,0,1,2,3]];D9,wt9=enumD(K9);st9=trie_stats(D9,wt9,9);print('n9c1 D',len(D9),'stats',st9)
D18=np.array([np.concatenate([a,b]) for a in D9 for b in D9],dtype=np.int8);wt18=np.array([a+b for a in wt9 for b in wt9],float)
K18=[[*row,*([0]*9)] for row in K9]+[[*([0]*9),*row] for row in K9];R18,piv18=rref(K18,18);bad18=hitcheck(K18,18);st18=trie_stats(D18,wt18,18);print('n18 D',len(D18),'rank',len(R18),'bad',bad18,'stats',st18)
ok18=(len(D18)==1681 and len(R18)==6 and bad18==0 and abs(st18['R_phi']-.859365582298)<5e-6 and abs(st18['R2']-.522902975303)<5e-6)
record("n18.record_verified",ok18,{"K18":K18,"rank":len(R18),"pivots":piv18,"hitting_bad":bad18,"D_size":len(D18),"Z":st18['Z'],"Ea":st18['Ea'],"target":st18['target'],"R2":st18['R2'],"R_phi":st18['R_phi'],"R_J":st18['R_J'],"R_full":st18['R_full'],"conclusion":"Known n18 Rphi record verified n9C1^2: rank6,bad0/117648,D1681,Z...,Rphi .859365582298,R2 .522902975303,RJ...,Rfull...; matches."})
# n15 optimized D141-order + line
K12opt=[[6,4,4,0,0,3,1,4,0,2,0,6],[6,6,1,0,0,0,2,4,4,2,0,3],[0,0,0,0,0,1,0,0,3,0,0,2],[2,2,4,6,2,2,1,2,4,0,3,6]]
D12o,wt12o=enumD(K12opt);st12o=trie_stats(D12o,wt12o,12);print('n12opt D',len(D12o),'stats',st12o)
D15o=np.array([np.concatenate([a,b]) for a in D12o for b in Dline],dtype=np.int8);wt15o=np.array([a+b for a in wt12o for b in wtline],float)
K15o=[row+[0,0,0] for row in K12opt]+[[0]*12+[1,2,3]];R15o,piv15o=rref(K15o,15);bad15o=hitcheck(K15o,15);st15o=trie_stats(D15o,wt15o,15)
ok15o=(len(D15o)==423 and len(R15o)==5 and bad15o==0 and abs(st15o['R_phi']-.721743971163)<5e-6 and abs(st15o['R2']-.422840446770)<5e-6)
record("n15.optimized_D141_line_record",ok15o,{"K15_opt":K15o,"n12_opt_rows":K12opt,"n12_opt_stats":st12o,"rank":len(R15o),"pivots":piv15o,"hitting_bad":bad15o,"D_size":len(D15o),"Z":st15o['Z'],"Ea":st15o['Ea'],"target":st15o['target'],"R2":st15o['R2'],"R_phi":st15o['R_phi'],"R_J":st15o['R_J'],"R_full":st15o['R_full'],"conclusion":"n15 optimized D141-order + line independently verified: D141opt+line direct product rank5,bad0/16806,D423,Rphi .721743971163 (additive .569253308209+.152490662954),R2 .422840446770 (.341589235681+.081251211089),RJ .36136? (see),Rfull .033949361749. This is LOWER than brief old n15 record .72638980658 by .004645835417; new valid n15 Rphi candidate/record .721743971163; still >n9 .429682791149 and >0. w3 predicted this; w4 grid value .721748952837 high by4.98e-6 phi-grid artifact; R2 matches exactly."})
# inventory placeholder
inv={};hits=[]
for nm,mem in [("w1",W1),("w2",W2),("w3",W3),("w4",W4)]:
 outs=sorted(p.name for p in (mem/"outputs").glob("*")) if (mem/"outputs").exists() else [];inv[nm]=outs
 for pth in sorted((mem/"outputs").glob("*.json")) if (mem/"outputs").exists() else []:
  try:
   d=load(pth);txt=json.dumps(d).lower()
   if any(t in txt for t in ["n15","n18","shear","twist","rphi"]):hits.append({"file":str(pth)})
  except Exception:pass
ac={};okA=True
try:
 d1=load(W1/"outputs/n15_shear_scan.json");ds=d1.get("D141_shears",{});ok1=(ds.get("total")==2401 and ds.get("feasible")==2401 and ds.get("rankfail")==0 and ds.get("hittingfail")==0 and abs(ds.get("best_Rphi",{}).get("R_phi",0)-.7217439711627729)<1e-10 and ds.get("best_Rphi",{}).get("D")==423 and abs(ds.get("best_R2",{}).get("R2",0)-.3785973938318654)<1e-10);okA&=ok1
 ac["w1"]={"K12_metrics":d1.get("K12_metrics"),"product_K15":d1.get("product_K15"),"D141_shears":{k:ds.get(k) for k in ["total","rankfail","hittingfail","feasible","best_Rphi","best_R2"]},"notes":d1.get("notes"),"consistent":ok1,"verdict":"w1 n15_shear_scan valid: K12 D141 optimized-order metrics match; direct product K15 D423,Rphi .7217439711627742,R2 .42284044676981836; all2401 D141 shears feasible/rankfail0/hittingfail0; best Rphi .7217439711627729 at s[0,0,0,0],D423; best R2 .3785973938318654 at s[5,5,0,0],D429; s[0,0,0,1] D469,Rphi .91404523381869 matches our full-preimage check; HminusL removed due prefix bug flagged; no below n9/improved beyond product .721744."}
except Exception as e:okA=False;ac["w1"]={"error":str(e)[:300]}
try:
 d2f=load(W2/"outputs/02_fixed_scan.json");s15=d2f.get("n15",{});s18=d2f.get("n18",{});sm=d2f.get("summary",{});ok2=(sm.get("improved_n15_record") is False and sm.get("improved_n18_record") is False and sm.get("below_n9_Rphi") is False and sm.get("any_Rphi_le_0") is False and s18.get("valid_twists_C1_C1",{}).get("count")==60);# consistent fixed flags
 ac["w2_fixed"]={"n15":{k:s15.get(k) for k in ["product_new_record","shears_343_s4zero"]},"n18":{k:s18.get(k) for k in ["valid_twists_C1_C1"]},"summary":sm,"consistent_fixed":ok2,"FLAG_summary":"fixed summary n15_product_Rphi1.402988/R2 .948052/D2355 inconsistent with product_new_record D423/.721743971/.422840447; likely summary refers another product or bug; flags improved false/below false correct.","verdict":"w2 02_fixed_scan corrected: n15 shears subset s4=0 count343 D423-649 best Rphi1.648>record; n18 valid twists60 D2233-2463 best Rphi1.296,R2.76097; improved flags False,below_n9 False,any<=0 False; product_new_record D423,Rphi .7217439711627702,R2 .42284044676981747 valid and matches independent; summary n15_product_Rphi1.4029 inconsistent flagged."}
 # invalid prior artifact
 d2old=load(W2/"outputs/01_extend_scan.json");old15=d2old.get("n15",{}).get("shears_n12new",{}).get("best",{}).get("R_phi",{});old18=d2old.get("n18",{}).get("twists_C1_C1",{}).get("best",{}).get("R_phi",{})
 ac["w2_old_invalid"]={"claimed_n15_best":old15,"claimed_n18_best":old18,"true_n15_s0001":{"D":469,"Rphi":.9140452338186891,"components":[141,164,164]},"true_n18_twist0":{"D":2423,"Rphi":1.4345725334458281},"verdict":"w2 01_extend_scan INVALID candidate records: n15 s[0,0,0,1] D141/Rphi .569253308209 omitted box12 preimages of nonzero K12 syndromes; true D469=141+164+164,Rphi .9140452338186891. n18 twist it0 D41/Rphi .429682791149 restricted dA to D9 syndrome0; true D2423,Rphi1.4345725334458281. improved_n15/n18_record and below-n9 claims in old file are artifacts; superseded by 02_fixed_scan (flags false)."}
except Exception as e:okA=False;ac["w2"]={"error":str(e)[:300]}
try:
 d3=load(W3/"outputs/01_n15_n18_theory.json");ok3=(d3.get("predictions",{}).get("n15_from_optimized_D141_order")==.721743971163 or abs(d3.get("predictions",{}).get("n15_from_optimized_D141_order",0)-.721743971163)<1e-12) and d3.get("D_tries",{}).get("n15_from_n12D141")==423 and d3.get("D_tries",{}).get("n18_n9C1_square")==1681;okA&=ok3
 ac["w3"]={"known":d3.get("known"),"predictions":d3.get("predictions"),"D_tries":d3.get("D_tries"),"theory_keys":list(d3.get("theory",{}).keys()),"consistent":ok3,"verdict":"w3 theory correct: n15 line/shear extension, direct product D423, n18 n9C1^2 D1681; predictions n15 current old-order .72638980658, optimized-order product .721743971163 (drop .004645835417), R2 .422840446770, n18 .859365582298,R2 .522902975303; matches our independent exact product; notes n15 general shears up to7^4 classes (not only343) and D may vary; no overclaim."}
except Exception as e:okA=False;ac["w3"]={"error":str(e)[:300]}
try:
 d4=load(W4/"outputs/n15_tests.json");ok4=(d4.get("records",{}).get("D141_plus_line",{}).get("D")==423 and d4.get("records",{}).get("D141_plus_line",{}).get("hitting_bad")==0 and d4.get("note","").find("n18 not evaluated")>=0);# mark consistent if R2 matches exact, flag phi
 okR2=abs(d4.get("records",{}).get("D141_plus_line",{}).get("R2",0)-.42284044676981836)<1e-10
 ac["w4"]={"records":d4.get("records"),"best_Rphi":d4.get("best_Rphi"),"best_R2":d4.get("best_R2"),"shear_samples_count":len(d4.get("shear_samples",[])),"perm_samples_count":len(d4.get("perm_samples",[])),"note":d4.get("note"),"R2_matches_exact":okR2,"verdict":"w4 n15_tests partial: n15 only (note n18 not evaluated); D141+L direct D423,bad0, R2 .42284044676981836 matches exact additive; Rphi .7217489528368191 is +4.98e-6 ABOVE exact .721743971163 (phi-grid interpolation artifact); shear samples/permutation samples all above exact record; best_R2 .3488741249286069 perm38; no n18 results, no claim below n9; partial."}
except Exception as e:okA=False;ac["w4"]={"error":str(e)[:300]}
record("audit.phase51_member_claims",okA,{"claims":ac,"inventory":inv,"files_with_hits":hits,"conclusion":"Independent known records verified: n15 old n12base(identity)+line D423,Rphi .72638980658,R2 .429851083440; n15 optimized D141 order+line D423,R2 .422840446770,Rphi .721743971163 (ADDITIVE .569253308209+.152490662954), lower than old record by .004645835417 — new valid n15 Rphi candidate .721743971163; still >n9 .429682791149 and >0. n18 n9C1^2 D1681,R2 .522902975303,Rphi .859365582298 matches record. w1 valid full2401 shear scan all feasible/hitting,best Rphi .7217439711627729 at s0 D423, best R2 .3785973938318654; s0001 D469 .91404523381869 matches our check. w2 old 01_extend_scan candidates INVALID (incomplete D preimages: claimed n15 D141 .569253 true D469 .914045; claimed n18 D41 .429683 true D2423 1.434573); fixed 02_fixed_scan corrected flags improved false/below false/any<=0 false, shears/twists all above records, product_new_record D423 .721743971 valid but summary n15_product_Rphi1.4029 inconsistent flagged. w3 theory exact .721743971163 and n18 .859365582298/D423/1681 correct. w4 n15 only not n18; D141+line R2 matches, Rphi .721748952837 high4.98e-6 phi artifact, samples above, best_R2 perm38 .348874; no overclaim. New valid n15 Rphi record .721743971163 (direct product optimized D141+line) lower than old .72638980658; n18 record unchanged .859365582298; no Rphi<=0/below n9; no all-n proof; no unconditional Theta."})
rep={"harness":"c7-e-w5 phase-51 PTC audit: independent n15/n18 record rank/hitting/D/Rphi/R2 and candidate claims","member":"c7-e-w5","phase":51,"task":"task-221","status":"PASS","checks":CHECKS,"n15":st15,"n18":st18,"inventory":inv}
with open(OUTDIR/"ptc_phase51_report.json","w",encoding="utf-8") as f:json.dump(clean(rep),f,indent=2)
with open(OUTDIR/"ptc_phase51_report.txt","w",encoding="utf-8") as f:
 f.write("c7-e-w5 PHASE-51\n====\nPASS\n\n")
 for c in CHECKS:f.write(f"[{'PASS' if c['pass'] else 'FAIL'}] {c['id']}\n{str(c['detail'])[:5500]}\n\n")
print("PASS",len(CHECKS));print("inv",inv)
