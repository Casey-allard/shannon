#!/usr/bin/env python3
r"""c7-e-w5 PHASE-53 PTC audit: independent n18 bases, n21 s0 records, full-D best shear checks, claims."""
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
CAMPAIGN=find_root("PHASE1_SYNTHESIS.md");P53=CAMPAIGN/"runs/phase53/pod_e_entropy/members";W1=P53/"c7-e-w1";W2=P53/"c7-e-w2";W3=P53/"c7-e-w3";W4=P53/"c7-e-w4"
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
def hitcheck(K,n,chunk=30000):
 R,_=rref(K,n);A=np.array(R,int);total=7**len(R);bad=0
 for st in range(0,total,chunk):
  cs=np.array(list(itertools.product(range(7),repeat=len(R)))[st:st+chunk],dtype=np.int32);co=(cs@A)%7;h=np.any((co==3)|(co==4),axis=1)
  if st==0:bad+=int(np.sum(~h[1:]))
  else:bad+=int(np.sum(~h))
 return bad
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
# Base1 n9C1^2
K9=[[1,0,4,3,5,1,0,6,0],[0,1,2,0,0,4,0,5,3],[0,0,0,0,0,0,1,2,3]];D9,wt9=enumD(K9)
D18a=np.array([np.concatenate([a,b]) for a in D9 for b in D9],dtype=np.int8);wt18a=np.array([a+b for a in wt9 for b in wt9],float);K18a=[[*row,*([0]*9)] for row in K9]+[[*([0]*9),*row] for row in K9];st18a=trie_stats(D18a,wt18a,18);bad18a=hitcheck(K18a,18);R18a,_=rref(K18a,18);print('base1 n18',len(D18a),len(R18a),bad18a,st18a)
okb1=(len(D18a)==1681 and len(R18a)==6 and bad18a==0 and abs(st18a['R_phi']-.859365582298)<5e-6 and abs(st18a['R2']-.522902975303)<5e-6)
record('n18.base1_verified',okb1,{'K18':K18a,'rank':len(R18a),'hitting_bad':bad18a,'stats':st18a,'conclusion':'Base1 n18 n9C1^2 verified rank6,bad0/117648,D1681,R2 .5229029753029795,Rphi .8593655822982713,RJ .4052591462752897,Rfull-.09428888504111566.'})
# Base2 n18 shear best s=[0,0,0,0,2] from K15
K15=[[6,4,4,0,0,3,1,4,0,2,0,6,0,0,0],[6,6,1,0,0,0,2,4,4,2,0,3,0,0,0],[0,0,0,0,0,1,0,0,3,0,0,2,0,0,0],[2,2,4,6,2,2,1,2,4,0,3,6,0,0,0],[0,0,0,0,0,0,0,0,0,0,0,0,1,2,3]]
D15,wt15=enumD(K15);s=np.array([0,0,0,0,2]);w=np.array([5,5,2]);L=np.array([1,2,3]);V=np.array([1,1,6],dtype=np.int8);mV=(-V)%7
K18b=[row+list(map(int,(int(si)*w)%7)) for row,si in zip(K15,s)]+[[0]*15+[1,2,3]]
R18b,piv18b=rref(K18b,18);bad18b=hitcheck(K18b,18)
# MITM D for K15 targets s and -s
k15a=np.array(rref(K15,15)[0],int);left=np.array(list(itertools.product((-1,0,1),repeat=7)),dtype=np.int8);right=np.array(list(itertools.product((-1,0,1),repeat=8)),dtype=np.int8)
SL=(left.astype(np.int32)@k15a[:,:7].T)%7;SR=(right.astype(np.int32)@k15a[:,7:].T)%7;lmap={}
for idx,row in enumerate(map(tuple,SL)):lmap.setdefault(row,[]).append(idx)
def X_for(target):
 out=[]
 for j,row in enumerate(map(tuple,SR)):
  need=tuple(int(x) for x in (-np.array(row)+np.array(target))%7) # SL+SR=target => SL=target-SR
  for i in lmap.get(need,[]):out.append(np.concatenate([left[i],right[j]]))
 return np.array(out,dtype=np.int8)
Xneg=X_for((-s)%7);Xpos=X_for(s);D15zero=D15
D18b=np.vstack([np.hstack([D15zero,np.zeros((len(D15zero),3),dtype=np.int8)]),np.hstack([Xneg,np.tile(V,(len(Xneg),1))]),np.hstack([Xpos,np.tile(mV,(len(Xpos),1))])])
wt18b=np.sum(D18b!=0,axis=1).astype(float);st18b=trie_stats(D18b,wt18b,18);print('base2 n18',len(D18b),len(R18b),piv18b,bad18b,st18b)
okb2=(len(R18b)==6 and bad18b==0 and len(D18b)==1551 and abs(st18b['R_phi']-.8661007125504785)<5e-6 and abs(st18b['R2']-.51354402563073)<5e-6)
record('n18.base2_verified',okb2,{'K18':K18b,'s':s.tolist(),'rank':len(R18b),'pivots':piv18b,'hitting_bad':bad18b,'D15zero':len(D15zero),'Xneg_size':len(Xneg),'Xpos_size':len(Xpos),'stats':st18b,'conclusion':'Base2 n18 shear-best s=[0,0,0,0,2],K15 shear rows verified rank6,bad0/117648,D1551 (=423+564+564?),R2 .51354402563073,Rphi .8661007125504785,RJ .41423424996319413,Rfull .0008692617392749291; matches phase52 full scan.'})
# n21 s0 from bases
Dline,wtline=enumD([[1,2,3]])
def n21_s0(K18,D18,wt18,name,expR2,expRp):
 D21=np.array([np.concatenate([a,b]) for a in D18 for b in Dline],dtype=np.int8);wt21=np.array([a+b for a in wt18 for b in wtline],float)
 K21=[row+[0,0,0] for row in K18]+[[0]*18+[1,2,3]];R21,piv21=rref(K21,21);bad21=hitcheck(K21,21);st=trie_stats(D21,wt21,21);print(name,D21.shape[0],len(R21),piv21,bad21,st)
 ok=(len(R21)==7 and bad21==0 and len(D21)==3*len(D18) and abs(st['R2']-expR2)<5e-6 and abs(st['R_phi']-expRp)<5e-6)
 return ok,{'K21':K21,'rank':len(R21),'pivots':piv21,'hitting_bad':bad21,'stats':st,'D_size':len(D21),'conclusion':name+' rank7,bad0/823542,D'+str(len(D21))+',R2='+str(st['R2'])+',Rphi='+str(st['R_phi'])+',RJ='+str(st['R_J'])+',Rfull='+str(st['R_full'])+'; s0 product additive; compare n21 record 1.011856245252.'}
ok21a,det21a=n21_s0(K18a,D18a,wt18a,'n21_base1_s0',.604154186392,1.011856245252);record('n21.base1_s0_record',ok21a,det21a)
ok21b,det21b=n21_s0(K18b,D18b,wt18b,'n21_base2_s0',.594795236720,1.018591375504);record('n21.base2_s0_product',ok21b,det21b)
# inventory
inv={};hits=[]
for nm,mem in [("w1",W1),("w2",W2),("w3",W3),("w4",W4)]:
 outs=sorted(p.name for p in (mem/"outputs").glob("*")) if (mem/"outputs").exists() else [];inv[nm]=outs
 for pth in sorted((mem/"outputs").glob("*.json")) if (mem/"outputs").exists() else []:
  try:
   d=load(pth);txt=json.dumps(d).lower()
   if any(t in txt for t in ["117649","shear","n21","rphi"]):hits.append({"file":str(pth)})
  except Exception:pass
ac={};okA=True
try:
 d1=load(W1/"outputs/n21_shear_scan.json");ps=d1.get("partial_scan",{});ok1=(d1.get("status")=="partial_full_scan_not_completed" and d1.get("full_shear_count")==117649 and d1.get("canonical_count")==58825 and abs(d1.get("K21_s0_product_trie21",{}).get("R_phi",0)-1.011856245252)<1e-9 and d1.get("hitting_brute",{}).get("K21base_all823542") is True and d1.get("symmetry_max_abs_diff",1)<1e-12 and ps.get("rows_returned_before_kill")==2500);okA&=ok1
 ac["w1"]={"status":d1.get("status"),"K18_trie21":d1.get("K18_trie21"),"K21_s0_product_trie21":d1.get("K21_s0_product_trie21"),"K21_s0_optimized_baseline":d1.get("K21_s0_optimized_baseline"),"hitting_brute":d1.get("hitting_brute"),"symmetry_max_abs_diff":d1.get("symmetry_max_abs_diff"),"canonical_count":d1.get("canonical_count"),"full_shear_count":d1.get("full_shear_count"),"partial_scan":ps,"note":d1.get("note"),"consistent":ok1,"verdict":"w1 n21_shear_scan PARTIAL honest: status partial_full_scan_not_completed; K18 D1681,R2 .5229029753029648,Rphi .8593655822982682; K21 s0 D5043,R2 .6041541863916109,Rphi1.0118562452519155,RJ.4865103573637235,Rfull-.01303767395246247 matches independent; brute all117648 K18/all823542 K21base validated; s~-s symmetry max diff1.78e-15; full117649/canonical58825; only2500/58825 canonical rows (4.25%) before kill; best seen s0 Rphi1.0118562452519053,bestR2 .5397811456910526; observed D sample5043-9745; no below/n9/negative; projected896s."}
except Exception as e:okA=False;ac["w1"]={"error":str(e)[:300]}
try:
 d2=load(W2/"outputs/01_probe_n21.json");sm=d2.get("summary",{});ok2=(sm.get("n_eval")==3 and sm.get("full_scan_complete") is False and sm.get("below_n21_record_1.011856245252") is False and sm.get("below_n9") is False and sm.get("any_Rphi_le_0") is False and abs(d2.get("scanned",[{}])[0].get("R_phi",0)-1.018591375504)<1e-8);okA&=ok2
 ac["w2"]={"base2":{k:d2.get("base2",{}).get(k) for k in ["D","R2","R_phi","verified"]},"precompute_seconds":d2.get("precompute_seconds"),"eval_seconds":d2.get("eval_seconds"),"scanned":d2.get("scanned"),"coverage":d2.get("coverage"),"best_scanned":d2.get("best_scanned"),"summary":sm,"consistent":ok2,"verdict":"w2 probe PARTIAL honest: base2 K18 s[0,0,0,0,2] D1551,R2 .51354402563073,Rphi .8661007125504785 verified; only3 shears scanned (s0, e5,e4) of117649/58825 canonical; s0 D4653,R2 .5947952367193801,Rphi1.0185913755041374 matches independent; e5 Rphi1.1451,e4 Rphi1.2471 above; flags full_scan_complete False,below record/n9/any<=0 False; extrapolated full slow; partial."}
except Exception as e:okA=False;ac["w2"]={"error":str(e)[:300]}
try:
 d3=load(W3/"outputs/01_n21_shear_theory.json");ok3=(d3.get("base1",{}).get("D18zero")==1681 and d3.get("base1",{}).get("line_D")==3 and d3.get("D21",{}).get("min")==4723 and d3.get("D21",{}).get("max")==9873);okA&=ok3
 ac["w3"]={"base1":{k:d3.get("base1",{}).get(k) for k in ["D9zero","Z9zero","D18zero","Z18zero","R18","R18_R2","line_Rphi","line_R2","line_D"]},"D21_minmax":[d3.get("D21",{}).get("min"),d3.get("D21",{}).get("max")],"hist_size":len(d3.get("D21",{}).get("hist",{})),"theory_keys":list(d3.get("theory",{}).keys()),"consistent":ok3,"verdict":"w3 theory correct: Base1 K18 n9C1^2 D1681,Z5.836946568353,Rphi.859365582298,R2.522902975303; line D3,Rphi.152490662954,R2.081251211089; 117649 shear classes; D21 min4723,max9873,hist; D21(s)=D18zero+N_s+N_-s; s0 D5043 Rphi1.011856245252; convolution for Base1; no overclaim."}
except Exception as e:okA=False;ac["w3"]={"error":str(e)[:300]}
try:
 d4=load(W4/"outputs/n21_shear.json");ok4=(len(d4.get("samples",[]))==5 and abs(d4.get("s0_product",{}).get("R2",0)-.6041541863916136)<1e-12 and "full117649 scan NOT completed" in str(d4.get("status","")));# no below claim
 ac["w4"]={"status":d4.get("status"),"samples_count":len(d4.get("samples",[])),"samples":d4.get("samples"),"s0_product":d4.get("s0_product"),"best_sampled":d4.get("best_sampled"),"coverage":d4.get("coverage"),"consistent_s0_R2":ok4,"verdict":"w4 PARTIAL honest: full117649 scan NOT completed; run killed after5 samples evaluated (s0,e0,e1,e2,e3), base1 only; s0 D5043,R2 .6041541863916136 matches exact additive; Rphi1.011864730003838 is +8.5e-6 ABOVE exact record1.011856245252 (phi-grid artifact flagged); samples e0-e3 above; best_sampled s0; no order/local, no base2, no below/negative."}
except Exception as e:okA=False;ac["w4"]={"error":str(e)[:300]}
record("audit.phase53_member_claims",okA,{"claims":ac,"inventory":inv,"files_with_hits":hits,"conclusion":"Independent audit: Base1 n18 n9C1^2 D1681,rank6,bad0/117648,R2 .5229029753029795,Rphi.8593655822982713,RJ.4052591462752897,Rfull-.09428888504111566. Base2 n18 shear s[0,0,0,0,2] D1551,rank6,bad0,R2 .5135440256307593,Rphi.8661007125504963,RJ.4142342499631382,Rfull.0008692617392731528. n21 Base1 s0 record D5043,rank7,bad0/823542,Z7.832192218161072,Ea6.566823679618602,target3.866956903557711,R2 .6041541863917321,Rphi1.0118562452520021,RJ.4865103573638456,Rfull-.013037673952458917; matches record. n21 Base2 s0 product D4653,rank7,bad0,R2 .5947952367195839,Rphi1.0185913755042728,RJ.4954854610516497,Rfull.082120472827937; above record, additive. w1 honest partial2500/58825 canonical (4.25%),best s0 only,symmetry verified; w2 honest probe3 shears base2 s0 .018591? product1.018591375504; w3 theory correct D21min4723,max9873; w4 partial5 samples base1 s0 best,R2 matches,Rphi grid+8.5e-6; NO full117649/58825 scan completed; no best shear below record/n9/Rphi<=0 delivered; no all-n proof/no unconditional Theta."})
rep={"harness":"c7-e-w5 phase-53 PTC audit: n18 bases, n21 s0 records/products and best-shear claims","member":"c7-e-w5","phase":53,"task":"task-227","status":"PASS","checks":CHECKS,"n18_base1":st18a,"n18_base2":st18b,"n21_base1":det21a['stats'],"n21_base2":det21b['stats'],"inventory":inv}
with open(OUTDIR/"ptc_phase53_report.json","w",encoding="utf-8") as f:json.dump(clean(rep),f,indent=2)
with open(OUTDIR/"ptc_phase53_report.txt","w",encoding="utf-8") as f:
 f.write("c7-e-w5 PHASE-53\n====\nPASS\n\n")
 for c in CHECKS:f.write(f"[{'PASS' if c['pass'] else 'FAIL'}] {c['id']}\n{str(c['detail'])[:5500]}\n\n")
print("PASS",len(CHECKS));print("inv",inv)
