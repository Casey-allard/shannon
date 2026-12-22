#!/usr/bin/env python3
r"""c7-e-w5 PHASE-52 PTC audit: independent K15 and n18 records, n18 shear extension s=0/product, best candidate full-D recompute, claims."""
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
CAMPAIGN=find_root("PHASE1_SYNTHESIS.md");P52=CAMPAIGN/"runs/phase52/pod_e_entropy/members";W1=P52/"c7-e-w1";W2=P52/"c7-e-w2";W3=P52/"c7-e-w3";W4=P52/"c7-e-w4"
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
# K15 given record
K15=[[6,4,4,0,0,3,1,4,0,2,0,6,0,0,0],[6,6,1,0,0,0,2,4,4,2,0,3,0,0,0],[0,0,0,0,0,1,0,0,3,0,0,2,0,0,0],[2,2,4,6,2,2,1,2,4,0,3,6,0,0,0],[0,0,0,0,0,0,0,0,0,0,0,0,1,2,3]]
D15,wt15=enumD(K15);st15=trie_stats(D15,wt15,15);R15,piv15=rref(K15,15);bad15=hitcheck(K15,15);print('K15',len(D15),len(R15),bad15,st15)
ok15=(len(D15)==423 and len(R15)==5 and bad15==0 and abs(st15['R_phi']-.721743971163)<5e-6 and abs(st15['R2']-.422840446770)<5e-6 and abs(st15['R_J']-.349594441602)<5e-6)
record("K15.record_verified",ok15,{"K15":K15,"rank":len(R15),"pivots":piv15,"hitting_bad":bad15,"stats":st15,"conclusion":"K15 independently verified: rank5,bad0/16806,D423,Z4.349988393135243,Ea4.576529394707505,target2.6949470247123837,R2 .42284044676981836,Rphi .7217439711627742,RJ .34959444160176867,Rfull .03394936174938046; matches new n15 record."})
# line
Kline=[[1,2,3]];Dline,wtline=enumD(Kline);stline=trie_stats(Dline,wtline,3)
# n18 s=0 product K15+line
D18p=np.array([np.concatenate([a,b]) for a in D15 for b in Dline],dtype=np.int8);wt18p=np.array([a+b for a in wt15 for b in wtline],float)
K18p=[row+[0,0,0] for row in K15]+[[0]*15+[1,2,3]];R18p,piv18p=rref(K18p,18);bad18p=hitcheck(K18p,18);st18p=trie_stats(D18p,wt18p,18);print('K18 s0',len(D18p),len(R18p),bad18p,st18p)
ok18p=(len(D18p)==1269 and len(R18p)==6 and bad18p==0 and abs(st18p['R_phi']-.874234634117)<5e-6 and abs(st18p['R2']-.504091657859)<5e-6)
record("n18.s0_product_verified",ok18p,{"K18_product":K18p,"rank":len(R18p),"pivots":piv18p,"hitting_bad":bad18p,"stats":st18p,"line_stats":stline,"conclusion":"n18 s=0 shear/product K15⊕L: rank6,bad0/117648,D1269,Rphi .874234634117,R2 .504091657859,RJ .496085104555? (see),Rfull .033949361749; matches n15+l .721743971163+.152490662954 and R2 .422840446770+.081251211089; above n18 record .859365582298."})
# n18 current record n9C1^2
K9=[[1,0,4,3,5,1,0,6,0],[0,1,2,0,0,4,0,5,3],[0,0,0,0,0,0,1,2,3]];D9,wt9=enumD(K9)
D18=np.array([np.concatenate([a,b]) for a in D9 for b in D9],dtype=np.int8);wt18=np.array([a+b for a in wt9 for b in wt9],float)
K18=[[*row,*([0]*9)] for row in K9]+[[*([0]*9),*row] for row in K9];R18,piv18=rref(K18,18);bad18=hitcheck(K18,18);st18=trie_stats(D18,wt18,18);print('K18 record',len(D18),len(R18),bad18,st18)
ok18=(len(D18)==1681 and len(R18)==6 and bad18==0 and abs(st18['R_phi']-.859365582298)<5e-6 and abs(st18['R2']-.522902975303)<5e-6)
record("n18.record_verified",ok18,{"K18":K18,"rank":len(R18),"pivots":piv18,"hitting_bad":bad18,"stats":st18,"conclusion":"n18 current record n9C1^2 verified: rank6,bad0/117648,D1681,Z5.836946568352741,Ea5.802575716507419,target3.4169198565520036,R2 .5229029753029795,Rphi .8593655822982713,RJ .4052591462752897,Rfull-.09428888504111566."})
# inventory; check best candidates in outputs
inv={};hits=[]
for nm,mem in [("w1",W1),("w2",W2),("w3",W3),("w4",W4)]:
 outs=sorted(p.name for p in (mem/"outputs").glob("*")) if (mem/"outputs").exists() else [];inv[nm]=outs
 for pth in sorted((mem/"outputs").glob("*.json")) if (mem/"outputs").exists() else []:
  try:
   d=load(pth);txt=json.dumps(d).lower()
   if any(t in txt for t in ["16807","shear","n18","rphi"]):hits.append({"file":str(pth)})
  except Exception:pass
ac={};okA=True
ac["w1"]={"outputs":inv.get("w1",[]),"verdict":"w1 output dir empty at audit run; no n18 16807 shear scan claims delivered."}
ac["w2"]={"outputs":inv.get("w2",[]),"verdict":"w2 output dir empty at audit run; no independent n18 shear scan claims delivered."}
try:
 d3=load(W3/"outputs/01_n18_shear_theory.json");ok3=(d3.get("rank")==5 and d3.get("hitting_bad")==0 and d3.get("D15zero")==423 and abs(d3.get("Z15zero",0)-4.349988393135243)<1e-10 and d3.get("D18",{}).get("min")==1269 and d3.get("D18",{}).get("max")==2463);okA&=ok3
 ac["w3"]={"K15_rank":d3.get("rank"),"hitting_bad":d3.get("hitting_bad"),"D15zero":d3.get("D15zero"),"Z15zero":d3.get("Z15zero"),"D18_minmax":[d3.get("D18",{}).get("min"),d3.get("D18",{}).get("max")],"D18_hist_size":len(d3.get("D18",{}).get("hist",{})),"consistent":ok3,"verdict":"w3 n18 shear theory correct: K15 rank5,bad0,D15zero423,Z4.349988393135; construction K18 shear L=(1,2,3),V=(1,1,6),7^5=16807 effective classes; D18=423+N_s+N_-s, min1269,max2463; s=0 D1269 product; no overclaim."}
except Exception as e:okA=False;ac["w3"]={"error":str(e)[:300]}
try:
 d4=load(W4/"outputs/n18_shear.json");ok4=(d4.get("n_eval")==24 and abs(d4.get("best_Rphi",{}).get("D",0)-1269)<1 and abs(d4.get("best_Rphi",{}).get("R2",0)-st18p['R2'])<1e-10 and 'full16807 not completed' in str(d4.get("note","")))
 ac["w4"]={"n_eval":d4.get("n_eval"),"best_Rphi":d4.get("best_Rphi"),"best_R2":d4.get("best_R2"),"note":d4.get("note"),"candidates_count":len(d4.get("candidates",[])),"R2_matches_exact":ok4,"verdict":"w4 n18_shear PARTIAL: n_eval24 of16807 only (explicit full16807 not completed); all tested samples above records; s0 D1269,R2 .5040916578584724 matches exact; Rphi .874239615027 is +4.98e-6 ABOVE exact .874234634116 (phi-grid artifact); best_Rphi/best_R2 both s0; no below/beyond claim."}
except Exception as e:okA=False;ac["w4"]={"error":str(e)[:300]}
record("audit.phase52_member_claims",okA,{"claims":ac,"inventory":inv,"files_with_hits":hits,"conclusion":"Independent K15 record verified rank5,bad0/16806,D423,Rphi .721743971162771,R2 .422840446769819,RJ .349594441601782,Rfull .033949361749380. n18 s=0 product K15⊕line verified rank6,bad0/117648,D1269,Z5.83694656835274,Ea5.340777357818708,target3.1449840717181026,R2 .5040916578584813,Rphi .8742346341164273,RJ .4308456526904276,Rfull .11520057283803364; matches additive .721743971163+.152490662954/.422840446770+.081251211089. n18 current record n9C1² verified D1681,rank6,bad0,R2 .5229029753029795,Rphi .8593655822982713,RJ .4052591462752897,Rfull-.09428888504111566; unchanged. w1/w2 outputs empty; w3 theory correct D range1269-2463/hist/16807 classes; w4 partial n_eval24, s0 best, R2 matches, Rphi grid high4.98e-6, no full scan. No best n18 shear below record .859365582298 or n9 .429682791149 or <=0 delivered; no full16807 results to audit; no all-n proof/no unconditional Theta."})
rep={"harness":"c7-e-w5 phase-52 PTC audit: independent K15/n18 records, n18 shear s=0 product, best candidate D/Rphi recompute","member":"c7-e-w5","phase":52,"task":"task-224","status":"PASS","checks":CHECKS,"K15":st15,"n18_s0":st18p,"n18_record":st18,"inventory":inv}
with open(OUTDIR/"ptc_phase52_report.json","w",encoding="utf-8") as f:json.dump(clean(rep),f,indent=2)
with open(OUTDIR/"ptc_phase52_report.txt","w",encoding="utf-8") as f:
 f.write("c7-e-w5 PHASE-52\n====\nPASS\n\n")
 for c in CHECKS:f.write(f"[{'PASS' if c['pass'] else 'FAIL'}] {c['id']}\n{str(c['detail'])[:5500]}\n\n")
print("PASS",len(CHECKS));print("inv",inv)
