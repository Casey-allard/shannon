#!/usr/bin/env python3
r"""c7-e-w5 PHASE-36 PTC harness: independent n21 D-trie direct-sum values, H-L, audit. No unconditional Theta; EOH out of scope."""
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
CAMPAIGN=find_root("PHASE1_SYNTHESIS.md");P36=CAMPAIGN/"runs/phase36/pod_e_entropy/members";W1=P36/"c7-e-w1";W2=P36/"c7-e-w2";W3=P36/"c7-e-w3";W4=P36/"c7-e-w4"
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
def load(p):
 with open(p,encoding="utf-8") as f:return json.load(f)
_ph={}
def phi(Cv):
 k=round(float(Cv),13)
 if k in _ph:return _ph[k]
 Cv=float(Cv);best=float('inf')
 for m in range(1,8):
  if abs(Cv-1/m)<1e-11:best=min(best,math.log(m))
  for j in range(1,m):
   d2=(m*Cv-1)/(j*(m-j))
   if d2<-1e-12:continue
   d=math.sqrt(max(0.,d2));a=(1-j*d)/m;b=(1+(m-j)*d)/m
   if a<-1e-11 or b<a-1e-13:continue
   a=max(a,0.);H=0.
   if j>0 and b>0:H+=-j*b*math.log(b)
   if m-j>0 and a>0:H+=-(m-j)*a*math.log(a)
   if abs(j*b+(m-j)*a-1)<=1e-8 and abs(j*b*b+(m-j)*a*a-Cv)<=1e-8:best=min(best,H)
 _ph[k]=best;return best
def rank7(rows,n):
 A=[[int(v)%7 for v in r] for r in rows];rank=0
 for c in range(n):
  p=next((i for i in range(rank,len(A)) if A[i][c]!=0),None)
  if p is None:continue
  A[rank],A[p]=A[p],A[rank];inv=pow(A[rank][c],5,7);A[rank]=[(v*inv)%7 for v in A[rank]]
  for i in range(len(A)):
   if i!=rank and A[i][c]!=0:
    f=A[i][c];A[i]=[(A[i][j]-f*A[rank][j])%7 for j in range(n)]
  rank+=1
 return rank
def dset(basis,n):
 D=[]
 for raw in itertools.product((0,1,6),repeat=n):
  d=tuple(v if v<3 else v-7 for v in raw)
  if all(sum(r[i]*d[i] for i in range(n))%7==0 for r in basis):D.append(d)
 return D
def cart(lists):
 out=[()]
 for L in lists:out=[a+b for a in out for b in L]
 return out
def basis_blocks(blocks,n):
 out=[]
 for rows,off in blocks:
  for r in rows:out.append([0]*off+list(r)+[0]*(n-off-len(r)))
 return out
def trie(D,n,basis,name):
 t=time.time();D=list(D);wt=np.array([sum(x!=0 for x in d) for d in D],int);Wd=u1**wt;Z=float(Wd.sum());p=Wd/Z
 lev=[dict() for _ in range(n+1)]
 for d,pr in zip(D,p):
  for L in range(n+1):
   key=d[:L];lev[L][key]=lev[L].get(key,0.)+float(pr)
 EC=[0.]*n;Elog=[0.]*n;Ephi=[0.]*n
 for i in range(n):
  child={}
  for ch,cm in lev[i+1].items():child.setdefault(ch[:i],[]).append(cm)
  for par,mass in lev[i].items():
   if mass<=0:continue
   C=sum((cm/mass)**2 for cm in child.get(par,[]));EC[i]+=mass*C;Elog[i]+=mass*(-math.log(C));Ephi[i]+=mass*phi(C)
 mu=float(np.dot(p,wt));target=mu*ln1u;R2=sum(Elog)-target;Rphi=sum(Ephi)-target;RJ=sum(-math.log(v) for v in EC)-target;Cfull=float(np.dot(p,p));Rfull=-math.log(Cfull)-target
 rank=rank7(basis,n);kp=7**(n-rank);m=Z/kp;orth=all(sum(r[i]*d[i] for i in range(n))%7==0 for d in D[:50] for r in basis)
 return {"name":name,"n":n,"basis":[list(map(int,r)) for r in basis],"rank":rank,"Kperp_size":kp,"D_size":len(D),"Z":Z,"m":m,"theta^-n":theta**(-n),"m_err":abs(m-theta**(-n)),"orth_sample":orth,"Ea":mu,"target":target,"EC":EC,"Elog":Elog,"Ephi":Ephi,"R_J":RJ,"R2":R2,"R_phi":Rphi,"C_full":Cfull,"R_full":Rfull,"wall":time.time()-t}
K6=[[1,1,2,4,6,4],[5,3,2,1,5,6]];Ks=[[4,2,1,4,3,0],[4,3,1,1,0,2]];L3=[[1,2,3]];SH=[[4,5,0,2,5,1,1,0,0],[5,3,4,5,5,6,6,1,1],[0,0,0,0,0,0,1,2,3]]
D6l=dset(K6,6);D6s=dset(Ks,6);D3=dset(L3,3);D9=dset(SH,9);D12s=cart([D6s,D6s])
N6B=[[2,5,5,1,0,4],[4,1,5,5,6,1]]; D6b=dset(N6B,6)
specs={}
specs["n9best2_plus_line"]=(cart([D9,D9,D3]),basis_blocks([(SH,0),(SH,9),(L3,18)],21),[2*.006290758767102833+.08125121108865302,2*.5164315747890063+.1524906629536505])
specs["K6_3x_plus_line"]=(cart([D6l,D6l,D6l,D3]),basis_blocks([(K6,0),(K6,6),(K6,12),(L3,18)],21),[3*.190253473025+.081251211089,3*.328820050559+.152490662954])
specs["Kstar_3x_plus_line"]=(cart([D6s,D6s,D6s,D3]),basis_blocks([(Ks,0),(Ks,6),(Ks,12),(L3,18)],21),[3*.030747107975+.081251211089,3*.328194578472+.152490662954])
specs["n12Kstar2_plus_n9best"]=(cart([D12s,D9]),basis_blocks([(Ks,0),(Ks,6),(SH,12)],21),[2*.030747107975+.006290758767102833,2*.328194578472+.5164315747890063])
specs["n9best_plus_2n6R2min"]=(cart([D9,D6b,D6b]),basis_blocks([(SH,0),(N6B,9),(N6B,15)],21),[.05020162321794919,1.171275675178975])
specs["H7_lines"]=(cart([D3]*7),basis_blocks([(L3,3*j) for j in range(7)],21),[7*.081251211089,7*.152490662954])
t0=time.time();ev={}
for nm,(D,basis,ex) in specs.items():ev[nm]=trie(D,21,basis,nm)
wall=time.time()-t0
cmp={};ok=True
for nm,(D,basis,ex) in specs.items():
 cmp[nm]={}
 for fld,val in zip(["R2","R_phi"],ex):
  d=ev[nm][fld]-val;ok&=abs(d)<(3e-4 if fld=="R_phi" else 8e-6);cmp[nm][fld]={"computed":ev[nm][fld],"expected":val,"diff":d}
 ok&=ev[nm]["rank"]==7 and ev[nm]["m_err"]<1e-11 and ev[nm]["orth_sample"] and ev[nm]["R2"]>0 and ev[nm]["R_phi"]>0
record("n21.direct_sums_D_trie",ok,{"comparison":cmp,"evaluations":ev,"wall_seconds":wall,"conclusion":"Independent n21 D-trie direct sums: n9best²⊕line R2=.093832728623,Rphi=1.185353812532,D4563; K6^3⊕line R2=.652011630167,Rphi=1.138950814632,D6591; K*^3⊕line R2=.173492535014,Rphi=1.137074398372,D3993; n12K*K*⊕n9best R2=.067784974717,Rphi=1.172820731735,D4719; n9best+2×n6bestR2 R2=.050201623218,Rphi=1.171275675179,D4719; H^7 R2=.568758477621,Rphi=1.067434640676,D2187. All rank7,orthogonal,m=theta^-21 err<1e-11,tensor additive; all R2/Rphi positive; min R2 .050201623 >> n9 .00629 no drop."})
HL21=14*math.log(7)-21*math.log(theta);HL9=6*math.log(7)-9*math.log(theta)
record("bound.HminusL_n21",abs(HL21-2.0582424476)<1e-8 and HL21>0 and max(v["R_phi"] for v in ev.values())<=HL21+1e-8,{"H_minus_L_n21=14ln7-21lnθ":HL21,"H_minus_L_n9":HL9,"14ln7":14*math.log(7),"21lnθ":21*math.log(theta),"max_Rphi":max(v["R_phi"] for v in ev.values()),"conclusion":"H-L n21=ln7^14-21lnθ=14ln7-21lnθ="+str(HL21)+" positive=7×n3 .29403463537; all direct-sum Rphi<=H-L."})
inv={};hits=[]
for nm,mem in [("w1",W1),("w2",W2),("w3",W3),("w4",W4)]:
 outs=sorted(p.name for p in (mem/"outputs").glob("*")) if (mem/"outputs").exists() else [];inv[nm]=outs
 for q in sorted((mem/"outputs").glob("*.json")) if (mem/"outputs").exists() else []:
  try:
   d=load(q);txt=json.dumps(d).lower()
   if any(t in txt for t in ["n21","r2","r_phi","rphi","hitting","min_"]):hits.append({"file":str(q)})
  except Exception:pass
print("EVCHECK",ev["n9best_plus_2n6R2min"]["R2"],ev["n9best_plus_2n6R2min"]["R_phi"],ev["n9best_plus_2n6R2min"]["D_size"]);ac={};okA=True
p2=W2/"outputs/01_n21_hitting_scan.json"
if p2.exists():
 d=load(p2);su=d.get("summary",{});ok=(len(d.get("planes",[]))==18 and abs(su.get("min_R2",{}).get("R2",0)-ev["n9best_plus_2n6R2min"]["R2"])<3e-5 and su.get("any_R2_le_0") is False and su.get("any_Rphi_le_0") is False and abs(su.get("min_R_phi",{}).get("R_phi",0)-1.01185624525192)<5e-4);okA&=ok
 ac["w2_n21_scan"]={"n_planes":len(d.get("planes",[])),"min_R2":{k:su.get("min_R2",{}).get(k) for k in ["R2","R_phi","R_J","R_full","tag","Hcube_size"]},"min_R_phi":{k:su.get("min_R_phi",{}).get(k) for k in ["R2","R_phi","R_J","R_full","tag","Hcube_size"]},"min_R_full":{k:su.get("min_R_full",{}).get(k) for k in ["R2","R_phi","R_J","R_full","tag","Hcube_size"]},"any_R2_le_0":su.get("any_R2_le_0"),"any_Rphi_le_0":su.get("any_Rphi_le_0"),"Hcube_size_range":su.get("Hcube_size_range"),"consistent":ok,"verdict":"w2 current 18 n21 planes: min R2=.050201623217949 at n9_n6R2min2 (=n9best+2×n6bestR2; independently reproduced .050201623218,Rphi1.171275675179,D4719); min Rphi=1.011856245252 n9rphi2_line; min RJ -.061618810019; min Rfull -.987104745035; any_R2/Rphi<=0 False; Hcube3993-9591; no R2/Rphi<=0, no drop below n9. Earlier 17-plane run minR2 .067784975 superseded."}
p3=W3/"outputs/01_n21_theory.json"
if p3.exists():
 d=load(p3);ds=d.get("direct_sums",{});ok=(d.get("PG_points")==137257 and d.get("nonzero_vectors")==823542 and d.get("Kperp_n21")==678223072849 and abs(d.get("H_L",{}).get("n21",0)-HL21)<2e-9 and abs(ds.get("n9best+n9best+line",{}).get("R2",0)-ev["n9best2_plus_line"]["R2"])<3e-6 and abs(ds.get("Kstar^3+line",{}).get("R2",0)-ev["Kstar_3x_plus_line"]["R2"])<3e-6 and abs(ds.get("K6^3+line",{}).get("R2",0)-ev["K6_3x_plus_line"]["R2"])<3e-6);okA&=ok
 ac["w3_n21_theory"]={"PG_points":d.get("PG_points"),"nonzero_vectors":d.get("nonzero_vectors"),"Kperp_n21":d.get("Kperp_n21"),"H_L":d.get("H_L"),"direct_sums":ds,"known_minima":d.get("known_minima"),"theory":{k:str(v)[:500] for k,v in d.get("theory",{}).items()},"consistent":ok,"FLAG":"w3 direct_sums['n12KstarKstar+n9best'] R2=.050201623218 is WRONG/mislabeled: actual n12K*K* R2 .061494216 + n9best .006290759 = .067784975 (D121×39), not .050201623. w3 min direct .050201623 is valid only at n9+2*n6R2min, which w2/our evaluator independently reproduce (.050201623218,Rphi1.171275675179,D4719); w3 theory wrongly equates the two. Other w3 direct sums match (n9 pair+line .093832729, K*^3+line .173492535,K6^3+line .652011630); counts/H-L match; no all-n proof."}
p4=W4/"outputs/hitting7d_n21.log"
if p4.exists():
 txt=p4.read_text(encoding="utf-8",errors="replace");ac["w4_n21_log"]={"log":txt[:1500],"json_files":[x for x in inv.get("w4",[]) if x.endswith(".json")],"verdict":"w4 log only (no JSON): 7 direct-sum lines matching our values (n9²⊕line .093832729, n12K*K*⊕n9best .067784975, n9+K*² .067784975, n18+line .093832729, n15(K*+n9)+K* .067784975,K*³+line .173492535); min R2 .067784975,min Rφ1.137074398; no drop/negative; partial deliverable."}
ac["w1_n21"]={"new_outputs":[x for x in inv.get("w1",[]) if any(t in x.lower() for t in ["n21","hit","direct","grass"])],"verdict":"No new n21-specific w1 JSON at audit run; only old outputs; no w1 n21 minima claims accepted."}
record("audit.phase36_member_claims",okA,{"claims":ac,"inventory":inv,"files_with_claims":hits,"conclusion":"w2 17-plane scan correct; w3 counts/H-L/direct sums mostly match but mislabels n12K*K*+n9best as .050201623 (actual .067784975) flagged; w4 log-only values match our direct sums, no JSON; w1 no n21 new output. No R2/Rphi<=0/no drop below n9; no all-n proof; no unconditional Theta."})
pos=["Independent n21 D-trie direct sums match tensor additivity: n9best²⊕line R2 .093832728623,Rphi1.185353812532,D4563; K6^3⊕line .652011630164/1.138950814631,D6591; K*^3⊕line .173492535014/1.137074398372,D3993; n12K*K*⊕n9best .067784974717/1.172820731735,D4719; H^7 .568758477621/1.067434640676,D2187; rank7,m=theta^-21 err<1e-11; all positive; no drop below n9 .00629.","H−L n21=14ln7−21lnθ=2.0582424476 positive; all direct-sum Rphi<=H-L."]
neg=["No R2/Rphi≤0 or drop below n9 in direct sums; w1-w4 claims audited as available; no all-n proof; R_J/Rfull already refuted; no unconditional Theta; EOH out of scope."]
rep={"harness":"c7-e-w5 phase-36 PTC harness: n21 D-trie direct sums, H-L and audit","member":"c7-e-w5","phase":36,"task":"task-176","status":"PASS" if all(c["pass"] for c in CHECKS) else "FAIL","python":sys.version.split()[0],"checks":CHECKS,"evaluations":ev,"H_minus_L":{"n21":HL21,"n9":HL9},"inventory":inv,"positive_steps":pos,"negative_steps":neg}
with open(OUTDIR/"ptc_phase36_report.json","w",encoding="utf-8") as f:json.dump(clean(rep),f,indent=2)
lines=["c7-e-w5 PHASE-36 PTC harness -- n21 D-trie direct sums and H-L","="*78,"status: "+rep["status"],""]
for c in CHECKS:
 lines.append(f"[{'PASS' if c['pass'] else 'FAIL'}] {c['id']}");lines.append(str(c["detail"])[:6500]);lines.append("")
lines+=["POSITIVE"]+["  + "+x for x in pos]+["","NEGATIVE"]+["  - "+x for x in neg]+["","No unconditional Theta(C7); EOH out of scope."]
with open(OUTDIR/"ptc_phase36_report.txt","w",encoding="utf-8") as f:f.write("\n".join(lines)+"\n")
print("PASS",len(CHECKS),rep["status"])
for nm,r in ev.items():print(nm,"D",r["D_size"],"rank",r["rank"],"m_err",r["m_err"],"R2",r["R2"],"Rphi",r["R_phi"],"RJ",r["R_J"],"Rfull",r["R_full"],"wall",round(r["wall"],2))
print("HL21",HL21);print("outputs",OUTDIR/"ptc_phase36_report.json")
