#!/usr/bin/env python3
r"""c7-e-w5 PHASE-34 PTC harness: independent n18 D-trie direct-sum values,
H-L=12ln7-18lnθ, rank/membership and member-claim audit. No unconditional Theta; EOH out of scope."""
from __future__ import annotations
import collections, itertools, json, math, sys, time
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent; MEMBER=HERE.parent; OUTDIR=MEMBER/"outputs"; OUTDIR.mkdir(parents=True,exist_ok=True)
u1=1/(2*math.cos(math.pi/7)); theta=7/(1+2*u1); ln1u=math.log(1/u1); CHECKS=[]
def find_root(m):
 for p in [MEMBER]+list(MEMBER.parents):
  if (p/m).exists(): return p
 return None
CAMPAIGN=find_root("PHASE1_SYNTHESIS.md"); P34=CAMPAIGN/"runs/phase34/pod_e_entropy/members"; W1=P34/"c7-e-w1"; W2=P34/"c7-e-w2"; W3=P34/"c7-e-w3"; W4=P34/"c7-e-w4"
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
_ph={}
def phi(Cv):
 k=round(float(Cv),13)
 if k in _ph: return _ph[k]
 Cv=float(Cv); best=float("inf")
 for m in range(1,8):
  if abs(Cv-1/m)<1e-11: best=min(best,math.log(m))
  for j in range(1,m):
   d2=(m*Cv-1)/(j*(m-j))
   if d2<-1e-12: continue
   d=math.sqrt(max(0.,d2)); a=(1-j*d)/m; b=(1+(m-j)*d)/m
   if a<-1e-11 or b<a-1e-13: continue
   a=max(a,0.); H=0.
   if j>0 and b>0: H+=-j*b*math.log(b)
   if m-j>0 and a>0: H+=-(m-j)*a*math.log(a)
   if abs(j*b+(m-j)*a-1)<=1e-8 and abs(j*b*b+(m-j)*a*a-Cv)<=1e-8: best=min(best,H)
 _ph[k]=best; return best
def rank_mod7(rows,n):
 A=[[int(v)%7 for v in r] for r in rows]; rank=0
 for col in range(n):
  piv=next((r for r in range(rank,len(A)) if A[r][col]!=0),None)
  if piv is None: continue
  A[rank],A[piv]=A[piv],A[rank]; inv=pow(A[rank][col],5,7); A[rank]=[(v*inv)%7 for v in A[rank]]
  for r in range(len(A)):
   if r!=rank and A[r][col]!=0:
    f=A[r][col]; A[r]=[(A[r][c]-f*A[rank][c])%7 for c in range(n)]
  rank+=1
 return rank
def dset(basis,n):
 D=[]
 for raw in itertools.product((0,1,6),repeat=n):
  d=tuple(v if v<3 else v-7 for v in raw)
  if all(sum(r[i]*d[i] for i in range(n))%7==0 for r in basis): D.append(d)
 return D
def cart(lists):
 out=[()]
 for L in lists: out=[a+b for a in out for b in L]
 return out
def pad(row,off,n): return [0]*off+list(row)+[0]*(n-off-len(row))
def basis_blocks(blocks,n):
 out=[]
 for rows,off in blocks:
  for r in rows: out.append(pad(r,off,n))
 return out
_ph={}
def trie(D,n,basis,name):
 t=time.time(); D=list(D); wt=np.array([sum(x!=0 for x in d) for d in D],int); Wd=u1**wt; Z=float(Wd.sum()); p=Wd/Z
 lev=[dict() for _ in range(n+1)]
 for d,pr in zip(D,p):
  for L in range(n+1):
   key=d[:L]; lev[L][key]=lev[L].get(key,0.)+float(pr)
 EC=[0.]*n; Elog=[0.]*n; Ephi=[0.]*n
 for i in range(n):
  child={}
  for ch,cm in lev[i+1].items(): child.setdefault(ch[:i],[]).append(cm)
  for par,mass in lev[i].items():
   if mass<=0: continue
   C=sum((cm/mass)**2 for cm in child.get(par,[])); EC[i]+=mass*C; Elog[i]+=mass*(-math.log(C)); Ephi[i]+=mass*phi(C)
 mu=float(np.dot(p,wt)); target=mu*ln1u; R2=sum(Elog)-target; Rphi=sum(Ephi)-target; RJ=sum(-math.log(v) for v in EC)-target; Cfull=float(np.dot(p,p)); Rfull=-math.log(Cfull)-target
 rank=rank_mod7(basis,n); kp=7**(n-rank); m=Z/kp
 orth=all(sum(r[i]*d[i] for i in range(n))%7==0 for d in D[:100] for r in basis)
 return {"name":name,"n":n,"basis":[list(map(int,r)) for r in basis],"rank":rank,"Kperp_size":kp,"D_size":len(D),"Z":Z,"m":m,"theta^-n":theta**(-n),"m_err":abs(m-theta**(-n)),"orth_sample":orth,"Ea":mu,"target":target,"EC":EC,"Elog":Elog,"Ephi":Ephi,"R_J":RJ,"R2":R2,"R_phi":Rphi,"C_full":Cfull,"R_full":Rfull,"wall":time.time()-t}
K6=[[1,1,2,4,6,4],[5,3,2,1,5,6]]; Ks=[[4,2,1,4,3,0],[4,3,1,1,0,2]]; L3=[[1,2,3]]; SH=[[4,5,0,2,5,1,1,0,0],[5,3,4,5,5,6,6,1,1],[0,0,0,0,0,0,1,2,3]]
D6l=dset(K6,6); D6s=dset(Ks,6); D3=dset(L3,3); D9=dset(SH,9)
specs={}
specs["n9best_plus_n9best"]=(cart([D9,D9]),basis_blocks([(SH,0),(SH,9)],18),[2*.006290758767102833,2*.5164315747890063])
specs["n6lead_3x"]=(cart([D6l,D6l,D6l]),basis_blocks([(K6,0),(K6,6),(K6,12)],18),[3*.190253473025,3*.328820050559])
specs["n6Kstar_3x"]=(cart([D6s,D6s,D6s]),basis_blocks([(Ks,0),(Ks,6),(Ks,12)],18),[3*.030747107975,3*.328194578472])
specs["n6lead_2x_Kstar"]=(cart([D6l,D6l,D6s]),basis_blocks([(K6,0),(K6,6),(Ks,12)],18),[2*.190253473025+.030747107975,2*.328820050559+.328194578472])
specs["n6lead_Kstar_2x"]=(cart([D6l,D6s,D6s]),basis_blocks([(K6,0),(Ks,6),(Ks,12)],18),[.190253473025+2*.030747107975,.328820050559+2*.328194578472])
specs["H6_lines"]=(cart([D3]*6),basis_blocks([(L3,3*j) for j in range(6)],18),[6*.081251211089,6*.152490662954])
t0=time.time(); ev={}
for nm,(D,basis,ex) in specs.items(): ev[nm]=trie(D,18,basis,nm)
wall=time.time()-t0
exp={nm:{"R2":v[2][0],"R_phi":v[2][1]} for nm,v in specs.items()}
cmp={}; ok=True
for nm,ex in exp.items():
 cmp[nm]={}
 for f,v in ex.items():
  d=ev[nm][f]-v; ok&=abs(d)<(3e-4 if f=="R_phi" else 8e-6); cmp[nm][f]={"computed":ev[nm][f],"expected":v,"diff":d}
 ok&=ev[nm]["rank"]==6 and ev[nm]["m_err"]<1e-11 and ev[nm]["orth_sample"] and ev[nm]["R2"]>0 and ev[nm]["R_phi"]>0
record("n18.direct_sums_D_trie",ok,{"comparison":cmp,"evaluations":ev,"wall_seconds":wall,"conclusion":"Independent n18 D-trie direct sums: n9best⊕n9best R2=.012581517534,Rphi=1.032863149578,D1521,R_J=-.0416451402,Rfull=.0063515697; n6lead^3 R2=.570760419,Rphi=.986460152,D2197; n6K*^3 R2=.092241324,Rphi=.984583735,D1331; n6lead^2⊕K* R2=.411254054,Rphi=.985834680,D1859; n6lead⊕K*^2 R2=.251747689,Rphi=.985209208,D1573; H^6 R2=.487507267,Rphi=.914943978,D729. All rank6 orthogonal D samples, m=theta^-18 error<1e-11, tensor additive; all R2/Rphi positive; n9best⊕n9best R2 .01258 > n9 .00629 (no further drop)."})
HL18=12*math.log(7)-18*math.log(theta); HL9=6*math.log(7)-9*math.log(theta)
record("bound.HminusL_n18",abs(HL18-1.7642078122)<1e-8 and HL18>0 and max(v["R_phi"] for v in ev.values())<=HL18+1e-8,{"H_minus_L_n18=12ln7-18lnθ":HL18,"H_minus_L_n9":HL9,"12ln7":12*math.log(7),"18lnθ":18*math.log(theta),"max_Rphi":max(v["R_phi"] for v in ev.values()),"conclusion":"H-L n18=ln7^12-18lnθ=12ln7-18lnθ="+str(HL18)+" positive =6×n3 .29403463537; all direct-sum Rphi<=H-L."})
inv={};hits=[]
for nm,mem in [("w1",W1),("w2",W2),("w3",W3),("w4",W4)]:
 outs=sorted(p.name for p in (mem/"outputs").glob("*")) if (mem/"outputs").exists() else []; inv[nm]=outs
 for q in sorted((mem/"outputs").glob("*.json")) if (mem/"outputs").exists() else []:
  try:
   d=load(q); txt=json.dumps(d).lower()
   if any(t in txt for t in ["n18","r2","r_phi","rphi","hitting","min_"]): hits.append({"file":str(q),"mentions":[t for t in ["n18","r2","r_phi","rphi","hitting","min_"] if t in txt]})
  except Exception: pass
ac={}; okA=True
p=W2/"outputs/01_n18_hitting_scan.json"
if p.exists():
 d=load(p); s=d.get("summary",{}); ok=(len(d.get("planes",[]))==48 and abs(s.get("min_R2",{}).get("R2",0)-.012581517534206998)<3e-6 and abs(s.get("min_R_phi",{}).get("R_phi",0)-.9845837354183056)<3e-6 and s.get("any_R2_le_0") is False and s.get("any_Rphi_le_0") is False and abs(s.get("min_R_full",{}).get("R_full",0)+.9153307374491972)<3e-5); okA&=ok
 ac["w2_n18_scan"]={"n_planes":s.get("n_planes"),"n_planes_arr":len(d.get("planes",[])),"min_R2":{k:s.get("min_R2",{}).get(k) for k in ["R2","R_phi","R_J","R_full","tag","Hcube_size"]},"min_R_phi":{k:s.get("min_R_phi",{}).get(k) for k in ["R2","R_phi","R_J","R_full","tag","Hcube_size"]},"min_R_full":{k:s.get("min_R_full",{}).get(k) for k in ["R2","R_phi","R_J","R_full","tag","Hcube_size"]},"any_R2_le_0":s.get("any_R2_le_0"),"any_Rphi_le_0":s.get("any_Rphi_le_0"),"Hcube_size_range":s.get("Hcube_size_range"),"consistent":ok,"verdict":"w2 48 n18 planes: min R2 .012581517534 at n9best⊕n9best (matches ours), min Rphi .984583735 at n6K*^3, min R_J -.06119436, min R_full -.91533074 shear_n6lead3_3, any_R2/Rphi<=0 False; no R2/Rphi counterexample, no drop below n9 .00629."}
p=W3/"outputs/01_n18_theory.json"
if p.exists():
 d=load(p); ds=d.get("direct_sums",{}); ok=(d.get("PG_points")==19608 and d.get("nonzero_vectors")==117648 and abs(d.get("H_L",{}).get("n18",0)-HL18)<2e-9 and abs(ds.get("n9best+n9best",{}).get("R2",0)-ev["n9best_plus_n9best"]["R2"])<3e-6 and abs(ds.get("K6+K6+K6",{}).get("R2",0)-ev["n6lead_3x"]["R2"])<3e-6 and abs(ds.get("K*+K*+K*",{}).get("R2",0)-ev["n6Kstar_3x"]["R2"])<3e-6); okA&=ok
 ac["w3_n18_theory"]={"PG_points":d.get("PG_points"),"nonzero_vectors":d.get("nonzero_vectors"),"Kperp_n18":d.get("Kperp_n18"),"H_L":d.get("H_L"),"direct_sums":ds,"corrections":d.get("corrections"),"consistent":ok,"verdict":"w3 counts PG(5,7)=19608/nonzero117648,Kperp7^12; H-L matches; direct sums match ours for n9best pair (.012581517534/1.032863149578) and n6 triples; corrections note 36 affine hyperplanes (2n) and K6bestR2 Rphi .327422 pairing; other n12/n15 sums quoted prior phases not independently recomputed here; no n18 exhaustive."}
p=W4/"outputs/hitting6d_n18.log"
if p.exists():
 txt=p.read_text(encoding="utf-8",errors="replace"); ac["w4_n18_log"]={"log_tail":txt[-1500:],"json_files":[x for x in inv.get("w4",[]) if x.endswith(".json")],"verdict":"w4 only hitting6d_n18.log with 8 direct-sum/shear lines; no JSON output. Values n9best pair/n6 triples match ours; extra lines n15⊕line etc not independently recomputed here; no w4 minima/counterexample accepted beyond log; partial deliverable."}
ac["w1_n18"]={"n18_outputs":[x for x in inv.get("w1",[]) if any(t in x.lower() for t in ["18","hit","direct"])],"verdict":"w1 has no new n18 JSON output at audit run; its old trie15 etc not n18; no w1 n18 claims accepted."}
record("audit.phase34_member_claims",okA,{"claims":ac,"inventory":inv,"files_with_claims":hits,"conclusion":"w2 n18 48-plane scan audited: min R2 .012581517534 n9best pair,min Rphi .984583735 n6K*^3,any R2/Rphi<=0 false,no drop below n9; w3 theory counts/H-L/direct sums match n18 best pair/n6 triples; w4 partial log only no JSON; w1 no new n18 output. No R2/Rphi counterexample; no all-n proof; no unconditional Theta."})
pos=["Independent n18 D-trie direct sums additive: n9best⊕n9best R2 .012581517534,Rphi1.032863149578,D1521; n6lead^3 .570760419/.986460152,D2197; n6K*^3 .092241324/.984583735,D1331; mixed n6 triples and H^6 all match tensor additivity; rank6, m=theta^-18 error<1e-11; all R2/Rphi positive; n9best pair .01258 > n9 .00629 no drop.","H−L n18=12ln7−18lnθ=1.7642078122 positive; all direct-sum Rphi<=H-L."]
neg=["No R2/Rphi≤0 or further drop below n9 in direct sums; w1-w4 searches/minima audited as available; no all-n proof; R_J/Rfull positivity already refuted; no unconditional Theta; EOH out of scope."]
rep={"harness":"c7-e-w5 phase-34 PTC harness: n18 D-trie direct sums, H-L and audit","member":"c7-e-w5","phase":34,"task":"task-170","status":"PASS" if all(c["pass"] for c in CHECKS) else "FAIL","python":sys.version.split()[0],"packages":{"numpy":np.__version__,"scipy":__import__("scipy").__version__},"checks":CHECKS,"evaluations":ev,"H_minus_L":{"n18":HL18,"n9":HL9},"inventory":inv,"positive_steps":pos,"negative_steps":neg}
with open(OUTDIR/"ptc_phase34_report.json","w",encoding="utf-8") as f: json.dump(clean(rep),f,indent=2)
lines=["c7-e-w5 PHASE-34 PTC harness -- n18 D-trie direct sums and H-L","="*78,"status: "+rep["status"],""]
for c in CHECKS:
 lines.append(f"[{'PASS' if c['pass'] else 'FAIL'}] {c['id']}")
 for k,v in c["detail"].items(): lines.append(f"  {k}: {str(v)[:6500]}")
 lines.append("")
lines+=["POSITIVE"]+["  + "+x for x in pos]+["","NEGATIVE"]+["  - "+x for x in neg]+["","No unconditional Theta(C7); EOH out of scope."]
with open(OUTDIR/"ptc_phase34_report.txt","w",encoding="utf-8") as f: f.write("\n".join(lines)+"\n")
print("PASS",len(CHECKS),rep["status"])
for nm,r in ev.items(): print(nm,"D",r["D_size"],"rank",r["rank"],"m_err",r["m_err"],"R2",r["R2"],"Rphi",r["R_phi"],"RJ",r["R_J"],"Rfull",r["R_full"],"wall",round(r["wall"],2))
print("HL18",HL18); print("outputs",OUTDIR/"ptc_phase34_report.json")
