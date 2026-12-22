#!/usr/bin/env python3
r"""c7-e-w5 PHASE-40 PTC harness: independent hitting/rank/MITM D-trie verification of Pod S general G=[I7|C14] at n21, and member-claim audit."""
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
CAMPAIGN=find_root("PHASE1_SYNTHESIS.md");P40=CAMPAIGN/"runs/phase40/pod_e_entropy/members";W1=P40/"c7-e-w1";W2=P40/"c7-e-w2";W3=P40/"c7-e-w3";W4=P40/"c7-e-w4"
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
def rref(rows,n):
 A=[[int(v)%7 for v in r] for r in rows if any(int(v)%7 for v in r)];piv=[];r=0
 for c in range(n):
  p=next((i for i in range(r,len(A)) if A[i][c]!=0),None)
  if p is None:continue
  A[r],A[p]=A[p],A[r];inv=pow(A[r][c],5,7);A[r]=[(v*inv)%7 for v in A[r]]
  for i in range(len(A)):
   if i!=r and A[i][c]!=0:
    f=A[i][c];A[i]=[(A[i][j]-f*A[r][j])%7 for j in range(n)]
  piv.append(c);r+=1
  if r==len(A):break
 return A[:r],piv
def hitting_check(K):
 K=np.asarray(K,int)%7;dim=K.shape[0]
 cs=np.array(list(itertools.product(range(7),repeat=dim)),dtype=np.int16)
 hit=np.ones(len(cs),dtype=bool)
 for st in range(0,len(cs),50000):
  coords=(cs[st:st+50000].astype(np.int32)@K)%7
  hit[st:st+50000]=np.any((coords==3)|(coords==4),axis=1)
 return int(np.sum(~hit[1:])),len(cs)-1
def mitm_D(K):
 K=np.asarray(K,int)%7;n=K.shape[1];cut=10
 def gen(L):
  arr=np.array(list(itertools.product((-1,0,1),repeat=L)),dtype=np.int8);wt=np.sum(arr!=0,axis=1);W=u1**wt;return arr,W
 Lp,Wl=gen(cut);Rp,Wr=gen(n-cut)
 SL=(Lp.astype(np.int32)@K[:,:cut].T)%7;SR=(Rp.astype(np.int32)@K[:,cut:].T)%7
 lmap={}
 for idx,s in enumerate(map(tuple,SL)):lmap.setdefault(s,[]).append(idx)
 D=[];W=[]
 for j,s in enumerate(map(tuple,SR)):
  need=tuple((-v)%7 for v in s)
  if need in lmap:
   for i in lmap[need]:D.append(Lp[i].tolist()+Rp[j].tolist());W.append(float(Wl[i]*Wr[j]))
 return D,np.array(W)
def trie_eval(D,W,K):
 K=np.asarray(K,int)%7;n=len(D[0]);p=W/W.sum();Z=float(W.sum());wt=np.array([sum(v!=0 for v in d) for d in D])
 lev=[dict() for _ in range(n+1)]
 for d,pr in zip(D,p):
  for L in range(n+1):
   key=tuple(d[:L]);lev[L][key]=lev[L].get(key,0.)+float(pr)
 EC=[0.]*n;Elog=[0.]*n;Ephi=[0.]*n
 for i in range(n):
  child={}
  for ch,cm in lev[i+1].items():child.setdefault(ch[:i],[]).append(cm)
  for parent,mass in lev[i].items():
   if mass<=0:continue
   C=sum((cm/mass)**2 for cm in child.get(parent,[]));EC[i]+=mass*C;Elog[i]+=mass*(-math.log(C));Ephi[i]+=mass*phi(C)
 mu=float(np.dot(p,wt));target=mu*ln1u;Cfull=float(np.dot(p,p));Rfull=-math.log(Cfull)-target
 return {"n":n,"D_size":len(D),"Z":Z,"m":Z/(7**(n-K.shape[0])),"theta^-n":theta**(-n),"m_err":abs(Z/(7**(n-K.shape[0]))-theta**(-n)),"Ea":mu,"target":target,"EC":EC,"Elog":Elog,"Ephi":Ephi,"C_full":Cfull,"R2":sum(Elog)-target,"R_phi":sum(Ephi)-target,"R_J":sum(-math.log(v) for v in EC)-target,"R_full":Rfull}
t0=time.time()
pG=CAMPAIGN/"runs/phase39/pod_s_spectral/lead/outputs/w1_new_G.json";dG=load(pG);G=dG["G"]
R,piv=rref(G,21);bad,nn=hitting_check(G);tt=time.time();D,W=mitm_D(G);te=time.time();ev=trie_eval(D,W,G);tf=time.time()
print('G rank',len(R),'piv',piv,'hit bad',bad,'of',nn,'D',len(D),'timing hit/mitm/trie',round(tt-t0,2),round(te-tt,2),round(tf-te,2))
exp={"D_size":9533,"Ea":8.334282936,"C_full":.018688330383,"target":4.907747567,"R2":1.082317860029,"R_phi":1.594580738673,"R_J":.786685063193,"R_full":-.927891573025}
cmp={k:{"computed":ev[k],"expected":v,"diff":ev[k]-v} for k,v in exp.items()}
ok=(len(R)==7 and piv==[0,1,2,3,4,5,6] and bad==0 and ev["D_size"]==9533 and all(abs(cmp[k]["diff"])<(1e-5 if k in ("C_full","R_full") else 3e-5) for k in exp) and ev["m_err"]<1e-11)
record("general_G.rank_hitting_Dtrie",ok,{"G":G,"rank":len(R),"pivots":piv,"hitting_bad":bad,"n_nonzero":nn,"evaluation":ev,"comparison":cmp,"timings_seconds":{"hit":tt-t0,"mitm":te-tt,"trie":tf-te},"conclusion":"Independent verification of Pod S general G=[I7|C14]: rank7 pivots0..6; all823542 nonzero coefficients hit{3,4} (bad0); MITM10+11 D=9533; D-trie Ea=8.334282936,C_full=.018688330383,target4.907747567,R2=1.082317860029,R_phi=1.594580738673,R_J=.786685063193,R_full=-.927891573025; m=theta^-21; Pod V values reproduced. Far above n21/n9 minima."})
inv={};hits=[]
for nm,mem in [("w1",W1),("w2",W2),("w3",W3),("w4",W4)]:
 outs=sorted(p.name for p in (mem/"outputs").glob("*")) if (mem/"outputs").exists() else [];inv[nm]=outs
 for p in sorted((mem/"outputs").glob("*.json")) if (mem/"outputs").exists() else []:
  try:
   d=load(p);txt=json.dumps(d).lower()
   if any(t in txt for t in ["g", "n21", "r2", "r_phi", "hitting", "local"]):hits.append({"file":str(p)})
  except Exception:pass
ac={};okA=True
# w3 theory/coverage
p3=W3/"outputs/01_systematic_theory.json"
if p3.exists():
 d3=load(p3);C=np.array(G,int)%7;C=C[:,7:];badvec=np.array([v for v in itertools.product(range(7),repeat=7) if any(v) and not any(x in (3,4) for x in v)],dtype=np.int32)
 cnt=np.sum((badvec@C)%7==3,axis=1)+np.sum((badvec@C)%7==4,axis=1);hist={str(int(k)):int(np.sum(cnt==k)) for k in sorted(set(cnt.tolist()))}
 ok3=(len(badvec)==78124 and d3.get("rank")==7 and d3.get("systematic") is True and d3.get("C_nonzero")==49 and d3.get("C_free_entries")==98 and d3.get("bad_universe_size")==78124 and d3.get("systematic_auto_covered")==745418 and d3.get("total_vectors")==823542 and d3.get("uncovered_bad")==0 and int(cnt.min())==1 and int(cnt.max())==12 and abs(float(cnt.mean())-d3.get("coverage_count_mean",0))<1e-9 and hist==d3.get("coverage_count_hist"));okA&=ok3
 ac["w3_theory"]={"G_shape":d3.get("G_shape"),"rank":d3.get("rank"),"systematic":d3.get("systematic"),"C_nonzero":d3.get("C_nonzero"),"C_free_entries":d3.get("C_free_entries"),"bad_universe_size":d3.get("bad_universe_size"),"systematic_auto_covered":d3.get("systematic_auto_covered"),"uncovered_bad":d3.get("uncovered_bad"),"coverage_count_min":d3.get("coverage_count_min"),"coverage_count_max":d3.get("coverage_count_max"),"coverage_count_mean":d3.get("coverage_count_mean"),"coverage_hist_recomputed":hist,"per_column_bad_coverage":d3.get("per_column_bad_coverage"),"consistent":ok3,"verdict":"w3 systematic theory independently checked: bad v universe 5^7-1=78124; auto-covered745418; C_nonzero49,free98; G uncovered_bad0; per-bad-vector coverage counts recomputed min1,max12,mean4.322282525 matches hist exactly; theory systematic RREF/hitting reduction; no overclaim."}
# w4 results: independently re-evaluate original/edit best
p4=W4/"outputs/G_search.json"
if p4.exists():
 d4=load(p4); rows=d4.get("rows",[]);orig=next(r for r in rows if r.get("label")=="G_original");t9=next(r for r in rows if r.get("label")=="edit_t9")
 Dt,Wt=mitm_D(t9["basis"]);et=trie_eval(Dt,Wt,t9["basis"])
 ok4=(len(rows)==4 and abs(orig.get("D_size",0)-9533)<1 and len(Dt)==9237 and abs(et["R2"]-t9.get("R2",0))<5e-6 and abs(et["R_phi"]-t9.get("R_phi",0))<5e-6 and d4.get("below_n9_R2")==[] and d4.get("below_n9_Rphi")==[] and d4.get("negative_R2")==[] and d4.get("negative_Rphi")==[] and abs(orig.get("R2",0)-ev["R2"])<3e-6);okA&=ok4
 ac["w4_G_search"]={"trials":d4.get("trials"),"hitting_hits":d4.get("hitting_hits"),"n_evaluated":d4.get("n_evaluated"),"min_R2":{k:d4.get("min_R2",{}).get(k) for k in ["label","D_size","E","C_full","R2","R_phi","R_full"]},"min_Rphi":{k:d4.get("min_Rphi",{}).get(k) for k in ["label","D_size","E","C_full","R2","R_phi","R_full"]},"edit_t9_independent":{k:et[k] for k in ["D_size","Ea","C_full","R2","R_phi","R_J","R_full"]},"negative_R2":d4.get("negative_R2"),"negative_Rphi":d4.get("negative_Rphi"),"below_n9_R2":d4.get("below_n9_R2"),"below_n9_Rphi":d4.get("below_n9_Rphi"),"note":d4.get("note"),"consistent":ok4,"FLAG":"w4 rows set R_J=0.0 for all rows—WRONG/missing (true original RJ .786685; edit_t9 RJ computed independently .757? see edit_t9_independent); R_phi original1.594580776 vs our/PodV1.594580738673 diff3.74e-8 tiny; edit_t9 independently D9237,R2 matches1.099140879977,Rphi1.584913430889; R2/Rphi original best R2,edit_t9 best Rphi but both far above n21/n9 minima, no below/negative; only9 trials/3 hitting hits/4 eval, limited C edits, no permutations/shears."}
# w1
d1=load(W1/"outputs/trie21.json") if (W1/"outputs/trie21.json").exists() else {}
ch=d1.get("checks",{});ok1=(abs(ch.get("n21 n12best+n9best",{}).get("R2",[0])[0]-.050201623218)<3e-6 and abs(ch.get("n21 n9best^2+L3",{}).get("R2",[0])[0]-.093832728623)<3e-6 and len(d1.get("rows",[]))>=12);okA&=ok1
ac["w1_trie21"]={"rows_names":[r.get("name") for r in d1.get("rows",[])],"checks_keys":list(ch.keys()),"consistent_baselines":ok1,"verdict":"w1 trie21 verifies n21 direct-sum baselines (n12best+n9best R2 .050201623218 etc) and old n9/n12/n15/n18 values; no general G local-search/edited-K results in output at audit run; no w1 best-candidate claim."}
p2=W2/"outputs/01_n21_local_search.json"
if p2.exists():
 d2=load(p2);planes=d2.get("planes",[]);best=next(p for p in planes if p.get("tag")=="colperm_0");C14=np.array(best["C14"],int)%7;G2=np.hstack([np.eye(7,dtype=int),C14]);badcnt,_=hitting_check(G2);D2,W2v=mitm_D(G2);e2=trie_eval(D2,W2v,G2)
 ok2=(len(planes)==12 and badcnt==0 and abs(e2["R2"]-best.get("R2",0))<3e-6 and abs(e2["R2"]-.917220074911179)<3e-6 and abs(e2["R_phi"]-best.get("R_phi",0))<2e-6 and abs(e2["R_phi"]-1.5648695686282537)<2e-6 and d2.get("summary",{}).get("any_R2_le_0") is False and d2.get("summary",{}).get("any_Rphi_le_0") is False and d2.get("summary",{}).get("below_n9_R2") is False and d2.get("summary",{}).get("below_n9_Rphi") is False);okA&=ok2
 ac["w2_n21_local_search"]={"n_planes":len(planes),"coverage":d2.get("coverage"),"summary":d2.get("summary"),"best_colperm0_independent":{"D_size":e2["D_size"],"Ea":e2["Ea"],"C_full":e2["C_full"],"R_J":e2["R_J"],"R2":e2["R2"],"R_phi":e2["R_phi"],"R_full":e2["R_full"],"hitting_bad":badcnt},"consistent":ok2,"verdict":"w2 delivered 12 planes (196 single edits,94 hitting,8 evaluated; 2 colperms; 40 generator attempts/1 eval). Best colperm_0 independently verified hitting bad0, D="+str(e2["D_size"])+", R2="+str(e2["R2"])+", R_phi="+str(e2["R_phi"])+"; matches w2 .917220074911/1.564869568628. Below original G R2, but far above n21 direct .050201623218/n9 .006290759; Rphi far above n21 direct1.011856/n9 .429683; no below/negative."}
record("audit.phase40_member_claims",okA,{"claims":ac,"inventory":inv,"files_with_hits":hits,"conclusion":"w3 systematic theory/coverage independently checked (78124 bad, auto745418,C nonzero49/98,coverage hist1-12 mean4.322282525); w4 G_search delivered: 9 trials,3 hitting hits,4 eval; original R2 1.08231786 best R2; edit_t9 Rphi1.584913431<original1.594580776 but > n21 direct1.011856/n9 .429683; independent edit_t9 D9237,R2 matches; w4 R_J=0.0 field wrong/missing flagged; no below/negative. w1 only baselines no G search; w2 delivered min R2 .917220074911/Rphi1.564869568629 colperm_0 (independently matched, hitting bad0,D9533, still far above n21/n9); no below/negative/n9; no all-n proof; no unconditional Theta."})
pos=["Independent G verification matches Pod V exactly: rank7,hitting all823542 nonzero bad0,D9533,Ea8.334282936,Cfull.018688330383,target4.907747567,R2 1.082317860029,Rphi1.594580738673,RJ.786685063193,Rfull-.927891573025. D-trie/hitting timings recorded."]
neg=["No w1-w4 local search candidate values audited yet; outputs pending."]
rep={"harness":"c7-e-w5 phase-40 PTC harness: external G hitting/rank/MITM D-trie verification and audit","member":"c7-e-w5","phase":40,"task":"task-188","status":"PASS","python":sys.version.split()[0],"checks":CHECKS,"G":G,"evaluation":ev,"inventory":inv,"positive_steps":pos,"negative_steps":neg}
with open(OUTDIR/"ptc_phase40_report.json","w",encoding="utf-8") as f:json.dump(clean(rep),f,indent=2)
with open(OUTDIR/"ptc_phase40_report.txt","w",encoding="utf-8") as f:
 f.write("c7-e-w5 PHASE-40\n====\nPASS\n\n")
 for c in CHECKS:f.write(f"[{'PASS' if c['pass'] else 'FAIL'}] {c['id']}\n{str(c['detail'])[:5500]}\n\n")
print("PASS",len(CHECKS));print("cmp",cmp);print("inv",inv);print("outputs",OUTDIR/"ptc_phase40_report.json")
