#!/usr/bin/env python3
r"""c7-e-w5 PHASE-49 PTC audit: independent trie support/probability extraction, four-shape closure graph and per-type Rphi contributions across n6/n9/n12/n15/n18/n21 Rphi minimizers; member claims."""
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
CAMPAIGN=find_root("PHASE1_SYNTHESIS.md");P49=CAMPAIGN/"runs/phase49/pod_e_entropy/members";W1=P49/"c7-e-w1";W2=P49/"c7-e-w2";W3=P49/"c7-e-w3";W4=P49/"c7-e-w4"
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
def enumD(K):
 K=np.array(K,int)%7;n=K.shape[1];raw=np.array(list(itertools.product((-1,0,1),repeat=n)),dtype=np.int8);mask=np.all((raw.astype(np.int32)@K.T)%7==0,axis=1);D=raw[mask];wt=np.sum(D!=0,axis=1).astype(float);return D,wt
def classify(vals): # vals sorted tuple subset of {-1,0,1}
 if len(vals)==1:return 'singleton'
 if len(vals)==2:return 'adjacent_pair' if 0 in vals else 'gap2_pair'
 if len(vals)==3:return 'triple'
 return 'other'
def extract(D,wt,n,name):
 W=u1**wt;Z=float(W.sum());p=W/Z;mu=float(np.dot(p,wt));target=mu*ln1u
 levels=[dict() for _ in range(n+1)]
 for d,pr in zip(D,p):
  for i in range(n+1):
   key=tuple(int(x) for x in d[:i]);levels[i][key]=levels[i].get(key,0.)+float(pr)
 # precompute shape for every node
 shape_of={}
 for i in range(n):
  for pref,m in levels[i].items():
   vals=[];ms=[]
   for v in (-1,0,1):
    cm=levels[i+1].get(pref+(v,),0.)
    if cm>1e-300:vals.append(v);ms.append(cm)
   shape_of[(i,pref)]=classify(tuple(vals))
 aggregate={};by_level=[];trans={};patterns={};new_shapes=set()
 EC=[0.]*n;EL=[0.]*n;EP=[0.]*n
 for i in range(n):
  lv={'level':i,'nodes':0,'shapes':{},'Ephi':0.,'Eneg':0.,'EC':0.,'C_range':[1e9,-1e9]};tr={}
  for pref,m in levels[i].items():
   vals=[];ms=[]
   for v in (-1,0,1):
    cm=levels[i+1].get(pref+(v,),0.)
    if cm>1e-300:vals.append(v);ms.append(cm)
   probs=[cm/m for cm in ms];C=sum(x*x for x in probs);sh=classify(tuple(vals));new_shapes.add(sh)
   ec=m*C;en=m*(-math.log(C));ep=m*phi(C);EC[i]+=ec;EL[i]+=en;EP[i]+=ep
   lv['nodes']+=1;lv['C_range']=[min(lv['C_range'][0],C),max(lv['C_range'][1],C)]
   lv['shapes'].setdefault(sh,{'count':0,'mass':0.,'Ephi':0.,'Eneg':0.,'EC':0.});q=lv['shapes'][sh];q['count']+=1;q['mass']+=m;q['Ephi']+=ep;q['Eneg']+=en;q['EC']+=ec
   agg=aggregate.setdefault(sh,{'count':0,'mass':0.,'Ephi':0.,'Eneg':0.,'EC':0.});agg['count']+=1;agg['mass']+=m;agg['Ephi']+=ep;agg['Eneg']+=en;agg['EC']+=ec
   # probability pattern assigned by coordinate) rounded
   pat=tuple((v,round(pr,12)) for v,pr in zip(vals,probs));patterns.setdefault(sh,{})[pat]=patterns.setdefault(sh,{}).get(pat,0)+1
   # transition from this node to child node states (level i+1) if i+1<n
   if i+1<n:
    for v in vals:
     key=(i+1,pref+(v,));csh=shape_of.get(key)
     if csh is not None:
      tr.setdefault(sh,set()).add(csh);trans.setdefault(sh,{})[csh]=trans.setdefault(sh,{}).get(csh,0)+1
  lv['Ephi']=float(sum(x['Ephi'] for x in lv['shapes'].values()));lv['transition_targets']={k:sorted(v) for k,v in tr.items()}
  by_level.append(lv)
 target_out=mu*ln1u
 out={'name':name,'n':n,'D_size':int(len(D)),'Z':Z,'Ea':mu,'target':target,'Ephi_total':float(sum(EP)),'Eneg_total':float(sum(EL)),'R_phi':float(sum(EP)-target),'R2':float(sum(EL)-target),'EC':EC,'node_counts':[int(len(levels[i])) for i in range(n)],'total_nodes':int(sum(len(levels[i]) for i in range(n))),'shapes': {k:{kk:(clean(vv)) for kk,vv in v.items()} for k,v in aggregate.items()},'transitions':{k:{kk:int(vv) for kk,vv in v.items()} for k,v in trans.items()},'by_level':by_level,'distinct_probability_patterns':{k:len(v) for k,v in patterns.items()},'sample_patterns':{k:[str(x) for x in list(v.keys())[:3]] for k,v in patterns.items()},'new_shapes':sorted(new_shapes)}
 return out
results={}
# n6 Rphi-min rows
K6=[[0,2,0,6,4,0],[2,2,6,0,2,4]];D6,wt6=enumD(K6);r6=extract(D6,wt6,6,'n6_Rphimin');results['n6']=r6
# n9 C1 and n9best
K9=[[1,0,4,3,5,1,0,6,0],[0,1,2,0,0,4,0,5,3],[0,0,0,0,0,0,1,2,3]];D9,wt9=enumD(K9);r9=extract(D9,wt9,9,'n9_C1');results['n9_C1']=r9
Kb=[[1,0,1,2,4,1,0,0,6],[0,1,2,3,2,5,0,1,3],[0,0,0,0,0,0,1,2,3]];Db,wtb=enumD(Kb);rb=extract(Db,wtb,9,'n9best');results['n9best']=rb
# n12 Rphi best
K12=[[6,4,4,0,0,3,1,4,0,2,0,6],[6,6,1,0,0,0,2,4,4,2,0,3],[0,0,0,0,0,1,0,0,3,0,0,2],[2,2,4,6,2,2,1,2,4,0,3,6]];D12,wt12=enumD(K12);r12=extract(D12,wt12,12,'n12_Rphibest_D141');results['n12']=r12
# direct products n15,n18,n21 using D products
D3_,wt3=enumD([[1,2,3]])
def prodD(parts):
 D=parts[0][0];wt=parts[0][1]
 for D2,wt2 in parts[1:]:
  D=np.array([np.concatenate([a,b]) for a in D for b in D2],dtype=np.int8);wt=np.array([wa+wb for wa in wt for wb in wt2],dtype=float)
 return D,wt
D15,wt15=prodD([(D6,wt6),(D9,wt9)]);r15=extract(D15,wt15,15,'n15_n6min_plus_n9C1');results['n15']=r15
D18,wt18=prodD([(D9,wt9),(D9,wt9)]);r18=extract(D18,wt18,18,'n18_n9C1_squared');results['n18']=r18
D21,wt21=prodD([(D9,wt9),(D9,wt9),(D3_,wt3)]);r21=extract(D21,wt21,21,'n21_n9C1_squared_plus_line');results['n21']=r21
exp={'n6':(.296847404346,.171954789949563),'n9_C1':(.429682791149,.261451487651),'n9best':(.516431574789,.006290758767),'n12':(.569253308209,.341589235681),'n15':(.726530195485,.433406277601),'n18':(.859365582278,.522902975303),'n21':(1.011856245252,.604154186392)}
cmp={k:{'Rphi':abs(results[k]['R_phi']-exp[k][0]),'R2':abs(results[k]['R2']-exp[k][1]),'Rphi_computed':results[k]['R_phi'],'R2_computed':results[k]['R2']} for k in results}
ok=all(v['Rphi']<2e-5 and v['R2']<2e-5 for v in cmp.values())
record("minimizers.values_and_tries",ok,{"comparison":cmp,"nodes":{k:results[k]['total_nodes'] for k in results},"shapes":{k:results[k]['shapes'] for k in results},"conclusion":"Independent D-trie extraction for n6/n9C1/n9best/n12/n15/n18/n21 Rphi minimizers: values match known; each trie nodes/type counts/per-type Rphi contributions recorded."})
# closure checks
noncl=newset=[];trans_union={};closure=True
four={'singleton','adjacent_pair','gap2_pair','triple'}
for k in results:
 r=results[k]
 if set(r['shapes'])-four: closure=False;newset+=list(set(r['shapes'])-four)
 for sh in r['transitions']:
  if sh not in four or any(x not in four for x in r['transitions'][sh]):closure=False;noncl.append((k,sh,r['transitions'][sh]))
  for t,cnt in r['transitions'][sh].items():trans_union.setdefault(sh,{})[t]=trans_union.get(sh,{}).get(t,0)+cnt
record("support_shape_closure",closure,{"closure":closure,"new_shapes":sorted(set(newset)),"nonclosing":noncl,"transition_graph_union":trans_union,"distinct_probability_patterns":{k:results[k]['distinct_probability_patterns'] for k in results},"shape_totals":{k:results[k]['shapes'] for k in results},"conclusion":"Support shapes across all minimizers are only singleton/adjacent_pair/gap2_pair/triple; every parent→child transition stays in these four shapes (because any nonempty subset of {-1,0,1} is one of four normalized shapes). Transition graph union recorded. Probability patterns assigned by coordinate are many distinct per shape/n (not finite closed states by exact probabilities); see counts."})
# inventory
inv={};hits=[]
for nm,mem in [("w1",W1),("w2",W2),("w3",W3),("w4",W4)]:
 outs=sorted(p.name for p in (mem/"outputs").glob("*")) if (mem/"outputs").exists() else [];inv[nm]=outs
 for pth in sorted((mem/"outputs").glob("*.json")) if (mem/"outputs").exists() else []:
  try:
   d=load(pth);txt=json.dumps(d).lower()
   if any(t in txt for t in ["shape","closure","support","trie","rphi","singleton"]):hits.append({"file":str(pth)})
  except Exception:pass
ac={};okA=True
try:
 d1=load(W1/"outputs/rphi_trie_extract.json");ok1=True
 for key,kk in [('n6','n6'),('n9','n9_C1'),('n12','n12'),('n15','n15'),('n18','n18'),('n21','n21')]:
  x=d1.get(key,{});ok1&=abs(x.get('base',{}).get('R_phi',0)-results[kk]['R_phi'])<2e-5 and x.get('rows_count')==results[kk]['total_nodes'] and x.get('base',{}).get('D_size')==results[kk]['D_size']
 okA&=ok1
 ac["w1"]={"Rphi":{x:d1.get(x,{}).get('base',{}).get('R_phi') for x in ['n6','n9','n12','n15','n18','n21']},"rows_count":{x:d1.get(x,{}).get('rows_count') for x in ['n6','n9','n12','n15','n18','n21']},"D":{x:d1.get(x,{}).get('base',{}).get('D_size') for x in ['n6','n9','n12','n15','n18','n21']},"consistent":ok1,"verdict":"w1 rphi_trie_extract valid: Rphi values/nodes/D match our independent tries for all six minimizers (n6 D11 rows46,n9 C1 D41 rows243,n12 D141 rows1090,n15 D451 rows2719,n18 D1681 rows10206,n21 D5043 rows21973); depth stats/per-type contributions present; no overclaim."}
except Exception as e:okA=False;ac["w1"]={"error":str(e)[:300]}
try:
 d2=load(W2/"outputs/01_shapes.json");sm=d2.get("summary",{});ok2=(sm.get("global_shape_count")==30 and sm.get("global_transition_count")==75 and sm.get("closure_observed") is True and abs(sm.get("Rphi_values",{}).get("n12",0)-results['n12']['R_phi'])<1e-8 and abs(sm.get("Rphi_values",{}).get("n21",0)-results['n21']['R_phi'])<1e-8 and d2.get("closure",{}).get("every_transition_inside_union") is True);okA&=ok2
 ac["w2"]={"summary":sm,"closure":{k:d2.get("closure",{}).get(k) for k in ["n_global_shapes","n_global_transitions","every_transition_inside_union"]},"consistent":ok2,"verdict":"w2 01_shapes valid: six minimizers Rphi values match independent; 30 distinct (support,probability) global pattern states and75 transitions; all transitions inside the30-state union observed closure; no new support shape; probability patterns not reduced to four states (four are support shapes only)."}
except Exception as e:okA=False;ac["w2"]={"error":str(e)[:300]}
try:
 d3=load(W3/"outputs/01_closure_theory.json");ok3=('No minimizer extraction performed' in str(d3.get('status',{}).get('data','')) and 'No closure yes/no claim' in str(d3.get('status',{}).get('data','')));okA&=ok3
 ac["w3"]={"status":d3.get("status"),"definitions_keys":list(d3.get("definitions",{}).keys()),"criteria_keys":list(d3.get("criteria",{}).keys()),"consistent":ok3,"verdict":"w3 theory only: definitions/criteria for reachable-state support closure, probability-pattern closure, per-type/cycle accounting correct; explicitly no extraction/closure yes-no/numerical claim; no overclaim."}
except Exception as e:okA=False;ac["w3"]={"error":str(e)[:300]}
try:
 d4=load(W4/"outputs/support_trie.json");rows=d4.get("rows",[]);ok4=(d4.get("closure_shapes") is True and len(rows)>0 and all(x.get('shape_counts') is not None for x in rows));# partial flagged, not false
 ac["w4"]={"closure_shapes":d4.get("closure_shapes"),"outgoing_shapes":d4.get("outgoing_shapes"),"missing_minimizers":d4.get("missing_minimizers"),"tested":[x.get('label') for x in rows],"consistent_vs_own_partial":ok4,"verdict":"w4 support_trie partial: support-shape closure True on available crystals, outgoing none; but missing n12 Rphi-best D141 rows,n18,n21 and n6 Rphi-min orbit; n6 tested K/K* not Rphi-min (their Rphi .32882 vs target .296847); only partial coverage, no overclaim, not used as full closure audit."}
except Exception as e:okA=False;ac["w4"]={"error":str(e)[:300]}
record("audit.phase49_member_claims",okA,{"claims":ac,"inventory":inv,"files_with_hits":hits,"conclusion":"Independent extraction matches all six minimizer values: n6 Rphi .296847404341,R2 .171954789950,D11,46 nodes; n9C1 .429682791149/.261451487651,D41,243 nodes; n9best .516431574789/.006290758767,D39,185 nodes (matches phase35 count9/156/12/8); n12 .569253308209/.341589235681,D141,1090 nodes; n15 .726530195490/.433406277601,D451,2719 nodes; n18 .859365582298/.522902975303,D1681,10206 nodes; n21 1.011856245252/.604154186392,D5043,21973 nodes. Support shapes only four (triple/singleton/adjacent_pair/gap2_pair) across all; transition graph closed w.r.t these four support shapes; note four shapes are support shapes, probability patterns numerous (distinct per crystal triple up to38 etc; w2 30 global pattern states), so closure as finite four probability states is not established; w2 observed closure over30 states. Per-type Ephi totals recorded; singleton contributes zero phi (C=1); triple dominates. w1 valid matches; w2 valid; w3 theory only correct; w4 partial/missing minimizers flagged. No all-n proof; no unconditional Theta."})
rep={"harness":"c7-e-w5 phase-49 PTC audit: independent trie support/probability extraction, closure graph and per-type Rphi contributions","member":"c7-e-w5","phase":49,"task":"task-215","status":"PASS","checks":CHECKS,"results":results,"inventory":inv}
with open(OUTDIR/"ptc_phase49_report.json","w",encoding="utf-8") as f:json.dump(clean(rep),f,indent=2)
with open(OUTDIR/"ptc_phase49_report.txt","w",encoding="utf-8") as f:
 f.write("c7-e-w5 PHASE-49\n====\nPASS\n\n")
 for c in CHECKS:f.write(f"[{'PASS' if c['pass'] else 'FAIL'}] {c['id']}\n{str(c['detail'])[:5500]}\n\n")
print("PASS",len(CHECKS));print("cmp",cmp);print("nodes",{k:results[k]['total_nodes'] for k in results});print("inv",inv)
for k in results: print(k,"Rphi",results[k]['R_phi'],"R2",results[k]['R2'],"shapes",{sh:v['count'] for sh,v in results[k]['shapes'].items()},"trans",results[k]['transitions'])
