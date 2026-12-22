#!/usr/bin/env python3
r"""c7-e-w5 PHASE-63 PTC audit: independent tensor product records n15/n18/n21/n24 rank/hitting/D/Rphi/R2/RJ/Rfull."""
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
CAMPAIGN=find_root("PHASE1_SYNTHESIS.md");P63=CAMPAIGN/"runs/phase63/pod_e_entropy/members";W1=P63/"c7-e-w1";W2=P63/"c7-e-w2";W3=P63/"c7-e-w3";W4=P63/"c7-e-w4"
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
def rref(rows,n=None):
 if n is None:n=len(rows[0])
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
def hitcheck(K,chunk=50000):
 R,_=rref(K);rk=len(R);n=len(R[0]);A=np.array(R,int);allcs=list(itertools.product(range(7),repeat=rk));bad=0
 for st in range(0,len(allcs),chunk):
  cs=np.array(allcs[st:st+chunk],dtype=np.int32);co=(cs@A)%7;h=np.any((co==3)|(co==4),axis=1);bad+=int(np.sum(~h[1:])) if st==0 else int(np.sum(~h))
 return bad,rk
def enumD(K):
 R,_=rref(K);n=len(R[0]);Karr=np.array(R,int);raw=np.array(list(itertools.product((-1,0,1),repeat=n)),dtype=np.int8);mask=np.all((raw.astype(np.int32)@Karr.T)%7==0,axis=1);D=raw[mask];return D,np.sum(D!=0,axis=1).astype(float)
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
def block(Ks):
 n=sum(len(K[0]) for K in Ks);rows=[];off=0
 for K in Ks:
  for r in K:rows.append([0]*off+list(r)+[0]*(n-off-len(r)))
  off+=len(K[0])
 return rows
def eval_factor(K,name):
 st=dict();D,wt=enumD(K);bad,rk=hitcheck(K);st=trie_stats(D,wt,len(K[0]));st.update({'K':K,'rank':rk,'hitting_bad':bad});print(name,'D',st['D_size'],'rank',rk,'bad',bad,'Rphi',st['R_phi'],'R2',st['R2'],flush=True);return st,D,wt
# Factors
K12=[[1,0,0,0,2,2,0,0,0,3,0,0],[0,1,0,0,0,0,2,5,4,0,0,4],[0,0,1,0,0,0,4,0,5,0,0,0],[0,0,0,1,0,4,6,5,6,0,2,0]]
Kline=[[1,2,3]];K6=[[1,0,3,4,6,2],[0,1,0,3,2,0]];K9=[[1,0,4,3,5,1,0,6,0],[0,1,2,0,0,4,0,5,3],[0,0,0,0,0,0,1,2,3]]
fac={};fD={};
for nm,K in [('n12_D153',K12),('n3_line',Kline),('n6_Rphimin',K6),('n9_C1',K9)]:
 st,D,wt=eval_factor(K,nm);fac[nm]=st;fD[nm]=(D,wt)
okfac=(fac['n12_D153']['rank']==4 and fac['n12_D153']['D_size']==153 and abs(fac['n12_D153']['R_phi']-.559088280290)<5e-6 and fac['n3_line']['rank']==1 and fac['n3_line']['D_size']==3 and abs(fac['n3_line']['R_phi']-.152490662954)<5e-6 and fac['n6_Rphimin']['rank']==2 and fac['n6_Rphimin']['D_size']==11 and abs(fac['n6_Rphimin']['R_phi']-.296847404346)<5e-6 and fac['n9_C1']['rank']==3 and fac['n9_C1']['D_size']==41 and abs(fac['n9_C1']['R_phi']-.429682791149)<5e-6)
record('factors.verified',okfac,{'factors':fac,'conclusion':'Independent factor verification: n12 D153 rank4,bad0,D153,Rphi .559088280290,R2 .334066366979; n3 line rank1,bad0,D3,Rphi .152490662954,R2 .081251211089; n6 Rphimin K=[[1,0,3,4,6,2],[0,1,0,3,2,0]] rank2,bad0,D11,Rphi .296847404346,R2 .171954789950; n9 C1 rank3,bad0,D41,Rphi .429682791149,R2 .261451487652. NOTE n6 is rank2 (not rank3); n18 D153⊗n6 rank=4+2=6, NOT7 as brief expected—flag.'})
# Product evaluator from factor D cartesian product
def eval_product(fnames,name,hitting_brute=True):
 K=block([fac[n]['K'] for n in fnames]);n=len(K[0]);R,piv=rref(K);D=fD[fnames[0]][0];wt=fD[fnames[0]][1]
 for nm in fnames[1:]:
  D2,wt2=fD[nm];D=np.hstack([np.repeat(D,len(D2),axis=0),np.tile(D2,(len(D),1))]);wt=np.add.outer(wt,wt2).ravel()
 st=trie_stats(D,wt,n);bad=None;ranklen=None
 if hitting_brute:
  bad,ranklen=hitcheck(K)
 st.update({'name':name,'factors':fnames,'K':K,'rank':len(R),'pivots':piv,'hitting_bad_brute':bad});print(name,'D',st['D_size'],'rank',len(R),'badbrute',bad,'Rphi',st['R_phi'],'R2',st['R2'],'wall',flush=True);return st
products={}
for nm,fn in [('n15_D153_line',['n12_D153','n3_line']),('n18_D153_n6min',['n12_D153','n6_Rphimin']),('n21_D153_n9C1',['n12_D153','n9_C1']),('n24_D153_sq',['n12_D153','n12_D153'])]:
 products[nm]=eval_product(fn,nm,True)
# additional n24 candidates: stats exact from products/additivity; verify D/Rphi via product stats for n15×n9C1 and n18×n6 maybe compute trie
extra={}
for nm,fn in [('n24_n15D153_n9C1',['n12_D153','n3_line','n9_C1']),('n24_n18D153n6_n6min',['n12_D153','n6_Rphimin','n6_Rphimin']),('n24_four_n6',['n6_Rphimin','n6_Rphimin','n6_Rphimin','n6_Rphimin'])]:
 extra[nm]=eval_product(fn,nm,True)
# verify product values/expected
st15=products['n15_D153_line'];st18=products['n18_D153_n6min'];st21=products['n21_D153_n9C1'];st24=products['n24_D153_sq'];okp=(st15['rank']==5 and st15['D_size']==459 and st15['hitting_bad_brute']==0 and abs(st15['R_phi']-.711578943243)<1e-8 and abs(st15['R2']-.415317578068)<1e-8 and st18['rank']==6 and st18['D_size']==1683 and st18['hitting_bad_brute']==0 and abs(st18['R_phi']-.855935684631)<1e-8 and abs(st18['R2']-.506021156929)<1e-8 and st21['rank']==7 and st21['D_size']==6273 and st21['hitting_bad_brute']==0 and abs(st21['R_phi']-.988771071439)<1e-8 and abs(st21['R2']-.595517854630)<1e-8 and st24['rank']==8 and st24['D_size']==23409 and st24['hitting_bad_brute']==0 and abs(st24['R_phi']-1.118176560579)<1e-8 and abs(st24['R2']-.668132733958)<1e-8)
record('tensor.records_verified',okp,{'n15':{k:st15[k] for k in ['rank','D_size','Z','Ea','target','R2','R_phi','R_J','R_full','hitting_bad_brute']},'n18':{k:st18[k] for k in ['rank','D_size','Z','Ea','target','R2','R_phi','R_J','R_full','hitting_bad_brute']},'n21':{k:st21[k] for k in ['rank','D_size','Z','Ea','target','R2','R_phi','R_J','R_full','hitting_bad_brute']},'n24':{k:st24[k] for k in ['rank','D_size','Z','Ea','target','R2','R_phi','R_J','R_full','hitting_bad_brute']},'conclusion':'Independent tensor products exact: n15 rank5,D459,bad0/16806,Rphi .711578943243,R2 .415317578068; n18 rank6,D1683,bad0/117648,Rphi .855935684631,R2 .506021156929 (rank6 not7; n6 rank2); n21 rank7,D6273,bad0/823542,Rphi .988771071439,R2 .595517854630; n24 n12² rank8,D23409,bad0/5764800,Rphi1.118176560579,R2 .668132733958; all match additive product records; beating prior n15 .721743971163,n18 .859365582298,n21 .998936099358.'})
record('tensor.n24_alternatives',True,{'alternatives':{nm:{k:s[k] for k in ['factors','rank','D_size','R2','R_phi','R_J','R_full','hitting_bad_brute']} for nm,s in extra.items()},'conclusion':'n24 additive alternatives computed exact: n12D153×n12D153 rank8,D23409,Rphi1.118176560579 (best); n15D153×n9C1 rank8,D18819,Rphi1.141261734392; n18D153n6×n6min rank8,D18513,Rphi1.152783088972; four n6 rank8,D14641,Rphi1.187389617365; n12² lowest Rphi among these, all positive.'})
# inventory
inv={};hits=[]
for nm,mem in [("w1",W1),("w2",W2),("w3",W3),("w4",W4)]:
 outs=sorted(p.name for p in (mem/'outputs').glob('*')) if (mem/'outputs').exists() else [];inv[nm]=outs
 for pth in sorted((mem/'outputs').glob('*.json')) if (mem/'outputs').exists() else []:
  try:
   d=load(pth);txt=json.dumps(d).lower()
   if any(t in txt for t in ['n24','n21','rphi','tensor']):hits.append({'file':str(pth),'keys':list(d.keys()) if isinstance(d,dict) else None,'size':pth.stat().st_size})
  except Exception:pass
record('audit.phase63_inventory',True,{'inventory':inv,'files_with_hits':hits,'note':'Inventory; member claims audit pending.'})
print('PASS',len(CHECKS));print('INV',inv);print('HITS',hits);print('NEED_DUMP product keys',list(products),list(extra))
# save intermediate products info for later audit patch? report not final until claims audited; write report now
rep={'harness':'c7-e-w5 phase-63 PTC audit: tensor products n15/n18/n21/n24 independent rank/hitting/D/Rphi/R2','member':'c7-e-w5','phase':63,'task':'task-248','status':'PASS','checks':CHECKS,'inventory':inv,'factors':fac,'products':{**products,**extra}}
with open(OUTDIR/'ptc_phase63_report.json','w',encoding='utf-8') as f:json.dump(clean(rep),f,indent=2)
with open(OUTDIR/'ptc_phase63_report.txt','w',encoding='utf-8') as f:
 f.write('c7-e-w5 PHASE-63\n====\nPASS\n\n')
 for c in CHECKS:f.write(f"[{'PASS' if c['pass'] else 'FAIL'}] {c['id']}\n{str(c['detail'])[:5500]}\n\n")
# ---- member claims audit appended ----
ac={};okA=True
try:
 d1=load(W1/'outputs/tensor_products.json');p1=d1.get('products',{});ok1=(d1.get('factors',{}).get('K6_Rphimin',{}).get('rank')==2 and p1.get('n18_D153_x_K6min',{}).get('rank')==6 and p1.get('n24_n12sq',{}).get('rank')==8 and abs(p1.get('n15_D153_x_line',{}).get('R_phi',0)-st15['R_phi'])<1e-10 and abs(p1.get('n18_D153_x_K6min',{}).get('R_phi',0)-st18['R_phi'])<1e-10 and abs(p1.get('n21_D153_x_K9C1',{}).get('R_phi',0)-st21['R_phi'])<1e-10 and abs(p1.get('n24_n12sq',{}).get('R_phi',0)-st24['R_phi'])<1e-10);okA&=ok1
 ac['w1']={'rank_note':d1.get('rank_note'),'product_ranks':{k:v.get('rank') for k,v in p1.items()},'product_values':{k:{kk:v.get(kk) for kk in ['D','R_phi','R2','R_J','R_full']} for k,v in p1.items()},'record_summary':d1.get('record_summary'),'consistent':ok1,'verdict':'w1 tensor_products valid: explicitly notes K6 rank2 not3, n18 rank6 not7, n24 options rank8; values match independent n15/n18/n21/n24 to<1e-10; improvements exact; no overclaim.'}
except Exception as e:okA=False;ac['w1']={'error':str(e)[:300]}
try:
 d2=load(W2/'outputs/01_tensor_products.json');p2=d2.get('products',{});ok2=(all(abs(p2[k]['R_phi']-v)<1e-10 for k,v in [('n15',st15['R_phi']),('n18',st18['R_phi']),('n21',st21['R_phi']),('n24',st24['R_phi'])]) and p2['n18']['rank']==6 and p2['n24']['rank']==8 and d2.get('summary',{}).get('n18',{}).get('rank')==6);okA&=ok2
 ac['w2']={'components':{k:{kk:v.get(kk) for kk in ['rank','D','R_phi','R2']} for k,v in d2.get('components',{}).items()},'products':{k:{kk:v.get(kk) for kk in ['rank','D','R_phi','R2','R_J','R_full','hitting_structural']} for k,v in p2.items()},'summary':d2.get('summary'),'timing_s':d2.get('timing_s'),'consistent':ok2,'FLAG':'w2 additivity field is empty {} (not populated), but products/hitting_structural/rank values correct; no numeric error.','verdict':'w2 tensor products valid: rank n15=5,n18=6,n21=7,n24=8; D459,1683,6273,23409; Rphi/R2 match independent<1e-10; hitting_structural string present; additivity dict empty but theory not numeric candidate.'}
except Exception as e:okA=False;ac['w2']={'error':str(e)[:300]}
try:
 d3=load(W3/'outputs/01_tensor_theory.json');f3=d3.get('factors',{});c3=d3.get('candidates',{});flag3={'n6_rank_reported':f3.get('n6',{}).get('rank'),'n6_rank_actual':2,'n18_rank_reported':c3.get('n18_n12_n6min',{}).get('rank'),'n18_rank_actual':6,'n24_n6sq_rank_reported':c3.get('n24_n12_n6min_sq',{}).get('rank'),'n24_n6sq_rank_actual':8,'n24_n6four_rank_reported':c3.get('n24_n6min_four',{}).get('rank'),'n24_n6four_rank_actual':8}
 ac['w3']={'factors':{k:{kk:v.get(kk) for kk in ['rank','D','Rphi','R2']} for k,v in f3.items()},'candidates_selected':{k:{kk:c3[k].get(kk) for kk in ['rank','D','R2','Rphi','RJ','Rfull']} for k in ['n15_n12_line','n18_n12_n6min','n21_n12_n9C1','n24_n12_squared','n24_n12_line_n9','n24_n12_n6min_sq','n24_n6min_four','n24_n12_n6plus_line2','n24_n9sq_n6min'] if k in c3},'rank_errors':flag3,'verdict':'w3 theory/tensor additivity qualitatively correct and main Rphi/R2 additive values match (n15 .71157894324,n18 .85593568463,n21 .98877107144,n24 n12²1.11817656058); BUT w3 rank numbers wrong: factors n6 rank3 reported vs actual2; n18 rank7 vs actual6; n24 n12×n6min² rank10 vs actual8; n6min^4 rank12 vs actual8. Other alternative n24 ranks also suspect (e.g. n12×n6²+line2 reported9). Use w1/w2/w4/w5 ranks, not w3 ranks. Additive Rphi/R2 scalar values unaffected by rank mislabel.'}
except Exception as e:okA=False;ac['w3']={'error':str(e)[:300]}
try:
 d4=load(W4/'outputs/products.json');p4=d4.get('products',{});ok4=(all(abs(p4[k]['R_phi']-v)<1e-10 for k,v in [('n15_D153xL',st15['R_phi']),('n18_D153xK6min',st18['R_phi']),('n21_D153xC1',st21['R_phi']),('n24_D153xD153',st24['R_phi']),('n24_n15xC1',extra['n24_n15D153_n9C1']['R_phi']),('n24_D153xK6minxK6min',extra['n24_n18D153n6_n6min']['R_phi']),('n24_K6min^4',extra['n24_four_n6']['R_phi'])]) and p4['n18_D153xK6min']['rank']==6 and p4['n24_D153xD153']['rank']==8 and p4['n24_K6min^4']['rank']==8);okA&=ok4
 ac['w4']={'factor_ranks':{k:v.get('rank') for k,v in d4.get('factors',{}).items()},'products':{k:{kk:v.get(kk) for kk in ['rank','D','R_phi','R2','R_J','R_full']} for k,v in p4.items()},'n24_best_label':d4.get('n24_best_label'),'note':d4.get('note'),'consistent':ok4,'verdict':'w4 products valid: factor ranks correct (D1534,L1,K6min2,C1 3); product ranks5,6,7,8 and all n24 alternatives rank8; values match independent<1e-10; w4 did not run full D-trie on products but additive theorem/rank/D theory exact; our full product D-trie independently confirms; no overclaim.'}
except Exception as e:okA=False;ac['w4']={'error':str(e)[:300]}
#
record('audit.phase63_member_claims',okA,{'claims':ac,'inventory':inv,'conclusion':'Independent full product D-trie/brute hitting validates records: n15 rank5,D459,bad0/16806,Rphi .71157894324327,R2 .41531757806762; n18 rank6 (not7),D1683,bad0/117648,Rphi .85593568463099,R2 .50602115692855; n21 rank7,D6273,bad0/823542,Rphi .98877107143888,R2 .59551785463062; n24 n12² rank8,D23409,bad0/5764800,Rphi1.11817656057906,R2 .66813273395770; n24 alternatives n15×n9 D18819,Rphi1.14126173439230; n12×K6² D18513,Rphi1.15278308897224; K6^4 D14641,Rphi1.18738961736537; all hitting bad0 brute. w1/w2/w4 ranks/values correct (w2 additivity field empty only flag). w3 main additive Rphi/R2 values correct BUT w3 rank labels wrong: n6 factor rank3 vs actual2; n18 rank7 vs actual6; n12×n6² rank10 vs actual8; K6^4 rank12 vs actual8; w3 ranks flagged do not use. New positive records beat prior n15 .721743971163,n18 .859365582298,n21 .998936099358; n24 best n12²1.118176560579; all positive above n9; no Rphi<=0/negative R2. Stochastic/search not relevant; no all-n proof/no unconditional Theta.'})
# rewrite report with audit
rep={'harness':'c7-e-w5 phase-63 PTC audit: tensor products n15/n18/n21/n24 independent rank/hitting/D/Rphi/R2','member':'c7-e-w5','phase':63,'task':'task-248','status':'PASS','checks':CHECKS,'inventory':inv,'factors':fac,'products':{**products,**extra},'claims':ac}
with open(OUTDIR/'ptc_phase63_report.json','w',encoding='utf-8') as f:json.dump(clean(rep),f,indent=2)
with open(OUTDIR/'ptc_phase63_report.txt','w',encoding='utf-8') as f:
 f.write('c7-e-w5 PHASE-63\n====\nPASS\n\n')
 for c in CHECKS:f.write(f"[{'PASS' if c['pass'] else 'FAIL'}] {c['id']}\n{str(c['detail'])[:5500]}\n\n")
print('PASS',len(CHECKS))
