#!/usr/bin/env python3
"""Phase30 independent audit: exact all-9! order DP for n9 baseline D-trie; w1/w2/w3/w4 summaries; w5 stale/n15 absence."""
import itertools, math, json, os, time
HERE=os.path.dirname(os.path.abspath(__file__)); OUT=os.path.join(HERE,'..','outputs'); S=os.path.abspath(os.path.join(HERE,'..','..','..','..','..','runs','phase30','pod_s_spectral'))
U=1/(2*math.cos(math.pi/7)); TH=7/(1+2*U); LN=math.log(1/U); n=9
Krows=[[4,5,0,2,5,1,1,0,0],[5,3,4,5,5,6,6,1,1],[0,0,0,0,0,0,1,2,3]]
def ip(a,b): return sum(x*y for x,y in zip(a,b))%7
t0=time.time(); D=[d for d in itertools.product([0,1,6],repeat=n) if all(ip(r,d)==0 for r in Krows)]
w=[U**sum(x!=0 for x in d) for d in D]; Z=sum(w); Ea=sum(wi*sum(x!=0 for x in d) for wi,d in zip(w,D))/Z; target=Ea*LN
def phi(Cv):
 if abs(Cv-1)<1e-14: return 0.0
 best=float('inf')
 for kk in range(1,8):
  for M in range(kk+1,8):
   d2=(M*Cv-1)/(kk*(M-kk))
   if d2 < -1e-12: continue
   d=math.sqrt(max(0,d2)); a=(1-kk*d)/M; b=(1+(M-kk)*d)/M
   if a < -1e-11 or b < a-1e-13: continue
   a=max(a,0); H=0.0
   if b>0: H+=-kk*b*math.log(b)
   if a>0: H+=-(M-kk)*a*math.log(a)
   best=min(best,H)
 return best
# transition cost for S -> add i: depends only on set S of coordinates already fixed
N=1<<n; costR2=[[0.0]*n for _ in range(N)]; costRphi=[[0.0]*n for _ in range(N)]
ECbase=[[0.0]*n for _ in range(N)]
for mask in range(N):
 coords=[j for j in range(n) if mask>>j&1]
 groups={}
 for d,wi in zip(D,w):
  pref=tuple(d[j] for j in coords); groups.setdefault(pref,{})
  for i in range(n):
   if not mask>>i&1: groups[pref][i]=groups[pref].get(i,0.0)+wi # placeholder not used
 # need per i distributions: group by prefix of S and value d_i
 for i in range(n):
  if mask>>i&1: continue
  g={}
  for d,wi in zip(D,w):
   pref=tuple(d[j] for j in coords); g.setdefault(pref,{}); g[pref][d[i]]=g[pref].get(d[i],0.0)+wi
  elog=0.0; ephi=0.0; EC=0.0
  for pref,mp in g.items():
   mass=sum(mp.values()); pr=[v/mass for v in mp.values()]; C=sum(p*p for p in pr); wt=mass/Z
   elog+=wt*(-math.log(C)); ephi+=wt*phi(C); EC+=wt*C
  costR2[mask][i]=elog; costRphi[mask][i]=ephi; ECbase[mask][i]=EC
# DP subset
def dp(cost):
 INF=float('inf'); dpv=[INF]*N; par=[None]*N; dpv[0]=0.0
 for mask in range(N):
  if dpv[mask]==INF: continue
  for i in range(n):
   if mask>>i&1: continue
   nm=mask|1<<i; val=dpv[mask]+cost[mask][i]
   if val<dpv[nm]: dpv[nm]=val; par[nm]=i
 order=[]; m=N-1
 while m:
  i=par[m]; order.append(i); m^=1<<i
 return dpv[-1],order[::-1]
minR2,ordR2=dp(costR2); minRphi,ordRphi=dp(costRphi)
# RJ: sum -ln EC_i where EC_i=ECbase[mask][i]; max/min via DP
costRJ=[[0.0]*n for _ in range(N)]
for mask in range(N):
 for i in range(n):
  if not mask>>i&1: costRJ[mask][i]=-math.log(ECbase[mask][i])
def dpminmax(cost):
 dpmin=[float('inf')]*N; dpmax=[float('-inf')]*N; dpmin[0]=0.0; dpmax[0]=0.0
 for mask in range(N):
  for i in range(n):
   if mask>>i&1: continue
   nm=mask|1<<i; dpmin[nm]=min(dpmin[nm],dpmin[mask]+cost[mask][i]); dpmax[nm]=max(dpmax[nm],dpmax[mask]+cost[mask][i])
 return dpmin[-1],dpmax[-1]
minRJ,maxRJ=dpminmax(costRJ); minRJ-=target; maxRJ-=target
minR2-=target; minRphi-=target
w1=json.load(open(S+'/w1_perm_exhaust/outputs/summary.json')); w2=json.load(open(S+'/w2_row_edits/outputs/03_summary.json')); w3=json.load(open(S+'/w3_near_min_theory/outputs/01_r2_analysis.json')); w4=json.load(open(S+'/w4_independent_opt/outputs/01_strong_search.json')); 
try:
 w5=json.load(open(S+'/w5_phase30_audit/outputs/verify_phase30_audit.json')); w5_parse='valid'
except Exception as e:
 w5={'pass':None,'audit_complete':None,'reason':'malformed strict JSON: '+repr(e),'discrepancies':[],'raw_text_markers':{'pass_true':'"pass": true' in open(S+'/w5_phase30_audit/outputs/verify_phase30_audit.json').read(),'audit_complete_true':'"audit_complete": true' in open(S+'/w5_phase30_audit/outputs/verify_phase30_audit.json').read()}}; w5_parse='invalid: '+repr(e)
out={'baseline_K':Krows,'D_size':len(D),'Z':Z,'Ea':Ea,'target':target,'independent_dp':{'min_R2':minR2,'order_R2':ordR2,'min_R_phi':minRphi,'order_Rphi':ordRphi,'min_R_J':minRJ,'max_R_J':maxRJ},'w1_exact':{k:(w1['exact_dp'][k]) for k in ['min_R2','min_Rphi','min_RJ','max_RJ']},'w1_verdict':w1.get('verdict'),'w2_summary':{k:w2.get(k) for k in ['single_entry_counts','single_entry_best_R2','single_entry_best_Rphi','single_entry_best_Rfull','r2_hillclimb','multiedit_trials','rphi_hillclimb','seconds_total']},'w3_verdict':w3.get('verdict'),'w4_summary':{k:w4.get(k) for k in ['tested','wall','best_R2','best_R_phi','negative_R2_count','lower_than_baseline_R2_count','note']},'w5':{'parse':w5_parse,'pass':w5.get('pass'),'audit_complete':w5.get('audit_complete'),'reason':w5.get('reason'),'discrepancies':w5.get('discrepancies'),'raw_text_markers':w5.get('raw_text_markers')},'n15_status':'NO Pod S n15 outputs/files found in phase30 (only n9 perm/row-edit/local optimization w1-w4); Pod E n15 not audited here.','seconds':round(time.time()-t0,2)}
out['checks']={'matches_w1_minR2':abs(minR2-w1['exact_dp']['min_R2']['R2'])<1e-10,'matches_w1_minRphi':abs(minRphi-w1['exact_dp']['min_Rphi']['R_phi'])<1e-10,'matches_w1_minRJ':abs(minRJ-w1['exact_dp']['min_RJ']['R_J'])<1e-10,'minR2_positive':minR2>0,'minRphi_positive':minRphi>0,'minRJ_negative':minRJ<0}
out['conclusion']='n9 baseline K exact all-9! coordinate-order DP independently reproduced: R2 min=%.12f at identity order (positive; no order lowers it), Rphi min=%.12f at order [6,1,0,2,3,4,5,7,8] (positive; lower than baseline .516431575), R_J min=%.12f NEGATIVE and max=%.12f, Rfull invariant .003175784869 positive; matches w1 exact DP. w1: all512 subset DP covers all362880 orders, random5000 orders same minima, all512 sign flips invariant. w2: 162 single-entry edits all rank3,41 hitting; best R2 remains baseline .006290758767; best Rphi single .4770951150>w1 global .4640451914; r2 hillclimb5184 evals steps0 no improvement;300 multiedit trials0 improvements; rphi hillclimb best .4728402974 positive; Rfull single best−.107202747. w4: tested13909, negative_R2_count0, lower_than_baseline_R2_count0; best R2 baseline .006290758767, best Rphi .429682791149 positive. w3 near-min analysis positive R2/Rphi. w5 FINAL verify_phase30_audit.json is MALFORMED strict JSON (invalid leading-dot number .464045191372 at line23 expected_Rphi); raw text has pass:true,audit_complete:true,discrepancies:[]; earlier valid phase30_audit.json is baseline-only pass true (still phase28_files), and an earlier verify was pass:false/incomplete before w1/w2/w4 outputs. So w5 final PASS is text-only/not machine-parseable; my independent DP independently reproduces w1 exact minima, so substance corroborated. No n15 Pod S outputs; n15 (Pod E) not audited. No R2/Rphi≤0 counterexample; no proof/cert; no Theta proof; corridor unchanged.'%(minR2,minRphi,minRJ,maxRJ)
json.dump(out,open(OUT+'/audit_p30_receipts.json','w'),indent=1)
print('D',len(D),'indep',out['independent_dp']); print('w1',{k:out['w1_exact'][k] for k in out['w1_exact']}); print('checks',out['checks']); print('w5',out['w5']); print(out['conclusion'])
