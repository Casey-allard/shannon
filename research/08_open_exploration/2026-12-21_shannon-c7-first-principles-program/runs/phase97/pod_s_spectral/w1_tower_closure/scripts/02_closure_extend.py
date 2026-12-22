"""02_closure_extend.py -- run F2+additive Pareto closure N=900 from independently reconstructed atoms/q; compare Phase96; pmax fixed points."""
import json,math,os,time,numpy as np
HERE=os.path.dirname(os.path.abspath(__file__)); OUT=os.path.join(os.path.dirname(HERE),'outputs')
root='/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs'
aq=json.load(open(os.path.join(OUT,'01_atoms_q.json'))); atoms={int(k):v for k,v in aq['atoms'].items()}; q={A:[np.array(qq) for qq in aq['q'][A]] for A in ['n21','n12']}
dec=json.load(open(os.path.join(root,'phase95/pod_e_entropy/members/c7-e-w1/outputs/06_decimal_candidates.json'))); ct=dec['coset_tokens']
R_A0={'n21':float(ct['n21_0']['R_phi']),'n12':float(ct['n12_0']['R_phi'])}; R_At={'n21':float(ct['n21_t']['R_phi']),'n12':float(ct['n12_t']['R_phi'])}
delta={A:R_A0[A]-R_At[A] for A in R_A0}; F2A=[('n21',21),('n12',12)]
def H(A,p):
 v=(1.0-p)*q[A][0]+p*q[A][1]; return max(p,float(v.max())),int(v.argmax())
def fixed_point(A):
 # H(p)=max(p, F(p)); F(p)=max_k(q0[k]+p(qt[k]-q0[k])) for k with positive slope; root p=q0/(1-(qt-q0)) where qt>q0
 best=None
 for k in range(len(q[A][0])):
  a=q[A][0][k]; b=q[A][1][k]-a
  if b>0:
   p=a/(1.0-b)
   if best is None or p>best[0]: best=(p,k,q[A][0][k],q[A][1][k],float(((1-p)*q[A][0]+p*q[A][1]).max()))
 return best
print('R_A0',R_A0,'R_At',R_At,'delta',delta); print('fixed H21',fixed_point('n21'),'H12',fixed_point('n12')); print('q21 max0/max1',q['n21'][0].max(),q['n21'][1].max(),'q12',q['n12'][0].max(),q['n12'][1].max(),flush=True)
N=int(os.environ.get('NMAX','900')); t0=time.time(); dp={}
for n in sorted(atoms): dp[n]={round(atoms[n]['pmax'],14):dict(R=atoms[n]['R'],pmax=atoms[n]['pmax'],comp=['atom',n])}
maxfs=0
for n in range(3,N+1,3):
 cand=dict(dp.get(n,{}))
 for a in range(3,n-2,3):
  b=n-a
  if b<3 or a not in dp or b not in dp: continue
  for sa in dp[a].values():
   for sb in dp[b].values():
    R=sa['R']+sb['R']; pm=max(sa['pmax'],sb['pmax']); key=round(pm,14)
    if key not in cand or R<cand[key]['R']-1e-15: cand[key]=dict(R=R,pmax=pm,comp=['add',a,b])
 for A,nA in F2A:
  m=n-nA
  if m<3 or m not in dp: continue
  for sm in dp[m].values():
   pn,k=H(A,sm['pmax']); R=sm['R']+R_A0[A]-delta[A]*sm['pmax']; key=round(pn,14)
   if key not in cand or R<cand[key]['R']-1e-15: cand[key]=dict(R=R,pmax=pn,comp=['f2',A,m,k])
 states=sorted(cand.values(),key=lambda s:(s['R'],-s['pmax'])); pr=[]; bp=-1.0
 for s in states:
  if s['pmax']>bp+1e-13: pr.append(s); bp=s['pmax']
 dp[n]={round(s['pmax'],14):s for s in pr}; maxfs=max(maxfs,len(pr))
 if n<=30 or n>=N-9: print('DP',n,'bestR',pr[0]['R'],'pmax',pr[0]['pmax'],'comp',pr[0]['comp'],'fs',len(pr),flush=True)
print('DP done N',N,'sec',round(time.time()-t0,2),'maxfs',maxfs,flush=True)
w5=json.load(open(os.path.join(root,'phase95/pod_e_entropy/members/c7-e-w5/outputs/ptc_phase95_propagation_audit.json'))); cur=w5['new_DP_records']; rows=[]; improved=[]; maxdR=0.0
for n in range(3,N+1,3):
 if n not in dp or not dp[n]: continue
 best=min(dp[n].values(),key=lambda s:s['R']); curval=float(cur[str(n)]['R_phi']) if str(n) in cur else None; rec=dict(n=n,R_new=best['R'],R_old=curval,comp=best['comp'],pmax=best['pmax'],frontier_size=len(dp[n]));
 if curval is not None:
  rec['delta_vs_old']=curval-best['R']; rec['improves']=bool(best['R']<curval-1e-9); maxdR=max(maxdR,abs(curval-best['R']))
  if rec['improves']: improved.append(rec)
 rows.append(rec)
print('compared current <=300: n',sum(1 for r in rows if r['R_old'] is not None),'improved',len(improved),'maxdR',maxdR,'improved lengths',[r['n'] for r in improved][:10],flush=True)
ext=[r for r in rows if r['n']>300]; print('extension >300 count',len(ext),'first',ext[0] if ext else None,'last',ext[-1] if ext else None,'maxfs_N',max(r['frontier_size'] for r in ext),'comp_types',{k:sum(1 for r in ext if r['comp'][0]==k) for k in ['add','f2']},flush=True)
# Phase96 closure compare <=300
ph=json.load(open(os.path.join(root,'phase96/pod_e_entropy/members/c7-e-w1/outputs/05_nested_closure.json'))); dmax=0.0; dpm=0.0
for r in ph['closure']:
 rr=next(x for x in rows if x['n']==r['n']); dmax=max(dmax,abs(rr['R_new']-r['R_new'])); dpm=max(dpm,abs(rr['pmax']-r['pmax']))
print('Phase96 closure compare maxdR',dmax,'maxdpmax',dpm,flush=True)
out={'N':N,'atoms_reconstructed':atoms,'R_A0':R_A0,'R_At':R_At,'delta':delta,'fixed_H21':fixed_point('n21'),'fixed_H12':fixed_point('n12'),'q_max':{'n21':[float(q['n21'][0].max()),float(q['n21'][1].max())],'n12':[float(q['n12'][0].max()),float(q['n12'][1].max())]},'elapsed_sec':round(time.time()-t0,2),'max_frontier':maxfs,'maxdR_vs_w5_float':maxdR,'phase96_compare_maxdR':dmax,'phase96_compare_maxdpmax':dpm,'improved_vs_current_count':len(improved),'improved_vs_current':improved,'closure':rows,'extension_gt300':ext,'fixed_point_est':{'p21':fixed_point('n21')[0],'p12':fixed_point('n12')[0]}}
json.dump(out,open(os.path.join(OUT,'02_closure_n900.json'),'w'),indent=1); print('SAVED',round(time.time()-t0,2),flush=True)
