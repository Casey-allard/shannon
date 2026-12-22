import os,sys,json
from decimal import Decimal,getcontext
import numpy as np
CR=os.path.abspath(os.path.join(os.path.dirname(__file__),'../../../../..')); MY=os.path.dirname(os.path.dirname(os.path.abspath(__file__))); getcontext().prec=100
sys.path.insert(0,CR+'/runs/phase86/pod_e_entropy/members/c7-e-w5/scripts'); import audit_lib as A
X=json.load(open(MY+'/outputs/audit_phase95_expanded_records_clean.json')); w2=json.load(open(CR+'/runs/phase95/pod_e_entropy/members/c7-e-w2/outputs/10_propagation_dp.json')); w5=json.load(open(CR+'/runs/phase95/pod_e_entropy/members/c7-e-w5/submission.json')); w5p=w5['propagation']['key_new_records']; w5imp=w5['propagation']['improved_lengths']; cands={x['n']:x for x in w5['single_column_candidates']}
def tm(D):
 d=A.trie_decimal(D,prec=80); return {k:str(d[k]) for k in ('R_phi','R2','R_J','R_full','Ea','target','C_full','Z','HminusL')}
D3=A.build_D_mitm([[1,2,3]]); K15=np.array(cands[36]['K_new_rows'])[7:,:15]; D15=A.build_D_mitm(K15)
K18=[[1,0,0,0,0,0,1,0,4,0,0,0,3,5,2,1,0,0],[0,1,0,0,0,0,3,0,0,0,0,3,2,0,0,6,0,0],[0,0,1,0,2,0,0,0,0,0,0,2,0,3,0,0,0,0],[0,0,0,1,0,0,0,5,0,0,3,0,0,0,0,0,0,5],[0,0,0,0,0,1,0,0,0,0,0,0,0,0,5,0,5,3],[0,0,0,0,0,0,0,0,0,1,0,3,0,0,0,5,0,0]]; D18=A.build_D_mitm(K18)
K21=[[1,0,0,0,0,0,1,0,0,0,0,0,0,0,5,0,1,0,4,3,2],[0,1,0,0,0,0,3,0,0,0,0,0,0,0,0,0,6,3,0,2,0],[0,0,1,0,0,0,0,0,2,0,5,0,0,4,0,1,0,0,0,0,5],[0,0,0,1,0,2,0,0,0,0,0,0,0,0,3,0,0,2,0,0,0],[0,0,0,0,1,0,0,0,0,5,0,0,4,0,0,5,6,1,0,0,0],[0,0,0,0,0,0,0,1,4,0,0,0,0,1,0,2,0,0,0,0,0],[0,0,0,0,0,0,0,0,0,0,0,1,0,0,0,0,5,3,0,0,0]]; D21=A.build_D_mitm(K21)
F={3:tm(D3),15:tm(D15),18:tm(D18),21:tm(D21)}; F[3]['rank']=1;F[3]['D']=len(D3);F[15]['rank']=5;F[15]['D']=len(D15);F[18]['rank']=6;F[18]['D']=len(D18);F[21]['rank']=7;F[21]['D']=len(D21)
for m in (3,15,18,21): print('FACTOR',m,'rank',F[m]['rank'],'D',F[m]['D'],'Rphi',F[m]['R_phi'][:70],flush=True)
B={int(k):{'rank':v['rank'],'D':v['D_size'],'R_phi':v['Rphi_exact'],'R2':v['R2_exact'],'Ea':v['Ea_exact'],'target':v['target_exact'],'C_full':v['Cfull_exact'],'Z':v['Z_exact'],'HminusL':v['HminusL_exact'],'R_full':v['Rfull_exact']} for k,v in X['candidates'].items()}
ALL={**F,**B}
def combine(comp):
 rank=sum(ALL[m]['rank']*c for m,c in comp); D=1; vals={k:Decimal(0) for k in ('R_phi','R2','Ea','target','HminusL')}; C=Decimal(1); Z=Decimal(1)
 for m,c in comp:
  z=ALL[m]; D*=z['D']**c
  for k in ('R_phi','R2','Ea','target'): vals[k]+=Decimal(z[k])*c
  vals['HminusL']+=Decimal(z['HminusL'])*c; C*=Decimal(z['C_full'])**c; Z*=Decimal(z['Z'])**c
 vals['C_full']=C; vals['Z']=Z; vals['R_full']=-C.ln()-vals['target']
 return {'rank':rank,'D':D,**{k:str(vals[k]) for k in vals}}
def pref(a,b): return next((i for i,(x,y) in enumerate(zip(str(a),str(b))) if x!=y),min(len(str(a)),len(str(b))))
outrows={}; bad=[]; old_current={}
for r in w2['rows']:
 n=r['n']; comp=[(int(m),int(c)) for m,c in r['composition']]; o=combine(comp); w5e=w5p[str(n)]; old=Decimal(w5e['old_R_phi']); new=Decimal(o['R_phi']); w5new=Decimal(w5e['new_R_phi']); r2w=Decimal(w5e['R2_additive']); r2=Decimal(o['R2']); old_current[n]=old
 rec={'n':n,'composition':comp,'rank':o['rank'],'D':str(o['D']),'R_phi':o['R_phi'],'R2':o['R2'],'Ea':o['Ea'],'target':o['target'],'C_full':o['C_full'],'Z':o['Z'],'HminusL':o['HminusL'],'R_full':o['R_full'],'old_R_phi':str(old),'delta':str(old-new),'new_minus_old':str(new-old),'strict_lower':bool(new<old),'w5_Rphi_match_chars':pref(new,w5new),'w5_R2_match_chars':pref(r2,r2w),'rank_match_w5':o['rank']==w5e['rank'],'D_match_w5':str(o['D'])==str(w5e['D']),'hit_theorem_nonzero':7**o['rank']-1}
 outrows[n]=rec
 if not(rec['strict_lower'] and rec['rank_match_w5'] and rec['D_match_w5'] and rec['w5_Rphi_match_chars']>70 and rec['w5_R2_match_chars']>70): bad.append((n,rec['strict_lower'],rec['rank_match_w5'],rec['D_match_w5'],rec['w5_Rphi_match_chars'],rec['w5_R2_match_chars']))
print('audited rows',len(outrows),'bad',bad[:10],flush=True)
allowed=sorted(ALL); INF=Decimal('1e100'); best=[INF]*301; compbest=[None]*301
for m in allowed:
 if m<=300: best[m]=Decimal(ALL[m]['R_phi']); compbest[m]=[(m,1)]
for t in range(1,301):
 for k in range(1,t//2+1):
  if best[k]<INF and best[t-k]<INF and best[k]+best[t-k]<best[t]: best[t]=best[k]+best[t-k]; compbest[t]=compbest[k]+compbest[t-k]
old_current[27]=Decimal('1.23911399087673914426274184135993288820436368936666614206829564647499359169266428902904371873090347634032322146689181108880061221287344795640826222399906062200307579236643454621345'); old_current[30]=Decimal('1.36563321956745005411152613144783130934270477276549451682642752121184734685662235615547383933380152050095616099782671003436049531655050308102715667026226942644613444577737707050711')
improved_dp=[n for n in range(24,301,3) if best[n]<old_current.get(n,INF)]
bad_dp=[(n,str(best[n])[:50],outrows[n]['R_phi'][:50]) for n in outrows if best[n]!=Decimal(outrows[n]['R_phi'])]
print('DP improved count',len(improved_dp),'matches w5 improved',improved_dp==sorted(w5imp),'matches rows',improved_dp==sorted(outrows),'bad dp',bad_dp[:3],flush=True)
out={'phase':95,'method':'Independent propagation audit: w2 DP compositions verified with independently audited eight base records + old factors n3,n15,n18,n21; exact additive Rphi/R2/Ea/target/HminusL, multiplicative Cfull/Z, Rfull=-lnCfull-target; rank additive, D multiplicative, hit all7^rank−1 bad0 product theorem; exhaustive DP up to300 with our exact costs','n_rows':len(outrows),'lengths':sorted(outrows),'all_strict_lower':all(outrows[n]['strict_lower'] for n in outrows),'all_rank_D_match_w5':all(outrows[n]['rank_match_w5'] and outrows[n]['D_match_w5'] for n in outrows),'min_w5_Rphi_match_chars':min(outrows[n]['w5_Rphi_match_chars'] for n in outrows),'min_w5_R2_match_chars':min(outrows[n]['w5_R2_match_chars'] for n in outrows),'DP_improved_count':len(improved_dp),'DP_improved_lengths_equal_w5':improved_dp==sorted(w5imp),'DP_matches_rows':sorted(improved_dp)==sorted(outrows),'DP_bad_rows':bad_dp,'rows':{str(n):outrows[n] for n in sorted(outrows)},'note':'Compositions from w2 10_propagation_dp; each row uses only independent base metrics old factors; all91 lower current, exact matches w5 first>70 chars; DP exact confirms these91 are optimal additive combinations up to300; multiples3 27,30 not improved; no proof/Theta.'}
json.dump(out,open(MY+'/outputs/audit_phase95_expanded_propagation_clean.json','w'),indent=2); print('DONE')
