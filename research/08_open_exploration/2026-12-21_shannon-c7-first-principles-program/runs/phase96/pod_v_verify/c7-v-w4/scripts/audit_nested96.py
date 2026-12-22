#!/usr/bin/env python3
"""Independent reconstruction/audit of PodE w1 nested F2 candidates using Phase95 NEW codes as B factors."""
import os,sys,json,time
from decimal import Decimal,getcontext
import numpy as np
CR=os.path.abspath(os.path.join(os.path.dirname(__file__),'../../../../..')); MY=os.path.dirname(os.path.dirname(os.path.abspath(__file__))); getcontext().prec=100
sys.path.insert(0,CR+'/runs/phase86/pod_e_entropy/members/c7-e-w5/scripts'); import audit_lib as A
W5=json.load(open(CR+'/runs/phase95/pod_e_entropy/members/c7-e-w5/submission.json')); X=json.load(open(CR+'/runs/phase95/pod_v_verify/c7-v-w4/outputs/audit_phase95_expanded_records_clean.json')); PR=json.load(open(CR+'/runs/phase95/pod_v_verify/c7-v-w4/outputs/audit_phase95_expanded_propagation_clean.json'))
K21=np.array([[1,0,0,0,0,0,1,0,0,0,0,0,0,0,5,0,1,0,4,3,2],[0,1,0,0,0,0,3,0,0,0,0,0,0,0,0,0,6,3,0,2,0],[0,0,1,0,0,0,0,0,2,0,5,0,0,4,0,1,0,0,0,0,5],[0,0,0,1,0,2,0,0,0,0,0,0,0,0,3,0,0,2,0,0,0],[0,0,0,0,1,0,0,0,0,5,0,0,4,0,0,5,6,1,0,0,0],[0,0,0,0,0,0,0,1,4,0,0,0,0,1,0,2,0,0,0,0,0],[0,0,0,0,0,0,0,0,0,0,0,1,0,0,0,0,5,3,0,0,0]],dtype=np.int64)
K12=np.array([[1,0,0,0,2,2,0,0,0,3,0,0],[0,1,0,0,0,0,2,5,4,0,0,4],[0,0,1,0,0,0,4,0,5,0,0,0],[0,0,0,1,0,4,6,5,6,0,2,0]],dtype=np.int64)
# factor D arrays (old) saved phase96
Dold={nm:np.load(MY+'/outputs/_phase96_D_'+nm+'.npy').astype(np.int16) for nm in ('n3','n15','n18','n21','n24','n27','n30new')}; Dold['n24old']=Dold['n24']
# coset arrays for old A factors
# Extract A21 coset arrays from Phase94 candidate Dnew (y first9,x last21; y5 sign maps target y5*t*)
D30all=np.load(CR+'/runs/phase94/pod_v_verify/c7-v-w4/outputs/candidate94_Dnew.npy'); y5=D30all[:,5]; Xall=D30all[:,9:]
A21cos={'0':np.unique(Xall[y5==0],axis=0),'plus':np.unique(Xall[y5==1],axis=0),'minus':np.unique(Xall[y5==-1],axis=0)}
# Extract A12 coset arrays from our Phase95 n33 Dnew (y first21,x last12; target=y10*t12)
D33all=np.load(CR+'/runs/phase95/pod_v_verify/c7-v-w4/outputs/candidate95_n33_Dnew.npy'); y10=D33all[:,10]; X12all=D33all[:,21:]
A12cos={'0':np.unique(X12all[y10==0],axis=0),'plus':np.unique(X12all[y10==1],axis=0),'minus':np.unique(X12all[y10==-1],axis=0)}
tstar=np.array([0,0,3,0,0,6,0],dtype=np.int64); t12=np.array([0,0,0,5],dtype=np.int64)
print('A21 sizes',{k:len(v) for k,v in A21cos.items()},'A12 sizes',{k:len(v) for k,v in A12cos.items()},flush=True)
# exact receipts
p94=CR+'/runs/phase94/pod_v_verify/c7-v-w4/outputs/'; f21={'0':json.load(open(p94+'_exact94_A0_dec.json')),'plus':json.load(open(p94+'_exact94_Ap_dec.json')),'minus':json.load(open(p94+'_exact94_Am_dec.json'))}
with open(CR+'/runs/phase95/pod_v_verify/c7-v-w4/outputs/audit_phase95_candidate_n33_exact_clean.json') as _f: c12raw=json.load(_f)['cosets']
# n12 target mapping: C12 key '1' target [0,0,0,2] = minus t12; key '-1' target [0,0,0,5] = plus t12
f12={'0':c12raw['0'],'plus':c12raw['-1'],'minus':c12raw['1']}
# u,ln1u
with open(p94+'_exact94_A0_dec.json') as _f: d0=json.load(_f); u=Decimal(d0['u']); ln1u=Decimal(d0['ln1u'])
def upows(maxw):
 arr=[Decimal(1)]*(maxw+1)
 for i in range(1,maxw+1): arr[i]=arr[i-1]*u
 return arr
# Bnew configs: old B factor name, old coordinate jold, old A name, x coordinate k in old A, nBold
BCFG={24:('n3',0,'n21',10,3),33:('n21',10,'n12',10,21),36:('n15',8,'n21',13,15),39:('n18',16,'n21',13,18),42:('n21',10,'n21',13,21),45:('n24old',10,'n21',13,24),48:('n27',16,'n21',13,27),51:('n30new',22,'n21',13,30)}
# candidates from w1 improvements: target n, A new, Bnew n, nested column j
CANDS=[(45,'n21',24,13),(54,'n21',33,31),(54,'n12',42,34),(57,'n21',36,28),(60,'n21',39,31),(63,'n21',42,34),(66,'n21',45,37),(69,'n21',48,40),(72,'n21',51,43)]
Anew={'n21':{'K':K21,'t':tstar,'Ucol':np.array([0,0,4,0,0,1,0],dtype=np.int64),'stats':f21,'sizes':{'0':7721,'plus':7517,'minus':7517},'arr':A21cos},'n12':{'K':K12,'t':t12,'Ucol':np.array([0,0,0,2],dtype=np.int64),'stats':f12,'sizes':{'0':153,'plus':149,'minus':149},'arr':A12cos}}
cos_stat_cache={}
def coset_coord_stats(Aold,k):
 key=(Aold,k)
 if key in cos_stat_cache: return cos_stat_cache[key]
 arr=Aold and Anew[Aold]['arr']; st=Anew[Aold]['stats']; res={}
 for g,Xg in arr.items():
  wt=np.sum(Xg!=0,axis=1).astype(int); maxw=int(wt.max()); up=upows(2*maxw)
  # sum weights and counts by coordinate sign; square weights
  vals=Xg[:,k].astype(int)
  d={'counts':{},'wsum':{},'w2sum':{}}
  for sgn,val in [('0',0),('plus',1),('minus',-1)]:
   mask=vals==val; d['counts'][sgn]=int(mask.sum()); d['wsum'][sgn]=str(sum((up[int(w)] for w in wt[mask]),Decimal(0))); d['w2sum'][sgn]=str(sum((up[2*int(w)] for w in wt[mask]),Decimal(0)))
  res[g]=d
 cos_stat_cache[key]=res; return res
# Bnew stats from X candidates
Bstats={int(k):v for k,v in X['candidates'].items()}
# old D_B statistics by old coordinate sign
old_cache={}
def old_coord_stats(Bold,jold):
 key=(Bold,jold)
 if key in old_cache: return old_cache[key]
 D=Dold[Bold].astype(int); wt=np.sum(D!=0,axis=1); maxw=int(wt.max()); up=upows(2*maxw); vals=D[:,jold]
 res={}
 for sgn,val in [('0',0),('plus',1),('minus',-1)]:
  mask=vals==val; res[sgn]={'count':int(mask.sum()),'wsum':str(sum((up[int(w)] for w in wt[mask]),Decimal(0))),'w2sum':str(sum((up[2*int(w)] for w in wt[mask]),Decimal(0)))}
 old_cache[key]=res; return res
# get actual Bnew K rows from W5 Phase95 candidates
Knew95={x['n']:np.array(x['K_new_rows'],dtype=np.int64) for x in W5['single_column_candidates']}
print('Knew95 lens/ranks',[(n,K.shape,A.rank_mod7(K)) for n,K in Knew95.items()],flush=True)
out={'phase':96,'method':'Independent nested F2 reconstruction: B=Bnew actual Phase95 K rows; K_nested=[[U_nested,K_Anew],[K_Bnew,0]]; U nested single column j = -t_Anew; Bnew D coordinate distribution factorized exactly through old B factor and A_old cosets; exact additive Rphi/R2/Ea/target, Z product, Cfull via squared-weight group sums, Rfull=-lnCfull-target, HminusL=lnZ; rank/pivots actual rows; D cardinality exact; hit theorem product','candidates':[]}
for tn,Akey,Bn,j in CANDS:
 Bold,jold,Aold,k,nBold=BCFG[Bn]; Bnew=Knew95[Bn]; rB=A.rank_mod7(Bnew); nB=Bnew.shape[1]; Aconf=Anew[Akey]; rA=A.rank_mod7(Aconf['K']); nA=Aconf['K'].shape[1]
 # construct nested K rows
 U=np.zeros((rA,nB),dtype=np.int64); U[:,j]=Aconf['Ucol']
 K=np.zeros((rA+rB,nB+nA),dtype=np.int64); K[:rA,:nB]=U; K[:rA,nB:]=Aconf['K']; K[rA:,:nB]=Bnew
 rank=A.rank_mod7(K); Kr,piv=A.rref_mod7(K); piv=list(piv)
 # old B coordinate weighted/count stats
 os=old_coord_stats(Bold,jold); cs=coset_coord_stats(Aold,k)
 # Bnew coordinate counts and weighted sums (factorized)
 counts_new={s:sum(os[g]['count']*cs[g]['counts'][s] for g in ('0','plus','minus')) for s in ('0','plus','minus')}
 num_new={s:sum(Decimal(os[g]['wsum'])*Decimal(cs[g]['wsum'][s]) for g in ('0','plus','minus')) for s in ('0','plus','minus')}
 ZB=sum(num_new.values()) # should equal Z_Bnew
 # square-weight groups for Bnew coordinate
 sq_new={s:sum(Decimal(os[g]['w2sum'])*Decimal(cs[g]['w2sum'][s]) for g in ('0','plus','minus')) for s in ('0','plus','minus')}
 # exact Anew coset stats and sizes
 Ast=Aconf['stats']; sizes=Aconf['sizes']; Rg={g:Decimal(Ast[g]['R_phi']) for g in ('0','plus','minus')}; R2g={g:Decimal(Ast[g]['R2']) for g in ('0','plus','minus')}; Eag={g:Decimal(Ast[g]['Ea']) for g in ('0','plus','minus')}
 p={s:num_new[s]/ZB for s in ('0','plus','minus')}
 # Bnew stats from X
 bx=Bstats[Bn]; RB=Decimal(bx['Rphi_exact']); RB2=Decimal(bx['R2_exact']); EB=Decimal(bx['Ea_exact']); ZBx=Decimal(bx['Z_exact']); CB=Decimal(bx['Cfull_exact']); HB=Decimal(bx['HminusL_exact'])
 Rphi=sum(p[s]*Rg[s] for s in ('0','plus','minus'))+RB
 R2=sum(p[s]*R2g[s] for s in ('0','plus','minus'))+RB2
 Ea=sum(p[s]*Eag[s] for s in ('0','plus','minus'))+EB; target=Ea*ln1u
 Cf=sum((sq_new[s]/(ZB*ZB))*Decimal(Ast[s]['C_full']) for s in ('0','plus','minus'))
 Z=ZB*Decimal(Ast['0']['Z']); Rfull=-Cf.ln()-target; Hm=Z.ln()
 Dsize=sum(counts_new[s]*sizes[s] for s in ('0','plus','minus'))
 # current exact Rphi: for target n from PR rows (n45 target base in PR rows also)
 cur=Decimal(PR['rows'][str(tn)]['R_phi'])
 delta=Rphi-cur
 ent={'target_n':tn,'A_new':Akey,'B_new':Bn,'nB':nB,'nA':nA,'rank_A':rA,'rank_B':rB,'nested_col_j':j,'Ucol':Aconf['Ucol'].tolist(),'rank':rank,'expected_rank':rA+rB,'pivots':piv,'B_old':Bold,'j_old':jold,'A_old':Aold,'x_coord_k':k,'counts_Bnew_yj':counts_new,'D_size':int(Dsize),'D_sizes_Anew':sizes,'p_yj_exact':{s:str(p[s]) for s in p},'P_nonzero_exact':str(p['plus']+p['minus']),'Z_Bnew_calc':str(ZB),'Z_Bnew_expected':str(ZBx),'Z_nested':str(Z),'Cfull_Bnew_check_calc_from_sq':str(sum(sq_new.values())/(ZB*ZB)),'Cfull_Bnew_expected':str(CB),'Rphi_exact':str(Rphi),'R2_exact':str(R2),'Ea_exact':str(Ea),'target_exact':str(target),'Cfull_exact':str(Cf),'Rfull_exact':str(Rfull),'HminusL_exact':str(Hm),'current_Rphi':str(cur),'delta_new_minus_current':str(delta),'strict_lower':bool(Rphi<cur),'hit_theorem_nonzero':7**rank-1,'hit_note':'a(top rA)!=0 -> x=aK_Anew hits (K21/K12 brute bad0); a=0,b!=0 -> y=bK_Bnew hits by Phase95 Bnew hit theorem product factors -> all nonzero bad0'}
 out['candidates'].append(ent); print('NESTED n',tn,Akey,'Bnew',Bn,'j',j,'rank',rank,'piv',piv,'D',Dsize,'P',ent['P_nonzero_exact'][:20],'Rphi',str(Rphi)[:80],'cur',str(cur)[:60],'delta',str(delta)[:45],'strict',ent['strict_lower'],'Zcheck',ent['Z_Bnew_calc'][:25],ent['Z_Bnew_expected'][:25],'Ccheck',ent['Cfull_Bnew_check_calc_from_sq'][:20],str(CB)[:20],flush=True)
out['summary']={'n_distinct_targets':len(set(x['target_n'] for x in out['candidates'])),'targets':sorted(set(x['target_n'] for x in out['candidates'])),'best_per_target':{}}
for tn in sorted(set(x['target_n'] for x in out['candidates'])):
 best=min([x for x in out['candidates'] if x['target_n']==tn],key=lambda x:Decimal(x['Rphi_exact'])); out['summary']['best_per_target'][str(tn)]={'A_new':best['A_new'],'B_new':best['B_new'],'nested_col_j':best['nested_col_j'],'rank':best['rank'],'D':best['D_size'],'Rphi_exact':best['Rphi_exact'],'current_Rphi':best['current_Rphi'],'delta':best['delta_new_minus_current'],'strict_lower':best['strict_lower']}
json.dump(out,open(MY+'/outputs/audit_phase96_nested_candidates_clean.json','w'),indent=2); print('SUMMARY',out['summary'],flush=True); print('DONE')
