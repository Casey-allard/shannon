#!/usr/bin/env python3
"""Independent reconstruction/audit of all 8 PodE expanded Phase95 F2 base records + 91-length propagation."""
import os,sys,json,time,functools
from decimal import Decimal,getcontext
import numpy as np
CR=os.path.abspath(os.path.join(os.path.dirname(__file__),'../../../../..')); MY=os.path.dirname(os.path.dirname(os.path.abspath(__file__))); sys.path.insert(0,CR+'/runs/phase86/pod_e_entropy/members/c7-e-w5/scripts'); import audit_lib as A
W5=json.load(open(CR+'/runs/phase95/pod_e_entropy/members/c7-e-w5/submission.json')); cands=W5['single_column_candidates']; props=W5['propagation']['key_new_records']; improved=W5['propagation']['improved_lengths']
K21=[[1,0,0,0,0,0,1,0,0,0,0,0,0,0,5,0,1,0,4,3,2],[0,1,0,0,0,0,3,0,0,0,0,0,0,0,0,0,6,3,0,2,0],[0,0,1,0,0,0,0,0,2,0,5,0,0,4,0,1,0,0,0,0,5],[0,0,0,1,0,2,0,0,0,0,0,0,0,0,3,0,0,2,0,0,0],[0,0,0,0,1,0,0,0,0,5,0,0,4,0,0,5,6,1,0,0,0],[0,0,0,0,0,0,0,1,4,0,0,0,0,1,0,2,0,0,0,0,0],[0,0,0,0,0,0,0,0,0,0,0,1,0,0,0,0,5,3,0,0,0]]
K12=[[1,0,0,0,2,2,0,0,0,3,0,0],[0,1,0,0,0,0,2,5,4,0,0,4],[0,0,1,0,0,0,4,0,5,0,0,0],[0,0,0,1,0,4,6,5,6,0,2,0]]
K18=[[1,0,0,0,0,0,1,0,4,0,0,0,3,5,2,1,0,0],[0,1,0,0,0,0,3,0,0,0,0,3,2,0,0,6,0,0],[0,0,1,0,2,0,0,0,0,0,0,2,0,3,0,0,0,0],[0,0,0,1,0,0,0,5,0,0,3,0,0,0,0,0,0,5],[0,0,0,0,0,1,0,0,0,0,0,0,0,0,5,0,5,3],[0,0,0,0,0,0,0,0,0,1,0,3,0,0,0,5,0,0]]
K9=[[1,4,0,5,0,6,1,6,4],[0,0,1,0,0,1,0,3,5],[0,0,0,0,1,4,2,4,6]]
# exact factor/coset stats
def load_json(p): return json.load(open(p))
f21=load_json(CR+'/runs/phase94/pod_v_verify/c7-v-w4/outputs/_exact94_A0_dec.json'); f21p=load_json(CR+'/runs/phase94/pod_v_verify/c7-v-w4/outputs/_exact94_Ap_dec.json'); f21m=load_json(CR+'/runs/phase94/pod_v_verify/c7-v-w4/outputs/_exact94_Am_dec.json')
c12=load_json(MY+'/outputs/audit_phase95_candidate_n33_exact_clean.json')['cosets']; C12={'zero':c12['0'],'plus':c12['1'],'minus':c12['-1']}
# conventions: A=n21 t*=(0,0,3,0,0,6,0); U=-t*=[0,0,4,0,0,1,0]; target=-U*y = y_j*t*, so y_j=+1 -> plus t* (f21p), y_j=-1 -> minus (f21m).
# A=n12: U=[0,0,0,2]; target=y_j*t12 with t12=[0,0,0,5]; y_j=+1 -> c12 key '-1' (target [0,0,0,5]); y_j=-1 -> key '1' (target [0,0,0,2]).
Acos={'n21':{'zero':f21,'plus':f21p,'minus':f21m,'sizes':{'zero':7721,'plus':7517,'minus':7517}},'n12':{'zero':C12['zero'],'plus':C12['plus'],'minus':C12['minus'],'sizes':{'zero':153,'plus':149,'minus':149}}}
# For n12 map y+ -> plus label should be coset key '-1'; y- -> '1'
Acos['n12']['plus']=C12['minus']; Acos['n12']['minus']=C12['plus']
D9=A.build_D_mitm(K9); D18=A.build_D_mitm(K18); D21=A.build_D_mitm(K21)
# Build factor D arrays per B using candidate bottom blocks
cand_by_n={x['n']:x for x in cands}
def bottomK(n,B,rA,Blen):
 x=cand_by_n[n]; K=np.array(x['K_new_rows']); return K[rA:,:Blen]
D3=A.build_D_mitm(bottomK(24,'n3',7,3)); K15=bottomK(36,'n15',7,15); K18b=bottomK(39,'n18',7,18); K21b=bottomK(42,'n21',7,21)
D15=A.build_D_mitm(K15); D18b=A.build_D_mitm(K18b); D21b=A.build_D_mitm(K21b)
D24=np.array([np.concatenate([a.astype(np.int8),b.astype(np.int8)]) for a in D21b for b in D3],dtype=np.int8) # KB n45 block n21 cols0..20 then K3 cols21..23
D27=np.array([np.concatenate([a.astype(np.int8),b.astype(np.int8)]) for a in D18b for b in D9],dtype=np.int8) # KB n48 K18 cols0..17 then K9 cols18..26
D30new=np.load(CR+'/runs/phase94/pod_v_verify/c7-v-w4/outputs/candidate94_Dnew.npy')
Dmap={'n3':D3,'n15':D15,'n18':D18b,'n21':D21b,'n24':D24,'n27':D27,'n30new':D30new}
print('DB sizes',{k:len(v) for k,v in Dmap.items()},flush=True)
# factor stats exact approximate from trie_decimal for n3,n15; load additive/known for others
getcontext().prec=100
def trie_dec(D,prec=80,want=True):
 ds=A.trie_decimal(D,prec=prec,want_levels=want)
 def rec(v):
  if isinstance(v,Decimal): return str(v)
  if isinstance(v,dict): return {k:rec(x) for k,x in v.items()}
  if isinstance(v,list): return [rec(x) for x in v]
  return v
 return rec(ds)
s3=trie_dec(D3); s15=trie_dec(D15); print('s3 Rphi',s3['R_phi'][:80],'s15 Rphi',s15['R_phi'][:80],flush=True)
s18=load_json(CR+'/runs/phase90/pod_e_entropy/members/c7-e-w5/outputs/ptc_phase90_factor_decimals.json')['n18']['decimal']; s18={k:s18[k] for k in ('R_phi','R2','R_J','R_full','Ea','target','C_full','Z')}; s18['HminusL']=str(Decimal(s18['Z']).ln())
s21={k:f21[k] for k in ('R_phi','R2','R_J','R_full','Ea','target','C_full','Z','HminusL')}; s21['levels']=f21['levels']
# n24 = n21+n3 additive
def add_stats(a,b):
 out={}
 for k in ('R_phi','R2','R_J','R_full','Ea','target'): out[k]=str(Decimal(a[k])+Decimal(b[k]))
 out['C_full']=str(Decimal(a['C_full'])*Decimal(b['C_full'])); out['Z']=str(Decimal(a['Z'])*Decimal(b['Z'])); out['HminusL']=str(Decimal(out['Z']).ln())
 if 'levels' in a and 'levels' in b:
  out['levels']={kk:[str(Decimal(x)+Decimal(y)) for x,y in zip(a['levels'][kk],b['levels'][kk])] for kk in ('EC',)}
 return out
s24=add_stats(s21,s3)
n27clean=load_json(CR+'/runs/phase90/pod_v_verify/c7-v-w4/outputs/audit_phase90_n27_newrecord_clean.json')['n27_new_record']['exact_additive_sums']; s27={k:n27clean[k] for k in ('R_phi','R2','R_J','R_full','Ea','target','C_full','Z','HminusL')}
w2c=load_json(CR+'/runs/phase94/pod_v_verify/c7-v-w2/outputs/candidate_exact180_coset.json')['combined']; s30={k:w2c[k] for k in ('R_phi','R2','R_J','R_full','Ea','target','Z','HminusL')}; s30['C_full']=w2c['C_half']
Smap={'n3':s3,'n15':s15,'n18':s18,'n21':s21,'n24':s24,'n27':s27,'n30new':s30}
# exact u, ln1u
u=Decimal(f21['u']); ln1u=Decimal(f21['ln1u']); Z21=Decimal(s21['Z'])
# audit each candidate
out={'phase':95,'method':'Independent actual K_new rows structure/rank/D/count/hit theorem; exact additive Rphi/R2/Ea/target/Z/Cfull/Rfull/HminusL via B factor stats + coset stats; compare w5 exact230; propagation generated from base + k*n21','candidates':{},'propagation':{}}
for x in cands:
 n=x['n']; Akey=x['A']; Bkey=x['B']; j=x['j']; K=np.array(x['K_new_rows'],dtype=np.int64); rA={'n21':7,'n12':4}[Akey]; rB={'n3':1,'n15':5,'n18':6,'n21':7,'n24':8,'n27':9,'n30new':10}[Bkey]; nA=21 if Akey=='n21' else 12; nB=n-nA
 KA=K[:rA,nB:]; U=K[:rA,:nB]; KB=K[rA:,:nB]; KAexp=np.array(K21 if Akey=='n21' else K12,dtype=np.int64)
 rank=A.rank_mod7(K); Kr,piv=A.rref_mod7(K); piv=list(piv); Uexp=np.zeros((rA,nB),dtype=np.int64); Uexp[:,j]=(np.array([0,0,4,0,0,1,0] if Akey=='n21' else [0,0,0,2],dtype=np.int64))
 tA=[0,0,3,0,0,6,0] if Akey=='n21' else [0,0,0,5]
 # D_B factor and probabilities
 DB=Dmap[Bkey]; wB=np.sum(DB!=0,axis=1).astype(int); ZB=Decimal(Smap[Bkey]['Z']); upow={0:Decimal(1)}
 for wi in sorted(set(int(z) for z in wB)):
  while len(upow)<=wi: upow[len(upow)]=upow[len(upow)-1]*u
 pB=[upow[int(wi)]/ZB for wi in wB]; coord=DB[:,j]; p0=sum(pB[i] for i in range(len(DB)) if int(coord[i])==0); pp=sum(pB[i] for i in range(len(DB)) if int(coord[i])==1); pm=sum(pB[i] for i in range(len(DB)) if int(coord[i])==-1)
 # coset sizes/mapping: for n21 plus=target +t*; yj=+1 -> plus; n12 plus label target t12=[0,0,0,5] assigned to y+ in Acos
 Ac=Acos[Akey]; sz0=Ac['sizes']['zero']; szp=Ac['sizes']['plus']; szm=Ac['sizes']['minus']; n0=int((coord==0).sum()); np_=int((coord==1).sum()); nm=int((coord==-1).sum()); Dformula=n0*sz0+np_*szp+nm*szm
 # exact metrics formula
 RB=Smap[Bkey]; RA0=Ac['zero']; RAp=Ac['plus']; RAm=Ac['minus']
 rphi=Decimal(RB['R_phi'])+p0*Decimal(RA0['R_phi'])+pp*Decimal(RAp['R_phi'])+pm*Decimal(RAm['R_phi'])
 r2=Decimal(RB['R2'])+p0*Decimal(RA0['R2'])+pp*Decimal(RAp['R2'])+pm*Decimal(RAm['R2'])
 ea=Decimal(RB['Ea'])+p0*Decimal(RA0['Ea'])+pp*Decimal(RAp['Ea'])+pm*Decimal(RAm['Ea'])
 target=ea*ln1u
 # Cfull exact sum rows squared * conditional coset Cfull
 Cf=Decimal(0)
 for i in range(len(DB)):
  g=int(coord[i]); RA=RA0 if g==0 else (RAp if g==1 else RAm); Cf+=pB[i]*pB[i]*Decimal(RA['C_full'])
 Ztot=Decimal(RB['Z'])*Decimal(RA0['Z']); rfull=-Cf.ln()-target; hm=Ztot.ln()
 w5r=Decimal(x['R_phi_decimal230']); w5r2=Decimal(x['R2_decimal230']); old=w5r-Decimal(x['delta_vs_current_record'])
 i_r=next((i for i,(a,b) in enumerate(zip(str(rphi),str(w5r))) if a!=b),min(len(str(rphi)),len(str(w5r)))); i_2=next((i for i,(a,b) in enumerate(zip(str(r2),str(w5r2))) if a!=b),min(len(str(r2)),len(str(w5r2))))
 ent={'n':n,'A':Akey,'B':Bkey,'j':j,'nA':nA,'nB':nB,'rA':rA,'rB':rB,'U_nonzero_expected':bool(np.array_equal(U%7,Uexp%7)),'KA_equals_expected':bool(np.array_equal(KA%7,KAexp%7)),'KB_rank':A.rank_mod7(KB),'KB_rank_expected':rB,'rank':rank,'pivots':piv,'pivots_match_w5':piv==x['pivots'],'rank_match':rank==x['rank'],'D_size':int(Dformula),'D_expected_w5':x['D'],'D_formula':f'{n0}*{sz0} + {np_}*{szp} + {nm}*{szm}','counts_yj':{'zero':n0,'plus':np_,'minus':nm},'D_formula_matches_w5':int(Dformula)==x['D'],'hit_theorem_nonzero':7**rank-1,'hit_note':'a(top rA)!=0 -> x=aK_A hits (A factor K21/K12 brute bad0); a=0,b!=0 -> y=bK_B hits (B factor hit bad0 theorem) -> all nonzero bad0','Rphi_exact':str(rphi),'Rphi_w5':str(w5r),'Rphi_match_chars':i_r,'R2_exact':str(r2),'R2_w5':str(w5r2),'R2_match_chars':i_2,'old_current_Rphi_from_w5':str(old),'new_minus_old':str(rphi-old),'strict_lower':bool(rphi<old),'Ea_exact':str(ea),'target_exact':str(target),'Cfull_exact':str(Cf),'Z_exact':str(Ztot),'Rfull_exact':str(rfull),'HminusL_exact':str(hm),'deltas_float':{'Rphi':float(rphi-old)}}
 out['candidates'][str(n)]=ent; print('CAND',n,Akey,Bkey,'j',j,'rank',rank,'pivOK',piv==x['pivots'],'UOK',ent['U_nonzero_expected'],'KAOK',ent['KA_equals_expected'],'KBrank',ent['KB_rank'],'D',Dformula,'formulaOK',ent['D_formula_matches_w5'],'matchRphiChars',i_r,'matchR2Chars',i_2,'delta',str(rphi-old)[:36],'strict',ent['strict_lower'],flush=True)
# propagation all base + k*n21
n21R=Decimal(s21['R_phi']); n21R2=Decimal(s21['R2']); base_small={'24':out['candidates']['24']};
prop_rows={}
for b in out['candidates']:
 bi=out['candidates'][b]; bn=int(b); br=bi['rank']; bD=bi['D_size']; bR=Decimal(bi['Rphi_exact']); bR2=Decimal(bi['R2_exact'])
 k=0
 while bn+21*k<=300:
  nn=bn+21*k; newR=bR+k*n21R; newR2=bR2+k*n21R2; old=Decimal(props[str(nn)]['old_R_phi']); w5new=Decimal(props[str(nn)]['new_R_phi'])
  # new should be <= existing best; if duplicate (residue3 n45+) only keep lower (larger delta)
  rec={'n':nn,'base':bn,'k':k,'rank':br+7*k,'D':bD*(7721**k),'R_phi':str(newR),'R2':str(newR2),'old_R_phi':str(old),'delta':str(old-newR),'new_minus_old':str(newR-old),'strict_lower':bool(newR<old),'w5_match_chars':next((i for i,(a,c) in enumerate(zip(str(newR),str(w5new))) if a!=c),min(len(str(newR)),len(str(w5new)))),'R2_w5_match_chars':next((i for i,(a,c) in enumerate(zip(str(newR2),str(props[str(nn)]['R2_additive']))) if a!=c),min(len(str(newR2)),len(str(props[str(nn)]['R2_additive']))))}
  if nn not in prop_rows or newR<Decimal(prop_rows[nn]['R_phi']): prop_rows[nn]=rec
  k+=1
out['propagation']={'n_lengths':len(prop_rows),'lengths':sorted(prop_rows),'w5_lengths_equal':sorted(int(z) for z in prop_rows)==sorted(improved),'all_strict_lower':all(prop_rows[n]['strict_lower'] for n in prop_rows),'min_w5_match_chars':min(prop_rows[n]['w5_match_chars'] for n in prop_rows),'min_R2_match_chars':min(prop_rows[n]['R2_w5_match_chars'] for n in prop_rows),'rows':{str(n):prop_rows[n] for n in sorted(prop_rows)}}
print('PROP n',len(prop_rows),'equal',out['propagation']['w5_lengths_equal'],'all strict',out['propagation']['all_strict_lower'],'min w5 match chars',out['propagation']['min_w5_match_chars'],'min R2 chars',out['propagation']['min_R2_match_chars'],'lengths',sorted(prop_rows),flush=True)
json.dump(out,open(MY+'/outputs/audit_phase95_expanded_records_clean.json','w'),indent=2); print('DONE')
