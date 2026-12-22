import numpy as np,itertools,json,os,time,math
from collections import defaultdict,Counter
from decimal import Decimal,getcontext
getcontext().prec=250
R='/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program'; W=os.path.dirname(os.path.dirname(os.path.abspath(__file__))); FN={}; exec(open(os.path.join(os.path.dirname(os.path.abspath(__file__)),'verify_lib_ref.py')).read().split("from collections import Counter")[0],FN)
K9=[[1,4,0,5,0,6,1,6,4],[0,0,1,0,0,1,0,3,5],[0,0,0,0,1,4,2,4,6]]
K12=[[1,0,0,0,2,2,0,0,0,3,0,0],[0,1,0,0,0,0,2,5,4,0,0,4],[0,0,1,0,0,0,4,0,5,0,0,0],[0,0,0,1,0,4,6,5,6,0,2,0]]
K21=[[1,0,0,0,0,0,1,0,0,0,0,0,0,0,5,0,1,0,4,3,2],[0,1,0,0,0,0,3,0,0,0,0,0,0,0,0,0,6,3,0,2,0],[0,0,1,0,0,0,0,0,2,0,5,0,0,4,0,1,0,0,0,0,5],[0,0,0,1,0,2,0,0,0,0,0,0,0,0,3,0,0,2,0,0,0],[0,0,0,0,1,0,0,0,0,5,0,0,4,0,0,5,6,1,0,0,0],[0,0,0,0,0,0,0,1,4,0,0,0,0,1,0,2,0,0,0,0,0],[0,0,0,0,0,0,0,0,0,0,0,1,0,0,0,0,5,3,0,0,0]]
# Decimal constants
c=Decimal('0.900968867902419126236102319507445051165919162131857150053642755199782859224453230344')
for _ in range(14):
 f=8*c**3-4*c**2-4*c+1; fp=24*c*c-8*c-4; c=c-f/fp
u=Decimal(1)/(2*c); ln1u=(2*c).ln(); uf=float(u)
# D sets factor
D21=np.array(FN['mitm_D'](K21)); D9=np.array(FN['mitm_D'](K9)); D3=np.array([[0,0,0],[1,1,1],[6,6,6]],dtype=np.int8); D24old=np.array([np.concatenate([a,b]) for a in D21 for b in D3],dtype=np.int8); D18=np.array(FN['mitm_D'](K18 if False else [[1,0,0,0,0,0,1,0,4,0,0,0,3,5,2,1,0,0],[0,1,0,0,0,0,3,0,0,0,0,3,2,0,0,6,0,0],[0,0,1,0,2,0,0,0,0,0,0,2,0,3,0,0,0,0],[0,0,0,1,0,0,0,5,0,0,3,0,0,0,0,0,0,5],[0,0,0,0,0,1,0,0,0,0,0,0,0,0,5,0,5,3],[0,0,0,0,0,0,0,0,0,1,0,3,0,0,0,5,0,0]])); D27old=np.array([np.concatenate([a,b]) for a in D18 for b in D9],dtype=np.int8); D30=np.load(R+'/runs/phase94/pod_v_verify/c7-v-w5/outputs/candidate_n30_D.npy')
# materialize K12 cosets all ternary
T12=np.array(list(itertools.product([0,1,6],repeat=12)),dtype=np.int8); S12=(T12.astype(np.int64)@np.array(K12,dtype=np.int64).T)%7
A12={0:T12[np.all(S12==np.array([0,0,0,0]),axis=1)],'p':T12[np.all(S12==np.array([0,0,0,5]),axis=1)],'m':T12[np.all(S12==np.array([0,0,0,2]),axis=1)]}
print('K12 cosets',{k:len(v) for k,v in A12.items()},flush=True)
# materialize K21 cosets target 0, t*, -t* by MITM halves
vals=(0,1,6); L=np.array(list(itertools.product(vals,repeat=10)),dtype=np.int8); Rr=np.array(list(itertools.product(vals,repeat=11)),dtype=np.int8); S_L=(L.astype(np.int64)@np.array(K21,dtype=np.int64)[:,:10].T)%7; S_R=(Rr.astype(np.int64)@np.array(K21,dtype=np.int64)[:,10:].T)%7
dL=defaultdict(list); dR=defaultdict(list)
for i,s in enumerate(map(tuple,S_L)): dL[s].append(i)
for i,s in enumerate(map(tuple,S_R)): dR[s].append(i)
def cos21(t):
 rows=[]; tt=np.array(t,dtype=np.int64)
 for s,li in dL.items():
  need=tuple(int(x) for x in ((tt-s)%7)); ri=dR.get(need)
  if ri:
   for i in li:
    for j in ri: rows.append(np.concatenate([L[i],Rr[j]]))
 return np.array(rows,dtype=np.int8)
A21={0:D21,'p':cos21([0,0,3,0,0,6,0]),'m':cos21([0,0,4,0,0,1,0])}; print('K21 cosets sizes',{k:len(v) for k,v in A21.items()},flush=True)
def coset_stats(A,key,coord):
 rows=A[key]; wt=np.sum(rows!=0,axis=1); uw=np.array([u**int(w) for w in wt],dtype=object); Z=sum(uw,Decimal(0)); mask=rows[:,coord]==0; Z0=sum(uw[mask],Decimal(0)); return {'size':len(rows),'zero_count':int(mask.sum()),'Z_total':Z,'Z_zero':Z0,'pzero':Z0/Z}
st21={k:{kk:coset_stats(A21,k,kk) for kk in [10,13]} for k in [0,'p']}; st12={k:{kk:coset_stats(A12,k,kk) for kk in [10]} for k in [0,'p']}; print('stats21', {a:{b:(v['zero_count'],str(v['pzero'])[:20]) for b,v in x.items()} for a,x in st21.items()},flush=True)
# w2 Phase95 actual K_new map and w5 exact Rphi
w2=json.load(open(R+'/runs/phase95/pod_e_entropy/members/c7-e-w2/submission.json')); w5=json.load(open(R+'/runs/phase95/pod_e_entropy/members/c7-e-w5/submission.json')); Knew={r['n']:np.array(r['K_new'],dtype=np.int64) for r in w2['new_records']}; cc={r['n']:r for r in w5['single_column_candidates']}
# source Bnew structural data: n -> (Aoldname,BoldD,jold,k)
src={24:('n21',D3,0,10),33:('n12',D21,10,10),36:('n21',np.array(FN['mitm_D'](K15 if False else [[1,0,0,3,4,0,0,1,0,0,2,0,1,0,0],[0,1,0,2,0,0,0,3,0,0,0,0,6,0,3],[0,0,1,0,0,0,2,0,0,0,0,5,0,3,0],[0,0,0,0,0,1,0,0,5,0,5,3,0,0,0],[0,0,0,0,0,0,0,0,0,1,0,0,5,0,3]])),8,13),39:('n21',D18,16,13),42:('n21',D21,10,13),45:('n21',D24old,10,13),48:('n21',D27old,16,13),51:('n21',D30,22,13)}
srcinfo={}
for n,(Aold,DBold,jold,k) in src.items():
 wt=np.sum(DBold!=0,axis=1); cats=DBold[:,jold]; Z=Decimal(0); zc={0:Decimal(0),1:Decimal(0),6:Decimal(0)}; cnts={}
 for val in [0,1,6]:
  mask=cats==val; cnt=Counter(map(int,wt[mask])); cnts[val]={w:c for w,c in cnt.items()}; zc[val]=sum((Decimal(c)*(u**w) for w,c in cnt.items()),Decimal(0)); Z+=zc[val]
 pzero=zc[0]/Z; pnz=1-pzero; source= 'n33' if n==33 else None
 stA=st12 if Aold=='n12' else st21; ZA0=stA[0][k]['Z_total']; p0k0=stA[0][k]['pzero']; p0t=stA['p'][k]['pzero']; p0B=pzero*p0k0+pnz*p0t; pnzB=1-p0B
 N0=sum(cnts[0].values())*stA[0][k]['zero_count']+(sum(cnts[1].values())+sum(cnts[6].values()))*stA['p'][k]['zero_count']
 srcinfo[n]={'Aold':Aold,'jold':jold,'k':k,'ZB':str(Z),'pzero_y':str(pzero),'pnz_y':str(pnz),'N0_Bnew':int(N0),'D_Bnew':len(DBold)*(len(A12[0]) if Aold=='n12' else len(A21[0])),'pzero_Bnew':str(p0B),'pnz_Bnew':str(pnzB),'counts_zero_plus_minus':[sum(cnts[v].values()) for v in [0,1,6]]}; print('src',n,srcinfo[n]['counts_zero_plus_minus'],'D_B',srcinfo[n]['D_Bnew'],'N0',N0,'pnzB',str(pnzB)[:32],flush=True)
# exact factor R values: from w5 candidates and phase91 reference
base=json.load(open(R+'/runs/91_noop' if False else R+'/runs/phase91/pod_v_verify/c7-v-w5/outputs/independent_phase91_baseline_reference.json'))
F={l:{k:Decimal(base['factors'][l]['metrics'][k]) for k in ['Rphi']} for l in ['n12','n21']}
# nested best specs: n -> (Anew,Bnew,jouter)
specs={45:('n21',24,13),54:('n12',42,34),57:('n21',36,28),60:('n21',39,31),63:('n21',42,34),66:('n21',45,37),69:('n21',48,40),72:('n21',51,43)}
# exact coset R_t and delta from w5? use base factor Rphi base only; need R_A at t exact from independent a12/n21 coset audits stored baseline reference? search reference metrics only base. Use w5 exact? w5 factor audit JSON maybe exact Rphi coset. simpler use w5 ptc candidate delta exact? w5 Rphi_Bnew exact + R_A0 exact - delta_A*pnz. delta_A from base factor t metrics in reference maybe keys? inspect quickly fallback float; print base factor keys
print('base factor keys',base['factors']['n21'].keys(),list(base['factors']['n21']['metrics'].keys()))
# Use delta21/delta12 from PodE w5 factor audit? exact strings in w5 outputs ptc_phase96_factor_audit maybe load

fa=json.load(open(R+'/runs/phase96/pod_e_entropy/members/c7-e-w5/outputs/ptc_phase96_factor_audit.json'))
R0={A:Decimal(fa['cosets'][A]['0']['R_phi']) for A in ['n12','n21']}; Rt={A:Decimal(fa['cosets'][A]['1']['R_phi']) for A in ['n12','n21']}; deltaA={A:R0[A]-Rt[A] for A in R0}; print('R0', {A:str(R0[A])[:70] for A in R0}); print('delta', {A:str(deltaA[A]) for A in deltaA})
out={'factor_exact':{'R0':{A:str(R0[A]) for A in R0},'Rt':{A:str(Rt[A]) for A in Rt},'delta':{A:str(deltaA[A]) for A in deltaA}},'sources':srcinfo,'nested':{}}
# specs best per output length
specs={45:('n21',24,13),54:('n12',42,34),57:('n21',36,28),60:('n21',39,31),63:('n21',42,34),66:('n21',45,37),69:('n21',48,40),72:('n21',51,43)}
# include alternative n54 via A21,B33
alts=[('n54_alt',54,'n21',33,31)]
for nout,(Anew,Bnew,jout) in specs.items():
 KA=K21 if Anew=='n21' else K12; rA=7 if Anew=='n21' else 4; nA=21 if Anew=='n21' else 12; KB=Knew[Bnew]; rB=len(KB); nB=KB.shape[1]; U=np.zeros((rA,nB),dtype=np.int64); U[:,jout]=np.array([0,0,4,0,0,1,0] if Anew=='n21' else [0,0,0,2]); K=np.block([[U,np.array(KA,dtype=np.int64)],[KB,np.zeros((rB,nA),dtype=np.int64)]])%7; Rf,piv,rank=FN['rref'](K.tolist());
 # source Bnew zero coordinate count and pzero exact from formula
 s=srcinfo[Bnew]; N0=s['N0_Bnew']; DBnew=cc[Bnew]['D'];
 # outer Anew coset sizes zero,t via statsA new
 stA=st21 if Anew=='n21' else st12; kA=10 if Anew=='n21' else 10; sz0=stA[0][kA]['size']; szt=stA['p'][kA]['size']; D=nout if False else N0*sz0+(DBnew-N0)*szt
 pnz=Decimal(s['pnz_Bnew']); RB=Decimal(cc[Bnew]['R_phi_decimal230']); Rpred=RB+R0[Anew]+deltaA[Anew]*(-pnz) # R_A0 - delta*pnz
 # exact direct R_A term: R_A0 + sum pB(y) (R_A(target)-R_A0); p0*0 + pnz*(Rt-R0)= -delta*pnz
 print('nested',nout,'A',Anew,'B',Bnew,'j',jout,'rank',rank,'piv',piv,'D',D,'N0',N0,'DBnew',DBnew,'Rpred',str(Rpred)[:85],flush=True)
 out['nested'][str(nout)]={'Anew':Anew,'Bnew':Bnew,'j':jout,'K':K.tolist(),'rank':rank,'pivots':piv,'N0_Bnew':N0,'D_Bnew':DBnew,'D':D,'Rphi_formula_exact250':str(Rpred),'pnz_Bnew_exact':str(pnz),'R_Bnew_exact':str(RB)}
# alt n54 A21,B33
Anew='n21';Bnew=33;jout=31; KA=K21; rA=7;nA=21;KB=Knew[Bnew];rB=len(KB);nB=KB.shape[1]; U=np.zeros((rA,nB),dtype=np.int64); U[:,jout]=[0,0,4,0,0,1,0]; K=np.block([[U,np.array(KA,dtype=np.int64)],[KB,np.zeros((rB,nA),dtype=np.int64)]])%7; Rf,piv,rank=FN['rref'](K.tolist()); s=srcinfo[Bnew]; N0=s['N0_Bnew']; DBnew=cc[Bnew]['D']; stA=st21;kA=10;sz0=stA[0][kA]['size'];szt=stA['p'][kA]['size']; D=N0*sz0+(DBnew-N0)*szt; pnz=Decimal(s['pnz_Bnew']); RB=Decimal(cc[Bnew]['R_phi_decimal230']); Rpred=RB+R0[Anew]-deltaA[Anew]*pnz; print('nested n54_alt A21 B33 rank',rank,'piv',piv,'D',D,'R',str(Rpred)[:85],flush=True); out['nested']['n54_alt_A21_B33']={'Anew':'n21','Bnew':33,'j':jout,'K':K.tolist(),'rank':rank,'pivots':piv,'N0_Bnew':N0,'D_Bnew':DBnew,'D':D,'Rphi_formula_exact250':str(Rpred),'pnz_Bnew_exact':str(pnz)}
json.dump(out,open(W+'/outputs/independent_phase96_nested_candidates.json','w'),indent=1)
