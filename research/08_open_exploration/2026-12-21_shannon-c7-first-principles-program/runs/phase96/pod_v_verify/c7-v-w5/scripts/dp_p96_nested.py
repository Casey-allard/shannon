import json,os
from decimal import Decimal,getcontext
getcontext().prec=250
R='/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program'; W=os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
w5=json.load(open(R+'/runs/phase95/pod_e_entropy/members/c7-e-w5/submission.json')); cc={c['n']:c for c in w5['single_column_candidates']}; w5n=json.load(open(R+'/runs/phase96/pod_e_entropy/members/c7-e-w5/outputs/ptc_phase96_nested_audit.json'))
# primitive float map
base={3:0.1524906629536505,6:0.296847404341358,9:0.418965287216711,12:0.5590882802896152,15:0.687484956050988,18:0.8201487036600246,21:0.9468978101681192,27:float(w5['baseline_n27']['R_phi_decimal300']),30:float(w5['baseline_n30_new']['R_phi_decimal300'])}
for n,c in cc.items(): base[n]=float(c['R_phi_decimal230'])
nested={}; nestedrec={}
for c in w5n['candidates']:
 n=c['n']; rf=float(c['R_phi_decimal']); rec={'name':c['id'],'Rphi':rf,'rank':c['rank'],'D':c['D'],'A':c['A'],'B_tag':c['B_tag'],'B_j':c['B_j'],'Rphi_exact':c['R_phi_decimal']}
 if n not in nested or rf<nested[n]: nested[n]=rf; nestedrec[n]=rec
print('nested best',{n:(round(nestedrec[n]['Rphi'],12),nestedrec[n]['rank'],nestedrec[n]['D']) for n in sorted(nested)},flush=True)
def dp(prims,L=300):
 D=[float('inf')]*(L+1); C=[None]*(L+1); D[0]=0.0; C[0]=()
 for n in range(1,L+1):
  for k,v in prims.items():
   if k<=n and D[n-k]+v<D[n]-1e-15: D[n]=D[n-k]+v; C[n]=C[n-k]+(k,)
 return D,C
old={**base}; new={**base,**nested}
Dold,Cold=dp(old); Dnew,Cnew=dp(new)
# compare old with w5 previous prop key_new_records floats
oldrows=w5['propagation']['key_new_records']; maxdiff=0
for k,r in oldrows.items():
 n=int(k); dv=abs(Dold[n]-float(r['new_R_phi'])); maxdiff=max(maxdiff,dv)
print('old DP vs w5 final prop maxdiff',maxdiff,'w5 improved count',len(oldrows),flush=True)
improved=[]
for n in range(1,301):
 if Dold[n]<float('inf') and Dnew[n]<Dold[n]-1e-12:
  improved.append({'n':n,'old_Rphi':Dold[n],'new_Rphi':Dnew[n],'gain':Dold[n]-Dnew[n],'old_comp':Cold[n],'new_comp':Cnew[n]})
print('NEW improved lengths',len(improved),[(x['n'],round(x['gain'],9),x['new_comp']) for x in improved[:24]],flush=True)
allrec=[{'n':n,'Rphi':Dnew[n],'comp':Cnew[n]} for n in range(1,301) if Dnew[n]<float('inf')]
# exact Decimal Rphi for improved/all new using exact nested strings and existing exact primitives: use float for all except improved compute Decimal sum primitives exact maps
# build exact primitive mapping
E={}
for n in [3,6,9,12,15,18,21,27,30]:
 # get exact from refs/w5
 if n==3: E[n]=Decimal('0.1524906629536505') # only DP composition unlikely for optimal >? replace later
 elif n==6: E[n]=Decimal('0.296847404341358')
 elif n==9: E[n]=Decimal('0.418965287216711')
 elif n==12: E[n]=Decimal('0.5590882802896152056630725901889409042927173821518227454162834114461013681824339571279788788947826285130935466148079285712287251582104172989587286000191160930231246166410671534140758813564619619625787174320565368613719478479975394')
 elif n==15: E[n]=Decimal('0.687484956050988')
 elif n==18: E[n]=Decimal('0.8201487036600246')
 elif n==21: E[n]=Decimal('0.94689781016811920848407990385664738689239968677828002732162022375246240552089736375890386750241387223362468166858027971389032610141557753502405733255882985517493402052689799205973312655834548107503372442905813473099734155118')
 elif n==27: E[n]=Decimal(w5['baseline_n27']['R_phi_decimal300'])
 elif n==30: E[n]=Decimal(w5['baseline_n30_new']['R_phi_decimal300'])
for n,c in cc.items(): E[n]=Decimal(c['R_phi_decimal230'])
for n in nested: E[n]=Decimal(nestedrec[n]['Rphi_exact'])
# only report Decimal sums for improved rows where all primitives exact (all are except n3/6/15/18 approximated; optimal comps should use base record multiples mostly); compute anyway using exact where available else float; mark.
for x in improved:
 s=Decimal(0)
 for k in x['new_comp']:
  if k in E and not (k in (3,6,15,18)): s+=E[k]
  else: s=Decimal(str(x['new_Rphi'])); break
 x['new_Rphi_exact_or_float']=str(s)
json.dump({'note':'independent float DP; exact string only if composition uses exact w5/base records; no global proof','old_dp_matches_w5_maxdiff':maxdiff,'nested_best':nestedrec,'improved_lengths':improved,'all_records_float':allrec},open(W+'/outputs/independent_phase96_nested_dp_propagation.json','w'),indent=1,default=list)
