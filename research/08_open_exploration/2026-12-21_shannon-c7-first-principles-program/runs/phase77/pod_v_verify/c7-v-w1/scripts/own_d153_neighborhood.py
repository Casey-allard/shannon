#!/usr/bin/env python3
import sys,json,time,itertools
sys.path.insert(0,'scripts')
from own_n12_eval import evalk,rref,hitting
K=[[1,0,0,0,4,0,3,2,3,0,0,1],[0,1,0,0,2,0,3,1,6,2,0,4],[0,0,1,0,0,2,0,2,0,0,3,0],[0,0,0,1,0,0,5,0,3,0,0,0]]
R0,piv=rref(K); base=evalk(R0); basehit=hitting(R0); print('BASE',basehit[:2],{k:base[k] for k in ['D','R_phi','R2','RJ','Rfull']},flush=True)
t0=time.time(); swaps=[]
# all 66 column swaps; K' swap columns i,j
for i in range(12):
 for j in range(i+1,12):
  K2=[row[:] for row in K]; 
  for row in K2: row[i],row[j]=row[j],row[i]
  R,pivs=rref(K2); rr=evalk(R); swaps.append({'i':i,'j':j,'pivots':pivs,'D':rr['D'],'R_phi':rr['R_phi'],'R2':rr['R2'],'RJ':rr['RJ'],'Rfull':rr['Rfull'],'K_rref':R})
print('swaps wall',round(time.time()-t0,1),'count',len(swaps),'best',min(swaps,key=lambda x:x['R_phi']),flush=True)
# single-entry edits all 4*12*6
t0=time.time(); edits=[]; nrank=0; nhit=0; nfeas=0; feas=[]
for i in range(4):
 for j in range(12):
  orig=K[i][j]
  for val in range(7):
   if val==orig:continue
   K2=[row[:] for row in K];K2[i][j]=val
   R,pivs=rref(K2)
   if len(R)!=4:nrank+=1;continue
   bad,total,_=hitting(R)
   if bad!=0:nhit+=1;continue
   nfeas+=1;rr=evalk(R)
   rec={'i':i,'j':j,'old':orig,'new':val,'pivots':pivs,'D':rr['D'],'R_phi':rr['R_phi'],'R2':rr['R2'],'RJ':rr['RJ'],'Rfull':rr['Rfull'],'K_rref':R};edits.append(rec);feas.append(rec)
   print('EDITFEAS',i,j,orig,val,'D',rr['D'],'Rphi',rr['R_phi'],flush=True)
print('edits wall',round(time.time()-t0,1),'total',288,'rankfail',nrank,'hitfail',nhit,'feasible',nfeas,'best',None if not feas else min(feas,key=lambda x:x['R_phi']),flush=True)
out={'baseline':{'hitting':basehit[:2],'D':base['D'],'R_phi':base['R_phi'],'R2':base['R2'],'RJ':base['RJ'],'Rfull':base['Rfull'],'pivots':piv,'RREF':R0},'swaps_count':len(swaps),'swaps_best':min(swaps,key=lambda x:x['R_phi']),'swaps_min_max':[min(x['R_phi'] for x in swaps),max(x['R_phi'] for x in swaps)],'swaps':swaps,'edits_total':288,'edits_rankfail':nrank,'edits_hitfail':nhit,'edits_feasible':nfeas,'edits_best':None if not feas else min(feas,key=lambda x:x['R_phi']),'edits':edits}
open('outputs/own_d153_neighborhood.json','w').write(json.dumps(out,indent=1))
