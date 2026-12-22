#!/usr/bin/env python3
"""Phase-63 w1: verify K6min/K9C1/K3/K12 rows; construct contiguous tensor
products n15/n18/n21 and n24 options; exact rank/hitting all words/D-trie/
Rphi/R2/RJ/Rfull additive vs old records."""
import sys,os,json,math,time,itertools
sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from trie21 import trie_eval
from entropy_lib import OUT
K12=[[1,0,0,0,2,2,0,0,0,3,0,0],[0,1,0,0,0,0,2,5,4,0,0,4],[0,0,1,0,0,0,4,0,5,0,0,0],[0,0,0,1,0,4,6,5,6,0,2,0]]
K6=[[1,0,3,4,6,2],[0,1,0,3,2,0]]
K9=[[1,0,4,3,5,1,0,6,0],[0,1,2,0,0,4,0,5,3],[0,0,0,0,0,0,1,2,3]]
L3=[1,2,3]
def rank_mod7(rows):
 M=[[int(x)%7 for x in row] for row in rows]; R=len(M); C=len(M[0]); rr=0
 for c in range(C):
  p=next((i for i in range(rr,R) if M[i][c]),None)
  if p is None: continue
  M[rr],M[p]=M[p],M[rr]; iv=pow(M[rr][c],5,7); M[rr]=[(x*iv)%7 for x in M[rr]]
  for i in range(R):
   if i!=rr and M[i][c]:
    f=M[i][c]; M[i]=[(M[i][k]-f*M[rr][k])%7 for k in range(C)]
  rr+=1
  if rr==R: break
 return rr
def block(parts):
 n=sum(len(p[0]) for p in parts); rows=[]; off=0
 for K in parts:
  w=len(K[0])
  for r in K: rows.append([0]*off+list(r)+[0]*(n-off-w))
  off+=w
 return rows
def hitting_all(K,n,chunk=80000,do=True):
 if not do: return None
 r=len(K); N=7**r-1; Km=np.array(K,dtype=np.int64)%7; bad=0; total=0
 for start in range(1,N+1,chunk):
  end=min(N,start+chunk-1); idx=np.arange(start,end+1,dtype=np.int64); coeff=np.zeros((len(idx),r),dtype=np.int64); z=idx.copy()
  for j in range(r-1,-1,-1): coeff[:,j]=z%7; z//=7
  V=(coeff@Km)%7
  bm=~np.any((V==3)|(V==4),axis=1); bad+=int(np.sum(bm)); total+=len(idx)
 return {'words_checked':total,'bad':bad,'hitting_all':bad==0}
def main():
 t0=time.time(); out={'factors':{},'products':{}}; names=[('K12_D153',K12),('K6_Rphimin',K6),('K9_C1',K9),('K3_line_L123',[L3])]
 for nm,K in names:
  r=rank_mod7(K); n=len(K[0]); h=hitting_all(K,n); rr=trie_eval(nm,K,n,check_hit=False); rec={'n':n,'rank':r,'K':K,'hitting':h,'D':rr['D_size'],'Z':rr['Z'],'Ea':rr['Ea'],'target':rr['target'],'C_full':rr['C_full'],'R2':rr['R2'],'R_phi':rr['R_phi'],'R_J':rr['R_J'],'R_full':rr['R_full'],'HminusL':rr['HminusL']}; out['factors'][nm]=rec; print('FACTOR',nm,'rank',r,'D',rr['D_size'],'hit',h,'R2',rr['R2'],'Rphi',rr['R_phi'],'RJ',rr['R_J'],'Rfull',rr['R_full'],'HL',rr['HminusL'],flush=True)
 f=out['factors']; f12=f['K12_D153']; f6=f['K6_Rphimin']; f9=f['K9_C1']; f3=f['K3_line_L123']
 prods=[
  ('n15_D153_x_line',[K12,[L3]],'n15'),('n18_D153_x_K6min',[K12,K6],'n18'),('n21_D153_x_K9C1',[K12,K9],'n21'),
  ('n24_n12sq',[K12,K12],'n24'),('n24_n15_x_n9',[K12,[L3],K9],'n24'),('n24_n12_x_K6sq',[K12,K6,K6],'n24'),('n24_K6pow4',[K6,K6,K6,K6],'n24'),
 ]
 for nm,parts,grp in prods:
  K=block(parts); n=len(K[0]); r=rank_mod7(K); th=time.time(); h=hitting_all(K,n); th=time.time()-th
  te=time.time(); rr=trie_eval(nm,K,n,check_hit=False); te=time.time()-te
  expected={'R2':0,'R_phi':0,'R_J':0,'R_full':0,'target':0,'Ea':0,'D':1,'Z':1}
  # map parts to factors
  facmap={id(K12):f12,id(K6):f6,id(K9):f9,id([L3]):None}
  for p in parts:
   if p is K12: fr=f12
   elif p is K6: fr=f6
   elif p is K9: fr=f9
   else: fr=f3
   expected['R2']+=fr['R2']; expected['R_phi']+=fr['R_phi']; expected['R_J']+=fr['R_J']; expected['R_full']+=fr['R_full']; expected['target']+=fr['target']; expected['Ea']+=fr['Ea']; expected['D']*=fr['D']; expected['Z']*=fr['Z']
  rec={'n':n,'rank':r,'K':K,'hitting':h,'hitting_wall':round(th,2),'trie_wall':round(te,2),'D':rr['D_size'],'Z':rr['Z'],'Ea':rr['Ea'],'target':rr['target'],'C_full':rr['C_full'],'R2':rr['R2'],'R_phi':rr['R_phi'],'R_J':rr['R_J'],'R_full':rr['R_full'],'HminusL':rr['HminusL'],'expected_additive':expected,'deltas':{k:rr[k]-expected[k] for k in ['R2','R_phi','R_J','R_full','target','Ea']},'D_mult_delta':rr['D_size']-expected['D']}
  out['products'][nm]=rec; print('PRODUCT',nm,'n',n,'rank',r,'hit',h,'D',rr['D_size'],'R2',rr['R2'],'Rphi',rr['R_phi'],'RJ',rr['R_J'],'Rfull',rr['R_full'],'HL',rr['HminusL'],'deltas',rec['deltas'],'Ddelta',rec['D_mult_delta'],'hit_wall',round(th,2),'trie_wall',round(te,2),flush=True)
 # records summary
 out['record_summary']={'n15':{'new_Rphi':out['products']['n15_D153_x_line']['R_phi'],'old_Rphi':0.721743971163,'improvement':0.721743971163-out['products']['n15_D153_x_line']['R_phi'],'D':out['products']['n15_D153_x_line']['D'],'rank':out['products']['n15_D153_x_line']['rank']},'n18':{'new_Rphi':out['products']['n18_D153_x_K6min']['R_phi'],'old_Rphi':0.859365582298,'improvement':0.859365582298-out['products']['n18_D153_x_K6min']['R_phi'],'D':out['products']['n18_D153_x_K6min']['D'],'rank':out['products']['n18_D153_x_K6min']['rank']},'n21':{'new_Rphi':out['products']['n21_D153_x_K9C1']['R_phi'],'old_Rphi':0.998936099358,'improvement':0.998936099358-out['products']['n21_D153_x_K9C1']['R_phi'],'D':out['products']['n21_D153_x_K9C1']['D'],'rank':out['products']['n21_D153_x_K9C1']['rank']},'n24_options':{nm:{'Rphi':out['products'][nm]['R_phi'],'R2':out['products'][nm]['R2'],'D':out['products'][nm]['D'],'rank':out['products'][nm]['rank']} for nm in out['products'] if nm.startswith('n24')}}
 # choose best n24 by Rphi
 n24s=[(nm,rec) for nm,rec in out['products'].items() if nm.startswith('n24')]; best24=min(n24s,key=lambda kv:kv[1]['R_phi']); out['record_summary']['n24_best']={'name':best24[0],'Rphi':best24[1]['R_phi'],'R2':best24[1]['R2'],'RJ':best24[1]['R_J'],'Rfull':best24[1]['R_full'],'D':best24[1]['D'],'rank':best24[1]['rank']}
 # note rank corrections
 out['rank_note']='Verified actual ranks by rank_mod7: K6_Rphimin has rank2 (not3); K12 rank4; K9 rank3; K3 rank1. Hence n18=D153×K6min rank6 (not7); n24 all four options rank8 (not10/12) because K6min rank2; n15 rank5,n21 rank7 as expected. All values verified directly.'
 out['wall']=round(time.time()-t0,2)
 with open(OUT/'tensor_products.json','w') as f: json.dump(out,f,indent=1)
 print('SUMMARY',json.dumps(out['record_summary'],indent=1),'wall',out['wall'],flush=True)
if __name__=='__main__': main()
