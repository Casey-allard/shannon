#!/usr/bin/env python3
"""Phase 44: block factorization / mutual information / decomposability of known n6,n9,n3 crystals and products."""
import itertools,json,math,os,numpy as np
HERE=os.path.dirname(os.path.dirname(os.path.abspath(__file__)));OUT=os.path.join(HERE,'outputs');os.makedirs(OUT,exist_ok=True)
P=7;ln7=math.log(7)
# K bases (rows)
K_H=np.array([[1,2,3]]) # n3 H hitting line; support hyperplane (same values)
Kstar=np.array([[4,2,1,4,3,0],[4,3,1,1,0,2]]) # n6 orbit5 canonical (R2 .030747)
K9=np.array([[4,5,0,2,5,1,1,0,0],[5,3,4,5,5,6,6,1,1],[0,0,0,0,0,0,1,2,3]]) # n9 baseline
# rank mod7
def rank7(M):
 M=np.array(M,dtype=int)%7; r=0;n=M.shape[1]
 for c in range(n):
  piv=None
  for i in range(r,M.shape[0]):
   if M[i,c]%7:piv=i;break
  if piv is None:continue
  M[[r,piv]]=M[[piv,r]];inv=pow(int(M[r,c]),-1,7);M[r]=M[r]*inv%7
  for i in range(M.shape[0]):
   if i!=r and M[i,c]%7:M[i]=(M[i]-M[i,c]*M[r])%7
  r+=1
  if r==M.shape[0]:break
 return r
# decomposable K over coordinate subset A: dim(K∩V_A)+dim(K∩V_B)=k
def decomposable(K):
 r,n=K.shape;out=[]
 for mask in range(1,(1<<n)-1):
  A=[i for i in range(n) if mask>>i&1];B=[i for i in range(n) if not mask>>i&1]
  dA=r-rank7(K[:,B]);dB=r-rank7(K[:,A])
  if dA+dB==r:out.append(A)
 return out
# MI for partition A|B: (rank K_A + rank K_B -k) ln7
def blockmi(K,A):
 r,n=K.shape;B=[i for i in range(n) if i not in A]
 return {'partition':[len(A),len(B)],'rank_K_A':rank7(K[:,A]),'rank_K_B':rank7(K[:,B]),'dimK':r,'MI_coeff_ln7':rank7(K[:,A])+rank7(K[:,B])-r,'MI':(rank7(K[:,A])+rank7(K[:,B])-r)*ln7,'H_total':(n-r)*ln7,'d_A':n-r-(len(B)-rank7(K[:,B])),'d_B':n-r-(len(A)-rank7(K[:,A]))}
out={'formula':'For uniform p on H=Kperp (coset), H_total=(n-k)ln7; marginal on block A uniform on subgroup dim d_A=Hdim-(|B|-rank K_B); d_B=Hdim-(|A|-rank K_A); mutual information I(A;B)=(rank K_A+rank K_B-dimK)ln7 = H_A+H_B-H_total >=0. Product iff I=0 iff K=K_A xor K_B (block diagonal under that partition).'}
# decomposability checks full
for nm,K in [('n3_H',K_H),('n6_Kstar',Kstar),('n9_baseline',K9)]:
 out['decomposable_'+nm]={'n':K.shape[1],'dimK':K.shape[0],'nontrivial_block_decompositions':decomposable(K),'indecomposable_over_all_coordinate_bipartitions':len(decomposable(K))==0}
# MI natural partitions
out['block_MI']={
 'n3_H_1_2':blockmi(K_H,[0]),
 'n6_Kstar_3_3':blockmi(Kstar,[0,1,2]),
 'n9_baseline_6_3':blockmi(K9,[0,1,2,3,4,5]),
 'n9_baseline_1_8':blockmi(K9,[0]),
}
# product states natural block partition=whole factors => blockdiag K, MI=0
n12K=np.zeros((4,12),dtype=int);n12K[:2,:6]=Kstar;n12K[2:,6:]=Kstar
n15K=np.zeros((5,15),dtype=int);n15K[:2,:6]=Kstar;n15K[2:,6:]=K9
n18K=np.zeros((6,18),dtype=int);n18K[:3,:9]=K9;n18K[3:,9:]=K9
n21K=np.zeros((7,21),dtype=int);n21K[:4,:12]=n12K;n21K[4:,12:]=K9
for nm,K,A in [('n12_Kstar_x_Kstar',n12K,[0,1,2,3,4,5]),('n15_Kstar_x_K9',n15K,[0,1,2,3,4,5]),('n18_K9_x_K9',n18K,list(range(9))),('n21_n12_x_n9',n21K,list(range(12)))]:
 out['block_MI'][nm]=blockmi(K,A)
# semigroup values
a=0.021955432225;b=0.006290758767102833;h=0.08125121108865319
out['semigroup']={'a_n6_bestR2':a,'b_n9_bestR2':b,'h_n3_line':h,'pred_n12_2a':2*a,'pred_n15_a_plus_b':a+b,'pred_n18_2b':2*b,'pred_n21_2a_plus_b':2*a+b,
 'known_n12_Kstarcanonical_sq_R2':2*0.030747107974951948,'known_n12_order_min_R2':0.043910864451,'known_n15_R2':0.028246190993,'known_n18_R2':0.012581517534,'known_n21_R2':0.050201623218,
 'explanation':'R2/Rphi/RJ additive under tensor product for any coordinate order; order-min K* per block gives a; canonical K* gives .030747; n12 K*^2 order-optimized=2a. n15=p6best xp9best; n18=p9best xp9best; n21=p12best xp9best=p6^2 xp9. All known direct minima are tensor products and match semigroup predictions exactly. R2 order-dependent: interleaving changes each block induced order (sum of block R2s), optimize independently.'}
out['shear_lesson']={'n9_split_base_order_R2':0.04403495279187153,'n9_split_product_R2_with_H':0.12528616388052471,'n9_shear_best_R2':b,'note':'n9 b=.00629 comes from sheared K6base+L, not product of n6min and H; product of a+h=.103206; shear reduced it far below any product of component minima, creating new entangled atom b. Once treated as atom, products match semigroup.'}
with open(os.path.join(OUT,'01_factorization.json'),'w') as f:json.dump(out,f,indent=2)
print('decomp',[(nm,out['decomposable_'+nm]['nontrivial_block_decompositions']) for nm in ['n3_H','n6_Kstar','n9_baseline']])
for k,v in out['block_MI'].items():print(k,'MI',v['MI'],'coeff',v['MI_coeff_ln7'],'dA,dB',v['d_A'],v['d_B'])
