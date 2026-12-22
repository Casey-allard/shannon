#!/usr/bin/env python3
"""Phase 60: n12 hitting-subspace search theory: rank profiles/hitting checks, symmetry orders, Gaussian binomial/canonicalization stats."""
import itertools,json,math,os,numpy as np
HERE=os.path.dirname(os.path.dirname(os.path.abspath(__file__)));OUT=os.path.join(HERE,'outputs');os.makedirs(OUT,exist_ok=True)
P=7
def rank7(M):
 M=np.array(M,dtype=int)%7;r=0
 for c in range(M.shape[1]):
  piv=next((i for i in range(r,M.shape[0]) if M[i,c]%7),None)
  if piv is None:continue
  M[[r,piv]]=M[[piv,r]];inv=pow(int(M[r,c]),-1,7);M[r]=M[r]*inv%7
  for i in range(M.shape[0]):
   if i!=r and M[i,c]%7:M[i]=(M[i]-M[i,c]*M[r])%7
  r+=1
 return r
def rref(M):
 M=np.array(M,dtype=int)%7;rows,cols=M.shape;r=0
 for c in range(cols):
  piv=next((i for i in range(r,rows) if M[i,c]%7),None)
  if piv is None:continue
  M[[r,piv]]=M[[piv,r]];inv=pow(int(M[r,c]),-1,7);M[r]=M[r]*inv%7
  for i in range(rows):
   if i!=r and M[i,c]%7:M[i]=(M[i]-M[i,c]*M[r])%7
  r+=1
  if r==rows:break
 return M
def sign_normalize(K):
 # modulo column sign flips: make first nonzero entry of each column in {1,2,3}
 K=np.array(K,dtype=int)%7
 for j in range(K.shape[1]):
  nz=next((i for i in range(K.shape[0]) if K[i,j]%7),None)
  if nz is not None and K[nz,j] in (4,5,6):K[:,j]=(K[:,j]*-1)%7
 return rref(K)
def hit_bad(K):
 pars=np.array([x for x in itertools.product(range(7),repeat=4) if any(x)],dtype=np.int64);vals=(pars@np.array(K,dtype=np.int64))%7;return int(np.sum(~np.any((vals==3)|(vals==4),axis=1)))
D141=[[6,4,4,0,0,3,1,4,0,2,0,6],[6,6,1,0,0,0,2,4,4,2,0,3],[0,0,0,0,0,1,0,0,3,0,0,2],[2,2,4,1,2,2,1,2,4,0,3,6]]
D149=[[4,5,0,5,2,1,1,3,4,4,0,0],[5,3,4,5,5,6,5,3,1,2,0,0],[0,0,0,0,0,0,1,2,3,2,0,0],[0,0,0,0,0,0,5,5,0,1,2,3]]
D171=[[4,5,0,5,2,1,1,3,4,4,0,0],[5,3,4,5,5,6,5,3,1,2,0,0],[0,0,0,0,0,0,1,2,3,2,0,0],[0,0,0,0,0,0,5,0,0,1,2,3]]
pure=[[4,5,0,2,5,1,1,3,4,4,0,0],[5,3,4,5,5,6,5,3,1,2,0,0],[0,0,0,0,0,0,1,2,3,2,0,0],[0,0,0,0,0,0,0,0,0,1,2,3]]
planes={'D141':D141,'D149neg':D149,'D171':D171,'pure_swap':pure};res={}
for nm,K in planes.items():
 K=np.array(K,dtype=int)%7;res[nm]={'hitting_bad':hit_bad(K),'rank':rank7(K),'rankA9':rank7(K[:,:9]),'rankA12':rank7(K[:,:12]),'rankB3':rank7(K[:,9:]),'zero_columns':int(np.sum(np.all(K==0,axis=0))),'column_counts_nonzero':[int(c) for c in np.sum(K!=0,axis=0)]}
 print(nm,res[nm],flush=True)
# sign orbit of D141 subspace under {+-}^12
orb=set();stab=0
for mask in range(1<<12):
 K=np.array(D141,dtype=int)%7
 for j in range(12):
  if (mask>>j)&1:K[:,j]=(K[:,j]*-1)%7
 can=sign_normalize(K);orb.add(tuple(map(tuple,can.tolist())))
print('D141 sign orbit size',len(orb),'stabilizer',4096//len(orb),flush=True)
# Gaussian binomial [12 choose4]_7 and GL4(7); raw 4x12 matrices
num=1;den=1
for i in range(4):num*=7**12-7**i;den*=7**4-7**i
gauss=num//den
gl=(7**4-1)*(7**4-7)*(7**4-7**2)*(7**4-7**3)
res['symmetry_counts']={'gaussian_binomial_12_4_7':gauss,'GL4_7_size':gl,'column_sign_group_size':4096,'D141_sign_orbit':len(orb),'D141_sign_stabilizer':4096//len(orb),'sign_orbits_upper':gauss//4096 if False else None}
print(res['symmetry_counts'],flush=True)
# rough coverage/prob heuristic
p_hit_single=1-(5/7)**12;union=2400*(5/7)**12
res['heuristics']={'prob_fixed_nonzero_codeword_hits':p_hit_single,'union_bound_bad_codewords':union,'naive_independent_prob_hitting':p_hit_single**2400}
with open(os.path.join(OUT,'01_search_theory.json'),'w') as f:json.dump(res,f,indent=2)
