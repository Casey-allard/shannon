"""Exact full hitting counter via meet-in-middle bitsets over all F7^rank coefficients."""
import itertools,numpy as np
S_ALLOWED=(0,1,2,5,6)  # values that avoid hit {3,4}
def hit_counts_bitmask(K,split=4):
 K=np.array(K,dtype=np.int64)%7; r=K.shape[0]; n=K.shape[1]; rB=r-split; na=7**split; nb=7**rB
 COa=np.array(list(itertools.product(range(7),repeat=split)),dtype=np.int16); COb=np.array(list(itertools.product(range(7),repeat=rB)),dtype=np.int16)
 A=(COa@K[:split].astype(np.int16))%7  # na x n
 B=(COb@K[split:].astype(np.int16))%7  # nb x n
 W=(nb+63)//64; acc=np.full((na,W),np.uint64(0xffffffffffffffff),dtype=np.uint64)
 # tail mask last word
 if nb%64: acc[:,-1] &= np.uint64((1<<(nb%64))-1)
 for j in range(n):
  # build PB for residue v=0..6 as uint64 bitsets over b indices
  PB=np.zeros((7,W),dtype=np.uint64); bj=B[:,j]
  for v in range(7):
   idx=np.nonzero(bj==v)[0]; words=idx>>6; bits=(np.uint64(1)<<(idx&63).astype(np.uint64)); np.bitwise_or.at(PB[v],words,bits)
  Aj=A[:,j]
  bjbits=np.zeros((na,W),dtype=np.uint64)
  for s in S_ALLOWED:
   res=(s-Aj)%7; # shape na
   bjbits |= PB[res]  # advanced indexing na x W
  acc &= bjbits
 # popcount
 pc=np.unpackbits(acc.view(np.uint8)).reshape(-1,8).sum(axis=1) if False else None
 u8=acc.view(np.uint8); pc=np.array([bin(int(x)).count('1') for x in range(256)],dtype=np.int32); bad_all=int(pc[u8].sum())
 return {'rank':int(r),'total_coeff_tuples':int(7**r),'bad_all_incl_zero':bad_all,'bad_nonzero':bad_all-1,'good_all':int(7**r-bad_all),'hit_all_nonzero':bool(bad_all==1),'method':'exact bitmask MITM over all F7^rank coefficients'}
