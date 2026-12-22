#!/usr/bin/env python3
import itertools,json,math,sys,time
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/'outputs'
D9box=np.array(list(itertools.product([0,1,6],repeat=9)),dtype=np.int8); D9i=D9box.astype(np.int16)
NEG=np.zeros(7**6,dtype=np.int64); tt=np.arange(7**6,dtype=np.int64); pl=1
for _ in range(6): dg=tt%7; NEG+=((7-dg)%7)*pl; tt//=7; pl*=7
def DM18(K):
 K=np.asarray(K,dtype=np.int64)%7; SL=np.zeros(len(D9box),dtype=np.int64); SR=np.zeros(len(D9box),dtype=np.int64)
 for r in K: SL=SL*7+((D9i@r[:9].astype(np.int16))%7); SR=SR*7+((D9i@r[9:].astype(np.int16))%7)
 o=np.argsort(SL,kind='stable'); ss=SL[o]; uq,starts,cnts=np.unique(ss,return_index=True,return_counts=True); need=NEG[SR]; pos=np.searchsorted(uq,need); pv=pos.copy(); pv[pos>=len(uq)]=0; valid=(pos<len(uq))&(uq[pv]==need); idxR=np.nonzero(valid)[0]; cr=cnts[pv[idxR]]
 total=int(cr.sum()); st=np.repeat(starts[pv[idxR]],cr); offs=np.arange(total)-np.repeat(np.cumsum(cr)-cr,cr); li=st+offs; ri=np.repeat(idxR,cr); return np.concatenate([D9box[o[li]],D9box[ri]],axis=1)
K=np.array([[1,0,0,0,0,0,1,0,4,0,0,0,3,5,2,1,0,0],[0,1,0,0,0,0,3,0,0,0,0,3,2,0,0,6,0,0],[0,0,1,0,2,0,0,0,0,0,0,2,0,3,0,0,0,0],[0,0,0,1,0,0,0,5,0,0,3,0,0,0,0,0,0,5],[0,0,0,0,0,1,0,0,0,0,0,0,0,0,5,0,5,3],[0,0,0,0,0,0,0,0,0,1,0,3,0,0,0,5,0,0]],dtype=np.int64)
D=DM18(K); print('D',D.shape)
# map 6->2 for C++ digits0,1,2
dig=np.where(D==6,2,D).astype(np.int8)
dig.tofile(OUT/'d18_digits.bin')
U1=1/(2*math.cos(math.pi/7)); w=U1**np.sum(D!=0,axis=1); w.astype(np.float64).tofile(OUT/'d18_weights.bin')
meta={'D':len(D),'Z':float(w.sum()),'weights':w.tolist()}; json.dump(meta,open(OUT/'d18_meta.json','w'))
