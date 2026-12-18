import json, glob, numpy as np, collections, math
import sp_common as C
BASE='/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal/'
cands={'c7_d3_chiral_best.json':3,'euler_d4_108.json':4,'d5_chiral_367_champion.json':5,'d5_lowinv_367_champion.json':5,'d7_h6_3x4_champion.json':7}
WIT={2:C.WIT[2],3:C.WIT[3],4:C.WIT[4],5:C.WIT[5]}
TH=3.3176672073940954
def stats(S,d):
    S=set(map(tuple,S)); M=len(S)
    arr=np.zeros([7]*d)
    for w in S: arr[w]+=1
    P=np.abs(np.fft.fftn(arr))**2
    mask=np.ones([7]*d,dtype=bool)
    for ax in range(d):
        for bad in (3,4):
            sl=[slice(None)]*d; sl[ax]=bad; mask[tuple(sl)]=False
    Ppass=float(P[mask].sum()/(7**d*M))
    # additive energy E = sum_t r(t)^2 = number of additive quadruples
    c=collections.Counter()
    for a in S:
        for b in S:
            c[tuple((a[i]+b[i])%7 for i in range(d))]+=1
    E=sum(v*v for v in c.values())
    return dict(k=M, sumset=len(c), Eplus=E, E_over_k3=E/M**3, Ppass=round(Ppass,6), thr=round((TH/7)**d,6), ratio=round(Ppass/((TH/7)**d),3))
out={}
for d in [3,4,5]:
    S=C.load_words(d); r=stats(S,d); out['witness_d%d'%d]=r; print('witness d',d,r)
for f,dd in cands.items():
    J=json.load(open(BASE+f)); S=[tuple(x) for x in J['vertices']]
    r=stats(S,dd); out[f]=r; print(f,r)
json.dump(out, open(C.SIT+'/r2_passband_energy_corr.json','w'), indent=1)
