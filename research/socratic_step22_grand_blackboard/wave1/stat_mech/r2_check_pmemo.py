import numpy as np, json

verts=[(a,b) for a in range(7) for b in range(7)]
sets=[tuple(int(x) for x in line.split()) for line in open('980_optima.txt')]
th=(7*np.cos(np.pi/7)/(1+np.cos(np.pi/7))/7)**2
vals=[]
for S in sets:
    v=np.zeros((7,7))
    for i in S: v[verts[i]]=1
    F=np.fft.fft2(v); p=np.abs(F)**2/(49*len(S))
    mask=np.ones((7,7),dtype=bool); mask[3,:]=False; mask[4,:]=False; mask[:,3]=False; mask[:,4]=False
    vals.append(p[mask].sum())
vals=np.array(vals)
print('n',len(vals),'mean',vals.mean(),'min',vals.min(),'max',vals.max())
print('threshold',th)
import collections
print('decimals: distinct rounded', len(set(np.round(vals,10))))
print('hist top', collections.Counter(np.round(vals,8)).most_common(6))
# count non-decomposable class (|S+S|=31) via sumset size
ss=[]
for S in sets:
    v=np.zeros((7,7),dtype=np.int64)
    for i in S: v[verts[i]]=1
    F=np.fft.fft2(v); r=np.rint(np.fft.ifft2(F*F).real).astype(np.int64)
    ss.append(int((r>0).sum()))
ss=np.array(ss)
for k in [29,31]:
    print('sumset',k,'count',int((ss==k).sum()),'Ppass mean',vals[ss==k].mean(),'min',vals[ss==k].min(),'max',vals[ss==k].max(),'unique',len(set(np.round(vals[ss==k],12))))
print('nondecomp unique vals', sorted(set(np.round(vals[ss==31],12)))[:5])
