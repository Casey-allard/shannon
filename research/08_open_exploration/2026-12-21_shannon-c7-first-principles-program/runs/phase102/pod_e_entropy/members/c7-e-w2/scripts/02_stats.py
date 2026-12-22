#!/usr/bin/env python3
import json
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/'outputs'
P100=Path('/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase100/pod_e_entropy/members/c7-e-w2/outputs')
D30=np.load(P100/'D_n30new.npz')['D'].astype(np.int64)
wt30=np.load(P100/'D_n30new.npz')['wt'].astype(np.int64)
Y=D30[:,:9]%7; X=D30[:,9:]%7
D9=np.unique(Y,axis=0)
u=0.554958132087371191422194871006410481067288862470910089376025968205157535942905361850837894783854087302506
Z30=1+2*sum(u**int(w) for w in wt30 if w>0)
# actually pairs: count each nonzero row; sum nonzero = 2*sum pairs
print('Z30 from rows',repr(Z30))
# class per y
def cls(y): return 0 if y[5]==0 else (1 if y[5]==1 else -1)
print('D9 by weight and class:')
for y in sorted([tuple(r) for r in D9.tolist()], key=lambda t:((t[5]%7 not in [0,1]),sum(1 for x in t if x))):
    print('cls',cls(np.array(y)),'wt',sum(1 for x in y if x),'y',y)
# class weight sums
for c in [-1,0,1]:
    ys=np.array([y for y in D9 if cls(y)==c])
    ws=np.array([sum(1 for v in y if v) for y in ys])
    print('class',c,'count',len(ys),'weight hist', {int(w):int((ws==w).sum()) for w in np.unique(ws)},'sum u^wt',repr(sum(u**int(w) for w in ws)))
# verify Z30 factorization
ys0=np.array([y for y in D9 if cls(y)==0]); ys1=np.array([y for y in D9 if cls(y)==1])
W0=sum(u**sum(1 for v in y if v) for y in ys0)
W1=sum(u**sum(1 for v in y if v) for y in ys1)
Xp=np.unique(X[(Y[:,5]==1)],axis=0); Xm=np.unique(X[(Y[:,5]==6)],axis=0); X0=np.unique(X[(Y[:,5]==0)],axis=0)
print('sizes',len(X0),len(Xp),len(Xm))
Zp=sum(u**sum(1 for v in x%7 if v) for x in Xp)
Z21=sum(u**sum(1 for v in x%7 if v) for x in X0)
print('W0',repr(float(W0)),'W1',repr(float(W1)),'Z21',repr(float(Z21)),'Zp',repr(float(Zp)))
print('check W0*Z21+2W1*Zp',repr(float(W0*Z21+2*W1*Zp)),'Z30',repr(float(Z30)))
print('1/Z30',1/Z30,'theta30=1-1/Z30-p*',1-1/Z30-0.526047541800843515323827385989659804076866996857)
# per class mass fraction
print('class mass frac', float(W0*Z21/Z30), float(2*W1*Zp/Z30))
# D21 weights and coset weights
print('Z21',Z21,'Zp',Zp,'ratio Zp/Z21',Zp/Z21)
print('coset weight hist:')
for nm,S in [('D21',X0),('Xp',Xp)]:
    ws=(S!=0).sum(axis=1); vals,cnt=np.unique(ws,return_counts=True)
    print(nm,dict(zip(vals.tolist(),cnt.tolist())))
