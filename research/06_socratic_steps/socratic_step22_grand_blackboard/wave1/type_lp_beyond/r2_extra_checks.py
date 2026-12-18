#!/usr/bin/env python3
"""r2_extra_checks: (a) d=7 witness P_pass; (b) # independent sets of C7^2 = 1796859?;
(c) OA(T) divisibility table."""
import json, math, numpy as np, itertools, os
HERE=os.path.dirname(os.path.abspath(__file__))
TH=3.3176672073940954

# (a) d=7 witness P_pass
try:
    w=json.load(open('/home/callard/shannon/external/c7_proof_bundle/certificates/witness_k7_3686.json'))['words']
    arr=np.zeros((7,)*7); 
    for x in w: arr[tuple(x)]+=1
    F=np.fft.fftn(arr); a2=np.abs(F)**2
    bad=np.zeros((7,)*7,dtype=bool)
    for ax in range(7):
        g=np.arange(7); gd=(g==3)|(g==4)
        sh=[1]*7; sh[ax]=7
        bad |= gd.reshape(sh)
    pp=float(a2[~bad].sum()/(7**7*len(w)))
    print('d7 witness M',len(w),'P_pass',pp,'ratio',pp/(TH/7)**7, 'table says 0.024845', flush=True)
except Exception as e: print('d7 failed',e)

# (b) total independent sets in C7^2 via row transfer
rows=[r for r in range(1<<7) if (r & ((r<<1)&127))==0 and not (r&1 and r&64)]
print('rows',len(rows))
def ok(r,s):
    for i in range(7):
        if (r>>i)&1:
            for j in (i-1,i,i+1):
                if (s>>(j%7))&1: return False
    return True
T=np.zeros((len(rows),len(rows)),dtype=object)
for i,r in enumerate(rows):
    for j,s in enumerate(rows): T[i,j]=1 if ok(r,s) else 0
# count circular sequences of 7 rows with adjacency constraints: trace(T^7)
M=np.eye(len(rows),dtype=object)
for _ in range(7): M=M@T
tot=sum(M[i,i] for i in range(len(rows)))
print('total independent sets of C7^2:',tot, flush=True)

# (c) OA(T) divisibility table
grid=json.load(open('/home/callard/shannon/research/06_socratic_steps/socratic_step21_breakthrough/qpsi_cert/results/04_grid.json'))
tmax=grid['tmax']
rec={'2':10,'3':33,'4':108,'5':367,'6':1109,'7':3686,'8':12143}
tab={}
for d in range(2,9):
    M0=int(math.floor(TH**d)); row={}
    for T in range(1,int(tmax[str(d)])+1):
        q=7**T; b=(M0//q)*q
        row[T]=b
        print('d',d,'T',T,'M0',M0,'OA bound',b,'record',rec[str(d)],'below record',b<rec[str(d)], flush=True)
    tab[str(d)]=row
json.dump(tab,open(os.path.join(HERE,'results','r2_oa_divisibility.json'),'w'),indent=1)
