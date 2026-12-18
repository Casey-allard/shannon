#!/usr/bin/env python3
"""Fusion probe: P_pass across the three Aut classes of 980 d=2 optima.
P_pass invariant under translations (|S_hat|^2) and D7 wr S2 (permutes passband)."""
import json, math, numpy as np, itertools
classj=json.load(open('/home/callard/shannon/research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/extremal_additive/05_optima_class_result.json'))
TH=3.3176672073940954
def ppass(S):
    arr=np.zeros((7,7))
    for a,b in S: arr[a,b]+=1
    F=np.fft.fftn(arr); a2=np.abs(F)**2
    mask=np.ones((7,7),bool)
    for ax in range(2):
        g=np.arange(7); gd=(g!=3)&(g!=4)
        sh=[1,1]; sh[ax]=7
        mask &= gd.reshape(sh)
    return a2[mask].sum()/(49*len(S))
for c in classj:
    S=list(map(tuple,c['words']))
    print('class',c['class'],'Eplus',c['Eplus'],'sumset',c['sumset'],'P_pass',round(ppass(S),6),'ratio/th',round(ppass(S)/(TH/7)**2,4))
# also witness_k2_10 (class 2)
W=json.load(open('/home/callard/shannon/external/c7_proof_bundle/certificates/witness_k2_10.json'))['words']
print('witness P_pass',round(ppass(W),6),'ratio',round(ppass(W)/(TH/7)**2,4))
