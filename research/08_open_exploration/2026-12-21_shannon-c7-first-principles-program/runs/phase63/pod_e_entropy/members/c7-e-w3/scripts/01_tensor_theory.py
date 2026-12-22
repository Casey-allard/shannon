#!/usr/bin/env python3
"""Phase 63 (c7-e-w3): tensor product rank/hitting/D/Rphi additivity theory; new additive n15/n18/n21/n24 record arithmetic."""
import json,math
from pathlib import Path
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/"outputs"
# factor values (R2,Rphi,RJ,Rfull,D,rank,n)
T=dict(n12=dict(R2=.3340663669789712,Rphi=.5590882802896195,RJ=.25179456745263584,Rfull=-.14440468029020392,D=153,rank=4,n=12),
       line=dict(R2=.0812512110886575,Rphi=.152490662954,RJ=.0812512110886575,Rfull=.0812512110886575,D=3,rank=1,n=3),
       n6=dict(R2=.17195478994956348,Rphi=.29684740434135826,D=11,rank=3,n=6),
       n9=dict(R2=.26145148765148174,Rphi=.429682791149131,RJ=.202629573137674,Rfull=-.0471444425205576,D=41,rank=3,n=9))
def prod(*ks):
 out=dict(R2=0.,Rphi=0.,D=1,rank=0,n=0);haveR=True;haveJ=True;haveF=True
 for k in ks:
  d=T[k];out['R2']+=d['R2'];out['Rphi']+=d['Rphi'];out['D']*=d['D'];out['rank']+=d['rank'];out['n']+=d['n']
  if 'RJ' in d:out['RJ']=out.get('RJ',0)+d['RJ']
  else:haveJ=False
  if 'Rfull' in d:out['Rfull']=out.get('Rfull',0)+d['Rfull']
  else:haveF=False
 if not haveJ:out.pop('RJ',None)
 if not haveF:out.pop('Rfull',None)
 return out
cands={
 'n15_n12_line':prod('n12','line'),
 'n18_n12_n6min':prod('n12','n6'),
 'n21_n12_n9C1':prod('n12','n9'),
 'n24_n12_squared':prod('n12','n12'),
 'n24_n12_line_n9':prod('n12','line','n9'),
 'n24_n12_n6min_sq':prod('n12','n6','n6'),
 'n24_n6min_four':prod('n6','n6','n6','n6'),
 'n24_n12_n6plus_line2':prod('n12','n6','line','line'),
 'n24_n9sq_n6min':prod('n9','n9','n6'),
 'n24_line8':prod('line','line','line','line','line','line','line','line'),
}
for nm,v in cands.items():print(nm,{k:(round(x,12) if isinstance(x,float) else x) for k,x in v.items()})
records=dict(n15_old=.721743971163,n18_old=.859365582298,n21_old=.998936099358,n21_shear_old=1.011856245252)
out=dict(factors=T,candidates=cands,records=records,
 comparisons=dict(n15_drop=records['n15_old']-cands['n15_n12_line']['Rphi'],n18_drop=records['n18_old']-cands['n18_n12_n6min']['Rphi'],n21_drop=records['n21_old']-cands['n21_n12_n9C1']['Rphi'],n21_drop_vs_shear=records['n21_shear_old']-cands['n21_n12_n9C1']['Rphi'],n24_best_additive=min(cands[n]['Rphi'] for n in cands if n.startswith('n24'))),
 theory=dict(product="Direct sum K=K1⊕K2 on disjoint contiguous coordinate blocks n1,n2: K={(a,b):a∈K1,b∈K2}; rank=r1+r2; Kperp=K1perp×K2perp; uniform p=p1⊗p2; D=Kperp cap({0,+-1}^{n1}×{0,+-1}^{n2})=D1×D2, |D|=|D1||D2|; weights u^{wt(a)+wt(b)} factor, Z=Z1Z2, Ea=Ea1+Ea2, target additive. Hitting: if both factors hitting, any nonzero(a,b) with a!=0 hits in first block, a=0,b!=0 hits second; product hitting; conversely if one factor has bad nonzero, pair with zero in other is bad, so product hitting iff both hitting. Rank direct sum.",
 additivity="Contiguous block order: prefix trie concatenates; conditional collision sequence of product concatenates (second block independent of first Y given its own prefix); E[-lnC_i],E phi(C_i),E C_i factors/sequence additive; R2=sumE[-lnC]-target additive; Rphi=sumEphi-target additive; RJ=sum-ln(EC)-target additive; C_full(p1⊗p2)=C_full(p1)C_full(p2),Rfull=-lnCfull-target additive; H(p)=H(p1)+H(p2),H-L additive; E[a] additive. Coordination order matters: only contiguous product order gives this direct concatenation; interleaved coordinate permutations preserve D relabeled/Z/etc but change sequential R2/Rphi/RJ (may lower further; not evaluated here). Global negation/sign symmetries preserve products.",
 caveat="Factor values taken from verified records: n12 D153 newest record R2=.3340663669789712,Rphi=.5590882802896195,RJ=.25179456745263584,Rfull=-.14440468029020392,D153; line Rphi=.152490662954,R2=RJ=Rfull=.0812512110886575,D3; n6 Rphi-min Rphi=.29684740434135826,R2=.17195478994956348,D11; n9 C1 Rphi=.429682791149131,R2=.26145148765148174,RJ=.202629573137674,Rfull=-.0471444425205576,D41. Arithmetic additivity only in this theory member; no actual tensor rows/hitting brute/Rphi evaluation here (w1/w2/w4 do exact products); D/Rphi predictions to be verified. No overclaim; no global n24 optimum, only best among listed additive products; order variants could lower; no Theta claim; corridor unchanged."))
with open(OUT/"01_tensor_theory.json","w") as f:json.dump(out,f,indent=1)
