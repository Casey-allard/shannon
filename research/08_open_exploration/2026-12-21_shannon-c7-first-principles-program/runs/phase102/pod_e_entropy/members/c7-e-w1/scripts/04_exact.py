#!/usr/bin/env python3
"""p102-w1: high-precision Decimal verification of F2 decomposition identities,
thresholds, best n24new candidate distributions and full gains G21/G12."""
import json, numpy as np, sys
from decimal import Decimal, getcontext
from pathlib import Path
getcontext().prec=120
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/'outputs'
f=np.load(OUT/'affine_tables.npz')
C0=f['C0'].astype(np.int64); Cp=f['Cp'].astype(np.int64); wt0=f['wt0'].astype(int); wtc=f['wtc'].astype(int)
meta=json.loads((OUT/'01_prep.json').read_text())
D21=np.load("/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase100/pod_e_entropy/members/c7-e-w2/outputs/D_n21.npz")
D24=np.load("/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase100/pod_e_entropy/members/c7-e-w2/outputs/D_n24new.npz")
# high precision u root of u^3-2u^2-u+1=0 (u=1/(2cos(pi/7))); Newton
u=Decimal("0.5549581320873711914")
for _ in range(30):
    F=u**3-2*u**2-u+1
    dF=3*u**2-4*u-1
    u=u-F/dF
assert abs(u**3-2*u**2-u+1)<Decimal(10)**(-110)
pstar=2*u/(1+2*u)
# weight histograms
def hist(w):
    vals,cnts=np.unique(w,return_counts=True); return {int(a):int(b) for a,b in zip(vals,cnts)}
h0=hist(wt0); hc=hist(wtc); h24=hist(D24['wt'].astype(int))
Z21=sum(Decimal(c)*u**w for w,c in h0.items())
Mc=sum(Decimal(c)*u**w for w,c in hc.items())
Z24=sum(Decimal(c)*u**w for w,c in h24.items())
Z24_formula=Z21*(1+2*u**3)
# exact gains constants
DELTA={"n21":"0.00059533625990383919424988673576695596624062731074385044533918971000410328649933386840371531645617360238698570765","n12":"0.00355189525543709990294713586165002642998635918378867096255332493522366715933826876151070858700997785793272626510911013"}
LOSS2={"n21":"0.0789523452563714118353120139802140220897106499042446171935636282099383960004968446059354802286801087026617147762038029063623790379561744824583614829134193768184492194976","n12":"0.0955274316046656707946680904829516664177726257107449211298856778520876754767827027605342452346086757275069660402754862406188236204548951454193970502574804487162873207311"}
LOSS3={"n21":"0.1240763616760577374422134132688383233863158583273632101279475300507621695282429994871745101605297901112714320136219295596725079417251495380767514892114484177046338810578","n12":"0.1203379358188478944743495349534632052306905704811673637154737609173233188812097801601905183108785596530992406673239517969856464466527674770216990063634429010512355721312"}
# ambient best candidate a=e0+e13 on D24: direct residue eval over raw D24
D=D24['D'].astype(np.int64); wt=D24['wt'].astype(int)
def ambient_dist(a):
    a=np.array(a,dtype=np.int64)
    r=(D@a)%7
    out={}
    for c in range(7):
        out[c]=sum((u**int(w)) for rc,w in zip(r,wt) if rc==c)
    # p_+ = mass ±1 / Z24 (D24 rows include both signs already)
    p={c:out[c]/Z24 for c in range(7)}
    return p
best_a=[0]*24; best_a[0]=1; best_a[13]=1  # e0+e13
p=ambient_dist(best_a)
p1=p[1]+p[6]; p2=p[2]+p[5]; p3=p[3]+p[4]
gains={A: Decimal(DELTA[A])*p1 - Decimal(LOSS2[A])*p2 - Decimal(LOSS3[A])*p3 for A in ['n21','n12']}
# also coordinate candidate e13 (same A0 baseline) and ambient e22? for cross-check known Phase101 best n24 p
rec=dict(
 pstar=str(pstar), u=str(u), Z21=str(Z21), Mc=str(Mc), Z24=str(Z24), Z24_from_hist=str(Z24),
 Z24_formula=str(Z24_formula), Z24_minus_formula=str(Z24-Z24_formula), Mc_minus_Z21=str(Mc-Z21),
 beta=str(1/(1+2*u**3)), alpha=str(2*u**3/(1+2*u**3)),
 theta_p1_D21=str(1-1/Z21-pstar),
 theta_p1_D24=str((1-pstar)*(1+2*u**3)-1/Z21),
 best_ambient=best_a,
 dist={str(c):str(p[c]) for c in range(7)},
 p_pm1=str(p1), p_pm2=str(p2), p_pm3=str(p3),
 p_pm1_minus_pstar=str(p1-pstar),
 gains={A:str(gains[A]) for A in gains},
 delta_pstar={A:str(Decimal(DELTA[A])*pstar) for A in DELTA},
 L0="0.0003327769738315356",
)
(OUT/'04_exact.json').write_text(json.dumps(rec,indent=1))
print(json.dumps({k:rec[k] for k in ['pstar','Z24_minus_formula','Mc_minus_Z21','best_ambient','p_pm1','p_pm2','p_pm3','p_pm1_minus_pstar','gains','delta_pstar','theta_p1_D21','theta_p1_D24']},indent=1))
