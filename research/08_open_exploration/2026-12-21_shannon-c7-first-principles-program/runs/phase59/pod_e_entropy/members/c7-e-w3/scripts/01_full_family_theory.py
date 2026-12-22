#!/usr/bin/env python3
"""Phase 59 (c7-e-w3): full117649 F7^6 n21 shear family from Base1: D/Z facts, s<->-s symmetry, Rphi bounds/lowering theory."""
import json
from pathlib import Path
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/"outputs"
out=dict(family=dict(base1="K18=n9C1^2 block diag, rank6,D1681,R2=.522902975303,Rphi=.859365582298; K21 rows [K18_i|s_i w] i=1..6 plus [0^18|L], L=(1,2,3),w=3^{-1}V=(5,5,2),V=(1,1,6); s in F7^6=117649; s=0 product K18+line D5043,Rphi1.011856245252,R2.604154186392."),
         enumeration_prior="Phase53 w3 exact convolution all117649: D21 range4723-9873,268 distinct values; min4723 at s=((3,5,0),(3,5,0)); max9873 at s=((0,0,3),(0,0,3)); product s0 D5043; Z21=7.832192218161 constant across all shears. No Rphi values in theory member; full scan w1/w2.",
         symmetry=dict(sign="s<->-s exact: last-block sign flip d3->-d3 maps offsets and leaves box/weights/every prefix collision; R2/Rphi/RJ/Rfull(s)=R2/Rphi/RJ/Rfull(-s); s=0 fixed; canonical classes1+(117649-1)/2=58825. Phase53 verified5 pairs maxdiff~1.8e-15.",
                   block_swap="D/Z symmetric under swapping the two n9 blocks s=(s1,s2)->(s2,s1) (N_s=A_s1A_s2) but block swap is a coordinate permutation across sequential order; D/Z/Ea/target/Cfull/Rfull/H-L invariant, R2/Rphi/RJ may change. Do not quotient Rphi by block swap without testing; only sign symmetry is Rphi-invariant."),
         bounds=dict(general="For every q/crystal, Rphi>=R2>=RJ; Rphi>=−target>=−~?; Rphi<=H−L; scalar bounds not sharp. Shear changes D profile (range4723-9873), Z constant, target=E[a]ln1/u and conditional kernels. No monotonic D-size vs Rphi bound; no sharp lower bound; no obstruction theorem. All prior tested shears positive and >=s0 baseline; full scan decides global min of this finite family.",
                lowering="Possible lowering mechanisms: D-min shear s=((3,5,0),(3,5,0)) (D4723 < product5043) changes tails/target; non-product shear changes sequential collisions/phi; coordinate order of K21 changes R2/Rphi/RJ while D/Z/Ea/target/Cfull/Rfull/H-L invariant. No proof any of117649 shears/orders beats s0 or n18 record .859365582298 or n9 .429682791149 or zero; full exact w1/w2 scan required. Base1 s0 product1.011856245252 is above n18 record; Base2 s0 product1.018591375504. Note new n21 absolute product record .998936099358 =n12D141opt×n9C1 lies outside this Base1 shear family; no claim full-family min beats it."),
         status="Theory only; no new Rphi scan/evaluation in this member; full117649 Rphi results owned by w1/w2/w4; no partial claim, no overclaim; no Theta(C7) claim; corridor unchanged.")
with open(OUT/"01_full_family_theory.json","w") as f:json.dump(out,f,indent=1)
print("wrote",OUT/"01_full_family_theory.json")
