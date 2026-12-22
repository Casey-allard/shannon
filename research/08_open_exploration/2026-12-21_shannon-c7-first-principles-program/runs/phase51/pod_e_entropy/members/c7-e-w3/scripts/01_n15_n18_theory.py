#!/usr/bin/env python3
"""Phase 51 (c7-e-w3): n15 line/shear extension, n18 twist structure; additivity/order/D/trie theory and predicted n15 record."""
import json,math
from pathlib import Path
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/"outputs"
# known crystal values
n9=dict(R2=.26145148765148174,Rphi=.429682791149131,RJ=.20262957313767194,Rfull=-.047144442520557606,D=41)
n9best=dict(R2=.00629075876710283,Rphi=.516431574789006,RJ=-.0208225700997304,Rfull=.00317578486879433,D=39)
line=dict(R2=.0812512110886575,Rphi=.152490662954,RJ=.0812512110886575,Rfull=.0812512110886575,D=3)
n12old=dict(R2=.348599872,Rphi=.573899143626,RJ=.272202479,Rfull=-.047301849,D=141) # prior n12 Rphi record D141
n12D141=dict(R2=.341589235681,Rphi=.569253308209,RJ=None,Rfull=None,D=141) # optimized-order D141 record (Phase47)
n6phi=dict(Rphi=.296847404346)
# line D3 exact
D3=3; Z9=2.4159773526158603
out=dict(known=dict(n9C1=n9,n9best=n9best,line=line,n12oldD141=n12old,n12D141opt=n12D141,n6phimin=n6phi,
                    n15record=.726389806580,n18record=.859365582298),
 predictions=dict(
   n15_current_from_old_order=n12old["Rphi"]+line["Rphi"],
   n15_from_optimized_D141_order=n12D141["Rphi"]+line["Rphi"],
   n15_R2_from_optimized_order=n12D141["R2"]+line["R2"],
   n15_predicted_drop=(n12old["Rphi"]+line["Rphi"])-(n12D141["Rphi"]+line["Rphi"]),
   n18_n9C1_square_Rphi=2*n9["Rphi"],n18_n9C1_square_R2=2*n9["R2"],
   n18_n12D141opt_plus_n6phi_Rphi=n12D141["Rphi"]+n6phi["Rphi"],
   n18_n15pred_plus_line_Rphi=n12D141["Rphi"]+2*line["Rphi"],
   n18_n9best_square_Rphi=2*n9best["Rphi"]),
 D_tries=dict(n15_from_n12D141=3*141,n18_n9C1_square=41*41,n3_D3=D3,n12D141=141),
 theory=dict(
  n15_extension="n15 K15 rank5 in F7^15 can be direct sum K12⊕L3 with K12 rank4 hitting and L3=(1,2,3) hitting line in F7^3; more generally shear extension K15={(v,phi(v)):v∈K12}⊕{(0,tL)}, phi linear K12->F7^3. First block K12 hitting => any nonzero v hits in first12 regardless of phi; tL hits all nonzero t; so ANY linear phi yields rank5 hitting K15. D3=Lperp cap{0,+-1}^3={0,+-v}, v=(1,1,6); D15 depends on phi through 4 scalar evaluations s∈F7^4 => up to7^4=2401 D classes (vs product s=0 D=3*D12), not just343. Each shear class has D size 3*|D12|? For direct product D=D12×D3 size3*D12; nonzero phi changes profile.",
  additivity="Direct sum K=K1+K2 on contiguous blocks => Kperp=K1perp×K2perp, uniform p=p1⊗p2, D=D1×D2 weights product, prefix trie concatenates; R2/Rphi/RJ/Rfull additive; target/H-L additive. For n15=K12⊕L3: Rphi=n12+line; R2=n12+line. n12 old order value .573899143626 + line .152490662954=.726389806580 = current n15 record. Using the newer D141 Rphi-optimized-order value .569253308209 with line appended in a contiguous block predicts n15 Rphi=.721743971163, R2=.422840446770, D=423 — lower by .004645835 than current n15 record, assuming same D141 plane/order can be used as factor and tensor additivity; this is a theory prediction to verify/reproduce w1/w2/w5 (not a measured n15 value here). If confirmed, current n15 record .72638980658 is stale due to using old n12 order, and n15 optimum would be at direct-sum optimized-order plane .721743971. n18 direct n9C1²: Rphi=2*.429682791149=.859365582298, R2=.522902975302, D=1681; current record matches n9C1 square.",
  n18_twists="n18 rank6 K≤F7^18 direct sum options: n9C1⊕n9C1 (record .859365582298), n12D141(opt)⊕n6phi, n15pred⊕line, n9best² etc; Rphi additive candidates: n12+.296847404346=.866100712555; n15pred+.152490663=.874234634; n9best²=1.032863. Twists replace direct sum by upper-block shears: e.g. K18={(v,phi(v)):v∈K1} + K2 with phi linear K1->F7^{n2'}, rank dim sum; if both blocks hitting, any twist preserves hitting (first block nonzero hits there; second block-v=0 hits in second). Twists couple blocks, change D from product (D1*D2 etc), target and sequential collisions; Rphi not additive in general. No theory lower bound; can lower or raise (n12 shear lowered nonproduct below semigroup 2a). No twist scan/evaluation in this theory member (w2/w4); current record .859365582298 is non-twisted n9C1².",
  order="Coordinate permutations preserve D as relabeled set, Z, weight multiset, E[a], target, Cfull, Rfull, H-L but change sequential R2/Rphi/RJ; tensor additivity requires contiguous block order (if interleaved, order changes R2/Rphi; actual H additive always). Thus optimizing n12 factor order before forming n15 product is legitimate and explains predicted drop .004645835; reordering n15 product globally may further change (not evaluated). n18 n9C1² order can be optimized too; record direct square assumes block order of n9C1 order; no claim global.",
  lower="Known inequalities only Rphi>=R2>=RJ; Rphi>=-target; Rphi<=H-L. No sharp lower bound on n15/n18 candidates; possible drop via (i) using optimized-order factors in direct sums (predicted n15 .721743971), (ii) shear twists changing D/tails/target, (iii) global order optimization. Twists can produce non-product crystals with lower Rphi in principle (n12 nonproduct beat literal 2a R2; Rphi record D141); no proof any reaches n9 .429682791149 or <=0; all tested positive; no obstruction theorem; search w1/w2/w4. No overclaim."))
with open(OUT/"01_n15_n18_theory.json","w") as f:json.dump(out,f,indent=1)
print("pred n15 opt",out["predictions"]["n15_from_optimized_D141_order"],"old",out["predictions"]["n15_current_from_old_order"],"drop",out["predictions"]["n15_predicted_drop"])
print("n18 square",out["predictions"]["n18_n9C1_square_Rphi"],out["predictions"]["n18_n9C1_square_R2"])
