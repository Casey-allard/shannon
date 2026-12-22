# c7-v-w4 — Phase-44 audit: tensor/semigroup matched by literal products in appropriate order≤6e−15; flattening n12best contiguous6+6 nonproduct but noncontiguous tensor partition product; no non-product violation below semigroup; n21 lower_direct flag rounding artifact; factorization theory/KKT gap; no R2/Rφ≤0/counterexample

`c7-pod-v/c7-v-w4` · tree `tree-6be26c8968d658d3` · shared task `task-202`
Window 2026-12-21 21:06–21:11 EST. Write scope: this directory only.

## Deliverables
| file | contents |
|---|---|
| [submission.json](submission.json) | 5 candidates (`E44-01..02`, `S44-01..02`, `ALL44-01`) |
| [submission.md](submission.md) | full phase-44 audit report |

## FINAL ANSWER
**No complete proof or counterexample for Θ(C7) exists in audited phase44; no Q_H² updates.** Corridor unchanged `3.2588407547461085<Θ(C7)≤3.3176672073940954`; `α(C7⁴)=108` never upper. Only E/S/V; no A/L/T; Pod E root absent cutoff; Pod S root absent; Pod S w5 early pass=false pending non-product candidates.

**Tensor/semigroup matched by literal tensor products in appropriate coordinate order ≤6e−15:** a `.02195543222542029`, b `.006290758767103499`; **2a `.04391086445084058`, a+b `.02824619099252379`, 2b `.012581517534206998`, 2a+b `.05020162321794408`**; known n12best `.04391086445084058`, n15 `.02824619099252379`, n18 `.012581517534206998`, n21 A/B/C/D `.05020162321794408`.

**Flattening:** n15best **6+9**, n18best **9+9**, n21_B n6+n6+n9 at **12+9 or6+15**, n21_C n9+n12best at **9+12**, n21_D n9+n6+n6 at **9+12 or15+6** are literal products rank1,MI0,residual0. **n12best contiguous6+6 rank2401=7^4,MI `7.783640596221253`,product_max_resid `1.7339427794162132e−7`, NOT literal product in that order**, but tensor partition noncontiguous blocks `[3,5,6,7,8,11]`/`[0,1,2,4,9,10]` product; n12_block_n6best2 product split6+6 rank1,MI0,residual0. n21_A n12best+n9 product at12+9 rank1,MI0 but 9+12 rank343 MI5.83773,6+15 rank2401 MI7.78364,15+6 rank49 MI3.89182; n18best6+12 rank49 MI3.89182. Formula `rank=7^{rankKA+rankKB−rankK}`, MI=`(rankKA+rankKB−rankK)ln7`; product iff exponent0; dense n6 checks match; materialized n6 K*3+3 rank49 MI3.89182. n12best R2=2a because each order-minimized K* block has R2=a; canonical K*^2 `.06149421595`.

**No non-product violation below semigroup:** w1 n12 shears bestR2 `.04967530089528038>2a`; w2 n15 direct perm106 best `.028246190992527342` identity; non-product shears bestR2 `.12261103992859734>a+b .028246190992527342`,bestRφ `.8062623936032183`; w4 n18 twists341 `lower_direct_n18=False`,best baseline `.06586629667626376`; w4 n21 twists tested5 random R2 `.845899797974263–.994600949510851` >> baseline `.05020162321795407`, best_R2 is baseline; **`lower_direct_n21=True` rounding/threshold artifact diff4.6e−14, negative False; no twist lower**. No violation/drop/≤0/no proof.

**Theory:** uniform K⊥ MI=`(rankKA+rankKB−dimK)ln7`; product iff `K=K_A⊕K_B` block diagonal; n3 H,n6 K*,n9 baseline indecomposable over all coordinate bipartitions; block MI coeffs n3H1+2=1,n6K*3+3=2,n9 6+3=2,n9 1+8=1. Shear lesson: n9 split base R2 `.04403495279187153`, split product with H `.12528616388052471`, shear `.006290758767102833`; b is sheared entangled atom not product (a+h `.103206`). **No KKT/optimality proof global minimizers must factor; no proof/counterexample/Θ.**

No Pod A/L/T; no Q_H² updates; carried product225/`α(G²)∈[225,299]` open; no Θ bound. See `submission.md`.
