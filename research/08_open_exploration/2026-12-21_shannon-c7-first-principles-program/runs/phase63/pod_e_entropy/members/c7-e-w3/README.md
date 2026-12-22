# c7-e-w3 — Phase 63: tensor-product theory (rank/hitting/D/Rphi additivity); new additive n15/n18/n21/n24 record arithmetic

| Field | Value |
|---|---|
| Member | `c7-e-w3` (Pod E, lead `c7-pod-e`, shared task `task-248`) |
| Phase-63 target | tensor product theory rank/hitting/D/Rphi additivity; record comparisons/new additive n15/n18/n21/n24; no overclaim |
| Status | `partial` — **theory + arithmetic only**; no actual tensor rows/brute hitting/exact trie evaluation in this member (w1/w2/w4/w5 do exact products). Theorems: direct sum `K=K1⊕K2` on contiguous blocks has `rank=r1+r2`, `K⊥=K1⊥×K2⊥`, uniform `p=p1⊗p2`, `D=D1×D2` size product, `Z=Z1Z2`, `Ea=target=add`, hitting product iff both factors hitting; for contiguous order `R2,Rphi,RJ,Rfull,H−L` are additive (`C_full` multiplies; target adds). Predictions: **n15** `n12D153⊗line` rank5,D459, `Rphi=.711578943244` (`R2=.415317578068`, RJ `.333045778541`, Rfull `−.063153469202`), beats old n15 `.721743971163` by **`.010165027919`**. **n18** `n12D153⊗n6Rphimin` rank7,D1683, `Rphi=.855935684631`, `R2=.506021156929`, beats old n18 `.859365582298` by **`.003429897667`**. **n21** `n12D153⊗n9C1` rank7,D6273, `Rphi=.988771071439`, `R2=.595517854630`, RJ `.454424140590`, Rfull `−.191549122811`, beats prior absolute n21 `.998936099358` by **`.010165027919`** and old shear1.011856245252. **n24** best among listed additive products: **n12²** rank8,D23409, `Rphi=1.118176560579`, `R2=.668132733958`, RJ `.503589134905`, Rfull `−.288809360580`; other candidates higher Rphi (n12×line×n9 1.141261734393; n12×n6min² 1.152783088972; n6min⁴ 1.187389617365; n9²×n6min 1.156212986640; line⁸ 1.219925303632). n24 refers only to these listed contiguous products; order variants/other products may differ. All values arithmetic predictions from verified factor records; no new measured best/negative/global optimum/Θ claim. |
| Corridor | unchanged; EOH out of scope. |

---

## 1. Tensor-product theorems (`scripts/01_tensor_theory.py` → `outputs/01_tensor_theory.json`)

Let `K=K1⊕K2={(a,b):a∈K1,b∈K2}` on disjoint contiguous blocks `n1,n2`.

- **Rank:** `r=r1+r2`.
- **Dual:** `K⊥=K1⊥×K2⊥`; uniform `p=p1⊗p2`.
- **Offsets:** `D=K⊥∩({0,±1}^{n1}×{0,±1}^{n2})=D1×D2`, so `|D|=|D1||D2|`; weights factor `u1^{wt(a)+wt(b)}`; `Z=Z1Z2`, `Ea=Ea1+Ea2`, target additive.
- **Hitting:** if both factors hit, nonzero `(a,b)` with `a≠0` hits in first block; `a=0,b≠0` hits second. Conversely a bad nonzero factor paired with zero gives a bad product word. Hence product hitting ⇔ both factors hitting.
- **Additivity for contiguous block order:** prefix trie concatenates; conditional collision sequence of product concatenates (second block independent given its own prefix); `E[−lnC_i]`, `Eφ(C_i)`, `E C_i` terms add; `R2=ΣE[−lnC]−target`, `Rphi=ΣEφ−target`, `RJ=Σ−ln(EC)−target` additive; `C_full(p1⊗p2)=C_full(p1)C_full(p2)`, `Rfull=−lnCfull−target` additive; `H(p)=H(p1)+H(p2)`, `H−L` additive.
- **Order caveat:** additivity needs the blocks contiguous (and factors in their own recorded orders); arbitrary coordinate interleaving preserves D relabeled/Z/weights/Ea/target/Cfull/Rfull/H−L but changes sequential R2/Rphi/RJ and could lower/raise. No order variants evaluated here.

---

## 2. Factor records used

| factor | rank | D | R2 | Rphi | RJ | Rfull |
|---|---:|---:|---:|---:|---:|---:|
| n12 D153 newest |4|153|.3340663669789712|**.5590882802896195**|.25179456745263584|−.14440468029020392|
| n3 line L=(1,2,3)|1|3|.0812512110886575|.152490662954|.0812512110886575|.0812512110886575|
| n6 Rphi-min |3|11|.17195478994956348|.29684740434135826|—|—|
| n9 C1 |3|41|.26145148765148174|.429682791149131|.202629573137674|−.0471444425205576|

n12 values independently verified Phase62; line/n6/n9 from prior verified outputs (n6 Rphi-min at different orbit from n6 R2-min; R_J/Rfull not needed/used here).

---

## 3. Additive products and record comparisons

| product | rank | D | R2 | Rphi | RJ | Rfull | comparison |
|---|---:|---:|---:|---:|---:|---:|---|
| **n15 = n12⊗line** |5|459|.415317578068|**.711578943244**|.333045778541|−.063153469202| old n15 .721743971163 → drop **.010165027919** |
| **n18 = n12⊗n6min** |7|1683|.506021156929|**.855935684631**|—|—| old n18 .859365582298 → drop **.003429897667** |
| **n21 = n12⊗n9C1** |7|6273|.595517854630|**.988771071439**|.454424140590|−.191549122811| prior absolute n21 .998936099358 → drop **.010165027919**; shear old1.011856245252 → drop .023085173813 |
| **n24 = n12²** |8|23409|.668132733958|**1.118176560579**|.503589134905|−.288809360580| **best Rphi among listed n24 candidates** |
| n24 = n12×line×n9 |8|18819|.676769065719|1.141261734393|.535675351679|−.110297911722| same as n15×n9/product commute |
| n24 = n12×n6min² |10|18513|.677975946878|1.152783088972|—|—| higher Rphi; lower R2 than n12² |
| n24 = n6min⁴ |12|14641|.687819159798|1.187389617365|—|—| higher Rphi |
| n24 = n12×n6min×line² |9|15147|.668523579106|1.160917010539|—|—| higher Rphi |
| n24 = n9²×n6min |9|18491|.694857765253|1.156212986640|—|—| higher Rphi |
| n24 = line⁸ |8|6561|.650009688709|1.219925303632|.650009688709|.650009688709| lowest R2 among listed n24 but highest Rphi |

- New additive records: **n15 .711578943244 < .721743971163**, **n18 .855935684631 < .859365582298**, **n21 .988771071439 < .998936099358**; all still positive and above n9 `.429682791149` (n15 ~1.66×, n18 ~1.99×, n21 ~2.30×). R2 also lower for n15/n18/n21 relative to prior products; n21 R2 `.595517854630`.
- **n24:** best listed additive Rphi is `n12²` **1.118176560579** (R2 `.668132733958`); `n12×line×n9` 1.141261734393; `line⁸` has lowest R2 `.650009688709` but Rphi 1.219925303632. This is a comparison only among listed additive products, not a global n24 optimum; other products/order variants not excluded. No existing verified n24 record was located/claimed here.

---

## 4. Status/no overclaim

All values above are **arithmetic consequences** of tensor additivity and the stated factor records; no actual n15/n18/n21/n24 matrices, brute hitting, D enumeration or D-trie evaluation were performed in this theory member. w1/w2/w4/w5 construct/verify exact products (rank, hitting all nonzero, D product, exact Rphi/R2/RJ/Rfull). Order interleaving may change Rphi; no lower bound/proof; no new measured best claimed in this theory member; no invalid support-`E L`; no Θ(C7) claim; corridor unchanged; EOH out of scope.

---

## 5. Artifacts

Under `runs/phase63/pod_e_entropy/members/c7-e-w3/`:
| file | content |
|---|---|
| `scripts/01_tensor_theory.py` → `outputs/01_tensor_theory.json`, `outputs/01_run.log` | tensor rank/hitting/D/additivity theory, factor record table, additive n15/n18/n21/n24 candidate arithmetic and comparisons |
| `README.md`, `submission.json` | this report and machine-readable submission |

Read-only inputs: Phase62 synthesis, verified factor records from Phase51/60/62 outputs, phase63 brief. Pinned interpreter; no pycache/network/writes outside member dir. No Θ(C7) claim; corridor unchanged.

---

## 6. Status ledger

| Claim | Status | Evidence |
|---|---|---|
| Direct sum rank r1+r2; K⊥ product; D=D1×D2 product size; Z product; Ea/target add; hitting product iff factors hit; contiguous R2/Rphi/RJ/Rfull/H−L additive; interleaving order changes sequential values | theorem | §1; JSON |
| n15 n12⊗line predicted rank5,D459,Rphi .711578943244,R2 .415317578068,RJ .333045778541,Rfull−.063153469202; beats old .721743971163 by .010165027919 | arithmetic prediction | §3; JSON |
| n18 n12⊗n6min predicted rank7,D1683,Rphi .855935684631,R2 .506021156929; beats old .859365582298 by .003429897667 | arithmetic prediction | §3; JSON |
| n21 n12⊗n9C1 predicted rank7,D6273,Rphi .988771071439,R2 .595517854630,RJ .454424140590,Rfull−.191549122811; beats prior .998936099358 by .010165027919 | arithmetic prediction | §3; JSON |
| n24 best listed additive n12² Rphi1.118176560579,R2 .668132733958,RJ .503589134905,Rfull−.288809360580; other candidates compared; not global | arithmetic prediction | §3; JSON |
| Actual product construction/brute hitting/D-trie verification; order variants/global optimality | **OPEN**, w1/w2/w4/w5 | §4; blocker |
| Any Θ(C7) corridor movement | none | — |
