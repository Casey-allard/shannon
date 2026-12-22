# c7-e-w3 — Phase 36: n21 7D hitting `K≤F7^21`; PG(6,7) covering, direct sums, dimension behavior, obstruction

| Field | Value |
|---|---|
| Member | `c7-e-w3` (Pod E, lead `c7-pod-e`, shared task `task-176`) |
| Phase-36 target | theory of n21 7D hitting; PG(6,7) counts; 2n affine hyperplanes; triangular shears; dimension non-monotonicity; direct-sum additive; obstruction to negative/drop |
| Status | `partial` — covering theory and direct-sum table completed. `PG(6,7)` has `(7^7−1)/6=823542/6=**137257`** points / **823542** nonzero vectors; `|K⊥|=7^{14}=678,223,072,849`; `H−L=14ln7−21lnθ=2.058242447592`; `2n=42` affine hyperplanes cover `K\{0}`. Dim7 direct sums all positive; smallest direct R2 `.050201623` (`n9best⊕2·n6R2min` = `n12K*K*⊕n9best`), smallest direct Rphi `1.062086164` (`n18Rphimin⊕line`), both far above n9 minima `.006290758767`/`.429682791149`. n9 remains lowest tested both; dimension not monotone. Triangular upper-block shears preserve hitting; shears can lower R2 (n9 evidence) but n21 general shear/random scan not done in this member (w2/w4); **no theoretical obstruction to drop/negative known, no counterexample**. No overclaim. |
| Corridor | unchanged; no Θ(C7) claim; EOH out of scope. |

---

## 1. n21 7D hitting as PG(6,7) covering

`K≤F7^21`, dim7; generator `G` 7×21; coordinate functionals `ℓ_i(v)=(vG)_i`; hitting: every nonzero `v∈F7^7` has some `ℓ_i(v)∈{3,4}={±3}`.

- `|PG(6,7)|=(7^7−1)/6=823542/6=**137257`** projective points; **823542** nonzero vectors.
- Scaling criterion: hitting iff every projective point's 21 coordinate values cover all three classes of `F7*/{±1}`.
- Equivalently `K∩{0,±1,±2}^21={0}`; equivalently the **42** affine hyperplanes `{ℓ_i=3}`, `{ℓ_i=4}` (`i=1..21`, general `2n`) cover `K\{0}` (each `7^6=117649` vectors).
- `|K⊥|=7^{21−7}=7^{14}=**678,223,072,849**`; uniform `p` on `K⊥` is an exact P21 u1 face minimizer (`W^{⊗21}p=θ^{-21}1`).
- `H−L=14ln7−21lnθ=**2.058242447592**` (`=7×n3 .29403463537`).
- H-periodic family `p_q(x)=q(Kx)/|K⊥|`, quotient `G/H≅F7^7` size823543, same Fourier/hitting proof gives exact face points.
- D-trie/MITM: `D=K⊥∩{0,±1}^21`; naive box `3^21=10.46e9`; split10+11 (59049+177147) matching syndromes in F7^7, or direct product box for direct sums; not implemented in this theory member.

---

## 2. Dimension-7 direct sums (tensor-additive; all positive)

Exact additive values from verified factor minima (`scripts/01_n21_theory.py` → `outputs/01_n21_theory.json`):

| n21 direct sum | `R2` | `R_phi` |
|---|---:|---:|
| `n9best⊕n9best⊕line` (=`n18R2min⊕line`) | .093832729 | 1.185353810 |
| `n9best⊕2·n6R2min` | **.050201623** | 1.171275675 |
| `n12 K*⊕K* ⊕ n9best` | **.050201623** | 1.171275675 |
| `K*⊕K*⊕K*⊕line` | .173492535 | 1.137074395 |
| `K6⊕K6⊕K6⊕line` | .652011630 | 1.138950812 |
| `n18Rphimin⊕line` | .445909342 | **1.062086164** |
| `n15bestR2⊕n6R2min` | .050201623 | 1.171275675 |
| `n9Rphimin⊕2·n6R2min` | .305362352 | 1.084526891 |
| `n12bestRphi⊕n6R2min⊕2·line` | .533057726 | 1.206302514 |

Checks: `n9best⊕n9best⊕line` R2 `.012581517534+.081251211089=.093832728623`; `n12K*K*+n9best` R2 `.043910864451+.006290758767=.050201623218`; `n15bestR2+n6R2min` same; `K*³⊕line` R2 `3·.030747108+.081251211=.173492535`; Rphi sums match (n6bestR2 specific Rphi `.327422050`, n15bestR2 Rphi `.843853625`, n18Rphimin `.909595504277`). All additive positive; direct sums inherit positivity and cannot beat the smallest positive factor, hence none beat n9.

---

## 3. Dimension behavior, shears, obstruction

- **Minima by dimension:** n6 R2 `.021955432` / Rphi `.296847404`; n9 `.006290758767` / `.429682791149`; n12 `.043910864` / `.573899143626`; n15 `.028246191` / `.72638980658`; n18 `.012581518` / `.909595504277`; n21 direct `.050201623` / `1.062086164`. **n9 remains lowest tested both; dimension is not monotone.** n21 direct R2 is ~8× n9; Rphi ~2.5× n9.
- **Triangular upper-block shears** preserve hitting in dim7 (first nonzero block coefficient hits in its diagonal hitting block unaffected by upper shear). n9 optimized shear shows coupling can lower R2 from direct `.111998+` to `.00629076`; n18/n12 shears/order searches did not beat n9; n21 shear/order/random greedy 7D covers are the w1/w2/w4 search task, not computed here.
- **Why R2/Rphi may/may not continue dropping:** shears/order alter `D=K⊥∩{0,±1}^n`, prefix trie, target, and conditional collision tails; R2 is a delicate cancellation (n9 R2 `.00629`, R_J `−.02082`, Jensen gap `.02711`), Rphi robust (n9 min `.42968`). Direct sums add positive factors and cannot lower below n9; shears could in principle lower R2 toward zero or negative, but no evidence at n12/n15/n18 and no obstruction theorem. Rphi has never gone below `.296847` (n6) / `.42968` (n9); no proof positivity. R_J/R_full already fail; R2/Rphi remain live, unrefuted.
- **Obstruction/no-overclaim:** no distribution-free theorem, no KKT/moment bound for n21, no n21 negative/drop found in this member. d=7 covering geometry has exact counts; existence of 7D hitting K with small D/sheared low R2 is open search. No invalid support-`E L`; no Θ(C7) claim; corridor unchanged; EOH out of scope.

---

## 4. Artifacts

Under `runs/phase36/pod_e_entropy/members/c7-e-w3/`:
| file | content |
|---|---|
| `scripts/01_n21_theory.py` → `outputs/01_n21_theory.json`, `outputs/01_run.log` | PG(6,7) counts, H−L, dim7 direct-sum table, dimension minima, shear/dimension theory |
| `README.md`, `submission.json` | this report and machine-readable submission |

Read-only inputs: phase28–35 results/synthesis, phase36 brief. Pinned interpreter; no pycache/network/writes outside member dir. No Θ(C7) claim; corridor unchanged.

---

## 5. Status ledger

| Claim | Status | Evidence |
|---|---|---|
| n21 7D hitting ⇔ PG(6,7) 137257 points/823542 vectors coordinate classes cover all3 F7*/±; ⇔ K∩{0,±1,±2}^21={0}; 42 affine hyperplanes (2n) cover K\{0}; |K⊥|=7^14=678,223,072,849; H−L=2.058242447592 | proof/reformulation | §1 |
| Dim7 direct sums positive additive; min direct R2 `.050201623` (`n9best⊕2 n6R2min`, `n12K*K*⊕n9best`); min direct Rphi `1.062086164` (`n18Rphimin⊕line`); all >> n9 minima | exact additive calculation | §2; `01_n21_theory.json` |
| Dimension minima non-monotone: n6 .021955/.296847, n9 .00629076/.42968279, n12 .04391086/.57389914, n15 .02824619/.72638981, n18 .01258152/.90959550, n21 direct .05020162/1.062086; n9 lowest tested | numeric table | §3 |
| Triangular shears preserve hitting; shears can lower R2; n21 shear/random scan not done; no obstruction to negative; no counterexample | theory/open | §3; blocker |
| Any Θ(C7) corridor movement | none | — |
