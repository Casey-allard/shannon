# c7-e-w3 — Phase 34: n18 6D hitting `K≤F7^18`, PG(5,7) covering, direct sums, and dimension/hear behavior of `R2`/`R_phi`

| Field | Value |
|---|---|
| Member | `c7-e-w3` (Pod E, lead `c7-pod-e`, shared task `task-170`) |
| Phase-34 target | theory of n18 6D hitting; PG(5,7) 19608 points/117648 vectors; triangular shears; dimension/direct-sum behavior; whether R2/Rphi continue dropping toward `.00629` or negative; obstruction |
| Status | `partial` — 6D covering theory and direct-sum table completed. `PG(5,7)` has **19608** points / **117648** nonzero vectors; `|K⊥|=7^{12}=13,841,287,201`; `H−L=12ln7−18lnθ=1.7642078122`. Direct sums tensor-additive; all positive; smallest n18 direct R2 `2·n9best=.012581517534` (still above n9 `.006290758767`); Rphi direct min `1.032863149578` (n9 min `.429682791149` remains lowest). Triangular upper-block shears preserve hitting in dim6. **General n18 6D hitting scan not completed in this member** (w2/w4); no evidence whether optimized shears can push R2 below `.00629` or negative. No proof/obstruction; no counterexample; R2/Rphi still live. Corrections: affine-hyperplane count is **2n** (36 for n18, not18); phase30 `K6bestR2⊕n9shear` Rphi pairing corrected to `.843853625` (specific n6 R2-min orbit Rphi `.327422050`, not global n6 Rphi min `.296847404`, which belongs to another orbit). |
| Corridor | unchanged; no Θ(C7) claim; EOH out of scope. |

---

## 1. 6D hitting as a PG(5,7) three-class covering

`K≤F7^18`, dim6; generator `G` 6×18; `ℓ_i(v)=(vG)_i`; hitting: every nonzero `v∈F7^6` has some `ℓ_i(v)∈{3,4}={±3}`.

- `|PG(5,7)|=(7^6−1)/6=117648/6=**19608`** projective points, **117648** nonzero vectors.
- Scaling criterion: hitting iff every projective point's 18 coordinate values cover all three classes of `F7*/{±1}`.
- Equivalently `K∩{0,±1,±2}^18={0}`; equivalently the **36** affine hyperplanes `{ℓ_i=3}`, `{ℓ_i=4}` (`i=1..18`) cover `K\{0}` (each has `7^5=16807` vectors; general count `2n` hyperplanes for `n` coordinates and `r`-dim K, each `7^{r−1}`).
- `|K⊥|=7^{18−6}=7^{12}=**13,841,287,201**`; uniform `p` on `K⊥` is an exact P18 u1 face minimizer (`W^{⊗18}p=θ^{-18}1`).
- `H−L=12ln7−18lnθ=**1.7642078122**` (`=6×n3 .29403463537`).
- H-periodic family `p_q(x)=q(Kx)/|K⊥|`, quotient `G/H≅F7^6` of size `7^6=117649`, same Fourier proof as n9/n15: every `q` gives a face point.

D-trie / MITM: `D=K⊥∩{0,±1}^18`; direct product D sizes known; naive box 3^18=387,420,489, use 9+9 MITM matching syndromes in F7^6 (w1/w4). No full D-trie scan in this member.

---

## 2. Direct sums (all positive; tensor-additive)

Exact additive values from verified factors (`scripts/01_n18_theory.py` → `outputs/01_n18_theory.json`):

| n18 direct sum | `R2` | `R_phi` | `R_J` | `R_full` |
|---|---:|---:|---:|---:|
| `n9best⊕n9best` | **.012581517534** | **1.032863149578** | −.0416451402 | .006351570 |
| `K6⊕K6⊕K6` | .570760419 | .986460152 | .316946301 | −.196041002 |
| `K*⊕K*⊕K*` | .092241324 | .984583735 | −.061194360 | .144513333 |
| `K6⊕K6⊕K*` | .411254054 | .985834680 | .190899414 | −.082522891 |
| `K6⊕K*⊕K*` | .251747689 | .985209208 | .064852527 | .030995221 |
| `K6⊕n12bestR2` | .234164337 | .983664151 | .111003531 | .030995221 |
| `K6⊕n12bestRphi` | .538853345 | .902719194 | .377851246 | −.112648850 |
| `n15bestR2⊕line` | .109497402 | .996344285 | .063106023 | .132598107 |
| `n9best⊕K6⊕line` | .277795443 | .997742285 | .166077408 | .019079995 |

Checks: `n9best⊕n9best` R2 `2·.006290758767=.012581517534`, Rphi `2·.516431574789=1.032863149578`, E[a]=5.602487911,D=1521; `K*^3` R2 `3·.030747108=.092241324`; `n6bestR2⊕n9shear⊕line` R2 `.028246191+.081251211=.109497402`, Rphi `.843853625+.15249066=.996344285`; all additive.

**Corrections recorded:** (a) hyperplane count is `2n` (30 for n15, 36 for n18); earlier carry of "18 affine hyperplanes" in n15 text was wrong. (b) Phase30 row `K6bestR2⊕n9shear` Rphi `.813278979` paired n6 R2-min with global n6 Rphi-min from a different orbit; specific n6 R2-min orbit has Rphi `.327422050` (from phase30 synthesis n15bestRphi `.843853625−.516431575`), so corrected Rphi for that direct sum is `.843853625`. R2 values unchanged.

All direct sums positive; direct sums cannot beat the smallest positive factor: with positive R2 factors, sum≥2·min factor >n9 `.00629`; so n18 direct sums cannot lower below n9. Rphi direct sums similarly >`2·.42968` if using n9 Rphi-min; in fact n18 direct min 1.03286.

---

## 3. Dimension/direct-sum behavior and why R2/Rphi may or may not drop

- **Historical minima:** n6 R2 `.02195543` (Rphi min `.29684740` different orbit); n9 R2 `.006290758767` (at best-R2 shear), n9 Rphi min `.429682791149`; n12 best R2 `.043910864` (order-min K*⊕K*), best Rphi `.573899144`; n15 best R2 `.028246191`, best Rphi `.726389807`; n18 direct best R2 `.012581518`, best Rphi `1.032863150`. **n9 still has the lowest tested R2 and Rphi**; dimension is not monotone; n18 direct sums are twice n9 R2.
- **Shears:** triangular upper-block shears preserve hitting in dim6; n9 optimized shear lowered R2 from direct `.111998+` to `.00629076`, so coupling *can* greatly lower R2. Random/sheared n12/n15 searches found minima `.04391`/`.028246` (not below n9), but those searches were non-exhaustive. For n18, shears/order changes of `n9best⊕n9best`, `K6^3`, `n15best⊕line`, etc. could in principle lower R2 further or cross zero; no n18 scan result in this member; **no theoretical obstruction to R2≤0 or Rphi≤0 is known**.
- **Mechanism:** shears alter `D=K⊥∩{0,±1}^n`, prefix trie, target `E[a]`, and conditional collision tails. `R_J` Jensen-before-log can fail; `R2=ΣE[−lnC_i]−target` and `R_phi≥R2` are stronger. n9 R2 `.00629` is a delicate cancellation (`R_J=−.02082`, Jensen gap `.02711`); Rphi robust `.51643` at best-R2 shear and global min `.42968`. Increasing dimension adds positive additive factors for direct sums, but optimized shears could still erode the margin; no proof either way.
- **Obstruction/missing theorem:** no universal positivity theorem and no negative counterexample for R2/Rphi; no classification of minimizing 6D shears. No invalid support-`E L`; no Θ(C7) claim; corridor unchanged; EOH out of scope.

---

## 4. Artifacts

Under `runs/phase34/pod_e_entropy/members/c7-e-w3/`:
| file | content |
|---|---|
| `scripts/01_n18_theory.py` → `outputs/01_n18_theory.json`, `outputs/01_run.log` | PG(5,7) counts, H−L, direct-sum n18 table, known minima, shear/dimension theory and corrections |
| `README.md`, `submission.json` | this report and machine-readable submission |

Read-only inputs: phase28–33 results/synthesis, phase34 brief. Pinned interpreter; no pycache/network/writes outside member dir. No Θ(C7) claim; corridor unchanged.

---

## 5. Status ledger

| Claim | Status | Evidence |
|---|---|---|
| 6D hitting ⇔ PG(5,7) 19608 points/117648 vectors coordinate classes cover three F7*/±; ⇔ K∩{0,±1,±2}^18={0}; 36 affine hyperplanes cover K\{0} (2n general); |K⊥|=7^12=13,841,287,201; H−L=1.7642078122 | proof/reformulation | §1 |
| Direct sums positive additive: n9best² R2 .012581517534/Rphi1.032863149578; K*^3 .092241324/.984583735; K6^3 .570760419/.986460152; n6+n12bestR2 .234164337/.983664151; n15best+line .109497402/.996344285; all additive | exact from verified factors | §2; `01_n18_theory.json` |
| Corrections: 2n hyperplanes (36 n18); phase30 K6bestR2+n9shear Rphi .843853625 not .813278979 | correction | §2 |
| n9 lowest tested R2 .006290758767/Rphi min .429682791149; n12/n15/n18 direct lower? n12 .04391,n15 .028246,n18 direct .0125815 all >n9; triangular shears preserve hitting; n18 sheared scan not done; no obstruction to negative | numeric/theory | §3 |
| Uniform proof R2/Rphi or counterexample; n18 general shear scan | **OPEN**, no counterexample | §3; blocker |
| Any Θ(C7) corridor movement | none | — |
