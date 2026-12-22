# c7-e-w3 — Phase 30: 5D hitting `K≤F7^15`, triangular shears, direct sums, and `R2`/`R_phi` status

| Field | Value |
|---|---|
| Member | `c7-e-w3` (Pod E, lead `c7-pod-e`, shared task `task-158`) |
| Phase-30 target | theory of 5D hitting `K≤F7^15`; shears/direct sums preserving hitting; mechanism lowering R2/Rphi; relate n9 `.00629076` and n12 best `.04391`; obstruction to negative |
| Status | `partial` — 5D covering reformulation (`PG(4,7)`: 2801 points, 16806 nonzero vectors); exact direct-sum n15 values computed from additive factors, all positive; triangular shear theorem extends. n15 general 5D scan not completed in this member; global Phase30 scan results not available at writing. Baselines remain **R2 min `+.006290758767` at n9 shear**, **Rphi min `+.429682791149` at n9**; n12 best R2 `+.043910864451` (does not beat n9), n12 best Rphi `+.573899143626`. All R2/Rphi positive so far; no counterexample. R_J/R_full positivity already refuted at n6/n9; only R2/Rphi live. No proof/obstruction to negative; no overclaim. |
| Corridor | unchanged; no Θ(C7) claim; EOH out of scope. |

---

## 1. 5D hitting as PG(4,7) covering

`K≤F7^15`, dim5; generator `G` 5×15; `ℓ_i(v)=(vG)_i`; hitting: every nonzero `v∈F7^5` has some `ℓ_i(v)∈{3,4}={±3}`.

- `|PG(4,7)|=(7^5−1)/6=16806/6=**2801`** projective points, **16806** nonzero vectors.
- Since all scalar multiples of `v` are in K, hitting iff every projective point's 15 coordinate values cover all three classes of `F7*/{±1}`.
- Equivalently `K∩{0,±1,±2}^15={0}`, or the 18 affine hyperplanes `{ℓ_i=3}`, `{ℓ_i=4}` cover `K\{0}` (each 7^4=2401 vectors; 18·2401 incidences for 16805 nonzero vectors).
- `|K⊥|=7^{15−5}=7^{10}=**282,475,249**`; uniform `p` on `K⊥` is an exact P15 u1 face minimizer (`W^{⊗15}p=θ^{-15}1`).
- Actual entropy gap `H−L=10ln7−15lnθ=**1.470173176852**` (=5×n3 `.29403463537`).
- D-trie: `D=K⊥∩{0,±1}^15`, box 3^15=14,348,907 filtered by 5 constraints; weights `u1^{wt}`; for direct sums `D` is product-small; general shears increase D. No full n15 scan in this member.

---

## 2. Direct sums (tensor-additive positive)

All block direct sums are hitting and `R2/Rphi/RJ/Rfull` additive. Exact values inferred from verified factors (`scripts/01_n15_theory.py` → `outputs/01_n15_theory.json`):

| n15 direct sum | `R2` | `R_phi` | `R_J` | `R_full` |
|---|---:|---:|---:|---:|
| `K6⊕n9shear` | .196544232 | .845251625 | .084826197 | −.062171216 |
| `K*⊕n9shear` | .037037867 | .844626153 | −.041220690 | .051346896 |
| `K6⊕K6⊕line` | .461758157 | .810130761 | .292548745 | −.049442791 |
| `K*⊕K*⊕line` | .142745427 | .808879817 | .040454971 | .177593433 |
| `K6⊕K*⊕line` | .302251792 | .809505289 | .166501858 | .064075321 |
| `line^5` (=H^⊗5) | .406256055 | .762453300 | .406256055 | .406256055 |
| `K6bestR2⊕n9shear` | **.028246191** | .813278979 | — | — |
| `n12bestR2⊕line` | .125162076 | .807334760 | — | — |
| `n12bestRphi⊕line` | .429851083 | .726389804 | — | — |

Additivity checks: `K6⊕n9shear` R2 `.190253473+.006290759=.196544232`, Rphi `.328820051+.516431575=.845251626`; `K*⊕n9shear` `.030747108+.006290759=.037037867`, `.328194578+.516431575=.844626153`; `line^5` `5·.081251211=.406256055`, `5·.15249066=.7624533`; `K*⊕K*⊕line` R2 `2·.030747108+.081251211=.142745427`. All positive; direct sums inherit positivity from positive factors. No direct-sum n15 nonpositive value exists if factor minima remain positive. (Rows marked — have only R2/Rphi quoted from known-orbit minima; E[a]/other components not specified.)

---

## 3. Triangular shears and mechanism

**Triangular upper-block shear theorem** (same as n9/n12): partition coordinates into blocks with diagonal block rows forming hitting spaces; earlier rows may have arbitrary entries in later blocks, later rows vanish in earlier blocks. For any nonzero coefficient vector, its first nonzero block coefficient contributes a nonzero codeword from a hitting diagonal block entirely within that block (upper rows only affect later blocks), so some coordinate is ±3. Hitting preserved.

- n9 optimized shear is exactly `K6⊕line` with arbitrary last3 entries in rows0,1; row2 line. Its best `R2=.006290758767>0`, `Rphi=.516431575`, `RJ=−.020822570`, `Rfull=.003175785`, `E[a]=2.80124396`, `C_full=.191527553`.
- n12 best `R2=.043910864451` came from order-minimized `K*⊕K*` (`RJ=.005354764`, `Rphi=.654844100`, `Rfull=.096342222`); n12 best Rphi `.573899143626` at permutation-search plane (`R2=.348599872`, `RJ=.272202479`, `Rfull=−.047301849`). **n12 does not beat n9**: n9 R2 `.00629076` < n12 `.04391086`; n9 Rphi `.42968279` < n12 `.57389914`.
- For n15, candidate triangular shears include `K6⊕n9shear` (twist upper rows into later blocks), `K6⊕K6⊕line`, `n9shear⊕K6`, `n9shear⊕line²`, and block order changes. These can alter D/trie and lower R2 below direct sums, but general n15 optimization is the w2/w4 search task; no n15 result is claimed here beyond direct sums.

**Mechanism**: shears/order changes alter the box set `D=K⊥∩{0,±1}^n`, its weights, prefix trie, and target `E[a]`. They create high-collision/deterministic tails and raise the mean-collision product, inflating the Jensen gap between `R_J=−Σln(EC_i)−target` and `R2=ΣE[−lnC_i]−target`; `R_J` can be negative (n9 best R2 has `RJ=−.02082`), while R2 and `R_phi≥R2` remain positive. Reaching n9 R2 `.00629` required optimization over shears (direct sum was `.111998+`); no sign crossing observed. n12 best R2 is larger than n9, so dimension is not monotone in danger.

**Obstruction to negative / missing theorem:** none known. Direct sums are strictly positive; triangular shears can lower R2 by orders of magnitude but all tested remain >0. R2 is the fragile live target (margin `.00629` at n9); R_phi remains robust (`.42968`). A counterexample with R2≤0 would kill only R2 (not R_phi or H−L); a negative Rphi would kill the strongest current bound. No proof either way; finite float64 scans non-exhaustive.

No invalid support-`E L`; no Θ(C7) claim; corridor unchanged; EOH out of scope.

---

## 4. Artifacts

Under `runs/phase30/pod_e_entropy/members/c7-e-w3/`:
| file | content |
|---|---|
| `scripts/01_n15_theory.py` → `outputs/01_n15_theory.json`, `outputs/01_run.log` | PG(4,7) counts, H−L n6/n9/n12/n15, direct-sum n15 table from additive factors, known minima, shear/mechanism/theory notes |
| `README.md`, `submission.json` | this report and machine-readable submission |

Read-only inputs: phase27–29 results/synthesis, phase30 brief. Pinned interpreter; no pycache/network/writes outside member dir. No Θ(C7) claim; corridor unchanged.

---

## 5. Status ledger

| Claim | Status | Evidence |
|---|---|---|
| 5D hitting ⇔ PG(4,7) 2801 points/16806 vectors coordinate classes cover all three F7*/±; ⇔ K∩{0,±1,±2}^15={0}; 18 affine hyperplanes cover K\{0}; |K⊥|=7^10=282,475,249; H−L=1.470173176852 | proof/reformulation | §1 |
| Direct sums positive additive: K6⊕n9shear .196544232/.845251625; K*⊕n9shear .037037867/.844626153; K6⊕K6⊕line .461758157/.810130761; K*⊕K*⊕line .142745427/.808879817; line^5 .406256055/.7624533; K6bestR2⊕n9shear .028246191/.813278979; n12bestR2⊕line .125162076/.807334760 | exact additive from verified factors | §2; `01_n15_theory.json` |
| Triangular upper-block shears preserve hitting; n9 shear best R2 .006290758767>0,Rphi .516431575,RJ −.020822570,Rfull .003175785; n9 Rphi min .429682791>0; n12 best R2 .043910864451>0,Rphi .573899143626; n12 does not beat n9 | phase28/29 evidence + proof shear | §3 |
| Mechanism shear/order alters D/trie/collision tails/target, inflates RJ Jensen gap; R2 fragile .00629, Rphi robust .42968; no obstruction to negative known | analytic/numeric | §3 |
| General n15 scan/minima, uniform proof R2/Rphi≥cn, counterexample R2/Rphi≤0 | **OPEN** / not computed here | §3; blocker |
| Any Θ(C7) corridor movement | none | — |
