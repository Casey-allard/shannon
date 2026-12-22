# c7-e-w3 — Phase 28: 3D hitting subspaces `K≤F7^9` as projective coverings; direct sums vs indecomposable; `R2`/`R_phi` status

| Field | Value |
|---|---|
| Member | `c7-e-w3` (Pod E, lead `c7-pod-e`, shared task `task-152`) |
| Phase-28 target | theory/structure of 3D hitting subspaces as coverings of PG(2,7) by 9 double lines; build/classify families, relate direct sums/indecomposable; analyze R2/Rphi decrease vs R_J negative |
| Status | `partial` — structural covering criterion derived and checked; direct sums computed exactly and positive. Own random search (120,000 random 3×9 generator matrices) found **24 indecomposable hitting 3D spaces**, all `D`-box size33–47, all **R2>0, Rphi>0** (own min R2 `.154401`, Rphi `.470683`); no violation. Broader w2 search (per lead) finds **min R2 `.0168677>0`, min Rphi `.4326827>0`**; `R_J` min `−.0003157` (slightly negative), `R_full` min `−.077177`; **no R2/Rphi≤0 found**. Direct sums `K6⊕line`, `K*⊕line`, `line³` give exact additive positive values. No proof; R2 now has very small positive margin `.01687`; Rphi robust `>.432`; no counterexample to either. |
| Corridor | unchanged; no Θ(C7) claim; EOH out of scope. |

---

## 1. Covering formulation (`scripts/01_covering_theory.py` → `outputs/01_covering_theory.json`)

Let `K≤F7^9` be 3-dimensional, `G` a 3×9 generator matrix (rows basis of K), coordinate functionals `ℓ_i(v)=(vG)_i`. Hitting condition: for every nonzero `v∈F7^3`, some `ℓ_i(v)∈{3,4}={±3}`.

**Projective form:** `|PG(2,7)|=(7^3−1)/6=57` points, represented by normalized nonzero `v∈F7^3` (342 nonzero vectors). Since K contains all scalar multiples `λv`, hitting for all nonzero vectors is equivalent to: for every projective point `[v]`, the nine values `ℓ_i(v)` (zeros excluded) **cover all three classes of `F7*/{±1}={±1},{±2},{±3}`**. Each nonzero coordinate covers exactly one `±`-scalar class for `v` (in the original vector condition, scaling by `λ` permutes classes); all three must occur.

**Equivalent affine/box form:** hitting fails iff some `v≠0` has all coordinates in `{0,±1,±2}^9` (scale a missing class to ±3); hence
`K` hitting ⇔ `K∩{0,±1,±2}^9={0}` (so also `K∩{−1,0,1}^9={0}` and `K∩D9={0}`).
Equivalently the 18 affine hyperplanes `{ℓ_i=3}` and `{ℓ_i=4}` (`i=1..9`, "9 double lines/planes") cover `K\{0}` (each has 7²=49 vectors; 882 incidences for342 nonzero vectors). This is a **linear 3-fold class covering / blocking-set** condition, not a generic projective line cover; the phrase "9 double lines" is interpreted as the 18 affine hyperplanes / 9 coordinate class families above.

`K⊥` has dimension6, `|K⊥|=7^6=117,649`; uniform `p` on `K⊥` is an exact u1 face minimizer (Fourier support K all nonzero modes killed; `W^{⊗9}p=θ^{-9}1`). For translation-invariant uniform `K⊥`, `D=K⊥∩{0,±1}^9`, row weights `W_d=u1^{wt(d)}`, `Z=Σ_D W_d`, `m=Z/|K⊥|`; prefix DP on the trie of D computes `E C_i`, `E[−ln C_i]`, `Eφ(C_i)`, `E[a]=Σ wt W_d/Z`, `target=E[a]ln(1/u1)` once (same for every x). Verified on direct sums below.

---

## 2. Direct sums (tensor/exact positive)

`K=K_6⊕K_3` uses first6 coords for a 2D hitting `K_6`, last3 for line `K_3=span(1,2,3)` (H n3 analogue). Then `K⊥=K6^⊥⊗K3^⊥`; uniform product; `R2`, `R_phi`, `R_J`, `R_full` are tensor-additive. Exact D-trie values:

| n9 K | `R_J` | `R2` | `R_phi` | `E[a]` | `D=K⊥∩{0,±1}^9` |
|---|---:|---:|---:|---:|---:|
| lead `K6⊕line` | .186899978 | **.271504684** | **.481310714** | 2.776535 | 39 |
| `K*⊕line` | .060853091 | **.111998319** | **.480685241** | 2.534640 | 33 |
| `line⊕line⊕line` (=H^⊗3) | .243753633 | **.243753633** | **.457471989** | 2.292744 | 27 |

Checks: `K6⊕line` R2 `.190253473+.081251211=.271504684`, Rphi `.328820051+.15249066=.481310711`; `K*⊕line` R2 `.030747108+.081251211=.111998319`, Rphi `.328194578+.15249066=.480685238`; line³ `3·.081251211=.243753633`, `3·.15249066=.45747198`; all match. Direct sums inherit positivity from positive factors; since all n6 R2/Rphi minima remain positive (`.021955/.296847`) and line positive, **no direct-sum 3D hitting space can be nonpositive** for R2/Rphi if those n6 minima hold. Direct sums cannot explain R2 decrease below factors; need coupled/indecomposable K.

---

## 3. Indecomposable families and own random search

A 3D K is decomposable across a coordinate partition `I|I^c` iff the column spans `U_I=span(g_i:i∈I)` and `U_Ic` satisfy `U_I∩U_Ic={0}` and `dim U_I+dim U_Ic=3`; tested exhaustively over all nonempty proper subsets for each hit. Random search: 120,000 random 3×9 matrices over F7, rank3, hitting test over all 342 nonzero vectors, D-trie evaluation.

- **24 hitting spaces found** (~0.02%); **0 decomposable among them**; all 24 indecomposable/coupled; D sizes 33–47; no R2/Rphi violation.
- Own sample minima: `R2=.154400663` (sample G `[[6,3,2,5,1,5,6,3,4],[5,6,3,5,2,3,1,6,1],[3,5,6,2,5,6,3,0,5]]`), `R_phi=.470683441`; sample R_J min `.137114`, so own random hits are far milder than the extremal known ones. All `R2,Rphi,R_J,R_full` positive in own sample. (Sample G matrices and all D/EC/Eneg/Ephi arrays are in `outputs/01_covering_theory.json`.)
- **w2 broader search (lead report):** min `R2=.0168677>0`, min `R_phi=.4326827>0`, min `R_J=−.0003157` (slightly negative), min `R_full=−.077177`; **no R2≤0 or Rphi≤0**. Thus 3D coupled spaces can drive R2 close to zero (`.01687`), far below direct-sum values, while Rphi remains `.43`; R_J has now also gone slightly negative at n9, R_full more negative. w2 coverage/classification is authoritative for the scan; own 24 samples are a small independent set.

---

## 4. Mechanism: why R_J can fail while R2/Rphi stay positive

Valid hierarchy: `R_J=Σ_i−ln(E C_i)−target ≤ R2=Σ_i E[−ln C_i]−target ≤ R_phi=Σ_i Eφ(C_i)−target ≤ H−L`, `R_full≤H−L`.

- `R_J` applies Jensen **before** the logarithm levelwise to `C_i`; at prefixes where `C_i` is large/near1 (deterministic tails) the mean `E C_i` is inflated by tails, making `−ln E C_i` small/negative relative to target. At n6 K* `R_J<0` while R2/Rphi stay positive; n9 w2 `R_J=−.0003157` similarly.
- `R2` uses `E[−ln C_i]` (concavity of log / Jensen in the other direction); `R_phi≥R2` further uses the exact minimum entropy at collision `C_i` (φ(C)≥−ln C). Hence R2/Rphi retain positive margins even when the mean-collision functional `R_J` fails.
- R2 margin is now tiny (`.01687` at n9); Rphi remains large (`.43268`). Hitting-plane minimizers with many deterministic `C_i=1` late levels and high-collision early/prefix tails produce high `E C_i` and large Jensen gaps; this is the identified **decrease mechanism** for R_J. For R2 the decrease comes from shrinking `E[−ln C_i]` relative to target as the plane becomes more concentrated/mixed; Rphi resists because φ penalizes collisions more/uses full 7-symbol entropy envelope.
- R_full uses the full-row collision + Jensen and already fails at n6 K (−.065347) and n9 (w2 min−.077177); it is not a viable target. R_J now also fails (slightly at n9); only R2 and R_phi (and actual H−L) remain unrefuted.

No proof of R2/Rphi positivity; no counterexample. No invalid support-`E L`; no Θ(C7) claim; corridor unchanged; EOH out of scope.

---

## 5. Artifacts

Under `runs/phase28/pod_e_entropy/members/c7-e-w3/`:
| file | content |
|---|---|
| `scripts/01_covering_theory.py` → `outputs/01_covering_theory.json`, `outputs/01_run.log` | PG(2,7)/covering criterion, direct-sum validations, random 3D hitting search, decomposability test, D-trie R2/Rphi/R_J/R_full/EC arrays, sample G matrices |
| `README.md`, `submission.json` | this report and machine-readable submission |

Read-only inputs: phase27 results/synthesis, phase28 brief. Pinned interpreter; no pycache/network/writes outside member dir. No Θ(C7) claim; corridor unchanged.

---

## 6. Status ledger

| Claim | Status | Evidence |
|---|---|---|
| Hitting K dim3 ⇔ every PG(2,7) point coordinates cover three classes F7*/±; ⇔ K∩{0,±1,±2}^9={0}; 18 affine hyperplanes cover K\{0}; `|K⊥|=7^6` uniform exact P9 u1 minimizer | proof/reformulation | §1 |
| Direct sums: lead K6⊕line R2=.271504684,Rphi=.481310714; K*⊕line .111998319/.480685241; line³ .243753633/.457471989; additive positive; no negative direct sum | exact D-trie, matches additivity | §2 |
| Random own search 120000: 24 indecomposable hitting spaces, D size33–47, min R2 .154401,minRphi .470683, all positive; decomposability criterion tested | numeric non-exhaustive | §3 |
| w2 broader (lead): min R2 .0168677>0,minRphi .4326827>0,minR_J −.0003157,minR_full−.077177; no R2/Rphi≤0 | lead/w2 report | §3 |
| Mechanism: R_J Jensen-before-log fails from high collision tail; R2/Rphi stronger pointwise log/φ; R2 margin tiny, Rphi robust; Rfull/RJ refuted as uniform targets | analytic/numeric | §4 |
| Uniform proof R2>=cn or Rphi>=cn; counterexample R2≤0/Rphi≤0 | **OPEN**, none found | §4; blocker |
| Any Θ(C7) corridor movement | none | — |
