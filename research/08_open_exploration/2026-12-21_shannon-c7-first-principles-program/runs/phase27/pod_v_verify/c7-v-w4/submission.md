# c7-v-w4 — Phase-27 audit: lead n6 crystal verified (R_full<0, H−L=.588069); SECOND crystal refutes R_J positivity on P6 (R_J=−.020398, R2/Rφ positive); scan647; n9 limited positive

**Auditor:** `c7-pod-v/c7-v-w4` · tree `tree-6be26c8968d658d3` · shared task `task-151`
**Window:** 2026-12-21 18:57–19:01 EST. Write scope: `runs/phase27/pod_v_verify/c7-v-w4/` only.
Companion: [`submission.json`](submission.json) — 7 candidates (`E27-01..04`, `S27-01..02`, `ALL27-01`).

## 0. FINAL ANSWER
**No complete proof of Θ(C7) exists in the audited phase-27 material; no Q_H² updates.** **Lead n6 hitting-plane crystal is independently verified exact:** `R_full=−.065347000818<0`, `R_J=.105648766899`, `R2=.190253473026`, `Rφ=.328820050559`, actual **`H−L=.588069270741`** (lead brief `4.47989` was WRONG and is corrected). **A SECOND hitting-plane crystal K\* has `R_J=−.020398119960<0`** on the u1 face P6 (exact global u1 minimizer), while `R2=+.030747107975`, `Rφ=+.328194578473`, `H−L=+.588069270741`. Thus **R_J positivity is REFUTED on P6 face**; R_J/R_full relaxations are dead as uniform global lower bounds, but **H−L/TRMI/Θ are not refuted** (actual gap positive). R2/Rφ remain positive on all tested points; no R2/Rφ≤0 found. Scan 647 hitting planes: 96 `R_full<0`, min R_J `−.020398`, min R2 `+.0219554`, min Rφ `+.296847`. n9 limited scan positive. Corridor unchanged `3.2588407547461085<Θ(C7)≤3.3176672073940954`; `α(C7⁴)=108` never upper. Only E/S/V; no A/L/T; Pod E root present, Pod S root absent cutoff.

### E27-01 — lead n6 crystal verified exact
- `K` basis `v1=(1,1,2,4,6,4)`, `v2=(5,3,2,1,5,6)`; pairs `(1,5),(1,3),(2,2),(4,1),(6,5),(4,6)`; `|K|=49`; every nonzero k has coordinate in `{3,4}`; `K∩D6={0}`, `K∩{0,±1,±2}^6={0}`, `K⊂A6`; `|K⊥|=2401`; p uniform `K⊥`; Fourier support exactly K; `W^{⊗6}p=θ^{−6}1` residual ≤`7.59e−19`; my independent Rayleigh `m=Z/2401=θ^{−6}`.
- Values (my independent `outputs/audit_n6_hitting.out` matches lead/Pod E to 1e−13): `E[a]=2.012287188989356`, target `1.184960677649118`, `C_full=.326405868418334`, **`R_full=−.065347000818146`**, `R_J=.105648766899412`, `R2=.190253473026167`, `Rφ=.328820050559285`; EC levels `[.49414423597,.82658490313,.72829746697,.92479492465,1,1]`; Eneg `[.70492783,.24281916,.32680744,.10065972,0,0]`; Eφ `[.72525972,.25358517,.42818214,.10675369,0,0]`.
- **`H(p)=ln2401=7.783640596221253`, `L6=6lnθ=7.195571325480`, `H−L=.588069270741`**; my independent `.5880692707409052`. Lead brief `.4.47989` incorrect; Pod E root and Pod S w1/w5 correct it. `R_full<0` is valid `≤H−L` positive but useless; kills only R_full relaxation, not H−L/TRMI/Θ. R_J/R2/Rφ positive at lead K.

### E27-02 — SECOND hitting plane K\* refutes R_J positivity on P6
- Basis **`v1=(4,2,1,4,3,0)`, `v2=(4,3,1,1,0,2)`**; all 48 nonzero k have coordinate in `{3,4}`; `K∩D6={0}`; `|K⊥|=2401`; p uniform `K⊥` exact global u1 minimizer (`W6p=θ^{−6}1`, my `audit_n6_hitting_second.out`).
- My independent values: `E[a]=1.770391557605879`, target `1.042517385830276`, `C_full=.335985089359851`, `R_full=+.048171111078547`; EC `[.73469706410,.73768488743,.69284283313,.95826433186,1,1]`; Eneg `[.30829702242,.31316260540,.39594293507,.05586193091,0,0]`; Eφ `[.43539744319,.42703650583,.44903418494,.05924383034,0,0]`; **`R_J=−.020398119959694<0`**, **`R2=+.030747107974951`**, **`Rφ=.328194578472768`**, **`H−L=.588069270740905`**. Pod E w2 verify matches to 1e−14.
- **`R_J≤R2` preserved; R2/Rφ positive.** This refutes uniform positivity of the R_J relaxation on global u1 minimizers P6, **not H−L/TRMI/Θ** (actual gap positive). R_full route already killed by lead K.

### E27-03 — n6 scan finite negative/positive
- **Pod E w2:** 647 distinct hitting 2D subspaces (64 direct sums + lead K + 582 random; GL2 RREF reps, not signed-perm orbit-quotiented); all uniform K⊥ are global u1 minimizers. Summary: **96 have `R_full<0`**; min R_full lead K `−.065347000818` (no further negative); **min R_J `−.020398119960` at K\***; **min R2 `+.021955432225`**; **min Rφ `+.296847404341`**; `any_RJ_le_0=true`, `any_R2_le_0=false`, `any_Rphi_le_0=false`; negative examples stored.
- **Pod S w2:** independent 25 types, 593,775 combos, 4,228 hitting multisets, **7 GL2 orbits**; lead pair eval matches `Eadj=2.012287188989`, `Cfull=.326405868418`, `Rfull=−.065347`; Cfull/Rfull values `0.345564/.162502`, `0.335985/.048171`, `0.326406/−.065347`; `n_Rfull_negative=1`; no R_J computed there. Scan finite nonexhaustive; no R2/Rφ negative found; R_J negative exists; no proof/Θ.

### E27-04 — n9 limited scan positive
- Pod S w4: n9 `K6lead+K3`: A_size39, Cfull `.191876770192`, E `2.776535152101`, target `1.634997724655`, `Rfull=+.015904210271`, `RJ=+.186899977988`, `R2=+.271504684115`, `Rφ=+.481310713513`, H−L `.882103906111`, EC `[lead six...,.587847,1,1]`. `three_lines`: A_size27, Cfull `.203139006280`, E `2.292743889334`, target `1.350111141017`, `Rfull=+.243753633266`, `RJ=+.243753633266`, `R2=+.243753633266`, `Rφ=+.457471988861`, H−L `.882103906111`.
- Pod E w4 limited line/K6-product constructions: n9 line+K6 `Rfull=.01590421`; other lines `Rfull=.24375363`; corresponding minima R_J `.186899978/.243753633` all positive; **no n9 negative found; full 3D hitting-plane sweep not completed.** Valid finite positive; no proof/no n9 counterexample.

### S27-01 — Pod S audit / w1 fix
- Pod S w5 **pass=true, audit_complete=true**; discrepancy: lead target/brief `H(p)−L6≈4.4799` **INCORRECT**, correct `H=ln2401=7.783640596221`, `L6=6lnθ=7.195571325480`, `H−L6=.588069270741`; w1 correctly flags this. w1 current fixed EC `[.49414423597,.82658490313,.72829746697,.92479492465,1,1]`, `RJ=.105648766900`, `R2=.190253473026`, `Rφ=.328820050559` match independent; **earlier w1 erroneous EC `[.3264,.5483,.6728,.9248,1,1]` and RJ `1.010019`, R2 `1.217126`, Rφ `1.431508` were WRONG and fixed in current JSON** (w5 notes). K/P6 membership residual `6.51e−19`, energy θ^{−6}; R_full `−.065347<0` valid lower bound useless since H−L `+.588069`; kills only R_full. Pod S w4 n9 positive; w2 7 orbits/min Rfull lead; w3 theory; no Pod S root at cutoff; no P6 face counterexample to R2/Rφ/H−L. w5 pass true.

### S27-02 — docs/Q_H²
- Pod E `PHASE27_RESULTS.md` present honest: lead K exact verified Rfull `−.065347`; K\* refutes R_J positivity on P6 (`RJ=−.020398,R2=.030747,Rφ=.328195,H−L=.588069`); scan 647 planes 96 Rfull<0/min values; n9 limited positive; lead brief H−L `4.47989` typo corrected; R_J/R_full routes dead as positivity lower bounds at global u1 crystals; R2/Rφ still positive tested; no H−L/TRMI/Θ counterexample. Pod S `PHASE27_RESULTS` root absent at cutoff18:59:23; w1 fixed,w2 7 orbits,w3 theory,w4 n9,w5 pass true; workers honest. No Pod A/L/T; only E/S/V. No Q_H² updates; carried product225/`α(G²)∈[225,299]` open; θ′ no improvement; `α(C7⁴)=108` never upper; no Θ; corridor unchanged. No material overclaim in Pod E root; Pod S root pending; w1 earlier wrong values fixed; w5 pass true.

### Verdict table
| id | object | verdict |
|---|---|---|
| E27-01 | lead n6 crystal K | **VALID EXACT**: K hitting/P6/membership verified; Cfull `.3264058684`, Rfull `−.0653470008<0`, RJ `.1056487669`, R2 `.1902534730`, Rφ `.3288200506`, **H−L `.5880692707`** (lead 4.47989 INCORRECT corrected); Rfull route killed only |
| E27-02 | second hitting plane K\* | **VALID STRONG COUNTEREXAMPLE**: uniform K⊥∈P6 global u1 minimizer; independently verified **R_J `−.02039811996<0`**, R2 `+.0307471080`, Rφ `+.3281945785`, Rfull `+.0481711111`, H−L `+.5880692707`; REFUTES R_J positivity relaxation on P6, NOT H−L/TRMI/Θ |
| E27-03 | n6 scan 647 planes | **VALID FINITE SCAN**: 96 Rfull<0 (min lead `−.065347`), RJ<0 min `−.020398` K\*, R2 min `+.0219554`, Rφ min `+.296847` positive; Pod S 7 GL2 orbits Rfull agree; nonexhaustive |
| E27-04 | n9 limited scan | **VALID LIMITED POSITIVE**: K6+K3 and three_lines all Rfull `.0159/.2438`, RJ `.1869/.2438`, R2 `.2715/.2438`, Rφ `.4813/.4575` positive; full3D sweep incomplete; no n9 counterexample/no proof |
| S27-01 | Pod S audit / w1 fix | **VALID AUDIT**: w5 pass true discrepancy H−L lead typo corrected `.588069270741`; w1 earlier erroneous RJ1.010/R21.217/Rφ1.4315 fixed to `.105649/.190253/.328820`; Rfull `−.065347` valid useless; no P6 R2/Rφ/H−L counterexample |
| S27-02 | roots/docs/Q_H² carried | **VALID DOC AUDIT**: Pod E root honest (lead K, K\*, scan, n9, H−L corrected); Pod S root absent cutoff; w5 pass true; w1 fixed; no Q_H²/108/Θ overclaim |
| ALL27-01 | FINAL | **OPEN / NO COMPLETE PROOF OF Θ(C7); lead n6 crystal exact Rfull `−.065347<0`, H−L `+.588069`; SECOND K\* refutes R_J positivity on P6 with RJ `−.020398`, R2 `+.030747`, Rφ `+.328195`, H−L `+.588069`; scan647 96 Rfull<0/minR2 `+.021955`/minRφ `+.296847`; n9 limited positive; R_J/R_full relaxations dead, R2/Rφ open; no H−L/Θ counterexample; no Θ bound** |

## 1. Independent receipts (`outputs/`)
| check | result | artifact |
|---|---|---|
| lead K crystal | K49 hitting, K∩D6 only0, Kperp2401, m=θ^{−6}; Ea `2.012287188989356`, target `1.184960677649118`, Cfull `.326405868418334`, Rfull `−.065347000818146`, RJ `.105648766899412`, R2 `.190253473026167`, Rφ `.328820050559285`, H−L `.5880692707409052`; matches lead/Pod E to1e−13 | `audit_n6_hitting.out` |
| second K\* crystal | K49 hitting, Kperp2401, m θ^{−6}; Ea `1.7703915576058786`, target `1.0425173858302763`, Cfull `.33598508935985066`, Rfull `.04817111107854677`, **RJ `−.020398119959694316`**, R2 `.03074710797495106`, Rφ `.32819457847276823`, H−L `.5880692707409052`; matches Pod E w2 to1e−14 | `audit_n6_hitting_second.out` |

## 2. Audit conclusions
1. **Lead n6 K crystal exact verified; R_full<0 is real but H−L=+.588069 positive; lead brief H−L 4.47989 wrong/corrected. R_full positivity route dead.**
2. **Second K\* is exact global u1 minimizer with R_J=−.020398<0; R_J positivity route dead on P6 face. R_J≤R2 preserved; R2=+.030747, Rφ=+.328195, H−L=+.588069 positive; no H−L/TRMI/Θ counterexample.**
3. **Scan 647 hitting planes: 96 Rfull<0, R_J negative exists min −.020398, R2 min +.0219554, Rφ min +.296847 positive; n9 limited families positive; no R2/Rφ≤0 found; no all-n proof/Θ.**
4. **Pod E root honest; Pod S root absent cutoff; Pod S w5 pass true with H−L typo discrepancy; w1 earlier wrong EC/RJ/R2/Rφ corrected; no Pod A/L/T; no Q_H² updates; `α(C7⁴)=108` never upper; corridor/H3 unchanged.**

## 3. Coverage
Polled phase27 dirs 18:57–19:01 EST. Pod E brief/w1–w5/root; Pod S lead/w1–w5; only E/S/V. Anything later not audited.
