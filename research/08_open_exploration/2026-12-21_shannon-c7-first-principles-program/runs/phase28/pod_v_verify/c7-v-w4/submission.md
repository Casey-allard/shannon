# c7-v-w4 — Phase-28 audit: n9 3D hitting-plane R2/Rφ all positive; new lowest R2 +.00629075877 independently verified; R_J/R_full negative again; no counterexample/no proof

**Auditor:** `c7-pod-v/c7-v-w4` · tree `tree-6be26c8968d658d3` · shared task `task-154`
**Window:** 2026-12-21 19:03–19:06 EST. Write scope: `runs/phase28/pod_v_verify/c7-v-w4/` only.
Companion: [`submission.json`](submission.json) — 6 candidates (`E28-01..02`, `S28-01..03`, `ALL28-01`).

## 0. FINAL ANSWER
**No complete proof or counterexample for Θ(C7) exists in the audited phase-28 material; no Q_H² updates.** For n9 3D hitting `K≤F7^9`, every sampled plane gives exact P9 u1 minimizer (`K` size343 all nonzero hit `{3,4}`, `K⊥` size `7^6=117649`, `W^{⊗9}p=θ^{−9}1`, `m=2.0535468662e−5`, actual `H−L=.882103906111`), and **R2/Rφ stay positive on all scans** — **no R2≤0 or Rφ≤0 counterexample**. **New lowest positive R2 `+.0062907587671`** (Pod S w4 shear search; independently verified), below Pod E root `.0168677` and n6 `.0219554`; n9 min Rφ among found `+.429682791` (>n6 `.296847`). **R_J is negative again (−.02082257 at the best-R2 shear)** and R_full is negative on many n9 crystals (min `−.077177145`); those positivity routes remain dead, **not H−L/TRMI/Θ**. Corridor unchanged `3.2588407547461085<Θ(C7)≤3.3176672073940954`; `α(C7⁴)=108` never upper. Only E/S/V; no A/L/T; Pod E root present, Pod S root absent cutoff; Pod S w5 pass=true.

### E28-01 — Pod E w2 n9 scan (5064 planes)
- 5064 distinct hitting 3D subspaces K≤F7^9: 64 direct-sum reps +5000 greedy random column covers padded9 rank3; sorted-column keys (not signed-perm orbit quotient). **`any_R2_le_0=false`, `any_Rphi_le_0=false`.**
- **Min R2 `+.01686774718`** at greedy_3113 columns `[(4,1,1),(2,4,4),(6,5,5),(3,4,4),(0,4,4),(2,5,5),(2,2,3),(1,1,4),(3,6,4)]`: Hcube39, wt counts `{0:1,3:2,4:4,5:6,6:4,7:10,8:10,9:2}`, Ea `2.801243956`, Λ `.311249328`, target `1.649547815`, **R_J `−.000315682<0`** at same plane, Rφ `.519132699`, Rfull `.003175785`.
- **Min Rφ `+.43268273728`** at greedy_430 columns `[(5,3,1),(6,5,4),(3,6,2),(5,0,3),(1,3,0),(1,4,4),(6,2,0),(3,0,1),(2,0,0)]`: Hcube41, R2 `.187077158`, R_J `.137854739`, Rfull `.001273647`.
- **R_full≤0 on 3604/5064**, min `−.07717714482` at greedy_1 columns `[(0,0,3),(0,0,5),(0,0,6),(5,6,2),(1,4,6),(3,5,5),(2,3,6),(2,5,4),(4,3,6)]` (R2 `.424640251`, R_J `.309302366`, Rφ `.680414990`). **R_J≤0 on 5 planes**, min `−.000315682` at min-R2 plane. R_J/R_full positivity dead as proof routes, not H−L/TRMI. No R2/Rφ≤0 found; scan nonexhaustive; no proof.

### E28-02 — D-trie verification / direct sums positive
- `D=K⊥∩{0,±1}^n`, `W_d=u^wt`, `Z=ΣW_d`, row weights `W/Z` independent x, `m=Z/|K⊥|=θ^{−n}`, trie prefix C_i, target `Σ(W/Z)wt ln1/u`; n9 `H−L=ln7^6−9lnθ=.882103906111`.
- w1 reproduces n6 K/K*, n3 line, n9 direct sums to 1e−12: `K6lead+L3` R2 `.271504684115`/Rφ `.481310713513`/Rfull `.015904210271`/D39; `K*+L3` R2 `.111998319064`/Rφ `.480685241426`/Rfull `.129422322167`/D33; `L3³` R2 `.243753633266`/Rφ `.457471988861`/Rfull `.243753633266`/D27; all positive; w4 12 extra greedy hitting planes R2 `.2326–.4104`, Rφ `.5771–.6986`, R_J mostly positive, Rfull negative several; no R2/Rφ negative. Valid DP/direct sums; no proof/counterexample.

### S28-01 — Pod S w4 NEW LOWEST positive R2, independently verified
- w4 n9 shear/local search 3125 candidates from 101 n6 candidates, 3000 local iters: **best R2 `+.0062907587671`** at K rows `[[4,5,0,2,5,1,1,0,0],[5,3,4,5,5,6,6,1,1],[0,0,0,0,0,0,1,2,3]]` (base_key `[4,5,0,2,5,1,5,3,4,5,5,6]`, phi `[[1,6],[0,1],[0,1]]`); record A_size39, Z `2.41597735261586`, Cfull `.191527553174288`, Rfull `+.003175784869`, **R_J `−.020822570100`**, **R2 `+.006290758767`**, Rφ `+.516431574789`; 3000 local iters no lower.
- **My independent `outputs/audit_n9_shear_bestR2.out`:** K size343, nonzero342, hitting true; D39, Z matches; `Nperp=117649`, `m=2.053546866200189e−5` matches θ^{−9}; Ea `2.8012439555457247`, target `1.64954781503681`, Cfull `.1915275531742884`, Rfull `.003175784868793219`, **R_J `−.020822570099732873`**, **R2 `+.006290758767101945`**, Rφ `+.5164315747890054`, H−L `.8821039061113556`; matches w4 to 1e−15.
- **best Rφ `.429682791`** at K rows `[[6,4,4,4,2,1,3,6,0],[6,6,1,4,2,2,0,3,4],[0,0,0,0,0,0,1,2,3]]` (R2 `.261451488`, R_J `.202629573`, Rfull `−.047144443`) — n9 Rφ min among found `.429682791>0`, > n6 `.296847`. `negative_metrics_count=1874` are R_J/R_full negatives; no R2/Rφ negative metrics. **No R2/Rφ≤0 anywhere; no proof/no Θ. R_J/R_full negative again at best-R2 shear.**

### S28-02 — Pod S w2 narrower shear family
- `K=K6+span{(u,L)}`, L=(1,2,3), all `7^4=2401` cosets for 8 K6 reps (7 n6 orbits + lead original) = **19208 shears**; every shear hitting (t≠0 third block tL hits `{3,4}` since L hitting; t=0 K6 hits); fixed order K6 rows first6, L last3.
- `no_R2_nonpositive=true`; min R2 `.243753633266` at orbit0/direct u0; min Rφ `.457471988858`; min R_J in family `.160265520`; no lower than n6. Caveats only L=(1,2,3)/fixed coordinate order; L choices/signs/coordinate perms not exhaustive. **This narrower third-row shear family does NOT contain w4 best R2 `.00629075877`** (w4 also shifts last3 entries of first two generators); w2 min `.24375` is not global n9 min. No R2/Rφ negative; no proof/Θ.

### S28-03 — docs/roots/Q_H²
- Pod E `PHASE28_RESULTS.md` present honest: 5064 n9 planes no R2/Rφ≤0; min R2 `.01686774718`, min Rφ `.43268273728`, R_J min `−.000315682` at min-R2, Rfull negative 3604/5064 min `−.077177145`; D-trie/direct sums positive; R_J/Rfull positivity dead not H−L/TRMI; no all-n proof. **Root min R2 `.0168677`/min Rφ `.4326827` is NOT current global n9 minimum:** Pod S w4 has best R2 `.0062907587671` independently verified, best Rφ `.429682791`; both positive so no-R2/Rφ-negative conclusion remains.
- Pod S `PHASE28_RESULTS` root **absent at cutoff19:05:28**; w1 direct-sum audit, w2 19208 shears, w3 structure, w4 shear/local search present; **w5 updated pass=true, audit_complete=true, discrepancies[]** (earlier pass=false stale pending outputs). No Pod A/L/T; only E/S/V. No Q_H² updates; carried product225/`α(G²)∈[225,299]` open; θ′ no improvement; `α(C7⁴)=108` never upper; no Θ; corridor unchanged. No material overclaim in Pod E root except not-yet-cross-updated min R2/Rφ superseded by w4; root honest no R2/Rφ negative.

### Verdict table
| id | object | verdict |
|---|---|---|
| E28-01 | Pod E 5064 n9 planes | **VALID FINITE NEGATIVE for R2/Rφ**: no R2≤0/no Rφ≤0; min R2 `+.01686774718`, min Rφ `+.43268273728`; R_J negative min `−.000315682` at min-R2; Rfull negative3604/5064 min `−.077177145`; no Θ |
| E28-02 | D-trie/direct sums | **VALID VERIFIED DP + POSITIVE DIRECT SUMS**: K6+L3/K*+L3/L3³ R2 `.111998–.271505`, Rφ `.457472–.481311`, H−L `.8821039`; extra12 planes positive R2/Rφ; no proof/counterexample |
| S28-01 | Pod S w4 n9 shear/new lowest R2 | **VALID NEW LOWEST POSITIVE R2 `+.006290758767`** independently verified to 1e−15; R_J `−.02082257` negative at bestR2; Rfull `+.003175785`; Rφ `.516431575`; best Rφ `.429682791` positive; no R2/Rφ≤0; Pod E root min `.0168677` superseded; no proof |
| S28-02 | Pod S w2 narrower shears | **VALID NARROW FAMILY NEGATIVE**: 19208 shears all R2/Rφ positive min R2 `.2437536`/min Rφ `.457472`; not global (w4 `.00629075877` lower); no R2/Rφ≤0/no proof |
| S28-03 | roots/docs/Q_H² carried | **VALID DOC AUDIT**: Pod E root honest but min R2/Rφ outdated/superseded by Pod S w4 lower positive; Pod S root absent cutoff; w5 pass true discrepancies[]; no Q_H²/108/Θ overclaim |
| ALL28-01 | FINAL | **OPEN / NO COMPLETE PROOF OR COUNTEREXAMPLE FOR Θ(C7); n9 R2/Rφ all positive; min R2 `+.00629075877` at Pod S w4 shear (independent verify), min Rφ `+.429682791` n9 / `+.296847` n6; R_J `−.02082257` & R_full can be negative at global crystals (not H−L/TRMI); no R2/Rφ≤0; Pod E root min superseded; w5 pass true; no Θ bound** |

## 1. Independent receipt (`outputs/audit_n9_shear_bestR2.out`)
Pod S w4 best-R2 shear K: K343 hitting, D39, Z `2.4159773526158603`, Nperp117649, m `2.053546866200189e−5` = θ^{−9}; Ea `2.8012439555457247`, target `1.64954781503681`, Cfull `.1915275531742884`, Rfull `.003175784868793219`, **R_J `−.020822570099732873`**, **R2 `+.006290758767101945`**, Rφ `+.5164315747890054`, H−L `.8821039061113556`; matches w4 to 1e−15.

## 2. Audit conclusions
1. **n9 3D hitting crystals: R2/Rφ positive on all 5064 Pod E planes, 3125 Pod S w4 shear candidates, 19208 Pod S w2 narrow shears, direct sums and extra planes. No R2≤0/Rφ≤0 counterexample; no all-n proof.**
2. **New lowest R2 `+.006290758767` (Pod S w4) positive, independently verified; best n9 Rφ `.429682791` positive; n6 minima still `.0219554` (R2) and `.296847` (Rφ). Pod E root minima `.0168677/.4326827` outdated/superseded by w4 lower positive values.**
3. **R_J negative again at n9 best-R2 shear `−.02082257`; R_full negative on many n9 crystals min `−.077177145`; positivity of those relaxations dead at global crystals; H−L positive `.882103906`; R2/Rφ survive; no H−L/TRMI/Θ counterexample.**
4. **Pod E root present honest; Pod S root absent cutoff; Pod S w5 pass true discrepancies[]; w2 narrower family not global; no Pod A/L/T; no Q_H² updates; `α(C7⁴)=108` never upper; no Θ proof; corridor/H3 unchanged.**

## 3. Coverage
Polled phase28 dirs 19:03–19:06 EST. Pod E brief/w1–w5/root; Pod S lead/w1–w5; only E/S/V. Anything later not audited.
