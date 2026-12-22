# c7-v-w4 — Phase-30 audit: n15 5D hitting R2/Rφ all positive; best n15 R2 +.0370378667 K*⊕n9shear (independently additive), best Rφ +.7775326458; n9 all-perm strong search no lower R2/no negative

**Auditor:** `c7-pod-v/c7-v-w4` · tree `tree-6be26c8968d658d3` · shared task `task-160`
**Window:** 2026-12-21 19:21–19:24 EST. Write scope: `runs/phase30/pod_v_verify/c7-v-w4/` only.
Companion: [`submission.json`](submission.json) — 6 candidates (`E30-01..03`, `S30-01..02`, `ALL30-01`).

## 0. FINAL ANSWER
**No complete proof or counterexample for Θ(C7) exists in the audited phase-30 material; no Q_H² updates.** For n15 5D hitting `K≤F7^15`, sampled planes are exact P15 u1 minimizers (`K` size16807 all nonzero hit `{3,4}`, `K⊥` size `7^10=282,475,249`, `W^{⊗15}p=θ^{−15}1`, `m=Z/7^10`, actual `H−L=10ln7−15lnθ=1.47017317685226`), and **R2/Rφ stay positive on all scans — no R2≤0/Rφ≤0 counterexample**. **Best n15 R2 `+.037037866742` at direct K\*⊕n9shear** (independently verified additive), best n15 Rφ **`+.777532645768`** at `n12(K*+2lines)+line_sh26`; both **above n9 minima** R2 `.00629075877`/Rφ `.429682791` — no crossing. n9 local optimization (exact all 9! permutations, 13,909 strong-search evaluations) finds **no lower R2 than baseline `.006290758767`, 0 negative**; min Rφ remains `.429682791149` (permutation Rφ `.464045191372` positive, lower than baseline but not best); hillclimb `.4728403` not beat. **R_J negative at n15 K\*⊕n9shear `−.041220690059`** and R_full negative at some direct/shear crystals; those positivity routes remain dead, **not H−L/TRMI/Θ**. Corridor unchanged `3.2588407547461085<Θ(C7)≤3.3176672073940954`; `α(C7⁴)=108` never upper. Only E/S/V; no A/L/T; Pod E root present, Pod S root absent cutoff; Pod S w5 updated pass=true discrepancies[].

### E30-01 — n15 direct sums independently verified additive
- **My `outputs/audit_n15_direct.out`** (tensor additivity from independent n6 K\*/n9 shear receipts; matches Pod E w1/w2/w4 ≤1e−14):
  - **K\*⊕n9shear**: R2 `.037037866742053005`, R_J `−.04122069005942719`, Rφ `.8446261532617736`, Rfull `.05134689594733999`, Cfull `.06435040206813684`, Ea `4.5716355131516035`, target `2.692065200867086`, `H−L=1.4701731768522608`, D429.
  - **leadK⊕n9shear**: R2 `.19654423179326894`, R_J `.08482619679967912`, Rφ `.8452516253482903`, Rfull `−.06217121594935278`, D507.
  - **K\*⊕K\*⊕line** D363 R2 `.142745427039`, Rφ `.808879819899`, R_J `.040454971169`, Rfull `.177593433246`.
  - **K6⊕K6⊕line** D507 R2 `.461758157141`, Rφ `.810130764072`, R_J `.292548744887`, Rfull `−.049442790548`.
- `H−L=10ln7−15lnθ=1.47017317685226`. w1 meet-in-middle 7+8 split (`3^7=2187`,`3^8=6561`) D-filter 0.012–0.014s verified n15 direct sums; w5 PTC PASS3/3. All R2/Rφ positive; **R_J negative at K\*⊕n9shear `−.0412207`**, Rfull negative at leadK⊕n9shear/K6⊕K6⊕line; kills only those relaxation positivity, not H−L/TRMI/Θ.

### E30-02 — Pod E n15 search negative for R2/Rφ
- **w2 268 n15 hitting 5D K** (8 direct-sum bases lead/K*×n9shear both orders, lead/K*×lead/K*×line3; +160 random triangular shears n9shear⊕K6/K*; +100 random shears K6⊕K6⊕line; D363–507): `any_R2_le0=false`, `any_Rphi_le0=false`; **min R2 `+.037037866742053`** at direct K\*⊕n9shear (D429, Rφ `.844626153262`, R_J `−.041220690059`, Rfull `.051346895947`); min Rφ in w2 `+.808879819899` at direct K\*⊕K\*⊕line (R2 `.1427454270`).
- **w4 independent 311 shears evaluated/335 hits:** min R2 `+.03703786674205345` at K\*+n9best (D429, Rφ `.844626153262`, Rfull `.051346895947`), consistent w2; **overall n15 min Rφ `+.7775326457677765` at n12(K\*+2lines)+line_sh26** (D363, R2 `.283953109013`, Rfull `.177593433246`, Ea `4.30503107832`, target `2.535071818666`, Cfull `.066359705478`); `negative_R2=[]`, `negative_Rphi=[]`; w3 5D theory. **n15 best R2 `.03703787` > n9 `.00629075877`; n15 best Rφ `.777532646` > n9 `.429682791`; no crossing.** Nonexhaustive; no proof/Θ; R_J/Rfull negative n15 values are relaxation failures not H−L positive `1.470173`.

### E30-03 — Pod S n9 local optimization negative
- **w1 exact all 9! permutation DP (512-subset DP)** on baseline K rows `[[4,5,0,2,5,1,1,0,0],[5,3,4,5,5,6,6,1,1],[0,0,0,0,0,0,1,2,3]]`: **min R2 `.006290758767102833` unchanged at identity order**; min Rφ `.4640451913723722` at perm `[6,1,0,2,3,4,5,7,8]` (lower than baseline `.516431574789006` but positive); min R_J `−.020822570099733095` at perm `[0,1,2,3,4,6,7,8,5]`; max R_J `.437852308674024` at perm `[3,5,6,0,2,1,4,7,8]`; random5000 orders minR2 `.006290758767`, minRφ `.464045191372`; **sign flips512 invariant maxdiff0**; Rfull `.003175784868794` order-invariant; baseline hit all342, D39, Z, Ea `2.8012439555`, target `1.6495478150`.
- **w4 strong search 13,909 n9 evaluated planes** (6000 perm baseline,2400 shears60 n6 bases,hillclimb,4000 SA mutations): best R2 remains `.006290758767102833`, **0 lower,0 negative**; best Rφ `.4296827911491303` same Phase28 candidate (base v1 `(6,4,4,4,2,1)`,v2 `(6,6,1,4,2,2)`,A41,R2 `.261451487651`,R_J `.202629573138`,Rfull `−.047144442521`), not lower; perm baseline `.464045`; n6 thresholds R2 `.021955432225`,Rφ `.296847404341`. **w2 row edits Rφ hillclimb best `.47284029743645073`, R2 `.21319869023206017`, R_J `.126981557527`, Rfull `−.124882544109`, D43; not beat.** No R2≤0/Rφ≤0; no counterexample; nonexhaustive; baseline strong local min R2; no proof.

### S30-01/S30-02 — Pod S audit / docs / Q_H²
- **Pod S w5 updated pass=true, audit_complete=true, supersedes early audit, discrepancies[]:** baseline K9 rows hit all342, KcapD9=0, D39, Z `2.41597735261586`, Ea `2.8012439555457`, target `1.64954781503681`, Cfull `.191527553174288`, R_J `−.02082257009973`, R2 `.006290758767102833`, Rφ `.516431574789006`, Rfull `.003175784868794`, H−L `.882103906111357`; P9 uniform K⊥; n15 direct values verified; known n6/n9 validated; w3 near-min R2 analysis present; no R2/Rφ≤0/no certificate/counterexample.
- **Pod E `PHASE30_RESULTS.md/json` present honest:** no n15 R2/Rφ≤0; w2 268 planes min R2 `.037037866742` at K\*⊕n9shear, min Rφ w2 `.808879819899`; w4 311 shears min R2 same, overall min Rφ `.777532645768` at n12(K\*+2lines)+line_sh26; w1 meet-in-middle additive; w3 theory; w5 PTC PASS3/3; n15 best > n9 minima; R_J/Rfull negative allowed not H−L `1.470173`; no proof/Θ.
- **Pod S `PHASE30_RESULTS` root absent at cutoff19:22:45**; w1 perm exhaustive, w2 row edits, w3 near-min, w4 strong search, w5 updated pass true present; no Pod A/L/T; only E/S/V. No Q_H² updates; carried product225/`α(G²)∈[225,299]` open; θ′ no improvement; `α(C7⁴)=108` never upper; no Θ; corridor unchanged. Pod E root honest; Pod S root pending; w5 pass true. No material overclaim.

### Verdict table
| id | object | verdict |
|---|---|---|
| E30-01 | n15 direct sums | **VALID EXACT/ADDITIVE (independently verified)**: K\*⊕n9shear R2 `.037037866742`, Rφ `.844626153262`, R_J `−.041220690059<0`, Rfull `.051346895947`, Cfull `.064350402`, Ea `4.571635513`, target `2.692065201`, H−L `1.470173176852`; leadK⊕n9shear R2 `.196544232`/Rφ `.845251625`/Rfull `−.062171216`; all R2/Rφ positive |
| E30-02 | Pod E n15 search | **VALID FINITE NEGATIVE for R2/Rφ**: 268 w2 planes no R2/Rφ≤0, min R2 `+.037037866742` at K\*⊕n9shear; w4 311 shears min R2 same, overall min Rφ `+.777532645768` at n12(K\*+2lines)+line_sh26; n15 best > n9 `.00629076/.4296828`; no proof |
| E30-03 | Pod S n9 local/permutation search | **VALID NEGATIVE/STRONG LOCAL MIN R2**: all9! perms min R2 `.006290758767` unchanged, min Rφ `.464045191372` positive; w4 13,909 evals 0 lower R2/0 negative, best Rφ `.429682791149` unchanged; w2 hillclimb `.4728403` not beat; no R2/Rφ≤0/no proof |
| S30-01 | Pod S audit/validation | **VALID AUDIT**: w5 updated pass true discrepancies[] supersedes early; baseline K9/P9 values validated; n15/n9 results consistent; near-min R2 theory present; no R2/Rφ≤0/no cert |
| S30-02 | roots/docs/Q_H² carried | **VALID DOC AUDIT**: Pod E root honest (n15 no R2/Rφ negative; minima>n9; direct sums verified; no proof); Pod S root absent cutoff; w5 pass true discrepancies[]; no Pod A/L/T; no Q_H²/108/Θ overclaim |
| ALL30-01 | FINAL | **OPEN / NO COMPLETE PROOF OR COUNTEREXAMPLE FOR Θ(C7); n15 5D hitting R2/Rφ all positive; best n15 R2 `+.037037866742` K\*⊕n9shear (verified additive), best n15 Rφ `+.777532645768`; n15 minima > n9 `.00629075877/.429682791`; n9 all9! perm/13,909 evals no lower R2/no negative; R_J `−.041220690059` at K\*⊕n9shear; Rfull negative some; H−L `+1.470173176852`; no R2/Rφ≤0; no Θ bound** |

## 1. Independent receipt (`outputs/audit_n15_direct.out`)
K\*⊕n9shear R2 `.037037866742053005`, R_J `−.04122069005942719`, Rφ `.8446261532617736`, Rfull `.05134689594733999`, Cfull `.06435040206813684`, Ea `4.5716355131516035`, target `2.692065200867086`, H−L `1.4701731768522608`; leadK⊕n9shear R2 `.19654423179326894`, Rφ `.8452516253482903`, Rfull `−.06217121594935278`; n15 expected H−L `1.47017317685226`; matches Pod E w1/w2/w4 ≤1e−14.

## 2. Audit conclusions
1. **n15 5D hitting crystals: R2/Rφ positive on all w2 268 planes, w4 311 shears, direct sums, theory samples; no R2≤0/Rφ≤0; best n15 R2 `.037037866742` at K\*⊕n9shear independently verified additive; best n15 Rφ `.777532645768` at n12(K\*+2lines)+line_sh26; both > n9 minima; no crossing; no proof.**
2. **n9 local optimization: all 9! permutations exact DP min R2 unchanged `.006290758767`, 0 lower; strong search 13,909 evals 0 lower R2/0 negative; best Rφ `.429682791149` unchanged positive; permutation Rφ `.464045191372`; hillclimb `.4728403`; baseline strong local min R2; no global proof.**
3. **R_J negative at n15 K\*⊕n9shear `−.041220690059`; R_full negative at leadK⊕n9shear/K6⊕K6⊕line; those positivity relaxations dead at global crystals; H−L positive `1.470173176852`; R2/Rφ survive; no H−L/TRMI/Θ counterexample.**
4. **Pod E root present honest; Pod S root absent cutoff; Pod S w5 updated pass true discrepancies[]; no Pod A/L/T; no Q_H² updates; `α(C7⁴)=108` never upper; no Θ proof; corridor/H3 unchanged.**

## 3. Coverage
Polled phase30 dirs 19:21–19:24 EST. Pod E brief/w1–w5/root; Pod S lead/w1–w5; only E/S/V. Anything later not audited.
