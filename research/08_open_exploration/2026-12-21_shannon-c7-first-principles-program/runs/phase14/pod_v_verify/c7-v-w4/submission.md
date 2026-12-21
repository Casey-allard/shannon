# c7-v-w4 — Phase-14 independent audit: Pod E sequential row-entropy/scalar-collision wildcard; Pod S m=4 Q_H² code/upper claims

**Auditor:** `c7-pod-v/c7-v-w4` · tree `tree-6be26c8968d658d3` · shared task `task-114`
**Window:** 2026-12-21 17:24–17:30 EST. Write scope: `runs/phase14/pod_v_verify/c7-v-w4/` only.
Companion: [`submission.json`](submission.json) — 15 candidates (`E14-01..E14-08`, `S14-01..S14-06`, `ALL14-01`).

## 0. FINAL ANSWER

**No complete proof of Θ(C7) exists in the audited Pod E/Pod S phase-14 material; no certified counterexample to the sequential entropy wildcard; no Q_H² code larger than 225.** Corridor unchanged `3.2588407547461085<Θ(C7)≤3.3176672073940954`. `α(C7⁴)=108` was never used as an upper; authority only `108≤α≤112` (Lean114). Pod A/Pod L absent in phase14.

### Pod E — sequential full-row entropy / scalar collision bound (survives tests, UNPROVED)
- **E14-01 definitions/identity verified:** `q_i(y_i|x,y_{<i})` 7-symbol conditional row; `H(Y|X)=Σ_i E H(q_i)` and `H(p)−L_n=Σ_i E H(q_i)−nΛ_n ln(1/s)`; `C_i=Σq_i²`; `φ(C)=min` Shannon entropy of 7-symbol distribution with collision C; `R_phi=Σ_i Eφ(C_i)−nΛ_n ln(1/s)`. My independent reconstruction of `q`/conditional rows/φ at p1(n1), uniform(n1–3), H(n3,u1), H(n3,s=.6) matches w1/w4 to `≤5e-16`: p1 `EH=.4662363948,Ephi=.4658174298,Rphi=.3279569322`; uniform n1/2/3 Rphi `.7399328911/1.4798657822/2.2197986732`; **H u1 `EH=.7440716824,Ephi=.6025277100,Rphi=.1524906630`**; H s=.6 `Rphi=.1972984574`. Row-sum errors ≤`3.5e-18`.
- **E14-02 φ(C) properties/bounds:** two-valued minimizers, enumeration `m=1..7,k`; `φ(1/7)=ln7`, `φ(.2)=ln5`, `φ(.5)=ln2`, `φ(1)=0`; **`φ(C)≥−ln C≥1−C`**, `H(q_i)≥φ(C_i)`. Rényi-2 surrogate `R2=ΣE[−lnC_i]−nΛln(1/s)` positive tested, min `.081251` at H u1, `c2=.0270837`. **`1−C` bound fails at H:** `R1=−.037884` though true `Rphi=+.152491`; cannot prove wildcard via `1−C`.
- **E14-03 finite positivity/no counterexample:** 76 w2 points +21 w4 pilot + scaled points; **no `Rphi≤0`**; min `Rphi=.15249066` at H n3 u1, `c=Rphi/n=.05083022`; next Hdef `.19729846`, H×H `.30498132`, p1 `.32795693`, p2 `.43168535`, p1³ `.98387080`, p1⊗p2 `.75964228`, uniform n1/2/3 `.73993/1.47987/2.21980`; S62 `.40748063`, p* `.48309750`, S20 `.35922273`, S20² `.71844545`, BranchA `.32912720`, Kperp n4 `.94504581`. **Uniform proof `Rphi≥c n>0` remains OPEN.** If proved, gives `H−L≥c n` and `TRMI(c/lnθ)>0` ⇒ conditional `Θ<θ`; no unconditional Theta.
- **E14-04 product/tensor additivity exact:** `q_{p⊗r}=q_p⊗q_r`; conditional `C_i` sequence concatenates; **`Rphi(p⊗r)=Rphi(p)+Rphi(r)`**, R2 additive; verified p1^m Rphi=m·.32795693, H^m Rphi=m·.15249066>0 for all m tested; differences ~1e-15. Valid product property; not a general proof.
- **E14-05 per-coordinate obstruction:** q_i supported ≤3, `C_i≥1/3`; `−lnC_i≥g(p)=−ln(1−2p+2p²)`, but `g(p)<p ln(1/s)` for p>p* (.7629 at u1, .7899 at .6). At H u1 levels 2,3 are deterministic adjacent (`E_adj=.254749`, `E_H=0,C=1,Eφ=0`); entropy cost paid at level1 (`Eφ=.602528`). No pointwise per-coordinate proof; global cross-coordinate/prefix argument needed.
- **E14-06 S65 outlier correction:** correct exact KKT S65 has `m=.02876547253324`, `Rphi=.43965000` (Ephi `.70813756`, target `.26848756`, EH `.71163395`, gap `.44999536`); w4 output used wrong support/weights `m=.028770445614`, Rphi `.42944103`; root flags “do not cite w4 S65”. w4 min remains H u1, all-positive conclusion unaffected.
- **E14-07/08 root/docs/overall:** PHASE14_RESULTS present17:27; honest wildcard positive tested but **UNPROVED uniformly**; no Rphi≤0; explicit `1−C` failure, product additivity, per-coordinate obstruction, S65 correction, conditional Theta only, no unconditional Theta; no material overclaim.

### Pod S — m=4 Q_H²=(1,1,2,3) code claims
- **S14-01 baseline verified:** G 343 vertices, degree80, edges13720, symmetric loopless regular; α(G)=15 exact prior (witness15 conflict0); product A×A size225 all25200 pairs conflict0 (my `audit_m4square_codes.out`: `product_conflicts=0`); H² lift size `49·225=11025` in C7^8; targets m≥226→`49·226=11074`, m≥248→`49·248=12152` not reached.
- **S14-02 search no improvement (VALID FINITE NEGATIVE):** w2 row-fibre ILS ~110s; all225 single-removal greedy refills none>225; random destroy-repair k1–8 none; baseline maximal no single add; w3 sampled46 max independent sets G: private-neighbor max independent subset ≤1, single-row reduction gain≤0 for samples; full row15 maximal/dominating; **no construction >225**; search not exhaustive; **exact α(G²)∈[225,299] open**, no proof product optimal.
- **S14-03 upper bounds:** θ(G)=θ′(G)=17.307456172185 (w4 current corrected; θ′=θ); **θ(G²)=θ(G)²=299.548039152**, and **θ′(G²)=θ(G²)=299.548** via tensor `X_G⊗X_G` (X≥0 optimal for θ′, tensor feasible; θ′≤θ=θ²) ⇒ no Schrijver improvement; α(G²)≤floor299. Earlier buggy w4 draft (`θ′6797.59,S_size81`) removed/retracted; residual `S_size=81` vs degree80 flagged (81 includes zero coset), not used. Inertia43705/Hoffman20048 weak; α(C7^8) ceiling14677/49→299 same. Row-fibre clique LP/MILP (w1): 14,798 maximal cliques (max clique16), LP upper **321.5625**, MILP120s time-limit incumbent310, dual **320** (scalar counts, incumbent not realizable code), both above299 → no improvement. **`225≤α(G²)≤299` OPEN**.
- **S14-04 structural:** sampled46 max sets private-neighbor analysis; max independent in private rows≤1; single-row reduction gain≤0 for sampled sets; not exhaustive; no >225 construction.
- **S14-05/06 root/docs:** PHASE14_RESULTS present17:27 honest: no code≥226, product225 best, α(G²)∈[225,299] open, no proof product optimal, no finite-only Theta, corridor unchanged. w5 `pass true`, core checks true for baseline/α15/product/lift/θ (w5 ran before late w1/w2/w3 outputs; my audit verifies baseline/clique count). w4 corrected accepted, S_size typo flagged; no material overclaim. **No theta-tightness, no Θ(C7) bound.**

### Verdict table
| id | object | verdict |
|---|---|---|
| E14-01 | sequential identity/definitions | **VALID VERIFIED identity/pilot values**; no uniform proof |
| E14-02 | φ(C) enumeration/bounds | **VALID EXACT φ/bounds**; R2 positive tests; `1−C` bound fails at H |
| E14-03 | Rphi positivity tests | **VALID FINITE POSITIVE / no counterexample**; min Rphi .15249066, c .05083022; UNPROVED uniform |
| E14-04 | product/tensor additivity | **VALID EXACT ADDITIVITY** for tested products; no general proof |
| E14-05 | per-coordinate obstruction | **VALID STRUCTURAL OBSTRUCTION**; needs global cross-coordinate proof |
| E14-06 | S65 w4 outlier | **VALID CORRECTION**: correct Rphi .43965000; w4 .42944103 wrong support/weights |
| E14-07 | Pod E root/docs | **VALID DOC AUDIT**; honest unproved/conditional; S65 corrected; no overclaim |
| E14-08 | Pod E overall | **OPEN / HONEST NEGATIVE**: wildcard survives tests, unproved; no counterexample; no Theta |
| S14-01 | G α15/product225/lift11025 | **VALID EXACT FINITE BASELINE**; targets11074/12152 not reached |
| S14-02 | search >225 | **VALID FINITE SEARCH NEGATIVE**; exact α(G²) open; no product-optimal proof |
| S14-03 | θ,θ′,rowfibre upper bounds | **VALID NEGATIVE/OPEN**: θ′²=θ²=299.548, α≤299; rowfibre weak; exact α open |
| S14-04 | private-neighbor structural | **VALID SAMPLED NEGATIVE**; 46 samples, not exhaustive |
| S14-05 | Pod S root/docs | **VALID DOC AUDIT**; honest open/no code>225; w4 corrected/S_size typo; no overclaim |
| S14-06 | Pod S overall | **OPEN / HONEST NEGATIVE**: α(G²)∈[225,299]; no theta-tightness/Theta |
| ALL14-01 | FINAL | **OPEN / EXPLICIT NO COMPLETE PROOF OF Θ(C7); sequential wildcard unproved/no counterexample; Q_H² product225 best, α open; no Θ bound** |

## 1. Independent receipts (`outputs/`)
| check | result | artifact |
|---|---|---|
| Pod E sequential chain + φ at p1/uniform/H | PASS: independent q/φ matches w1/w4 ≤5e-16; p1 Rphi `.3279569322`; uniform n1/2/3 `.7399328911/1.4798657822/2.2197986732`; H u1 `EH=.7440716824,Eφ=.6025277100,Rphi=.1524906630`; H s=.6 `.1972984574`; row-sum errors ≤3.5e-18 | `outputs/audit_sequential_phi.out` |
| Pod S baseline G/α15/product225/lift/cliques | PASS: adjacency343 symmetric diag0 regular80 edges13720; witness15 conflicts0; product225 conflicts0; lift11025; targets11074/12152; cliques14798 | `outputs/audit_m4square_codes.out` |

## 2. Audit conclusions
1. **No Θ(C7) proof:** sequential wildcard survives finite tests with positive min Rphi `.15249066`/c `.05083022`, but uniform proof absent; no counterexample. Product additivity and per-coordinate obstruction correctly identified; R2 −lnC positive tests but unproved; 1−C bound unusable at H. S65 w4 outlier corrected.
2. **Pod S Q_H²:** product225 baseline exact/verified; no code>225 found; exact α(G²)∈[225,299] open; θ′ tensorization gives no improvement over299; rowfibre LP/MILP too weak; no theta-tightness/Theta. No `α(C7⁴)=108` used as upper.
3. **Pod S w5 partial late outputs**; my audit verifies baseline/product/lift/cliques; w2/w3 searches finite/labelled. Root honest; w4 bug corrected, S_size typo flagged.
4. **Corridor unchanged; H3/closure unchanged; no finite-only Theta; no unconditional Theta.**

## 3. Coverage
Polled phase14 dirs 17:24–17:30 EST. Pod E root PHASE14_RESULTS/BRIEF, w1–w5 outputs/READMEs; Pod S root PHASE14_RESULTS/BLOCKER/LEDGER/ROSTER/POD_REPORT, w1–w5 outputs/READMEs; phase14 pods only Pod E/S/V (no Pod A/L). Anything later not audited.
