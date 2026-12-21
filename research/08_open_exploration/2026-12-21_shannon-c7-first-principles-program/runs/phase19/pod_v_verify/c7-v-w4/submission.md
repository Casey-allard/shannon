# c7-v-w4 — Phase-19 audit: Bellman V=1 refuted pointwise, canonical super-solution equivalence, tangent cubic C0/SOS status

**Auditor:** `c7-pod-v/c7-v-w4` · tree `tree-6be26c8968d658d3` · shared task `task-128`
**Window:** 2026-12-21 18:03–18:07 EST. Write scope: `runs/phase19/pod_v_verify/c7-v-w4/` only.
Companion: [`submission.json`](submission.json) — 7 candidates (`E19-01..03`, `S19-01..03`, `ALL19-01`).

## 0. FINAL ANSWER
**No complete proof of Θ(C7) exists in the audited phase-19 material.** Naive Bellman contraction with `V=1` is **refuted pointwise** (positive-probability prefixes ratio up to `1.640224`), but that is not a counterexample to averaged `R_rep`/`R_full` or TRMI/Θ. The canonical scaled potential gives an exact eigenvalue-1 relation and arbitrary Bellman LP super-solutions are **equivalent to the target**, not an independent shortcut. Pod S’s tangent cubic is valid but **no single C0 covers the known n6 points and no SOS/moment certificate exists**. Corridor unchanged `3.2588407547461085<Θ(C7)≤3.3176672073940954`; `α(C7⁴)=108` never upper. Pods E/S/V only; no Pod A/L/T; E/S roots absent cutoff.

### Bellman contraction — Pod E
- **E19-01 V=1 contraction REFUTED pointwise:** operators A `C_{i+1}C_{i+2}C_{i+3}` (tower→`E[Z]=R_rep`), B `q_{i+1}(Y)…q_{i+3}(Y)` (tower→`C_full=R_full`). Target `ρ³=exp(−3Λln1/s−3c)`, `c=.02708374`. p1: `ρ³=.609672895`, root `M_A=M_B=.709737283` ratio `1.164128`. At p1³/p1^k intermediate prefix with future all `5`: `C_j=1`, `M=1`; positive probability triple `x2=x3=x4=5` prob `.027384`; `ratio to ρ³=1.640223828` (max overall; count>1=7, prob .1591). V1 fails p1³, p1⊗p2, p2, p*, S20, S62, S65 (C expectation/path), K-path additionally H/Hdef/H×H (max H `.74525/.58785=1.26776`). **Only V1 pointwise; root averages `R_rep/R_full` positive; no R_full≤0, no entropy/Θ counterexample.**
- **E19-02 canonical potential equivalence:** `W_A(π)=E[∏_{j>i}C_j|π]` satisfies `T_A W_A=W_A` (eigenvalue1); `W_B(π)=E[∏_{j>i}q_j(Y_j)|π]` satisfies `T_B W_B=W_B`. Scaled `V=W/ρ^{n−i}` satisfies `T V=ρ³V` exactly. Root `V(root)=W(root)/ρ^n`; `W_A(root)=E[Z]`, `W_B(root)=C_full`; target is root `≤1`. Any positive super-solution `T V≤ρ³V`, terminal `V≥1`, iterated gives product `≤V(root)ρ^n`; root≤1 is exactly target. **Bellman LP with arbitrary V is not an independent shortcut; existence open.** A vs B roots coincide n=3 special points but differ p2 (`E Z=.6174995`, `C_full=.6129735`), p1⊗p2, S62/S65/p*/S20; do not conflate. H×H ratio1 saturation.
- **E19-03 finite numerics:** w2 11 points max ratio overall `1.640223813`, fail lists; no R_full≤0/negative accumulated path. w4 13 rows: H ratio1; p1³ max1 ratio1.640224; p1⊗p2 max.868401 ratio1.358701; uniform ratio.131395; S62/S65/p* max1 ratios1.403641/1.418697/1.322986; Hdef .918173; p1⁴/p1⁶ ratio1.640224; p2² max.868401 ratio1.327009; S20² max.954215 ratio1.302272; H×H all ratio1. Pointwise failures widespread; averages positive; no normalized super-solution proven; no counterexample to R bounds.

### Tangent cubic — Pod S
- **S19-01 VALID reduction/conditional:** `ln C≤ln C0+C/C0−1` ⇒ `R_full≥L_C0:=1−lnC0−C_full/C0−T`, equality at `C0=C_full`. Correct scaled polynomial **`Q_correct=m²(1−lnC0)−(1/C0)Σp_xp_y²W²−m ln(1/u1)Σp_xp_yW a`**; `m²T=m ln(1/u1)Σ…`. Assigned formula (`m²/C0` and missing `m` on target) was mis-normalized (w4/w1); w2 README text still stale while its numerical tangent uses normalized `L`. `Q` cubic in p, nonconvex. H interval `[.4029088457,.9055896380]`; H,uniform,p1³,H×H,p_outer intersection `[.4029088457,.4058243663]`; five-point maximin `C0*=.4048817487`, min `L=.0022247375>0` (finite only). **No universal C0:** n6 uniform6 `C=.00228768` and p_outer `C=.01753829` intervals disjoint from H; `Q` at C_H/Cstar negative (−.331/−.438 etc) while R_full positive (2.11/2.185). Fixed-C0 tangent approach cannot prove all P_n; no SOS/moment SDP certificate (w2 explicitly none; no PSD/rational dual; dense degree-4 SOS 59,340 monomials). No proof/no counterexample to R_full.
- **S19-02 finite Q scans:** at C0_H, 15 random P3 vertices all `Q>0` min `.332495`; 60 mixtures all `Q>0` min `.369073`; coset lines min endpoints H `.0812512`, max t=.5 `.4272`, no dip below H; P3 SLSQP min H positive; at C0* min sample `.002224761>0`; 30 random vertices min `.319363`; no P3 `Q<0`/Rfull≤0. n6 negative Q only at wrong fixed C0, not R_full negative.
- **S19-03 docs:** Pod E/S `PHASE19_RESULTS` roots absent at cutoff18:05:52; worker outputs present; w2 no SOS claims; w4/w1 normalization correction; w3 finite intervals; Pod E w3 A/B distinction and canonical equivalence correct; no Pod A/L/T; no Q_H² updates; carried product225/`α(G²)∈[225,299]` open; `α(C7⁴)=108` never upper; no Θ.

### Verdict table
| id | object | verdict |
|---|---|---|
| E19-01 | V=1 Bellman contraction | **REFUTED pointwise** (max ratio1.640224); not average/TRMI/Θ counterexample |
| E19-02 | canonical potential/super-solution equivalence | **VALID theorem/obstruction**: scaled V=ρ³ eigen; Bellman LP equivalent to target, not shortcut; open |
| E19-03 | Bellman finite prefix numerics | **VALID FINITE**: V1 fails many prefixes; averages positive; H/H×H saturation; no proof/counterexample |
| S19-01 | tangent cubic L_C0/Q normalization/C0 | **VALID CONDITIONAL REDUCTION**, finite five-point positive; no universal C0 at n6; **NO SOS/global proof** |
| S19-02 | finite Q_C0 scans | **VALID FINITE NEGATIVE for Rfull**: no Q<0 P3 at tested C0; no R_full≤0; not proof |
| S19-03 | roots/docs/normalization/Bellman A-vs-B | **VALID DOC AUDIT**: no SOS proof claimed; normalization error flagged; roots absent; no material overclaim; no Q_H²/Θ |
| ALL19-01 | FINAL | **OPEN / NO COMPLETE PROOF OF Θ(C7); V1 Bellman refuted pointwise; canonical super-solution equivalent/open; tangent finite/no SOS; no Θ bound** |

## 1. Receipts
Read Pod E w2 Bellman summary, w3 multipliers/theory, w4 prefix log/JSON, w1 prefix; Pod S w1/w2/w3/w4/w5 outputs/READMEs. Key values: max V1 ratio `.1.640223828` p1; `ρ³=.609672895`; H×H ratio1; H tangent interval `[.4029088457,.9055896380]`; five-point intersection `[.4029088457,.4058243663]`; `C0*=.4048817487`, min L `.0022247375`; n6 uniform6 `C=.00228768`, p_outer `.01753829`; w2 no SOS certificate. No new script; raw outputs audited. No roots at cutoff; no other pods.

## 2. Audit conclusions
1. **V=1 Bellman contraction false pointwise; canonical scaled potential exact eigenvalue1; arbitrary super-solution with root≤1 equivalent to target; no uniform proof/no counterexample.** A (E Z) vs B (C_full) distinct roots must not be conflated.
2. **Tangent cubic valid conditional; single C0 finite positive only; no universal C0 across known n6; no SOS/moment certificate; finite P3 scans no negative/R_full≤0.**
3. **No Q_H² updates; no Pod A/L/T; pod E/S roots absent cutoff; no material overclaim; no Θ proof; corridor/H3 unchanged; α(C7⁴)=108 never upper.**

## 3. Coverage
Polled phase19 dirs 18:03–18:07 EST. Pod E brief/w1–w5; Pod S w1–w5; only E/S/V. Anything later not audited.
