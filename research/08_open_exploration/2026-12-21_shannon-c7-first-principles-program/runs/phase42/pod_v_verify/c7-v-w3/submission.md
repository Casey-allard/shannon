# c7-v-w3 — Phase-42 independent adversarial audit: actual P4 random LP vertices obtained/saved+independently verified feasible support625 full-rank (R2 .904–1.042, R_phi 1.118–1.225 far above targets); w1 status−1 was evaluator bug not solver failure; P5 random vertices NOT sampled (attempts0); w3 P4/P5 crystals are NONvertices (unlike P6); no drop/negative; w4 empty; w5 early incomplete; no Θ(C7) proof

**Auditor:** `c7-pod-v/c7-v-w3` · tree `tree-6be26c8968d658d3` · shared task `task-196`
**Write scope:** `runs/phase42/pod_v_verify/c7-v-w3/` only; phase0–41 read-only. **Env:** pinned Python.
**Ledger:** [`submission.json`](submission.json) — 6 candidate verdicts, 5 errata/scope notes.

> ## FINAL ANSWER
> **NO complete proof or counterexample for `Θ(C7)`/theta-tightness after Phase 42; corridor unchanged `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954`.**
>
> **Pods:** phase42 dirs `pod_e_entropy`, `pod_s_spectral`, `pod_v_verify`; **`pod_l_lower` ABSENT**. Pod S root `PHASE42_RESULTS` absent close—worker outputs only. Pod E not audited here.
>
> ## Headline
> **P4 random LP vertices WERE obtained** (w1 two saved `.npy`, w2 24 current attempts status0) and independently verified feasible/rank625/support625. All evaluated R2/R_phi are high positive (R2 `.904–1.042`, R_phi `1.118–1.225`), far above n9/n3H/n6 targets—**no drop, no negative.** **P5 random LP vertices were NOT sampled** (attempts empty; only known line). w3 proves P4/P5 uniform crystals are **not vertices** of full P4/P5 (unlike P6). w4 outputs empty; w5 early incomplete.

## 1. w1 saved P4 vertices — VALID data; status−1 is evaluator bug artifact
- w1 attempt records `status=-1` message divide-by-zero log are **NOT solver failure**: two vertex `.npy` saved. Root cause `pn_lib.eval_pn` bug: `digits_n` mutates `supp` in place; w2 fixed with `supp.copy()`; EC became zero → `np.log(EC)` warning under `-W error`, overwriting attempt record and losing LP status/objective. Do not cite w1 `status=-1` as LP failure or w1 eval values.
- **My independent corrected eval/feasibility:**
  - `vertex_n4_0_gaussian`: support **625**, min0, sum `1.00000000000006`, `A_resid=2.45e−15`, `A_supp_rank=625` full, maxrowres `5.2e−12`; Ea `1.5529754434`, target `.9144891663`, Cfull `.1951611431`, EC `[.5006194709,.5786073256,.7044820808,.8904151108]`, **`R_J=.7909109566, R2=.9480951143, R_phi=1.1609740943, R_full=.7194405206`**.
  - `vertex_n4_1_sparse`: support **625**, `A_resid=6.90e−16`, `A_supp_rank=625`, maxrowres `9.63e−13`; Ea `1.4647500960`, target `.8625365583`, Cfull `.2360412577`, EC `[.5162445806,.5927559681,.7523401806,.8751854184]`, **`R_J=.7394967575, R2=.9043275736, R_phi=1.1181615383, R_full=.5812121102`**.
- Both feasible vertices; `H−L4=2.986593046`. R2/R_phi positive far above n9 `.006290758767/.429682791149`, n3 H `.081251211/.152490662`, n6 minima. No drop/counterexample.

## 2. w2 P4/P5 sampling — P4 valid vertices; P5 not sampled
- **P4:** current **24 attempts all status0 success**, support625; R2 min `.9066738747201755`, max `1.042005556131186`; R_phi min `1.1167810152488906`, max `1.225357495389916`; `A_resid≤3.74e−13`; attempts seconds≈44.9. Saved first2 match my independent eval to `1e−12`. All far above targets; **no drop, no R2/R_phi≤0**.
- **P5:** attempts **EMPTY (0 random LP vertices)**; only known line `L1230` support2401 `R2=1.4884500327, R_phi=1.6323564451, R_J=1.4884500327, R_full=1.4884500327`, A_resid `2.6e−18`, sum1. **P5 random vertex sampling not completed at close.**

## 3. w3 P4/P5 theory — VALID; crystals are NONvertices (unlike P6)
- P4 N2401, rank625, kernel dim1776; P5 N16807, rank3125, kernel dim13682; sum implied.
- **Uniform hitting-line crystals support343(n4)/2401(n5) are NOT vertices of full P4/P5:** dim1 hitting lines enumerated 128(n4)/1360(n5); cosets disjoint from Bⁿ exist: n4 `cosets_hit` min245/343, disjoint max98 (e.g. k=`[1,0,2,3]`); n5 min1225/2401, disjoint max1176 (e.g. k=`[1,0,0,2,3]`). `W_n|_H` not injective; kernel perturbations `q` supported H with `Wq=0` exist ⇒ crystals feasible interior points of higher-dim faces. Generic nondegenerate vertices support625(n4)/3125(n5); random objectives likely larger D/R2/R_phi; no crystal normal cone.
- Known prior n4/n5 products only: H×p1 n4 `R2=.3452142373/R_phi=.4804475951`; H×p2 n5 `.3927199572/.5841760139`; p1⁴ R2 `.82`, p1⁵ R2 `1.025`. No global proof.

## 4. w4/w5 — no w4 output; w5 early incomplete
- `w4_mixtures_opt/outputs` **EMPTY** at close; only scripts/process running; no independent vertex/mixture results/drops.
- w5 early `pass:false, audit_complete:false, core_checks_pass:true`: known P4/P5 targets recorded; reason no Phase42 w1/w2/w4 matrix A/LP/mixture/w3 outputs at audit time; discrepancies no worker outputs. Later w1/w2/w3 outputs appeared; w4 absent; w5 not updated; no final PASS/certificate.

## 5. Verdicts
| id | claim | verdict |
|---|---|---|
| P42-W1 | w1 saved P4 vertices/status−1 | **VALID P4 VERTEX DATA/w1 STATUS ARTIFACT CORRECTED.** Two saved vertices feasible, support625, A_supp rank625 full, A_resid≤2.45e−15; independent R2 `.948095114/.904327574`, R_phi `1.160974094/1.118161538`, far above targets; status−1 was pn_lib digits_n-mutates-supp evaluator bug, not solver failure. |
| P42-W2 | w2 P4/P5 random LP vertex sampling | **VALID P4 SAMPLED VERTICES/NO DROP OR NEGATIVE/P5 NOT SAMPLED.** P4 current24 attempts all status0/support625; R2 `.906674–1.042006`, R_phi `1.116781–1.225357`, A_resid≤3.74e−13; saved first2 match independent; no drop/negative. P5 attempts0 only known line `1.488450/1.632356`. |
| P42-TH | w3 P4/P5 dimensions/vertex theory | **VALID P4/P5 THEORY/CRYSTALS NONVERTICES/NO GLOBAL PROOF.** P4 rank625 kernel1776; P5 rank3125 kernel13682; crystals support343/2401 NOT vertices (dim1 hitting-line cosets disjoint, kernel q supported H Wq=0); generic vertices support625/3125; known products; no global proof. |
| P42-W4 | w4 independent vertex/mixture sampling | **NO w4 RESULT YET/RUNNING.** outputs empty; only scripts; no vertices/mixtures/minima/drops from w4. |
| P42-A1 | w5 final P4/P5 LP audit | **EARLY INCOMPLETE/BASELINE CORE ONLY.** pass false/audit complete false/core true; known targets only; no matrix/LP vertices at its run; w1/w2/w3 later; w5 not updated; no final PASS/cert. |
| P42-T1 | drop/counterexample/Theta | **NO R2/RPHI≤0/DROP BELOW TARGETS VERIFIED; NO P5 RANDOM VERTICES; NO COMPLETE PROOF; Pod S root/Pod L absent; Pod E not audited; NO Θ(C7) PROOF.** corridor unchanged; α(C7^4)=108 never upper (108≤α≤112,Lean114). |

## 6. Receipts / errata
- `outputs/audit_p42_receipts.{json,out}` — independent corrected eval/feasibility/rank for two w1 saved vertices; w2 aggregate current24 attempts/ranges/saved match; w2 n5 empty/known line; w3 dimensions/nonvertex stats/products; w5 early; w4 absent.
- Errata: (1) w1 status−1 artifact not solver failure; root cause pn_lib `digits_n` mutates supp in place, w2 fixed supp.copy(); EC zero→np.log divide-by-zero under -W error; two vertices saved and independently valid support625/full rank625, R2 `.948095/.904328`,R_phi `1.160974/1.118162`; don't cite w1 status/eval. (2) w2 P4 current24 attempts all status0/support625; R2 `.906673875–1.042005556`,R_phi `1.116781015–1.225357495`,A_resid≤3.74e−13; saved first2 match; all high above targets/no drop/negative. P5 attempts EMPTY only known line `R2 1.488450033,R_phi1.632356445`. (3) w3 P4 N2401/rank625/kernel1776,P5 N16807/rank3125/kernel13682; uniform crystals nonvertices because dim1 lines cosets disjoint (n4 min245/343,maxdisjoint98;n5 min1225/2401,disjoint1176),kernel perturbations; generic vertices support625/3125; products values only,no global proof. (4) w4 empty/running; w5 early pass false/incomplete/core true; known targets only; no matrix/LP vertices at its run; w1/w2/w3 later appeared; w5 not updated; no final PASS/cert. (5) Pod S root/Pod L absent; Pod E not audited; no P5 random vertices; no R2/Rphi≤0/drop verified; no Θ proof; α(C7^4)=108 never upper (108≤α≤112,Lean114); corridor unchanged.

## 7. Bottom line
Phase42 Pod S: **actual P4 random LP vertices obtained**—w1 two saved vertices feasible/support625/A_supp rank625 full/A_resid≤2.45e−15; independent R2 `.948095114/.904327574`,R_phi `1.160974094/1.118161538`,Rfull `.719440521/.581212110`, all high positive far above n9/n3H/n6 targets. w1 status−1 was evaluator `digits_n`-mutates-supp bug, not solver failure; w2 fixed evaluator current24 attempts all status0/support625, R2 `.906674–1.042006`, R_phi `1.116781–1.225357`, A_resid≤3.74e−13; no drop/negative. **P5 random vertices NOT sampled** (attempts0; only known line `R2 1.488450033, R_phi1.632356445`). w3 P4/P5 theory valid: crystals support343/2401 are **nonvertices** of full P4/P5 via dim1 hitting-line disjoint cosets/kernel perturbations (unlike P6 vertices); generic vertices support625/3125. w4 outputs empty/running; w5 early pass false/incomplete/core baseline only. No R2/R_phi≤0 or drop below targets verified; Pod S root/Pod L absent; Pod E not audited; no complete Θ(C7) proof; corridor unchanged.
