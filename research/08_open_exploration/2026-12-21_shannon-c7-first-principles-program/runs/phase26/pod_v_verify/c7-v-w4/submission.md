# c7-v-w4 — Phase-26 audit: universal arbitrary-p X-slice superadditivity REFUTED, arbitrary n2 R_J negative; equality partial/excluded from P_n; leaf iteration only nonnegativity

**Auditor:** `c7-pod-v/c7-v-w4` · tree `tree-6be26c8968d658d3` · shared task `task-148`
**Window:** 2026-12-21 18:47–18:51 EST. Write scope: `runs/phase26/pod_v_verify/c7-v-w4/` only.
Companion: [`submission.json`](submission.json) — 7 candidates (`E26-01..04`, `S26-01..02`, `ALL26-01`).

## 0. FINAL ANSWER
**No complete proof of Θ(C7) exists in the audited phase-26 material; no Q_H² updates.** Universal X-slice superadditivity **`R_J(p)≥Σ_a w_aR_J(p_a)` is REFUTED for arbitrary probability p** (explicit sparse n2 counterexample and many negative Δ at n2/n3/n4; Pod E and Pod S independently). **Arbitrary n2 `R_J` can be NEGATIVE** (off-face); n1 is empirically nonnegative, unproved. Equality families are partial (`p=δ_a⊗q`, independent-set crystals `R_J=Δ=0`); **no equality crystal lies in P_n** (rigorous support residual bounds), and known P_n/global points remain positive with positive surplus—**no face/global counterexample to true floors or Θ**. Even if universal superadditivity held, leaf iteration gives only nonnegativity, **not linear c n**; no quantitative amortized mixing potential proof. Corridor unchanged `3.2588407547461085<Θ(C7)≤3.3176672073940954`; `α(C7⁴)=108` never upper. Only E/S/V; no A/L/T; Pod E root present, Pod S root absent cutoff.

### E26-01 — universal superadditivity REFUTED (arbitrary p)
- **Explicit w3 sparse n2 counterexample** support6 indices `[15,30,35,36,40,41]`, weights `[.0030055245,.3862063932,.2562960553,.1029472189,.1041627264,.1473820817]`: parent `R_J=.23055152`; first-slice masses `[0,0,.00300552,0,.38620639,.61078808,0]`; slice `R_J` a2=0,a4=0,a5 `.50883799`; **weighted slice `.31079218`, Δ=−`.08024065`**.
- **w1 independently confirms exactly:** parent `.2305515243172555`, weighted `.3107921780460451`, Δ `−.08024065372878958`; parent EC `[.8944822938,.7139116443]`, target `.217954718151`. w1 random arbitrary n2 945/4686 Δ<0 min `−.1185452358`; n3 360/1250 Δ<0 min `−.0468426138`.
- **w2 4000 targeted n2:** 361/4000 Δ<0 min `−.1209107858175` support6 (`R_J=.2084798941`, weighted `.3293906799`); n3 45/740 Δ<0 min `−.0954187925`. w3 random 54/400 min `−.0512159`; sparse 45/300 min `−.08024065`. w4 n4 seed20261230: rand298 support16 `R_J=.0250664981`, weighted `.0352003974`, Δ `−.0101338993`; rand297 support14 Δ `−.0083028058`.
- p2 correct weighted slice `.120481872587` (w2 `.110084` wrong missing root row mass on nonstationary slices; root flags unused). **Face/global candidates tested still positive/inequality with surplus** (S62 u1 min `.05198555`; H `.081251`; p2 `.114215`; uniform `.703599`; H×H `.081251`; p1^k `.2049999`); **no face/global counterexample**. Refutes universal arbitrary-p slicing route, not R_J positivity on P_n/global/TRMI/Θ.

### E26-02 — arbitrary n2 R_J NEGATIVE (off-face)
- **w2 min `R_J=−.0074102721773411` support6**, EC `[.9432742311,1.0]`, Λ `.0558776386`, target `.0658085037`, weighted slice0, Δ `−.0074102722`; **83/4000 R_J<0**. w3 random min `−.00258948` (18/400 negative), saved example `R_J=−.00153230`, R2 `−.0013410`; w1 12 negative n2 min `−.0015726748`, n3 20 negative min `−.0087310656`; w4 rand303 n4 `R_J=−.0071725270`, weighted≈0, Δ `−.0071725270`; rand305 n4 `R_J=−.000480516`.
- n1 arbitrary min ~`−2.3e−16` (no real negative; `R_J≥0` likely/unproved; equality point masses/independent crystals). Arbitrary p off-face is not a global minimizer; consistent `R_J≤H−L` where H−L can be negative off face. **Does not refute positive bounds at global minimizers/P_n; no face/global counterexample.** Leaf iteration to n1 cannot prove even nonnegativity for arbitrary p.

### E26-03 — equality characterization partial
- `p=δ_a⊗q` (single first-coordinate slice) ⇒ `R_J(p)=R_J(q)`, Δ=0 by tensor additivity; point masses both0.
- Independent-set/crystal support S (`W_xy=0` distinct x,y∈S): `Wp|_S=p_S`, rows `K_x=δ_x` deterministic, `C_i=1,E=0,target=0,R_J=0`; slices independent support ⇒ slice `R_J=0`; arbitrary positive weights on S give Δ=0.
- n1 equality at point masses/independent crystals, random min~0; `R_J≥0` n1/equality iff E=0 independent support conjectured/evidence, **unproved**. No other equality family found/classified. **No equality crystal in P_n** (`Wp=m1>0` all states contradicts support-only); known P_n points strict surplus; face superadditivity empirical only.

### E26-04 — iteration/linear-gap obstruction
- Even if universal `R_J(p)≥Σw_aR_J(p_a)` held and n1 `R_J≥0`, recursion to point-mass leaves gives only `R_J(p)≥Σ_leaf mass·R_J(leaf)≥0`, **not c n**; need positive quantitative per-level mixing surplus/amortized drift.
- w4 face iteration: p1^m/uniform per-level surplus constant (`.2049999/.703599`) linear; H top-level surplus `.08125121` only (slices leaf0); H×H per H block `.081251`; p2 levels `{.114215,.120482,.114215}`, S20² `{.072373,.092199,.072373}` irregular positive; arbitrary n4 random negative level surplus (rand298 `−.0101339`). True conditional suffix laws are row-weighted Y-slices not X-slices (Phase25); face-only inequality unproved. **No linear-gap proof; no face/global counterexample.**

### S26-01 — Pod S independent violation/equality exclusion
- w1 own evaluator: **52/959 n2 negative Δ min `−.09094932236` support5; 38/494 n3 negative min `−.06873338256` support5**; independently verifies lead n2 Δ `−.04867655767`; known P_n values positive/surplus (H `.081251`, p2 `.124613`, uniform `.703599`); refutes arbitrary-p slicing induction not P_n positivity/TRMI.
- w3 **no equality crystal in P_n**; rigorous support residual lower bounds n2 `.0091480277`, n3 `.0029187369` (`1/α_n−T`); sampled max crystals inf residual `.060054`(n2), `.012872`(n3); single-slice equality distributions `R_J>0,D=0` residual≥`.0705`(n3)/`.2106`(n2) not near P_n; mixtures tradeoff D vs residual; no D→0 at residual0.
- w4 independent-set equality proof; arbitrary p negative example saved; w2 equality crystals/search. **w5 updated pass=true, audit_complete=true, discrepancies[]** (earlier pass false stale pending outputs). No face/global counterexample; no proof; no finite-only Θ.

### S26-02 — docs/Q_H²
- Pod E `PHASE26_RESULTS.md` present honest: universal arbitrary-p superadditivity false explicit w3 n2 Δ `−.08024065`; w2 361/4000 negative min `−.1209108`; arbitrary n2 `R_J` negative min `−.007410272`; equality partial; iteration only nonnegativity even if true; face p1^m/uniform linear surplus, H top-only; face/global still positive/surplus; no face counterexample; no proof. w1 random 945/4686 n2 negative; root flags w2 weighted p2 `.110084` wrong/unused; exact `.120482`.
- Pod S `PHASE26_RESULTS` root absent at cutoff18:50:02; workers w1–w5 present; w5 updated pass true/audit complete/discrepancies[]. No Pod A/L/T; only E/S/V. No Q_H² updates; carried product225/`α(G²)∈[225,299]` open; θ′ no improvement; `α(C7⁴)=108` never upper; no Θ; corridor unchanged. No material overclaim in Pod E root; Pod S root pending; w5 pass true.

### Verdict table
| id | object | verdict |
|---|---|---|
| E26-01 | universal X-slice superadditivity arbitrary p | **REFUTED**: explicit n2 support6 Δ `−.08024065` (w1 exact); w2 361/4000 negative min `−.1209108`; n2/n3/n4 counterexamples; face P_n still positive/surplus empirical; no global-face counterexample |
| E26-02 | arbitrary n2 R_J≥0/leaf nonnegativity | **REFUTED arbitrary p**: w2 min `R_J=−.007410272177` support6, 83/4000 negative; w3/w1/w4 negative examples; n1 empirical nonnegative unproved; off-face not global minimizer; no face counterexample |
| E26-03 | equality families/classification | **VALID PARTIAL**: p=δ_a⊗q, independent-set crystals `R_J=Δ=0`; no equality crystal in P_n; no complete classification/n1 RJ≥0 proof; known P_n strict surplus empirical |
| E26-04 | iteration/linear-gap | **VALID OBSTRUCTION**: leaf recursion only nonnegativity not cn; H top-only surplus; p1^m/uniform linear; arbitrary n4 negative; no amortized potential/face superadditivity proof; no face counterexample |
| S26-01 | Pod S independent violations/equality exclusion | **VALID**: 52/959 n2 negative min `−.0909493`; 38/494 n3 min `−.0687334`; rigorous support residual bounds `.009148/.0029187`; no equality crystal near P_n; w5 pass true; no face counterexample |
| S26-02 | roots/docs/Q_H² carried | **VALID DOC AUDIT**: Pod E root honest (w2 weighted p2 bug flagged); Pod S root absent cutoff; w5 pass true discrepancies[]; no material overclaim; no Q_H²/108/Θ |
| ALL26-01 | FINAL | **OPEN / NO COMPLETE PROOF OF Θ(C7); universal arbitrary-p superadditivity REFUTED; arbitrary n2 R_J NEGATIVE; equality partial/no P_n crystal; face P_n positive empirical but no face-only proof/amortized potential; leaf iteration only nonnegativity; no face/global counterexample; no Θ bound** |

## 1. Receipt
Read-only verification of Pod E/S outputs: w3 explicit n2 parent `R_J .23055152`, weighted `.31079218`, Δ `−.08024065`; w2 minΔ `−.1209107858` support6, minRJ `−.0074102721773` support6 (83/4000 negative); w1 n2 945/4686 negative min `−.1185452358`; Pod S w1 n2 52/959 min `−.09094932236`, n3 38/494 min `−.06873338256`; equality crystals excluded P_n residual lower bounds `.0091480277/.0029187369`; face P_n known positive surplus; w5 pass true. **No face/global counterexample/no proof.**

## 2. Audit conclusions
1. **Universal arbitrary-p X-slice superadditivity is false (explicit n2 support6 Δ `−.08024065`; w2 min `−.1209108`; n2/n3/n4 negative); arbitrary n2 R_J negative min `−.007410272`; n1 empirical nonnegative unproved; off-face p not global minimizer.**
2. **Equality partial: p=δ_a⊗q and independent-support crystals Δ=0; no equality crystal in P_n rigorous residual bounds; n1/face equality classification unproved; known P_n strict positive surplus empirical only.**
3. **Leaf iteration yields only nonnegativity even if universal true, not linear c n; H top-only surplus/H×H block/p2² irregular; no quantitative amortized mixing potential/face-only inequality proof; no face/global counterexample; true conditional laws Y-row-weighted.**
4. **Pod E root honest (w2 old weighted p2 `.110084` flagged wrong/unused); Pod S w5 pass true; Pod S root absent cutoff; no Pod A/L/T; no Q_H² updates; `α(C7⁴)=108` never upper; no Θ proof; corridor/H3 unchanged.**

## 3. Coverage
Polled phase26 dirs 18:47–18:51 EST. Pod E brief/w1–w5/root; Pod S lead/w1–w5; only E/S/V. Anything later not audited.
