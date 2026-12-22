# c7-v-w3 — Phase-35 independent adversarial audit: Pod S did support-type/finite-state theory, NO Grassmannian search or new R_phi values; size envelope numeric positive (.006288146333), type envelope exact but TAUTOLOGICAL not certificate; no R2/Rphi counterexample; w5 pass with tautology caveat; no Θ(C7) proof

**Auditor:** `c7-pod-v/c7-v-w3` · tree `tree-6be26c8968d658d3` · shared task `task-175`
**Write scope:** `runs/phase35/pod_v_verify/c7-v-w3/` only; phase0–34 read-only. **Env:** pinned Python.
**Ledger:** [`submission.json`](submission.json) — 5 candidate verdicts, 5 errata/scope notes.

> ## FINAL ANSWER
> **NO complete proof or counterexample for `Θ(C7)`/theta-tightness after Phase 35; corridor unchanged `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954`.**
>
> **Pods:** phase35 dirs `pod_e_entropy`, `pod_s_spectral`, `pod_v_verify`; **`pod_l_lower` ABSENT**. Pod S root `PHASE35_RESULTS` absent at close—worker outputs only w1–w5. Pod E exists not audited here.
>
> ## Scope finding — Pod S did support-type/finite-state extraction, NOT Grassmannian search
> Pod S outputs are w1 n9 support states, w2 support-size/type envelope, w3 finite-state theory, w4 product support types. **No RREF-neighbor/pivot/free-entry/generator-replacement/column-swap/shear hillclimb/tabu/anneal outputs, no best neighbor/path JSON, no new `R_phi` values.** No drop below `.006290758767` and no R2/R_phi≤0 counterexample reported/verified. Prior baseline R2 `.006290758767`, R_phi `.516431574789`/global n9 R_phi `.429682791149` remain.
>
> ## w1 support states — VALID baseline reconstruction
> D39, Z `2.41597735261586`, Ea `2.801243955546`, target `1.649547815037`, `R_J=−.020822570100`, `R2=.006290758767`, gap `.027113328867`; EC/mu/var/k3 known_check match independent Phase28/30. Prefix nodes/level `[1,3,7,11,23,23,39,39,39]`. Type totals across levels: contiguous_triple count9 mass `3.8116541265`; gap2_pair count8 mass `.3716900645`; singleton count156 mass `4.2004120798`; adjacent_pair count12 mass `.6162437292`. Possible types s1,s2_d1,s2_d2,s3_{1,1,5}.
>
> ## w2 size/type envelopes — size numeric positive; type exact but TAUTOLOGICAL
> - **Size envelope:** `ΣbarG_size=.027110716433222` vs actual gap `.027113328867`, residual **`2.6124336e−6`**; `R_J+ΣbarG_size=.00628814633349>0` (numerical baseline only).
> - **Type envelope:** `ΣbarG_type=.027113328866836` matches actual gap residual `3.3e−16`; `R_J+ΣbarG_type=.006290758767104` equals actual R2.
> - **w5 final discrepancy:** within each `(level,support-type)` `C` is constant (verified 20 groups, zero C variation); grouping by exact normalized support type **trivially/tautologically recovers actual gap**. It is **not an independent/distribution-free/all-n certificate**; w2 wording “numerically certifies” must be read as numerical identity only.
>
> ## w4 product table — all positive, same caveats
> n9 baseline `RJ+size=.006288146333,RJ+type=.006290758767`; n18 n9best² `.012576292667/.012581517534`; n12 K*² `.061494215950` both; n12 K*² order `.043910864451`; n15 n6best+n9best `.028243578559/.028246190993`; n15+line `.109494789648/.109497402081`. **All positive.** Type residual ~`1e−14` tautological; size residual `2.6124e−6` for n9/n18/n15; n12 K*² size classes deterministic residual ~`2.8e−15`; no R2/R_phi≤0.
>
> ## w3 finite-state theory — VALID NEGATIVE/OBSTRUCTION
> Per-n finite state sets but exponential growth; baseline prefix states `[1,3,7,11,23,23,39,39,39]`; four possible centered support subset types; unique C values/level `[1,2,3,3,1,3,1,1,1]`; crude state bounds `(3^m+1)^(m+1)`; KKT active-set strata grow exponentially. **No uniform finite automaton/bounded state count across n; no all-n certificate from abstraction**; would need universal bounds on support-class masses/moments or small invariant state, neither proved. No overclaim.
>
> ## w5 final audit — PASS TRUE/COMPLETE TRUE with one tautology discrepancy
> `verify pass:true,audit_complete:true`; discrepancy: w2 “type envelope numerically certifies R2 baseline/c0” must be read as numerical identity only, not rigorous certificate—C constant within each (level,support-type), grouping by exact support trivially recovers actual gap; not distribution-free/all-n proof. w5 validates baseline trie/w1/w2/w3/w4 products only within those limits. (Earlier early pass:false was superseded.)

## 1. Verdicts

| id | claim | verdict |
|---|---|---|
| P35-S1 | w1 support states/w2 size+type envelope | **VALID NUMERICAL SIZE ENVELOPE / TYPE TAUTOLOGICAL NOT CERT.** Baseline reproduced; ΣbarG_size `.027110716433`, residual2.6124e−6,RJ+size `.006288146333>0` numerical; type exact residual3.3e−16 but C constant per support-type (20 groups zero variation) → tautological/crystal-specific, not independent/distribution-free/all-n proof. |
| P35-P1 | w4 product support-type table | **VALID PRODUCT TABLE / NUMERICAL NOT INDEPENDENT CERT.** All RJ+size/type positive (n9,j n18,n12,n15); type exact tautological; size residual2.612e−6 n9/n18/n15; no R2/Rphi≤0; no global proof. |
| P35-F1 | w3 finite-state/worst-case abstraction | **VALID NEGATIVE THEORY / NO ALL-N CERT.** Per-n finite exponential states; baseline states; no uniform finite automaton/state bound; needs universal support-mass/moment bounds unproved; no counterexample. |
| P35-G1 | n9 Grassmannian search/RREF neighbor/Rphi values | **NO GRASSMANNIAN SEARCH RESULT.** Pod S only support states/type envelopes/finite-state/products; no hillclimb/RREF-neighbor/shear R2 minima, no new R_phi values, no drop below `.006290758767`, no R2/Rphi≤0 verified. |
| P35-T1 | counterexample/roots/Theta | **NO R2/RPHI≤0 COUNTEREXAMPLE; NO COMPLETE PROOF; Pod S root/Pod L absent; Pod E not audited; NO Θ(C7) PROOF.** corridor unchanged; α(C7^4)=108 never upper (108≤α≤112,Lean114). |

## 2. Receipts
- `outputs/audit_p35_receipts.{json,out}` — w1 baseline/type totals; w2 size/type sums/residuals; w4 crystal table residuals; w3 finite-state counts/assessment; w5 final pass/discrepancy; absence of Grassmannian/Rphi outputs.
- `outputs/phase35_pods_poll.log`; inherited receipts.
- Pod S w1 `01_support_nodes.json`/summary/README,w2 `01_type_envelope.json`/`02_summary.json`,w3 `01_finite_state.json`/README,w4 `01_support_types.json`/README,w5 `phase35_audit.json`/`verify_phase35_audit.json`/README.

## 3. Errata / scope notes
1. **w2 type envelope wording:** ΣbarG_type `.027113328866836` recovers actual gap exactly because within each (level,support-type) C is constant (w5:20 groups zero C variation); **tautological** once type defined by full normalized support. Read wording as numerical identity, not rigorous certificate/distribution-free/all-n proof. Size envelope Σ `.027110716433`, residual `2.6124e−6`, RJ+size `.006288146333>0` numerical only.
2. **w4 product table:** all RJ+size/type positive: n9 `.006288146333/.006290758767`; n18 `.012576292667/.012581517534`; n12 K*² `.061494215950` both/order `.043910864451`; n15 n6best+n9best `.028243578559/.028246190993`; n15+line `.109494789648/.109497402081`. Type exact tautological; size residual2.612e−6 n9/n18/n15; n12 K*² residual~2.8e−15; no R2/Rphi≤0.
3. **w3 finite-state:** per-n finite but crude exponential states; baseline `[1,3,7,11,23,23,39,39,39]`; no uniform finite automaton/state count across n; no all-n certificate; universal bounds on support-class masses/moments unproved.
4. **Grassmannian search/Rphi outputs:** none in Pod S phase35; w1–w4 support-type/finite-state only; no RREF-neighbor/hillclimb/tabu/anneal outputs, no new Rphi values, no drop below `.006290758767`, no R2/Rphi≤0 verified.
5. **w5/root/Theta:** w5 FFINAL pass true/audit_complete true, one tautology discrepancy/not cert; earlier early false superseded. Pod S root absent close; Pod E not audited; Pod L absent; no Θ(C7) proof; α(C7^4)=108 never upper (108≤α≤112,Lean114); corridor unchanged.

## 4. Bottom line
Phase35 Pod S: **no n9 Grassmannian search and no new R_phi values**—only support-type extraction/finite-state theory. w1 baseline support states reproduce `R_J=−.0208225701,R2=.006290758767,D39`; prefix nodes `[1,3,7,11,23,23,39,39,39]`; four types. w2 size envelope `.027110716433` residual `2.612e−6`, RJ+size `.006288146333>0` numeric; **type envelope `.027113328867` recovers actual gap exactly but is tautological/not independent certificate** (w5: C constant per type,20 groups zero variation). w4 products all RJ+size/type positive with same caveats. w3 finite-state per-n finite exponential, no uniform all-n certificate. w5 final pass true/complete true with tautology discrepancy. No R2/Rphi≤0 counterexample; Pod S root/Pod L absent; no complete Θ(C7) proof; corridor unchanged.
