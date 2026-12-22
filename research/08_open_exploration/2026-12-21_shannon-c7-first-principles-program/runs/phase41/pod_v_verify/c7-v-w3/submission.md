# c7-v-w3 — Phase-41 independent adversarial audit: NO Pod S HiGHS random-objective P6 LP vertex outputs/A matrix/numeric R2,Rphi values (w1/w2 absent); w3 P6 theory valid (N117649,rank15625,vertex proof) and baselines clarified (lead mixed K* R2 with other-orbit/order Rphi-min—not one crystal); w4 3×336 same-K coset scans+2×56 random_q best baseline no improvement; w5 early incomplete; no drop/counterexample; no Θ(C7) proof

**Auditor:** `c7-pod-v/c7-v-w3` · tree `tree-6be26c8968d658d3` · shared task `task-193`
**Write scope:** `runs/phase41/pod_v_verify/c7-v-w3/` only; phase0–40 read-only. **Env:** pinned Python.
**Ledger:** [`submission.json`](submission.json) — 5 candidate verdicts, 5 errata/scope notes.

> ## FINAL ANSWER
> **NO complete proof or counterexample for `Θ(C7)`/theta-tightness after Phase 41; corridor unchanged `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954`.**
>
> **Pods:** phase41 dirs `pod_e_entropy`, `pod_s_spectral`, `pod_v_verify`; **`pod_l_lower` ABSENT**. Pod S root `PHASE41_RESULTS` absent close—worker outputs only w3,w4,w5; **w1/w2 dirs ABSENT**. Pod E not audited here.
>
> ## Headline
> **Pod S produced no HiGHS random-objective LP vertices of P6, no saved A matrix, no solver statuses/objectives/supports/numeric random-vertex R2/R_phi values.** w3 supplies P6 theory and baseline clarification; w4 local same-K scans find no improvement; w5 early audit is baseline-only. **No R2/R_phi≤0, no drop below n6 minima, no counterexample verified.**

## 1. w3 P6 theory — VALID
- `P6`: N=7^6=**117649**, rank W6=**15625**, affine_dim **102024**; `sum p=1` implied by `W6p=θ⁻⁶1` (sum rows gives `(7/θ)^6Σp=θ⁻⁶7^6=(7/θ)^6`); generic vertex support≤15625.
- **Crystal vertex proof logic:** uniform `K⊥` support2401; q supported H with Wq=0 ⇒ zero-mode Fourier support on A6 and q̂ constant on K-cosets; q̂(0)=0; every nonzero K-coset meets B6/P6 because **K+B6=F7^6**, checked `cosets_hit_P6=2401/2401` for all **7** hitting orbit reps (Phase27 exhaustive7); hence q=0, W restricted to H injective ⇒ p extreme point/vertex of full P6. Sound theory; crystals highly degenerate (support2401 vs generic≤15625).
- **Known values/clarification:** K* canonical `R2=.030747107975,R_phi=.328194578473,R_J=−.02039811996,D11`; leadK `R2=.190253473026,R_phi=.328820050558,R_J=−.0208225701,D13`; n6 R2min orbit `R2=.021955432225` (w4 sampled order R_phi `.327422050195`; w3 notes another ordering R_phi `.312163109`); global n6 R_phi-min separate orbit/order `R_phi=.296847404346` with R2 `.047651994` (w3 note)/`.171954789950` (w4 scan). `R2/R_phi` order-dependent. **Lead baseline `.030747108/.296847404` mixes K* R2 with a different orbit/order R_phi-min—NOT one crystal**; w5 flags.
- w3 `random_objective_vertex` is **descriptive only**: generic support15625, narrow crystal normal cones, random objectives mostly return generic non-crystal vertices; no numeric random LP vertices evaluated and no bound.

## 2. w4 local same-K scans — VALID sampled, no improvement
- `single_coset_scans`: **three crystals** orbit5_R2min, Kstar, Rphimin_scan, each **336** tested; best R2/R_phi always at `delta0` baseline (`meta=delta0`), no improvement: orbit5 `.021955432225/.327422050195`; Kstar `.030747107975/.328194578473`; Rphimin_scan `.171954789950/.296847404341`.
- `random_q`: only orbit5_R2min,Rphimin_scan, each **56** tested; best R2/R_phi equals baseline to `1e−14`; leadK not scanned.
- No lower R2/R_phi, no R2/R_phi≤0; **same-K cosets/local mixtures only**, not full P6 LP vertices or distinct-K mixtures; sampled only.

## 3. Random-objective P6 LP vertices — NO OUTPUT from Pod S
- **w1/w2 dirs ABSENT:** no A matrix constructed/saved, no numeric A shape/rank verification from LP, no HiGHS statuses/objectives/support sizes/residuals/nonnegativity/basic-vertex checks, no generic sampled vertex R2/R_phi values.
- No drop/counterexample/evidence below n6 minima from random LP vertices.

## 4. w5 audit — EARLY INCOMPLETE
`pass:false, audit_complete:false, core_checks_pass:true`: known n6 crystal baselines recorded/clarified; reason early no Phase41 P6 matrix A/build/LP vertex outputs at audit time; discrepancies no worker outputs/matrix/LP unaudited. w3 P6 theory/w4 local scans later appeared but **no LP vertices/A matrix**; w5 not updated; no final PASS/certificate.

## 5. Verdicts
| id | claim | verdict |
|---|---|---|
| P41-P6 | w3 P6 dimensions/rank/vertex proof/baselines | **VALID P6 THEORY/VERTEX PROOF/BASELINES CLARIFIED.** N117649,rank15625,dim102024,sum implied; crystal vertex logic valid via W|H injective+K+B6=F7^6 all7 reps; known values/order dependence; lead baseline mixed K* R2 with other-orbit/order Rphi-min not one crystal; no actual LP vertices. |
| P41-LOC | w4 local same-K coset/random_q mixtures | **VALID SAMPLED LOCAL MIXTURES/NO IMPROVEMENT OR NEGATIVE.** 3 crystals×336 coset scans best delta0 baseline; 2×56 random_q best baseline equal; leadK not scanned; same-K/local only; no drop/no R2/Rphi≤0. |
| P41-LP | HiGHS random-objective P6 LP vertices/numeric drop | **NO RANDOM LP VERTEX RESULT/NOT COMPLETED BY POD S.** w1/w2 absent; no A matrix/status/objective/support/residual/numeric vertices/R2,Rphi values; w3 discussion descriptive only; no drop/counterexample/evidence verified. |
| P41-A1 | w5 final P6 LP vertex audit/pass | **EARLY INCOMPLETE/BASELINE CLARIFICATION ONLY.** pass false/audit complete false/core true; known baselines clarified; no P6 A/build/LP vertices at its run; w3/w4 later no LP vertices; w5 not updated; no final PASS/cert. |
| P41-T1 | drop/counterexample/Theta | **NO LP VERTEX DROP/COUNTEREXAMPLE; NO COMPLETE PROOF; Pod S root/Pod L absent; Pod E not audited; NO Θ(C7) PROOF.** corridor unchanged; α(C7^4)=108 never upper (108≤α≤112,Lean114). |

## 6. Receipts / errata
- `outputs/audit_p41_receipts.{json,out}` — w3 P6 N/rank/dim/coset checks/known values; w4 three coset scans+two random_q; w5 early; w1/w2 absent status.
- Errata: (1) lead baseline `.030747107975/.296847404346` mixes K* R2 with different orbit/order Rphi-min—NOT one crystal; K* canonical `.030747108/.328194578`; Rphi-min `.296847404346` separate with R2 `.047651994` (w3 note)/`.171954789950` (w4 scan); n6 R2min `.021955432225` Rphi `.327422050195` sampled order (w3 note other order `.312163109`); order-dependent. (2) w3 P6 theory valid N117649,rank15625,dim102024,sum implied; crystal vertex proof via W|H injective & K+B6=F7^6 all7 reps; generic support≤15625, crystal support2401 degenerate vertex. (3) w4 same-K local scans 3 crystals×336 coset scans best delta0 baseline no improvement; random_q2×56 best baseline equal; leadK not scanned; no drop/no R2/Rphi≤0. (4) w1/w2 absent: no HiGHS random LP vertices/A matrix/status/objective/support/residual/numeric R2,Rphi; w3 random-vertex discussion descriptive only; no drop/counterexample verified. (5) w5 early pass false/incomplete/core true; known baselines clarified; no P6 A/LP vertices at its run; w3/w4 later no LP vertices; w5 not updated; Pod S root/Pod L absent; Pod E not audited; no Θ proof; α(C7^4)=108 never upper (108≤α≤112,Lean114); corridor unchanged.

## 7. Bottom line
Phase41 Pod S: **no HiGHS random-objective LP vertices/A-matrix/numeric R2,Rphi values produced** (w1/w2 absent), so no random-vertex drop/counterexample. w3 P6 theory valid—N117649,rank15625,dim102024,sum implied; known crystals support2401 degenerate vertices via W|H injective and K+B6=F7^6 checked all7 orbit reps; baselines clarified (lead `.030747108/.296847404` mixes K* R2 with other-orbit/order Rphi-min, not one crystal; R2/Rphi order-dependent). w4 local same-K scans: 3 crystals×336 best delta0 baseline no improvement; random_q2×56 baseline equal; same-K only. w5 early pass false/incomplete/core baselines only. **No R2/Rphi≤0, no drop below n6 minima, no LP vertex numeric results; no complete Θ(C7) proof; Pod S root/Pod L absent; Pod E not audited; corridor unchanged.**
