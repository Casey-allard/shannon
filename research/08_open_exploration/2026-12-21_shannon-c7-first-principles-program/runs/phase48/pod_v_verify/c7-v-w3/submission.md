# c7-v-w3 — Phase-48 independent adversarial audit: NO Rphi≤0 and NO genuine Rphi below n9 .429682791149 over tested n9 coset-simplex searches. w2 9 planes sparse best all δ0 vertices, C1 .42968279113892316/R2 .26145148765148; w4 six planes 3168 evals all342 δ0 ray slopes positive (local only); w4 JSON below_n9 True is 4.2e−15 ROUNDING ARTIFACT (weights deviation≤1e−14), not a drop. w3 KKT/nonconvex/Rphi≥R2/chord theory valid but no uniform lower bound/global proof. w1 absent; w5 early. No Θ counterexample/proof; corridor unchanged.

**Auditor:** `c7-pod-v/c7-v-w3` · tree `tree-6be26c8968d658d3` · shared task `task-214`
**Write scope:** `runs/phase48/pod_v_verify/c7-v-w3/` only; phase0–47 read-only. **Env:** pinned Python.
**Ledger:** [`submission.json`](submission.json) — 6 candidate verdicts, 5 errata/scope notes.

> ## FINAL ANSWER
> **NO complete proof or counterexample for `Θ(C7)`/theta-tightness after Phase 48; corridor unchanged `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954`.**
>
> **Pods:** phase48 dirs `pod_e_entropy`, `pod_s_spectral`, `pod_v_verify`; **`pod_l_lower` ABSENT**. Pod S root `PHASE48_RESULTS` absent audit close—worker outputs w2,w3,w4,w5 only. Pod E not audited here.
>
> ## Headline
> **No Rphi≤0 and no genuine Rphi below n9 `.429682791149` verified** over the tested n9 coset-simplex continuous/local searches. w2/w4 all best q are simplex vertices or roundoff-close to a vertex; C1 vertex Rphi `.42968279113892316`/`.429682791149131`, R2 `.26145148765148`. **w4 JSON `below_n9_Rphi:true` is a `4.2e−15` floating-point artifact at δ0 (weights deviation ≤`1e−14`), not a drop**; w4 README says no below. w3 theory valid local KKT/nonconvex/Rphi≥R2/chord but no uniform lower bound/global proof. w1 absent; w5 early incomplete.

## 1. Independent C1 vertex check
C1 K rows `[[6,4,4,4,2,1,3,6,0],[6,6,1,4,2,2,0,3,4],[0,0,0,0,0,0,1,2,3]]`: **rank3** (n9 K dim3), hitting all342 nonzero F7³ bad0, direct D9 enumeration **D41,Z2.4159773526158603,Ea2.901287858253707,target1.708459928276,Cfull=.18988901942754208,R2=.2614514876514813,Rphi=.429682791149131,RJ=.2026295731376715,Rfull=−.047144442520557606**—matches w2 `.429682791138923`/w3 `.42968279113892316` within `1.02e−11` float/evaluator tolerance.

## 2. w2 9-plane simplex search — VALID sampled, no below, no global
- 9 planes C0–C4 + 4 lowest-Rphi common-base shears. Per plane ~347–359 evals, total~3180 eval ~15s: 14 random pair-difference continuous t golden/grid, sparse Dirichlet supports k=2,3,5,10,20,50, local coset swaps, SLSQP on k5 support maxiter8 (success nit2–5, objective≥vertex).
- **Every best q = `{0:1}` vertex; no interior improved any vertex.** Vertex Rphi/R2: C1 `.429682791139/.261451487651`; common_s1_2,s6_5 `.477095115040/.194811174010`; C3 `.480685241416/.111998319064`; C2 `.481310713521/.271504684115`; common_s2_5,s5_2 `.482648522204/.134593782962`; C4 `.483797849572/.125286163881`; C0 `.516431574791/.006290758767`. `best_global` C1 vertex `.42968279113892316`.
- Flags `no_Rphi_below_target=True,no_Rphi_nonpositive=True`. **Coverage sparse only; NO dense343 SLSQP; only14 random pair directions/plane not all342; SLSQP success nit2–5 is local only; no global min/cert.**

## 3. w4 independent simplex search — valid local; below flag ROUNDING ARTIFACT
- Six planes C1,C0,shear(1,2),(2,5),(0,0),(1,3); baselines C1 Rphi `.429682791149131`,R2 `.261451487651482`; C0 `.516431574789007/.006290758767103`; shears `.477095115039/.194811174010`,`.482648522204/.134593782962`,`.483797849567/.125286163881`,`.498438180266/.077958686464`.
- **All342 directional derivatives at δ0 (ε=1e−4) strictly positive per plane**; min slope `8.9063/4.8549/7.2004/5.1344/4.9819/6.2638`, `negative_count=0` all ⇒ δ0 strict first-order local min along every coset ray (local, not global).
- Random sparse Dirichlet supports k2–8×30 + Nelder-Mead k2,3,4 never lower Rphi; **3168 evals, wall37.9s**; dense k343 not run/no global proof.
- **JSON `best_Rphi .4296827911491268`, support `[0,231]`, weights `[0.9999999999999943,5.6863858855403986e−15]` essentially δ0. JSON `below_n9_Rphi:true` is a `4.2e−15` rounding/FP artifact vs baseline `.429682791149131`, weights deviation ≤`1e−14`—NOT genuine below-n9 drop.** w4 README explicitly says no Rphi below `.429682791149`, no Rphi≤0, no R2≤0. Do not cite flag as drop.

## 4. w3 theory — valid local/inequality theory, no uniform lower bound
- H-periodic `q∈Δ343`, `p_q(y)=q_{Ky}/|H|`; vertices `q=δ_c` translations of δ0, metrics identical for fixed K by translation invariance.
- KKT at δ0 tangent `e_g−e_0`: sampled directional slopes positive for tested g; all342 pair midpoints minima at vertices prior grid; w3 C0 direction t1e−6 R2 `.00629332671`,Rphi `.51644416987`; t.01 `.03197866/.56407546` positive; C1 positive slopes.
- **Nonconvex** q→R2/Rphi: pair midpoints/interior humps far above tied vertices; interior dips not excluded by convexity, scans found none. **Rphi≥R2 pointwise** (`phi≥−ln C`), equality uniform conditionals; gap does not prevent Rphi minimization; negative-R2 n12 still Rphi positive. Chord lower bounds support≤3 but expectations depend on q-dependent EC; **no uniform lower bound over all q; no all-n/global proof/cert.**

## 5. w1/w5 — w1 absent; w5 early incomplete
- **w1 outputs ABSENT/no w1 dir** at close; no w1 candidates/results.
- w5 early `pass:false,audit_complete:false,core_checks_pass:true`: known n9 coset-simplex vertex baselines C0–C4 only; reason no Phase48 w1/w2/w4 low-Rphi q candidates or w3 KKT/convexity/structural outputs at audit time; discrepancies no Phase48 low-Rphi q candidates/continuous claims/w3 structural claims audited; w2/w3/w4 later appeared; w5 not updated; no final PASS/cert.

## 6. Verdicts
| id | claim | verdict |
|---|---|---|
| P48-W2 | w2 9-plane sparse continuous Rphi search below n9/≤0 | **VALID SAMPLED SIMPLEX SEARCH / NO RPHI≤0 OR BELOW N9 / NO GLOBAL PROOF.** ~3180 evals/15s,14 random pair dirs/plane, sparse Dirichlet k2–50,SLSQP k5 maxiter8 nit2–5 objective≥vertex; all best q=δ0 vertex; best global C1 `.42968279113892316/R2 .26145148765148`; flags no below/no nonpositive; no dense343/all342-pairs/global cert. |
| P48-W4 | w4 independent simplex slopes/sparse search/below flag | **VALID INDEPENDENT SIMPLEX SEARCH / BELOW FLAG ROUNDOFF ARTIFACT / LOCAL ONLY.** six planes3168 evals37.9s; all342 δ0 slopes positive per plane (min8.91/4.85/7.20/5.13/4.98/6.26),sparse+NM no lower; best `.4296827911491268` near δ0 weights deviation≤1e−14; JSON below true is4.2e−15 FP artifact,not drop; dense/global not done. |
| P48-TH | w3 simplex/KKT/nonconvex/Rphi theory | **VALID SIMPLEX/KKT/NONCONVEX THEORY / NO UNIFORM LOWER BOUND OR GLOBAL PROOF.** vertex translations identical metrics; sampled slopes positive; pair-grid vertex minima; interior humps/nonconvex, interior dips not excluded; Rphi≥R2 pointwise; chord local support≤3; q-dependent EC no uniform bound; no all-n proof. |
| P48-W1 | w1 continuous q candidates/optimizer | **NO W1 RESULT AT CLOSE.** outputs absent; no w1 candidates. |
| P48-W5 | w5 final audit PASS | **EARLY INCOMPLETE w5 AUDIT / BASELINE ONLY.** pass false/audit complete false/core true; known C0–C4 vertex baselines only; no Phase48 q candidates/w3 at its run; not updated; no final PASS/cert. |
| P48-T1 | Rphi≤0/genuine below n9/global lower bound/Θ | **OPEN / NO RPHI≤0 OR GENUINE BELOW-N9 / NO GLOBAL OR Θ PROOF.** best equals n9 C1 vertex; w4 below flag FP roundoff; no interior below/global lower bound; no Θ counterexample/asymptotic proof; PodS root/PodL absent; PodE not audited; corridor unchanged; α(C7^4)=108 never upper (108≤α≤112,Lean114). |

## 7. Receipts / errata / bottom line
- `outputs/audit_p48_receipts.{json,out}` — independent C1 D9/stats; w2/w4/w3 aggregates/flags; w5/status.
- Errata: (1) **w4 JSON `below_n9_Rphi:true` is FP/rounding artifact:** best `.4296827911491268` vs C1 baseline `.429682791149131` diff `−4.2e−15`; weights `[.9999999999999943,5.686e−15]` deviation≤1e−14 from δ0; README no below; not a genuine drop. (2) w2 SLSQP success nit2–5 local only; sparse coverage no dense343/all342 pairs/global cert; per-plane best all δ0 vertices; best C1 `.42968279113892316/R2 .26145148765148`. (3) w4 six planes3168 evals/37.9s all342 δ0 ray slopes positive (min slopes above), sparse/NM no lower; no dense343/global. (4) w3 KKT/nonconvex/Rphi≥R2/chord support≤3 local valid; no uniform lower bound/all-n proof. (5) w1 absent; w5 early pass false/incomplete/core baseline only; no Phase48 q candidates/w3 at run; not updated. PodS root absent close; PodL absent; PodE not audited; no Rphi≤0/genuine below-n9/no global proof/no Θ proof; α(C7^4)=108 never upper (108≤α≤112,Lean114); corridor unchanged.
- **Bottom line:** Phase48 Pod S: **No Rphi≤0 and no genuine Rphi below n9 `.429682791149`.** w2 9 planes sparse (~3180 evals/15s; SLSQP k5 maxiter8 nit2–5;14 random pair dirs/plane) all best q=δ0 vertex; `best_global` C1 vertex Rphi `.42968279113892316`,R2 `.26145148765148`. w4 six planes3168 evals/37.9s: all342 δ0 directional slopes positive per plane, sparse/NM no lower, best `.4296827911491268` near δ0 weights `[.9999999999999943,5.69e−15]`; JSON below flag is `4.2e−15` FP artifact, not drop; dense343 not run. w3 valid vertex-translation/KKT/nonconvex/`Rphi≥R2`/chord-local theory but no uniform lower bound/global proof. My independent C1 vertex rank3, hit342 bad0,D41,R2 `.2614514876514813`,Rphi `.429682791149131`. w1 absent; w5 early. No Rphi≤0/below-n9/global proof/Θ counterexample; no complete Θ(C7) proof; corridor unchanged.
