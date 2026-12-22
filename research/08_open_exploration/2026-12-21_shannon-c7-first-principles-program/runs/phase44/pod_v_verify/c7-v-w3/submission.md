# c7-v-w3 — Phase-44 independent adversarial audit: VERIFIED VALID n12 non-product shear witness R2 .040428933615 < 2a .043910864451 (K9/K12 hitting bad0,rank4,D149 reproduced); semigroup NOT lower bound; w3 product/MI identities valid; w2 n15 shears no drop; w4 n21 lower_direct flag ROUNDING ARTIFACT; w5 semi-audit stale; NO R2/Rphi≤0/no below n9 minima/no Θ counterexample; no Θ(C7) proof

**Auditor:** `c7-pod-v/c7-v-w3` · tree `tree-6be26c8968d658d3` · shared task `task-202`
**Write scope:** `runs/phase44/pod_v_verify/c7-v-w3/` only; phase0–43 read-only. **Env:** pinned Python.
**Ledger:** [`submission.json`](submission.json) — 6 candidate verdicts, 5 errata/scope notes.

> ## FINAL ANSWER
> **NO complete proof or counterexample for `Θ(C7)`/theta-tightness after Phase 44; corridor unchanged `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954`.**
>
> **Pods:** phase44 dirs `pod_e_entropy`, `pod_s_spectral`, `pod_v_verify`; **`pod_l_lower` ABSENT**. Pod S root `PHASE44_RESULTS` absent last check—worker outputs only. Pod E not audited here.
>
> ## Headline — verified finite-n12 SEMIGROUP VIOLATION, not a Θ counterexample
> **w1 found a valid n12 non-product shear witness with R2 `.04042893361482491 < 2a=.04391086445084058`** (beat by `.00348193083518`, 7.93%). I independently verified K9 and K12 hitting (bad0), rank3/4, direct D12 enumeration `D149`, R2/R_phi/R_J and all stats. **This refutes semigroup predictions as a lower bound/global minimum at n12.** It is **not** a Θ counterexample: R2 `.040429 > n9 .006290758767`; R_phi `.661999 > n9 .429682791149`; both positive, no `R2/R_phi≤0`, no below-n9 value, finite-n only.

## 1. w1 n12 witness — VALID, independently reproduced
- K9bestgap rows `[[4,5,0,2,5,1,1,3,4],[5,3,4,5,5,6,5,3,1],[0,0,0,0,0,0,1,2,3]]`: rank3, all342 nonzero, **hitting_bad=0**.
- **K12** `[[4,5,0,2,5,1,1,3,4,4,0,0],[5,3,4,5,5,6,5,3,1,2,0,0],[0,0,0,0,0,0,1,2,3,2,0,0],[0,0,0,0,0,0,0,0,0,1,2,3]]`; `s=[4,2,2]`, `phi_i=(s_i,0,0)`, `L=(1,2,3)`; `V·phi=[4,2,2]`. My enumeration: rank **4**, all2400 nonzero, **hitting_bad=0**.
- **Direct D12 enumeration over 3^12:** `D=149`, `Z=3.2418318034649185`, `Ea=3.84309280552469`, `target=2.263053643645233`, `Cfull=.1110230222668`, **`R2=.04042893361482491, R_phi=.6619989804046229, R_J=−.00323473552371434, R_full=−.0650359522784276`** — matches w1 `summary.json`/`02_verify_witness` (float noise `~1e−15`).
- **R2<2a** by `.003481930835`; R_phi `.661999 > n9 .429682791149`; R2 `.040429 > n9 .006290758767`; no R2/R_phi≤0.
- w1 validation Kstar⊕Kstar order-min R2 `.0439108644508`,D121,Rphi `.65484410039`,RJ `.005354763912`; block order `.06149421595`; K12 product factorization only original6+6 direct sum.
- Other scans: n9bestR2 bestR2 `.049675300895`; n9bestRphi `.278329658`; n9orbit6 `.352755895`; n9orbit5 `.174836668`; n9bestgap bestR2 `.040428933615` s[4,2,2]; bestRphi `.609059909` at s[2,3,3].
- **Docs errata:** w1 `README.md`/`submission.md` fallback stale says no below-semigroup—**REFUTED** by later authoritative `summary.json` (`beat_found:true`), `submission.json`, `02_verify_witness.json`; cite updated files.

## 2. w3 theory — VALID product/MI identities; semigroup NOT lower bound
- For uniform `p` on `H=K⊥`, `MI(A;B)=(rankK_A+rankK_B−dimK)ln7`; product iff I=0 iff `K=K_A⊕K_B`.
- n3H,n6Kstar,n9best **indecomposable** over all coordinate bipartitions (MI coeff1,2,2); natural products n12/n15/n18/n21 MI0, D121/429/1521/4719; R2/Rphi/RJ/Rfull additive; semigroup product predictions `2a=.04391086445`, `a+b=.028246190992`, `2b=.012581517534`, `2a+b=.050201623217`; **known DIRECT minima are products matching exactly**.
- **w3 explicitly no subadditivity/lower bound**; non-product may beat. w1 now gives actual n12 beat of `2a`, so semigroup is a product-construction identity **not a lower bound/global optimum**. w3 README's "direct minima are tensor products" valid only for direct products; not overall n12 best.
- w3 shear lesson: n9 `b` is entangled shear of K6base+L (base `.04403495`, H product `.12528616`, a+h `.10320664`) not product; `b=.00629` is stronger entangled atom. **VERDICT: VALID PRODUCT THEORY / SEMIGROUP NOT LOWER BOUND (N12 BEATEN).**

## 3. w2 n15 searches — VALID sampled, no drop
- Direct Kstar⊕K9best D429 **R2 `.028246190992527342` (=a+b), R_phi `.8438536249769721`, RJ `−.032391485443`, Rfull `.051346895947`**.
- **All2401** n12→n15 rank1 shears: bestR2 `.122611039928597` at s[2,5,0,0],D429,Rphi `.8445785984`; bestRphi `.806262393603` at s[6,4,0,5],D513,R2 `.21320866211`. Direct order singles105+base: bestR2 baseline; bestRphi `.796292650071` at R2 `.245204613428`. Witnesses rank5 hitting bad0 all16806; no_drop_below_semigroup True,no_nonpositive True; no n15 drop below a+b/no R2/Rphi≤0.

## 4. w4 n18/n21 twists — n18 baseline 3a; n21 lower flag ROUNDING ARTIFACT
- **n18:** baseline n12best²⊕n6 = **3a** R2 `.065866296676264`,D1331; 341 twists all no improvement; best=baseline; `lower_direct_n18=false,negative=false`. Baseline is **not** known n18 best `2b=.012581517534`; no n18 new drop (known2b lower).
- **n21:** tested5=baseline+4 random; bestR2=baseline `.05020162321795407` (`meta=baseline`); random R2 `.845899798–.994600950`,Rphi1.372618–1.509462 high. **Reported `lower_direct_n21=true` is ROUNDING ARTIFACT:** strict compare `< literal rounded .050201623218` gives diff `−4.59e−14`, while baseline is **above** predicted `2a+b` using a,b values by `+8.51e−13` and best is baseline. **No non-product/R2 drop, no negative; do not cite flag as improvement.**

## 5. w5 semi-audit — pass true but stale/incomplete
Updated `pass:true,audit_complete:true,audit_type semi-audit`; discrepancies admit no independent rank/D/hitting/R2 recompute and n21 twist pending at its run. Its w1 check only early best shear `.0496753>2a` and **misses n9bestgap witness** (w5 ran earlier than w1 summary). My independent direct enumeration reproduces K9/K12 hitting/rank,D149,R2 etc; w5 pass not validation of new witness. **SEMI-AUDIT PASS STALE/INCOMPLETE.**

## 6. Verdicts
| id | claim | verdict |
|---|---|---|
| P44-N12 | w1 new n12 non-product shear witness beats 2a | **VALID NON-PRODUCT N12 SEMIGROUP VIOLATION / NOT A Θ COUNTEREXAMPLE.** Independently K12 rank4/hitting2400 bad0,D149,R2 `.040428933615 < 2a .043910864451` by `.00348193`; Rphi `.661999>n9 .42968`,R2 `.040429>n9 .00629`; positive far above targets; no below-n9/asymptotic claim; w1 README/submission fallback stale—use summary/submission/verify. |
| P44-TH | w3 MI/product/semigroup theory | **VALID PRODUCT THEORY / SEMIGROUP NOT LOWER BOUND (N12 BEATEN).** MI formula/decomposability/natural products MI0/additivity valid; known DIRECT minima products match semigroup; w3 no lower-bound claim; w1 beat confirms semigroup only product construction; n9 atom b entangled shear. |
| P44-W2 | w2 n15 shear/permutation non-product search | **VALID SAMPLED N15 SEARCHES / NO DROP OR NEGATIVE.** all2401 shears bestR2 `.122611039929>a+b .028246190992`; direct perms bestR2 baseline; bestRphi `.796292650071` high; no drop/negative. |
| P44-W4 | w4 n18/n21 twists & lower flags | **VALID NO-DROP TWIST SEARCHES / N21 LOWER FLAG ROUNDING ARTIFACT.** n18 baseline3a `.0658663`,341 twists best baseline,known2b `.0125815` lower; n21 tested5 best baseline `.050201623217954`,random high; lower_direct_n21 true due rounded threshold diff−4.59e−14, baseline above predicted2a+b +8.51e−13; no drop/negative. |
| P44-A1 | w5 semi-audit PASS | **SEMI-AUDIT PASS STALE/INCOMPLETE / MISSED N12 WITNESS.** pass true/complete true semi-audit; no independent recompute; w1 early shear only; n21 pending at run; our independent reproduction validates witness. |
| P44-T1 | Θ counterexample/Θ proof | **NO R2/RPHI≤0/NO BELOW N9 MINIMA/NO Θ COUNTEREXAMPLE; NO COMPLETE Θ PROOF; PodS root/PodL absent; PodE not audited; corridor unchanged.** n12 witness R2 .040429,Rphi .661999 positive above n9; α(C7^4)=108 never upper (108≤α≤112,Lean114). |

## 7. Receipts / bottom line
- `outputs/audit_p44_receipts.{json,out}` — independent K9/K12 rank/hitting, direct 3^12 D enumeration + stats, beat arithmetic, w2 aggregate, w4 n21 artifact, w4 n18, w3/w5.
- **Bottom line:** Phase44 Pod S has a **valid new n12 non-product shear witness** beating product semigroup `2a`: K9 rank3 hitting342 bad0; K12 rank4 hitting2400 bad0,D149; independent R2 `.040428933615`,Rphi `.661999`,RJ `−.0032347355`,Rfull `−.0650359523`; below `2a .043910864451` by `.00348193`. This **refutes semigroup as lower bound at n12 only**; it is **not** below n9 minima `.006290758767/.429682791149`, not R2/Rphi≤0, not a Θ counterexample. w3 product identities valid; w2 n15 no drop; w4 n18 3a baseline no improvement vs2b; w4 n21 `lower_direct_n21` flag rounding artifact; w5 semi-audit stale/missed witness. No complete Θ(C7) proof/counterexample; corridor unchanged.
