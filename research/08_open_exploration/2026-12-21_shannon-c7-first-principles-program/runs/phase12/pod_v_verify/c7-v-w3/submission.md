# c7-v-w3 — Phase-12 independent adversarial audit: m=4 independent-line quotients and period-7 quotient diagnostic

**Auditor:** `c7-pod-v/c7-v-w3` · tree `tree-6be26c8968d658d3` · shared task `task-108`
**Write scope:** `runs/phase12/pod_v_verify/c7-v-w3/` only; phase0–11 read-only. **Env:** pinned Python.
**Ledger:** [`submission.json`](submission.json) — 5 candidate verdicts, 8 errata/scope notes.

> ## FINAL ANSWER
> **NO complete proof of `Θ(C7)` after Phase 12; corridor unchanged `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954`.** `Theta(Q_H)=theta(Q_H)` for the tight m=4 quotients is OPEN; only one-way `Theta(Q_H)=theta(Q_H) ⇒ Theta(C7)=theta(C7)`.
>
> **m=4 independent-line quotients — VALID with major corrections:**
> - 400 projective lines in F7^4; **360 independent** (`H∩D4={0}`), **40 hit**; under signed coordinate permutations (order384) they form **8 orbits**, not five: sizes24,32,32,32,48,48,48,96.
> - Quotient `Q_H=Cay(F7^4/H,S)` on **343 vertices**, `S=π(D4\{0})` as distinct cosets. `π` is **not injective on D4 generally** (v−w∈H possible), so degrees vary **62,68,72,74,76,78,80,80**, not always80; graphs simple symmetric connected Cayley.
> - **Lovász θ is tight (θ=θ(C7)^4/7=17.307456172184565) for SIX orbits:** `(0,1,1,2),(0,1,2,3),(1,1,1,2),(1,1,1,3),(1,1,2,2),(1,1,2,3)`. Non-tight: `(0,0,1,2)` θ=11.006915699, `(0,1,1,3)` θ=16.576864043.
> - **Schrijver θ′ is tight for FIVE orbits** (same list excluding `(0,1,1,2)`, whose θ′=17.180196128; θ′(0113)=15.367024989). **The wildcard's “five theta-tight” is the θ′-tight set mislabeled as θ; there are 8 orbits and 6 θ-tight.** Pod S root/Pod L root/Pod V w5 correct this; my independent line enumeration/quotient/θ LP matches six.
>
> **Exact α status (partial):**
> - `(0,0,1,2)`: **α=10 exact** (HiGHS `kOptimal`; I independently reran: `kOptimal`, α=10, witness valid, 0.07s).
> - **Exact α=15 for `(1,1,2,3)`** (w3 HiGHS `kOptimal`15, 78.3s) and for `(1,1,1,3),(1,1,1,2)` (verified15-sets + upper15 via retained exact `α(C7^4)=108` ⇒7m≤108⇒m≤15). Direct MILP kOptimal only for1123; others use retained108.
> - **14≤α≤15 for `(0,1,2,3),(1,1,2,2),(0,1,1,2)`** (verified14-sets, no15 found; upper15 via108); non-tight `(0,1,1,3)` lower14, upper15 via108, not exact. No 16/17 witness; θ alone gives≤17.
> - **Not exact α for all five tight types** (three exact15; two 14–15).
> - **New finite lifts:** 15-set→**105 words in C7^4**, rate `105^{1/4}=3.201085873`; 14-set→98, rate3.146346284; both **below** carried lower3.2588407547; **no corridor improvement**.
>
> **`α(Q_H²) ≥ 300` is IMPOSSIBLE by θ:** `θ(Q_H²)=θ(Q_H)²=(17.307456172…)²=299.5480391520896<300` ⇒ `α(Q_H²)≤299`. Product baseline196/225; no new construction; true value open. Wildcard target300 contradicts θ multiplicativity.
>
> **Period-7 quotient diagnostic — θ claim NOT reproduced / REFUTED under natural quotient:**
> - Exact 21-set in old 49-vertex `Q_H²` has unique translation period subgroup g=(1,0,5,6) order7; natural quotient `Q'=Q_H²/<g>` has **343 vertices**, degree312, edges53508. Explicit3 independent cosets + independent HiGHS MILP **`kOptimal` α(Q')=3** (my run, witness verified).
> - **My independent Delsarte θ LP gives θ(Q')=3.31766720739416, NOT wildcard 6.168585526.** Lifting bound arithmetic correct: `Theta(Q')≤θ(Q_H)²/7=3.887790021462994`. Since 3.317667<3.887790, θ upper is stronger and **no negative theta-tightness obstruction follows**. Wildcard θ=6.168585526 and “obviously not theta-tight” diagnostic are not reproduced for the natural period quotient; either value is for an unstated different graph or erroneous.

## 1. m=4 verdicts

| id | claim | verdict |
|---|---|---|
| P12-M1 | lines/orbits/theta tight count | **VALID CORRECTED.** `audit_m4_theta.py`: 400 lines,360 independent,40 hit; signed-perm order384; 8 orbits reps/sizes (0,0,1,2)24,(0,1,1,2)48,(0,1,1,3)48,(0,1,2,3)32,(1,1,1,2)32,(1,1,1,3)32,(1,1,2,2)48,(1,1,2,3)96. My θ LP: six tight target17.307456172184565 `{0112,0123,1112,1113,1122,1123}`; non-tight `{0012:11.006915699, 0113:16.576864043}`. θ′ tight five `{0123,1112,1113,1122,1123}`; θ′(0112)=17.180196128; θ′(0113)=15.367024989. Wildcard five = θ′ set mislabel; Pod L w5 p12_summary/lead initial mislabel; Pod S w4 02_theta_lp values10688/6797 erroneous; Pod S root/w5/Pod V w5/my audit correct. |
| P12-M2 | quotient definition/injectivity/θ formula/lifting | **VALID NUMERIC LP + LIFTING.** `H∩D4={0}` prevents loops but not π injectivity on D4; degrees vary62–80; edges10633,11662,12691,13720,12348,13377,13034,13720. θ(C7)^4/7=121.15219320529182/7=17.307456172184565; my LP matches tight six to~1e-13 (numerical, not exact algebraic cert). Lifting valid even noninjective: preimage of independent set is independent size7^n; `α^H(C7^{4n})=7^nα(Q_H^n)`, `Θ(C7)^4≥7Θ(Q_H)`; if Θ(Q_H)=θ(Q_H)=target then Θ(C7)=θ(C7). One-way open. |
| P12-M3 | alpha exact/lower/upper; α(Q_H²)≥300 | **VALID PARTIAL.** Type0012 exact α10 (my independent MILP kOptimal10 witness). Exact15 for1123 (w3 direct kOptimal15),1113,1112 (verified15+upper15 via retained α(C7^4)=108). 14≤α≤15 for0123,1122,0112,0113 (verified14; upper15 via108; no15 found for first three? 0113 w4 inc14). No16/17. **Not all five exact.** New lift105 rate3.201085873<3.2588407547. **α(Q_H²)≥300 impossible: θ²=299.5480391520896⇒α≤299**; baseline product196/225; open. |
| P12-M4 | period-7 quotient α=3, θ=6.168585526, lifting≤3.887790 | **PARTIAL: α3/lifting VALID; θ claim REFUTED/UNREPRODUCED.** `audit_period7.py`: g=(1,0,5,6) unique translation period of exact21-set; quotient343 vertices degree312 edges53508; 3 independent cosets explicit; HiGHS MILP `kOptimal` α=3 witness verified. Lifting `θ(Q_H)²/7=27.214530150240957/7=3.887790021462994` correct. My Delsarte θ LP on quotient =**3.31766720739416**, not6.168585526; θ<lifting bound, so no non-theta-tightness obstruction; wildcard negative diagnostic unsupported. |
| P12-M5 | asymptotic theta-tightness/corridor | **OPEN / NO Theta(C7) PROOF.** Θ(Q_H)=θ(Q_H)=17.307456 for six tight quotients unproved; one-way implication only; finite α/lifts below carried lower; θ(Q_H²)=299.548; no all-n bound; corridor unchanged. |

## 2. Independent receipts in `outputs/`
- `audit_m4_theta.{json,out}` — independent 400 line/360 independent/8 orbits; quotient degrees/spectra; θ LP six tight; target.
- `audit_m4_alpha.{json,out}` — independent MILP α=10 exact for (0,0,1,2).
- `audit_period7.{json,out}` — exact21-set period g, 343-vertex quotient, α=3 kOptimal, θ LP3.317667, lifting bound3.887790.
- `phase12_pods_poll.log`.

## 3. Errata / scope notes
1. **Wildcard “five line orbit types theta-tight” wrong:** 8 signed-perm orbits; six Lovász θ-tight; five Schrijver θ′-tight; non-tight θ 11.006916/16.576864. Pod S root/Pod L root/Pod V w5 correct; my audit confirms.
2. **Pod L w5 p12_summary/lead initial** listed five θ-tight using θ′ values (0112 17.180196), mislabel; **Pod S w4 02_theta_lp** huge erroneous values; use roots/w5/w2 or receipts. Pod S w3 analyzed only five θ′-tight A–E, missed tight0112; its MILPs time-limited not exact.
3. **α exactness:** only type0012 exact10 independent; 1123 exact15 direct kOptimal; 1113,1112 exact15 via verified15+retained α(C7^4)=108; 0123,1122,0112 and0113 only 14–15; not exact all five. Retained α(C7^4)=108 is phase2 prior input not re-audited here.
4. **α(Q_H²)≥300 impossible** by θ²=299.5480391520896; α≤299; no new construction; baseline196/225.
5. **Period-7 θ:** our independent natural quotient gives3.31766720739416 not6.168585526; alpha3 and lifting arithmetic valid; wildcard theta/diagnostic not reproduced; if a different quotient intended, definition missing.
6. **H∩D4={0} ≠ injective π on D4:** degrees vary62–80; B4={0,±1,±2}^4 gives128 lines/2 orbits different family.
7. **No complete Θ(C7) proof; no finite-only Θ bound;** exact finite α(Q²)=21 phase9 and θ-tightness/H3 etc remain separate; corridor unchanged.

## 4. Bottom line
m=4: eight line orbits; six Lovász θ-tight (target17.307456172184565), five Schrijver θ′-tight; wildcard five mislabeled. α partial: exact10 for0012; exact15 for1123,1113,1112 (using retained α(C7^4)=108 upper); 14–15 for0123,1122,0112,0113; no16/17. New finite lift105 rate3.201<carried3.25884; no corridor movement. α(Q_H²)≥300 impossible (ceiling299.548). Period-7 natural quotient α=3 verified, lifting bound3.887790 valid, but θ=3.317667 not6.168585526, so wildcard negative theta-tightness diagnostic not reproduced. No complete proof of Θ(C7).
