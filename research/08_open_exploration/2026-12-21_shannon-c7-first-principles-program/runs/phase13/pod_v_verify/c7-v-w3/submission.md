# c7-v-w3 — Phase-13 independent adversarial audit: m=4 α closures, m=5/m=6 theta-tight quotient screens, and α(C7^4)=108 retraction

**Auditor:** `c7-pod-v/c7-v-w3` · tree `tree-6be26c8968d658d3` · shared task `task-111`
**Write scope:** `runs/phase13/pod_v_verify/c7-v-w3/` only; phase0–12 read-only. **Env:** pinned Python.
**Ledger:** [`submission.json`](submission.json) — 5 candidate verdicts, 7 errata/scope notes.

> ## FINAL ANSWER
> **NO complete proof of `Θ(C7)` or theta-tightness after Phase 13; corridor unchanged `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954`.**
>
> ## CRITICAL AUTHORITY CORRECTION
> **`α(C7^4)=108` is NOT exact. Authority: only `108 ≤ α(C7^4) ≤ 112` (Lean upper 114). Never use 108 as an upper bound.** Phase-12 claims of exact α=15 for `(1,1,1,3),(1,1,1,2)` and upper 15 for others via 108 are **INVALID/RETRACTED**; my phase-12 statement making them conditional on “retained 108” is superseded. Correct lift upper for `Q_H`: any m-set lifts to 7m words in `C7^4`; `α(C7^4)≤112` ⇒ `7m≤112` ⇒ **m≤16**; bare θ floor gives ≤17.
>
> ## m=4 α closures — direct results independent of 108
> - **Theta-tight (0,1,2,3) deg80: α=14 exact** — w3 own HiGHS `kOptimal`, incumbent14, upper14, gap0, 128.3 s.
> - **Theta-tight (1,1,2,2) deg76: α=14 exact** — w3 own HiGHS `kOptimal`, incumbent14, upper14, gap0, 347.4 s.
> - **Theta-tight (1,1,1,3) deg78: α=15 exact** — w1 fixed-0 feasibility “total≥16” MILP `kInfeasible` (148.4 s, nodes5629, no x) + verified15 witness.
> - **Theta-tight (1,1,1,2) deg72: α=15 exact** — w1 fixed-0 “total≥16” MILP `kInfeasible` (244.9 s, nodes26301, no x) + verified15 witness.
> - **Theta-tight (1,1,2,3) deg80: α=15 exact** — w3 own HiGHS `kOptimal`15 (78.3 s).
> - **Theta-tight (0,1,1,2) deg68 is the ONLY unresolved tight rep: `14 ≤ α ≤ 16` open** — verified14 lower; w4 300 s MILP `kTimeLimit` incumbent14; upper16 via `α(C7^4)≤112` (bare θ17); no no16 certificate, no15/16 witness.
> - Non-tight **(0,0,1,2) deg62: α=10 exact** (w4 `kOptimal`; I independently reran `kOptimal`10 witness valid). Non-tight **(0,1,1,3) deg74: α=14 exact** (w4 `kOptimal`14, 120.3 s, witness valid; θ=16.576864).
> - No 16-set found anywhere. **Ignore invalid outputs:** Pod L lead `alpha_1_1_1_3.json` reports `kOptimal size343` with `bad_pairs=13377` (=all edges) from a buggy model (w2 flags); w1 `alpha_exact_phase13` log reports `kOptimal alpha0` empty witness—invalid models, no α conclusion.
>
> ## m=5 theta-tight quotient screen — VALID NEGATIVE
> - `F7^5`: **2801 projective lines; 2680 admissible** (`H∩D5={0}`); **121 bad**; signed-perm order3840; **exactly 14 orbits** (sizes 40,80,80,80,120,120,160×4,240,320,480,480). Independently verified by my enumeration and Pod S lead.
> - Quotients `Q_H=Cay(F7^5/H,S)` on **2401 vertices**, `S=π(D5\{0})` distinct cosets, degrees **188,206,218,224,226,230,234,236,238,240,242,242,242,242**; simple symmetric. I independently reproduced all degrees.
> - **Target `θ(C7)^5/7=57.42037978586719`** (`θ^5=401.94265850107035`). **12 of 14 reps are Lovász θ-tight** within LP tolerance 1e-8 (most ~1e-12; max dev 1.5e-9; **numerical LP only**, no exact algebraic/rational cert): all except `(0,0,0,1,2)` θ=**36.517283269** (=θ³ numerically) and `(0,0,1,1,3)` θ=**54.996518237**. Pod S w2 all14 LP; w5 m5_cert independently matched ≥8 reps.
> - **Schrijver θ′ for m=5 NOT obtained** (dense/cut LP too slow at wrap); θ′-tight count OPEN.
> - **α m5:** explicit verified ILS independent sets sizes **28–38** (R00 28,R01 37,R02 37,R03 36,R04 38,R05 36,R06 37,R07 36,R08 38,R09 36,R10 36,R11 37,R12 37,R13 37); upper `⌊θ⌋`=36 (R00),54 (R05),57 (others). **Exact α open all14**; no MILP. Best certified lower ratio R00 `28/36.517=.7668`; others `.627–.662`; floor/θ=.986–.993 so actual could be near1 but **not certified**. No promising close-to1 certificate; θ-tightness open.
>
> ## m=6/d=2 structured screen — VALID NEGATIVE
> - General lift equality valid for any `H≤F7^m`, dim d, `H∩D_m={0}`: `α^H(C7^{mn})=7^{dn}α(Q_H^n)`, `Θ(C7)^m≥7^d Θ(Q_H)`; if `θ(Q_H)=θ^m/7^d` and `Θ(Q_H)=θ(Q_H)` then `Θ(C7)=θ(C7)` (contrapositive valid). Necessary target condition `θ(Q_H)=θ^m/7^d`.
> - m6,d2 target `θ^6/49=27.214530150`. Only structured candidate hitting target: `H3⊕H3` with basis `(1,2,3,0,0,0),(0,0,0,1,2,3)`; `Q=Q3⊠Q3`, 2401 vertices, |S|729, degree728; **α=21 exact** (old `Q_H²` exact phase9), ratio `21/27.21453=.7716` low.
> - `H2⊕H4`: θ=17.307<target. `K49⊠C7²`: α/θ=10/11.0069=.9085 close to1, but θ=11.0069 **far below required target 27.2145**—cannot force equality. No promising 2D quotient; θ-tightness open.

## 1. Verdicts

| id | claim | verdict |
|---|---|---|
| P13-M1 | m4 alpha closures | **VALID DIRECT/PARTIAL.** w3 kOptimal exact14 for (0,1,2,3),(1,1,2,2); w1 no16 kInfeasible for (1,1,1,3) [148.4s, nodes5629] and (1,1,1,2) [244.9s, nodes26301] + verified15 witnesses ⇒ exact15; w3 kOptimal15 for(1,1,2,3); only (0,1,1,2) 14–16 open. Non-tight (0,0,1,2)=10 exact (w4/our MILP), (0,1,1,3)=14 exact (w4 kOptimal120.3s). Ignore lead size343/w1 alpha0 invalid models. 108 retracted; upper16 via112. |
| P13-M2 | m5 theta-tight screen/alpha | **VALID NEGATIVE.** 2801 lines/2680 admissible/14 orbits; degrees188–242 verified; 12/14 θ-tight target57.42037978586719 numerical (dev≤1.5e-9); non-tight R00 36.517283269=θ³,R05 54.996518237; θ′ open. α lower28–38 verified, upper floors36/54/57, exact open; best ratio.7668, others≤.662; θ-tightness open. |
| P13-M3 | m6/d2 structured quotients/general lift | **VALID THEORY/NEGATIVE.** Lift equality general dim d valid; target θ^6/49=27.214530150; only H3⊕H3 hits target, α21 single exact old Q_H², ratio.7716; H2⊕H4 θ17.307<target; K49⊠C7² ratio.9085 but θ11.0069 far below target; no promising quotient; θ-tightness open. |
| P13-M4 | m4 θ/θ′ and α(Q_H²) carried | **VALID CARRIED/OPEN.** Six Lovász θ-tight, five θ′-tight unchanged; non-tight θ11.006916/16.576864; θ′0112=17.180196,θ′0113=15.367025. No new α(Q_H²); θ(Q_H)²=299.5480391520896 ⇒ α≤299, target≥300 impossible; product baseline196/225; true value open. |
| P13-M5 | Overall Θ(C7)/theta-tightness | **OPEN / NO PROOF.** One-way lift implication only; no Θ(Q_H)=θ(Q_H) proof for any tight m4/m5/m6 quotient; finite α exact does not settle asymptotic; no finite-only Θ(C7) bound; corridor unchanged; exact α(Q²)=21 old Q_H finite carried. |

## 2. Receipts in `outputs/` and sources
- `phase13_pods_poll.log`; inherited phase12 `audit_m4_theta`, `audit_m4_alpha` receipts.
- Pod L w1 `no16_1112.json`/`no16_1113.json` and `infeas_111*.txt`; w3 `alpha_quotients.json`/`phase13_final.json` and logs; w4 `deg74_result.json`/`deg68_result.json` (timeout); w2 README verification.
- Pod S `PHASE13_RESULTS.md`, w2 `01_theta_m5.json`/README, w3 `02_ils_m5.json`/`03_summary.json`/README, w4_lift_2d README/outputs, w5 m5_cert.log.

## 3. Errata / scope notes
1. **CRITICAL: α(C7^4)=108 not exact; authority 108≤α≤112 (Lean114).** Never use108 as upper; phase12 exact15/upper15 via108 invalid/retracted. Upper for Q_H=16 via112; bareθ17.
2. **Invalid α outputs:** lead alpha_1113 `kOptimal size343` all edges (buggy model); w1 alpha_exact_phase13 `kOptimal alpha0` empty witness—ignore; w2 flags.
3. **m4 final direct α:** exact14 (0,1,2,3),(1,1,2,2); exact15 (1,1,1,3),(1,1,1,2),(1,1,2,3); (0,1,1,2) only14–16 open. Non-tight (0,0,1,2)=10,(0,1,1,3)=14 exact. No16-set found.
4. **m5:** 12/14 θ-tight target57.42037978586719 numerical LP tolerance1e-8; θ′ not obtained; α lower28–38 verified, upper36/54/57, exact open; ratios≤.7668 certified; no near1 certified; θ-tightness open.
5. **m6:** only H3⊕H3 theta target27.2145, α21 ratio.7716; close-ratio K49⊠C7² theta11.0069 far below target; no promising quotient.
6. **α(Q_H²)≥300 impossible** (ceiling299.548); no new Q² construction; true open.
7. **No finite-only Θ(C7) bound; corridor unchanged; no Θ(Q_H)=θ proof.**

## 4. Bottom line
Phase13 retracts α(C7^4)=108; direct own-MILP/no16 certificates close m4 α: exact14 for theta-tight (0,1,2,3),(1,1,2,2); exact15 for (1,1,1,3),(1,1,1,2),(1,1,2,3); only theta-tight (0,1,1,2) remains14≤α≤16 open. Non-tight (0,0,1,2)=10,(0,1,1,3)=14 exact. Invalid lead/w1 alpha outputs ignored. m5: 14 orbits, 12/14 θ-tight target57.42037978586719 (numeric), θ′ open, α lower28–38/upper36–57 exact open, best ratio.7668—negative screening. m6 structured only H3⊕H3 theta target α21 ratio.77; close-ratio quotient theta far below target. No theta-tightness/Theta(C7) proof; corridor unchanged.
