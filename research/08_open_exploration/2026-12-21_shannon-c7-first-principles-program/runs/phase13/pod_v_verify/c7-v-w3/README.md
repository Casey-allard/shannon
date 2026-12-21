# c7-v-w3 — Phase-13 independent adversarial audit: m4 α closures, m5/m6 theta-tight quotient screens, α(C7^4)=108 retraction

**Role:** direct worker `c7-v-w3` of Pod V (`c7-pod-v`). **Tree:** `tree-6be26c8968d658d3`. **Shared task:** `task-111`.
**Write scope:** `runs/phase13/pod_v_verify/c7-v-w3/` only (phase0–12 read-only). **Env:** pinned Python.

## FINAL STATUS
**NO complete proof of Θ(C7) or theta-tightness; corridor unchanged `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954`.**

## CRITICAL AUTHORITY CORRECTION
**α(C7^4)=108 is NOT exact.** Authority only **108≤α(C7^4)≤112** (Lean114). **Never use 108 as upper.** Phase12 exact15 for (1,1,1,3),(1,1,1,2) and upper15 for others via108 are INVALID/RETRACTED; my phase12 conditional-on-“retained108” claim superseded. Any independent m-set in Q_H lifts to7m words C7^4 ⇒ α(C7^4)≤112 gives m≤16; bare θ floor gives≤17.

### m4 α closures — direct, no108
- **Theta-tight exact:** (0,1,2,3) deg80 **α=14** (w3 HiGHS kOptimal14 upper14 gap0 128.3s); (1,1,2,2) deg76 **α=14** (w3 kOptimal14 347.4s); (1,1,1,3) deg78 **α=15** (w1 fixed-0 no16 MILP kInfeasible148.4s nodes5629 + verified15 witness); (1,1,1,2) deg72 **α=15** (w1 no16 kInfeasible244.9s nodes26301 + verified15 witness); (1,1,2,3) deg80 **α=15** (w3 kOptimal15 78.3s).
- **Only unresolved theta-tight rep:** (0,1,1,2) deg68 **14≤α≤16 OPEN** (verified14; w4 300s kTimeLimit incumbent14; upper16 via112, bare θ17; no no16 cert/no15/16 witness).
- **Non-tight exact:** (0,0,1,2) deg62 **α=10** (w4 kOptimal; I independently reran kOptimal10 witness valid); (0,1,1,3) deg74 **α=14** (w4 kOptimal14 120.3s valid witness; θ16.576864).
- No16-set found anywhere. **Ignore invalid:** Pod L lead `alpha_1_1_1_3.json` kOptimal size343 bad_pairs13377 (=all edges, buggy model); w1 `alpha_exact_phase13` log kOptimal alpha0 empty witness—invalid models, no α conclusion (w2 flags).

### m5 theta-tight quotient screen — VALID NEGATIVE
- F7^5: **2801 lines; 2680 admissible** (H∩D5={0}); 121 bad; signed-perm order3840; **14 orbits** sizes40,80×3,120×2,160×4,240,320,480×2. Independent enumeration matches Pod S lead.
- Q_H 2401 vertices, S=π(D5\{0}) distinct cosets; degrees **188,206,218,224,226,230,234,236,238,240,242,242,242,242**, simple symmetric; I independently matched all degrees.
- Target θ(C7)^5/7=**57.42037978586719** (θ^5=401.94265850107035). **12/14 θ-tight** within LP tol1e-8 (most1e-12,maxdev1.5e-9; numerical only): all except (0,0,0,1,2) θ=**36.517283269** (=θ³ numerically), (0,0,1,1,3) θ=**54.996518237**. Pod S w2 all14 LP; w5 m5_cert independently matched≥8. **Schrijver θ′ m5 NOT obtained; θ′-tight count OPEN.**
- α lower explicit verified ILS sets sizes **28–38** (R00 28,R01 37,R02 37,R03 36,R04 38,R05 36,R06 37,R07 36,R08 38,R09 36,R10 36,R11 37,R12 37,R13 37); upper floorθ 36(R00),54(R05),57(others). **Exact α open all14; no MILP.** Best certified ratio R00 .7668; others .627–.662; floor/θ .986–.993 so actual could be near1 but **not certified**; θ-tightness open; no promising candidate.

### m6/d2 structured screen — VALID NEGATIVE
- General lift equality valid any H≤F7^m dim d H∩Dm={0}: α^H(C7^{mn})=7^{dn}α(Q_H^n), Θ(C7)^m≥7^dΘ(Q_H); if θ(Q_H)=θ^m/7^d and Θ(Q_H)=θ(Q_H) then Θ(C7)=θ(C7). Target condition θ(Q_H)=θ^m/7^d necessary.
- m6d2 target θ^6/49=27.214530150. Only H3⊕H3 basis(1,2,3,0,0,0),(0,0,0,1,2,3) hits target: Q=Q3⊠Q3 2401 vertices |S|729 deg728; **α=21 exact** (old Q_H² phase9), ratio .7716 low. H2⊕H4 θ17.307<target. K49⊠C7² α/θ=.9085 close1 but θ11.0069 far below required27.2145; no promising quotient; θ-tightness open.

### Carried
- m4 θ unchanged: six Lovász θ-tight, five Schrijver θ′-tight; non-tight θ0012=11.006916,0113=16.576864; θ′0112=17.180196,θ′0113=15.367025.
- No new α(Q_H²); θ(Q_H)²=299.5480391520896 ⇒ α≤299; target≥300 impossible; product baseline196/225; true open. Old exact α(Q²)=21 finite carried. No finite-only Θ(C7) bound.

## Deliverables
- `submission.json` — 5 candidates, 7 errata/scope notes (CRITICAL RETRACTION noted).
- `submission.md` — full report.
- `scripts/`, `outputs/` — poll log + inherited phase12 audit receipts.

**Bottom line:** retract108; direct MILPs/no16 give m4 exact14 for theta-tight (0,1,2,3),(1,1,2,2); exact15 for (1,1,1,3),(1,1,1,2),(1,1,2,3); only (0,1,1,2) open14–16; non-tight0012=10,0113=14 exact. Invalid lead/w1 outputs ignored. m5 14 orbits,12/14 θ-tight numeric target57.42038, θ′ open, α28–38/upper36–57 exact open, ratios≤.7668—negative screen. m6 only H3⊕H3 θ target α21 ratio.77; close-ratio K49⊠C7² θ far below target. No theta-tightness/Θ(C7) proof; corridor unchanged.
