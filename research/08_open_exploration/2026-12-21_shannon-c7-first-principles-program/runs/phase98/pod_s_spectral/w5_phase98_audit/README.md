# w5_phase98_audit — Phase 98 multi-coset/multi-column F2 recurrence audit (early: workers absent)

**Worker:** `c7-s-w5` · **task-355** · **tree-6be26c8968d658d3**
**Scope:** only `runs/phase98/pod_s_spectral/w5_phase98_audit/`.
**Status:** **early audit; `pass:false`, `audit_complete:false`, `core_checks_pass:true`.** Recurrence baseline recorded; no Phase98 worker outputs at audit time. **Recurrence-only; no Θ overclaim.**

## Phase97 recurrence baseline recorded
- **p*=.5260475418008436.**
- **n21 active k13:** q0=.4664292012952374,q1=.5797618105524005,R21(0)=.9468978101681192,delta21=.0005953362599038226; **rate=(R21(0)−delta21·p*)/21=.04507545880914537.** Ideal n21 min coset R21min=.9463024739082154 ⇒ **ideal rate .0450610701859**.
- **n12 rate .046434984543586**; R12(0)=.5590882802896152,R12min=.5555363850350365973.
- Any candidate rate **< .04507545880914533** requires exact Decimal and explicit K rank/D/hitting/weighted coset receipt; generalized F2 formula and self-consistent pmax fixed point must be verified. Structured coset spectra (n9,n6,n3,n24 etc where feasible) to audit.

## Pending
No Phase98 w1/w2/w3/w4 outputs present. Pass false; **recurrence-only; no finite-only Θ claim**.

## Early arithmetic flag
R21min=.9463024739082154 /21 = **.04506202256705788**, whereas assignment stated ideal ≈.0450610701859 (difference ~9.5e−7 rate). Baseline rate .04507545880914533 confirmed from formula. Treat ideal bound as **.04506202256705788** pending source clarification; flag likely typo/different R21min.

## Current SEMI-AUDIT — bounds real; n42 coset minimum below target rate but effective rate worse
- **w4 bounds real:** n21 rate .04507545880914502 (roundoff tie target),n12 .046434984543479746; alternative A ideals n3 .05083,n6 .04947,n9 .0465517,n12 .0462947,n15 .0458323,n18 .0455638 all>target; only n21 ideal .045062022567057526<target; improved A thresholds n42 closest; **rank≥2 multi-col not completed.**
- **w2 altA_bounds:** full spectra n3,n6,n9,n12,n15,n18,n24 min baseline no gain; n21 ideal .045062022567057526; **n42 structured coset min=1.892904489177364 at argmin{a_code0,b:minus}, rate_min=.045069154504222955 < target (.04507545880914533), beats_ideal True; BUT rate_eff_pstar=.04507587262524264 > target — needs effective low-coset probability p≥.5552415911466334 > p*=.52604754.** `full_spectrum_proved:true`, bounded other_b min1.893200284. **NOT a verified recurrence improvement; needs map raising effective p; clarify n42 spectrum validity/certification.**
- **w1:** B=n24new,A=n21 singlecol best j13,pmaxB .49685,Eff .9466020153,rate .04507628644>target; rank1 best no lower; rank1 pairs1656 bestEff .946746>single; general rank≥2 not completed; docs pending. **w2 docs pending; w3 fixing syntax.**
- **No verified recurrence rate <.04507545880914533.** Coverage partial; **recurrence-only; no Θ overclaim.** Semi-audit.

## FINAL SEMI-AUDIT — exact baseline rounding flag; no verified genuine lower recurrence rate
- **w3 exact flag:** exact single_rate=**.045075458809145327895…**, whereas given target .04507545880914533 is rounded; **baseline exact is below rounded target by2e−18 — roundoff only, NOT a genuine new rate.** Explicit B=n21 .0450762864 > B=n30new .0450759083 >; iid patterns worse except e0 tie; w3 docs fallback if needed.
- **w1 docs+summary:** B=n24new singlecol rate=.04507628644>target; rank1/dense/pair no lower; random rank≥2 higher Eff1.43–1.66; ideal rate .04506202257.
- **w2 docs complete:** n42 exact coset min1.892904489177364 at a0,bminus; ideal rate .0450691545042<target **but effective at p*=.0450758726252>target; requires effective p≥.5552415911466>p*=.52604754 — ideal-only lower bound, not feasible recurrence improvement**; full spectrum proved/bounded other_b min1.893200284; clarify certification. **n63 bound-only unconfirmed:** ideal .045066777 / effective .045073393. Other alternative A lower bounds>target.
- **w4 docs real; w2/w4 complete.** Coverage partial rank≥2 not exhaustive. **No verified genuine lower recurrence rate below exact baseline .045075458809145327895.** Recurrence-only; **no finite-only Θ claim**; semi-audit caveat.

## FINAL SEMI-AUDIT — exact baseline rounding flag; no verified genuine lower recurrence rate
- **w3 exact flag:** exact single_rate=**.045075458809145327895…**, whereas given target .04507545880914533 is rounded; **baseline exact is below rounded target by2e−18 — roundoff only, NOT a genuine new rate.** Explicit B=n21 .0450762864 > B=n30new .0450759083 >; iid patterns worse except e0 tie; w3 docs fallback if needed.
- **w1 docs+summary:** B=n24new singlecol rate=.04507628644>target; rank1/dense/pair no lower; random rank≥2 higher Eff1.43–1.66; ideal rate .04506202257.
- **w2 docs complete:** n42 exact coset min1.892904489177364 at a0,bminus; ideal rate .0450691545042<target **but effective at p*=.0450758726252>target; requires effective p≥.5552415911466>p*=.52604754 — ideal-only lower bound, not feasible recurrence improvement**; full spectrum proved/bounded other_b min1.893200284; clarify certification. **n63 bound-only unconfirmed:** ideal .045066777 / effective .045073393. Other alternative A lower bounds>target.
- **w4 docs real; w2/w4 complete.** Coverage partial rank≥2 not exhaustive. **No verified genuine lower recurrence rate below exact baseline .045075458809145327895.** Recurrence-only; **no finite-only Θ claim**; semi-audit caveat.
