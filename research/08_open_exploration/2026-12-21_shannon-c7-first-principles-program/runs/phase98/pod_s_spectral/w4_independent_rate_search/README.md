# Phase 98 / W4 — independent recurrence-rate bounds / alternative-A audit

**Worker:** `c7-pod-s/c7-s-w4` (solve-phase98, tree-6be26c8968d658d3)
**Write scope:** `runs/phase98/pod_s_spectral/w4_independent_rate_search/` only.
Recurrence-only; no Θ overclaim; no Phase92 invalid exact_dp used.

## 0. Bottom line — no strict lower rate below .04507545880914533 found

- Independent fixed-point audit from Phase97 q/coset tables:
  - **n21:** R0=.9468978101681138, Rmin=.946302473908208,
    delta=.000595336259905821, k*=13,q0=.4664292012952374,
    q1=.5797618105524005; independent bisection of H(p)=p gives
    **p*=.5260475418008435**, H(p*)-p*=1.1e-16,
    **rate=(R0-delta p*)/21 = `.04507545880914502`**
    (Phase97/98 target `.04507545880914533`, float roundoff).
  - **n12:** p*=.5260475418008437, rate
    `.046434984543479746` > n21; not rate-competitive.
- **Alternative A ideal lower bounds R_Amin/nA** (even granting p=1 ideal;
  from full/known coset spectra):
  - n3 `.0508302`, n6 `.0494746`, n9 `.0465517`, n12 Rmin
    `.5555363850341766` → `.0462947`, n15 `.0458323`, n18 `.0455638`,
    **all above target `.0450754588`** → cannot beat target rate even with
    ideal coset assignment.
  - **Only A=n21** has ideal `.946302473908208/21 = .045062022567` below
    target. So among alternative A factors with known coset spectra, only
    n21/n21-based towers can reach below target; n12/n15/n18/n9/n6/n3 are
    excluded by ideal rate bound.
- **Multi-coset n21 gain budget:** to beat λ=.04507545880914533 requires
  average block reward < R_req=λ*21=.946584634992052, gain above R0
  >`.000313175176061775`; equivalent effective probability on ±t*
  q_eff > `.52604754179156` =p*. Only two n21 cosets ±t* are below R0;
  all other cosets add positive loss, so any probability mass outside ±t*
  reduces the gain budget. Phase96 w2/PodE hyperplane bound reported
  rank≥2/multi-column excluded for original-eight sources; Phase97 w2
  rank1 multi-column search all best v coordinate-basis (no lower).
  **Our independent exhaustive rank≥2/multi-column U search over B
  coordinate patterns was not completed**; no lower rate found in completed
  audit; no claim of impossibility for arbitrary rank≥2.
- **Alternative improved A (n24new,n30new,n33new,n36new,n39new,n42new,
  n45new,n54new,n57new,n60new):** all baseline R_A0/nA > target (table
  JSON). Required coset gain to reach target ranges from .000331 for n42new
  (gain ratio0.56 δ21) up to .0174 for n45new; **their coset spectra were
  not computed here**, so not excluded—coverage limitation. No strict
  lower found in completed checks.
- **Mixed A sequence towers:** since n21 has strictly smallest rate among
  computed spectra and adding steps with higher rate cannot lower the
  asymptotic min below the minimum step rate, mixed sequences of known A
  factors do not beat n21 rate. Any unknown improved-A coset tower remains
  open.
- No Rphi≤0/counterexample; no finite-only Θ(C7) claim; recurrence is
  finite-cost heuristic bound, not global/asymptotic proof.

## 1. Files / timings

- [scripts/01_rate_bounds.py](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase98/pod_s_spectral/w4_independent_rate_search/scripts/01_rate_bounds.py>)
- [outputs/01_rate_bounds.json](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase98/pod_s_spectral/w4_independent_rate_search/outputs/01_rate_bounds.json>)
- [submission.md](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase98/pod_s_spectral/w4_independent_rate_search/submission.md>)
- [submission.json](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase98/pod_s_spectral/w4_independent_rate_search/submission.json>)

All prior dirs read-only; no git/installs/pycache/protected paths; no compiled binary.
