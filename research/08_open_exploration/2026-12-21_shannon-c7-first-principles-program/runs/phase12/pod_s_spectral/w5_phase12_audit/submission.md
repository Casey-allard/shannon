# w5_phase12_audit — Phase 12 submission to lead `c7-pod-s`

**Worker:** `c7-s-w5` · **task-105** · **tree-6be26c8968d658d3**
**Status:** complete; audit flags memo discrepancy. Write scope only `runs/phase12/pod_s_spectral/w5_phase12_audit/`.

## Deliverables
`README.md`, `submission.md`; `scripts/m4_cert.py`; `outputs/m4_cert.json`, `outputs/verify_phase12_audit.json` + logs. `computation_pass:true`, `pass:false` due theta-count discrepancy.

## Certified findings
- **400 projective lines, 360 independent (`H∩D4={0}`), 8 signed-perm orbits** sizes [24,32,32,32,48,48,48,96]; matches w1/lead.
- **Corrected degrees** (π not injective on D4): (0012)62, (0112)68, (0113)74, (0123)80, (1112)72, (1113)78, (1122)76, (1123)80; all simple/symmetric/connected; spectrum formula λ_k=Σ_{s∈S distinct}ω^{k·s} matches eigvalsh ≤1.99e-13.
- **Theta(Delsarte LP): SIX theta-tight reps, not five:**
  - tight (=θ(C7)^4/7=17.307456172184565): **(0,1,1,2), (0,1,2,3), (1,1,1,2), (1,1,1,3), (1,1,2,2), (1,1,2,3)**.
  - non-tight: **(0,0,1,2)=11.006915699018; (0,1,1,3)=16.576864043046**.
  - Lead/memo values 17.180196128 for 0112 and 15.367024989 for 0113 are wrong (not reproduced by w5 primal/dual LP, w1, or w2). Lead bug: theta vs theta' mix (w2 theta_prime_tight_reps has five excluding 0112) plus asymmetric LP missing sin constraints. w2 theta_tight_reps has six.
  - w5 primal Delsarte LP independently matched dual for 0112 (17.307456172184637), 0113 (16.576864043046218), 0012 (11.006915699018148). Full 343×343 theta SDP not run; abelian Cayley theta=LP by symmetrization.
- **B4 check:** B4={0,±1,±2}^4 gives 128 independent lines / 2 orbits [(0,1,2,3),(1,1,2,3)] — not intended family.
- **Equality implication one-way verified:** H∩D4={0} makes fibres independent; coset-lift preimage of independent set in Q_H^n has size 7^n|S| and is independent in C7^{4n}; Θ(C7)^4≥7Θ(Q_H) ⇒ if Θ(Q_H)=θ(Q_H), Θ(C7)=θ(C7). No converse claimed.
- **Workers:** w1 matches w5 six tight reps/all values; w2 six theta-tight/five theta′-tight; w3 α witness size14 independent_check true but MILP time-limit (objective14, dual19, gap.357) — not exact α; no finite-only C7 claim.
