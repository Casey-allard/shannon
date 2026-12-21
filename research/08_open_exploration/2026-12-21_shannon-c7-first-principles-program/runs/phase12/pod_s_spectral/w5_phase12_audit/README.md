# w5_phase12_audit — Phase 12 independent certification of m=4 quotients Q_H

**Worker:** `c7-s-w5` · **task-105** · **tree-6be26c8968d658d3**
**Write scope:** only `runs/phase12/pod_s_spectral/w5_phase12_audit/`.

## Files
- `scripts/m4_cert.py` — independent enumeration of projective lines, independent lines/orbits, simple quotient graphs Q_H, degrees/connectivity/spectrum, Delsarte LP theta for all 8 reps, B4 check; writes `outputs/m4_cert.json`.
- `outputs/verify_phase12_audit.json` — consolidated audit, discrepancies, workers, equality implication; `pass:false` because memo/lead theta set count is wrong (computation passes).

## Key findings / discrepancy
- **Lines:** 400 projective lines in F7^4; **360 independent** (`H∩D4={0}`, D4={0,±1}^4 minus0); **8 signed-perm orbits** sizes `[24,32,32,32,48,48,48,96]`; matches w1/lead.
- **Degrees (corrected):** π not injective on D4 generally; simple quotient Cayley graph on 343 cosets has distinct S sizes/degrees:
  - (0,0,1,2):62; (0,1,1,2):68; (0,1,1,3):74; (0,1,2,3):80; (1,1,1,2):72; (1,1,1,3):78; (1,1,2,2):76; (1,1,2,3):80.
  All graphs symmetric/simple/connected; spectrum via characters k∈H⊥ matches eigvalsh ≤1.99e-13.
- **Theta(Delsarte LP) — SIX tight reps, not five:**
  - **θ-tight = θ(C7)^4/7 = 17.307456172184565:** `(0,1,1,2)`, `(0,1,2,3)`, `(1,1,1,2)`, `(1,1,1,3)`, `(1,1,2,2)`, `(1,1,2,3)`.
  - Non-tight: `(0,0,1,2)=11.006915699018`; `(0,1,1,3)=16.576864043046`.
  - **Memo/lead five-tight claim wrong**; lead's 17.180196128/15.367024989 for 0112/0113 not reproduced by w5 dual LP, w5 primal LP, w1, or w2. Lead bug: theta vs theta' mix (w2 theta_prime tight list has five excluding 0112) plus asymmetric LP missing sin constraints. w2 theta_tight_reps has six (includes 0112).
  - Cross-check: w5 primal Delsarte LP values (0,1,1,2)=17.307456172184637, (0,1,1,3)=16.576864043046218, (0,0,1,2)=11.006915699018148 match dual; w1 reports same six; full 343×343 theta SDP not run (abelian Cayley theta=LP by symmetrization).
- **B4 check:** B4={0,±1,±2}^4 size624 gives 128 independent lines / 2 orbits (reps (0,1,2,3),(1,1,2,3)); not intended family.
- **Equality implication:** `Theta(Q_H)=theta(Q_H) ⇒ Theta(C7)=theta(C7)` one-way verified via coset lift without injectivity of π on D4: H∩D4={0} makes fibres independent; preimage of independent set in Q_H^n has size 7^n|S| and is independent in C7^{4n}; Θ(C7)^4≥7Θ(Q_H).
- **Workers:** w1 agrees with w5 on six tight reps and all values; w2 agrees six theta-tight, five theta′-tight; w3 α witness A_0123 size14 independent_check true but MILP **time-limit** status (objective14, dual19, gap .357) — not exact alpha; no α certified exact here. No finite-only C7 claim.
