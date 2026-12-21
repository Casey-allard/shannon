# w5_phase13_audit — Phase 13 PARTIAL independent audit of m=5 quotients

**Worker:** `c7-s-w5` · **task-110** · **tree-6be26c8968d658d3**
**Status:** **PARTIAL COVERAGE — no full audit.** `m5_cert.py` completed 9/14 theta LPs before timeout; `m5_cert.json` was not written. Values below are from `outputs/m5_cert.log` and recorded in `outputs/verify_phase13_audit.json`.

## Files
- `scripts/m5_cert.py` — line/orbit enumeration and per-rep quotient/theta certification (timed out after 9 reps).
- `outputs/m5_cert.log` — completed independent run up to 300 s timeout.
- `outputs/verify_phase13_audit.json` — audit with partial coverage and pass=true for completed checks, full_audit=false.

## Completed independent checks
- **Line enumeration/orbits:** 2801 projective lines in F7^5; **2680 admissible** (H∩D5={0}, 121 bad); **14 signed-permutation orbits** sizes `[40,120,120,80,160,160,240,480,80,80,160,320,160,480]`; matches lead.
- **Quotients built on 2401 cosets** with S=π(D5\{0}) distinct cosets; no loop, all completed reps connected; spectrum via λ_k=Σ_{s∈S}ω^{k·s}, k∈H⊥ (2401 characters); trace and Σλ²=N·deg checks; theta via Delsarte LP over characters.
- **Completed 9/14 reps and theta:**
  - `(0,0,0,1,2)`: orbit40, degree188, θ=**36.517283269184446** = θ(C7)^3, **not tight** (target57.42037978586719).
  - `(0,0,1,1,2)`: orbit120, degree206, θ=57.42037978587099, **tight** (diff +3.7e-12).
  - `(0,0,1,1,3)`: orbit120, degree224, θ=**54.996518237049145**, **not tight**.
  - `(0,0,1,2,3)`: orbit80, degree242, θ=57.42037978586734, tight.
  - `(0,1,1,1,2)`: orbit160, degree218, θ=57.4203797858693, tight.
  - `(0,1,1,1,3)`: orbit160, degree236, θ=57.42037978586726, tight.
  - `(0,1,1,2,2)`: orbit240, degree230, θ=57.420379785866935, tight.
  - `(0,1,1,2,3)`: orbit480, degree242, θ=57.42037978586717, tight.
  - `(1,1,1,1,2)`: orbit80, degree226, θ=57.420379785868136, tight.
- **Remaining 5 reps not independently computed by w5.** Lead reports w2 completed theta all14: **12 theta-tight**, exceptions exactly `(0,0,0,1,2)=36.517283269=θ³` and `(0,0,1,1,3)=54.996518237`; our completed 9 reps are consistent with this claim, but remaining five are recorded as unverified worker claim.
- **Equality implication one-way verified:** H∩D5={0} makes fibres independent; coset lift gives Θ(C7)^5≥7Θ(Q_H); hence Θ(Q_H)=θ(Q_H) ⇒ Θ(C7)=θ(C7). No converse claimed.
- **Worker outputs:** w2 theta all14 recorded from lead (not independently re-solved for remaining five); w3 ILS alpha sizes reported `[28,37,37,36,38,36,37,36,38,36,36,37,37,37]` but w3 witnesses/zero-conflict/upper bounds **not independently audited**; w4 structured 2D results **not audited** by w5 at wrap.
- **Discrepancies:** none among completed checks. No finite-only C7 claim.
