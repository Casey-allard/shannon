# w5_phase13_audit — Phase 13 submission to lead `c7-pod-s`

**Worker:** `c7-s-w5` · **task-110** · **tree-6be26c8968d658d3**
**Status:** **PARTIAL AUDIT — no full audit.** 9/14 theta LPs completed before timeout; remaining 5 recorded from w2/lead as unverified. Write scope only this directory.

## Deliverables
`README.md`, `submission.md`, `scripts/m5_cert.py`, `outputs/m5_cert.log`, `outputs/verify_phase13_audit.json`. (`m5_cert.json` not written because script timed out.)

## Independently completed
- **Lines/orbits:** 2801 projective lines, 2680 admissible, 14 orbits sizes [40,120,120,80,160,160,240,480,80,80,160,320,160,480]; matches lead.
- **Quotients:** 2401 cosets; S distinct cosets; no loop; completed reps connected; spectrum λ_k=Σ_{s∈S}ω^{k·s} checked (trace/Σλ²=N·deg); degrees 188,206,224,242,218,236,230,242,226 for the 9 completed reps.
- **Theta completed (9/14):**
  - `(0,0,0,1,2)`: deg188, θ=36.517283269184446=θ³, not tight.
  - `(0,0,1,1,2)`: deg206, θ=57.42037978587099, tight.
  - `(0,0,1,1,3)`: deg224, θ=54.996518237049145, not tight.
  - `(0,0,1,2,3)`: deg242, θ=57.42037978586734, tight.
  - `(0,1,1,1,2)`: deg218, θ=57.4203797858693, tight.
  - `(0,1,1,1,3)`: deg236, θ=57.42037978586726, tight.
  - `(0,1,1,2,2)`: deg230, θ=57.420379785866935, tight.
  - `(0,1,1,2,3)`: deg242, θ=57.42037978586717, tight.
  - `(1,1,1,1,2)`: deg226, θ=57.420379785868136, tight.
  - Target θ(C7)^5/7 =57.42037978586719.
- **Equality implication verified one-way:** H∩D5={0} makes fibres independent; coset lift gives Θ(C7)^5≥7Θ(Q_H) ⇒ Θ(Q_H)=θ(Q_H) ⇒ Θ(C7)=θ(C7); no converse.

## Unverified / recorded from lead-w2
- **Remaining 5 theta reps not independently computed.** w2/lead claim all14: 12 tight, exceptions `(0,0,0,1,2)=θ³` and `(0,0,1,1,3)=54.996518237`, consistent with our 9 but the other five are unverified worker claim.
- **w3 alpha:** ILS sizes reported `[28,37,37,36,38,36,37,36,38,36,36,37,37,37]`; witnesses zero-conflict/upper bounds NOT independently checked by w5.
- **w4 structured 2D results:** not audited by w5 at wrap.
- **Discrepancies:** none among completed checks; partial coverage clearly stated. No finite-only C7 claim.
