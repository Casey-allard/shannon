# w5_phase10_audit — Phase 10 submission to lead `c7-pod-s`

**Worker:** `c7-s-w5` · **task-97** · **tree-6be26c8968d658d3**
**Status:** complete; no blockers. Write scope only `runs/phase10/pod_s_spectral/w5_phase10_audit/`.

## Deliverables
`README.md`, `submission.md`; `scripts/copos_audit.py`; `outputs/copos_audit.json`, `outputs/verify_phase10_audit.json` + logs. Audit pass true with two flagged caveats.

## Findings
- **n=2 copositive S+N SDP:** A (25 rows: ones + cos/sin for one rep of nonzero B² pairs), N=49, m=25, rank25; b=e0; logic valid (`S⪰0,N≥0,S+N=−I−AᵀMA,bᵀMb=−c ⇒ ||p||²≤c` for p≥0,Ap=b).
- **At target:** SCS reports c=7^{-4/3}=0.0746797084 **infeasible**; c=0.09 infeasible; c=θ⁻²+1e-4 and c=1 optimal. CLARABEL fails (SolverError) at low c in lead's setup; lead script currently raises uncaught CLARABEL error before SCS fallback — flagged.
- **Minimal c:** SCS `0.0908519722814` optimal (bMb residual 9.5e-15, S min eig −1.9e-10, N min entry −1.6e-10); CLARABEL `0.0908519729058`. Equals **θ⁻²=0.0908519722822** within tolerance, above target by 0.0161723. S+N relaxation is only the weak θ⁻² level1/autocorrelation bound; **no collision proof**.
- **Unbounded/trivial warning:** literal **maximization** of c with bᵀMb=−c is unbounded: M=−λbbᵀ,S=0,N=−I+λ11ᵀ gives c=λ for any λ≥1 (λ=2 tested, C−N residual0). Use minimal feasible c, not max.
- **n=2/n=3 search:** Phase9 rechecked: 250 random n2 LP vertices maxcoll .0613628168<target .0746797084,minH2.912135>2.594547, all vertices full-rank; lead .0631731563; w2 .0613341677 (support25 rank25). n3 hyperplane exact collision1/49=target,H=ln49=target,Fourier residual9.4e-17,W³ residual1.0e-17,rank49 vertex; coset mixtures maxcoll .011823≤1/49,minH4.805≥ln49; lead sparse .014151<.020408,H4.452>3.8918. No counterexample.
- **w2/w3 lead-summary recorded:** w2 max-atom n2/n3 above targets, single-swap isolation, allowed hyperplanes 8 lines/0 planes; w3 max-atom entropy bound 2.40165 >L2 2.398524 but <(17/16)L2 2.548432; n3 p_H equality; no counterexample. (Not re-derived from scratch in urgent wrap.)
- **Flags:** literal max c unbounded/trivial; lead script uncaught CLARABEL error. No finite-only C7 claim; collision/weaker entropy-gap targets remain open.
