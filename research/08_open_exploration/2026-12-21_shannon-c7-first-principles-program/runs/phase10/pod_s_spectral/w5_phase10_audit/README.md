# w5_phase10_audit — Phase 10 independent audit (n=2 copositive S+N SDP)

**Worker:** `c7-s-w5` · **task-97** · **tree-6be26c8968d658d3**
**Write scope:** only `runs/phase10/pod_s_spectral/w5_phase10_audit/`.

## Files
- `scripts/copos_audit.py` — independent construction/feasibility/min-c audit of the n=2 S+N collision SDP; writes `outputs/copos_audit.json`.
- `outputs/verify_phase10_audit.json` — consolidated pass/discrepancies audit (also records n2/n3 search and w2/w3 lead-summary claims).
- `outputs/copos_audit.json` + logs.

## Certified findings
- **S+N setup:** A rows = ones + cos/sin for one rep of each nonzero pair in B²\{0}; N=49,m=25,rankA=25,b=e0; `Ap=b` on P₂. Logic `S⪰0,N≥0,S+N=−I−AᵀMA,bᵀMb=−c ⇒ ||p||²≤c` is valid.
- **Feasibility at target:** SCS reports `c=7^{-4/3}=0.0746797084` **infeasible**; c=0.09 also infeasible; c=θ⁻²+1e-4 and c=1 optimal (CLARABEL also optimal there; CLARABEL throws SolverError at low c in this setup). Lead script currently raises uncaught CLARABEL error before SCS fallback; flagged.
- **Minimal c (meaningful SDP bound):** SCS `c_min=0.0908519722814` (status optimal, bMb residual 9.5e-15, S min eig −1.9e-10, N min entry −1.6e-10); CLARABEL `0.0908519729058`. Both equal **θ⁻²=0.0908519722822** within solver tolerance (−8.6e-13/+6.2e-10), far above target (gap 0.0161723). So S+N relaxation is no stronger than the weak θ⁻² level1/autocorrelation bound; **no collision proof**.
- **Important audit flag:** literal **maximization** of c in bᵀMb=−c is **unbounded/trivial**: M=−λbbᵀ, S=0, N=−I+λ11ᵀ for any λ≥1 yields c=λ (C−N residual 0 at λ=2). The meaningful quantity is minimal feasible c.
- **Independent n2/n3 checks (Phase9, reconfirmed):** 250 random LP vertices n2 max collision 0.0613628168<0.0746797084, min H 2.912135>2.594547; all full-rank vertices. n2 lead max-collision 0.0631731563 (H2.901346); w2 max-collision 0.0613341677 (support25 rank25). n3 hyperplane exact: support49, collision 1/49=target, H=ln49=target, Fourier residual 9.4e-17, W³ residual1.0e-17, rank([A_S;1])=49 vertex. n3 coset mixtures maxcoll .011823≤1/49,minH4.805≥ln49; lead n3 sparse collision .014151<.020408, H4.452>3.8918. No counterexample.
- **Worker summary (lead wrap, recorded):** w2 max-atom bounds n2/n3 above targets; single-swap isolation; allowed hyperplanes 8 lines, 0 planes; w3 max-atom entropy bound 2.40165 >L2=2.398524 but <(17/16)L2=2.548432 (weaker than entropy-gap target); n3 p_H equality; no counterexample. (Their JSONs were not re-derived from scratch in urgent wrap.)
- **No finite-only C7 claim**; collision/entropy-gap targets remain open.
