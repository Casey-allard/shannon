# Prior-art brief (Round 2, seat 9) — strip inequality, orthogonal-projection rank bounds, degree-4 NPA for α*

**Scope:** brief repo/web check only (R2 is squeeze); no new broad search. Full R1 prior art
is in `runs/round1/pod4_quantum_alpha/upper/agents/lq-p4u-w09/prior_art.md` (read-only).

## 1. Strip inequality `Tr V_{P_a} <= 3` / `S_a >= 1`

- No prior published or repository theorem with this exact statement for the
  entanglement-assisted protocol class was located in this brief check. It is a
  campaign-internal target arising from the Gap Lemma: for `V_Q=Σ_i A_i(Q)`,
  `d(Q)=Tr(H−V_Q)≥0`, `Σ_Q d(Q)=n²−4m`; target `D≥9` is exclusion of `D=5` for odd n≥7
  (R1 archive notes `2026-12-20_alpha-star-c7-sq-close/notes/gap_lemma.md`, and
  `SYNC_01.md` R2-5 order).
- Established around it: each `A_i^u` is PSD and `0≤A_i(Q)≤H`; pairwise orthogonal-support
  projections give `Tr V_Q ≤ Tr H=1` (the R1 proof `d(Q)≥0`). `V_Q≰H` is false for
  non-uniform H (explicit full m=2 protocol counterexample in R1 w06
  `notes/DEFINITIONS.md` and `outputs/clique.json`), so only the trace inequality is
  available. R1 proved `ψ(Q)=‖H^{1/2}−V_Q^{1/2}‖_2²≤d(Q)`, `Tr(R_Q)_±` bounds, and that
  the scalar relaxation allows `m=12,D=1`; `‖R_Q‖_1≤2d(Q)` is false (ratio ~16.97).
- R2 w08 strip searches (`outputs/strip_multimessage_refined.json`,
  `strip_multimessage_search.json`) are local numerical GS/FW-style probes: reported
  `objective_T≈3.2–12.05`, `sum_le_I_violation` 0.003–0.15, `orthogonality_max_abs`
  0.016–0.21 — i.e. constraints violated, **not** feasible protocols and **not**
  counterexamples to the strip inequality. R2 w07 log likewise "feasible False".
  Therefore the strip inequality remains open, with no counterexample produced in R2.

## 2. Orthogonal-projection rank bounds

- Standard linear algebra: a family of pairwise orthogonal orthogonal projections
  `P_1,…,P_k` on a d-dimensional space satisfies `Σ_i rank(P_i) ≤ d` (their ranges are
  orthogonal subspaces), equivalently `Σ_i Tr(P_i) ≤ d`. For projective quantum
  independence on `C7⊠C7` with `H=I/d`, clique effects `E_i(Q)=d A_i(Q)` are pairwise
  orthogonal projections, `Σ_i E_i(Q) ≼ I`, so `Tr V_Q ≤ Tr H` and indeed `R_Q≥0` in
  the projective/maximally-mixed case.
- The Rankin/orthogonal-projection bound does not directly transfer to general POVMs
  with non-uniform `H`: for PSD contractions `E_i(Q)` with `E_i(Q)E_j(Q)=0` one has
  `Σ_i E_i(Q) ≼ I` only if `H=I/d` (after conjugation by `H^{-1/2}` the products/effects
  need not stay PSD-contractions; R1 `gap_lemma.md` §3.2–3.3). The quantum independence
  number literature (Mančinska–Roberson `arXiv:1212.1724`, quantum homomorphisms/
  quantum independence `α_q`; Roberson projective rank) concerns this projective setting;
  no general-POVM strip/rank theorem for `α*(C7²)` was located.
- No exact counterexample to the R2 strip inequality appeared in repo or web search; the
  R2 numerical runs are infeasible local configurations only.

## 3. Degree-4 NPA for α* and bounds landscape

- NPA moment/localizing hierarchy: Navascués–Pironio–Acín, *A convergent hierarchy of
  semidefinite programs characterizing the set of quantum correlations*, New J. Phys.
  **10**, 073013 (2008), arXiv:0803.4290 — standard moment PSD and localizing PSD
  `L_P[w,w']=L(w*Pw')` for positive polynomials; convergent outer hierarchy.
  The R2 minimal K-lift is a **partial degree-4 localizer subcone** (K_i(Q0) only,
  no full degree≤2 moment matrix M_4), not the full degree-4 NPA hierarchy.
- Alpha* bounds established (R1 audit): `α*(C_n^{⊠2}) ≤ ϑ(C_n)^2` (Beigi,
  arXiv:1002.2488v2, PRA 82 010303(R) 2010; also Duan–Severini–Winter and the CLMW
  Schrijver variant, which collapses to ϑ on odd-cycle strong powers); for n=7
  `ϑ(C7)^2=11.006915699…` → integer ≤11. Classical lower bound 10 (Hales 1973).
  Projective `α_q(C7⊠C7)=10` (Roberson/Mančinska–Roberson+Hales) is not an α* bound.
- Mergen author-site Note Preprint (Dec 17/19 2026; 4-of-25-page preview; no public
  proof/Lean/code located in R1 audit) claims `α*(C_n^{⊠2}) ≤ (n²−9)/4` and
  `α*(C7⊠2)=10`; unverified, not refuted. Its "unitary Cauchy–Schwarz", "Powers–Størmer
  for generically indefinite clique remainders", and "odd-cycle trace-norm alternation"
  ingredients are the closest claimed prior art to the R2 Gap Lemma/strip route, but
  the preview has no proof/definitions.
- No published degree-4 NPA computation deciding `α*(C7⊠2)` was located in R1 or R2.
  R2 full degree-4 counts (w03): k=4,m=11 nonzero cyclic fourth-moment orbits **33,784**
  (zero 22,878); w03/w01 crosscheck reports full M4 free moments **31,809**, equality
  rank **2,364**, 20 M4 blocks max 1,592; R2 K-lift is much smaller (4,957 vars,
  22 blocks) but weaker.

## 4. Citations (used here)

- S. Beigi, arXiv:1002.2488v2 (2010), PRA 82, 010303(R).
- L. Mančinska, D. E. Roberson, *Quantum homomorphisms*, J. Combin. Theory Ser. B
  (2016), arXiv:1212.1724v2.
- M. Navascués, S. Pironio, A. Acín, NJP 10, 073013 (2008), arXiv:0803.4290.
- R. S. Hales, *Numerical invariants and the strong product of graphs*, JCTB 15
  (1973) 146–155 (as cited in R1 repo notes/Mergen preview).
- G. Mergen, author-site Note Preprints: *Entanglement-Assisted Zero-Error Capacity of
  Odd-Cycle Strong Products…* (Dec 17/19 2026) and *Tighter Bounds on the Smallest
  Superadditive Pair…* (Dec 15/19 2026) — unreviewed previews; see R1 `prior_art.md`
  for exact URLs and status.
