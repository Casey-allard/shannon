# Pod L — PHASE 4 POD REPORT

**Pod:** `c7-pod-l` + same five workers (`c7-l-w1`…`c7-l-w5`), headcount 6.
**Tree/task:** `tree-6be26c8968d658d3`, `task-66` (`solve-p4-l`).
**Phase-4 dir:** `runs/phase4/pod_l_lower/`.
**Full report:** `PHASE4_RESULTS.md`; blockers: `BLOCKER.md`; ledger:
`LEDGER.md`; roster: `ROSTER.json`; machine report: `POD_REPORT.json`.

---

## Executive verdict

`Θ(C7)` remains open; corridor unchanged
`3.2588407547461085 ≤ Θ(C7) ≤ θ(C7)=3.3176672073940954`.
Phase 4 proved a new rigorous finite bound:

```
21 ≤ α(Q²) ≤ 22   (was [21,23]);   α(G′)∈[20,21];   exact α(Q²) ∈ {21,22} open.
```

`Q=Q_{⟨(1,2,3)⟩}` (all eight `Q_H` are GL(2,7)-isomorphic),
`θ(Q)=θ(C7)³/7=5.216754752740535`, `θ(Q²)=θ(Q)²=27.214530150240957`.
No 22-set was found; no theta-rate family and no multiplicative upper bound
below `θ(Q)` were found; `Θ(Q)=θ(Q)` remains open. Pod V `c7-v-w1`
independently audited and **fully accepted** the `α(Q²)≤22` chain.

## The α(Q²) ≤ 22 proof chain

1. **Row-fibre integer relaxation** over all **1379 maximal cliques** of Q
   (49 size 8 + 1330 size 7): `m_x=|S_x|∈[0,4]`, `Σ_{x∈C}m_x≤4`; LP max
   24.5, integer max **23** (Pod V `c7-v-w5`; reproduced by lead/w3/w4/w5).
2. **All size-23 solutions are 0/1:** by vertex-transitivity of Aut(Q),
   `m_x≥2` for some x ⇒ after an automorphism `m_0≥2`; lead MILP gives
   `max Σm=22` under `m_0≥2` (`m_0≥3→19`, `m_0≥4→16`; `m_0≥0/1→23`).
   w3 independently: binary `z_x` with `2z_x≤m_x` at `Σm=23` has optimum 0.
   Hence every optimum is the indicator of a support `S0⊂Z7²`, `|S0|=23`,
   `|S0∩C|≤4` for every maximal clique `C`.
3. **Unique support orbit of size 147:** Aut(Q)=Z7²⋊C6 order294.
   Lead built the 147 distinct supports in the orbit of the representative
   `S0=(0,1,2,3,5,11,13,15,16,18,20,21,24,26,28,31,33,36,37,39,41,46,48)`,
   verified all satisfy clique constraints, added no-good cuts for all 147
   with binary `m`, `Σm=23` and clique constraints → **HiGHS infeasible**;
   w3 and Pod V reproduced (Pod V: 26.9 s, status2). w1's 78 enumerated
   supports all lie in this orbit (69 members contain0).
4. **No lift / no homomorphism:** a 0/1 code with row support S0 is a
   function `f:S0→Z7²`; for every edge `xx'` of `Q[S0]` (128 edges,
   degrees `(12^8,11^10,10^5)`, 204 triangles, 101 K4s),
   `f(x)−f(x')` must be one of the 22 allowed nonedge differences
   (`A=Z7²\(S∪{0})`); non-adjacent rows unconstrained. Exhaustive
   arc-consistency + MRV backtracking proves **no homomorphism**
   `Q[S0]→complement(Q)`: lead C++/Python **1128 nodes**, w3 **23 nodes**
   (WLOG `f(S0[0])=0`), w1 **24 nodes**, Pod V independent **23 nodes**.
   Aut(Q)-equivariance rules out all 147 supports.
5. Hence no size-23 code exists: **α(Q²)≤22**. Phase-3 verified 21-set
   gives **α(Q²)≥21**. Final **`21≤α(Q²)≤22`**.

## Other results

- **Finite defect (w3):** `δ₂≥1−22/27.21453015=0.1916083108`;
  `φ₂≥0.00421115351` via positive dual `μ_max2=1238.266…` (finite only).
- **θ(G′):** w2 built complete order-72 isotypic bases: 27 irreps
  (12×1d+15×2d), 1672 orthonormal columns, `max|BᴴB−I|=6.36e−14`,
  `Σd·m=1672`, `Σm²=42816`; 444,588 edges in 6,759 edge orbits.
  Matrix-free barrier only reached useless dual y≈1915; **no θ(G′) value**.
  Bounds stay `20≤α(G′)≤θ(G′)≤θ(Q²)=27.21453015`.
- **Theta-tightness:** no multiplicative upper bound below
  `θ(Q)=5.216754752740535`; θ, θ′, Delsarte LP all equal θ(Q); fractional
  Haemers `√21≤Θ(Q)≤H_f(Q)≤H(Q)≤χ_f(complement Q)=49/8=6.125`, no `d/s<5.21675`
  representation found. No theta-rate family; pure Q²-block product rate
  `√22=4.690416` if 22 (vs `√21=4.582575695`; `θ(Q)=5.216754753`).
- **Conditional (one-way only):** `Θ(Q)=θ(Q) ⇒ Θ(C7)=θ(C7)` (coset lift,
  `Θ(C7)≥(7Θ(Q))^{1/3}`); contrapositive `Θ(C7)<θ ⇒ Θ(Q)<θ(Q)`; converse
  NOT established.
- **Retraction retained:** Phase-3 lead `exact_alpha_q2_milp` invalid (fibre
  relaxation only; 24-set 76 conflicts) remains RETRACTED. Pod V note on w1
  `qh_rowlp.json` `lp_bound=23`: true LP=24.5, ILP opt=23; w1 corrected;
  not cited as LP.

## Deliverables (all present after harness restart)

Root: `PHASE4_RESULTS.md`, `BLOCKER.md`, `LEDGER.md`, `ROSTER.json`,
`POD_REPORT.md/json`. Members `members/c7-pod-l`, `c7-l-w1`…`c7-l-w5`: each
`README.md`, `submission.json`, `scripts/`, `outputs/`. No binaries, pycache,
or scratch files remain.

## Status

Phase 4 complete. **Open:** exact `α(Q²)∈{21,22}`; `Θ(Q)=θ(Q)`;
`θ(G′)` SDP; fractional Haemers/new multiplicative functional `<θ(Q)`;
theta-rate construction; uniform Fourier-defect gap. No finite-only Θ claim.
