# PHASE12_RESULTS.md — Pod A Round 12: Gibbs variational dual and rational interval B&B

**Pod:** `pod_a_algebraic` (`c7-pod-a`); same 6 roster.
**Timeline / task:** tree-6be26c8968d658d3 · shared `task-107` (`solve-p12-a`).
**Scope:** read `WILDCARD_IDEAS_2026-12-21.md`; test Gibbs variational dual
with local potentials for the u1 entropy floor (n=3 compare ln49) and/or
proof-carrying rational interval B&B for n=2 global certification; report
whether a finite certificate is possible.
**Directories:** `runs/phase12/pod_a_algebraic/agents/{lead,c7-a-w1..w5}/`.

## 0. Verdict

- **Gibbs variational dual with local potentials does NOT yield a lower-bound
  certificate for the entropy floor; the wildcard's proposed direction is
  wrong (flagged by w1 and w5).** For any potential f and `q_f∝e^{-f}`,
  ```
  D_f(p)=E_p[f]+logΣe^{-f}=H(p)+KL(p‖q_f) ≥ H(p),
  ```
  with equality at `f=−log p` (constant offset). Thus `D_f(p)` and
  `U_min(f)=logZ_f+min_{p∈P_n}E_p[f]` are **upper bounds** on min entropy;
  `U_min(f)<ln49` would exhibit a counterexample (some p with
  `H(p)≤D_f(p)<ln49`), but `U_min(f)≥ln49` gives **no lower certificate**.
  Maximizing over f/inner max only gives loose upper bounds. A genuine lower
  bound needs a different inequality.
- **w1 numerical test (n=3, u1, inner LP over P_3, HiGHS; alternating
  p-LP/f-L-BFGS):** best D found: translation-invariant 1-body `4.582913354`;
  2-body `4.710718805`; TI 1+2-body `4.622709863`; full local 1+2-body
  (non-TI) `4.573196464`; **all strictly above ln49=3.891820298**. No
  `D<ln49`, no counterexample. n=2 sanity: best D `3.00189–3.47355` > floor
  2.594546865. At the global hyperplane p_H (n=3, support49, H=ln49), **every
  local class including full12 gives D=ln343=5.8377304472** (gap ln7=1.94591;
  f=0 numerically optimal): finite-range local potentials are far from tight
  on p_H; nonlocal/global constraints are required. Full local 1+2-body is
  tight on sparse nonlinear/known points (p2 at .56; p2⊗p1) while TI is tight
  on p1³; no local class is tight on p_H. Conclusion: **finite local-potential
  Gibbs certificate for H≥ln49 is impossible in principle from this
  upper-bound inequality**; no finite certificate from this route.
- **Fourier-width wildcard lemma is REFUTED at n=3** (w3; vector checked by
  w5). Explicit LP vertex p (support125, constraint residual ~5e−12) has
  `R(p)=Σ_h c(h)²/(49 S_2²)<1` (w3 stored R=.424600; w5 recompute from the
  saved vector R=.3722) and `H2(q)>ln7` (w3 stored 2.802518; w5 recompute
  2.9342; both >1.94591). Rényi-2 uncertainty holds (`H2(p)+H2(q)≥ln7`) and
  the strong collision bound holds (`H2(p)=4.395> (2/3)·3ln7=3.8918`); only
  the Fourier-width sufficient condition fails. 120/120 random LP vertices
  have R<1 (0.372–0.497); 56 uniform hyperplane cosets attain R=1 (equality);
  uniform R=7; mixtures R≥4.93. w5 also finds H2(q)≤ln7 false on p1, p1², p2,
  p1³, p1×p2 with margins .138–.988. Note: w3's JSON notes saying "no
  counterexample" are inconsistent with its own saved vector; vector
  recomputation confirms R<1. Direct collision/entropy floors remain open.
- **Rational interval B&B for n=2 is valid but far too weak / impractical to
  close the gap (w2, audited by w5).** Exact-rational box bound:
  `p^T M p ≥ l^T M l + 2 min_{0≤d≤u−l, Σd=1−Σl}(Ml)^T d` via fractional
  knapsack (`M=W_s⊗W_s` entrywise nonnegative), best-first widest-coordinate
  midpoint splitting. With 60 nodes per s at .56/.58/.60, certified global
  LB is only **1/16=0.0625** at all three (gaps to exact candidates
  .028663/.029765/.030757; ~3.5 s total). Closing the ~1e−4 gap requires
  shrinking all ~49 coordinates; worst-case exponential; symmetry order392
  still high-dimensional. w5 reproduced LB=1/16 at 60 nodes, open boxes 12.
  **Finite certificate is logically possible but not practical with naive box
  B&B;** need tighter αBB/interval-Hessian bounds, exact rational K1/SOS
  certificate plus symmetry/face reduction, or support-orbit exclusion.
- **n=2 global optimality remains open; entropy gap remains open; no
  counterexample to H≥L_n+c n; corridor unchanged.** K1 brackets widths
  8.26e−5/.58 3.11e−4/.60 4.92e−4; w5 rational all-window LB
  .0908519569864053. No strict Θ(C7) bound; no finite-level Θ claim.

## 1. Gibbs variational dual — exact direction and numbers

`D_f(p)=E_p[f]+logZ_f=H(p)+KL(p‖q_f)≥H(p)`; equality at `f=−log p` up to
constant. For `P_n={p∈Δ_{7^n}: Fourier(p)=0 on B^n\{0\}}`, `B={0,±1,±2}`:
`U_min(f)=logZ_f+min_{p∈P_n}E_p[f]` ≥ min_{p∈P_n}H(p). Since the hyperplane
p_H (n=3) has H=ln49, min H≤ln49. If some local f had U_min(f)<ln49, that
would be a counterexample (some p with H≤D_f(p)<ln49); if inf over local f
equals ln49, that would certify min H=ln49 (squeeze); if >ln49, local
potentials are insufficient (inconclusive for lower bound). Observed w1
values (n=3): ti1 4.582913354, ti2 4.710718805, ti12 4.622709863, full12
4.573196464 — all >ln49; at p_H every class D=ln343=5.837730447 (f=0
optimal). Thus strict above → local terms insufficient; the Gibbs upper-bound
inequality cannot prove a lower floor. n=2 sanity values all >2.594547.

Known-point fixed-p local dual (min over f, w1): n2 p2 (.56,H=2.826457):
ti1 3.859198, ti2 3.888331, ti12 3.857287, full1 3.859198, full12=2.826457
(tight 1.3e−15). n3 p1³ (H=4.582913): ti1/ti12/full1/full12 tight.
n3 p2⊗p1 (H=4.354095): only full12 tight (TI gaps ~1.03–1.47). n3 p_H:
all classes D=ln343, gap ln7. This shows local/tensor factorization cannot
capture the global hyperplane constraint.

## 2. Fourier-width wildcard (w3, verified w5)

Equivalence: `H2(q)=−ln(Σ_ξ|\hat p(ξ)|^4/N²||p||²²)`; at n=3
`H2(q)≤ln7 ⇔ R(p)=Σ_h c(h)²/(49 S2²)≥1`, `c(h)=Σ_x p_xp_{x+h}`,
`S2=Σp²`. Explicit LP vertex (support125, residual ~5e−12): R<1 and
H2(q)>ln7, so the lemma is false; direct strong collision `S2≤7^{-2n/3}` still
holds on it (S2=.012337<1/49=.020408; H2(p)=4.395>3.8918). 120/120 random LP
vertices R<1; hyperplane cosets R=1 equality; uniform R=7; mixtures ≥4.93.
No finite enumeration certifies because quartic R≥1 is not convex; but since
counterexample exists, this route is dead. (w3 stored R=.4246/H2q=2.8025 vs
w5 recompute from vector R=.3722/H2q=2.9342; both violate; w3 notes
inconsistent—use vector recomputation.)

## 3. Rational interval B&B for n=2 (w2, audited w5)

Exact-rational method as above. 60-node budget: certified LB=1/16 at .56,
.58, .60; gaps .028663/.029765/.030757; ~3.5 s. Earlier K1 brackets:
[.09108036,.0911629981] (.56), [.09195460,.0922653877] (.58),
[.092765173,.0932570702] (.60); exact candidates remain upper bounds; no
global certificate. Finite certificate logically possible, not practical
with naive box B&B; needs αBB/interval-Hessian, rational K1/SOS K2 level, or
support-orbit enumeration.

## 4. Artifacts

Root: `PHASE12_RESULTS.md`, `PHASE12_BLOCKER.md`, `PHASE12_LEDGER.md`,
`ROSTER.json`, `POD_REPORT.md/json`, `STATUS.md`.
Members: `agents/{c7-a-w1..w5}/` (README/submission/scripts/outputs).

## Addendum — w4 late delivery (integrated; all six member dirs complete)

w4 README/submission/outputs (`phase12_gibbs_partial.json`) arrived after the
first close-out. Independent confirmation of the Gibbs direction: dual
`U(φ)=logZ(φ)−max_{P_n}E_pφ` is an UPPER bound on `min_{P_n}H`; `U<ln49`
would give an explicit counterexample `p*`; `U≥ln49` or `inf_local>ln49`
cannot prove `H≥ln49` (the latter is a local-potential insufficiency/duality
gap). **Non-invariant order-3 hyperplane indicator**
`φ_α=α·1_{x0+2x1+3x2=0}` gives
`U(α)=log(294+49e^α)−α → ln49` from above as α→∞ — nonlocal order-3
potentials approach the sharp value, but still cannot supply a lower
certificate (U is an upper bound; only U<ln49 refutes). Partial numbers:
n=2 TI1/TI2/noninv1 U=3.05527557, noninv2 U=3.00343816 (pstar support25);
n=3 TI1 U=4.58291335>ln49; other n=3 local orders pending at close-out.
Rational B&B over P3 (dim218) assessed impractical. No counterexample, no
proof. This does not change any verdict; all six member dirs are now complete.
