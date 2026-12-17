# OPERATION C₇ CRASH — PHASE 5: PIVOT TO THE ALL-N BOTTLENECK + NEW MECHANISM

**Opened:** 2026-12-16 ~23:55 ET · **Anchor:** origin/main 4ab9c35 (Phase 4 synthesis) · **No corridor move.**

## Why the pivot (accepted after Phase 4)
- K2 (corrected degree-8 SOS) failed to close the n=2 global-optimality gate: at .60, dual bound .09312228 vs candidate .093257070, gap ≥1.35e−4 (K1 .092765171, DNN .090851972). Stop the SOS degree ladder unless a cheaper certificate idea appears.
- A41-1 is closed: L₂≥3.27208497 unconditional; τ(2)=3 numerically; τ(3) blocked by a 15,444² complex block; τ=(2,3,≥3,≥3).
- All-n M1 (LC/P1) is now THE bottleneck: Φ_n≥0 (LC) ⇔ (log m_n)″≥0; sufficient Θ_n=2Var_p(h)−(Var−E)≥0; P1 block saturation (numerically n≤6); SP n≤5 computed; no counterexample, no proof.
- Bias dead, arithmetic tooth ≤1, Face-I O(C7) near-dead.

## Phase 5 assignments
### a) All-n LC / P1 inequality — try for a proof
1. **lc-proof (new)** — attack Φ_n≥0 / Θ_n≥0: reversible Markov chain spectral decomposition, Cauchy–Schwarz/Poincaré/Brascamp–Lieb/log-Sobolev, induction on n, tensor-power structure W_s^{⊗n}, general-graph theorems. Target: a clean sufficient inequality with a proof, or the exact missing lemma.
2. **m1-lc (continuation)** — continue from phase4: T-LC-5/7 evidence, CS criterion 2Var_p(h)²≥(Var−E)⟨u,Ku⟩; look for a stronger/easier sufficient condition; test its validity.
3. **p1-proof (new)** — prove P1 block saturation (even: p₂⊗p₂⊗…; odd: p₁⊗p₂⊗…), or reduce LC to P1; second-order is automatic; use KKT/tensor structure/entropy; find a counterexample if false.
4. **lc-adversary (new)** — try hard to refute LC / the CS inequality: n=5–8 searches, s near .62, random graphs / small graphs; determine whether LC is C7-specific; verify m1-lc numbers.

### b) New mechanism / θ-rank
5. **theta-rank (continuation)** — representation-reduced τ(3) idea: can the 15,444² block be avoided (quotient, low-rank, cutting plane, sparse SDP, exact dual)? Alternative routes to L₂<θ or to τ(n)≤2; or a conceptual reason L₂=θ. Also NT-4 type-Lasserre n=5 if a reduction exists.
6. **mechanism-hunter (new)** — post-K2 new-mechanism search: read all synthesis, no-go map; look for an unexploited fusion (compression/shifting, local-limit, equality-case, entropy/IT-GAP, quantum/NC, number theory, topology, other fields). 2–4 mechanism cards; concrete first test.
7. **proof-architect5 (new)** — write the exact missing lemma for LC/P1; reduce to one quantified obligation; check whether LC can be reduced to a finite computational check; formalise obligations.
8. **red-team5 (new)** — audit claims, verify numbers, attack LC/P1 evidence and any new mechanism.

## Rules
Wick CPU only (no RTX 4090); write only phase5/<seat>/README.md; no commits (lead integrates); tag [Proved]/[Numerical]/[Idea]/[Conjecture]/[Refuted]; use archive_search; claim team task → complete; message lead. No arbitrary caps. 
