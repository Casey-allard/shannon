# Diagnosis — what exactly would count as solving Θ(C₇)?

## 1. The object and the two possible solution shapes

`Θ(C7) = lim_{n→∞} α(C7^⊠n)^{1/n} = sup_n α(C7^⊠n)^{1/n}`.
The current certified state is approximately

`3.2588407547461085 ≤ Θ(C7) ≤ ϑ(C7) = 3.3176672073940954`.

A solution must do one of the following.

### A. Strict upper bound: exhibit a genuine all-`n` multiplicative bound below θ

Find a graph parameter `F` with all of:

1. normalization and closure: `F(G) ≥ α(G)` (or the required normalized version);
2. monotonicity under graph homomorphisms (or the relevant graph preorder);
3. submultiplicativity/multiplicativity: `F(G ⊠ H) ≤ F(G) F(H)`
   (equivalently `F(G^n) ≤ F(G)^n` suffices for Θ ≤ F(G));
4. a rigorous evaluation `F(C7) < ϑ(C7)`.

Then `Θ(C7) ≤ F(C7) < ϑ(C7)` closes the strict branch. The same can be done by a
tensor spectral point `φ`: define a `C7`-fitting tensor `T` (zero outside cliques,
nonzero diagonal) and prove

`α(C7^n) ≤ Q(T^{⊗n}) ≤ φ(T)^n`,

so `Θ(C7) ≤ φ(T) < ϑ(C7)`. The tensor must be *non-product/general*, not a
previously killed clique-graph tensor; the spectral point must be a genuine
restriction-monotone multiplicative functional.

### B. Matching lower bound: construct an asymptotic family reaching θ

Give independent sets `S_n ⊂ V(C7^⊠n)` with

`liminf α(C7^⊠n)^{1/n} ≥ ϑ(C7)`.

Such a family cannot come from a finite-level optimum alone. It must be a
recursively/arithmetically structured all-`n` construction, and its asymptotic
rate must be proved.

### C. A theorem identifying capacity with a computable quantity whose value is known

This is a variant of A/B (e.g. an equality theorem/property that collapses the gap).
It still must supply the missing evaluation or construction.

A finite `α(C7^d)` at one `d` or a finite-level SDP is insufficient for either A or B
without an all-`n` lift. Conversely, a finite negative screen (a proposed
inequality failing at small d) does **not** kill the underlying field unless the
proposal itself is falsified.

## 2. What the previous campaigns and the literature force us to confront

### Solid facts/barriers retained (read-only starting point)

- Lower records: d=6 M=1119/1120 are exact intermediate records (`rate < θ`).
  d10 M=134753 is the maximum verified d10 witness (equal prior BPZ), still 340
  short of the d10 baseline-beating integer 135093. d9=39652, d11=411232,
  d12=1352762 are intermediate only.
- An exact half-grid rounding lemma gives `M_torus(d) = α(C7^⊠d)`: continuous
  torus packings give no finite-d advantage.
- `ϑ(C7)=7cos(π/7)/(1+cos(π/7))≈3.3176672073940954`; the ordinary asymptotic
  spectral points, fractional Haemers families over tested finite fields,
  studied non-Lovász quantum functionals and (recorded) finite-level
  Schrijver/Lasserre refinements collapse back to values ≥ θ or finite-level
  only. A finite-level tightening without a submultiplicative closure cannot
  by itself bound Θ.
- **Corrected by Pod S Phase 0:** the inherited claim that a strict weighted-C5
  inequality `C(C5,P) < λ(C5,P)` implies Θ(C7)<θ is **not established as
  written**. The primary Step-19 inequalities are
  `Θ(C7)^5 ≥ Θ_w(H6)` and `Θ_w(P*) ≤ Θ_w(H6) ≤ 322+Θ_w(Q)`, both placing
  `Θ_w(P*)` on the lower-bound side. A new upper-bound reduction would be
  needed; the weighted-pentagon gap is an independent open question. The first
  fractional-Haemers type-refinement screen failed its uniform-C5 calibration.
- Track M: mixed Lovasz–Motzkin proportional-rank kernel; an all-d strict
  inequality at some ratio would settle the strict branch. No general closed
  obstruction known.
- Track T: a genuinely sub-partition-rank border/asymptotic-subrank tensor
  invariant `Q~ < pr~` on a non-tight/non-fitting `C7`-fitting tensor. This is
  a high-upside, currently undefined object.
- Track C1/SP/G2: a conditional all-n entropy architecture with a proved
  implication to Θ<θ; all hypotheses open.
- Track H: PSD sign-rank/box secant finite beat at n≤2; no all-n engine.
- Newest external lower-bound preprint (N. Abdul-Hadi, Dec 16 2026) reports
  Θ(C7)≥3.258840854198… from row-dependent substitutions. Treat as external
  report (data not independently re-certified here), not a solved value.
- Supplied “Arithmetic tensor geometry” (OpenAI, 104 pp) is a tensor-rank /
  wire-length arithmetic theory. It supplies existence of geometric spectral
  functionals and lower bounds on wire cost, but no evaluation on a
  non-product C7-fitting tensor. Its transfer is a live *construction* task,
  not an automatic theorem.

### Major explicit dead ends (do not restart as the same object)

- Local/LNS/SA/tabu polishing of d5 M367 or d6 M1120 inside the K5 Bragg frame.
- Pure/defected circulant or skew-circulant Bragg lattices in d6..9.
- Non-symmetric Haemers minrank on C7^2; single-copy CLP slice rank; Bukh–Cox k=2.
- Unreduced 4,957-variable CLARABEL K-lift with max-p objective.
- Finite-level-only SDP improvements quoted as Θ bounds without all-n closure.
- Claims from partial-MIP warm starts as "exact alpha" (HiGHS artifact; errata).

## 3. The exact breakthrough obligation (the missing bit)

**Important correction from Pod T (Phase 0):** "C7-fitting" in the phrase "zero
outside cliques" is only the closed clique-3-tensor sub-case. The live open
frontier is the larger sound pattern-fitting class (e.g. P3-star fitting: 63
support triples = 49 clique triples + 14 extra triples; P4 path has 189). Every
sound pair/triple property used below still holds, but the candidate tensor
must live in such a sound non-clique pattern class, not in the closed clique
tensor. See `runs/phase0/pod_t_tensor/ADDENDUM_T_FITTING.md`.

To reach a strict upper bound we need a **new monotone multiplicative graph
functional** or a **new tensor spectral point** evaluated at a proper
C7-fitting tensor. The currently missing object can be described one of these
ways (choose the most promising and make it rigorous):

1. A new element `φ ∈ Δ(graphs)` or `φ ∈ Δ(tensors)` with `φ(C7)<θ`, or a
   certified tensor restriction `D(M) ≤ T` whose spectral value is below θ.
2. A *new* reduction from a weighted-C5 spectral-point gap to Θ(C7)<θ
   (not supplied by the recorded letter/sandwich inequalities, whose direction
   is the opposite).
3. A submultiplicative inequality for a new entropy/type functional on C7/C5
   with a rigorous minimizer/duality proof (C1/SP/G2 architecture).
4. A nonconic invariant (PSD sign-rank, mixed LM proportional kernel,
   sub-partition-rank tensor subrank) with a proved all-n lower bound below θ.
5. An all-n recursive construction/equality proof reaching θ.

To reach the equality branch we need (5) or an equivalent structural theorem that
forces `Θ=θ`.

## 4. How the program should work

- **First invent, then check.** Do not start by asking an archive query that
  kills an idea; first state the mathematical object and its required laws.
  Then test C5/G27/small-d calibration and prior art.
- **One object at a time.** A lead is not a theme; it is a written definition,
  the law(s) it must satisfy, one exact finite evaluation, and one precise
  open lemma blocking it.
- **No finite numbers as final proof.** Any finite-level numerical gap is a
  laboratory datum until converted into an all-n monotone/multiplicative
  object or a valid tensor evaluation.
- **Adversarial verification is part of the team**, not a final formality.
  Every survivor is attacked by an independent verifier using exact/rational or
  certified intervals where possible.
- **Slow accumulation.** A useful session can leave a sharp conjecture, a
  proved small structural lemma, a calibrated new candidate, or a refuted
  subclass. Those are valuable bits; only a complete chain counts as solution.
