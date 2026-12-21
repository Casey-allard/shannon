# Pod S — Phase 2 BLOCKER (task-61, tree-6be26c8968d658d3)

Pod `c7-pod-s`. Evidence under `runs/phase2/pod_s_spectral/`; prior phases read-only.
`θ=θ(C7)=3.3176672073940954`, `Θ=Θ(C7)≥3.2588407547461085`.

## B1. The central blocker: exponential absolute deficit / new non-θ-dominated invariant

By the Phase-1 relative-gap criterion (w4 phase1, reconfirmed): for any locally
defined upper bound `ρ≥α` with `ρ≤θ` pointwise,
`F_ρ(C7)=liminf_n ρ(C7^{⊠n})^{1/n}=θ·liminf_n r_n^{1/n}` with
`r_n=ρ(C7^{⊠n})/θ^n∈(0,1]`. A strict upper bound `<θ` requires an
**exponential absolute deficit**:

> `∃c<1, ∀n≥N: ρ(C7^{⊠n}) ≤ (cθ)^n`   (equivalently `r_n≤c^n` infinitely often).

Every candidate tested in Phases 0–2 has `r_n→1` (or fails validity/laws):
- fixed-level Lasserre `ρ_2` (a_n↑θ; deficits halve; Aitken overshoot);
- Terwilliger/ESH hierarchy (ESH k=3,4 = θ² on C7² exactly to solver tolerance);
- inertia bound `B_n^{1/n}→7>θ`; Schrijver θ′≈θ; Φ_box C7⁴ root 3.482>θ;
  VSC relative gaps shrink 46×; θ-body odd-cycle/clique closures exactly θ for
  n≥2; fractional clique cover/H_f 3.5>θ; G_p≥3.512.
**Missing lemma:** exhibit any genuinely new monotone (or at least
submultiplicative) upper bound `ρ` whose C7 tensor-power rate has an
exponential absolute deficit, or prove that this whole class is θ-tight.

## B2. Reflexive hom-density monomials (main new hypothesis) — exact obstruction + residual open question

Exact multiplicative data: `t(F,G^refl)=hom(F,G^refl)/n^{|V(F)|}` is exactly
strong-product multiplicative (`I+A_{G⊠H}=(I+A_G)⊗(I+A_H)`), all `e_F∈R`
monomials are exactly multiplicative, `t(F,K_n)=1`, edgeless
`t(F,K̄_m)=m^{-d_F}` (`d_F=|V(F)|-c(F)` for connected F).

Closed exact facts:
- positive-exponent monomials cannot satisfy `f≥α` on edgeless graphs (0 or 1);
- `f=1/t(K2,G^refl)` fails validity (C5 5/3<2, C7 7/3<3) and all single
  densities fail cohom monotonicity (`t(K2,C5)=3/5>3/7=t(K2,C7)` for C5≤_cC7);
- for all connected loopless `F` with ≤5 vertices,
  `hom(F,C7^refl)=(7/6)hom(F,C6^refl)` (exact); hence every such monomial with
  `f(C6)≥3` and edgeless exponent ≥1 has `f(C7)≥(7/6)·3=7/2=3.5`. LP over all
  38 such F on a 161-graph testbed has optimum `f(C7)=3.5` exactly (numerical
  LP; dual marginals only C6 and edgeless; nonunique ill-conditioned exponents;
  not an exact rational proof). Adding larger F drops finite-testbed LP to
  √10 or Θ_lo, but those extremal monomials are **falsified on disconnected
  graphs** (exact: `K2⊔K1⊔K1` f≈0.187<α=3; `P3⊔K1` f≈1.470<3; lead 9-F LP
  `K3⊔K1` ≈0.590<2) and by **cohom monotonicity failures on connected pairs**
  (`conn5_2→conn5_8`: 3.1799>2.5992; extended 4.1118>4.0000).

**Residual open question:** does any finite/infinite family of reflexive
hom-density monomials (or continuous multiplicative functional of the
reflexive hom-density profile) satisfy global validity `f≥α` and monotonicity
and achieve `f(C7)<θ`? Exact evidence says natural finite combos do not; no
proof eliminating all.

## B3. Asymmetric corner functor (strict-branch equivalent target)

Need a convex-corner functor `C_f` satisfying C1–C4 with
`C_f(C7)⊋TH(C7bar)`, `C_f(C7bar)⊊TH(C7)`, C5 tight. Exact obstructions found:
- K̄2 forcing: any C1+C3 corner functor has `C(K̄_m)=simplex`, `f(K̄_m)=m`;
  wrong-side corners (VP(G), TH(G), θ-antiblocker) killed.
- `C_λ(G)=conv(TH(Ḡ)∪λVP(G))`: lowering C7 requires λ>0.7033054214 but
  K̄2/C3 validity requires λ≤1/2 (exact gap 0.2033054); also product
  `f(C7)f(C7bar)≥7` fails and C7² gives 9.8<α=10.
- Tensor-root corners `D_k^A/D_k^B`: set-level strict enlargement exists on C5
  (`x=(0.8,0.4,0,0,0.4)∉TH(C5)` but `x⊗x∈TH(C5²)`), but convexity/C2-right/C3
  (A) and C2-left/C3 (B) unproved, and even if completed the vertex-transitive
  value is exactly θ for every k (never below). Missing: find a C1–C4 functor
  with genuine crossed enlargement; no candidate.

## B4. Weighted-type / weighted-C5

Formal: strict `C(C5,p*)<λ(C5,p*)` gives a new point only for the weighted
blow-up category; no C7 conclusion follows (Phase-0 audit), and any
`f≤θ` pointwise has `f(C7)=θ`. All 120 C5 types n≤4 have α=θ=θ′; first strict
finite separation θ′<θ at `H_5(U)` (`29.0018117<30`, α=25) but θ′ is not known
to satisfy P1–P4/G27 (θ′(G27)=9>7) and no asymptotic gap below λ is known.
`F_θ′` candidate live only finite-level; missing uniform-in-n
`θ′(H_n(P_n))≤exp(n(λ(P)−ε))` plus P2/additivity.

## B5. Minor/open items

- ESH k=5 on C7² not completed (5061 orbits); no evidence of improvement.
- LP optimum `f(C7)=3.5` is a numerical LP value with nonunique ill-conditioned
  minimizer, not an exact rational certificate.
- Solver tolerances: ESH/C7² probes exceed exact θ² by 2–3e-8 (noise);
  solver values below exact α or Θ_lo are noise; never promote finite values.

## Single most important blocker to carry forward

> **Find a genuinely new monotone (or at least submultiplicative) upper-bound
> invariant not dominated by θ whose C7 tensor-power rate exhibits an
> exponential absolute deficit `ρ(C7^n)≤(cθ)^n` infinitely often for some
> `c<1`; or prove that the fixed-level/local/θ-dominated closure class and
> the reflexive-monomial class are all θ-tight (or invalid).**
