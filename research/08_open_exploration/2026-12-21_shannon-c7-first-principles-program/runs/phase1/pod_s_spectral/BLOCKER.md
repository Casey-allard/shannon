# Pod S — Phase 1 BLOCKER (task-55, tree-6be26c8968d658d3)

Pod: `c7-pod-s`. All evidence is under `runs/phase1/pod_s_spectral/`; Phase-0
inputs are read-only. `θ=θ(C7)=3.3176672073940954`, `Θ=Θ(C7)≥3.2588407547461085`.

## A. Main candidate `F_2`: what is closed and what remains

`ρ_2` = level-2 Lasserre / degree-4 SOS bound on `α` (`las_2`; equals Stage-41
`Las_2^{signed}`, ≤ `Las_2^+` ≤ θ).

**Closed in Phase 1.**
- **H2 (cohomomorphism monotonicity) is PROVED** for all finite graphs (w1):
  `G≤_c H ⇔ hom(Ḡ→H̄)` implies `ρ_2(G)≤ρ_2(H)`, via degree-4 pseudo-distribution
  pushforward along the cohomomorphism (fibers cliques; `F_h=Σ_{g∈φ^{-1}(h)}x_g`;
  `ν(U)=μ(∏F_h)`; moment matrix `B M_μ B^T≽0`; objective preserved).
  Exhaustive: 28,594 ordered cohom pairs n≤6, zero violations; 58 structured
  pairs up to n=10, zero. (Correct order convention: `G≤_c H iff hom(Ḡ→H̄)`;
  the Phase-0/assignment parenthetical `hom Hbar→Gbar` was reversed.)
- **Supermultiplicativity is PROVED** (lead, w1, w2):
  `ρ_2(G⊠H)≥ρ_2(G)ρ_2(H)`. Hence `a_n=ρ_2(C7^{⊠n})^{1/n}` is nondecreasing and
  `F_2=lim a_n=sup a_n` exists (supermultiplicative Fekete), `F_2≥ρ_2` and
  `F_2≥Θ`; `F_2` is supermultiplicative, not a spectral point (needs the
  opposite/exact multiplicativity).
- `ρ_2≤θ` (level 1 = θ); exact rational certificates `ρ_2(C5)=2`,
  `ρ_2(C7)=3`; exact sandwich `ρ_2(C5²)=5` (so `R(C5,C5)=5/4`).

**Open Lemma A1 — H3 (bounded submultiplicativity).**

> Does there exist a finite constant `C` with
> `ρ_2(G⊠H) ≤ C ρ_2(G) ρ_2(H)` for all finite graphs `G,H`?

Facts: `C=1` is FALSE (`ρ_2(C5²)=5>4`); exact forced `C≥5/4`; observed ratios
`R(G,H)=ρ_2(G⊠H)/(ρ_2(G)ρ_2(H))`: `R(C5,C5)=5/4=1.25` exact,
`R(C5,C7)=7/6≈1.1667`, `R(C7,C7)∈[10/9=1.111, θ²/9=1.2229]`, `R=1` on all
pairs of graphs ≤4 vertices, `R(C5²,C5²)=1`; observed `sup R=1.25` over all
computed pairs. No unbounded-`R` sequence found. `R(G,H)≤d(G)d(H)` with
`d=θ/ρ_2`; `d` not evidently bounded (G27 1.5; Mycielski complements
`d=1.118→1.319`; Paley up to 1.374), but boundedness of `d` is neither proved
nor sufficient/necessary by itself.

**Falsifiers of H3:** an explicit graph pair/sequence with `R(G,H)` unbounded
(e.g. `ρ_2(C7^{2m})/ρ_2(C7^m)^2` growing like `(a_{2m}/a_m)^{2m}`).

**Why H3 alone does not settle `Θ(C7)`:** with `C≥5/4`, `n=1` gives
`F_2(C7)≤Cρ_2(C7)≥3.75>θ`; recorded level-2 `+` n=4 root `3.272087` gives
`(5/4)^{1/4}·3.272087=3.4598>θ`. Thresholds needed for a finite-level proof:
n=4 root `<3.137656`, n=8 `<3.226406`, n=10 `<3.244455`. Only asymptotic
control can work.

## B. Open Lemma A2 — the asymptotic strict-drop question (the actual Θ(C7) blocker)

**Lemma A2.** Either prove

```
liminf_{n→∞} ρ_2(C7^{⊠n})^{1/n} < θ(C7)      (B1)
```

with enough margin to absorb `C^{1/n}` in the H3 bound (equivalently an
exponential absolute deficit `ρ_2(C7^n) ≤ (cθ)^n` for infinitely many `n`, some
`c<1`; w4 relative-gap criterion), **or** prove

```
lim_n ρ_2(C7^{⊠n})^{1/n} = θ(C7)               (B2)
```

(which makes `F_2` useless as a strict engine).

**Evidence (w3).** Certified plain/signed brackets:
`ρ_2(C7²)∈[10.006281876,10.014761949]`,
`ρ_2(C7³)∈[34.052169405,34.113846976]`,
`ρ_2(C7⁴)∈[114.955024,116.705994]`; `α=3,10,33,108..114`;
`θ^n=3.3177,11.0069,36.5173,121.1522`.
Roots `a_n`: `3`, `[3.16327,3.16461]`, `[3.24127,3.24322]`,
`[3.27440,3.28680]`; `a_n/θ = .9043,.9537,.9773,.9888`; deficits
`θ−a_n=.31767,.15373,.07542,.03707` halve each step (ratios .484,.491,.491);
Aitken on last three `=3.318089` (overshoot θ); geometric fit ratio `.4993`.
**Verdict: (B1) is not plausible; data strongly indicate (B2).** This is
evidence, not proof.

**Scope caveat (w3).** The prior Bucket-27 fixed-level θ-tightness theorem
(`MASTER_OBSTRUCTION_MAP_2026-12-20.md:46`) is stated for the Terwilliger /
k-point hierarchy `θ_k` (weaker than `ρ_2`: `θ_3(C7²)=10.259283 > ρ_2(C7²)`),
so it does not directly prove `lim ρ_2(C7^n)^{1/n}=θ`; extending its
conditioning argument needs an extra lift (e.g. a lower bound on `ρ_2` of a
deleted-neighborhood graph), which is not verified here. The open ceiling is
`L_∞=θ`; Stage-41 `Las_2^+` is supermultiplicative with n=4 floor
`3.272088>3.2588407` and normalized ratio climbing `.9043→.9093→.9319→.9606`
for `n=1..4`.

## C. Alternative closures — no surviving strict engine (w4)

- General: for any `ρ≥α`, `F_liminf(G)=liminf ρ(G^{⊠n})^{1/n}≥Θ(G)` is a valid
  all-`n` upper bound without H2/H3.
- **Relative-gap criterion:** if `ρ≤f` for multiplicative `f` with `f(C7)=θ`,
  then `F_liminf(C7)=θ·liminf_n r_n^{1/n}` with `r_n=ρ(C7^n)/θ^n∈(0,1]`.
  Strict `<θ` requires `r_n≤c^n` infinitely often for some `c<1`; `r_n→1`
  (even subexponential deficit) gives `F=θ`.
- Finite pointwise min of θ-tight closures is θ-tight.
- Local redundancy: on `C7^n`, `n≥2`, the uniform theta optimizer density
  `(θ/7)^n≤(θ/7)²<1/3` (exact via `θ<10/3`) makes all odd-cycle inequalities
  `x(C)≤(|C|−1)/2` and clique inequalities `x(K)≤1` redundant for invariant
  convex `STAB⊆R⊆TH`; same for `C5^n` via `(√5/5)²=1/5<1/3`. Cuts bite only at
  n=1.
- `ρ_OC` odd-cycle-closed theta body: `ρ_OC(C5)=2`, `C7=3`,
  `ρ_OC(C7^n)=θ^n` for all `n≥2`, `G27=9`; closure exactly θ — killed.
  `ρ_clq` equals θ on tested graphs; `min(ρ_OC,H_f)` passes G27≤7 but closure
  θ — killed. `F_VSC`: VSC(C7²)=10.936722073, VSC(C7³)=36.512219220; roots
  `3,3.30707,3.31751`; relative gaps shrink 46×; no exponential deficit.
  Least-bad but evidence θ-tight.
- **Missing lemma for VSC closure:** prove `VSC(C7^n)≤(cθ)^n` infinitely often
  for some `c<1` (or prove `VSC(C7^n)/θ^n→1`).

## D. Remaining audit/convention reminders

- Correct cohom order: `G≤_c H ⇔ hom(Ḡ→H̄) ⇒ ρ(G)≤ρ(H)` for monotone upper
  bounds including `α` and `ρ_2`. (Phase-1 assignment and w2 phase0 README
  line 12 had the parenthetical reversed.)
- Weighted-C5 reduction audit from Phase 0 (`C(C5,P)<λ(C5,P) ⇒ Θ(C7)<θ` not
  established as recorded) is unaffected by Phase 1 and remains open.
- No unproved all-`n` claim is promoted to a Θ(C7) bound.

## E. Single most important blocker to carry forward

> **Prove or refute an asymptotic strict drop for a non-θ-dominated locally
> defined monotone relaxation: either exhibit `c<1` with
> `ρ(C7^{⊠n})≤(cθ)^n` infinitely often for some new `ρ` (equivalently a new
> all-`n` spectral point with `f(C7)<θ`), or prove `ρ_2(C7^{⊠n})^{1/n}→θ`
> (and similarly the VSC rate) to close the fixed-level closure line.**
> H2 and supermultiplicativity of `ρ_2` are settled; H3 remains open but cannot
> yield a strict drop at `C≥5/4` from finite data.
