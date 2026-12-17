# C7 DISCOVERY LAB — FIELD SCOUT: PROBABILITY / STATISTICAL PHYSICS

**Seat:** field-probability · 2026-12-17 · anchor: current working tree (no commit)  
**Corridor (unchanged):** 3.258840066218353 ≤ 3.2588407547461085 < Θ(C₇) ≤ θ := 3.3176672073940954.  
**Read:** SEAT_BRIEF; docs/REASSESSMENT_2026-12-17.md; PHASE5_SYNTHESIS.md; phase5 lc-proof, mechanism-hunter; phase2 rigidity-mechanism (E5); r6_branchA.md §A1.3–A1.4; Stage-30 R30-1; Step-22 stat_mech H22-008/H22-010; c7_frontier_v2/seminar2/field_fluid_pos1.md (Lee–Yang/Mayer kill); c7_new_math cycle29 (Pirogov–Sinai); seat memos fresh-eyes-a, fresh-eyes-b, cartographer; field-number-theory (skim).

## 0. One screen

1. **Sharp kill (requested by lead; independently confirmed): MH-1 `EXCH-θ` is vacuous.** The θ-optimal k-block laws are `S(C₇^⊠k) = {x/θ_k : x∈TH(C₇^⊠k), Σx = θ_k}` (r6_branchA.md:151–155, Thm A1.3(b)). For every vertex-transitive G, uniform ∈ S(G) (line 155); and x ∈ S(G) ⇒ x^{⊗k} ∈ S(G^⊠k) (line 256). Hence q_k := uniform on [7]^k is permutation-consistent and lies in P_k for every k: the consistency system is feasible at all k, and the implication `finite-k infeasibility ⇒ Θ<θ` can never fire. This deletes MH-1 / cartographer CAR-4 as a decision test; the Λ normalisation is no longer needed. (§1)
2. **LC is exactly a conditional-variance budget** (Proved identity, §2 FP-1):
   `Θ_n = 2Var_p(h) − (Var_q(a) − E_q[a]) = E_q[a] + Var_q(h) − E_q[Var_q(a|X)]`.
   The natural negative-dependence strengthening `E_q Var_q(a|X) ≤ E_q[a]` is **false** at the existing n=5 sparse500 KKT point (1.10739 > .97540); conditional p.g.f.s are not real-rooted (12/20 at n=2,.60); conditional log-concavity fails 4/20. A pointwise strengthening **CSB** (§FP-1) passes all 4 n=2 minimisers (110 support points) and is the new sufficient conjecture.
3. **No new engine from hard-core Gibbs / large deviations** after the two recorded kills (low-fugacity Mayer/Lee–Yang; high-fugacity Pirogov–Sinai; cavity/1RSB). I state the assumption a re-opening must break. The only net-new stat-mech inequality I record is FP-2: a second concavity in β=log(1/s), `g_n''(β)=nΛ_n−Φ_n≤0`, which is strictly stronger than LC and holds at all 10 phase-5 table points. FP-3 is a card that collapses under its own first check (conditional negative dependence is false).
4. **No corridor move. No all-n bound claimed.** No new multiplicative functional is produced, so W32.3 / G27 / G0 are not applicable; C₅ is not over-killed (nothing here asserts a bound).

---

## 1. Sharp kill — MH-1 `EXCH-θ` is vacuous  [Proved]

**Objects (r6_branchA Thm A1.3(b), lines 151–155).** For a graph G let
`Λ(G,q) = H(q) + max_{x∈TH(G)} Σ_v q_v log x_v = inf_{w>0}[log θ(G,w) − Σ_v q_v log w_v]`.
Then `max_q Λ(G,q) = log θ(G)`, attained exactly on
`S(G) = { x/θ(G) : x ∈ TH(G), Σ x = θ(G) }`.
E5 (block-Marton) says: if (1/n)log|C_n|→logθ then for every fixed k almost every k-block marginal q_B of a near-θ code lies in S(C₇^⊠k).

**MH-1** (phase5 mechanism-hunter §3, lines 59–71) read the implication backwards: Θ=θ ⇒ a consistent family q_k∈S(C₇^⊠k) exists (π_{k−1}q_k=q_{k−1}, permutation-invariant); if the finite-k system is infeasible then Θ<θ.

**Kill.** (i) Every vertex-transitive G has uniform ∈ S(G) (r6_branchA.md:155: the symmetrised optimal dual gives a unique uniform diagonal). (ii) For x∈S(G), x^{⊗k}∈S(G^⊠k) (r6_branchA.md:256: product TH points). Take G=C₇ and x=uniform. Then
`q_k = (1/7,…,1/7)^{⊗k} ∈ S(C₇^⊠k)   for every k`,
is permutation-invariant and consistent under coordinate deletion. Hence the consistency system is nonempty for every k; no finite-k SDP/LP of this form can prove Θ<θ. The lead (message) independently verified uniform ∈ S(C₇), S(C₇²) by CLARABEL and SCS feasibility; tensor multiplicativity gives all k. ∎

**What a genuine local-limit obstruction would need.** E5 is *saturated* by uniform^k, so any added necessary condition must be violated by uniform^k. Two tempting add-ons are not necessary:
- *entropy rate*: Shearer gives only H(q_k) ≥ k log θ for block marginals of a θ-tight code (from H(X^n) ≤ (n/k)H(q_k)); a limit can have H(q_k)>k logθ (uniform^k has k log7). So `h(q)→logθ` is not a consequence of E5; it cannot be imposed as a consistency constraint.
- *'code condition passes to the limit'*: block-average local limits do not retain the pairwise non-confusability condition (it is a finite-pair, global event).
Any real addition has to come from outside E5 (cf. E6 three-point sparsity, A1.4 pair-type window) — not from consistency alone.

**Nearest prior:** r6_branchA.md:151–155, 256; phase5/mechanism-hunter/README.md:59–71; seats/cartographer.md:52–58 (CAR-4).

---

## 2. Mechanism cards

### FP-1 — LC as a conditional-variance budget, and the negative dependence that does NOT suffice  [Proved identity; Numerical; Conjecture]

**Field / analogy source.** Probability: law of total variance; negative dependence / strongly Rayleigh / Lorentzian measures; self-bounding functions (Boucheron–Lugosi–Massart).

**Exact claim and quantifiers.** Fix n≥1 and s∈[u₁,.60]. Let p be a KKT (local or global) minimiser of m_n(s)=min_{p∈Δ} pᵀW_s^{⊗n}p, W_s=I+sA(C₇); m=pᵀW_s^{⊗n}p; q(x,y)=p_x p_y W_xy/m; a(x,y)=Σ_i 1[x_i∼_{C₇} y_i] (the conflict/adjacency count, a∈{0,…,n}); h(x)=E_q[a|X=x]; E=E_q[a]; Var=Var_q(a); Vh=Var_p(h). Then, exactly,

    Var = E_q[Var_q(a|X)] + Vh ,
    **Θ_n := 2Vh − (Var−E) = E_q[a] + Var_q(h) − E_q[Var_q(a|X)]**       (★)

Hence L1 (Θ_n≥0) ⇔ `E_q Var_q(a|X) ≤ E_q[a] + Var_q(h)`; and every proof of L1 is a proof of (★). [Derivation: substitute Var=Vh+EVar(x); this is lc-proof §3(c)'s identity in variance-decomposition form. Exact, no approximation.]

**Old no-go escaped; hidden assumption named.** lc-proof §4.4: "negative-association/FKG signs are not available: p is not a product and both signs of individual Cov occur". (★) says the right object is a *conditional* variance budget, not an association sign; no independence or FKG input is available (or used).

**New facts (this seat; n=2 numbers independently recomputed by projected gradient, matching lc-proof §6 to 1e−10: m=.09325707017, E=.2998087542, Var−E=.0163384787, Vh=.0936715720, Kuu=.0488603340, Θ=.1710046653, C1=.26062714).**
- **Conditional negative association (CNA) is FALSE.** CNA is the natural strengthening `E_q Var_q(a|X) ≤ E_q[a]` (⇒ L1 trivially, since Vh≥0). At the n=5 sparse500 plateau point, s=.60: E=.97540, Var−E=.43657 ⇒ Var=1.41197, Vh=.30458 ⇒ EVar=1.10739 > E=.97540 (violation .13199). [Numerical, arithmetic from lc-proof §6 table row.]
- **No conditional Poisson–binomial.** At n=2,.60, the conditional p.g.f. Σ_y P(y|x) z^{a(x,y)} has a non-real root at 12 of the 20 support points (n=2,.58: 12/20; .56: 13/21; u₁ full-support minimiser: 21/49). Real-rootedness (⇒ Poisson–binomial ⇒ Var≤E) is false conditionally.
- **Conditional log-concavity fails** (pr₁²<pr₀pr₂) at 4/20 at n=2,.60 (16/20 hold); .58 16/20; .56 16/21; u₁ 44/49.
- **New sufficient conjecture CSB (conditional self-bounding):** for every x∈supp p,
      **Var_q(a|X=x) ≤ E_q[a|X=x] + (h(x)−E)² .**        (CSB)
  Averaging over x gives (★) exactly. [Numerical, n=2] CSB has 0 violations at every one of the 110 support points tested: s=u₁ (a full-support minimiser, 49 pts), .56 (21), .58 (20), .60 (20); worst slack (rhs−lhs) = −.0747, −.0373, −.0409, −.0478 respectively. The n=5 sparse500 vector was not re-evaluated pointwise (p lived in wick /tmp); its CNA failure is the one warning.

**Closure shape.** S (all-n sequence bound): (★) for all n,s at every KKT point ⇒ Φ_n≥0 ⇒ LC; via the Phase-5 architecture this is the all-n half of (O). The endpoint deficit Δ_n(s₀)≥c remains a separate open input.

**Nearest prior / archive search.** lc-proof §1–3 (identity, hierarchy C_m, variance forms) and §4.4 ("negative-dependence/Lorentzian proof still missing"); m1-lc §3. Archive searches `self-bounding` (1 unrelated hit), `variance decomposition conditional` (only the phase-5 ANOVA erratum). The CNA counterexample, conditional-pgf count and CSB are new.

**First decisive test (cheap, calibration, expected).** Re-evaluate CSB at the saved n=5 plateau minimisers (dir1, sparse500) and at the n=3 33-code branch, s=.60 (regenerate p by projected gradient from the published supports). Expected: CSB survives → a new sufficient lemma to attack; or breaks pointwise while (★) survives. **Kill:** any KKT point with a single x violating CSB (then only averaged (★) remains); also kill CSB if it holds for arbitrary p (then it is a trivial inequality, look for a direct proof).
**Tags.** [Proved identity] [Numerical] [Conjecture].

---

### FP-2 — Quenched Hamming log-mgf: a second concavity in β=log(1/s)  [Idea; Numerical]

**Field / analogy source.** Large deviations / thermodynamic formalism: the log-moment generating function (pressure) of the conflict count D, and its Legendre-dual rate function.

**Exact claim and quantifiers.** Put β=log(1/s) (so s∈[u₁,.60] ↔ β∈[log(1/.60), log(1/u₁)]=[.5108,.5889]) and
   `g_n(β) := log m_n(e^{−β})`.
By the envelope theorem (R30-1): g_n'(β) = −E_q[a] = −nΛ_n(s), where Λ_n(s)=E_q[a]/n∈[0,1] is the Hamming-weighted conflict share. Differentiating again (phase-5 envelope identity `(log m_n)''=−Φ_n/s²`):
   **g_n''(β) = nΛ_n(s) − Φ_n(s) .**
The new numerically-intact inequality is `g_n''(β) ≤ 0` (equivalently Φ_n ≥ Λ_n = E_q[a]/n) at all 10 phase-5 interior table points — strictly stronger than LC (Φ_n≥0). Boundary caveat: this seat's s=u₁ minimiser is singular (K has 24 zero eigenvalues, = nullity of W_{u₁}^{⊗2} since W_{u₁} has 2 zero eigenvalues; they carry Σc_j²=Vh=.026158), so ⟨u,K^{-1}u⟩ and Φ are undefined there; it is not a counterexample and was excluded from the 10 points. Check at the 10 phase-5 table points (Λ=E/n vs Φ): n=1 (.56,.58,.60): .2338/.2713, .2322/.2877, .2300/.3050; n=2 u₁: .1940/2.455; .56 .1834/3.042; .58 .1647/1.074; .60 .1499/1.313; n=5 dir1 .2041/2.715, sparse500 .1951/3.623, product .1659/2.930. All negative. (At s=u₁ the minimiser is non-unique: the lc-proof table row (.38807/.2.455) is one face point and the uniform minimiser (E=1.052095, Vh=0, Θ=.553452) is another; both satisfy Φ≥Λ. This seat's u₁ point (E=.966851, Vh=.026158, Θ=.459671) is singular for K, Φ undefined, excluded.) [Numerical]

**Why it could be a mechanism.** β is the inverse temperature conjugate to the Hamming conflict count D=−log W_s. For fixed p the cgf log E_{p×p}[e^{−βD}] is convex in β — so the 'first-order' large-deviation inequality points the wrong way; only after minimising over p (the equilibrium) do we see concavity. A proof would be a 'quenched second law' / stability statement about the minimiser p_s (uses the KKT condition, which fixed-p arguments cannot). Note g_n''≤0 is *stronger* than LC; a proof would give LC a fortiori.

**Old no-go escaped; assumption broken.** Every prior entropy argument was linear/one-copy (entropy/SDPI closed at the linear level); this is a curvature inequality for the equilibrium object, not a relaxation. It is not a re-run of the LC spectral hierarchy (that is in s, not β; neither implies the other algebraically).

**Closure shape.** S (all-n inequality = LC a fortiori).

**Nearest prior / archive search:** R30-1 (Stage 30 beat2 BEAT2_ADVERSARIAL_REPAIR.md:37–46); phase5 envelope identity. No archive hit for concavity in log s / 'quenched cgf' concavity.

**First decisive test.** Evaluate Φ_n−Λ_n at the n=3 33-code branch .60 and at n=5 dir1/sparse500 (Φ, E listed). Expected negative. Also test whether `g_n''≤0` is implied by the *conjectured general-graph LC* on some other graph (if a graph which violates the β-inequality but satisfies LC exists, the two programmes separate). **Kill:** any KKT point with Φ_n<Λ_n. **Tags.** [Idea][Numerical].

---

### FP-3 — Conditional negative dependence / conditional real-rootedness as the proof engine for LC  [Refuted]

**Field / analogy source.** Negative dependence theory: strongly Rayleigh / real-stable polynomials, Poisson-binomial (ultra log-concave) laws, and the classical fact Var(a|X)≤E[a|X] for a Bernoulli sum (a conditional Poisson-binomial would give CNA and hence L1).

**Claim (candidate).** For every n,s and every KKT minimiser p: (a) `E_q Var(a|X) ≤ E_q[a]` (CNA), or (b) for every x the conditional pgf of a given X is real-rooted; either implies Θ_n≥0 (hence LC).

**Collapsed under first check.** (a) false at n=5 sparse500 s=.60: E=.97540, Var=1.41197, Vh=.30458 ⇒ E Var(a|X)=1.10739 > .97540. (b) false: 12/20 conditional pgfs at n=2,.60 have a non-real root; conditional log-concavity itself fails 4/20. **So no ordinary negative-dependence route can prove L1.** The only surviving conditional inequality is the weaker (★) / CSB of FP-1, which needs the positive `+Var_q(h)` term.

**What the refutation teaches (keep).** The correct inequality is not an association sign but a variance budget with an 'environment' term; any proof must use the KKT equilibrium in an essential way (a randomly fixed support/support-formula fails: lc-proof §4.2).

**Tags.** [Refuted]. **Nearest prior:** lc-proof §4.4 ("both signs of individual Cov occur"); m1-lc §3(c); archive `negative dependence`, `Lorentzian` (cycle4 Lorentzian non-obstruction), `strongly Rayleigh` (only entropy-mechanism hits).

---

## 3. Doors checked (short; no new inequality)

- **de Finetti exchangeable local limit (would-be repair of MH-1).** An exchangeable consistent family is a mixture of iid laws. It cannot be constrained by 'entropy rate = logθ' (not a consequence; uniform^k∈P_k all k; Shearer gives only H(q_k)≥klogθ). No contradiction. This is why MH-1 cannot be revived by adding exchangeability/entropy: the extra condition would be a new hypothesis, not a theorem.
- **Hard-core Gibbs.** Z_n(λ)=Σ_{C indep}λ^{|C|}. Recorded kills: (i) low-fugacity Mayer/Lee–Yang radius ~3^{−n}, signal in the high-fugacity crystal phase (c7_frontier_v2/seminar2/field_fluid_pos1.md:52–54); (ii) high-fugacity Pirogov–Sinai zero-free disk collapses n=1→n=2 (c7_new_math/cycle29/packing/cycle29_packing.md, Thm P29.1); cavity/1RSB sealed (D7-1/2; H22-008). Re-opening would need a new cluster-expansion object in the exponential-activity scale — I did not find one. I also record the tautologies: `D(q_s‖p_s⊗p_s) = E_q log W_s − log m_n = nΛ_n(s) log s − log m_n` (so the Gibbs variational identity is just a rewrite), and `Θ = lim_n (log Z_n(λ))^{1/n}` for fixed λ is the same statement as α_n^{1/n}→Θ (sandwich), not a new bound.
- **Information percolation / witness set.** With W(x,y)={i: x_i−y_i∈{±2,±3}} nonempty for x≠y, first-witness counting is 7^n (MH-4, already refuted). No additive information-percolation inequality found that the 'weak' pair statistics do not already satisfy (MH-4: pair type histogram indistinguishable from random at n=5).
- **Local-limit/3-point sparsity (E6).** E6 is a counting ('Sidon-like') statement, not a property of fixed-k marginals; I found no way to phrase it as a distributional consistency condition.

## 4. Falsifier I would run first

Recompute CSB pointwise on the two n=5 plateau minimiser vectors and on the n=3 33-code branch (s=.60). It costs one projected-gradient run each (49/343-dim), uses the one existing CNA counterexample as the natural place for a boundary, and decides whether FP-1's new sufficient inequality is alive. Second (if negative): evaluate Φ_n−Λ_n at those same points to test FP-2.

## 5. Why this is not a re-run

- MH-1 vacuity is a proof that the proposed finite-k test can never fire (not a re-run of it); it removes CAR-4 from the tournament.
- FP-1 does not re-run LC numerics; it writes L1 in its exact probability form, kills the natural negative-dependence version with arithmetically forced numbers, and proposes CSB (new; all n=2 support points pass).
- FP-2 is an inequality in β=log(1/s) never recorded (Φ_n≥Λ_n), strictly stronger than LC and numerically intact at all 10 phase-5 table points.
- All hard-core/large-deviation doors named are cited with the assumption their kill used; no killed family is re-run.

## 6. Fusion / adversarial notes (read: fresh-eyes-a, fresh-eyes-b, cartographer)

- **Adversarial to cartographer CAR-4 (and mechanism-hunter MH-1):** dead by §1. Uniform^k is a consistent θ-design; do not spend a compute round on the k=2 consistency SDP (`q₂∈P₂` is nonempty).
- **Adversarial to fresh-eyes-a #10 / cartographer CAR-3 (collision-probability inequality).** As stated ("for μ supported on an independent set, Σ_x μ(x)² ≥ θ^{−n}"), the inequality is a tautology: Σμ² ≥ 1/|supp μ| ≥ 1/α_n ≥ θ^{−n} by Cauchy–Schwarz + the (known) finite bound α_n<θ^n. It cannot prove the bound; only a *quantitative* inequality valid on a larger class (e.g. all μ with μ^T W_s^{⊗n} μ small) has content (that is exactly LC/FP-1).
- **Fusion with fresh-eyes-b #7 (independence-polynomial zeros) and fresh-eyes-a #8 (hard-core cavity/1RSB):** these are the two stat-mech doors recorded closed in §3 (Lee–Yang/Mayer; Pirogov–Sinai, H22-008, D7-1/2). Do not re-open without the named assumption breaking. My FP-2 is the only stat-mech object I can carry forward.
- **Fusion with fresh-eyes-a #11 (stationary zero-error source) / fresh-eyes-b #8 (hidden-state Markov entropy):** any such source has n-block sections supported on independent sets, so Σμ²≥1/α_n and its entropy rate ≤logα_n→logΘ by the same Cauchy–Schwarz — a reformulation. No new inequality; recorded only to prevent a false start.
- **Consistent with cartographer H4 (SDPI unexecuted):** my §3 does not claim SDPI was executed; I only note the entropy-power direction was listed 'closed' while H22-011 is still raised, and I did not find an explicit inequality. (CAR-3 stays open, but not via #10's tautology.)

## 7. Reproduction

Numbers in FP-1/FP-3 were produced locally with numpy (projected-gradient on the simplex, 40 random starts × 2000 iters, step 1/eigmax of W_s^{⊗2}); the n=2,.60 minimiser matched phase-5 to 1e−10 (m, E, Vh, Kuu, Θ, C1 all reproduced) before any diagnostic was read. Diagnostic code (ephemeral /tmp): projected gradient → p; q=p p⊗p W/m; E=(q a).sum; Vh=(p (h−E)²).sum with h=(q a).sum/p (conditional, not joint); EVar=Var−Vh; conditional variance per support point; np.roots of the degree-2 conditional pgf. Counts: CSB 0 violations at 49+21+20+20 support points (worst margin quoted above); non-real roots 12/20 (.60), 12/20 (.58), 13/21 (.56), 21/49 (u₁); conditional log-concavity fails 4/20 (.60), 4/20 (.58), 5/21 (.56), 5/49 (u₁).

**Uncertainties (honest).** (i) CSB was verified only at n=2; its pointwise extension to n=5 sparse500 is the first test. (ii) Φ_n≥Λ_n is not implied by LC algebraically; both are conjectural. (iii) At s=u₁ the minimiser is non-unique: this seat's point (E=.966851, Vh=.026158, K singular, nullity 24) differs from the lc-proof face point (E=.38807, Vh=.09585) and the uniform minimiser (E=1.052095, Vh=0); all satisfy CSB. FP-2's Φ is undefined at the singular point.
