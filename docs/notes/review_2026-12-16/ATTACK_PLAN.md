# Attack plan after Step 20 — Θ(C₇) at origin/main `bb2c058`

**Basis.** Read at origin/main (local tree is stale at 6b8fddc): `docs/OPEN_PROBLEMS.md` §8, `docs/HANDOFF_CLAUDE_STEP19.md` §4–5, `memory/WORKING_STATE.md` l.276–380, the Step 20 files (00–04 syntheses, seat_psiN, seat_psiC, seat_omega, seat_sigma), `research/06_socratic_steps/socratic_step19_blackboard/review/LEAD_READ_NOTES.md`, `docs/BREAKTHROUGHS.md` §6–7, Track M report + results, and the relevant GitHub state. No source file was modified. Date 2026-12-16.

**State.** 3.2588407547461085 < Θ(C₇) ≤ ϑ = 3.3176672073940954. Both branches are open. Step 20 leaves two faces of one object (R2 synthesis): **Face I** = a new point of Zuiddam's asymptotic spectrum with f(C₇)<ϑ; **Face II** = an n-uniform, non-product, level-≥2 SDP/Lasserre analysis that beats the LP rate. Branch A (Θ=ϑ) needs a construction; its one named non-convex lever is marginal realizability (MR), with Q-Ψ as the LP-level test.

**Evidence tags used below:** [fact] = in the remote record; [probe] = my own 2026-12-16 numerical pilot (not certified, not committed); [plan] = proposal.

**Bottom line.** (i) The cheapest decisive thing is **Q-Ψ**; a pilot I ran already points to the answer **"strength-blind LP"** — close it and stop treating LP-strength constraints as a lever. (ii) The only remaining convex engine is **Face II: a non-product level-3 symmetric SDP / MRRW-type n-uniform dual**; it needs a concrete small-n first test, not another literature tour. (iii) The best independent re-entry is the **unrun α test on the Step 19 Track M K=6–8 multi-frame unions** (certified ϑ 370–378, α never computed): one verified 368-set there breaks C23 immediately. **char-7 D1 at n=3** is the only cheap probe of Face I; **linear [13,8]₇ is a 10-day search and not a next move.**

## 0. Ranked top three (one screen)

| Rank | Move | Question answered by its first test | Cost | Continue iff | Kill iff |
|---|---|---|---|---|---|
| 1 | **Q-Ψ type-LP** (symmetrised Delsarte + OA strength), d≤12 | Is the LP strength-blind, or does forcing OA strength τd drop the value e^{−cd}? | 2–10 min total for the d≤12 grid; one script | any feasible (d,τ) with value/ϑ^d ≤ e^{−cd}, c>0 (dual-certified) | value/ϑ^d ≥ 0.999 for every feasible (d,τ), d≤12 (pilot ≈ 1.00000); feasible boundary = Rao wall |
| 2 | **Face II level-3 symmetric SDP** on C₇³,C₇⁴ (with Face I read-out: char-7 probe) | Does an n-uniform, non-product level-3 dual family leave the LP rate, or reproduce ϑ? | 1–3 days build + small SDPs | symmetric L₃(n)^{1/n} plateaus strictly below ϑ and the dual is non-product / extends as a formula | L₃(n)^{1/n} rises toward ϑ (or equals the LP), no non-product dual ansatz |
| 3 | **Multi-frame primal α(U_lowe_K6–8)** (d=5) | Is α(U_lowe_K6)>367? (then α(C₇⁵)≥368, corridor breaks) | minutes–2 h CPU; files already on origin/main | a verified 368-set in K≥6 union | CP-SAT proves α=367 at K=6 (or local search + clique cover cannot beat 367) |

Lower-ranked: char-7 affine D1 at n=3 (side probe, §3.2); linear [13,8]₇ (do not run, §3.3). `U_rand_K6` is the G0 null for move 3; the calibration quartet is listed per move below. **Write criteria into the run log before the run**: success/cancel below are pre-registered, not post hoc.

---

## 1. Rank 1 — Q-Ψ: the symmetrised Delsarte type-LP with orthogonal-array strength

### 1.1 Exact question and why it is live

> For C₇^d (d ≤ 12, one sitting), take the D₇≀S_d-symmetrised Delsarte (type) LP and add the constraint that the spectrum vanishes on all nonzero frequency types of Hamming weight ≤ T := ⌊τd⌋ (OA strength T). **Does the optimum stay ϑ^d·e^{−o(d)}, or drop exponentially for some τ>0?**

- [fact] It is the only LP-level form of **marginal realizability (MR)**, the sole non-convex necessary condition Step 20 identified (`seat_psiN.md` §2 N6, §4). If the value drops for some τ>0, near-ϑ sets must have **bounded strength**, and MR becomes a live Branch-B lever (a candidate proof of Θ<ϑ). If it stays at ϑ, growing-strength nonlinear OAs are the Branch-A blueprint and no Delsarte-level contradiction exists.
- [plan] It avoids every sealed family: it is neither a new spectral point nor a fixed-level Lasserre/SOS certificate; it is a *relaxation* that is explicitly allowed to return a negative result (a drop) or a blueprint (no drop).
- [plan] It is well-posed only if one separates **feasibility** from **value**: for τ above the Rao threshold the LP is *infeasible*; that is not a drop.

### 1.2 Is Q-Ψ well-posed? (seven checks before running)

1. **Symmetry.** The group is the automorphism group D₇≀S_d (coordinate permutations + independent coordinate reflections/translations, acting as signs on differences). Averaging a feasible pair law over it preserves all constraints (linear, invariant), so the type LP has the same optimum as the full LP: symmetrisation is exact, not a relaxation. Types are `t=(n0,n1,n2,n3)`, Σ nᵢ=d (distance classes 0,±1,±2,±3).
2. **Strength is the right equality.** `Σ_{ω∈class m} |1̂_S(ω)|² = 0` for all m≠0 with m₁+m₂+m₃ ≤ T is exactly OA strength T (dual distance ≥ T+1) for an actual set. It is a linear equality in the type pair law; no hidden quantifier.
3. **Normalisation.** Do NOT write an m=0 Delsarte constraint of the wrong shape. With K defined below, K_{m=0}(t)=1, so the zero-frequency sum is Σ_t a_t = |S| = the objective (automatic).
4. **Feasibility boundary = Rao.** A q-ary OA of strength T has N ≥ Σ_{i≤T/2} C(d,i)(q−1)^i (Rao 1947); the dominant term gives d·[H(τ/2)+(τ/2)ln6] ≤ d lnϑ ⇒ **τ ≲ 0.64**. The LP boundary appears slightly below it: T_max = ⌊0.6d⌋ for d≤10, confirmed ≥6 at d=11 and ≥7 at d=12. Above T_max report **INFEASIBLE**, never "value dropped".
5. **Two variants must be distinguished.** (i) *spectral vanish* (the phrase in Q-Ψ): Σ_t a_t K_m(t)=0 for wt(m)≤T; (ii) *primal OA*: additionally force the low-weight difference counts themselves to be uniform, a_x=|S|/7^{wt(x)} for wt(x)≤T. Actual OA sets satisfy both; in the LP they are different relaxations. Run (i) first (the stated Q-Ψ), then (ii) as the sharper LP if (i) is strength-blind. Also note Delsarte positivity at all m is included, and a_t=0 for edge types (n₂=n₃=0, n₁>0).
6. **Krawtchouk normalisation (the easy bug).** Verify K by Σ_m K_m(t)=7^d δ_{t,0} (no N_m factor), K_{m=0}(t)=1, and the orbit-weighted symmetry N_t K_m(t)=N_m K_t(m) with N_t=Mult(d;t)·2^{t1+t2+t3}. (The naive Mult(d;m)K_t(m)=Mult(d;t)K_m(t) is FALSE because λ_i(0)=2≠1=λ_0(i); do not use it.) Use λ_i(0)=2 for i≥1, λ_0(j)=1 for all j, λ_i(j)=2cos(2πij/7) for i,j≥1, and build the DP over compositions of *all* degrees 0..d (not only degree d).
7. **Prior art is not a ban.** Delsarte's LP with a dual-distance constraint is classical; the OA/code LP duality (Hamming ↔ Rao) is known; but no one has asked whether *this* LP is strength-blind for C₇. Novelty claim = the C₇ question and the measured table, not the LP machinery.

### 1.3 The LP (exact; this is what to code)

Types `t∈ℕ⁴`, Σt=d. One-dimensional eigenvalues: `λ_i(j)=1 (i=0)`, `=2 (i≥1,j=0)`, `=2cos(2πij/7) (i,j≥1)`. Then

  K_m(t) = [y^m x^t] ( Σ_{i,j=0..3} λ_i(j) y_i x_j )^d / Mult(d;t),   Mult(d;t)=d!/(t₀!t₁!t₂!t₃!).

Variables a_t. Constraints: a_t ≥ 0; a_t=0 for edge types; a_{(d,0,0,0)}=1; for every frequency type m, Σ_t a_t K_m(t) ≥ 0 (Delsarte); for every m≠0 with m₁+m₂+m₃ ≤ T, Σ_t a_t K_m(t)=0 (OA strength T). **Maximise Σ_t a_t.** (This LP is over ≤ 455 variables at d=12; trivially small.)

Pilot implementation (attack-planner, temp venv /tmp, not committed; scipy-HiGHS; row-scaled): types+DP K in <1 s for d≤12; LP 0.1–8 s per (d,T). To redo in-repo use `scipy.optimize.linprog(method='highs')` after dividing each constraint row by max|row|; check primal+dual residuals ≤ 1e-9; keep the t=0 equality printout.

```python
# skeleton (one file; no writes outside scratch):
for d in range(1, 13):
    ty = compositions(d)                       # (n0,n1,n2,n3), sum d
    K  = krawtchouk_type_matrix(d)            # DP over all degrees 0..d; assert sum_m K[m,t]==7**d*delta
    for T in range(0, min(d, int(0.64*d)+2) + 1):
        # vars a_t; a_0type=1; a_t=0 on edge types; K_m.a>=0; K_m.a=0 for wt(m)<=T, m!=0
        res = linprog(-ones, A_ub=-K, b_ub=0, A_eq=A_eq(T), b_eq=b_eq(T), bounds=bounds, method='highs')
        # log d,T,status,value=sum a, ratio=value/theta**d, drop=-(log(value)-d*log(theta))/d
# record smallest INFEASIBLE T; report it as Rao boundary, never as a drop
```

### 1.4 Prior art to check first (one archive grep each)

- Delsarte 1973 (LP with dual distance); **Rao 1947** (OA lower bound); **Bierbrauer–Gopalakrishnan–Stinson, "A note on the duality of linear programming bounds for orthogonal arrays and codes", Bull. ICA 22 (1998) 17–24** (Levenshtein duality: code LP bounds ↔ OA bounds; Hamming ↔ Rao); Levenshtein (1998) equivalence of Delsarte bounds for codes/designs; Sloane–Stufken mixed-level OA LP. These are the references the brief asked for.
- Repo prior: `research/02_discovery_stages/stage16/wedge2_d4/c1_forensics.py` `build_orbit_system` (D₇≀S₄ orbit Delsarte, 35 vars, T=0 — the same LP at d=4); `research/05_exact_theta_stages/stage26_theta_c7/dual/cycle6_fused/` F₇ˣ-MacWilliams–Delsarte LP (linear codes only); `research/01_spectral_and_upper_atlas/c7_new_math/cycle30/sift/verify_cycle30_sift.py` (unsymmetrised Delsarte); gen21 W2-1 (MRRW1/Elias-Bassalygo collapse at level 1); `seat_psiN.md` §4 Q-Ψ (the question); `seat_psiC.md` §1.3 (the 92%/99.3% normalisation warning). Archive queries: `"symmetrised Delsarte"`, `"type LP"`, `"orthogonal array"`, `"Rao bound"`, `"dual distance"`.

### 1.5 What exactly to compute at d ≤ 12 — and the pilot answer

Grid: d=4..12; T=0..min(d,⌊0.64d⌋+1); plus d=1..3 as calibrations. For each: status, optimum V(d,T), ratio V/ϑ^d, drop δ=−(ln V − d lnϑ)/d; record the smallest infeasible T. Calibration: T=0 must give ϑ^d.

**Pilot result [probe] (numerical LP, no archived dual certificate; rerun before quoting as fact):**

| d | largest T with status optimal (V=ϑ^d) | next T |
|---|---|---|
| 1–4 | 0, 1, 1, 2 | 1,2,2,3 infeasible |
| 5–8 | 3, 3, 4, 4 | 4,4,5,5 infeasible |
| 9–10 | 5, 6 | 6, 7 infeasible |
| 11–12 | 6, 7 (confirmed) | 8 infeasible at d=11; 10 infeasible at d=12; d=11 T=7 and d=12 T=8–9 hit HiGHS status 4 (numerical, unresolved) |

At **every feasible (d,T) tested the optimum is exactly ϑ^d** (relative error < 2e-12), and the boundary sits just below Rao (T_max=⌊0.6d⌋ for d≤10). So the pilot answer is **YES: the symmetrised Delsarte LP is strength-blind**. Do not read infeasible rows as a "drop"; re-solve the status-4 cells with an exact dual or a feasibility LP before quoting a boundary. This already answers Q-Ψ's Branch-A fork: *growing-strength nonlinear OAs are LP-consistent*; no Delsarte-level MR contradiction exists.

_Reproduction detail:_ the first prototype returned unbounded because λ_i(0) was set to 1 and the type set ranged only over sum d; both were fixed (λ_i(0)=2, all degrees 0..d). If a rerun gives `status 3`, check these two first. Row scaling (divide each K row by max|row|) was needed to get d=11 T=6 and d=12 T=7 optimal; unscaled HiGHS returned status 4 there.

### 1.6 Criteria, controls, cost, decision value

- **Success (continue MR):** some fixed τ>0 with V(d,⌊τd⌋)/ϑ^d ≤ e^{−c d} (e.g. ≤ 0.99 at d≥8 and falling), accompanied by a dual certificate. Then MR (strength) is a live Branch-B lever and the next step is a primal construction of a non-uniform-marginal code.
- **Cancel (close Q-Ψ):** V/ϑ^d ≥ 0.999 for every feasible (d,T), d≤12 (pilot says exactly this), or the only low-value cells are infeasible at the Rao wall. Then stop LP-strength work; Branch A's MR must be attacked non-convexly (block marginals, rank-one autocorrelation) or via Face II.
- **Controls:** T=0 = ϑ^d (d=1..5: 3.317667, 11.006916, 36.517283, 121.152193, 401.942659); the C₅ analogue (replace 7 by 5; T=0 = √5^d) must not over-kill C₅ — this is the Gate G1 instance; test an actual optimal C7² 10-set: its Delsarte sums are ≥0 (min 0.0694) but its weight-1 masses are nonzero (2.0196, 0.2572, 0.1232), since 7∤10 excludes strength 1; the T=1 LP feasibility at d=2 (V=11.0069 > α=10) is already an unrealizable fractional point — that is precisely the MR gap. W32.3/G27/G0 are graph-functional controls and do not apply to this Hamming-scheme LP relaxation; its soundness is Delsarte's theorem.
- **Cost:** ~2–10 min for the whole d≤12 grid once the K matrix is right. **Decision value: highest** — it is the only cheap decisive test Step 20 produced, and it closes a whole direction either way.

---

## 2. The two-face reduction — the only remaining Θ<ϑ shapes

### 2.1 Face I — a new point of the asymptotic spectrum
- **Statement.** Find a spectral point f (normalised, monotone, ⊔-additive, ⊠-multiplicative, f(K̄_N)=N) with x=f(C₇)<ϑ. Then Θ(C₇)=min_f f(C₇)<ϑ by Zuiddam. Conversely Θ<ϑ yields such an f. For x<ϑ one must have y=f(C̄₇) ∈ (7/x, min(f(C₅),7/3)] (y>ϑ̄: from f(C₇⊠C̄₇)≥7; upper end from χ̄_f(C̄₇)=7/3 and C̄₇→C₅). So a window point has a strict complement surplus xy>7 and **cannot be a mixture/mean of known points** (Hölder makes f^θg^{1−θ} superadditive only; R2.1–2.2).
- **Occupied:** only x≥ϑ: ϑ (3.3177,2.1099), χ̄_f & H_f^F (3.5, 2.333), Vrana family, fractional chromatic point. All known points are ≥ϑ. No known construction principle; this is a recognised open question about Zuiddam's spectrum.
- **Only concrete probe inside the record:** the char-7 oblique-idempotent capacity Ψ^(7)(C₇)=7/μ^(7)(C̄₇); after Step 20 all D1 char-0 work reduces to D3 (tracial), and the only escape is a prime where the OR-power rank rate *rises* — p=7 is the natural suspect (μ^(2) went the wrong way: H_f^{F₁₆}(C̄₇^{*8})≤365<ϑ̄⁸). See §3.2.

### 2.2 Face II — an n-uniform, non-product, level-≥2 SDP analysis
- **Statement.** A sound, ⊠-submultiplicative certificate Φ with Φ(C₇)<ϑ that is *not* built by composing smaller certificates. Σ-7: every certificate family assembled from smaller ones either has exact anchors (then the losses are exactly the gluing gain of α, i.e. restates AR/Θ<ϑ) or is loss-free (a spectral point, Face I). Only n-uniform formulas (Σ-7 case iii) escape; type-class symmetry is a reduction, not a composition law.
- **Why level ≥3 / why it is unsealed.** Fixed-level Las_k is supermultiplicative (Step 8; Stage 41), so a finite-n value cannot decide; `A41-4` gives L_∞⁺(C₇)≥3.2721 and L_∞^{signed}(G₂₇)≥7.31, retiring level 2; level 3 has no value cap (Σ-3: Las₃⁺(C₇²)=10=α, Las₃⁺(C₇³)≤34.19). Void exclusion = Lasserre at the same level (Σ-1); no product rule at any level (Σ-2). All fixed-degree void/SOS and all known duals are tensor-product or numeric at fixed n.
- **Target object (Σ's MRRW-type dual).** An S_n≀D₇-invariant level-3 moment-matrix dual for C₇ⁿ built from degree-τn Christoffel–Darboux kernels in the ℤ₇ⁿ association scheme. Level 1 = Delsarte = ϑⁿ (MRRW1 was sealed at level 1, gen21 W2-1); level 2 is capped by A41-4; level 3 has no cap. Precedent is negative (binary-code SDP has never beaten MRRW asymptotically) — this is the risk, not a seal.

### 2.3 Logical order, dependency and the first test for Face II
- **Order.** Q-Ψ (rank 1) first because it is cheap and its answer decides whether Branch-A MR has any LP-level teeth. Then Face II is the only *constructive analytic* target: you can write down a dual formula. Face I is its duality shadow (a successful dual → spectral point by Zuiddam), and has no construction of its own except char-7 D1. So: **Face II primary; Face I only via the char-7 probe; never a free-standing search for "a spectral point".**
- **Cheapest decisive first test (1–3 days).** With the existing Stage 22/41 symmetry pipeline (A41-4 scripts), compute the S₃≀D₇-invariant **level-3** SDP on C₇³ (and C₇² as calibration): (a) confirm Las₃⁺(C₇³)≤34.19 and its symmetry-reduced dual; (b) add a *non-product* ansatz: a dual polynomial of degree 3 in joint types with a free (n-dependent) parameter, e.g. a Christoffel–Darboux-type kernel; (c) measure the ratio L₃(n)^{1/n} for n=3,4 and whether the dual is non-product (not a tensor power of a single-letter dual). A single finite n below ϑ^n proves nothing because of supermultiplicativity; the test is whether the n-dependence shows a gap that can be proved for all n.
- **Success:** a symmetric level-3 (or higher) dual family with L₃(n)^{1/n} ≤ ϑ−ε for all n (or an n-uniform ansatz whose coefficient pattern does not collapse), AND it beats the G₂₇ control (level 2 stuck at ≥7.31; must reach ≤7). **Cancel:** symmetric L₃(n)^{1/n} rises to ϑ or equals the LP, and no non-product dual ansatz survives the G₂₇ test; record the value cap and fall back to Face I/char-7.
- **Controls (mandatory).** Gate G1: must not over-kill C₅ powers (√5); G₂₇ positive control must be seen (≤7, not ≥7.31); W32.3: any resulting sound ⊠-submultiplicative Φ with Φ(C₅)=√5 and Φ(C₇)<ϑ must have Φ(C̄₇)∈(2.1099,√5]; G0 random ghost: no claimed gap without a null control. Also dual-solver cross-check (CLARABEL vs HiGHS/SCS, ≥1e-9) — the Stage 41 3-solver lesson.

### 2.4 Why there is no third face (one paragraph you can quote)
After Step 20 (R1/R2 synthesis, Σ-7) every proposed certificate family falls into exactly three cases: (i) assembled with exact anchors — then its accumulated losses are literally the gluing gain of α, i.e. r12's AR / Θ<ϑ again; (ii) loss-free on all graphs — a spectral point, i.e. Face I; (iii) an n-uniform formula not assembled from smaller certificates — Face II. There is no fourth shape. Hence the attack plan must spend its analytic effort on Face II, while the only cheap Face-I probe is char-7 D1, and the only cheap wholly independent re-entry is the unrun multi-frame α test.

---

## 3. Independent re-entry — unrun Track M α(K=6–8); plus two side arms

### 3.1 (Rank 3) α of the K=6–8 multi-frame unions — the one unrun primal question
- **Exact question.** Is α(U_lowe_K6)>367 (or K7/K8)? U_lowe_K6/7/8 are unions of K frames in C₇⁵ with **certified ϑ ∈ [370.2877,370.3533], [373.3513,373.3849], [376.1928,377.9734]**, vs ϑ(G₇₁₀)=368.511; all K≤5 unions have α=367 (CP-SAT OPT). The Track M report says explicitly: "alpha=367 OPT for lowe at K=3,4,5. The runs at K≥6 were stopped for thread budget and have not been re-run." Cost of the question: minutes–hours CPU, no GPU.
- **Why live (seal avoided).** It is a primal finite-power question (`α(C₇⁵)≥368` ⇒ Θ ≥ 368^{1/5}=3.2600 > C23): no dual seal applies. It does not chase a sub-C23 trophy (it would break C23), and it does not reopen the sealed continuous-lattice/frame-map paths. It is the only remaining unclosed Step 19 item whose data are already on origin/main: `research/06_socratic_steps/socratic_step19_blackboard/track_m/frames/U_lowe_K{6,7,8}.txt` (1946, 2266, 2583 vertices), `U_rand_K6` (null, ϑ≈368.0), `I_tandon`, `X_tandon`, 367 witnesses.
- **Cheapest first test.** Build the induced graph (x~y iff all 5 cyclic coordinate distances ≤1); (i) run a fast seeded local search on K=6 from the 367-set and from I_tandon/X_tandon, targeting 368 — 1–2 min; (ii) if no hit, CP-SAT decision: independent set ≥368 on U_lowe_K6; (iii) if K=6 solved at 367, do K7, K8 by the same pipeline. Test one known 367-set is independent first (zero-solver-trust pairwise check).
- **Success:** a verified 368-set in any K≥6 union ⇒ α(C₇⁵)≥368, rate 368^{1/5}=3.2600, corridor moves for the first time since C23; then immediately probe the same unions for larger sets / higher powers. **Cancel:** CP-SAT proves α(U_lowe_K6)=367 (or a valid clique-cover/θ-like bound proves ≤367); then stop multi-frame and record: fractional room is real but integer α does not see it. A heuristic plateau alone is not a cancel proof.
- **Controls:** null U_rand_K6 (G0: if the "gain" is only over null, not real); exact independent-set verifier; never trust ϑ alone (fractional room has repeatedly not lifted: G_710 α=367 OPT). Cost: minutes–2 h.

### 3.2 Secondary side arm — char-7 affine D1 (the only Face-I probe)
- **Question.** Is the OR-power fractional-Haemers rate μ^(7)(C̄₇) larger than μ^(0)(C̄₇)? After Step 20 D1 is D3 (tracial) unless some prime gives a rank *rise*; char 7 is the natural candidate (ζ₇≡1 at the ramified prime; char 2 went the wrong way: H_f^{F₁₆}(C̄₇^{*8})≤365<ϑ̄⁸). Window: μ^(7)(C̄₇)∈(ϑ̄, 7/Θ]= (2.1099,2.1480].
- **Cheapest first test.** At n=3, compare a minrank/fractional-Haemers upper bound over F₇ with the char-0 value (current n=3 bracket [9.3365,9.3929], from Step 1 and ϑ̄³); n=2 is known equal (minrank 5) in every characteristic (Step 16) — do not repeat it. A rank rise at n=3 is the only positive signal. Cost: hours; a negative at n=3 is weak evidence only.
- **Success/cancel.** Success: a char-7 fitting strictly better than char 0 at n=3 (then push n; any all-n rank lower bound gives Ψ^(7)<ϑ → Face I point). Cancel: n=3 char-7 ≥ char-0 with no mechanism, or no rank-rise at n=3 — record and do not spend more. Controls: G₂₇ (minrank 7 all fields), G1, W32.3 window; check char 0 and a generic prime F₁₁ as controls.

### 3.3 Linear [13,8]₇ (D6) — explicitly NOT a next move
- The r=5 decision is the last case of Conjecture L / δ=5/2; the exact DFS was audited sound but is a ≥10-day search (`00_BRIEF.md` §2, WORKING_STATE). It answers only Θ_lin, with no known lifting mechanism to Θ(C₇). Do not run unless a *new structural reduction* (e.g. Edmonds basis-minimisation + a per-layer dual bound) shortens the branch space first. The cheapest useful thing is a theoretical reduction or a small certified dual that prunes the [13,8]₇ tree, not the raw search.

### 3.4 Other re-entries considered and rejected (one line each)
- **Dense 6D non-lattice discrete search from Y₆=1,092** (`handoff` §5): still needs +106 to 1,198; Step 18 found only 1,092 lattices and the 5D analogue needed 356→367. It is a large search with no new mechanism — defer.
- **Higher powers m≥3 over G_710/G_bridge900:** Track M already ran ILS on G_710³ (2.3 h, no gain) and the square is OPT at 134,753; no new idea there until multi-frame α is read.
- **Tracial capacity Θ_tr:** D3 is sealed except via D1; no (H×) progress since Steps 15–17 — defer.
- **A new non-Delsarte W32.3 functional / random search for spectra:** no candidate; all fixed-level conic/SDP families sealed. Do not.

---

## 4. Decision map and execution order

**Order (dependencies):** (0) re-run Q-Ψ grid in-repo and certify (0.5 day) → (1) in parallel: multi-frame α K=6–8 probe (cheap, independent) and char-7 n=3 probe (side) → (2) Face II level-3 symmetric SDP build (1–3 days) → (3) only if one arm is positive, commit the follow-up (all-n dual proof; new corridor; char-7 rank ladder).

| Result | Consequence |
|---|---|
| Q-Ψ drops exponentially for some τ>0 | Switch all effort to MR / Branch B; the strength constraint is the new weapon; re-do the LP with dual certificates |
| Q-Ψ strength-blind (pilot) | Close Q-Ψ and Delsarte-strength; Branch A blueprint = growing-strength nonlinear OA; only Face II / non-convex MR remain |
| Level-3 symmetric SDP family with rate <ϑ | Θ<ϑ via a new spectral point; escalate to all-n proof and G₂₇ control |
| Level-3 stays at ϑ | Face II at this level is dead; confirm with G₂₇; return to char-7 D1 and non-convex MR |
| α(U_lowe_K6)≥368 verified | Corridor breaks: 3.25884→3.2600 (5-D record); re-open primal multi-frame / higher power; update Lean lower only after independent audit |
| α(U_lowe_K6)=367 proven | Multi-frame fractional room does not lift; close Track M; no more frame unions |
| char-7 μ > char-0 at n=3 | Only live Face-I lead: push rank lower bound + OR power |
| char-7 no rise | D1 closes into D3; Face I has no cheap probe; focus on Face II |

**Preconditions before any run:** read `docs/OPEN_PROBLEMS.md` §8 and `memory/WORKING_STATE.md` l.335–380; run `scripts/calibration_suite.py --selftest` if present (in the current remote state the path is `/home/callard/shannon`-hardcoded — see ingestion audit); never modify source; working tree is stale, read origin/main via git show.

## 5. Do-not-do list (one line each)
- No more finite-power lower bounds below C23; no new frame unions beyond the K=6–8 α test; no lattice/quasicrystal; no re-run of gap-2 Hamilton/Hopf/[13,8]₇ search.
- No new Galois/integrality/type-Delsarte argument without checking `LEAD_READ_NOTES.md` duplication table (Galois obstruction re-derived 8×).
- No fixed-level Las₂ or fixed-degree void-SOS; no tensor-product certificate family; no `restrict-then-apply-Lovász` (Σ-5/Σ-6).
- No claim of "drop" from an infeasible Q-Ψ LP; report the Rao boundary separately.
- No "spectral point search" without a new functional candidate; Face I is reached through Face II or char-7.
+
---

## Appendix A — exact source anchors (read these, not the chronicle)

- Corridor and both-branch openness: `docs/OPEN_PROBLEMS.md` §1, §8 (l.149–163); `docs/HANDOFF_CLAUDE_STEP19.md` §1, §4–5.
- Q-Ψ statement: `research/06_socratic_steps/socratic_step20_theorists/seat_psiN.md` §4 (N6, Q-Ψ); `04_SYNTHESIS_BRANCH_A.md` "The live question this session leaves".
- Two-face reduction and Σ-7: `02_SYNTHESIS_R2.md` "Net conclusion of Step 20 (rounds 1–2)"; `01_SYNTHESIS_R1.md`; Σ-1..Σ-7 in `seat_sigma.md`.
- Char-≠2 D1: `00_BRIEF.md` §3 D1; `seat_omega.md` §1 (Ω-1..Ω-5), R2.0–R2.5.
- Closed-route ledger: `00_BRIEF.md` §2; `docs/BREAKTHROUGHS.md` §7.2; `LEAD_READ_NOTES.md` duplication table.
- Track M: `research/06_socratic_steps/socratic_step19_blackboard/STEP19_BLACKBOARD_SYNTHESIS.md` l.259–271 (K=5–8 numbers); `research/06_socratic_steps/socratic_step19_blackboard/track_m/TRACK_M_REPORT.md` §2 (K=6–8 alpha never run); frames under `.../track_m/frames/`.
- 367 witness: `external/c7_proof_bundle/certificates/witness_k5_367.json` (size 367, pairs_verified 67161).
- Prior art: `research/02_discovery_stages/stage16/wedge2_d4/c1_forensics.py` `build_orbit_system`; `research/01_spectral_and_upper_atlas/c7_new_math/cycle30/sift/verify_cycle30_sift.py`; `research/stage41...` A41-4; gen21 W2-1; Bierbrauer–Gopalakrishnan–Stinson (1998); Rao (1947); Delsarte (1973).
- Housekeeping: `memory/WORKING_STATE.md` l.335–380 ("WHERE WE LEFT OFF"); `docs/notes/review_2026-12-16/INGESTION_AUDIT.md` and `GITHUB_AUDIT.md` (paths/runtimes).

## Appendix B — calibration applicability table

| Move | G1 (C₅ powers, keyed-flat C₅⁴) | G₂₇ (≤7, not 9) | W32.3 window | G0/null |
|---|---|---|---|---|
| Q-Ψ type-LP | C₅ analogue: T=0 must equal √5^d; no over-kill | n/a (Hamming-scheme LP relaxation, sound by Delsarte) | n/a | n/a |
| Face II level-3 SDP | mandatory: must give √5 on C₅ powers | mandatory: must reach ≤7 (level 2 stuck ≥7.31) | mandatory for the resulting Φ | random ghost on C₇ⁿ |
| Multi-frame α | n/a (primal verified set) | n/a | n/a | U_rand_K6: ϑ≈368.0 null; α=367 baseline |
| char-7 D1 | minrank(C₅)=5/2 all fields (G1 check) | minrank 7 all fields | μ^(7)(C̄₇) must be ∈(2.1099,2.1480] | char 0 / F₁₁ controls |

## Appendix C — what would change this plan

- If the Q-Ψ rerun shows a genuine drop (not an infeasibility), everything below rank 1 is suspended: MR becomes the Branch-B lever and the next step is to dualise the strength constraint into a primal construction.
- If a non-product level-3 dual is found at n=3 below ϑ³, swap rank 2 and rank 3: the Face II all-n program dominates.
- If α(U_lowe_K6)≥368 is verified, the corridor moves and the plan collapses back to a primal state: re-open the 5-D record race (set the 368 witness, re-audit, re-check Lean promoted lower bound only if user asks).
- If nobody can construct a non-product level-3 dual within the budget, the honest fallback is char-7 D1 (the only unsealed arithmetic door) plus a written negative result for Q-Ψ; no forbidden rewrite of sealed families.
