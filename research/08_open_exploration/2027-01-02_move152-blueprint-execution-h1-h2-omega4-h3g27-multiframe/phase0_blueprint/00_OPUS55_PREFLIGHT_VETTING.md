# Move 152 · Phase 0 · Chair 6 (`adversarial-repair`) — Pre-Flight Vetting and Beat-0A Sharpening Lemmas

_2027-01-02. Base HEAD `fc62357ab` (post-Move 151). Campaign: `research/08_open_exploration/2027-01-02_move152-blueprint-execution-h1-h2-omega4-h3g27-multiframe/`._

**Corridor (unchanged):** `3.258858884021 < Θ(C_7) ≤ 3.3176672073940954`.

**Tags:** `proved` · `computer-assisted (exact)` · `numerical` · `conjecture` · `refuted`. This is a vetting document: it adds no new compute claims. Every number cited is traced to its repo source.

## Verdict summary

| Track | Verdict | One-line reason |
| :--- | :--- | :--- |
| **T1** (`H1`, `wick`) | **GO with SHARPEN** | Kill logic is sound. Run `S_365` as one `ℤ[ζ_5]` certificate computation, not as separate field runs. Gate the 2,401v search on the 196v block problem (Lemma 1C). The C_5-pullback ansatz is dead at `n = 4` (Lemma 1B). |
| **T2** (`H2`, `wick`) | **SHARPEN + partial REDIRECT** | `Φ_s(G_43^{⊠2})` **cannot change the Farkas LP by itself** (Lemmas 2A and 2B). It needs asymmetric exact certification (2C) and a `ℚ(u_1)`-rational affine hull (2D). Compute must be added for *large-side relation discovery*. |
| **T3** (`Ω-4`) | **KILL as specified → REDIRECT** | Thm 16-B3's "core-free subspace" exists only for **linear** dual codes. `exp206/211` are finite values of a `⊠`-supermultiplicative relaxation family whose root is `ϑ` (TRACIAL.md), so their anatomy has no asymptotic content. |
| **T4** (`H3`-`G_27`) | **GO with SHARPEN** | A new exact sufficient certificate: a clique-fitting 4-tensor with **all flattening ranks `≤ 8`** gives `Φ_θ(G_27) ≤ 8` for every `θ` (Lemma 4B). The clique support is exactly the 45 lines of GQ(2,4) (Lemma 4A). No Beat-0A proof of `Φ_θ(G_27) = 9` is available. |
| **T5** (lower corridor, `wick`) | **SHARPEN / REDIRECT** | The Ocean BPTT gain is heuristically `≈ +1.6e-14` in `t`; it is certifiable but has no decision impact. The `G_710` route needs 36% capture at `d = 10` with ports exhausted (Lemma 5B). **Lattice** permutohedra are capped at about 3.21 (Step 18 Thm 1A-1). |

---

## Track 1 — H1: `S_365` over `F_81` / `F_{2401}`, and the full 2,401v `C̄_7^{*4}` search with `r ≤ 19`

**What is already exact (Move 151 `AUDIT_B` §2.1).** `S_21` and `S_87` carry primitive `ℤ[ζ_5]` Farkas certificates `y^T V(S) = 0` with `gcd N(y(0)) = 16`. I re-checked the logic: mod any prime `𝔭 ∤ 2`, some certificate keeps `y(0) ≢ 0`, so the system is infeasible over every residue field of odd characteristic and over `ℚ(ζ_5)` (`proved`, given the exact certificates). `S_365` is infeasible mod `11, 31, 41, 61`.

**Lemma 1A (one exact computation covers all odd characteristics; proved, elementary).**
- The primes 3 and 7 are inert in `ℚ(ζ_5)`, since each has order 4 mod 5. The residue fields are exactly `F_81` and `F_{2401}`.
- Any `ℤ[ζ_5]` certificate `y` with `y^T V(S_365) = 0` and `p ∤ N(y(0))` certifies infeasibility in characteristic `p`.
- **Sharpen.** Compute primitive `ℤ[ζ_5]` certificates for `S_365` (multi-prime CRT plus rational reconstruction, then verify exactly in `ℚ[ζ]/(Φ_5)`) and report `gcd N(y(0))`. If it is a power of 2, `F_81` and `F_{2401}` follow automatically. The direct field runs become a cheap independent cross-check.
- **Decision value:** `S_365` non-liftability is *same-support* diagnostic. A feasible solution in characteristic `p` (verified on all 6,561 points) is the only kill. Given the `S_21` / `S_87` pattern, the expected outcome is a 2-power obstruction, i.e. a diagnostic.

**Lemma 1B (C_5-pullback ansätze are dead at `n = 4`; proved, from Thm 144.1).**
- Any fitting of `C̄_7^{*4}` obtained by pulling back through a homomorphism `C_7 → C_5` has rank `≥ minrk_F(C_5^{*4})`.
- Thm 144.1 gives `C_5[K̄_8] ⊂ C_5^{*4}`, so `minrk_F(C_5^{*4}) ≥ 8·ℋ_f(C_5) = 8·5/2 = 20 > 19` **over every field**.
- So every Step-12-style `ℤ_5^n` circulant or `C_5`-side construction is excluded at `n = 4, r ≤ 19`. The search must use **C_7-native** fittings.

**Lemma 1C (block rigidity and linear extension; proved, elementary).**
1. Let `M` be a rank-19 fitting of `C̄_7^{*4}`. Each of the 294 induced copies of `C̄_7^{*2}[K̄_4]` (choose 2 of 4 coordinates for `ℤ_7`, and an adjacent pair `{a, a+1}` in each other coordinate: `C(4,2)·7^2 = 294`) has minrank `≥ ⌈4·14/3⌉ = 19`. **So every such 196×196 principal block has rank exactly 19 = rank M.**
2. Hence `M = M_{:,J} M_{IJ}^{−1} M_{I,:}` for any nonsingular 19×19 minor `(I, J)` inside one block. Given the block, each outside vertex `x` satisfies **linear** constraints:
   - `u_x ⊥ {w_y : y ∈ block, y ∼ x}` and `w_x ⊥ {u_y : y ∈ block, y ∼ x}`;
   - `u_x·w_x ≠ 0`.
3. If these block-neighbour vectors span `F^{19}`, then `u_x = 0`. That is an **instant exact infeasibility certificate** for that block solution.
- **Sharpen.** The 2,401v search is **gated on a rank-19 fitting of the 196v block** `C̄_7^{*2}[K̄_4]`. This is the problem Moves 144–150 could not solve (14/3 LP wall, ALS divergence, parity-CDCL wall). Order: block over `F_7`, `F_29`, `ℚ`; then linear propagation to the other 293 blocks and the remaining vertices.
- Block UNSAT in characteristic `p` means the full graph is UNSAT in characteristic `p`. That decides the `n = 4` kill test **negatively** (diagnostic only; `ρ_F = inf`).

**Lemma 1D (what each outcome proves; proved).**
- (i) A verified rank-`≤ 19` fitting over `F_7` or `F_29` kills Crack 2A **in that characteristic only**. `ℋ_f` depends only on the characteristic, so char-7 and char-29 are separate routes.
- (ii) A **char-0** kill needs an exact number-field solution. Equivalently, by Hilbert's Nullstellensatz applied to the fitting system with a Rabinowitsch variable for `∏ M_xx ≠ 0`, it needs solutions mod **infinitely many** primes. One prime is not enough.
- (iii) Subgraph-only SAT is never a kill (L8).

**Hygiene.** The `S_365` systems (`6561 × 365`, and `26244 × 1460` once `F_{2401}` is expanded) and all 2,401v work run on `wick`.

---

## Track 2 — H2: `Φ_s(G_43 ⊠ G_43)` (1,849v), `G_43 ⊠ MELODY_48`, and the 343v `C_7^{⊠3}` Class B scan

**Does `G_43` avoid Thm R12-Sym?** Yes, for the given hypotheses (`computer-assisted`, Move 151). The `D_2`-orbit matrices are 13×13 of rank 9 at both `u_1` and `u_2`, so R12-Sym is silent. Silence is not evidence of non-multiplicativity.

**Lemma 2A (pendant-node lemma; proved, elementary).**
- The Thm BD Farkas system is **homogeneous**: additivity, the Leibniz rule and `D(A) ≤ D(B)` are linear homogeneous, and `D(K_1) = 0`. So "forcing" means inclusion of a cone in `{D(C_7) ≥ 0}`.
- Consider a node that is not expressible from other nodes by `⊠` or `⊔`, and that appears **only on small sides**. Sending its `D` to `−∞` satisfies all its constraints, so it carries no information. Symmetrically for nodes appearing only on large sides.
- **Consequence:** the live relations `Q_H[K̄_7] ≤ C_7^{⊠3}` and `MELODY[K̄_7] ≤ C_7^{⊠3}` (lexicographic, hence not Leibniz-reducible) are informationally void. So are `K_42, G_43 ≤ C_7^{⊠2}`. This is consistent with Move 151's unchanged `min_D(C_7) = −0.30284`.

**Lemma 2B (Leibniz-determinacy; proved).**
- Every monotone ϑ-derivation satisfies `D(G⊠H) = ϑ(H)D(G) + ϑ(G)D(H)` exactly (BD-Fin). So products of system graphs add **no free variables**.
- `G_43^{⊠2} ≤ C_7^{⊠4}` is implied by `G_43 ≤ C_7^{⊠2}`.
- Therefore **`Φ_s(G_43^{⊠2})` (strict supermultiplicativity or equality) cannot change the Farkas LP by itself.** Its meaning:
  - *Equality* (with `D_Gal` monotone on the relation set) shows the Galois derivation extends. Then no certificate exists from `{C_7, G_43, …}`: a genuine **closure**.
  - *Strict supermultiplicativity* shows `D_Gal` fails Leibniz there. The door is open, which is necessary but not sufficient.
- **Redirect part of the compute:** lower-side information must come from ϑ-tight relations with the gadget on the **large** side. Candidates are tight codes `m·K_1 ≤ G ⊠ H` (`ϑ(G)ϑ(H) = m ∈ ℤ`), or `X ≤ G ⊠ H` with `D(X)` already bounded below.
- The only current lower-side relation is `7K_1 ≤ C_7 ⊠ C̄_7`. Any `49K_1 ≤ G_43 ⊠ C̄_7^{⊠2}` would be **redundant** (it reduces to the `C_7` relation through `G_43 ≤ C_7^{⊠2}`). New content needs a non-reducible partner.

**Lemma 2C (asymmetric certification of a strict gap; proved, elementary).**
- A strict gap `Φ_s(G⊠G) > Φ_s(G)^2` requires two different kinds of bound:
  - an **upper** bound on `Φ_s(G)`: any relaxation is valid, e.g. proxies `{x ≥ 0 : K_G x = 1}` and `{z ≥ 0 : K_G^σ z = 1}`;
  - a **lower** bound on `Φ_s(G⊠G)`: an *exactly feasible* pair `X ∈ F_{G⊠G}` (with an exact optimal `Y ⪰ 0`) and `Z ∈ Z_{G⊠G}` (an exact `ℚ(u_1)` point of `aff F_{G⊠G}`, conjugated, with `Z ≥ 0` checked by interval arithmetic).
- CLARABEL/SCS agreement is **not** certification. SCS (default accuracy about `1e-4` to `1e-6`) cannot resolve a `1e-5` gap. Require a gap `≥ 10×` the certified solver tolerance, then exact rounding.

**Lemma 2D (Galois affinity is well-defined only over `ℚ(u_1)`; proved).**
- `Z_G = A_G^σ ∩ ℝ_{≥0}` needs `A_G = aff(F_G)` to be defined over `ℚ(u_1)`.
- For rank-deficient `K_G` (rank `≤ 25 < 43`), `{K_G x = 1}` is an affine space of dimension at least 18. `aff(F_G)` may be a strictly smaller, PSD-determined subspace.
- **Sharpen.** Determine `aff(F_{G_43})` by facial reduction. R12-Sym Step 1 gives `range(W) ⊆ ker(ϑK_G − J)` for every optimal `Y`, which is exactly `ℚ(u_1)`-rational. Then check that the resulting affine hull is `ℚ(u_1)`-rational before computing any `Φ_s`. If it is not, `σ` is undefined and the `G_43` test is ill-posed.

**Class B on 343v `C_7^{⊠3}` cores: GO** (cheap LP; `343 ≤ 500`, so local is allowed).
- Certify each core's `ϑ(G) = ϑ^3` first.
- `{z ≥ 0 : K_G(u_2) z = 1}` infeasible implies `Z_G = ∅`; the implication runs in this direction only.
- A hit means `D_Gal` is undefined on `G`: the door is open at `G`, but per Lemma 2B it is still not a certificate.
- Controls stay mandatory: `G_27` not forced, `C_5` forced.

---

## Track 3 — Ω-4 non-commutative `DualNPA^{tr}` (anatomy of `exp206/211` plus Thm 16-B3 restriction)

**Verdict: KILL as specified → REDIRECT.** Three independent reasons:

1. **Thm 16-B3 is a linear-code theorem** (`socratic_step16_triad/track1_lin_tracial/TRACK1_REPORT.md` L48–58). `Core(V)` and the 1-boundary `∂_1^+(j)` are defined for a **linear** dual code `V = W^⊥ ≤ F_7^n`. Nonlinear codes and tracial families have no subspace Fourier support, so "restriction to forced 3D core-free frequency subspaces" bounds at most `Θ_lin`. Move 13 A-stab (cited in Chair 4's Proof 4 table) has the same `Θ_lin`-only scope.
2. **Finite certificates of a supermultiplicative relaxation carry no asymptotic content** (Gate 6).
   - `exp206` (`α_q(C_7^{⊠2}) ≤ 10`) and `exp211` (`α_q(C_7^{⊠3}) ≤ 35`) are finite-`n` values of the three-color tracial NPA-2 family.
   - Seam S2 / TRACIAL.md L1–57 proves the Move 95 six-block system has root limit exactly `ϑ` (feasible points `≥ 0.591·ϑ^d`). B49: "finite exclusions alone give no asymptotic upper improvement".
   - Stage 34 records exact `⊠`-supermultiplicativity of `Las_2`, `K_2*` and `NPA_2^{tr}`, so `lim = sup`. Explaining *why* the 35/35 and 406/406 t-coefficients vanish cannot yield a rate bound.
3. **`NPA_2^{tr}` fails the positive control asymptotically.** Stage 34 Thm 34-T1.4 gives root `≥ 7.0889 > 7` on `G_27` (Haemers-blind), although `NPA_2^{tr}(G_27) = 6` at `n = 1` (Thm 34-T2.B3). This is the same finite-tight / asymptotically-blind pattern.

**What Ω-4 actually says.** `seat_omega.md` L42–45: `Θ ≤ Θ_tr ≤ Ψ^{(0)}`. A tracial route proves `Θ_tr < ϑ`, which is stronger than `Θ < ϑ` and weaker than char-0 Crack 2A. **Whether `Θ_tr(C_7) = ϑ` is open.** Prop 2.1 (the Lovász umbrella) refutes only the op-norm criterion, with trace weight `(7/3)^n`.

**Redirect options, if a tracial track is kept:**
- (a) a **growing-level** (`k(n) → ∞`) or **anchor-history-coupled** tracial relaxation (B49's escape clause), with the `G_27` root `< 9` as the first gate;
- (b) a *lower-side* experiment: an explicit tracial family on `C_7^{⊠3}` with `τ`-weight in `(33, 35]`. That would show quantum/tracial advantage, not a bound on `Θ`; label it accordingly.

Zero compute on the anatomy as specified.

---

## Track 4 — H3 positive-control decision on `G_27` only

**Lemma 4A (support structure; proved).**
- `G_27 = SRG(27, 10, 1, 5)` has `λ = 1`: every edge lies in exactly one triangle, and there is no `K_4`. Its clique complex is the generalized quadrangle **GQ(2,4)**: 27 points, **45 lines** of size 3, 5 lines per point.
- So clique-fitting 4-tensors are exactly `T = D + Σ_{L} T_L^{off}`, where `D` is diagonal and nonzero on all 27 vertices, and each `T_L^{off}` is supported on `L^4 ∖ diag`.
- The symmetric parameter count is `27 + 45·12 = 567`.
- Move 151's exact negative results:
  - `Sym^4(col(I − A))` contains no clique-fitting tensor;
  - the 9-line spread gives `9 = χ̄(G_27) = ϑ`.

  Both sit inside this model.

**Lemma 4B (exact sufficient certificate; proved).**
- `F^θ(T) ≤ ∏_i R_i^{θ_i}`, where `R_i` is the mode-`i` flattening rank: marginal spectra have support `≤ R_i`, so their entropy is `≤ log R_i`.
- **Any clique-fitting `T` on `G_27` with all four flattening ranks `≤ 8` (over `ℂ` or `ℚ`; finite-field ranks do not count) gives `Φ_θ(G_27) ≤ 8 < 9` for every `θ` simultaneously.** The certificate is exact linear algebra, with no Kempf–Ness or Gibbs dual needed.
- Lower limit: the diagonal-slice matrix `A_{a,v} = T_{a,v,v,v}` is a Haemers fitting of `G_27`, so `R_i ≥ minrk_ℂ(G_27) ≥ α = 6`. Haemers' rank-7 real matrix shows 7 is not excluded.
- **Primary Track 4 experiment:** a low-flattening-rank tensor completion on the 567-parameter GQ(2,4) line model, with target `R_i ≤ 8`, run locally (flattenings are 27 × 19,683 sparse).

**Honest scope.**
- No Beat-0A argument proves `Φ_θ(G_27) = 9` for all `θ`. Restriction and degeneration lower bounds reach only about `α`: an independent-set restriction gives 6, and GQ(2,1) grid sub-configurations give 3.
- A burial needs a genuinely new lower bound on `F^θ` over the line model.
- Step 4 on `C_7^{⊠2}` stays locked until a certified `< 9` witness on `G_27` exists (Move 151 rule).

---

## Track 5 — Lower corridor above Ocean `3.258858884021`

**Lemma 5A (Ocean BPTT: size of the move; numerical / heuristic).**
- Move 118 Track 3 reports a float64 excess of `+2.242e-5` at `t = 3.258858884021` (`K = 15`, BPTT plus `ℝ^{81}` completions). With M101's slope of about `1.415e9` per unit `t`, that is **`≈ +1.58e-14` in `t`**. This is `heuristic`, and the source file states so.
- The certified Ocean excess is `130061…597/2^{192} ≈ 2.072e-5` (`OCEAN_HULL.md`).
- **To certify:** rerun the **full-horizon** integer `2^{-192}` evaluator from round 0 at `t' = 3.258858884021 + δ`, and show positive excess, cross-checked with `ocean_adaptive.py`.
- **Legality audit** (OCEAN_HULL "The rule"): the BPTT schedule must be a **fixed, realization-independent** schedule whose private splits are attained by hull mixtures (`B(q)` feasibility). It must preserve the terminal-forest and decoding rules.
- **Value:** a genuine corridor move, but in the 14th decimal, with no decision impact. GO as a certification task only.

**Lemma 5B (the `G_710` / `G_bridge900` route; computer-assisted (exact), from Step 18 `TRACK1_REPORT.md` L29–31, L117–132).**
- `ϑ(G_710)^{1/5} = 3.260595` is an **upper cap** for this route (seat_psiC Thm B.1), not a rate.
- `α(G_710) = 367` (OPT). So `k = 1` is impossible inside `G_710`.
- At `k = 2`, Ocean needs `α(G_710^{⊠2}) ≥ ⌈Ocean^{10}⌉ = 135,101`, against `367^2 = 134,689` and `ϑ^2 = 135,822`. That is **36.4% capture** of the gap (**28.8%** for `G_bridge900`, `ϑ^2 = 136,119`).
- The best known is `134,753`, seeded (`5.6%` capture). Atom quotients give `134,753` **OPT** (a lower bound only for the uncompressed graph).
- **The `(1,1)`-port supply is 100% used:** only 6 such bridges exist in `ℤ_7^5 ∖ (I ∪ X)` for the tandon pair, and all are in `P_8`.
- **Redirect:** before any `d = 10` MIS grind, run an exact **port census** on candidate new frame pairs and triples (counts of `(deg_I, deg_X) = (1,1), (1,2), (2,1)` bridges). Only frame systems with a strictly larger low-degree port supply justify a `G_{710}`-style search.
- Related gate (B185 escape clause and M116): catalyst constructions need port ratio `b/a ≥ 0.258859`. `d6_M1120` sits at `0.172805`, i.e. 66.8% of that, so a 1.5× port-density increase is required first.

**Lemma 5C (lattice permutohedra are capped; proved plus numerical, Step 18 Thms 1A-1–1A-3).**
- Every zero-conflict continuous-torus lattice code is subject to the measured jamming wall at about **3.21** (best `d = 6`: 1,092 gives `3.209`). Every conflicting lattice loses at least 50% (`α ≤ det/2`, proved).
- `A_{n−1}^*` is a lattice. **KILL** it as a lattice code family. It survives only as a non-lattice gluing or shear device inside multi-frame constructions (`r12_gluing_loss.md` Law M3-D1).

**Other seeds.**
- The chiral 3,430 code at `d = 7` has rate `3.1993`; Ocean needs 3,904 (`+13.8%`).
- `d6_M1120` has rate `3.2256`; Ocean needs 1,198 (`+78`).
- Both are Q2-type searches. Any hit is a certified code, but neither has a mechanism-level reason to succeed.

---

## Cross-track rules for Phase 1

1. A kill or a corridor move requires exact verification of the full object: all `2401 × 2401` entries; all `3^n` points; a number-field solution for char 0; exact big-int `2^{-192}` replay from round 0.
2. Anything `> 500` dense runs on `wick`.
3. Diagnostics must be labelled diagnostics. This covers same-support non-lift, subgraph results, `Φ_s` without a relation set, finite tracial certificates, and finite `α_lift`.
4. H2 outcomes are reported against Lemmas 2A and 2B: state which **large-side** relation (if any) the result feeds into the Farkas LP.
