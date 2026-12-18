# Wave 1 synthesis — Pan-Math Synthesis Swarm for Θ(C₇)

**Seat:** L4 integration, INT-3 (synthesis architect); tree `tree-a3967fe5876f7a10`, task `INT-3`.
**Inputs:** the full `wave1/` ledger (`wave1/ledger.json` and `wave1/LEDGER.md`, built by `tools/build_ledger.py` from 24 passports, 24 field-expert files / 48 cards, 12 fusion files / 20 cards, 36 red-team files / 68 adjudicated target entries), `INT-1-portfolio.json`, `INT-2-critique.json`.
**Status:** synthesis only; no new claims beyond the ledger.

**Truth anchor (unchanged).** `3.258840066218353 <= 3.2588407547461085 < Θ(C7) <= vartheta(C7) = 3.3176672073940954`. Both branches remain open. **Wave 1 moves no corridor and proves no new Θ(C₇) route.**

## 1. What the swarm found

- **The forward pass is complete and fully adjudicated.** 24/24 field passports, 24/24 field-expert files (48 mechanism cards), 12/12 fusion files (20 fusion cards), 24/24 field red teams and 12/12 fusion red teams. Red teams returned **68 target entries: 30 KILLED, 37 WEAKENED, 1 SURVIVES** (field layer 20 KILLED / 27 WEAKENED / 1 SURVIVES; fusion layer 10 KILLED / 10 WEAKENED). There are 66 distinct target ids because `X05` and `X09` each collide across two fusion files; those collisions must be renamed. Counts agree with INT-1 and INT-2.
- **No new all-n mechanism, no new spectral point, no corridor movement.** The six-entry portfolio below is recorded theory, a finite diagnostic, or a local obstruction. The only SURVIVES verdict, F17-C1, is a proved n=1 Hessian obstruction, not a positive route. No finite-level number is a Θ bound.
- **The no-go map gained exact, reusable pieces** (the hard kills of §5, plus the exact local obstructions: the n=1 Fisher–Rao Hessian, the p-adic eigenvalue-count failure, the Euler-characteristic vanishing, the finite-abelian spectral-synthesis triviality, and the Krawtchouk–Gram low-rank identity). None reduces to a new capacity bound.
- **The fusion layer produced no live bridge.** 10 of 20 fusion cards were killed outright; all ten surviving fusion cards were WEAKENED. Only F24↔F02 (X12) carries a formal object that is not a recorded restatement or a local obstruction.

## 2. Top survivor objects (reconciled portfolio, ≤6)

The ranking adopts INT-2's corrected portfolio; where INT-1 differed, the difference is recorded in §6.

| # | object (id) | status | falsifier / kill condition | next probe |
| :--- | :--- | :--- | :--- | :--- |
| 1 | **X12 cluster** — three-point-completed four-point flag cone; repaired parents F02-C1, F24-C1 | test, WEAKENED; n=2 type-constant repaired cone is **numerically θ-tight** (CLARABEL+SCS; float P min eig −2.8e−10, residuals ≤3.4e−9) | a tensor-stable/all-n feasible family with `U_n^{flag,1/n} → θ`, or proof the added constraints cut nothing (the n=2 falsifier has fired numerically) | fix cone containment and the F24 repairs; exactly re-certify the existing n=2 point; then exact n=3 type-constant feasibility |
| 2 | **F04-C1** — asymptotic weighted-inertia capacity κ; known bound `Θ ≤ κ ≤ H_f^R`, `κ(C5)=√5`, `ν₁(C7)=3`, `11 ≤ ν₂(C7) ≤ 12` | test, WEAKENED; known weighted-inertia bound only; no new all-n mechanism | exact `ν₂=11` ⇒ `Θ < θ` outright; `ν₂=12` leaves n≥3 and `κ<θ` open; no certified decision method for ν₂ is established | verify an exact rational decision method for ν₂ first |
| 3 | **F17-C1** — Fisher–Rao/Hellinger geodesic Prékopa–Leindler refuted at n=1 | obstruction, **SURVIVES** (the only SURVIVES); exact H^FR eigenvalue −0.092757 on the uniform law at s=3/5 | an error in the exact H^FR eigenvalue; a non-Hessian argument would bypass, not refute, the indefinite Hessian | close as a local obstruction; no Θ bound |
| 4 | **F06-C2** — FI-4 fractional-cover Λ-Shearer defect | conjecture, WEAKENED; recorded FI-4 verbatim plus one untested n=4 cover `{12},{13},{23}` at 1/2 and `{4}` at 1 | one independent C and fractional cover with `Σ α_j Λ_{B_j}(q_j) < log\|C\|`; finite margins are diagnostics only | three 49-dim and one 7-dim theta-body SDPs against log108 on the 108-code |
| 5 | **F03-C2 / F05-C1** — level-3 Lasserre limit L₃<θ and the n=3 χ=0 423-block | test/conjecture, WEAKENED; recorded AG-1 / L₃ | full-SDP dual or all-n lower bound `L_d=θ` for every d≥3; a value 33 certifies only `Las₃⁺(C7³)=33`, and >33 proves nothing | exact χ=0 423-block after enumerating the size-5/6 G₃-orbits |
| 6 | **F16-C1** — Chvátal–Gomory rank profile cg_r / γ_r | obstruction, WEAKENED; recorded FTC-2; `cg₁(C7)=3`, `10 ≤ cg₁(C7²) ≤ 49/3`, `γ_r ≥ Θ`; no strong-product law for any fixed r≥1 | an all-n `cg_r(C7^n) ≤ (θ−ε)^n` for some r; `cg₂(C7²) ≥ θ²` would exclude only r≤2, with no exact method supplied | no cheap cg₂ method; keep as recorded question only |

**Everything else WEAKENED is a recorded restatement, a definition, or a local no-go and is not a route:** F01-C2, F03-C1, F05-C2, F07-C2 (recorded J09), F08-C1 (Λ_α definition), F09-C1, F10-C1, F10-C2, F11-C2, F12-C1, F12-C2, F13-C2, F14-C1, F15-C2, F18-C2, F19-C2, F20-C1, F20-C2, F23-C2, F24-C2; and fusion X01, X03, X04, X05 (F01↔F17), X07, X08, X09 (F16↔F15), X10, X11. F02-C1 and F24-C1 survive only as the repaired parents of X12.

## 3. The common missing lemma

**None yet.** INT-1 and INT-2 agree. The six portfolio entries share no defined lemma. The nearest common requirement — a tensor-compatible all-n strict-gap certificate — restates the open problem and must not be promoted to a lemma. `L_d = θ` for every d≥3 is only the closure condition of the level-3 Lasserre lane. No object in the ledger, if proved, would feed two independent portfolio entries.

## 4. Strongest field pairs

No fusion survives as an all-n mechanism. Ranked by residual content:

| pair | fusion cards | result |
| :--- | :--- | :--- |
| **F24 ↔ F02** | X12 (W), X12b (K) | **Only live formal object:** repaired three-point-completed four-point/flag cone; n=2 type-constant version numerically θ-tight; next fix containment, exact rational re-certification, n=3. |
| **F07 ↔ F03** | X08 (W), X09 (K) | Exact all-n identity `f_τ = m_n⁻¹ Σ_κ G_{τκ} H_κ`, `K = m_n⁻² G Cov_p(H) Gᵀ`; `rank K ≤ n` (1 at n=1, 2 at n=2); confines q_s covariance, not the full 1RSB/ten-type kernel. X09: LC_n ⇔ Θ_n^tc≥0 is false (n=1: Φ₁=2990340/9803161 vs Θ₁=1626840/9803161). Diagnostic only. |
| **F23 ↔ F04** | X11 (W), X11b (K) | Clean exact local no-go: order-free p-adic eigenvalue counts fail (C5,p=2: ν₂=1<2; C7,p=7: ν₇=0); no capacity. |
| **F06 ↔ F20** | X02 (K) | Cleanest hard kill: theta-corner entropy is not submodular at n=3 (27-word code; −0.02901745; dual solvers agree <1e−8). |
| **F10 ↔ F19** | X04 (W), X05 (W, duplicate id) | Fekete + nonnegative-majorant tautology; stationary quotient `D_pc^stat(7,n)=3^n`; no new amplifier. |
| **F16 ↔ F15** | X09 (W), X09b (K) | Rational-growth no-go is elementary and already in F16-C2's kill; no F15 ingredient used. |
| **F01 ↔ F17** | X05 (W) | Collapses to the F01-only shell-extremal bound `R_n(β) ≤ (θ−δ)^n`; no analytic content. |
| **F12 ↔ F14** | X03 (W), X03b (K) | K₀-state cap `(7/2)^n` = recorded 3.5 wall; noncommutative K-index is zero. |
| **F08 ↔ F11** | X07 (W), X07b (K) | θ-body sandwich only; `LinLas_{2,1}(4)=63.257` vs `M₂(4)=49` kills the equality; rank-separator LP killed. |
| **F09 ↔ F18** | X01 (W) | Fourier–Gale mask = Stage-18 circulant floor; exhaustive n=2: only `E=Z₇²\{0}` strictly feasible (Φ_FG=49). |
| **F22 ↔ F13** | X10 (W) | `χ_c(X_N(G)) = i(G)^N`; ungraded Euler micro-entropy is identically zero. |
| **F05 ↔ F21** | X06 (K), X06b (K) | Keyed selection + K17-1 refutes the block-LP conjecture; tilt test ill-posed at zero weights. |

**Strongest for a second pass:** only F24↔F02. F07↔F03 and F23↔F04 are closed as diagnostics/obstructions; the remaining pairs are dead bridges.

## 5. Hard kills

| target | hard witness | what it kills |
| :--- | :--- | :--- |
| X02 | explicit 27-word independent set in C7³: `F(12)+F(13)−F(123)−F(1) = −0.02901745` (CLARABEL+SCS agree to <1e−8) | submodularity of the theta-corner entropy profile; the Lovász–Edmonds–Shearer route to FI-4 |
| F02-C2 | 3-dim B-free `U ≤ F7⁵`; uniform p=1/10 thinning of `U^m` has `H(S_m)/\|S_m\| → 0` while `\|S_m\| = Θ(7^{3m})`; C5 analogue also false | Conjecture H, X12b, box half-density linearization |
| F21-C1, X06 | keyed selection gives exactly r-uniform independent sets with `R₆ → ∞` (K17-1 strict-Hölder product) | any (r,η)-global ⇒ R₆≤C theorem; the isotypic-block LP conjecture |
| F22-C1 | Hiai–Petz `χ_proj = −∞` on orthogonality pairs, codimension `2αβN²` | projection free-entropy capacity; F22-C1 is +∞, not a finite bound |
| F11-C1 | any rank separator φ gives `θ(C7)^d = θ(G_d) ≤ θ(H_{s,N,r}) = 7^{N(s−r)} ≤ R` | every rank-separator LP below θ; also X07b |
| F23-C1 | proved `α(G)α(Ḡ)−1 ≤ F(G) ≤ α(G)α(Ḡ)`, hence `Φ=Θ·Θ̄` and `Φ(C7) ≥ 6.51768 > θ` | the mixed-volume/BKK capacity route (vacuous) |
| F17-C2 | `δ₀^{⊗n} ∈ M_{n,k}(ε)` eventually; `R₆ ~ (1/15)·9.26381787ⁿ` | local/global marginal rigidity ⇒ R₆ bound |
| F15-C1 | C7² ≡₃ C7³ but ≠₄ (explicit alternating rank-4 sentence); `ℓ₂=4<5` | first-order visibility-threshold conjecture at n=2 |
| F13-C1 | exact F₂ barcode of C5⊠C5: `(0,1)^24,(1,2)^74,(2,3)^25` vs predicted `(0,1)^8,(1,2)^8,(0,2)^16` | skeletal-barcode Künneth multiplicativity |
| F01-C1 | Caro–Wei: the shell conjecture is equivalent to Θ<θ | no independent shell-supersaturation route |
| F08-C2 | axioms (a)+(b) admit `K_n = cone{v_I v_Iᵀ}`, `θ_K = α`; θ_K ill-typed | hyperbolicity-cone escape |
| F07-C1 | n=1: `s²Φ₁=.082336 < Θ₁=.161084 < Φ₁=.267358` | the `Θ=Φ` identity and the thermal-curvature card (duplicate) |

The remaining KILLED verdicts (F04-C2, F06-C1, F09-C2, F14-C2, F16-C2, F18-C1, F19-C1, F21-C2, F22-C2, X03b, X05 (F10↔F19), X06b, X07b, X09b, X11b, X12b) are recorded with reasons and witnesses in `wave1/ledger.json`.

## 6. Dissents and unresolved items (recorded, not smoothed)

- **F01-C1 witness:** the card reports an n=3 63-set with e₃=161; the red team found no witness (greedy reached only 49). Withdraw or supply the set.
- **F24-C1 / X12 cone identity:** F24-C1's red team calls its n=2 flag SDP uncomputed; X12's red team computes the repaired type-constant n=2 cone as θ-tight (float). INT-2 notes X12's n=2 feasible point already passes F02-C1's autocorrelation test, so INT-1's "untested" label is contradictory unless the cones are shown distinct. Unresolved: cone containment; the n=2 answer is numerical, not exact.
- **F17-C1 scope:** INT-1 treats the Hellinger/Fisher–Rao route as closed; the red team and INT-2 restrict the kill to Hessian/geodesic convexity. Corrected falsifier: an eigenvalue error, not a non-Hessian bypass. A non-Hessian Prékopa–Leindler statement is admissible only with a formal object and theorem schema.
- **F03-C2 / F05-C1 success criterion:** both invoke the same 423-dim B₃-trivial χ=0 block. Reconciled here: 33 certifies `Las₃⁺(C7³)=33` only; no all-n closure without `L_d=θ` for every d≥3. Any value >33 proves nothing.
- **INT-1 vs INT-2 ranking:** INT-1 ranked F04-C1 first on all-n novelty and F17-C1 third because it was the only SURVIVES; INT-2 rejects both readings (F04-C1 is a known bound; F17-C1 is a local obstruction). This memo adopts INT-2's corrected portfolio: X12 leads as the strongest formal object, F04-C1 is retained only as a finite decider, and every other WEAKENED residue stays unpromoted.
- **F04-C1 bracket / F02-C1 identity:** the corrected F04-C1 bracket is `11 ≤ ν₂ ≤ 12` (not `10 ≤ ν₂ ≤ 12`). F02-C1's genuinely untested content is the autocorrelation-square identity `Σ_e T(d,e) = r(d)²`, and the Stage-26 θ⁴ lift fails it.

## 7. Recommended next round

1. **Backward revision before new probes.** Repair or withdraw the six portfolio cards to match their `surviving_scope`/`required_fix`; rename the colliding `X05` (F10↔F19 vs F01↔F17) and `X09` (F07↔F03 vs F16↔F15) cards.
2. **X12 / F02 / F24 first.** Fix cone containment and the F24 repairs, then exactly re-certify X12's existing n=2 point before any n=2 re-test; n=3 type-constant feasibility is the next decisive test. The n=2 θ-tight result is numerical (float), not a cut.
3. **F04-C1.** Determine whether exact `ν₂(C7²)` has a certified decision method before promising a decider; `ν₂=11 ⇒ Θ<θ`, while `ν₂=12` leaves n≥3 and `κ<θ` open.
4. **Finite diagnostics only, not routes.** F06-C2's n=4 cover `{12},{13},{23}(1/2)+{4}(1)` and Λ₃ at the 33-code (three 49-dim and one 7-dim theta-body SDPs against log108); F03-C2's exact χ=0 423-block after enumerating the size-5/6 G₃-orbits; F16-C1 has no cheap `cg₂` method.
5. **Close F17.** Treat F17-C1 as a validated local obstruction; accept a non-Hessian alternative only with a formal object and theorem schema.
6. **No promotion.** Do not promote any WEAKENED residue to a route; no corridor claim without a proof. The next wave should open with the revision pass on the six cards and the two ID collisions, not with fresh probes.

---

*Provenance: `wave1/LEDGER.md` and `wave1/ledger.json` were generated from the agent messages by `python3 -B tools/build_ledger.py`. This memo and `INT-3-synthesis.json` are INT-3's readout; INT-1 and INT-2 remain the earlier integration records.*
