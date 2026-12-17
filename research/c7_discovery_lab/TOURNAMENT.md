# C7 DISCOVERY LAB — SPRINT 3–4 TOURNAMENT (FINAL)

**Date:** 2026-12-17. **Corridor unchanged:** $3.2588407547461085<\Theta(C_7)\le\vartheta(C_7)=3.3176672073940954$.
**Source:** proof-architect `TOURNAMENT_DRAFT.md` and `seats/proof-architect.md`; red-team-1 and red-team-2 audits; deep-dive outcomes in TEST_LOG.

## 1. Proof-architect scoring (pre-audit)

Six axes, 1–5: N novelty vs ledger; Q all-n quantifier; S specificity; F first-test feasibility; C calibration; R risk (higher = safer). Total /30; tie-break Q→N→F.

| ord | id | claim | N | Q | S | F | C | R | total |
|---:|---|---|---:|---:|---:|---:|---:|---:|---:|
| 1 | FI-4 | fractional-cover block-Marton; T-03 passed | 4 | 5 | 4 | 5 | 4 | 3 | 25 |
| 2 | NT-1 | Hasse-norm relaxation $D_{HN}$ | 5 | 4 | 4 | 4 | 5 | 2 | 24 |
| 3 | FS-1 | non-monotone polynomial cohomomorphism + connectedness | 5 | 5 | 4 | 3 | 3 | 2 | 22 |
| 4 | FP-2 | $\Phi_n\ge E_q[a]$ (second concavity in β; corrected) | 4 | 5 | 4 | 4 | 3 | 2 | 22 |
| 5 | AG-1 | level-3 type-limit SDP | 3 | 5 | 4 | 3 | 4 | 3 | 22 |
| 6 | FC-1 | K-flat design obstruction | 5 | 4 | 4 | 4 | 3 | 2 | 22 |
| 7 | AG-2 | PSD sign-rank Box-θ | 5 | 4 | 4 | 4 | 3 | 2 | 22 |
| 8 | FTC-2 | Chvátal–Gomory closure | 5 | 4 | 3 | 4 | 4 | 2 | 22 |
| 9 | AG-3 | θ-face affine-hull exchangeable θ-design | 4 | 3 | 4 | 5 | 3 | 3 | 22 |
| 10 | FTC-1 | symmetric SOS stories for Conj L∞ | 4 | 5 | 4 | 2 | 4 | 2 | 21 |
| 11 | NT-3 | $L_{pc}$ Fekete limit | 2 | 4 | 4 | 3 | 4 | 3 | 20 |
| 12 | CAR-2 | symmetry-broken θ-ceiling search | 3 | 3 | 4 | 4 | 3 | 3 | 20 |
| 13 | CAR-1 | Conj L∞ fixed-level Lasserre / τ(3) | 2 | 5 | 4 | 1 | 4 | 3 | 19 |
| 14 | FP-1′ | residual LC identity only | 1 | 5 | 4 | 1 | 4 | 4 | 19 |
| 15 | TC-3 | homological connectivity amplification | 4 | 3 | 4 | 3 | 3 | 2 | 19 |
| 16 | FI-3 | weighted-type Marton gap | 4 | 2 | 3 | 4 | 3 | 2 | 18 |
| 17 | TC-2 | Fadell–Husseini index of Ind | 5 | 2 | 3 | 3 | 2 | 2 | 17 |
| 18 | FS-3 | S-adic/JSR non-Perron construction | 4 | 3 | 2 | 3 | 2 | 2 | 16 |
| 19 | CAR-3 | never-written SDPI inequality | 3 | 4 | 1 | 2 | 2 | 1 | 13 |
| 20 | FC-4 | infinite-state Bratteli flow | 2 | 3 | 2 | 2 | 2 | 2 | 13 |

## 2. Red-team revisions

- **FI-4 Q=5→4, total 25→24.** FI-4 is θ-strength only (the iid θ-design saturates all faces) and cannot by itself prove $\Theta<\theta$; the proof-architect's own text said Q=4. It ties NT-1 at 24; the Q→N→F tie-break puts NT-1 first. **FI-4's T-03 test object was wrong**: it used KKT-p marginals (66-support) not the uniform 33-code. RT2 recomputed the correct uniform 33-code: margin +.03489785 (still passes); 108-code n=4 with correct α=1/3 passes +.108763. See TEST_LOG T-03 corrections.
- **NT-1 24→22.** The Fourier-inversion sketch omits a factor M: $\alpha_\xi=M\sum_d a_d\zeta^{\xi d}$. Inclusion order $D_{pc}\le D_{HN}$ is correct.
- **AG-1 22→20.** The 25 pair/172 triple counts are B1 local alphabets, not level-3 Lasserre variables; n=3 has 15,444 translation states (20 χ-orbits, 65 isotypic blocks, max 15,444²). The n=3 pair-type LP calibration is now closed at θ³ by ag1-tester.
- **AG-2 22→20.** $\Theta_{Box}\le\theta$ asserted without proof; blow-up wording. FI-3 18→16 (missing logs). FI-1/MH-1 unaffected (vacuous, T-01).
- **Universal-uniform claim false.** 'uniform∈S(H) for every H' is false (P3 counterexample); the correct T-01 proof uses vertex-transitivity of C7^k. T-01 stands.
- **Fractional-cover weights.** The n=4 all-pairs cover uses α=1/(n−1)=1/3, not 1/2.

## 3. Final lead ordering after deep dives

1. **FP-2′ / CJ-1 — response–Dirichlet LC budget** (best bet; see BEST_BET.md). The only surviving target that is coupled directly to a proved all-n implication via LC+SP+P3, with large margins. Corrected condition: $\Phi_n\ge E_q[a]$ (full) or $C_1\ge0$ (first truncation). T-04 passes at all tested points.
2. **NT-1 — Hasse-norm relaxation.** First n=2 test partial: optimal-face dimension 8 (not the claimed 28), Galois-covariant HN LP feasible at M=11, no admissible point yet; no kill.
3. **FS-1 — polynomial cohomomorphism + connectedness.** First test negative for recovered degree-2 cohomomorphisms (roots 3.0/2.56, corridor inside component); a degree≤6 isolator must be divisible by $m_\theta$; degree-3 candidate exactly $\Theta=\theta$.
4. **AG-1 — level-3 type-limit SDP.** n=3 pair-type calibration θ³ closed; the actual level-3 value remains blocked by the 15,444² block; 423-dim type-Lasserre block is the cheap next recurrence.
5. **FI-4 — fractional-cover block-Marton.** Passes corrected small tests (uniform 33-code, 3 33-code orbits, 108-code n=4 with α=1/3), but is θ-strength only and unproved. Its natural weighted-theta Shearer proof route FSθ is numerically false (T-07, SCS); the missing lemma is code-aware. Absent a new strictness input it is a test target, not an engine.

Next tier: FC-1 K-flat, AG-2 Box-θ, FTC-2 CG closure, AG-3 exchangeable θ-design, FTC-1 symmetric SOS, NT-3 L_pc, CAR-2, TC-2/3, FS-3/FC-4.

**Late field-history / wildcard memo (FHW-1..4)** was not in the proof-architect scoring pass. Its closures: Schrijver θ′ is not a spectral point but θ′(C7ⁿ)=θⁿ all n; HTS f* is θ and on vertex-transitive graphs is a ratio bound; DHJ expected to die; co-hom to G27^a has window k/n∈[0.607105,0.616299) (first candidate 13/8) with no small test. FHW-4 is a narrow unexecuted idea, not in top five.

**After the 01:00 deep-dive updates:** FI-4 proof route FSθ is numerically false (T-07, SCS; CLARABEL pending). NT-1 n=2 attempt partial (T-05). FS-1 first test negative (T-06). AG-1 calibration closed. C1 exact n=2 target fixed, certificate not built (T-08). No ranking changed in substance; no corridor move.
