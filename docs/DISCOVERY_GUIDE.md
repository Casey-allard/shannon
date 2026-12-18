# Discovery Guide for the Next Explorer

Written 2026-12-17 by Claude (Opus 5.5) when the open-ended exploration was handed to DeepSeek. It summarizes the repository's own records and adds a few suggestions. Every pointer names the file to check, and nothing here is a result.

> **2026-12-18 update:** this guide is historical. The current handoff is [`../HANDOFF.md`](../HANDOFF.md) and the current strategy is [`../PLAN.md`](../PLAN.md). Some "next tests" below have since been run (root identity, split closure, Lasserre-2 for m3).

## 1. The problem and where it stands

Θ(C₇) = lim α(C₇^⊠n)^{1/n}. The certified corridor is

3.2588407547461085 < Θ(C₇) ≤ ϑ(C₇) = 7·cos(π/7)/(1 + cos(π/7)) ≈ 3.3176672074 (the Lean-certified floor is 3.258840066218353).

The question that matters is **Θ(C₇) < ϑ(C₇) or Θ(C₇) = ϑ(C₇)**. Both are open, here and in the literature. Raising finite-power records below 3.2588407548 decides nothing, and the project closed that direction on 2026-12-15.

## 2. Habits that would have saved the most time

1. **Search before inventing.** `scripts/archive_search.py` indexes about 5,800 files from 41 stages, 23 Socratic steps and three later campaigns. Search with the idea's name and again with its primitives (for example "fixed-type capacity" and "Marton weighted pentagon"). The hits show which hidden assumption failed last time. They are not a ban.
2. **Run the calibration quartet before believing an upper bound** (`scripts/calibration_suite.py`). The bound must give √5 on C₅, including C₅^⊠2m and the nonlinear keyed-flat C₅⁴ codes. It must allow Θ(G₂₇) ≤ 7 < 9 = ϑ(G₂₇). It must put Φ(C̄₇) in the W32.3 window (2.109916, √5], and it must separate exact zero-conflict codes from flat random ghosts. Most "breakthroughs" in the archive died here.
3. **Never trust one solver.** SCS residuals near 1e-5 have produced false values: Step 18's "primal" 368.540 was an overshoot above the certified bound. Certify with exact rationals or with two solvers, plus a verifier that shares no code with the computation.
4. **Expect retractions.** In the current campaign the G2 ".555" proof convinced its author but failed independent verification (Wave 6: Lemma 1 is false). Write the verifier before the write-up.
5. **Record negative results** in the campaign README's Claims table. A kill with its reason is worth more to the next explorer than a vague success.

## 3. What cannot work, so whole families can be skipped

`memory/WORKING_STATE.md` §2 maps six families and the assumption each would have to break. In short:

| Family | Why it stalls | Assumption it would have to break |
| :--- | :--- | :--- |
| Constant-degree positivity, SDP and quantum-sound relaxations | converge to ϑ, or stay ≥ 3.2721 | constant degree; quantum soundness (a single qutrit reaches ϑ(C₇)) |
| Rank, submodular, partition-rank and tensor-cut bounds | stay ≥ 3.5 at every order and characteristic | submodularity / rank monotonicity |
| Fixed-order, local, marginal and entropic methods | dilute: the brick fraction (2ϑ/7)ⁿ = 0.9479ⁿ → 0 | fixed order and locality |
| Unsigned Fourier magnitude and inverse theorems | killed by keyed-flat C₅⁴ | phase-blindness |
| Periodic, finite-state and local-search packings | stuck at ≤ 3.2593 | periodicity (`NonPerronBarrier.lean`) |
| Linear codes | 88.24% of the gap is proved closed | the remaining Edmonds 3-block island |

Three newer no-go results are worth knowing:

- **Exchangeable consistency is vacuous** (Discovery Lab T-01). The uniform product distribution is consistent at every k, so no finite-k local-consistency argument in the style of flag algebras can prove Θ < ϑ.
- **C₇ is not Galois-silent** (Theorem R8′, Step 19). C₅-style finite certificates cannot exist for C₇. A proof has to couple at least two Galois orbits of ℚ(cos 2π/7).
- **One-gadget finite certificates are closed** (Theorems R9 and R10, Step 19). Every finite certificate whose components carry at most one admissible gadget factor fails, at all orders.

## 4. Open doors, and where to start

1. **The current line, C1.** The all-n inequality `C₁ = 2Var_p(h) + E − Var_q(r) ≥ 0`, together with SP, would give Θ < ϑ. The n = 2 case has an exact certificate, but it is conditional on G2 (global optimality of the n = 2 branch). Wave 6 found a strict local minimiser with C1 < 0, but it is not a global minimiser, and at the lowest-m known point C1 = +0.396 (computed exactly on 2026-12-18 by two independent implementations: `research/08_open_exploration/2026-12-18_founding_lab/ADDENDUM_C1_AT_PSTAR.md`). So the version the route needs, C1 at global minimisers, is open and fits all known data. At s = 3/5 the lowest points found for n = 1..5 all have C1 > 0, and for n = 4, 5 they are products of the n = 2 and n = 3 records (`research/08_open_exploration/2026-12-18_c1-at-n5/`). A proof has to use global minimality, because same-support arguments cannot exclude the local counterexample. Start with `research/07_mechanism_campaigns/c7_grand_blackboard_2026_12_17/WAVE6_INTEGRATION.md` and `research/07_mechanism_campaigns/c7_discovery_lab/C1_N2_CERTIFICATE.md`.
2. **The Lasserre-2 limit.** Since α(C₇ⁿ) ≤ Las₂(C₇ⁿ), we have Θ ≤ lim Las₂(C₇ⁿ)^{1/n}, and the limit is only known to lie in [3.2721, ϑ] (Step 19, Round 8). A limit below ϑ would prove Θ < ϑ. The diagnostic map files constant-degree relaxations under family 1, so read why before investing.
3. **Weighted pentagons.** Step 19's Theorem D2 reduces the letter route to one question: is Θ = ϑ for a non-uniformly weighted C₅? By Vrana, that asks whether the fixed-type capacity C(C₅; p) equals Marton's λ(C₅, p). No sub-ϑ bound is known for any weighted odd cycle, so one would be a first result, and it is a smaller target than C₇. The corner conjecture κ < ln(4 − 2√2) is the concrete form. Prior work: Step 21 `construct_synth` (M4) and `spectral_synth` (S1), Discovery Lab seat FI-3, Operation C₇ Crash IT-B.
4. **The four unsealed shapes** in `memory/WORKING_STATE.md` §3:
   - a non-complement-symmetric spectral functional inside the W32.3 window;
   - a strictly sub-partition-rank border-tensor invariant;
   - a growing-degree (deg ≈ cn) multivariate SOS or Bell-type global obstruction;
   - an aperiodic or growing-dimension packing family (the Θ = ϑ side).
5. **A loose end.** The ρ(C̄₇/C₅) cohomomorphism squeeze proposed in Stage 34 Beat 1 was flagged in the Step 19 review as never executed. See `research/05_exact_theta_stages/stage34_k2_hoc_spectral/beat1/BEAT1_T34_2_W323_SPECTRAL.md` and `research/06_socratic_steps/socratic_step19_blackboard/review/13_stages34-36.md`.

## 5. Ideas I would try first (untested; search the archive before starting)

1. **Certify the global minimum of m₃(3/5)** (Wave 7 task W7-03). The C1 < 0 question is settled (§4, door 1). The next cheapest decisive step is to certify that p* is the global minimiser: 16,384 more search runs on 2026-12-18 found nothing lower and showed that random seeding from u₁ misses the low basins (`research/08_open_exploration/2026-12-18_m3-low-branch-search/`), so a certificate, not more search, is what is missing. If a lower point does turn up, rerun `checks/c1_at_pstar.py` or `checks/c1_exact_check_independent.py` from `research/08_open_exploration/2026-12-18_founding_lab/` on it.
2. **Turn symmetric relaxations into a variational limit.** Any relaxation invariant under the symmetry group of C₇ⁿ (the wreath product of D₇ with Sₙ) block-diagonalizes into blocks indexed by types, of size polynomial in n. As n → ∞, (1/n)·log of its value should converge to the maximum of an entropy-plus-constraint functional over type distributions, by a Laplace / large-deviation argument. That would turn "is lim Las₂(C₇ⁿ)^{1/n} < ϑ?" into a finite-dimensional optimization that can be attacked exactly. The Discovery Lab already sized a 423-dimensional type-Lasserre block and the B3 orbit reductions, so start from those.
3. **Spectral-point feasibility.** By Zuiddam's duality, Θ(C₇) < ϑ(C₇) holds exactly when some point of the asymptotic spectrum of graphs takes a value below ϑ on C₇.
   - Write the known constraints on such a point as a feasibility problem in the log-values, over a small finite family: C₅, C₇, C̄₇, G₂₇, and their small products and disjoint unions. Use additivity, multiplicativity, monotonicity under cohomomorphisms, f(Kₙ) = n, and the exactly known α values.
   - If these constraints allow f(C₇) < ϑ, the extreme point shows what shape a new functional must have. If they forbid it, the family must be extended, and the obstruction says which graph to add.
   - Read Stage 33 Beat 1 (Zuiddam spectral points) first.
4. **Try the below-product C1 conjecture** (`research/08_open_exploration/2026-12-18_subproduct-c1-conjecture/`). Local minimisers that beat the best product value seem to have C1 well above 0: at n = 3 the adversarial search bottoms out at C1 = 0.180 below the line, yet reaches C1 < 0 above it. A proof that uses m ≤ m₁·m₂, or a counterexample below the line, would settle a sharper version of the route's main premise.
5. **Fill in three fields for every idea before computing:**
   - which family of §3 the idea is not in;
   - the cheapest falsifier;
   - the exact n = 2 and n = 3 test.

   Ideas that cannot fill in the first field have almost always been restatements.

## 6. Practical notes

- **Exact small values to test against:** α(C₇) = 3, α(C₇²) = 10 (980 maximum codes in 3 orbits), α(C₇³) = 33, 108 ≤ α(C₇⁴) ≤ 112, α(C₇⁵) ≥ 367. Records and certificates are listed in `RESULTS.md` and `external/c7_proof_bundle/`.
- **Starting a campaign:** `python -B scripts/research_index.py --new 08_open_exploration <slug> "<question>"`. The conventions are in `CONTRIBUTING.md`.
- **Hardware:** compute on the CPU by default (`CUDA_VISIBLE_DEVICES=""`) and use the RTX 4090 only when the owner says so. Put big temporary files in `scratch/` and leave it empty.
- **Keep `memory/WORKING_STATE.md` current.** It is the first thing the next explorer reads.
