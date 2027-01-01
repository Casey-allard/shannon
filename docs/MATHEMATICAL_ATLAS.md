# Mathematical Atlas — $\Theta(C_7)$ Concept-Indexed Knowledge Graph

**Updated** 2026-12-31
**Purpose:** Single concept-indexed map of the entire repository organized by **mathematical domain** (not chronology), covering all **185 obstruction buckets**, certified Lean 4 theorems, exact-$\mathbb{Q}$ certificates, and verified finite benchmarks.
**Machine-readable twin:** [`docs/OBSTRUCTION_MATRIX.json`](OBSTRUCTION_MATRIX.json) (query with `python3 -B scripts/atlas_query.py`).  
**What to invent next:** [`docs/SYNTHESIS_PLAYBOOK.md`](SYNTHESIS_PLAYBOOK.md) (4 open seams + cross-angle synthesis matrix).
**Live state:** [`memory/WORKING_STATE.md`](../memory/WORKING_STATE.md).

> **Status tags:** `proved (Lean)` · `proved (written)` · `computer-assisted (exact)` · `numerical` · `refuted/closed` · `open`

---

## Certified Ground-Truth Corridor

$$\Theta(C_7) := \lim_{n \to \infty} \alpha(C_7^{\boxtimes n})^{1/n} = \lim_{n \to \infty} M_{\max}\!\big((\mathbb{R}/3.5\mathbb{Z})^n\big)^{1/n}$$

| Bound | Value | Status | Source |
|---|---:|---|---|
| Lean 4 pure-kernel lower bound | `3.258840066218353` | `proved (Lean)` | [`ShannonC7/Main.lean`](../ShannonC7/Main.lean) |
| Audited `d = 700` C23 lower checkpoint | `3.2588407547461085` | computer-assisted | [Stage 26 decision](../research/05_exact_theta_stages/stage26_theta_c7/integration/RESEARCH_DECISION.md) |
| Cycle24A `d = 700` local update (500M+ side pairs) | `3.258840754748926697…` | `computer-assisted (exact)` | [`meshulam-scaling-and-c24a-d700`](../research/08_open_exploration/2026-12-19_meshulam-scaling-and-c24a-d700/) |
| External row-dependent `d = 700` | `3.258840854198368...` | Historical Python replay and exact root interval | [December 17 record](../research/08_open_exploration/2026-12-18_founding_lab/checks/external_record/README.md) |
| Champagne sixty-round partial code | `3.2588576710968` | external, exact replay | [Move 100](../research/08_open_exploration/2026-12-28_move100-cross-disciplinary-blackboard/phase1_moves/EXTERNAL.md) |
| Champagne with 20 additional rounds | `3.2588576710969` | exact integer extension | [Move 100](../research/08_open_exploration/2026-12-28_move100-cross-disciplinary-blackboard/phase1_moves/EXTERNAL.md) |
| Lovász theta upper bound $\vartheta(C_7) = \frac{7\cos(\pi/7)}{1+\cos(\pi/7)}$ | `3.3176672073940954` | `proved (Lean)` | [`ShannonC7/LovaszC7.lean`](../ShannonC7/LovaszC7.lean) |
| Complement Lovász bound $\vartheta(\overline{C_7}) = 1 + \sec(\pi/7)$ | `2.109916264174742...` | `proved (Lean)` | [`ShannonC7/LovaszC7.lean`](../ShannonC7/LovaszC7.lean) |

Both $\Theta(C_7) < \vartheta(C_7)$ and $\Theta(C_7) = \vartheta(C_7)$ remain **open**.

---

**B53.** [Localized mixed pair avoidance](../research/08_open_exploration/2026-12-27_move97-localized-extraction/AVOIDANCE.md) has exact maximum $3^k A_{n-k}$. This rules out the original retention target on every optimizer even with adaptive block choice.

**B54.** [Permuted feedback trees](../research/08_open_exploration/2026-12-27_move97-localized-extraction/SUBCODES.md) refute the proposed full-line margin on near-capacity codes, even after subexponential thinning. The exact-optimizer case remains open.

**B55.** [Coupled Hall matchings](../research/08_open_exploration/2026-12-27_move97-localized-extraction/REPLACEMENT.md) on independent boxes and two unrestricted axes still permit all-order full-line scores of at least $3/4-o(1)$.

**S4.** [Partial cosets](../research/08_open_exploration/2026-12-27_move98-quotient-fibers/FIBERS.md) permit conflicts on the quotient. Dense lifts require near-full fractional Haemers rank on the support over the field of seven elements.

**B56.** [Trellis extraction](../research/08_open_exploration/2026-12-27_move98-quotient-fibers/EXTRACTION.md) excludes exponential loss at subexponential width for one check. [Average density](../research/08_open_exploration/2026-12-27_move98-quotient-fibers/DENSITY.md) suffices for arbitrary partial fibers at bounded width. The unrestricted graph problem couples an integral biclique cover of nonedges with an alternating matrix on edges.

**B57.** [Ordinary quotient theta](../research/08_open_exploration/2026-12-27_move98-quotient-fibers/FACE.md) forces uniform letter marginals. Deleting one vertex gives at most $729/140$. [Retaining a shared check](../research/08_open_exploration/2026-12-27_move98-quotient-fibers/SECTORS.md) restores physical marginal freedom on active positions. [All lengths admit a common positive bias](../research/08_open_exploration/2026-12-27_move98-quotient-fibers/PRODUCT.md). [Equal treatment of residual shifts](../research/08_open_exploration/2026-12-27_move98-quotient-fibers/BALANCE.md) would force uniformity. [Actual support graphs](../research/08_open_exploration/2026-12-27_move98-quotient-fibers/SUPPORT.md) carry an additional rate constraint.

**B58.** [Move 99](../research/08_open_exploration/2026-12-27_move99-configuration-entropy/README.md) separates typical random sets from near-rate configurations above the endpoint. Counting legal trajectories forces many potential directed contacts after partial relaxation. See B59 for simultaneous activation.

**B59.** [Shared guards](../research/08_open_exploration/2026-12-27_move99-configuration-entropy/ACTIVATION.md) can switch on many contacts together after random thinning. [Adaptive partitions](../research/08_open_exploration/2026-12-27_move99-configuration-entropy/SPLITTING.md) give a stronger necessary condition on a common near-rate state. The heptagon-specific contradiction remains open.

**B60.** [Orbit 467](../research/08_open_exploration/2026-12-27_move99-configuration-entropy/MASKS.md) has rigid two-mask restrictions in every direction yet admits simultaneous switches. Use [whole configuration counts](../research/08_open_exploration/2026-12-27_move99-configuration-entropy/PROFILE.md) and [private cells after a joint move](../research/08_open_exploration/2026-12-27_move99-configuration-entropy/MASKS.md#private-cells-after-a-joint-move).

**B61.** [Grid construction](../research/08_open_exploration/2026-12-27_move99-configuration-entropy/GRIDS.md) and [collision count](../research/08_open_exploration/2026-12-27_move99-configuration-entropy/TAGS.md) defeat every preassigned sublinear range of joint-mask tests at the true capacity. [Localized counting](../research/08_open_exploration/2026-12-27_move99-configuration-entropy/LOCAL.md) also bounds movement by the exterior support and the block size. Exact optimizers remain open.

**B62.** [Parity switches](../research/08_open_exploration/2026-12-27_move99-configuration-entropy/COVERS.md) require exponentially many valid products of per-label lists even when one product attains the limiting entropy. [Line menus](../research/08_open_exploration/2026-12-27_move99-configuration-entropy/LINES.md) count full assignments. [Couplings](../research/08_open_exploration/2026-12-27_move99-configuration-entropy/TRANSPORT.md) permit conflicts and lead to a sparse-list test on exact optimizers.

**M100.132–133.** [Schedule entropy and rare branches](../research/08_open_exploration/2026-12-28_move100-cross-disciplinary-blackboard/phase3_audit/OBSERVATION.md) · [Physical repair and strictness](../research/08_open_exploration/2026-12-28_move100-cross-disciplinary-blackboard/phase3_audit/RESET.md).

**M100.129–131.** [Port gain](../research/08_open_exploration/2026-12-28_move100-cross-disciplinary-blackboard/phase1_moves/PORT_GAIN.md) · [full switching law](../research/08_open_exploration/2026-12-28_move100-cross-disciplinary-blackboard/phase1_moves/CAVITY.md) · [binary families](../research/08_open_exploration/2026-12-28_move100-cross-disciplinary-blackboard/phase1_moves/BINARY_TEST.md).

**M100.127–128.** [Adjacent triples](../research/08_open_exploration/2026-12-28_move100-cross-disciplinary-blackboard/phase1_moves/JOIN.md) · [shared ternary lift](../research/08_open_exploration/2026-12-28_move100-cross-disciplinary-blackboard/phase1_moves/SHARED_LETTERS.md).

**M100.125–126.** [Extension](../research/08_open_exploration/2026-12-28_move100-cross-disciplinary-blackboard/phase1_moves/EXTENSION.md) · [two lifts](../research/08_open_exploration/2026-12-28_move100-cross-disciplinary-blackboard/phase1_moves/TWO_CORES.md).

**M100.124.** [Restoring the second pool](../research/08_open_exploration/2026-12-28_move100-cross-disciplinary-blackboard/phase1_moves/RESTORE.md).

**M100.122–123.** [Joint law](../research/08_open_exploration/2026-12-28_move100-cross-disciplinary-blackboard/phase1_moves/ROOT_LAW.md) · [matched plateau](../research/08_open_exploration/2026-12-28_move100-cross-disciplinary-blackboard/phase1_moves/MATCHED.md).

**M100.120–121.** [Mixed directions and cancellation](../research/08_open_exploration/2026-12-28_move100-cross-disciplinary-blackboard/phase1_moves/CANCELLATION.md).

**M100.118–119.** [Spectral support](../research/08_open_exploration/2026-12-28_move100-cross-disciplinary-blackboard/phase1_moves/GRID.md) · [prescribed lines](../research/08_open_exploration/2026-12-28_move100-cross-disciplinary-blackboard/phase1_moves/LINES.md).

**M100.116–117.** [Uniform pool projections](../research/08_open_exploration/2026-12-28_move100-cross-disciplinary-blackboard/phase1_moves/POOL_TAIL.md) · [replacement kernel](../research/08_open_exploration/2026-12-28_move100-cross-disciplinary-blackboard/phase1_moves/PLATEAU.md).

**M100.114–115.** [Loop marginals](../research/08_open_exploration/2026-12-28_move100-cross-disciplinary-blackboard/phase1_moves/ZERO_ROWS.md) · [equal-weight shifts and linear subtraction](../research/08_open_exploration/2026-12-28_move100-cross-disciplinary-blackboard/G64.md).

**M100.112–113.** [Randomness on selected rows](../research/08_open_exploration/2026-12-28_move100-cross-disciplinary-blackboard/phase1_moves/CORE.md) · [partial folding and centering](../research/08_open_exploration/2026-12-28_move100-cross-disciplinary-blackboard/phase1_moves/PARTIAL.md).

**M100.108–111.** [Dense loops](../research/08_open_exploration/2026-12-28_move100-cross-disciplinary-blackboard/phase1_moves/LOOPS.md) · [random perturbations](../research/08_open_exploration/2026-12-28_move100-cross-disciplinary-blackboard/phase1_moves/NOISE.md) · [frequency overlaps](../research/08_open_exploration/2026-12-28_move100-cross-disciplinary-blackboard/phase1_moves/FOLD.md) · [observation distance](../research/08_open_exploration/2026-12-28_move100-cross-disciplinary-blackboard/G63.md).

**M100.107.** [B132 quadratic control](../research/08_open_exploration/2026-12-28_move100-cross-disciplinary-blackboard/G62.md#review-and-strengthened-control).

**M100.104–106.** [B130 path certificates](../research/08_open_exploration/2026-12-28_move100-cross-disciplinary-blackboard/phase1_moves/PATHS.md) · [B131 uniform distance](../research/08_open_exploration/2026-12-28_move100-cross-disciplinary-blackboard/phase1_moves/POOLS.md) · [negative spectral mass](../research/08_open_exploration/2026-12-28_move100-cross-disciplinary-blackboard/phase1_moves/SPECTRAL_MASS.md).

**M100.103.** [B129 sparse weighted mass](../research/08_open_exploration/2026-12-28_move100-cross-disciplinary-blackboard/phase1_moves/ANNEAL.md) · [norm proof](../research/08_open_exploration/2026-12-28_move100-cross-disciplinary-blackboard/phase1_moves/NORM.md).

**M100.102.** [B128 subset deficit and redistribution](../research/08_open_exploration/2026-12-28_move100-cross-disciplinary-blackboard/phase1_moves/BALANCE.md).

**M100.98–100.** [B125 middle levels](../research/08_open_exploration/2026-12-28_move100-cross-disciplinary-blackboard/phase1_moves/MIDDLE.md) · [B126 binary projections](../research/08_open_exploration/2026-12-28_move100-cross-disciplinary-blackboard/phase1_moves/LIFT_ENTROPY.md) · [B127 distance and lists](../research/08_open_exploration/2026-12-28_move100-cross-disciplinary-blackboard/phase1_moves/DISTANCE.md).

**M100.96–97.** [B123 mixed rows](../research/08_open_exploration/2026-12-28_move100-cross-disciplinary-blackboard/phase1_moves/FEED.md) · [B124 quadratic incidence count](../research/08_open_exploration/2026-12-28_move100-cross-disciplinary-blackboard/phase1_moves/VERTICAL.md).

**M100.95.** [B122 signed cycle cliques and the five-layer gap](../research/08_open_exploration/2026-12-28_move100-cross-disciplinary-blackboard/phase1_moves/SURPLUS.md).

**M100.92–94.** [B119 overlaps](../research/08_open_exploration/2026-12-28_move100-cross-disciplinary-blackboard/phase1_moves/OVERLAPS.md) · [B120 local control](../research/08_open_exploration/2026-12-28_move100-cross-disciplinary-blackboard/phase1_moves/REGULAR.md) · [B121 forest proof](../research/08_open_exploration/2026-12-28_move100-cross-disciplinary-blackboard/phase1_moves/FOREST.md).

**M100.89–91.** [B117, affine rate gap](../research/08_open_exploration/2026-12-28_move100-cross-disciplinary-blackboard/phase1_moves/RESIDUAL.md) · [B118, six-letter quotients](../research/08_open_exploration/2026-12-28_move100-cross-disciplinary-blackboard/phase1_moves/SIX_QUOTIENTS.md).

**M100.87–88.** [B116, boundary forms, edge lifting and the degree-three density bound](../research/08_open_exploration/2026-12-28_move100-cross-disciplinary-blackboard/phase3_audit/G56.md).

**M100.85–86.** [B115, all affine triangles and exact order five](../research/08_open_exploration/2026-12-28_move100-cross-disciplinary-blackboard/phase1_moves/TRIANGLES.md) · [First full-theta output relation](../research/08_open_exploration/2026-12-28_move100-cross-disciplinary-blackboard/phase1_moves/../phase3_audit/G55.md).

**M100.82–83.** [3D slices and tilted projections](../research/08_open_exploration/2026-12-28_move100-cross-disciplinary-blackboard/phase1_moves/SLICES.md) · [B114, exact fourth-order obstruction](../research/08_open_exploration/2026-12-28_move100-cross-disciplinary-blackboard/phase1_moves/FOURTH.md).

**M100.79–80.** [B112, sharp cost two in two sparse families](../research/08_open_exploration/2026-12-28_move100-cross-disciplinary-blackboard/phase1_moves/NETWORK.md) · [B113, overlap and triangles](../research/08_open_exploration/2026-12-28_move100-cross-disciplinary-blackboard/phase1_moves/OVERLAP.md).

**M100.77–78.** [B110, unary prediction](../research/08_open_exploration/2026-12-28_move100-cross-disciplinary-blackboard/phase1_moves/UNARY.md) · [B111, two mixed endings](../research/08_open_exploration/2026-12-28_move100-cross-disciplinary-blackboard/phase1_moves/MIXING.md). One affine letter on two boards can preserve theta. Two on the same pair cannot.

**M100.76.** [B109, harmonic separator and pair dispersion](../research/08_open_exploration/2026-12-28_move100-cross-disciplinary-blackboard/phase1_moves/COUPLING.md). Every 49-point restriction of the degree-22 square loses theta.

**M100.74–75.** [B107, tree merges](../research/08_open_exploration/2026-12-28_move100-cross-disciplinary-blackboard/phase1_moves/TREE_WIDTH.md) · [B108, two theta-tight quotient classes and joint endings](../research/08_open_exploration/2026-12-28_move100-cross-disciplinary-blackboard/phase1_moves/MELODY.md).

**M100.71–73.** [Directional ranks](../research/08_open_exploration/2026-12-28_move100-cross-disciplinary-blackboard/phase1_moves/DIRECTIONS.md) · [Scheduled corrections](../research/08_open_exploration/2026-12-28_move100-cross-disciplinary-blackboard/phase1_moves/WALKS.md) · [B106, fixed width and 388-state calculation](../research/08_open_exploration/2026-12-28_move100-cross-disciplinary-blackboard/phase1_moves/FRONTIER.md) · [G51 cubic transfer](../research/08_open_exploration/2026-12-28_move100-cross-disciplinary-blackboard/phase3_audit/G51.md).

**M100.68–69.** [B105, balanced types and short cycles](../research/08_open_exploration/2026-12-28_move100-cross-disciplinary-blackboard/phase1_moves/CYCLES.md) · [Systematic normal form and midpoint test](../research/08_open_exploration/2026-12-28_move100-cross-disciplinary-blackboard/phase1_moves/SYSTEMATIC.md).

**M100.61–67.** [Council](../research/08_open_exploration/2026-12-28_move100-cross-disciplinary-blackboard/phase3_audit/COUNCIL.md) · [B102, full cut products](../research/08_open_exploration/2026-12-28_move100-cross-disciplinary-blackboard/phase1_moves/PRODUCT_PRICES.md) · [B103, simultaneous repair of pair squares](../research/08_open_exploration/2026-12-28_move100-cross-disciplinary-blackboard/phase1_moves/PAIR_SQUARE.md) · [B104, sampling whole fibers](../research/08_open_exploration/2026-12-28_move100-cross-disciplinary-blackboard/phase1_moves/RANDOM_LIFT.md). The constructive target is [local checks on components](../research/08_open_exploration/2026-12-28_move100-cross-disciplinary-blackboard/phase1_moves/LOCAL_CHECKS.md).

**B101, M100.57–60.** [Small cuts](../research/08_open_exploration/2026-12-28_move100-cross-disciplinary-blackboard/phase1_moves/FIBERS.md) can be sharp even with exponentially costly zero-error repair. [The conditional threshold](../research/08_open_exploration/2026-12-28_move100-cross-disciplinary-blackboard/phase3_audit/G46.md) limits fiber arguments. Use [common candidates](../research/08_open_exploration/2026-12-28_move100-cross-disciplinary-blackboard/phase1_moves/UNIFORM.md) and [joint prices](../research/08_open_exploration/2026-12-28_move100-cross-disciplinary-blackboard/phase1_moves/JOINT.md) to preserve constraints across cuts.

**B100, M100.54–56.** [Early splits](../research/08_open_exploration/2026-12-28_move100-cross-disciplinary-blackboard/phase1_moves/TREE_LAWS.md) allow all eight frame divergences to vanish despite an exponential count excess. The [adaptive transcript bound](../research/08_open_exploration/2026-12-28_move100-cross-disciplinary-blackboard/phase1_moves/TRANSCRIPT.md) detects delayed separation. [Shuffled trees](../research/08_open_exploration/2026-12-28_move100-cross-disciplinary-blackboard/phase1_moves/SHUFFLED.md) separate fixed from adaptive fifth-order entropy sharply even on every large subcode.

**B99, M100.51–53.** [A distance gap](../research/08_open_exploration/2026-12-28_move100-cross-disciplinary-blackboard/phase3_audit/G44.md) defeats direct interpolation. [Adaptive observations](../research/08_open_exploration/2026-12-28_move100-cross-disciplinary-blackboard/phase1_moves/ADAPTIVE.md) instead certify 1% twos on every pair at the discrete benchmark for limiting rates at least 3.30 and 1.1% at theta. [Saturation](../research/08_open_exploration/2026-12-28_move100-cross-disciplinary-blackboard/phase1_moves/SATURATION.md) forces conditional local product laws on disjoint bounded blocks despite a linear entropy deficit.

**B98, M100.48–50.** [Sign trees](../research/08_open_exploration/2026-12-28_move100-cross-disciplinary-blackboard/phase1_moves/SIGNS.md) saturate the scalar bound at fixed aggregate endpoint mass. [Center costs](../research/08_open_exploration/2026-12-28_move100-cross-disciplinary-blackboard/phase1_moves/ENDPOINTS.md) yield 0.336% on all pairs at theta with seven clearing 1%. [Likelihood savings](../research/08_open_exploration/2026-12-28_move100-cross-disciplinary-blackboard/phase1_moves/SAVINGS.md) force a log gain of at least 0.0161 per site on the relaxed count if 1% fails exponentially at theta.

**B97, M100.46–47.** [Label payment](../research/08_open_exploration/2026-12-28_move100-cross-disciplinary-blackboard/phase1_moves/PAYMENT.md) holds for pair factors and fails for the original role and coarse channels. [Conditional draws](../research/08_open_exploration/2026-12-28_move100-cross-disciplinary-blackboard/phase1_moves/HISTORY.md) reach the discrete benchmark at 0.204% separation at theta, changing the window after each step. A common exchangeable triple fails even conditional pair positivity.

**B96, M100.39–45.** [Missing-block predictions](../research/08_open_exploration/2026-12-28_move100-cross-disciplinary-blackboard/phase1_moves/BATCH.md) need not expose lower harmonics on [optimal matrices](../research/08_open_exploration/2026-12-28_move100-cross-disciplinary-blackboard/phase1_moves/LATENT.md) or [strict subcapacity codes](../research/08_open_exploration/2026-12-28_move100-cross-disciplinary-blackboard/phase1_moves/PLANTED.md). [Cut fibers](../research/08_open_exploration/2026-12-28_move100-cross-disciplinary-blackboard/phase1_moves/RANDOM_CUT.md) force [exterior movement](../research/08_open_exploration/2026-12-28_move100-cross-disciplinary-blackboard/phase1_moves/OUTSIDE.md) and obstruct cheap shared windows. [Collective measurements](../research/08_open_exploration/2026-12-28_move100-cross-disciplinary-blackboard/phase1_moves/WINDOWS.md) face a prescribed-cut obstruction. [Stationary partners](../research/08_open_exploration/2026-12-28_move100-cross-disciplinary-blackboard/phase1_moves/FORECAST.md) force changes in successful forecasts across arbitrary positive lags.

**B95, M100.34–39.** [Controls](../research/08_open_exploration/2026-12-28_move100-cross-disciplinary-blackboard/phase1_moves/DETECT.md) separate raw discrimination from a far-count deficit. [Mask bounds](../research/08_open_exploration/2026-12-28_move100-cross-disciplinary-blackboard/phase1_moves/MASKS.md) restrict the signal. [Matched blocks](../research/08_open_exploration/2026-12-28_move100-cross-disciplinary-blackboard/phase1_moves/ADAPT.md) and [reward interpolation](../research/08_open_exploration/2026-12-28_move100-cross-disciplinary-blackboard/phase1_moves/REWARD.md) allow nonuniform reference marginals. [Conditional overlap](../research/08_open_exploration/2026-12-28_move100-cross-disciplinary-blackboard/phase1_moves/CONDITIONAL.md) and [hidden permutations](../research/08_open_exploration/2026-12-28_move100-cross-disciplinary-blackboard/phase1_moves/HIDDEN.md) isolate the required additional information without auxiliary letter reveals. [Missing blocks](../research/08_open_exploration/2026-12-28_move100-cross-disciplinary-blackboard/phase1_moves/BATCH.md) localize it.

**B94, M100.30–33.** [Pinning](../research/08_open_exploration/2026-12-28_move100-cross-disciplinary-blackboard/phase1_moves/PINNING.md) raises the lower estimate for five separated words. [Delayed splitting](../research/08_open_exploration/2026-12-28_move100-cross-disciplinary-blackboard/phase1_moves/SPLITS.md) gives the typical tree root. [Identical posterior draws](../research/08_open_exploration/2026-12-28_move100-cross-disciplinary-blackboard/phase1_moves/CEILING.md) incur a strict loss in the first Jensen estimate. [Different roles](../research/08_open_exploration/2026-12-28_move100-cross-disciplinary-blackboard/phase1_moves/ROLES.md) recover the discrete exponent when the augmented output has subexponential overlap with its reference. The unconditional comparison remains open.

**B93, M100.27–29.** [Independent branches](../research/08_open_exploration/2026-12-28_move100-cross-disciplinary-blackboard/phase1_moves/BRANCHES.md) force mutual threes. [Window tests](../research/08_open_exploration/2026-12-28_move100-cross-disciplinary-blackboard/phase1_moves/ALIGN.md) handle parity of edge patterns. [Translated rows](../research/08_open_exploration/2026-12-28_move100-cross-disciplinary-blackboard/phase1_moves/SHIFT.md) preserve true localization and give a conditional polygon. [Closed cycles and cliques](../research/08_open_exploration/2026-12-28_move100-cross-disciplinary-blackboard/phase1_moves/CLOSURE.md) attain the stated lower envelope. The fifth word changes the dominant partition. Test linear pair separation and delayed splits.

**M100.24–26.** [Recycling](../research/08_open_exploration/2026-12-28_move100-cross-disciplinary-blackboard/phase1_moves/RECYCLE.md) separates single and joint erasures. [Observer decoding](../research/08_open_exploration/2026-12-28_move100-cross-disciplinary-blackboard/phase1_moves/OBSERVER.md) handles blank sites and forces simultaneous true adjacent letters. [Redraw](../research/08_open_exploration/2026-12-28_move100-cross-disciplinary-blackboard/phase1_moves/REDRAW.md) forces an exponential sample with every pair mixed at a common observation. Two independent observations restore threes in expectation. No unrestricted improvement.

**M100.20–23.** [Occupied steps](../research/08_open_exploration/2026-12-28_move100-cross-disciplinary-blackboard/phase1_moves/SPARSE.md) extend prediction to sparse layers with a blank alternative. The [countable alternative](../research/08_open_exploration/2026-12-28_move100-cross-disciplinary-blackboard/phase1_moves/LIMIT.md) requires infinitely many switches per exterior cylinder. Minimizing words first permits splitting [assignment components](../research/08_open_exploration/2026-12-28_move100-cross-disciplinary-blackboard/phase1_moves/REASSEMBLY.md). In each one-site component [exclusive pairs](../research/08_open_exploration/2026-12-28_move100-cross-disciplinary-blackboard/phase1_moves/EXCLUSIVE.md) force physical adjacency or private positions on both sides.

**M100.17–19.** [Spectral estimates](../research/08_open_exploration/2026-12-28_move100-cross-disciplinary-blackboard/phase1_moves/PRESSURE.md) and [shared randomness](../research/08_open_exploration/2026-12-28_move100-cross-disciplinary-blackboard/phase1_moves/COMMON.md) exclude a relabeled product witness near theta rate. [G39](../research/08_open_exploration/2026-12-28_move100-cross-disciplinary-blackboard/phase3_audit/G39.md) defeats the signed 0.62 gap. Nonconstant affine exterior letters on up to three inputs fail at exact terminal equality. Strict records constrain every cut. In minimal partial codes [selective erasure](../research/08_open_exploration/2026-12-28_move100-cross-disciplinary-blackboard/phase1_moves/RECORD.md) charges erased letters against a union of discarded neighborhoods.

**M100.15–16.** [Directed prediction](../research/08_open_exploration/2026-12-28_move100-cross-disciplinary-blackboard/phase1_moves/FOCUS.md) forces support multiplicity, variation and first-separation transport on confusable histories. The repeated complement control has zero loss on the marked cuts. [Alternating triples](../research/08_open_exploration/2026-12-28_move100-cross-disciplinary-blackboard/phase3_audit/G38.md) defeat uniform cross contraction beyond the Lovász weight.

**M100.14.** [Signed comparison](../research/08_open_exploration/2026-12-28_move100-cross-disciplinary-blackboard/phase3_audit/G37.md). Few supports force linear expansion of one-step overlaps inside the marked block. The pointwise repair fails even on the pentagon.

**M100.13.** [Simultaneous patterns](../research/08_open_exploration/2026-12-28_move100-cross-disciplinary-blackboard/phase1_moves/SUPPORTS.md) force exponentially many distinct separation sets in every marked block for common random chords at theta rate. The proof drops opposite predictions.

**M100.12.** [One chord per site](../research/08_open_exploration/2026-12-28_move100-cross-disciplinary-blackboard/phase1_moves/CHORD.md) forces localized mixed partners with opposite predictions, for almost all prescriptions near theta. [Sharp cut estimates](../research/08_open_exploration/2026-12-28_move100-cross-disciplinary-blackboard/phase1_moves/ODDS.md) and [asymmetric rectangles](../research/08_open_exploration/2026-12-28_move100-cross-disciplinary-blackboard/phase1_moves/ASSIGNED.md) quantify the signed compatibility needed on assigned pairs.

**B92.** [Sublinear projections](../research/08_open_exploration/2026-12-28_move100-cross-disciplinary-blackboard/phase1_moves/SPLIT.md) can hide the entire leading loss for disjoint blocks on any prescribed sublinear scale. [Two-sided certificates](../research/08_open_exploration/2026-12-28_move100-cross-disciplinary-blackboard/phase1_moves/FACTOR.md) retain the whole prefix and detect any extensive loss.

**B91.** [Bounded continuation width](../research/08_open_exploration/2026-12-28_move100-cross-disciplinary-blackboard/phase1_moves/SWITCH.md) at a positive density of cuts excludes theta even for nonperiodic schedules. [Partial codes](../research/08_open_exploration/2026-12-28_move100-cross-disciplinary-blackboard/phase1_moves/OCCUPIED.md) need positive occupancy there. [Prefix prediction](../research/08_open_exploration/2026-12-28_move100-cross-disciplinary-blackboard/phase1_moves/PREDICTION.md) removes the width assumption from the loss inequality. The unrestricted lower estimate for that loss is open.

**B90.** [Greedy in a fixed order](../research/08_open_exploration/2026-12-27_move99-configuration-entropy/ORDER.md) can cost only logarithmically even near capacity. [Mean conditional discrepancy](../research/08_open_exploration/2026-12-27_move99-configuration-entropy/POSTERIOR.md) over all omitted axes determines the covering radius at sufficiently low noise. Any prescribed vanishing fraction of axes can be hidden.

**B89.** [Shifted joint types](../research/08_open_exploration/2026-12-27_move99-configuration-entropy/CROSS.md) beat the retained pair ceiling of 0.2713 at every codeword. [Covering radius](../research/08_open_exploration/2026-12-27_move99-configuration-entropy/RADIUS.md) tests every ambient query. Its optimum normalized limit determines capacity. The sequential minimax loss at 1/310 is positive per site exactly when the limit exceeds 1/125.

**B88.** [Products of the 367-word witness](../research/08_open_exploration/2026-12-27_move99-configuration-entropy/CONTACT_CONTROL.md) pass stronger localized counts at every center and block with hit entropy above 0.1 per site. The slope condition excludes them. Shifted triples defeat the unrestricted sum.

**M99.142–146.** [Adjacent transfer](../research/08_open_exploration/2026-12-27_move99-configuration-entropy/EDGE_TRANSFER.md) forces 0.012 nats per site of random-pivot ambiguity at theta rate. [Flip entropy](../research/08_open_exploration/2026-12-27_move99-configuration-entropy/FLIP_ENTROPY.md) detects [B87 predictions](../research/08_open_exploration/2026-12-27_move99-configuration-entropy/PAIR_ORIENTATION.md) even with extra reports. The capacity interval is unchanged.

**B87.** [Predicting singleton positions](../research/08_open_exploration/2026-12-27_move99-configuration-entropy/TAGGED_GROUPS.md) can balance exceptional address entropy and [hide from small projections](../research/08_open_exploration/2026-12-27_move99-configuration-entropy/BALANCED_TAGS.md). [Rare reports](../research/08_open_exploration/2026-12-27_move99-configuration-entropy/RARE_REPORTS.md) and [redrawing ordinary groups](../research/08_open_exploration/2026-12-27_move99-configuration-entropy/SINGLETON_REDRAW.md) expose a cost unless additional observations supply enough information.

**B86.** [Hidden endpoints](../research/08_open_exploration/2026-12-27_move99-configuration-entropy/HIDDEN_ENDPOINT.md) pass [conditional walk tests on the body](../research/08_open_exploration/2026-12-27_move99-configuration-entropy/HIDDEN_TESTS.md). [Changing the report probability](../research/08_open_exploration/2026-12-27_move99-configuration-entropy/REPORT_GAIN.md) requires a gain in address information. Keep the [class mask](../research/08_open_exploration/2026-12-27_move99-configuration-entropy/CLASS_MASK.md) and [interrupted visits](../research/08_open_exploration/2026-12-27_move99-configuration-entropy/ACTIVE_WALK.md).

**M99.125–128.** [Selected silences](../research/08_open_exploration/2026-12-27_move99-configuration-entropy/G26-REVIEW.md) cost information even if some are endpoints. [Redraw](../research/08_open_exploration/2026-12-27_move99-configuration-entropy/REDRAW.md) caps stability, [lists](../research/08_open_exploration/2026-12-27_move99-configuration-entropy/WITNESS_LISTS.md) charge overlapping choices and [unbounded certificates](../research/08_open_exploration/2026-12-27_move99-configuration-entropy/ENTROPY_CERTIFICATES.md) require a conditional entropy check.

**M99.121–124.** [Matching projections](../research/08_open_exploration/2026-12-27_move99-configuration-entropy/MATCHING_LIFT.md) bound [overlap](../research/08_open_exploration/2026-12-27_move99-configuration-entropy/WITNESS_MOMENTS.md) for diffuse selections on redraw and posterior sampling. [Shared selections](../research/08_open_exploration/2026-12-27_move99-configuration-entropy/AGREEMENT.md) must balance on nonzeros. [Capped mass](../research/08_open_exploration/2026-12-27_move99-configuration-entropy/CAPPED.md) handles repeated addresses.

**B85.** [Balanced hidden blocks](../research/08_open_exploration/2026-12-27_move99-configuration-entropy/G25-REVIEW.md) evade fixed tests on the path and body. Conditional tilt detects them. [One-sided locations](../research/08_open_exploration/2026-12-27_move99-configuration-entropy/SUCCESS.md), [disjoint ORs](../research/08_open_exploration/2026-12-27_move99-configuration-entropy/DISJOINT_OR.md) and [certificates](../research/08_open_exploration/2026-12-27_move99-configuration-entropy/CERTIFICATES.md) constrain flags at small loss.

**B84.** [A hidden block](../research/08_open_exploration/2026-12-27_move99-configuration-entropy/G24-REVIEW.md) passes the distribution tests without any cheap selector. [Smoothing](../research/08_open_exploration/2026-12-27_move99-configuration-entropy/SMOOTHING.md) hides the flags from noisy copies. [Thresholds](../research/08_open_exploration/2026-12-27_move99-configuration-entropy/THRESHOLDS.md) with bounded reuse fail at small loss. Test the [resampling spectrum](../research/08_open_exploration/2026-12-27_move99-configuration-entropy/RESAMPLING_SPECTRUM.md).

**B83.** [Separated guards](../research/08_open_exploration/2026-12-27_move99-configuration-entropy/G23-REVIEW.md) pass the flag and mark laws alone. With small projection loss, [parity](../research/08_open_exploration/2026-12-27_move99-configuration-entropy/PARITY_EXCLUSION.md) and [low-cost nonlinear prediction](../research/08_open_exploration/2026-12-27_move99-configuration-entropy/SELECTORS.md) fail.

**B82.** [Fresh reports](../research/08_open_exploration/2026-12-27_move99-configuration-entropy/G22-REVIEW.md) can increase conditional slack. [Separate estimates](../research/08_open_exploration/2026-12-27_move99-configuration-entropy/SPLIT.md) extend the observed range. [Complementary marks](../research/08_open_exploration/2026-12-27_move99-configuration-entropy/THINNING.md) hide the flags at all lengths.

**B81.** [Pair cost alone](../research/08_open_exploration/2026-12-27_move99-configuration-entropy/PHASES.md) can miss exponential projection loss. [Silence perturbation](../research/08_open_exploration/2026-12-27_move99-configuration-entropy/SILENCE.md) forces zero mismatch and proves a gap with limited observed exterior.

**B80.** [Product tests](../research/08_open_exploration/2026-12-27_move99-configuration-entropy/PRODUCT_TESTS.md) pass separately. [Shared Gram lists](../research/08_open_exploration/2026-12-27_move99-configuration-entropy/GRAM_MENU.md) have exponential cost. [Regular incidences](../research/08_open_exploration/2026-12-27_move99-configuration-entropy/RECTANGLES.md) and [posterior pairs](../research/08_open_exploration/2026-12-27_move99-configuration-entropy/PAIRED_REPORTS.md) retain correlated reports.

**B79.** [Flag laws](../research/08_open_exploration/2026-12-27_move99-configuration-entropy/PRODUCT_FLAGS.md) admit a [costly physical realization](../research/08_open_exploration/2026-12-27_move99-configuration-entropy/PARITY_FLAGS.md). [Randomized labels](../research/08_open_exploration/2026-12-27_move99-configuration-entropy/CLIQUE_COST.md) attain the ideal budget. [Channel exponent](../research/08_open_exploration/2026-12-27_move99-configuration-entropy/EXPONENT.md) below two would suffice for the observed-exterior gap.

**B78.** [Product menus](../research/08_open_exploration/2026-12-27_move99-configuration-entropy/MENUS.md) rule out a universal pivot decoder. The [path gap](../research/08_open_exploration/2026-12-27_move99-configuration-entropy/TERMINAL.md) gives [list bounds](../research/08_open_exploration/2026-12-27_move99-configuration-entropy/LISTS.md). [Random pivots](../research/08_open_exploration/2026-12-27_move99-configuration-entropy/RANDOM_PIVOT.md) allow exterior reports. [Activity flags](../research/08_open_exploration/2026-12-27_move99-configuration-entropy/ACTIVITY_FLAGS.md) track the fixed case.

**B77.** [Palette recursion](../research/08_open_exploration/2026-12-27_move99-configuration-entropy/PALETTE.md) preserves the true capacity with every pair assigned and no short odd cycles. The [pivot identity](../research/08_open_exploration/2026-12-27_move99-configuration-entropy/PIVOT.md) leads to [conditional prediction](../research/08_open_exploration/2026-12-27_move99-configuration-entropy/PREDICTION.md).

**B76.** [Split letters](../research/08_open_exploration/2026-12-27_move99-configuration-entropy/G16-REVIEW.md) give an equivalent mixed capacity test. Both theta relaxations can be tight. See the [spectral criterion](../research/08_open_exploration/2026-12-27_move99-configuration-entropy/FACE.md) and [binary reduction](../research/08_open_exploration/2026-12-27_move99-configuration-entropy/BINARY.md).

**B75.** [Physical label construction](../research/08_open_exploration/2026-12-27_move99-configuration-entropy/LABELS.md) separates edge fractions from absolute exceptions. [Expansion](../research/08_open_exploration/2026-12-27_move99-configuration-entropy/BALLS.md) and [spectral restrictions](../research/08_open_exploration/2026-12-27_move99-configuration-entropy/SPECTRUM.md) survive where simple Ramsey tests do not apply.

**B74.** [Product codes](../research/08_open_exploration/2026-12-27_move99-configuration-entropy/PRODUCT_COVER.md) defeat universal cheap marking. A [shared PSD matrix](../research/08_open_exploration/2026-12-27_move99-configuration-entropy/FLOWS.md) forces [robust odd cycles](../research/08_open_exploration/2026-12-27_move99-configuration-entropy/TRIANGLES.md) on triples of letters. Test their length under the hypothesis of sharpness.

**B73.** Under sharpness [suffixes](../research/08_open_exploration/2026-12-27_move99-configuration-entropy/SUFFIX.md) preserve neighborhoods with sparse exterior boxes. [Reciprocal choices](../research/08_open_exploration/2026-12-27_move99-configuration-entropy/RECIPROCAL.md) retain compatibility between endpoints.

**B72.** [Parity](../research/08_open_exploration/2026-12-27_move99-configuration-entropy/PARITY.md) refutes the direct two-step bound. [Mixtures](../research/08_open_exploration/2026-12-27_move99-configuration-entropy/MIXTURE.md) extend the obstruction conditionally. [Direct pairs](../research/08_open_exploration/2026-12-27_move99-configuration-entropy/RESPONSE.md) obey a compensated law. [Full erasure](../research/08_open_exploration/2026-12-27_move99-configuration-entropy/PREFIX.md) controls distinct prefixes and independent selection.

**B71.** [Adaptive erasure tests](../research/08_open_exploration/2026-12-27_move99-configuration-entropy/SHADOW.md) can omit original conflicts even with pointwise score control. On genuine codes [sparse resets](../research/08_open_exploration/2026-12-27_move99-configuration-entropy/LOCALIZED.md) force long contacts or a [conditional Gram law](../research/08_open_exploration/2026-12-27_move99-configuration-entropy/LAYERS.md). [Two-step comparison](../research/08_open_exploration/2026-12-27_move99-configuration-entropy/COMPOSITION.md) preserves the intermediate code projection.

**B69–70.** [One-coordinate comparison](../research/08_open_exploration/2026-12-27_move99-configuration-entropy/FIBERSTEP.md) contracts with a missing symbol. [Joint letter tables](../research/08_open_exploration/2026-12-27_move99-configuration-entropy/JOINTTYPE.md) obey two-mode rigidity, yet [translated trees](../research/08_open_exploration/2026-12-27_move99-configuration-entropy/WALKS.md) can realize the unmodulated profile and [minimum moment exponents](../research/08_open_exploration/2026-12-27_move99-configuration-entropy/MOMENTS.md). [Exact spectral maximizers](../research/08_open_exploration/2026-12-27_move99-configuration-entropy/PERRON.md) supply shared weights and conditional transitions.

**B67–68 update.** [Exact pure norm](../research/08_open_exploration/2026-12-27_move99-configuration-entropy/PATH.md) via two completely positive factors resolves the large-fiber estimate. [Partner counts](../research/08_open_exploration/2026-12-27_move99-configuration-entropy/PARTNERS.md) force both kinds of differences at linear scale. [Mixed paths](../research/08_open_exploration/2026-12-27_move99-configuration-entropy/BRIDGE.md) require one common code. [Moderate loads](../research/08_open_exploration/2026-12-27_move99-configuration-entropy/LEVELS.md) are the live test.

**B66–67.** [Initial privacy](../research/08_open_exploration/2026-12-27_move99-configuration-entropy/PRIVATE.md) can collapse on the pentagon. [Sequential replacements](../research/08_open_exploration/2026-12-27_move99-configuration-entropy/SWEEPS.md) and [adaptive decoding](../research/08_open_exploration/2026-12-27_move99-configuration-entropy/PEELING.md) test continued availability. [Weighted contacts](../research/08_open_exploration/2026-12-27_move99-configuration-entropy/LOAD.md) force mixed partners on small exterior fibers. The [pure-pair comparison](../research/08_open_exploration/2026-12-27_move99-configuration-entropy/PURE.md) alone cannot remove the fiber restriction.

**B64–65.** [One observer](../research/08_open_exploration/2026-12-27_move99-configuration-entropy/OBSERVER.md) can receive exponentially many distant contributions. [Joint laws](../research/08_open_exploration/2026-12-27_move99-configuration-entropy/JOINT.md) characterize sparse lists. [Variable directions](../research/08_open_exploration/2026-12-27_move99-configuration-entropy/CLIQUES.md) allow a transitive clique test. [Few translation orbits](../research/08_open_exploration/2026-12-27_move99-configuration-entropy/EXPANSION.md) fail when clique and degree exponents agree.

**B63.** [A rare clique](../research/08_open_exploration/2026-12-27_move99-configuration-entropy/G08-REVIEW.md) can dominate observed confusable pairs even at zero slope. Use both marginals or impose [degree and distance conditions](../research/08_open_exploration/2026-12-27_move99-configuration-entropy/DISTANCE.md) on every word. [Mask interpolation](../research/08_open_exploration/2026-12-27_move99-configuration-entropy/HILBERT.md) bounds conditional entropy using the allowed binary lists.

## Mandatory Calibration Quartet (`scripts/calibration_suite.py`)

Every new upper bound or structural claim MUST pass all four controls before consuming compute:
1. **`W32.3` Complement-Sacrifice Window:** Any multiplicative $\phi$ with $\phi(C_5)=\sqrt{5}$ and $\phi(C_7)<\vartheta(C_7)$ must satisfy $\phi(\overline{C_7}) \in (2.109916264, \sqrt{5}]$. The [product endpoint](../research/08_open_exploration/2026-12-28_move100-cross-disciplinary-blackboard/phase1_moves/ENDPOINT.md) remains closed in the necessary interval.
2. **`C_5` Non-Overkill (`G1`):** Must not push $C_5^{\boxtimes 2m}$ below $5^m$, including the nonlinear keyed-flat $C_5^{\boxtimes 4}$ code ($M=25$).
3. **Ghost & Null Separation (`G0`, `A38-3`):** Must separate exact zero-conflict codes from positive-conflict flat random ghosts and size-matched random-MIS nulls.
4. **Positive Control ($G_{27}$):** Haemers $\mathrm{SRG}(27,10,1,5)$ obeys $\Theta(G_{27}) \le 7 < 9 = \vartheta(G_{27})$; an engine should be capable of detecting a known strict gap.

---

## Domain I — Certified Corridor, Codes & Quotients

- **Exact & verified finite independent-set benchmarks (`C_7^d`):**
  - `d=1`: `3` · `d=2`: `10` (980 max codes) · `d=3`: `33` (1,016 orbits) · `d=4`: `>= 108` · `d=5`: `>= 367` (`Lean` cert) · `d=6`: `>= 1,120` (campaign proof, integrated Lean bound `1,109`) · `d=7`: `>= 3,686` · `d=8`: `>= 12,143` (`Lean` cert, rate `3.239968`) · `d=10`: `>= 134,753` (`Lean` cert; threshold `135,093`) · `d=700`: `3.2588407547461085` (audited `C23`).
  - Sources: [`2026-12-21_144agent-lower-and-quantum-breakthrough`](../research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/README.md), [`2026-12-21_144agent-quantum-decision-and-d10-breakthrough`](../research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough/README.md), [`MASTER_OBSTRUCTION_MAP_2026-12-20.md` §6 E3](../research/01_spectral_and_upper_atlas/MASTER_OBSTRUCTION_MAP_2026-12-20.md).
- **Continuous torus equivalence (Lean).** [ContinuousTorusAndCatalytic](../ShannonC7/ContinuousTorusAndCatalytic.lean) identifies the finite packing and independent-set optima in doubled units.
- **49-vertex $\vartheta$-tight quotient $Q_H$ (`open` equality target — Seam `S4`):** The degree-26 class is one of [two ordinary theta-tight classes](../research/08_open_exploration/2026-12-28_move100-cross-disciplinary-blackboard/phase1_moves/MELODY.md) with $\vartheta(Q_H) = \vartheta(C_7)^3/7 \approx 5.216755$. Exact `alpha(Q_H^2) = 21` (`computer-assisted (exact)`, 4 independent MILPs; `alpha(G') = 20`). One-way implication: $\Theta(Q_H) = \vartheta(Q_H) \implies \Theta(C_7) = \vartheta(C_7)$. Bucket **48** killed the `H3 -> F_2(Q_H) < vartheta(Q_H)` upper-bound route via exact rational PSD $\rho_2(Q_H) \le 4.0122176$. Sources: [`PHASE6_SYNTHESIS.md`](../research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/PHASE6_SYNTHESIS.md), [`PHASE9_SYNTHESIS.md`](../research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/PHASE9_SYNTHESIS.md).
- **$m = 4, 5$ line quotients (`computer-assisted (exact)` / `numerical`):** Six $m=4$ $\vartheta$-tight quotients all satisfy $\alpha \le 15$ (five exact: 14 or 15). Source: [`PHASE13_SYNTHESIS.md`](../research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/PHASE13_SYNTHESIS.md).
- **Co-homomorphism graph $H_8 = \overline{\mathrm{Paley}(17)}[S_8] \le C_7$ (`computer-assisted (exact)`):** Unique mod $D_7$, gives $\Phi(H_8)\le\Phi(C_7)$ for monotone points. The value `3.301694` belongs to Lovász theta on $H_8$. Source: [`MASTER_OBSTRUCTION_MAP_APPEND_02_AGY.md`](../research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/MASTER_OBSTRUCTION_MAP_APPEND_02_AGY.md) (Bucket 43).
- **Exact linear capacity of $\overline{C_7}$ (`proved (Lean)`):** $\Theta_{\mathrm{lin}}(\overline{C_7}) = 7^{1/3} \approx 1.912931 < 2.056599 \le \Theta(\overline{C_7})$. Source: [`ShannonC7/LinearPrimeCayley.lean`](../ShannonC7/LinearPrimeCayley.lean).
- **Read-only Lean 4 foundation (`proved (Lean)`):** 74 files, 20,010 theorems, `0 sorry`. Summary: [`docs/LEAN_VERIFICATION.md`](LEAN_VERIFICATION.md).
- **Bucket 185 (Move 112):** Closes all `5` weight-2 (and `2` weight-1) $d=6$ shift-chains $G_v$ ($\le 1197 < 1198$; `43` wt-$\ge 3$, `46` at $\vartheta$; `150`, `133`, `Q_{v,w}=20` (`980`) witnesses), fixed-support all-$d$ shifts at $\Theta(C_7)$, wall-locked $d=6$ codes ($3\alpha_5 \le 1197 \implies \varepsilon_j \ge 0.0001391$ all 6 axes), and recursive cavity-port 7-sheet lifts below Ocean for $b/a < 0.258859$ (`d6_1109`: `100%` weak-wall vortices, `b=8`). Source: [`TRACK3_TUNNELING_7CHAIN_S4.md`](../research/08_open_exploration/2026-12-31_move112-open-lemma-t2-classu-m2-tunneling7/phase1_moves/TRACK3_TUNNELING_7CHAIN_S4.md).

---

## Domain II — Spectral, PSD, Positive-Map & Operator Cones

**Bottom line:** Every PSD/Hilbert cone, every sub- or super-PSD sandwich cone, every finite positive-map factorization, and every standard Banach/Schatten/Haagerup/operator-space extension is **closed**.

| Bucket | Family | Exact Failure / Collapse |
|---:|---|---|
| **3** | Hilbert/PSD, orthogonal rep, $\vartheta_\alpha$, Bombieri, $\vartheta_{\mathrm{RT},p}$ | Contractive $\ell_2$ projections are Hermitian $\implies \vartheta(G)$. |
| **4** | Banach $\ell_p$ ($p \ne 2$), oblique projections, $\|A\|_{p\to q}$ | Ando forces disjoint blocks ($\bar\chi_f=3.5$); $p>q$ fails Hadamard $\boxtimes$. |
| **10** | $\vartheta', \vartheta^+, \mathcal{DNN}^*, \mathcal{PPT}^*, Cl_{p,q}, \|T\|_\pi$ | Optimal $X_{\mathrm{th}} \ge 0$ ($\vartheta'=\vartheta=\vartheta^+$); duals break $\otimes$-closure; $\|T\|_\pi \ge n$. |
| **13** | Schatten-$p$ pinching ($p\ge 1$), $\ell_p$-Bessel ($p<2$) | Operator Jensen $\implies \operatorname{TH}(\overline{G})$; $p<2$ fails Gates 1 & 2 on $C_5^2$. |
| **15** | Asymmetric $\|A\|_{p\to q}$ ($p>q$), biorthogonal handles | Minimizes at $I_n$ ($C_7=7$); Cauchy–Schwarz locks $u_i=v_i$. |
| **29** | Haagerup CB, Paulsen $\gamma_2$, $M_k$-Schur, $\mathcal{N}_{p,q}$, Kosaki $L_p^{(\theta)}$ | All collapse to $\operatorname{TH}(\overline{G})$ / $\vartheta(G)$ or fail Gate 1 (`S_inf`). |
| **32** | Vinberg $V_5$, power/exp cones, octonions $\mathbb{O}$, Max-Rains, `FW_2*`, `LOC^(0)` | Max-Rains $=\vartheta$; associative traces $\to \mathcal{H}_f/\bar\chi_f$; sub-PSD supermultiplicative. |
| **33** | Pietsch $\pi_p$, $D_\sigma$-invariant norms, $p$-Hoffman, Riesz/Steiner/Barthe | Sign-flip pinching $\implies \ge n$; $\pi_p$-Lovász $\ge \vartheta$; Riesz decays `0.5887^d`. |
| **38** | **Sub-PSD / Super-PSD Sandwich Kill** (`K_{1.40}`, `S_{+,k}`, `SPN_3`) | $CP_n \subseteq K_n \subseteq S_+^n$ with $\phi_K(C_7)<\vartheta \implies \phi_K(C_7)\phi_K(\overline{C_7})<7$; $S_+^n \subseteq K_n \implies \ge \vartheta$. |
| **39** | **Universal Positive-Map Factorization Theorem** + 2D/4D tilts | **Every** finite family $\mathcal{P}$ of positive maps satisfies $\phi_{\mathcal{P};D,W}(G) = c_{\mathcal{P}}(D,W)\cdot \vartheta(G)$ identically for all $G$; $\vartheta(C_7)^2>21/2$ locks convex 4D tilts $\ge \vartheta$. |

Sources: [`MASTER_OBSTRUCTION_MAP_2026-12-20.md`](../research/01_spectral_and_upper_atlas/MASTER_OBSTRUCTION_MAP_2026-12-20.md), [`APPEND_01_AGY.md`](../research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/MASTER_OBSTRUCTION_MAP_APPEND_01_AGY.md), [`APPEND_02_AGY.md`](../research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/MASTER_OBSTRUCTION_MAP_APPEND_02_AGY.md).  
**Open escape:** Seam [`S3`](SYNTHESIS_PLAYBOOK.md#s3--global-non-psd--non-positive-map--non-rank-vrana-spectral-point).

---

## Domain III — Vrana Asymptotic Spectrum & Convex Corners

- **Exact 5-axiom reduction (`proved (written)`):** Every anti-blocking spectral point corresponds to $G \mapsto C(G) \subseteq \mathbb{R}_+^{V(G)}$ with validity ($C(G) \subseteq \operatorname{STAB}(G)^\circ$), Kronecker closure ($C(G)\otimes C(H)\subseteq C(G\boxtimes H)$), co-homomorphism contravariance ($G \le H \implies b\circ f \in C(G)$), $C_7$ bulge, and $\overline{C_7}$ shrink.
- **Exact 7th-vertex jump identity (corrected direction):** For $P_6$ universal anchors $F(C_7, u_6)=\log_2 3, F(\overline{C_7}, u_6)=\log_2 2$, let $j = \log_2(f(C_7)/3)$, $\bar j = \log_2(f(\overline{C_7})/2)$. Then $j + \bar j = \log_2(7/6) + D_f(u_7) \ge \log_2(7/6)$. Beating $\vartheta$ requires $j < 0.145207$ and $\bar j \ge \log_2(7/(2x)) > 0.077186$ (so `0.102996` at `x=3.25884` is a **lower** bound, not an upper bound). Source: [`2026-12-20_2026-12-20_curvature-asymmetry/README.md`](../research/08_open_exploration/2026-12-20_2026-12-20_curvature-asymmetry/README.md).
- **Closed buckets:**
  - **36:** Asymmetric entropic/Rényi/tilted-dual (`F5_polar_KL`), polar-paired reciprocal law, linear differential $P_\lambda$ shift ($t_7=-0.05$ violates Vrana Prop. 4.2 at $\lambda=0.05$).
  - **37:** Bare-axiom poset non-pinning, $\overline{\mathrm{Pet}}$ pinch (`1+sqrt(5)=3.236068`), and $P_6 \Leftrightarrow \overline{K_3}$ kills of `P2-W04`, `P2-W22` (`201/61>3`), and `p2_w11` (`3.2661>3`).
  - **43:** `14`-diagonal polar collapse on $C_7\boxtimes\overline{C_7}$ (all `11,907` non-diag max IS are redundant), `H_8` pinch (`3.301694`), and `H3(0.005,0.70)` blind-spot kill.
  - **47:** Clique-space $W$-matrix duals (`W>=0`, `F1/F2`, `eq/ge_psd`, `eq/ge_op`), `C_Schur(G)=n`, and linear $P_\lambda$ perturbation $b_7(\varepsilon;\lambda)$ (fails $C_7\boxtimes\overline{C_7}$ at $\lambda=0.02$ for all $\varepsilon>0$ and $C_7^2$ for $\varepsilon \ge 0.20$). Source: [`chunk27/CHUNK27_SYNTHESIS.md`](../research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk27/CHUNK27_SYNTHESIS.md).
- **Open:** Seam [`S3`](SYNTHESIS_PLAYBOOK.md#s3--global-non-psd--non-positive-map--non-rank-vrana-spectral-point) (and Track W in [`S6`](SYNTHESIS_PLAYBOOK.md#s6--proportional-rank-mixed-kernel-track-m--weighted-c_5-track-w-strictness)). **Bucket 181 (Move 111)** closes all $m=1$ `Class U` 4-tensors on $C_5$ (all formats/$\theta$, $\ge 2.256616$) & uniform $C_7$ ($\ge 3.414214$), $m=2$ $C_5^{\boxtimes 2}$ ($\ge 5.242641$), signed Voice `D_m B`, associative oblique idempotents ($\Phi_{\mathrm{idem},\mathbb{F}}(C_{2k+1}) = k+1/2$), and graded $(\mathcal{G}\times\mathbb{R})$ HB separation, narrowing `S3` to `[10.6569, 11.0069)` on $C_7^{\boxtimes 2}$ (28 BLUE edges) & `[6.6569, 9)` on $G_{27}$ (`9 K_3`). Source: [`TRACK3_S3_ASSOCIATIVE_NONPSD.md`](../research/08_open_exploration/2026-12-31_move111-constructive-repair-hn-tunneling/phase1_moves/TRACK3_S3_ASSOCIATIVE_NONPSD.md). **Bucket 184 (Move 112)** closes $m=2$ `Class U` on $C_5^{\boxtimes 2}$ for all $\theta \in \Delta_3$ in Case A ($\ge 5.256616$) and outside $s \in [0.172913, 0.415037]$ in Case B (Bukh–Cox $2^5$-subset LP $\mathcal{H}_f=2.50000009$, `R=7..10` factored losses), maps $C_7^{\boxtimes 2}$ / $G_{27}$ Clebsch (`8 K_2` RED, `4 K_2 u K_1` `6.656854`, `G27_T_spread` `9.0`), proves bipartite biclique-fitting keeps Prop 1 ($R=3 \implies 3.0 > \sqrt{5}$), proves Opus Thm A $\mathcal{G}_3(G_{27}) = 120 \times C_6$ ($\le 6\cdot 5^k$), and isolates rank-$\ge 2$ W-state Krein nuclear norms (`2.598076 > 2.414214`). Source: [`TRACK2_CLASSU_M2_S3.md`](../research/08_open_exploration/2026-12-31_move112-open-lemma-t2-classu-m2-tunneling7/phase1_moves/TRACK2_CLASSU_M2_S3.md).

---

## Domain IV — Optimal Face (`u1`), Booleanity & Entropy Hierarchy

**S1.** The Fourier kernel has real dimension $7^n-5^n+1$. Normalization removes its constant direction, so $\mathcal P_n$ has affine dimension $7^n-5^n$. A uniform positive entropy floor for global minimizers on a fixed interval inside $(u_1,1)$ implies strictness. The endpoint entropy and $R_\varphi$ tests alone lack a uniform transfer. See [Convocation 11](../research/08_open_exploration/2026-12-25_convocation11-post-move46-contradiction-trajectory-review/memos/04_T4_conv11_provocateur_audit.md) and the [research board](RESEARCH_BOARD.md).
Sources: [`2026-12-18_c1-sp-stress-test`](../research/08_open_exploration/2026-12-18_c1-sp-stress-test/README.md), [`2026-12-18_u1-renyi2-stability`](../research/08_open_exploration/2026-12-18_u1-renyi2-stability/README.md), [`2026-12-21_shannon-c7-first-principles-program/PROGRAM_CLOSEOUT.md`](../research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/PROGRAM_CLOSEOUT.md).

- **Relaxation hierarchy on $\mathcal{P}_n$ (Phases 14–102):**
  $$H - L_n \ge R_\varphi \ge R_2 \ge R_J \qquad\text{(proved)};\qquad R_{\mathrm{full}} \le H - L_n \text{ (not ordered with } R_2, R_J).$$
  - `R_full` refuted at `n=6` (`-0.065347`), `R_J` refuted at `n=6` (`-0.020398`), `R_2` refuted at `n=12` (`-0.091654`) — all on exact hitting-plane crystals with $H - L_n > 0$ intact (**Bucket 45**).
  - **`R_\varphi` (sequential full-row collision bound)** is the **sole surviving positive relaxation** (min tested `n=3: 0.15249`, `n=6: 0.29685`, `n=9: 0.41897`, `n=12: 0.55909`, `n=21: 0.94690`, recurrence rate $\gamma_{21}=0.04507546$; global `n=21` $P_{1,\max}$ BnB retracted).
- **Booleanity $\Phi_d$ & closed 2-point / Fourier buckets:**
  - **20:** $\ell_\infty$ (`max x_0`) & degree-2 Shor SDP hit `1.0` by $d=3$.
  - **21:** Pure $g$-Parseval water-filling blows up for $d \ge 2$ without $x \ge 0$.
  - **22:** Raw $S_3$-efficiency & zero-phase $B_0$-leakage decay as $(5/7)^d$.
  - **25:** Complete RLT-2 + Shor + edge-zero certifies $\Phi_2(\vartheta) \le 0.767706$ in $\mathbb{Q}(s)$ ([`2026-12-20_optimal-face-booleanity`](../research/08_open_exploration/2026-12-20_optimal-face-booleanity/README.md)), then saturates at `1.000000` for $d \ge 4$.
  - **26:** $\operatorname{Sym}^2$ frame superoperator & all 2-point LP cuts (triangles, subcube-$\alpha$) slack at $d \ge 4$.
  - **41:** Combined `w3+w5` `xp=0` LP collapses $d \ge 4$ (Frobenius `{4,5,6,7}`, float64 caveat); `FSOS-4-even`, `AS-3`, equivariant $\Theta(d)$ `M2/M3`, and 2-pt Lee duals collapse.
  - **42:** Integer-$M$ edge-shell KL, $S_3$ bispectrum KL, and entropy-defect duals `A–E` fail `(3/7)^d` or odd-$d$ `C_5`.
  - **45:** `TRMI(1/8)`, Gibbs-CE, cap-$\varphi_s$, wildcard Fourier-width, SDPI (`1.0437 > 0.7419`), 4-type graph, and linear `F_2` recurrence killed.
  - **50:** Exact `B_0=0, Q_d=0` box-positivity local L-BFGS-B LB drops `0.3502 -> 0.2291 -> 0.0603 -> 0.0259` ($d=2..5$), but assumes exact $|I|=\vartheta^d$ (impossible by `CubicBounds.lean`).
- **Open:** Seam [`S1`](SYNTHESIS_PLAYBOOK.md#s1--all-n-u_1-face-entropy-gap--surviving-r_phi-positivity) (and `m3(3/5)` finite bench in [`2026-12-18_m3-global-certificate`](../research/08_open_exploration/2026-12-18_m3-global-certificate/README.md)). **Bucket 182 (Move 111)** certifies `Thms P1.1–P1.4` (`2N_2+2N_1` fix), proves $k$-axis Partial-Locking Rigidity & 9-ring $O(1/n)$ stability, proves Theorem 0 (`-J_s^box=1/m_n(s)`) & `C_7^3 s=29/50 >= 35.558634`, refutes $s>0.5740$ barrier-thickening, `T_MDS` slices, $\mathbb{Z}_7^{\mathbb{N}}$ Baire lift & fixed-$b$ fibers, and isolates **`Open Lemma T2`** on $(u_1(C_7), s_2]$. Sources: [`TRACK1_HN_TUNNELING_REPAIR.md`](../research/08_open_exploration/2026-12-31_move111-constructive-repair-hn-tunneling/phase1_moves/TRACK1_HN_TUNNELING_REPAIR.md), [`TRACK2_SPLIT_WAKE_JSBOX_EXTERIOR_KKT.md`](../research/08_open_exploration/2026-12-31_move111-constructive-repair-hn-tunneling/phase1_moves/TRACK2_SPLIT_WAKE_JSBOX_EXTERIOR_KKT.md). **Bucket 183 (Move 112)** proves exact $[1, s_2]$ Motzkin–Straus collapse of $m_n(s)$ to Split-Wake (`Phi_s - E_ext = Delta_dec`), proves Kronecker dual supermultiplicativity of fixed-order Parrilo SOS $\mathcal{K}_{7^n}^{(r)}(s)$ for all $r, s \ge 0$ (`r=0` $\mathcal{DNN} \to \vartheta_7^d$), narrows `G-a` via `Thm P1.3` to bounded $r \in [2, r_0(\delta)]$ (`52.20` at $\delta=0.01$; 9-ring choking vacuous at $n \ge 8$), and sharpens the `G-a` slope to $3 e^{0.526803\delta}$. Source: [`TRACK1_OPEN_LEMMA_T2_GA.md`](../research/08_open_exploration/2026-12-31_move112-open-lemma-t2-classu-m2-tunneling7/phase1_moves/TRACK1_OPEN_LEMMA_T2_GA.md).

---

## Domain V — Fourier, Additive Combinatorics & Galois Structure

- **B52.** [Move 96](../research/08_open_exploration/2026-12-27_move96-tilted-activity/README.md) constructs a weighted code extractor and proves exponential loss for its guarantee at fixed interior weight when the second moments have linearly many bounded factors. This restriction applies to the method. The value of the capacity remains open.

- **Exact Galois / non-Perron theorems:**
  - `proved (Lean)`: $\vartheta(C_7)^d$ is **never** rational or a Perron number ([`ShannonC7/CubicBounds.lean`](../ShannonC7/CubicBounds.lean), [`ShannonC7/NonPerronBarrier.lean`](../ShannonC7/NonPerronBarrier.lean)).
  - `proved (written)`: Galois-silent odd cycles are only $C_3, C_5, C_9$ (Theorems `R7`, `R8`, `R8'` in [`docs/BREAKTHROUGHS.md` §6](BREAKTHROUGHS.md)).
  - **Exact duplicates NOT to re-run:** `Lemma C1` ($S_3(d)$ rational subspace dims `0, 0, 48, 768` for $d=1..4$), `Thm S42` ($A_2$ cyclotomic unit-lattice / fixed-field Liouville barrier, active LHS $= O(0.1655^d)$), and Step 19 unit-flatness ([`docs/BREAKTHROUGHS.md` §7](BREAKTHROUGHS.md)).
- **Refuted universal structural claims on record codes (`§6 R1–R3`):** Universal full-rank heavy modes, universal Bohr peaking (flat zero-conflict sets exist: `d=6 M=980 max|xhat|/M=0.1018`), universal balanced 1D slices, and **$C_5^4$ full-character rigidity** (`Move 93 Thm 93-2b`: zero-truncation exhaustive `14,224` orbs/`671,138` slice-0 5-ISs proves `p1_nonfib=0` slice-fibered rigidity, **refutes** `max|F|^2/M^2==1` via `2,330` switched 25-ISs reaching exact `max|F|=15.0`, `0.3600 < 0.3696` of `C_7^8`, with `v_1≡1` & `100%` ghosts) are all **refuted** by exact 0-conflict witnesses.
- **Move 93 (`5/5`, `0-relax`, `23,637/0` AST):** `Thm 93-1a` Möbius–Galois `(1+2z)^3 P_u(-z/(1+2z))=Z(C_7,z)` & exact `Fraction` Sturm `5/5`, `10/10` real neg roots for `Z(C_5^2), Z(C_7^2)` despite `K_{1,4}`; `93-1b` exact `Delta(Z_7)` threshold `tau_7=0.692021471630` & linear `Phi_7(a)=(a-tau_7)/(1-tau_7)` (`tau_5=1/phi`); `93-1c` `rk_F7(K3)=rk_F8(Kalpha)=5`; `93-1d` `C_5^4` `108/108` linear `min_dual=2`, `C_5^6` `M=[[2,3,0],[0,2,4],[3,2,3]]` `min_dual=3`; `93-2a` (`C_7^{1..8}`, `5.76M`): `max|F|` in `neg_u2` w/ `k_3=1` (`8/8`), `k_3=1` holds `77.3–100%` (`avg k_3=1.00→1.51`), `2xi` holds `46.3–64.0%` of `u1_nz`, `g7→0.1411`, `g8→0.1063`, `j56→0.0112`, `holes=0`.
- **Move 94 (`5/5`, `0-relax`, `16,905/0` AST):** `Thm 94-1a` exact 343-triple `T_Gal` `{-1:49, ±1/3:42, 0:210}` & global `T_1^{⊗d}` matches `N_tr=(15,62,699)` (factored diverges `d=3: 593/9`); `C_5` `T_Gal=-J_5`; `94-1b` zero-float `Q(s)` `S_{01}/S_{02}/S_{03}` (`-K2K3` PSD, `d3=0`, ratio `==u_2`), `tau_7`-sandwich & 4-term `sum_W=(0,17,552)`; `94-1c` non-circ inertia `5.0688`, tensor `avg k_3/d=0.404–0.500`, `C_5^6` `v_1=v_2=1` & `0` chiral; `94-2` (`C_7^{1..8}`, `5.76M`): `N_tr/dc: 3.89→201.95`, `W+: .500→.756(.716@8)`, `E/M^2: 2.11→258.06` (`BSG=.591`); **`C_5^4` 2,330-code census:** `2330/2330` `v_1=v_2=1` & `S_2col`, `max|F|∈{15:64,20:1946,22.06:320}`, **`2180/2330` chiral (`max=.1436 > 5×C_7^4`)** — kills bispectrum chirality & `|I-I|!=|I+I|` separators.
- **Closed buckets:** **9** (`T_rho` / Motzkin–Straus `e=1` saddle), **12** ($U^2$/Gowers $U^3$/$L^4$ Cauchy–Schwarz `(3/7)^d`), **17** ($L^{2q}$ Hölder & codim-1 Bohr), **18** (Bohr dichotomy without inverse theorem), **19** ($2^d$-cube hole counting), **35** (Kelley–Meka diagonal-spike dominance & constant-$r$ collapse), **50** (`N(O)>=1` AM–GM decay `0.240461^d`).

---

## Domain VI — Tensor Rank, Haemers `minrk` & Polynomial Rank

**Bottom line:** Every clique-fitting rank, every submodular dimension rank over any field/skew-field/$\mathrm{II}_1$ factor, every total-degree/multiplicity CLP/CNS bound, and every diagonal-slice $k$-tensor functor is locked at **$\ge 7/2 = 3.5 > \vartheta(C_7)$** (or collapses to $\vartheta$ / blows up under $S_4$).

- **Closed buckets:** **2** (GL-invariant / Haemers / $O_p$ / CVZ), **6** (degree-3/4 polynomial & tensor cones), **8** (char-$p$ $P_3$ slice rank & Sawin–Tao), **11** (CLP/Tao on $\mathbb{F}_7^d$: `D=10`, rate `7.0`), **14** (clique 3-tensor functor `F=7.0`), **16** (**Fractional Haemers $\mathcal{H}_f^{\mathbb{F}}(C_7) = 7/2$** over all fields/division rings/$\mathrm{II}_1$ factors), **23** (Schatten quasi-norm $0<p<1$), **24** (cone-Bessel & scalar 3-tensor functors), **30** (signed/chiral/MPS $k$-tensors & Hasse CLP/CNS), **31** (ordered deg-3 & $H \le S_4$ deg-4 gauge dichotomy), **46** ($G_p(C_7) \ge 2^{p-1}(5+2^p) \ge \vartheta$ for $p \ge 0.1238182$ & $\mathbb{F}_{13}/\mathbb{F}_{29}$ co-normal non-transfer).
- **Open sliver:** $G_p(C_7)$ for $0 < p < 0.1238182$ (Bucket 46), and any genuine sub-partition-rank border invariant (Track T).

---

## Domain VII — Moment/SDP Hierarchies & Quantum Independence

- **Major positive exact-$\mathbb{Q}$ finite-$d$ result (Bucket 49 — `computer-assisted (exact)`):**
  - **$\alpha_q(C_7^{\boxtimes 2}) = \alpha_{qc}(C_7^{\boxtimes 2}) = 10$** (`k=11` refuted in exact $\mathbb{Q}$, zero float trust, all 35 3-color $t$-coeffs $= 0$, `Fraction` $LDL^T$ $\min d_i \ge +1.4454$).
  - **$\alpha_q(C_7^{\boxtimes 3}) \le \alpha_{qc}(C_7^{\boxtimes 3}) \le 35 < \vartheta(C_7^{\boxtimes 3})$** (`k=36` refuted in exact $\mathbb{Q}$, all 406 $t$-coeffs $= 0$, 40 $B_3$ blocks $\min d_i = +1.933\times 10^{-3}$).
  - Red-team validated on the 24-cell $G_{24}$ ($\alpha=5 < \alpha_q=6$, $\min T_{24} = -2.60\times 10^{-4}$).
  - Source: [`2026-12-21_quantum-alphaq-c7-exact-certs/README.md`](../research/08_open_exploration/2026-12-21_quantum-alphaq-c7-exact-certs/README.md).
- **S5(b), computer-assisted exact.** Homogeneous rescaling and rational Farkas certificates give [$\alpha^*(C_7^2)=10$](../research/08_open_exploration/2026-12-27_alpha-star-c7-sq-exact-rational/README.md) and [$\alpha^*(C_7^3)\le35$](../research/08_open_exploration/2026-12-27_alpha-star-c7-cube-exact-rational/README.md) for finite-dimensional entanglement assistance. Neither gives an asymptotic upper improvement.
- **Classical Lasserre / Terwilliger hierarchies (Buckets 27, 44):**
  - **27:** Pure uncoupled conditioning forces $k(d) \ge (1-o(1))(7/3)^d$ for $\vartheta_k(C_7^d)/\vartheta(C_7)^d < 1$.
  - **44, S5(a).** Despite the failure of vertex deletion, the [two-sided three-point construction](../research/08_open_exploration/2026-12-27_s5a-coupled-theta3-m0bar-all-d-proof/README.md) gives the Lovász root limit. Its constant factor does not imply a ratio limit of one.
- **S2 closed in this model.** The [smoothed pair and triangle](../research/08_open_exploration/2026-12-28_move100-cross-disciplinary-blackboard/phase1_moves/TRACIAL.md) give the theta root for all six Move 95 blocks. [Sublinear mixed conditioning](../research/08_open_exploration/2026-12-28_move100-cross-disciplinary-blackboard/phase1_moves/LOCALIZERS.md) also permits this root under the stated tests.

---

## Domain VIII — Stat-Mech, Cluster Expansions & Topological Barriers

- **Closed buckets:** **1** (volume/nonnegative packing $\to \bar\chi_f$), **5** (Krein space null-cone blow-up), **7** (Shannon/Zhang–Yeung/Ingleton LP $\to 3.5$), **28** (catalytic Haemers, UPB bound entanglement, signed tropical rank $\mathrm{rk}_{\mathbb{T}\mathbb{S}}(I_4) \le 3$, Lee–Yang real-rootedness), **34** (KP/Dob/FP/Shearer, Pirogov–Sinai neutral flips $5^d-3^d$, Bethe/Kikuchi/TRW/GTZ, Bethe–Hessian), **40** (`p2_w12` odd power-sum closure for **all $k \ge 1$** + continuous-torus $(\mathbb{R}/3.5\mathbb{Z})^d$ discrete-embedding lock), **180** (OpenAI Family 158 `χ(ℝ²)=7` `a2bbc6fd` Hadwiger–Nelson archival baseline & direct ZFC/Bonnet–Myers/Cartesian-container non-transfer, [`HN_CHI7_INGESTION_INDEX.md`](../research/08_open_exploration/2026-12-31_move111-constructive-repair-hn-tunneling/phase1_moves/HN_CHI7_INGESTION_INDEX.md)).
- **Multilinear biclique separation (Lean).** [Stage21C2Records](../ShannonC7/Stage21C2Records.lean) proves `p7_multilinear_biclique_separation`. Broader topological index claims require separate arguments.

---

## Where the 100+ Campaigns Live (Quick Links)

- **Generated complete registry (all phases):** [`research/README.md`](../research/README.md) (from [`research/campaigns.json`](../research/campaigns.json))
- **Core syntheses:** [`docs/BREAKTHROUGHS.md`](BREAKTHROUGHS.md) · [`docs/OPEN_PROBLEMS.md`](OPEN_PROBLEMS.md) · [`docs/DISCOVERY_GUIDE.md`](DISCOVERY_GUIDE.md) · [`docs/LEAN_VERIFICATION.md`](LEAN_VERIFICATION.md)
- **Raw historical logs (query via `scripts/archive_search.py`, do NOT read whole):** [`docs/RESEARCH_CHRONICLE.md`](RESEARCH_CHRONICLE.md) · [`memory/WORKING_STATE_HISTORY.md`](../memory/WORKING_STATE_HISTORY.md) · [`memory/archive/`](../memory/archive/) · [`docs/archive/`](archive/)
