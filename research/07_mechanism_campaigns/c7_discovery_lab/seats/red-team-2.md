# C7 DISCOVERY LAB — RED TEAM 2 (adversarial quartermaster / alternative verifier)

**Seat:** red-team-2 · 2026-12-17 · anchor: current lab tree
**Read:** SEAT_BRIEF, WALL_AUTOPSY_DRAFT, TEST_LOG (through T-04), KILL_LOG, IDEAS, TOURNAMENT_DRAFT, BEST_BET_DRAFT; all seat memos then present, including field-information, field-probability, field-algebraic-geometry, field-analysis-dynamics, field-combinatorics, field-number-theory, field-tcs-optimization, field-topology, cartographer, fresh-eyes-a/b, conjecturer, red-team-1, field-history-wildcard, proof-architect.
**Own code (fresh; no import of fi4_test.py):** `checks/red_team_2_fi4_recompute.py`, `checks/red_team_2_blocks.py`, `checks/red_team_2_extreme_orbits.py`, `checks/red_team_2_108pair.py`; outputs `checks/red_team_2_fi4_out.json`, `checks/red_team_2_extreme_orbits_out.json`, `checks/red_team_2_108_out.json`.

## 0. Result in one screen

1. **T-03 did not test FI-4 as stated.** Its q's are marginals of the 66-support KKT vector p (the 33-code branch), not of the uniform law on a 33-code. The support has 66 words and even the mass on the 33 code words is only .769031619 ≠ 1. I rebuilt the actual 33-code (orbit 0) from `search/upper/c7_cube_33_orbits.txt`, verified 0 conflicting pairs, and computed the true uniform-codeword marginals. **It still passes, margin +0.0348978485** instead of +0.0447701281.
2. **FI-4 survived every small counterexample test I could run**: true uniform 33-code (.03490), the min-pair-entropy 33-code orbit 268 (.040717), the max-pair-entropy orbit 366 (.048419), and a 108-code at n=4 with the *correct* six-pair fractional cover α=1/3 (.108763). No counterexample.
3. **No proof either.** FI-4 is not an immediate consequence of Shearer/block Marton (Λ can be far below H on exactly these marginals); the weighted-theta log-convexity/Hölder attempt does not produce the needed inequality; the needed weighted form is *stronger* than FI-4, not equivalent. The exact missing step is a fractional weighted-theta Hölder inequality (or submodularity of B↦Λ_B(q_B)).
4. **Proof-architect top-card audit:** FI-4's own text says “hence Q=4, not 5” but the score table gives Q=5 and total 25; after the fix FI-4=24 ties NT-1 and the Q→N→F break puts NT-1 first. Also: the “equivalent weighted form” is only sufficient; T-03's object was mislabelled; the n=4 α=1/2 next test is not a fractional cover (use 1/3); “uniform∈S(H) for every H” is false (red-team-1's P3 counterexample). AG-1's n=2 triple-type count is 14878, not 172 (red-team-1).
5. **Carry 5 (my order): FP-2′ (corrected), NT-1, FS-1, AG-1 (n=3), FI-4 at Q=4 (test target only).** No evidence for Θ<θ; corridor unchanged.

## 1. Independent recomputation of T-03 (FI-4 on the 33-code)

Reconstruction: rows of `search/upper/c7_cube_33_orbits.txt` line 0 (`0 1 16464 s0…s6`, 7 hex 49-bit masks, popcounts 5,4,5,4,5,5,5); decoded points (s,b//7,b%7), 33 words, checked pairwise difference criterion: **0 conflicting pairs** (a pair is confusable iff in every coordinate the difference is 0,±1). The resulting set contains all 33 original code words in the p1-proof support (the KKT p has 66 support; mass on the 33 code words .7690316189; p_max .0286046395).

**The correct FI-4 input (uniform on these 33 words):**

| pair | H(q) | Λ₂ CLARABEL | Λ₂ SCS |
|---|---:|---:|---:|
| 0,1 | 3.2024451212 | 2.3560458252 | 2.3560458277 |
| 0,2 | 3.2024451212 | 2.3509693795 | 2.3509693297 |
| 1,2 | 3.2024451212 | 2.3557956152 | 2.3557953706 |

`.5 ΣΛ₂ = 3.531405409971452`; `log 33 = 3.4965075614664802`; **margin +0.034897848504971574**. CLARABEL and SCS agree to <3e−7. CLARABEL/SCS status optimal; solver tolerance used: gap/feas 1e−9 (CLARABEL).

**What T-03 actually computed (KKT p marginals):** H = 3.4470352834, 3.4680777878, 3.3399801132; my CLARABEL values 2.3646236352, 2.3640367708, 2.3538895935; half-sum 3.5412749998, margin +.0447674383. This reproduces the recorded 3.5412776896 to 2.7e−6 (same optimum; different solver tolerance) but it is a marginal of p, not of a *uniform codeword*. T-03's text and proof-architect §1.6 (“certified zero-conflict 33-code (support 66)”) conflate the code (33 words) with the KKT vector (66 support). Flag this as a quantifier/object mismatch in T-03; the corrected test is a *weaker* pass, not a confirmation of the stated tester.

**All covers for this code.** I also computed Λ₁ for the three coordinate marginals (1.1968804146, 1.1968804147, 1.1932149555; sum 3.5869757848) and checked the fractional-cover LP over all 7 blocks. Using the valid bound Λ₃(q) ≥ log|C| = log33 from block Marton (single-block case), the LP minimum over all fractional covers is exactly log33 (at the single-block cover c=1); the best vertex with only singletons/pairs is .5ΣΛ₂ = 3.531405410 at the all-pairs .5 cover. So no cover violates FI-4 for this code accordingly (conditional on the computed Λ₁, Λ₂ and the proved lower bound). [Numerical + bound]

**More codes (adversarial sampling).** From all 1016 33-code orbits I ranked by pair entropy; tested the minimum-H orbit 268: Λ₂ = 2.3546520746, 2.3620785922, 2.3577177928, margin +0.0407166683, and the maximum-H orbit 366: Λ₂ = 2.3707708334, 2.3549477903, 2.3641346188, margin +0.0484190598. (Our orbit 0 has sumH 9.6073; 268 has 9.4393, 366 10.2375.) All pass. n=4: decoded `research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d4_108.txt` (108 words, 0 conflicts); all six pair blocks with the corrected weight α=1/(n−1)=1/3: Λ₂ ∈ [2.392943, 2.397646], (1/3)ΣΛ₂=4.7908942183, log108=4.6821312270, margin **+0.1087629912**. (α=1/2 for all six pairs is NOT a fractional cover: each coordinate is covered 3/2. Both TOURNAMENT_DRAFT:37 and proof-architect:159 repeat that slip; red-team-1 already flagged it; I confirm and used 1/3.)

**Null/bottleneck:** the n=3 3-block Λ₃(q) SDP (343-state theta body) did not complete: my first run was killed after ~4 min at ~28 GB on wick; the lead's `fi4p_theta_holder.py 0` job hit its 600 s timeout with no output. So I verified no 3-block Λ₃ value and no submodularity claim. This is the exact untouched computation: Λ₃ at the uniform 33-code (to compare F(01)+F(02) vs F(012)+F(0), which needs Λ₃≤3.5102 for submodularity, or to test another cover).

## 2. Attacking FI-4

**Not implied by Shearer/block Marton (as far as I can prove).** Shearer gives H(q) ≤ Σ α H(q_B); replacing H by Λ fails because Λ_B(q_B) < H(q_B) on the very 33-code marginals (pair: H=3.20245 vs Λ=2.35605). A “Shearer for F(B)=Λ_B(q_B)” would need F submodular+monotone, which is exactly extra content; I did not prove it and my Λ₃ computation did not finish. Block Marton's partition proof uses multiplicative weighted theta; the n=3 all-pair cover is outside the convex hull of partition bounds (total block weight 1.5; a partition has at most one pair, total pair weight ≤1), so convexity from the partition case does not give it. [Reasoned, not a formal no-go]

**Weighted-theta + Hölder.** The natural sufficient inequality is

> (★) θ(C₇ⁿ, ∏_j w_j^{α_j}) ≤ ∏_j θ(C₇^{B_j}, w_j)^{α_j} for all w_j>0.

Proof from (★): Σ_{x∈C}w(x)≤θ(C₇ⁿ,w) and Jensen/weighted-AM-GM then inf over the w_j gives FI-4. But **FI-4 does not imply (★)** (it only quantifies uniform code laws; (★) is a functional statement for all weights/q). So “equivalent weighted form” (proof-architect §4.1; TOURNAMENT_DRAFT:37) is a quantifier enlargement and should be labelled “sufficient strengthening”.
It also is not obtained by the obvious log-convexity route: u↦logθ(G,e^u) is convex, but for a fractional cover (Σα_j=S>1) with u=Σα_j u_j the normalized convexity gives a bound at u/S (a different weight), not at u; I could not get an inequality of the needed direction at u. For n=2 the cover {1},{2},{12} is a convex mixture of the two partition bounds and is trivially fine; n=3 is the first non-convex-combination cover. No Hölder proof found; the missing lemma is exactly (★) (or a submodularity proof for F).

**Counterexample search: none.** 3 of 1016 33-code orbits + one 108-code pass (above). This does not prove FI-4; only 3 orbits were tested and larger n covers with >2-blocks remain uncomputed. If a counterexample exists the cheapest next targets are the remaining 1016 orbits (uniform marginals!) and n=4 six-pair cover (now checked at 1/3; passes).

## 3. Audit of proof-architect top cards — quantifier / calibration flags

1. **FI-4 Q is internally inconsistent (main).** proof-architect §4.1 line 155 says “... cannot alone prove Θ<θ (hence Q=4, not 5)”, but §3 line 85 and the CSV give Q=5, total 25. By their own rubric Q=5 = “explicit ∀n ... implying Θ<θ or Θ=θ”; FI-4 implies only the already-known Θ≤θ (their own line 151: “strictness would need a new output”). Correct Q=4 → total 24, tying NT-1; Q tie-break then N: NT-1 (N=5) ranks first, FI-4 second. The top-5 *set* is unchanged.
2. **“Equivalent weighted form” (§4.1 line 147; TOURNAMENT_DRAFT:37)**: only (★)⇒FI-4 is shown; the converse fails as a quantifier statement (FI-4 is only about uniform code marginals). Call it a sufficient strengthening.
3. **T-03 object mismatch** (above): Q=5 “confirms” a computation whose q is the KKT p marginal (support 66), not the uniform 33-code. True uniform margin is 0.03490 (still passes). Recompute T-03 sentence and §1.6 “support 66”.
4. **n=4 next falsifier α=1/2 is not a fractional cover** (TOURNAMENT_DRAFT:37; proof-architect:159; red-team-1 also flagged): each coordinate is in 3 pairs, coverage 3/2. Correct α=1/3. I ran it: passes +0.108763.
5. **“uniform∈S(H) for every H” false**: the diagonal-X argument in proof-architect §1.1 omits the border condition Y₀ᵢ=xᵢ; it is valid only for vertex-transitive H (red-team-1's P3 is a counterexample: θ(P3)=2, (2/3)1 not in TH(P3)). T-01 itself is unaffected (C₇^k are vertex-transitive).
6. **AG-1**: the n=2 triple-type count is C(172+1,2)=14878, not 172 (red-team-1); the n=2 “first test” is not a new drop (Las₃(C₇²)∈[10,10.000025]=α₂ already). Score −S. The live n=3 test remains.
7. **FP-2 correction accepted**: g_n″(β)=E_q[a]−Φ_n(s), so Φ_n≥E=nΛ_n (not ≥Λ_n). Their fixed numbers pass (I did not rerun the 10 rows; T-04 values consistent). **FS-1** has no arithmetic slip found; the existence of (p,q) is the whole lemma. **NT-1 order** is D_pc≤D_HN in the live memo (no reversal).

## 4. My scores and survivors

After those corrections (my 0–10 judgement; not the proof-architect 6-axis total):

| idea | score | disposition |
|---|---:|---|
| FP-2′ corrected (Φ_n≥E_q[a], equivalently g_n″≤0) | 7 | **carry — first** |
| NT-1 Hasse-norm relaxation | 6 | carry |
| FS-1 non-monotone cohomomorphism | 5 | carry |
| AG-1 n=3 type-limit SDP | 4 | carry (after type-count correction) |
| FI-4 fractional-cover block Marton | 3 | carry as a 5th, **Q=4, test target only** |

**3–5 that should survive: FP-2′, NT-1, FS-1, AG-1, FI-4 (in that order).** Drop AG-2, FTC-2, CAR-2 from the top 5: AG-2/FTC-2 lack a composition law and AG-2's Θ_Box≤θ was already an overclaim (red-team-1); CAR-2 is an unrestricted d=2/3 search with no gain. FI-4 does not become a Θ-resolution even if proved: it is θ-strength and iid θ-design saturates all block faces. If only four: drop FI-4.

## 5. Falsifier I would run first / exact missing step

- **First falsifier (cheap; not started here):** test the true uniform marginals of all remaining 1016 33-code orbits on the all-pair cover (each is 3 small 49-state SDPs; ~7 s/orbit in my run). A single margin <0 kills FI-4. Do NOT use a KKT vector, and use α=1/(n−1) for all-pair covers.
- **Exact missing step:** prove the weighted Hölder inequality (★), or prove submodularity of B↦Λ_B(q_B) (then Shearer). The small next computation is Λ₃ at the uniform 33-code (needs ~343-state theta-body SDP; my attempt was OOM/time, lead's 600 s holder job timed out). Without Λ₃, submodularity is untested (needs ≤3.5102).

## 6. Adversarial notes on memos read (≥2; explicit)

- **proof-architect**: the six flags in §3 (most important: FI-4 Q=5 vs its own Q=4 sentence; “equivalent weighted form”; T-03 used p not uniform code; n=4 α=1/2 invalid; universal uniform∈S(H) false; AG-1 type count). Its Q=5 for FI-4 violates its own rubric definition (no Θ<θ/Θ=θ implication).
- **field-information FI-4 / T-03**: the required first test is a uniform-codeword marginal law, not the support-66 KKT p; fix and rerun (done here: +0.03489785). The T-03 row H=3.447 etc. are H(q) for p, not the uniform code; the uniform code has H=3.20245. Its n=4 next test had α=1/2 (invalid). Otherwise FI-4 survives the corrected test.
- **red-team-1**: agrees with its n=4 α correction and the P3 counterexample; it missed the T-03 object mismatch and the FI-4 Q=5 inconsistency (they rescore FI-4 “unchanged in substance”). Its NT-1 Fourier-inversion M slip is plausible but I did not re-audit; accept its −S correction for NT-1 and its AG-1 type-count correction.
- **field-probability FP-2**: the factor-n error is real; the corrected threshold is Φ_n≥E_q[a]=nL_n; accepted (their line-62 negative-slack sign also wrong, as red-team-1 said).
- **field-analysis FS-1 / field-number-theory NT-1**: I checked the FS-1 set implication (connectedness + θ∈K + Θ=min K) and found no arithmetic error; existence is the whole lemma. NT-1 direction is right; no new issue from me beyond red-team-1's M-factor.
- **conjecturer/BEST_BET**: CJ-1 (C₁≥0) is the same uncorrected target family; I have no all-n evidence for it; the C₁/Θ ratios are finite numerics only. Not re-scored here.

**Calibration.** No scored top card claims a multiplicative Φ, so W32.3/C5/G27 gates are not triggered; no ghost/random witness used. No corridor change, no ledger edits. The proof-architect's “all gates pass” remains true as a gate statement, but does not catch the scoring/quantifier flags above.

