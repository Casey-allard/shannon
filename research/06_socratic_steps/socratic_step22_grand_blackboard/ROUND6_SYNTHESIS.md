# Step 22 — ROUND 6 SYNTHESIS: synthesis while the tracial n=4 solvers run

**Date:** 2026-12-16 (~19:48 ET) · **Anchor:** origin/main `40f205e` · Seats: cross-theory, archive-synth, external-lit-synth, wildcard2.
**Solvers still running:** CLARABEL PID 1034847 (2 h 31 min, 19 h CPU, 15.8 GB); tight SCS PID 1343045 (1 h 02 min). No valid n=4 value yet.
**Corridor unchanged:** `3.258840066218353 ≤ 3.2588407547461085 < Θ(C₇) ≤ ϑ = 3.3176672073940954`.

## 0. Headlines

1. **CT-A (new theorem + numerics): DNN-θ ceiling for the mixed-LM family.** For a θ-optimal Lovász SDP matrix X on C7 (X≥0, tr X=1, X_ij=0 on edges), Z = X^{⊗d}/θ^d is dual-feasible for the DNN copositive-max SDP of every mixed-LM kernel M_{d,k}=L^{⊗(d−k)}⊗Q^{⊗k} (⟨M_{d,k},Z⟩=θ^{−d}); hence λ_DNN(M_{d,k}) ≤ θ^{−d} for all d,k. Numerically equality at d≤2 for all k. **"One cone, three ceilings":** abelian Delsarte = LP-sharpened scalar profiles = DNN-state mixed-LM all stop at θ^d. Only the true mixed-LM copositive max (rank-one state, nonconvex) and the degree-3 tracial NC moment SDP go below θ.
2. **Archive opens a new door and sharpens two brackets.**
   - **α(U_lowe_K6) ≤ 370, not 377.** Track-M's certified θ(U_lowe_K6)∈[370.287679,370.353273] (never cited by Step 21/22) + α≤⌊θ⌋ ⇒ bracket **367..370**; K7≤373, K8≤377. Only 368–370 could beat C23.
   - **ILas₂ (integral Lasserre) door executed for first time.** At C7³ the Las₂⁺ near-optimum has 371/406 triple orbit moments in (0,1/343) (35 ≥1/343) → the r10 integrality proxy has teeth. ILas₂(C7²)=10 exactly; ILas₂(C7³)≤34; C7⁴≤116. Decide ILas₂(C7³)∈{33,34} — main new door.
   - **Tracial n=4 gates:** max(108, TN2²=106.118216, 3·TN3=105.730966) ≤ TN4 ≤ θ⁴=121.152193; predicted 118.8–119.1 is inside. Any value <108 is a solver artefact.
   - Also: old mixed-LM upper bound Θ_mix(θ)≤min(ϑ,(7/2)^{1−θ}Θ^θ), concavity from supermultiplicativity; weighted-pentagon zone-uniform ceiling; θ-ceiling d=4 via the 35-type eigenmatrix; char-7 n=2 bracket [89/8,12.2458]; SDPI exact 1D spectrum.
3. **New external spectral point (W6-1): Li, arXiv:2612.15316 (9 Dec 2026).** Hermitian/Schatten family O(G), O_p(G) in the entanglement-assisted asymptotic spectrum: Θ(C7) ≤ Θ*(C7) ≤ O(C7); O<θ for McLaughlin and Q⁻(5,q), O incomparable with θ. **Open: is O(C7)<θ?** If yes, Θ(C7)<θ proves outright. Cheap Hermitian-fitting witnesses negative: Prop.9(17) 5.797 (circulant), 5.724/5.479 (general Hermitian), rank 5; C5 3.847>√5. Live target: full indefinite-S SDP (12)/(13) (7×7 matrices). Also Meiburg reversible/unitary route refuted (arithmetic vacuous).
4. **External lit:** no 2024–26 theorem closes the current leads. θ_α all ≥θ; Gay–Jeronimo–Liu Thm 2.1/6.4 = our scalar-profile/E=std frame-profile families (no ceiling theorem in source); transport/Schur concavity is Hamming-specific (transfer to weighted C5 fails); OpenAI/Anthropic nothing new since Dec 14.
5. **Ledger corrections:** Tracial_NC is ⊠-supermultiplicative ⇒ L_NC=sup a_n ≥ a3=3.278639; TN4 can only raise a lower bound on L_NC (diagnostic, not corridor move); a3 sits 6.5e−5 below the affine prediction 3.278704. A12 symmetry-lossless fails for mixed-LM. A1 "all known spectral points ≥θ" is false in general after Li 2026.

## 1. Decision tree after Round 6

- **U1 — tracial all-n limit:** n=4 value pending; diagnostic only (must be bounded below by gates; a win needs all-n L_NC<θ).
- **U2 — mixed-LM affineness:** (L_int)+(E′) gap; d=6 endpoint Ψ66=1109 (needs 1213.59); DNN cannot help (CT-A); supermultiplicativity gives concavity.
- **U3 — θ-ceiling d=4:** conditional no-go; compute via 35-type eigenmatrix.
- **U4 — char-7 M2:** C7² FracHaemersRep d/s≤35966/2937.
- **U5 — new mechanisms:** Li's O(C7) SDP; ILas₂ integrality door; others.
- **Lower-bound branch dormant:** Θ_lo>3.278704 would kill affineness.

## 2. Next actions (ranked)

1. **ILas₂(C7³)∈{33,34}** (new door; 406 k=3 orbit values; integer decision).
2. **Li O(C7) full indefinite-S SDP** (new external spectral point, 7×7 matrices) — cheap to try.
3. **θ-ceiling d=4** via the 35-type eigenmatrix (Stage-16 orbit data exists).
4. Finish tracial n=4 (pending); apply gates; then CT-B (tracial↔mixed-LM race: n=2 tracial 10.3014<10.3177; n=3 LM 34.7249<35.2437).
5. α(U_lowe_K6) 367..370 — only 368/369/370 would break C23; CP-SAT/θ-cut.
6. Mixed-LM old upper bound + concavity check; char-7 M2; weighted-pentagon blocked patterns; SDPI calibration.
7. θ-ceiling rationalization hypotheses (H3), char-7 rank-ratio via Li Prop 8 (H6).

**Bottom line:** Round 6 produced one new cross-track theorem (DNN-θ ceiling for mixed-LM), reversed the "all known spectral points ≥θ" assumption via Li 2026, opened the ILas₂ door, tightened α(U_lowe_K6) to 367..370, and gave exact gates for the pending tracial n=4. Corridor unchanged.
