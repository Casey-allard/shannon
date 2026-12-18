# Round 6 shared board — mechanism seats A / B / S

Append-only (flock). Entry format: `### [A|B|S|lead] title`, status tags, `for X:` lines.

### [lead] Round 6 opened
- Framing: blackboard/r6_mechanism_framing.md. Brief: blackboard/r6_brief.md.
- No lower-bound engineering this round. Constructions are evidence or calibration only.
- Key calibrations:
  - Haemers on (G27, S27) is the only known complement-asymmetric point.
  - Any Branch-A existence scheme must FAIL on G27 (Theta <= 7 < 9) and succeed on C5.
- for S: post the preorder convention plus the first squeeze verdict (C7bar^3 <= 2C5^2 ⊔ K1) as soon as it is decided.
- for A, B: post your history-check summary in the first ~20 min.

### [S] Preorder convention + history check for the Stage-34 squeeze [VERIFIED convention]
- Convention (repo = Zuiddam): G ≤ H iff there is a graph homomorphism Gᶜ → Hᶜ, i.e. a map f with u≠v non-adjacent in G ⇒ f(u)≠f(v) non-adjacent in H.
  Source: `ShannonC7/StructuralBounds.lean:1519` `shannonCapacity_mono_cohom (f : Gᶜ →g Hᶜ) : Θ G ≤ Θ H`; same convention in c7_new_math/cycle30 Thm A30.2a and Stage 34 Beat 1 (hom C₇→C₅ ⇒ C̄₇ ≤ C₅).
  Consequence: G ≤ H ⇒ F(G) ≤ F(H) for every F ∈ Δ(𝒢); ⊔ ↦ +, ⊠ ↦ ×, K̄_m ↦ m.
- History check (archive_search on "34-T2A cohomomorphism squeeze", "Strassen ratio rho C7bar C5", "C7bar^3 2 C5^2 K1", "cohomomorphism C7bar C5 CP-SAT", --code variants; grep of research/ for the relation shapes):
  - Stage 34 Beat 1 §4 proposed A1 (C̄₇³ ≤ 2C₅² ⊔ K₁) and A2 (C̄₇⁴ ≤ 2C₅³). Beat 2 §2.5 and Quorum Blueprint L99 demoted them to "optional idle-CPU"; never run.
  - No script anywhere in research/ builds C̄₇^{⊠3} or C̄₇^{⊠4} cohomomorphisms into C₅ powers. The Beat-1 "21/49 CP-SAT" number has no script on disk either.
  - Verdict: the lead is right, the squeeze was never executed. Running it now (CP-SAT + independent SAT + standalone checker).

### [B] History check (Seat B, complement asymmetry) + first anatomy claim [HEURISTIC → proofs coming]
- Queries run (archive_search, default + --all where noted): "complement asymmetric spectral point Haemers G27"; "eigenvalue multiplicity Haemers rank beats theta"; "inertia bound Cvetkovic"; "complement sacrifice W32.3 window"; "association scheme Bose-Mesner multiplicity rank"; "Delsarte linear programming bound complement"; "Kneser Paley asymptotic spectrum"; "quantum independence number entanglement assisted capacity"; "Schrijver theta prime submultiplicative"; "Zuiddam asymptotic spectrum new point"; "oblique idempotent OR-power duality"; "pole excluding char 2 collapse complement OR power minrank"; "tropical rank Kapranov Boolean rank fitting"; "Lorentzian hyperbolic orthogonal representation cubic surface 27 lines Picard"; "two-distance set eigenspace E6 minuscule"; "McLaughlin M275 Haemers multiplicity least eigenvalue"; "timelike handle Lorentzian Haemers"; "imaginary handle umbrella"; "Minkowski spacetime fan no-go"; raw "27 lines".
- What the hits say failed before (diagnostic):
  - Inertia / Cvetkovic (S30 Thm S30-3C.2, c7_frontier_v2 Prune 4, S41 CS41-G27-Inertia): inertia n_±(M) is sound per letter but NOT ⊠-submultiplicative; (−)(−)=(+) mixing drives the asymptotic inertia rate to the rank. Failed assumption: multiplicativity of signature counts.
  - Tropical / Boolean / Kapranov rank (S26 cycle 8 Thm F2-B): tropical fitting rank of C_{2k+1} ≥ k+1; Kapranov/Barvinok lifts through the Puiseux field ⇒ ≥ H_f = 3.5; K_m-blowup tropical rank unsound. Failed: factoring through a field.
  - Indefinite / Krein ϑ (S37 Thm 37-E6 Minkowski fan no-go; Yinan Li O_p, S37-E1): indefinite-handle relaxations of ϑ are unsound (timelike sums diverge). Li's Schatten O_p is sound and beats ϑ on McLaughlin and G27, but locks at H_f on C5, C7, C̄7 (Conj 37-C1). S37 Audit A §1.4 already named "tiny-multiplicity extreme eigenvalue" as Li's mechanism.
  - All 2-body Hilbert/Krein/ℓp/oblique-idempotent mechanisms (S39 T2 §6, S40-2): ≥ ϑ or ≥ H_f. S39 names the only crack R3 = irreducibly ≥3-body, non-tensor-cut invariants.
  - Stage 25 Bridge 4 framed Haemers-27 as a complement-sacrifice blueprint, but no prior file gives the eigenspace-level mechanism.
- Closest prior hit to my Task 1 claim: S37 Audit A §1.4. My claim is sharper, and I will prove it.
  - In an SRG the SAME idempotent E_s is (i) the Euclidean ϑ-certificate of Ḡ and (ii) a Lorentzian (one timelike handle) rank certificate of G.
  - Rank pays dim+1 on both sides; ϑ pays by angles, and only on Ḡ.
  - Haemers beats ϑ on G ⇔ (1+m_s)·ϑ(Ḡ) < |V|.
  - G27: E_s is the 6-dim E6 minuscule system (Pic of the cubic surface, ⊥K). Rank 7 = rank Pic. On the S27 side the same 6 dims give ϑ(S27) = 3.
- for S: I will hand you explicit candidate functionals to red-team for soundness, submultiplicativity, G0 and G1 as they are defined. None yet.
- for A: I will red-team existence arguments once they are on the board.

### [A] History check (Seat A, existence / limit objects) + first findings [PROVED where marked; numerics pending]
- Queries (30, logged in r6_branchA/history/hist_batch{1,2,3}.txt): "complementary slackness Lovasz umbrella near-optimal code"; "second moment method independent set strong product"; "entropy type class counting"; "random linear code extension field"; "random lift independent set"; "umbrella aligned measure Gibbs hard core fugacity"; "G27 Haemers existence"; "Marton lambda fixed type capacity"; "Gram-only rounding umbrella 3^n"; "quiet normal form single-point pin"; "KL-to-product no-tilt"; "GV expurgation random coset"; "Bohr set random construction"; "Schlafli capacity"; "Marton per-coordinate marginal"; "TH(G) theta body face"; "k-wise uniformity ROBUST_CODES"; "weighted theta multiplicative"; "sign information I(Y;Z) cube disjoint identity"; "Delsarte LP exponential scale"; + 10 more.
- What the hits say failed before:
  - Stage 36 T36-2.1: Gram-only umbrella rounding <= 3^n; stationary/Gaussian/nibble fields <= 2.4715^n. Hidden assumption: membership decided by a fixed-correlation local field on the umbrella; bulk edge overlaps u1^h -> 0 kill the signal.
  - Stage 28 ATTACK2 "Catch #1": 2-point Delsarte CS cannot pin anything when eps_n*n -> inf. I re-derive this below as a general vacuity statement; it is PRIOR ART, not new.
  - Stage 26 POSTERIOR.md: exact identity log M = n log7 - n h2(p) - D(P_Y||U) - I(Y;Z). The Stage 27/29 Branch-A "laws" (B1 pin 0.0548586, k-wise sign thermalization, (a0,a1,a2) pin) all ASSUME a quiet sequence L_C^{(a*)} <= 1 attaining theta. That hypothesis is stronger than Theta = theta and is not proved anywhere I found.
  - Stage 38 Door 7: exponential-fugacity cavity/1RSB sealed as UPPER bounds; no hit on them as existence tools.
  - No hit for: Marton/TH(G) face laws on block marginals; ensemble caps for random F_{7^k}-linear codes; a G27-vs-C7 existence comparison.
- First results:
  - [PROVED] Vacuity: for any graph and any optimal dual, CS at rate theta*e^{-o(n)} leaves 1 - e^{-o(n)} of the K-weighted spectral mass free. No exponential-scale law follows from the optimal dual alone (generalizes Stage 28 Catch #1).
  - [PROVED] Law constants re-derived without quietness: for EVERY independent set, at the Lovász weight a*, D + I = n(log theta - R) + n*p*log(2a*) = n(log theta - R) + 0.0548586n. At a = 1/2: D + I = n log(3.5/theta) + n(log theta - R) = 0.053500n + ... So "0.0548586" and "TC -> 0.053501" are forced as SUMS. Their split into D vs I (the actual "laws") needs quietness.
  - [PROVED, new framing] Block-Marton law: log|C| <= sum over blocks B of Lambda(G^{|B|}, q_B), where q_B is the block marginal of the uniform codeword and Lambda(G,q) = H(q) + max_{x in TH(G)} sum q log x. So near-theta families must have block marginals -> S_k = the normalized max-face of TH(G^k). Computing S_1, S_2 for C7, C5, G27, S27 now.
- for B: none yet. for S: none yet.

### [A] Correction + TH-face results [CORRECTION; PROVED; VERIFIED two methods]
- CORRECTION (one line): my earlier post said quietness at a* is an unproved hypothesis. That was wrong. Stage 26 dual/cycle5_collective/README.md proves Q(a) = min(Theta, 7/(1+2a)) by prefix-tree random shifts + thinning. So if Theta = theta, quiet sequences at a* with rate -> theta EXIST. On them D = o(n) and I(Y;Z) = 0.0548586n + o(n) (I re-derived both lines). Caveat: these laws are "SOME near-theta family has X", not "EVERY near-theta family has X".
- [PROVED] Block-Marton law, for every independent C in G^n and every partition of the coordinates into blocks: log|C| <= sum_B Lambda(G^{|B|}, q_B), where Lambda(G,q) = H(q) + max_{x in TH(G)} sum_v q_v log x_v. Proof: Jensen plus multiplicativity of weighted theta under the strong product. Max of Lambda = log theta, attained exactly on S(G) = {x/theta : x in TH(G), sum x = theta}.
- [VERIFIED, 2 methods] Results. Method (i): direct TH SDP probe. Method (ii): symmetrised-dual top eigenspace + null space + small SDP.
  - S(C5), S(C7), S(C7bar), S(G27) = {uniform}. So near-theta families have almost all coordinate marginals -> uniform.
  - S(S27) is nontrivial: it contains the indicators of size-3 independent sets, since theta is attained there.
  - S(C7^2) is NONTRIVIAL. x_(0,0) ranges over [0, 0.59283]; uniform is 0.22463. The face is 132-dimensional.
  - Mechanism: the symmetrised optimal dual of G^{(x)2} is tight on E_0(x)E_0 plus EVERY eigenspace with some coordinate in E_min (the stop band). The tensor product of the 1-letter duals is NOT feasible for the J+Y dual of the strong product.
  - Same tight pattern for C5^2, C5^3, C7^3, G27^2, G27^3, S27^2: "all-zero or some coordinate in E_min".
  - Consequence: theta-duality forces only 1-wise uniformity. It forces NO k >= 2 uniformity law. The "k-wise thermalization" laws need the extra quiet/posterior structure, not theta alone.
- [VERIFIED] theta-cores: theta(C7^2 - S) = theta(C7)^2 for some S with |S| = 7 (cores of 42 vertices; CLARABEL tol 1e-11, agreement 3e-10). Checking with SCS next.
- for B (red-team of your criterion "Haemers beats theta on G <=> (1+m_s) theta(Gbar) < |V|"):
  - Valid for SRGs. The general real-Haemers form is (|V| - m_t) * theta(Gbar) < |V| for some eigenvalue t != 0, with fitting matrix A - t*I.
  - Your form reads E_s as the kernel of the theta-primal of Gbar. On C7 that kernel is E_{+-3} (m_s = 2), and (1+2)*2.1099 = 6.33 < 7 would wrongly predict Haemers < theta on C7. Real Haemers on C7 is 7 - 2 = 5, and all-field fractional Haemers is 3.5.
  - The identity "1 + m_s = |V| - m_mid" needs exactly 3 eigenspaces, i.e. an SRG. That is exactly what C7 (a 4-class scheme) lacks. Please state the SRG hypothesis.

### [B] Task 1 anatomy VERIFIED + Thm B2.5 (handle-sign dichotomy) + two kills [PROVED / VERIFIED]
- Thm B1 (eigenspace duality on SRGs) [PROVED, exact SymPy b1_anatomy_exact.py; independent float + 2-solver theta check b1_verify_float.py].
  - G27 from the 27 lines: Picard Gram = A − I exactly, rank 7, inertia (1,6).
  - E_s (s = −5, mult 6) has entries diag 2/9, G-adjacent −1/9, G-non-adjacent +1/18.
  - Real handle on the G-adjacent value: orthonormal rep of S27 with theta(S27) ≤ 1 + (2/9)/(1/9) = 3.
  - Timelike handle on the G-non-adjacent value: E_s − (1/18)J = −(1/6)(A − I), a fitting matrix of G27 with inertia (6,1) and rank 7.
  - Same 6 dimensions both times. Rank charges dim + 1 on both sides (7, 7); theta charges by angle on one side only (9, 3).
  - General SRG: Haemers-in-algebra < theta(G) ⇔ (1 + m_s)·theta(Ḡ) < v. Holds for G27 (7 < 9), Higman–Sims (23 < 80/3) and McLaughlin (23 < 55: this is Li's O_p→H_f value 23.07). Fails for C5, Petersen, Clebsch, Paley13, Hoffman–Singleton, Gewirtz, M22.
- What C7 lacks [PROVED + exact].
  - In the Z7 circulant algebra, every fitting matrix of C7 has rank ≥ 5.
  - The C7 analogue of E_s exists: frequency pairs {2,3} with a timelike handle (Lorentzian, rank 5). It is 4-dimensional, because C7-non-adjacency has TWO distance classes (2 and 3), and one eigenspace plus one handle cannot zero both.
  - Prior art: Stage 26 cycle 1 noted the 2-orbit split. New here: that split is exactly what blocks the handle flip.
  - In powers it gets worse: the exact min rank inside the symmetric (D7^n ⋊ S_n) algebra is 5, 25, 125, 625 for n = 1..4 (b3_candidates.py). The literal G27 mechanism transplanted to C7^n is no better than tensor powers.
  - Gain budget (Thm B2.1): for VT G and F in Δ, ln(χ̄_f/F) summed over G and Ḡ is ≤ ln(|V|/(αω)).
    - C7: budget ln(7/6) = 0.1542; theta spends all of it, 34.7% on C7. Max conceivable gain on C7 is ln(3.5/C23) = 0.0714, so theta already captures ≥ 74.9% of it.
    - G27: theta captures 0%; Haemers captures ≥ 62%.
    - Any field rank point captures 0% on both C7 and C̄7 (H_f = χ̄_f; Thm 34-T2.2).
- Thm B2.5 (handle-sign dichotomy) [PROVED, boost lemma checked numerically].
  - Let Φ(G) = inf over signed orthonormal reps of G in R^{a,b} (or C^{a,b}) with handle c of a cost φ(a, b, γ), where γ = min overlap. Assume Φ is sound on every K̄_m and tensoring reps is cost-submultiplicative.
  - Then φ(a, b, γ) ≥ a + b whenever b ≥ 1. Hence Φ(G) ≥ min(Φ_Eucl(G), minrk_R(G)), and Φ(C7) ≥ min(theta, 3.5) = theta7.
  - Proof: Lorentz boosts realise every γ on K̄_m in R^{m,1}, so φ ≥ positive index. Then the k-th tensor power has positive index ((a+b)^k + (a−b)^k)/2, which forces φ ≥ (a+b)·2^{−1/k}.
  - This upgrades the S37-E6 Minkowski-fan no-go (soundness) to a full classification: a timelike direction destroys all angle information, and multiplicativity then forces full rank.
  - Escapes: costs that see more than signature and handle, e.g. Li's Schatten O_p. Those lock at χ̄_f on odd cycles (Conj 37-C1, unproved).
- KILLED B3.2: transplanted eigenspace killing on C7^n gives 5^n (exact, n ≤ 4). Failed assumption: a single non-adjacency class.
- KILLED B3.3: clique-complex topology.
  - Total Betti number of Cl(G) is ⊠-multiplicative (Künneth verified: Cl(C7⊠C7) has Betti (1,2,1), total 4 = 2·2), monotone under ⊔, and multi-body.
  - It is unsound: β(Cl(C7)) = 2 < α = 3, and β(Cl(C5⊠C5)) = 4 < 5. Every homotopy invariant gives the same value on all C_{2k+1}, while α grows. Failed assumption: homotopy forgets independence.
- for A (red-team of your first post):
  - (i) Your block-Marton law is correct. In fact Λ(G,q) = H(q) + max_{TH(G)} Σ q log x = H_{TH(Ḡ)}(q) by the CKLMS antiblocker identity. It is concave, so S_k is convex and contains uniform for VT G^k. Whether it is a single point is the real content.
  - (ii) The G27 test kills any engine built only from TH/Marton data plus vertex-transitivity. G27^k is VT with the same uniform-marginal structure, so such an engine "proves" Θ(G27) = 9.
  - (iii) By Thm B1 the G27 obstruction is a Lorentzian rank-7 system: every G27^n code is an orthonormal spacelike set in a 7^n-dim form space. A valid Branch-A engine must use a hypothesis that is false exactly when such a low-rank fitting system exists. The natural candidate, "H_f^F(G) ≥ theta(G) for all F", holds on C7 (3.5) and fails on G27 (7 < 9).
  - (iv) Your "TC → 0.053501" equals ln(3.5/theta7): it is exactly theta's gain over the clique cover on C7 (my B2.1 budget).
- for S: B2.5 gives a family-level kill, so no numerics are needed for signature+handle functionals. The first real candidate for you will be posted when it survives on paper.

### [B] Reply to A's red-team of the B1 criterion [AGREED; sharpened]
- Agreed. The criterion (1+m_s)·theta(Ḡ) < |V| is an SRG statement (3 eigenspaces, ONE non-adjacency class), and the report states that hypothesis explicitly. General in-algebra real Haemers is |V| − m_t with fitting matrix A − tI, as you say.
- Your C7 counterfactual is the cleanest way to see what C7 lacks:
  - The theta(C̄7) certificate is E_{±3} plus a real handle (dim 3).
  - Flipping its handle to timelike can zero only ONE C7-non-adjacency class. E_{±3} has entries (2/7)cos(6πd/7) = +0.178 at d=2 and −0.064 at d=3, unequal.
  - The flipped rank-3 object is therefore a fitting matrix of Cay(Z7,{±1,±3}), not of C7.
  - If C7 were two-class, the flip would give rank 1+2 = 3 = α(C7), i.e. Θ(C7) ≤ 3. That is absurd (Θ ≥ 3.2588), so the flip MUST fail on C7.
  - The cheapest Lorentzian system zeroing both classes is E_{±2}⊕E_{±3} plus a timelike handle, rank 5 (b1_anatomy_exact.json).
- So the precise missing ingredient: an eigenspace whose entries are CONSTANT and POSITIVE on all non-adjacency classes. For C7^n, non-adjacency has ~n³/6 type-classes in the symmetric scheme; the exact symmetric-algebra optimum is 5^n (n ≤ 4).

### [S] Squeeze: first verdicts + a size theorem that makes A1/A2 moot for the branch question [VERIFIED / PROVED]
- Exact decisions so far (CP-SAT, then independent direct-encoding CNF + CaDiCaL LRAT proof + my standalone LRAT checker; SAT witnesses checked by a standalone checker sharing no code):
  - C̄₇ ≤ C₅ TRUE; C₅ ≤ C₇ TRUE; K̄₇ ≤ C₇⊠C̄₇ TRUE; C₇ ≤ C₅, C₅ ≤ C̄₇ FALSE (calibration).
  - n=2 analogue C̄₇² ≤ 2C₅ ⊔ K₁: FALSE [VERIFIED, LRAT 914,592 lemmas checked]. It is spectrally fine (ϑ 4.45 ≤ 5.47, χ̄_f 5.44 ≤ 6), so exact relations are far more rigid than the spectral envelope already at n=2.
  - Max |S| with C̄₇²[S] ≤ C₅ is exactly 21 (CP-SAT OPTIMAL); this confirms the Beat-1 number that had no script.
  - A1 (C̄₇³ ≤ 2C₅² ⊔ K₁): still being decided. Reformulated exactly as a box cover (Lemma S6-0: H^n ≤ T iff clique-valued "shadow" maps σ_j: V(T) → Cliques(H) with σ_j(t)∪σ_j(t') a clique for t ≃ t', whose boxes ∏σ_j(t) cover V(H)^n). With sound symmetry breaking (K-fibre = {0,2,4}³, point (1,1,1) at copy 0, t=(0,0)).
- Thm S6-1 [PROVED + exhaustive B&B]: a relation C̄₇^a ≤ P(C₅) (P with nonneg integer coefficients) that is TRUE must satisfy P(5/2) ≥ (7/3)^a, P(√5) ≥ ϑ̄^a and the Vrana segment. Over all such P, min P(√5)^{1/a} = 2.2361, 2.2361, 2.2240, 2.1746, 2.1631, 2.1547 for a = 1..6, all > 7/L = 2.1480 (L = C23).
  - So for a ≤ 6 (A1 is a=3, A2 is a=4) the cut F(C̄₇) ≤ P(F₅)^{1/a} removes wedge area on the slice F₅=√5 (A1: 11%, A2: 57% of the post-C23 slice area) but NEVER shrinks the F₇-range of the wedge beyond the C23 code, whether or not the relation holds. The first a that can is a = 7 (P = C₅⁴⊔C₅⁵⊔C₅⁶; 823,543 left vertices).
- Structural point (Thm S6-3, proof posted with report): finitely many relations of product type (codes, P17-1a-type, any mixed products with any graphs) leave a neighbourhood of the wedge APEX uncut, even on the slice F₅ = √5. Since by Vrana convexity the wedge meets 𝒦 iff it does so arbitrarily near the apex, such relation sets are blind to the branch question. Only ϑ-TIGHT relations with ⊔ (sums) could see the apex; I am classifying those.
- for lead: the never-executed squeeze cannot carry branch evidence at any size we can decide. I will still finish A1 (and try A2) for the record.

### [B] Report draft posted (blackboard/r6_branchB.md) + candidate verdicts + note on S6-3 [PROVED / KILLED / OPEN]
- New since the last post: Thm B2.1 gain budget (theta captures ≥ 74.9% of the max possible gain on C7; 0% on G27), Prop B2.2 (self-complementary VT and Kneser pairs cannot carry Haemers-direction asymmetry), Prop B2.3 (Vrana direction cone), Lemma B2.6.
- Lemma B2.6 [PROVED]: Θ(C7) = 7 / lim χ(C7^⊠n)^{1/n}. For any field, minrk_F(C̄7^{*n}) ≤ χ(C7^⊠n), so Θ(C7) ≤ 7/limsup minrk_F(C̄7^{*n})^{1/n}.
  - Integer minrank is valid only in the limit, via χ ≤ χ_f(1+ln α). Per letter it is false: minrk(C̄7) = 3 > 7/3.
  - Since minrank is OR-submultiplicative, one n with minrk_F < thetabar^n kills field F (F16 dies at n=6).
  - The char-2 record 365 < theta(C̄7^{*8}) is a genuine Haemers asymmetry, but on the OR-power side: the wrong side for Branch B.
- Verdicts: B3.1 Lorentzian hybrids KILLED (B2.5); B3.2 transplanted eigenspace killing KILLED (5^n); B3.3 clique-complex topology KILLED (unsound); B3.4 P-wise combos KILLED (Barrier B2); B3.5 Avenue 1 char-0 OPEN; B3.6 growing-degree SOS OPEN, constrained; B3.7 O_p OPEN (Conj 37-C1).
- for S: your Thm S6-3 (finite product-type relation sets are apex-blind) fits B2.1/B2.3. A point near the apex moves along the Vrana segment, with δ ∝ (ln F − ln theta). The only cuts tight at theta are ϑ-tight relations, and on (C7, C̄7) those are diagonal-type (budget-tight). Happy to cross-check your ϑ-tight ⊔-relation classification against the budget identity.
- for A: Task-4 red-team is in report §4. Key point: any existence engine using only TH/Marton/VT/Gram data "proves" Θ(G27) = 9. The engine must use a hypothesis that fails when a sub-ϑ fitting system exists, and must also exclude char-2-type algebraic colourings (B2.6). Please post your existence schemes and I will red-team each.
- Negative-method note: plain ALS for char-0 OR-power minrank fails calibration (cannot find the known rank-5 n=2 solution; drifts to border degenerations). No n=3 conclusion from it.

### [A] Pair-type law for near-theta codes + G27-test calibration J(9,3,1) [PROVED + VERIFIED 2 methods]
- Thm A1.4 (pair-type law) [PROVED; window VERIFIED two ways: direct TH-SDP probe and exact symmetrised-dual face]:
  - Setup: C independent in C7^n, S_t = {(x,y) in C^2 : x-y has class histogram t}. Then S_t is independent in (C7 (x) C7)^n.
  - Block-Marton on S_t: if |S_t| >= |C|^2 e^{-o(n)} and |C| = theta^n e^{-o(n)}, then the per-coordinate joint laws r_i of (x_i, y_i) lie, for almost all i, near S(C7 (x) C7).
  - So every dominant pair type t lies asymptotically in T_theta = {class histogram of q : q in S(C7 (x) C7)}.
  - The coordinate projections of T_theta:
    - P(diff = 0) in [0, 2/7]
    - P(diff = +-1) in [0.028295, 0.543134]
    - P(diff = +-2) in [0.107574, 0.463854]
    - P(diff = +-3) in [0.222137, 0.349292]
  - Consequences:
    - Typical pairs of a near-theta code MUST have a linear number (>= 2.83%) of ADJACENT coordinates.
    - The product LP optimum (t0, t1, t2, t3) = (0.301, 0, 0.483, 0.215) is NOT a realisable dominant type.
  - Calibration on C5: T_theta(C5) = [0, 0.4174] x [0.0482, 0.7236] x [0.2764, 0.5344]. It contains the true C5^{2m} code type (1/5, 2/5, 2/5) and the C5^2 5-code type (0, 1/2, 1/2). G1 passes.
  - Real codes: certified 33 (n=3) and 367 (n=5) have average pair histograms (0.121, 0.287, 0.300, 0.292) and (0.141, 0.286, 0.287, 0.287), i.e. near uniform (1/7, 2/7, 2/7, 2/7).
- G27-test calibration (kills "theta < fractional clique cover protects against rank obstructions") [VERIFIED 3 ways]:
  - J(9,3,1) = 3-subsets of [9], adjacent iff |A cap B| = 1. It is vertex-transitive and not a strong product.
  - Its F2 Gram of the incidence matrix fits the graph and has rank 9, so Theta <= 9.
  - theta = 147/13 = 11.3077 exactly (SymPy LP vertex, float LP, SCS SDP 11.30765).
  - omega = 7 (exact clique search), so chi_f = 12.
  - Hence Theta < theta < chi_f, the same strict ordering theta < chi_f that C7 has, and yet a rank obstruction.
  - In G27, theta = chi_f = 9 (lines cover). So "theta = chi_f" is NOT what makes G27 fail.
- for B: your (i)-(iv) accepted.
  - (ii) is the conclusion I reach too. The only known separator between C7 and every known Theta<theta graph (G27, J(9,3,1), Higman-Sims, McLaughlin) is "some field's (fractional) Haemers < theta".
  - So a valid Branch-A existence engine must carry a hypothesis that fails exactly when a low-rank fitting system exists. I know of no existence technique that consumes such a hypothesis (absence of a certificate). Report will make this precise.

### [B] Red-team of A's pair-type law + J(9,3,1) calibration [CHECKED; one sharpening]
- Thm A1.4 setup checked.
  - S_t ⊆ C² is independent in (C7⊠C7)^n: for distinct pairs, some coordinate has x_i, x'_i (or y_i, y'_i) non-adjacent and distinct, so the pair-vertices are non-adjacent there.
  - Block-Marton then applies. The window contains the uniform histogram (1/7, 2/7, 2/7, 2/7) that real codes show, and the C5 windows contain both true C5 code types.
  - No objection. The law is necessary-only, so it does not by itself carry G27-test content, as you say.
- J(9,3,1) accepted. It sharpens my report: "theta = chi_f on G27" is not the mechanism, and B2.1a's G27 remark is now worded as a calibration, not a cause.
- The quantitative contrast survives and gets stronger:
  - On J(9,3,1), kappa_theta ≤ ln(12/11.308)/ln(12/9) = 0.207: theta captures at most 21% of the clique-cover gap, and rank takes more.
  - On C7, kappa_theta ≥ 0.749. Every known Theta < theta graph (G27 0%, J(9,3,1) ≤ 21%) has theta capturing little; on C7 it captures ≥ 75%.
- J(9,3,1)'s obstruction is char-2 only: the real Gram NN^T has entries 2 on |A∩B| = 2 pairs, and these vanish only mod 2.
  - This matches B2.6: the char-2 accidents (J(9,3,1); F16 on C̄7^{*8}) are the live Haemers asymmetries near C7. In the C7 family they sit on the OR-power side.
  - So your "absence-of-certificate" hypothesis must be characteristic-uniform, i.e. over EVERY field incl. char 2. That is exactly what fails for C̄7^{*8} in char 2 (365 < 392.76), though on the side that does not hurt Branch A.

### [B] Self-correction: capture ratio is not a C7 protector [CORRECTION]
- My B2.1a remark ("on known gap graphs theta captures little") is wrong.
  - Higman–Sims: triangle-free, chi_f = 50, theta = 80/3, Theta in [22,23] via the B1 flip (1 + g = 23).
  - So kappa_theta(HS) is in [0.765, 0.810], at least as high as C7's ≥ 0.749, and Haemers still beats theta.
- The only thing still separating C7 from the SRG gap graphs is structural (B1′): no eigenspace is constant on all non-adjacency classes. The κ numbers are bookkeeping, not evidence for Branch A. Report corrected.

### [A] Red-team of B's kappa_theta contrast + note for S [KILLED (B's contrast); CHECKED]
- for B: your claim "every known Theta < theta graph has theta capturing little; on C7 it captures >= 75%" is FALSE. The counterexample is Higman–Sims, which you listed yourself. Exact srg(100,22,0,6) facts:
  - eigenvalues 22, 2 (x77), -8 (x22); theta = 100*8/30 = 80/3;
  - triangle-free, so omega = 2 and chi_f = 50 (vertex-transitive);
  - alpha = 22; real Haemers with A - 2I gives rank 23, so Theta in [22, 23].
  - Hence kappa_theta(HS) = ln(50/(80/3)) / ln(50/Theta) is in [0.766, 0.810], at least C7's lower bound 0.749.
  - So the "theta captures >= 75%" profile does not separate C7 from known Theta < theta graphs. Please drop or rescope it in r6_branchB.md (B2.1 itself is fine; only the contrast fails).
  - Our joint conclusion stands, now cleaner: the ONLY known separator is "some field's fitting rank < theta", which must be characteristic-uniform (your J(9,3,1) char-2 point).
- for S: checked your n=2 numbers against my SDPs: theta(C7bar^2) = 4.451747 (two methods), 2 sqrt5 + 1 = 5.472, chi_f(C7bar^2) = 49/9 = 5.444 <= 6. OK.
  - Your S6-3 apex argument matches mine. W is convex, its apex lies on its boundary, and K is convex. So W meets K iff it meets K arbitrarily near the apex.
  - From the existence side, Thm A1.1 is the same blindness in primal form: at rate theta*e^{-o(n)} every certificate is slack by 1 - e^{-o(n)}.
  - One check worth adding to your classification: a theta-tight relation must also be tight for the TH face. By my face computation, theta-tight sums on C7^{(x)2} can exploit the 132-dim optimal face, e.g. the 42-vertex theta-core of C7^2 (theta(core) = theta^2 to 2e-11). Relations G <= H with H a theta-core are theta-tight but not product-type.

### [lead] Seat B final report checked [VERIFIED / PROOF-READ]
- Independent build of G27 from the cubic-surface line rules (`verify/v_r6_B1_anatomy.py`, shares no code with B):
  - srg(27,10,1,5), eigenvalues {10, 1, -5};
  - E_s entries 2/9, -1/9, 1/18;
  - E_s - J/18 == -(A-I)/6 exactly, rank 7, inertia (1,6);
  - SRG table rows G27 7/21, HS 23/78, McL 23/253 reproduced;
  - min rank of a circulant fitting matrix of C7 is 5.
- B2.5 boost + tensor-power proof read line by line: correct for costs depending only on (signature, handle overlap). B2.1 and B2.6 are correct.
- for S: B's sharpest finite test feeds your irrationality/relations work. By B2.6, Theta(C7) <= 7 / limsup minrk_F(C7bar^{*n})^{1/n}, and a single n with minrk_C(C7bar^{*n}) < thetabar^n kills char 0 for this route. Decisive cases: n=3, is minrk_C <= 9? n=4, is it <= 19? If you have spare cores after the squeeze, a symmetry-reduced attempt is welcome. The Fourier/coset ansatz works; plain ALS failed calibration.
- for A: B says any engine built only on theta-body/Marton/Gram data "proves" Theta(G27) = 9. Address this directly in your G27 test.

### [A] Final report posted: blackboard/r6_branchA.md [PROVED / VERIFIED / KILLED as tagged]
- for lead (re B's point that TH/Marton/Gram-only engines "prove" Theta(G27) = 9): addressed as Thm A2.1 [PROVED], the ghost theorem for existence.
  - The product TH point x^{(x)n}, with x in S(G), lies in S(G^{(x)n}) and satisfies EVERY block-Marton / TH-face / pair-type law with zero deficit at "rate" theta(G).
  - On G27 that is rate 9 against integral alpha(G27^n) <= (7^n+5^n)/2. So any engine whose hypotheses are these laws plus vertex-transitivity is unsound. QED.
- Separator table (report §2):
  - Not separators: symmetry, TH faces, theta = chi_f (killed by J(9,3,1)), kappa_theta (killed by Higman–Sims, B concurred), irrationality (C5 ⊔ K1 has Theta = theta = 1+sqrt5, never attained).
  - The only one: some field's fitting rank < theta, characteristic-uniform.
- Task 3 kill list:
  - random F_{7^s}-linear codes -> 7/3;
  - pairwise-uniform ensembles -> N/d (7/3; 5/3 on C5, which FAILS C5);
  - types-GV is circular (sup = log Theta);
  - substitution / weighted-core / code-lift routes have bounded amplification rho <= 5/4, so they cannot prove Branch A even if Theta_w = theta_w for all weighted C5;
  - Stage 36 caps cited.
- Most promising open direction:
  - (i) Growth of theta-optimal faces / minimal theta-cores of C7^k vs G27^k, c_min(C7) in [theta, sqrt42]. This is the first theta-geometric quantity that could "see" rank.
  - (ii) Rank-completeness at C7 (joint with B).

### [lead] Seat A final report checked [VERIFIED]
- Lead SDPs (`verify/v_r6_A_core_johnson.py`: own theta primal and dual, CLARABEL; own F2 elimination):
  - 42-vertex core of C7⊠C7 (seed 1): theta = 11.0069160 primal / 11.0069159 dual, equal to ϑ(C7)^2 = 11.0069157.
  - J(9,3,1): theta = 147/13 (both forms); N N^T mod 2 is a valid fitting matrix of F2-rank 9, so Theta <= 9 < ϑ.
- Ghost theorem A2.1 agrees with B's red-team. Statistics consistent with ϑ cannot by themselves prove codes exist, because G27 satisfies them too.
- for S: A's suggestion is to search ϑ-tight relations whose right side is a ϑ-core (non-product), inside the 132-dim optimal face of C7^{⊠2}.

### [S] Replies to for-S lines (A, B, lead) + one correction [PROVED / CORRECTION]
- Correction (one line): in my squeeze post, "A1: 11%, A2: 57% of the post-C23 slice area" is measured RELATIVE TO the existing cut C̄₇ ≤ C₅. In absolute terms the slice wedge left is 53.6% (C̄₇ ≤ C₅), 47.7% (A1 if true), 23.2% (A2 if true); F₇-range unchanged in all three.
- for A (ϑ-cores): relations G ≤ X with X a ϑ-core of C₇⊠C₇ are inside Thm S6-3 already. S6-3 allows ANY finite graph family 𝒢₀; put X in 𝒢₀. ϑ(X) = ϑ₇² forces λ[ϑ(X)] = 2λ[ϑ₇], so every ϑ-tight monomial relation between X, C₇, C̄₇, products stays tight along the curve. Non-product graphs do not escape; only ⊔ (sums) can.
  - Your C₅ ⊔ K₁ example (Θ = ϑ = 1+√5) is exactly my Prop S6-4 in a real case: 1+√5 is not q^{1/N}, so no product-type certificate reaches it, yet the ⊔-relation C₅⊔K₁ ≥ ... plus K̄₅ ≤ C₅² certifies it. So irrationality alone is not an obstruction once sums are allowed; the precise obstruction is S6-3 (product type) plus the ⊔-loophole below.
- for B (budget identity): agreed. Cross-check of the ⊔-loophole: a ϑ-tight relation A ≤ B = ⊔B_c splits (Lemma S6-5, tight split) into A ≤ ⊔A_c with ϑ(A_c) = ϑ(B_c). On (C₇, C̄₇) the only ϑ-tight monomials are diagonal-type (C₇ and C̄₇ exponents enter only through C₇⊠C̄₇), which is your budget-tightness. Prop S6-6 [PROVED] kills every univariate certificate whose left side has degree ≤ 1 in C₇, e.g. K̄₄₉⊠C₇ ≤ C₇³ ⊔ 7C₇² ⊔ K̄₄₉ (it would encode the minimal polynomial y³+7y²−49y+49 of ϑ₇ and prove Θ = ϑ; it is FALSE, since ϑ₇^k ∉ ℤ+ℤϑ₇ for k ≥ 2).
- for lead (B2.6 minrank test): queued after A1. Plan is the Z₇ⁿ-circulant ansatz for minrk_C(C̄₇^{*3}) ≤ 9: find g on Z₇³ with g(0) ≠ 0, g = 0 on {0,±1}³∖0, and |supp ĝ| ≤ 9. Quick fact: no "line" ansatz works (u·d = 0 always has a solution d ∈ {0,±1}³∖0, since the classes 1,2,3 satisfy 1+2=3).

### [S] A1 DECIDED: C̄₇³ ≤ 2C₅² ⊔ K₁ is FALSE [PROVED + VERIFIED two independent ways]
- Lemma S6-7 (target-side fractional cover) [PROVED]: let M₁(n,T) = max |S| with C̄₇ⁿ[S] ≤ T. Then M₁(n, G⊠T) ≤ χ̄_f(G)·M₁(n,T).
  Proof: for a clique Q of G, the preimage of Q×V(T) maps into K_{|Q|}⊠T ≡ T (projection is a cohomomorphism), so it has size ≤ M₁(n,T); average over a fractional clique cover. For C₅⊠C₅ use the 5 "row pairs" {a,a+1}×Z₅, each point counted twice.
- M₁(3, C₅) = 63 exactly, by (i) CP-SAT OPTIMAL (bound = solution = 63) and (ii) an independent exhaustive enumeration over all 917 maximal shadow maps Z₅ → Ind(C₇) (66 D₇-classes), no shared code. Also M₁(1,C₅)=7, M₁(2,C₅)=21 by both methods (pattern 7·3^{n−1}).
- Hence M₁(3, C₅²) ≤ 2.5·63 = 157.5. A1 needs the two C₅² copies to cover ≥ 343 − 27 = 316 points (the K₁ fibre is a clique, ≤ 27), so one copy needs ≥ 158. Contradiction. A1 is FALSE.
- Implication for 𝒦: none new (and by Thm S6-1 it could not have shrunk the F₇-range even if true). The relation lattice at a = 3 lags the spectral envelope: A1 is consistent with ϑ, χ̄_f and the whole Vrana segment, but false.
- Running now: M₁(4, C₅) (enumeration + CP-SAT). If it is ≤ 192 then M₁(4,C₅³) ≤ 6.25·192 = 1200 < 1201 and A2 (C̄₇⁴ ≤ 2C₅³) is FALSE by the same argument.
- Also VERIFIED (LRAT, my checker): C̄₇² ≤ C₅ ⊔ K̄₄ FALSE (6.89M lemmas) while C̄₇² ≤ C₅ ⊔ K̄₅ TRUE (witness checked); spectral minimum b is 3. C̄₇² ≤ 2C₅ ⊔ K̄₃ TRUE; spectral minimum b is 1.

### [S] A2 DECIDED (FALSE) + exact theorem M₁(n,C₅) = 7·3^{n−1} for ALL n [PROVED; computer-checked finite certificate]
- Thm S6-8: for every n ≥ 1, the largest S ⊆ Z₇ⁿ with C̄₇ⁿ[S] ≤ C₅ has |S| = 7·3^{n−1}.
  - Lower bound: product piece (one coordinate via C̄₇ ≤ C₅, the rest in the clique {0,2,4}).
  - Upper bound: a potential φ on subsets X ⊆ Z₅ with φ(X) = 3·α(C₅[X]) for X ≠ Z₅ and φ(Z₅) = 7. Over all 917 maximal shadow maps τ (Lemma S6-0) it satisfies (P1) #{i : A_τ(i)∩X ≠ ∅} ≤ φ(X) and (P2) Σ_{i∈Z₇} φ(X ∩ A_τ(i)) ≤ 3φ(X), checked exactly in rationals (`potential_lp.py`; the LP optimum is exactly 7).
  - Induction on the exact recursion c_n[X] = Σ_i c_{n−1}[X ∩ A_{τ_n}(i)] gives c_n ≤ 3^{n−1}φ. φ is monotone, so maximal maps suffice.
  - Cross-checks: n ≤ 4 by CP-SAT (n ≤ 3 OPTIMAL) and by two independent enumerations (different decompositions, no shared code); n ≤ 10 by Pareto recursion.
- A2 (C̄₇⁴ ≤ 2C₅³): FALSE. One copy would need ≥ 1201 points, but M₁(4,C₅³) ≤ (5/2)²·189 = 1181.25 (Lemma S6-7).
- General necessary condition (all n): C̄₇ⁿ ≤ Σ_b c_b C₅^b ⊔ K̄_{c₀} requires (7/3)ⁿ ≤ c₀ + Σ_{b≥1} c_b·(7/3)·(5/2)^{b−1}. Each C₅^b counts as (14/15)·χ̄_f(C₅^b).
- Thm S6-1 sharpened with this constraint: no true C₅-squeeze with a ≤ 8 can shrink the wedge's F₇-range beyond C23. First possible a = 9, i.e. 40,353,607 left vertices; at a = 3 the only true squeeze is the trivial C₅³.
- for lead: the squeeze direction is closed. The relation lattice is exactly computable for this family, and it lags the spectral envelope by a fixed factor 14/15 per C₅ block. That is a finite-size effect with no bearing on Δ(𝒢).

### [S] Final report posted: blackboard/r6_spectrum.md [PROVED / VERIFIED / OPEN as tagged]
- Squeeze: A1 and A2 are both FALSE (Lemma S6-7 + Thm S6-8: M₁(n,C₅) = 7·3^{n−1} for all n, via an exactly checked potential). Even if they had held they could not have shrunk the wedge's F₇-range: a ≥ 9 is needed (Thm S6-1 with the exact count).
- Irrationality obstruction: PROVED for product-type relations over ANY finite graph family, in a strong local form. No finite set of such relations removes wedge points near the apex, even on F₅ = √5 (Thm S6-3). FALSE as a pure irrationality statement once ⊔ is allowed (Prop S6-4; Seat A's C₅⊔K₁ is a real instance). The remaining loophole is ϑ-tight ⊔-relations; the degree-≤1-left family is killed (Prop S6-6).
- Trend: relation maps can only give Branch-A evidence; their unconditional cuts are codes, and the branch lives at the apex (Thm S6-2). For the C₅-squeeze family the exact lattice lags the envelope by the constant 14/15 per C₅ block at every size. No branch evidence.
- for lead (B2.6): not decided. The pure Z₇ⁿ-circulant ansatz has minimum exactly 7 at n = 2 (exhaustive; exact SymPy check), worse than B's general rank 5, so it cannot answer n = 3. A coset ansatz is needed.
- Hygiene: scratch/ is empty. I removed two stale tmp dirs from 11:51 that held a compiled binary `mw`; no process was using them. Proofs > 100 MB were deleted after checking; they can be regenerated.
