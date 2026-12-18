# OPERATION C₇ CRASH — Phase 0 · seat `information-theory` (task-40)

**Seat:** information-theory · 2026-12-16 · anchor origin/main `a6a46ea` · wick, CPU only, no commits.
**Read:** CHARTER.md, SEED_BUBBLE.md, STEP23_SYNTHESIS + STEP23_BRIEF, HYPOTHESIS/KILL/ASSUMPTION ledgers, WORKING_STATE tail, PROBLEM_ANATOMY_PHYSICS, Stage-30 coupling-constant, Stage-29 B-MG/SDPI + MULTILETTER, cycle15 sift, Step-19 weighted-pentagon note, and phase0 memos of fresh-eyes-generalist and proof-architect2.
**Corridor (unchanged):** 3.258840066218353 ≤ 3.2588407547461085 < Θ(C₇) ≤ ϑ = 3.3176672073940954.
**Tags:** [Proved] / [Numerical] / [Idea] / [Conjecture] / [Refuted]. Files: this README + `entropy_gap_probe.py`, `entropy_gap_results.json`, copies of p1/p2*/p3_best npy.

## 0. One screen

Information theory has **no new sub-ϑ bound to hand today**, but it has *one unspent nonlinear inequality* and it produced a clean new target quantity. Classical IT collapses on C₇ exactly as the record says: Körner graph entropy gives 3.5; Marton λ is the exact object (max λ = log ϑ, C ≤ λ, strict gap ≡ Θ<ϑ); the Witsenhausen rate is exactly 7/Θ (VT bridge, a reformulation); feedback is C₀F=log(7/2)=3.5≥ϑ (above the corridor); fixed-list-size list capacity is ≤ log χ_f; linear non-Shannon entropic LPs give Δ=0 (Stage 36 T3-3). What is genuinely new here:

1. **IT-GAP target [Conjecture]**: Δ_n(s) := (1/n)[H(p*_n(s)) + log m_n(s)] ≥ c > 0 for some s₀∈(u₁,0.60). This is a *nonlinear* entropy inequality at the equilibrium, and it implies Λ_n(s₀)≥c/ln(1/s₀) ⇒ Θ<ϑ via Thm R30-1 — exactly proof-architect2's obligation CC-1 with an entropy certificate. First numbers (new, computed): Δ at s=u₁ = **0.3284, 0.2240, 0.2588** for n=1,2,3 (p1, p2*, p3_best); at s=0.60: **0.3472, 0.2398, 0.2756**. No decay visible.
2. **Entropy–energy inequality [Proved n=1, Numerical n=2]**: H(p) ≥ −log⟨p, W_s^{⊗n}p⟩ for all p∈Δ(ℤ₇ⁿ) (n=1 by Σp²≥e^{−H}; n=2 random search 600 draws min 1.8e−8 ≥0, equality at 2-point laws with one non-adjacent coordinate). It is an "entropy form" of the s=u₁ Lovász bound; Δ is its slack at the minimiser. If true for all n it gives Δ≥0 for free.
3. **Chromatic-entropy number [Numerical]**: H_χ(C₇,U)=H(3/7,2/7,2/7)=1.0790 nats (the (3,2,2) colouring), while log R(C₇)=log(7/ϑ)=0.7466. So the single-letter chromatic entropy is *not* Witsenhausen's rate (only the asymptotic chromatic entropy is); this kills the naive "single-letter H_χ lower-bounds χ-rate" fantasy.
4. **Top two developments**: IT-A = the entropy-gap inequality; IT-B = weighted/type-conditional capacity (first strict Marton gap via C₇[q], a type-refined spectral point). 8 more wild cards in §2.

## 1. Classical IT scorecard on C₇ (what is already spent, with anchors)

| tool | value on C₇ | verdict |
|---|---|---|
| Körner graph entropy H_K | H_K(C₇,U)=log(7/3)=0.847; max_P H_K(C̄₇,P)=log 3.5; chain C(G,P)≤λ(G,P)≤H_K(Ḡ,P) | **3.5 wall** (Cycle15 Thm S15.1; Step21 spectral_synth §2.2; Marton 1993). Dead. |
| Marton λ(C₇,P) | max_P λ=log ϑ; C(C₇,P)≤λ; C=λ iff no strict gap; C(C₅,P) open for every non-uniform full-support P | **the exact object; no method to break it.** (Step19 r3_literature_weighted_pentagon) |
| Witsenhausen rate R(G)=lim χ(G^{⊠d})^{1/d} | R(C₇)=7/Θ exactly: χ_f(C₇^{⊠d})=7ᵈ/α_d (vertex-transitive), χ_f≤χ≤χ_f(1+ln|V|) | **reformulation, not a bound** (Stage19 wedge_c_c1 §2.1). W32.3 unaffected. |
| chromatic entropy H_χ | H_χ(C₇,U)=1.0790 nats; log R=0.7466 | single-letter version is not the rate (new number, §0.3) |
| Shannon 1956 feedback | C₀F = log α* (fractional packing number of the channel bipartite graph); math-historian computes α*=7/2 for C₇ via the D₇-invariant clique-channel; C₀F≥Θ always | value 3.5 ≥ ϑ > Θ; no sub-ϑ bound (their §0.1 item 5; my earlier log χ_f note was wrong) |
| list-decoding (fixed list L) | any L-list-decodable C obeys \lvert C\rvert·3ⁿ=Σ_y\lvert N[y]∩C\rvert≤L·7ⁿ ⇒ rate ≤ log(7/3) | **≤ log χ_f < Θ_lo**; list capacity cannot upper-bound Θ. [Proved, trivial] |
| linear non-Shannon entropic LP | Shannon=ZY98=Ingleton, Δ=0 on six honest couplings; Γ₄^Ing=Γ₄^lin | closed (Stage36 Thm T3-3). [Refuted as lever] |
| SDPI / Mrs Gerber | s*(U_{±3})=cos²(π/7)=0.811745; 16× stop-band contraction; 6-channel table 0.8117..0.0222 | exact 1-D constants (S29-B1); **H4 (nonlinear all-n) never written** |
| Shannon holography | Thms M1.1–M1.3 proved; M1-Main open (aperiodic holographic obstruction) | live but blocked (S29 M1; M1-Risk-1/2) |
| coupling constant | (1/n)ln α_n = ln ϑ − ∫_{u₁}^{1}Λ_n(s)ds/s; H(Y\|X)=n(Δ_H−Λ_n ln s) | exact identity (Thm R30-1); missing CC-1 (proof-architect2 §3.2) |

**Newer zero-error literature (checked; no new sub-ϑ bound):** arXiv:2608.30273 (heterogeneous recursive constructions; claims Θ(C₇)≥3.25883262 at n=500 — *below* the record lower bound 3.25884075 from C23); Li 2612.15316 (O, O_p: Θ*<ϑ for some graphs; O(C₇) open); 2610.20775 (θ_α continuum, all ≥ϑ on C₇); 2610.21071 (no-signalling SDP Γ, new); 2404.16763 (asymptotic spectrum distance / graph limits). The only new upper-bound points remain Li O(C₇) (indefinite-S SDP) and Γ_NS.

**Practical reading.** Any "new entropy inequality" that is a *linear* Shannon/non-Shannon inequality is dead by Stage 36. The only unspent class is a genuinely *nonlinear, tensorizing* inequality on the equilibrium law (H4 / IT-GAP / IT-SDPI below). Everything else in IT is either a reformulation or the 3.5 wall.

## 2. Wild-idea cards (10; one-line idea → why it could break the wall → first test)

- **IT-1 [Idea] Entropy-gap inequality at the freezing window.** Δ_n(s)=(H(p*)+log m_n(s))/n ≥ c>0 for some s₀∈(u₁,0.60). *Why:* a nonlinear (single-law entropy) inequality — invisible to every conic/SDP ceiling — and it implies CC-1 via an exact identity. *First test:* done — Δ=0.3284, 0.2240, 0.2588 at s=u₁ (n=1,2,3). → **Top-1**.
- **IT-2 [Idea] Entropy–energy inequality H(p) ≥ −log⟨p,W_s^{⊗n}p⟩.** *Why:* if true (n=1 proved; n=2 numerical) it is a new entropy form of the Lovász bound and a proof engine for IT-1; its slack is Δ. *First test:* n=2 local optimisation for a counterexample (min found 1.8e−8 ≈0 at 2-point laws); try a conditional-Jensen n=2 proof.
- **IT-3 [Idea] Weighted-type capacity: first strict Marton gap for C₇.** Find q (blow-up C₇[q]) with Θ(C₇[q])<ϑ_w(q), i.e. C(C₇,P*)<λ(C₇,P*) at the λ-optimal type. *Why:* type-refined spectral point; the weighted C₇ problem is untouched; a strict Marton gap has never been proved. *First test:* small q (single-coordinate boost), weighted θ vs weighted type-LP. → **Top-2**.
- **IT-4 [Idea] The H4 SDPI / entropy-power bootstrap.** A nonlinear contraction inequality for the W_s-equilibrium: e.g. D(P_{Y}‖U) contracts with an s-dependent constant; use the exact s*(U_{±3})=0.811745 spectrum as a calibration point. *Why:* the record's only unexecuted entropy door; must be exactly tight on C₅^{2m}. *First test:* write any candidate on the exact n=1,2 minimisers; check C₅^{2m} and the 505/49 point.
- **IT-5 [Idea] Chromatic-entropy dual: lower-bound χ(C₇^{⊠d}) through colouring entropy.** χ^{1/d}→7/Θ; H_χ(C₇,U)=1.079>0.7466 shows the single-letter entropy is *above* the rate; look for a *super*-multiplicative colouring-entropy inequality (e.g. "H_χ(G⊠H,U)≥H_χ(G,U)+H_χ(H,U)−slack"), or a fractional-entropy LP whose dual is an all-n χ bound. *First test:* compute H_χ(C₇^{⊠2},U) (49 vertices; entropy of a least-entropy proper colouring — LP/CP-SAT) and compare with 2·0.7466.
- **IT-6 [Idea] Common information of the optimal two-replica coupling.** Take (X,Y)~q_{p,s} (the Gibbs conflict pair). Gács–Körner common info of (X,Y) is 0 generically; Wyner common information / exact common info could be a new "nonlinear entropy" number attached to the equilibrium. *Why:* common-information is the part of entropy that *cannot* be shared — a different nonlinear functional. *First test:* compute C_GK and Wyner C_W on n=1,2 optimisers; see if C_W/n has a finite limit and whether it sees ϑ.
- **IT-7 [Idea] Graph rate–distortion R(D).** Define distortion 1[conflict]; R(D)=min I(X;Y) s.t. Pr[X~Y]≤D (or the dual: "covering by independent sets"). D=0 degenerates to Witsenhausen/χ; the slope at D=0 is the "capacity" dual. *Why:* a new 1-parameter entropy functional; Blahut–Arimoto on C₇ is computable. *First test:* compute R(D) for small D numerically and compare its Legendre slope with log Θ.
- **IT-8 [Idea] Hypergraph entropy for the 3-body conflict hypergraph.** The 2-body confusability graph gives C7; the 3-uniform hypergraph of conflicting triples could carry a Körner–Marton hypergraph entropy bound strictly below the graph-based 3.5. *Why:* hypergraph entropy was invented exactly for cases graph entropy is loose (Körner–Marton 1990). *First test:* state the hypergraph entropy on C₇², compute it (fractional covers over independent triples); compare with 3.5.
- **IT-9 [Idea] Entropic uncertainty on the difference-measure Fourier pair.** For a code C: N=C−C has N(0)=M, N=0 on B\{0}, N̂≥0, |supp N̂|=|supp Ŝ|. Maassen–Uffink / Donoho–Stark (H(supp N)+H(supp N̂)≥n log7) with |supp N| bound might cut. *Why:* a genuinely non-PSD information inequality on a *pair* of supports. *First test:* evaluate H(supp N)+H(supp N̂) on n=2 optima / compare with n log7.
- **IT-10 [Idea] Post-2026 quantum/no-signalling spectral points.** Li's O(C₇) indefinite-S SDP (target; proof-architect2's inertia strata) and the no-signalling SDP Γ(K) (2610.21071): both are new upper bounds; evaluate on C₇. *Why:* only new points after the Step-20/21 screen. *First test:* the indefinite-S SDP with inertia (2,1) (proof-architect2) and Γ for the classical C₇ channel.

**Screened out (do not re-pitch as new):** list-decoding (≤χ_f), feedback (C₀F=3.5, above ϑ), graph entropy (3.5), linear non-Shannon LPs (Stage 36), Rényi θ_α (≥ϑ), index-coding/HTS LP (≥ϑ), q-independent witnesses, single-letter chromatic entropy.

## 3. Top-1 developed — IT-A: the entropy-gap inequality (CC-1 with an entropy certificate)

**Exact claim (Conjecture IT-GAP).** Let m_n(s)=min_{p∈Δ}pᵀW_s^{⊗n}p, W_s=I+sA(C₇), p*_n(s) a minimiser, and
  Δ_n(s) := (1/n)[ H(p*_n(s)) + log m_n(s) ]  (the 'entropy gap' of Stage 30, Γ_H).
Then **∃s₀∈(u₁,0.60), c>0: Δ_n(s₀) ≥ c for all n**.
Support: Δ_n(u₁)=0.3284, 0.2240, 0.2588; Δ_n(0.60)=0.3472, 0.2398, 0.2756; Δ_n(1)=0.5004,0.3795,0.4198 (n=1,2,3best). Λ_n(u₁)=0.2341,0.1940,0.2074. No decay in n=1..3.
**Hidden assumption broken.** "Only the energy pᵀW_s^{⊗n}p matters; the entropy of a single law is a free diagnostic with no teeth" (= every all-n certificate can be read from conic/2-point data, so θ-tight relaxations exhaust it). Δ_n is *nonlinear in p*; a proof cannot be a Delsarte/SDP consequence (those are ϑ-tight).
**Nearest prior.** Stage 30 `Δ_H` and the identity H(Y|X)=n(Δ_H−Λ_n ln s) (diagnostic only; no lower-bound target); PROBLEM_ANATOMY H4; S29-B1 SDPI (1-D constants); proof-architect2 CC-1. archive_search "entropy gap"/"Δ_H": no such conjecture. New: the n≤3 numbers, the target, and IT-2.
**Path to Θ(C₇).** The Gibbs identity (exact, Stage 30) gives Λ_n(s) ≥ Δ_n(s)/ln(1/s) for every s∈(u₁,1). Hence Δ_n(s₀)≥c ⇒ Λ_n(s₀)≥c/ln(1/s₀)>0, i.e. CC-1, and Thm R30-1 gives
  ln(ϑ/Θ) = ∫_{u₁}^{1}Λ_∞(s) ds/s ≥ c ∫_{u₁}^{s₀} ds/(s ln(1/s)) > 0  ⇒ Θ<ϑ.
(The integral is a fixed positive number once s₀>u₁; no need for an a priori constant.)
**First test (executed: `entropy_gap_probe.py` → `entropy_gap_results.json`).** (a) Δ at the known exact minimisers: values above; (b) random test of the n=1 proof-able entropy–energy inequality: n=1 min 7.7e−11, n=2 min 1.8e−8 (600 draws; both ≥0, equality at 2-point laws with a non-adjacent coordinate); (c) note `min over all p` of H+log m is 0 (δ laws) — so IT-GAP must be a *minimiser-level* statement, not a global one. Next: n=4,5 exact optimisers (ILas2/Las2 points exist) to see whether Δ dips below ~0.2; check whether Δ_n ≥ (1/n)log(θ^n/α_n)-type bounds it.
**Calibration.** C₅^{2m}: Λ≡0, so the route is vacuous there; a valid entropy inequality must NOT claim Δ>0 on C₅ (it cannot: ∫Λ=0 forces Λ=0; check whether Δ_C5 also is 0 or not — only Λ is used). C₆: same. G0: random/flat laws have H≈n log7 and m≈their energy, Δ is generic — the inequality must fail to bound them (it is about the minimiser). G27: n/a (not a spectral point). W32.3: no multiplicative functional claimed.
**Kill criterion.** Any n with Δ_n(s)<c for all tested s≤0.60 (e.g. an n=4/5 exact minimiser with Δ≤0.15), or a proof that Δ_n=O(1/n) (e.g. H(p*_n)≤n log ϑ+O(1)); or the entropy–energy inequality failing at n=2 (search for a negative F).

## 4. Top-2 developed — IT-B: weighted-type capacity and the first strict Marton gap for C₇

**Exact claim (Conjecture IT-TYPE).** Let q∈ℝ₊⁷ and C₇[q] the blow-up (vertex i replaced by an independent set of size q_i; blow-up of H is H[q]). Then
  Θ(C₇[q]) = max_{P∈Δ} [ C(C₇,P) + Σ_i P_i log q_i ],   θ_w(q)=ϑ(C₇[q]) = max_P [ λ(C₇,P) + Σ_i P_i log q_i ]  (Vrana G-join; Knuth),
where C(C₇,P) is the Csiszár–Körner type capacity and λ Marton's entropy. **There exist weights q and a type P*** with C(C₇,P*) < λ(C₇,P*) — equivalently Θ(C₇[q]) < ϑ_w(q) for some q**. (Current record: no weighted C₇ computation exists; for C₅ the analogous question is the open weighted-pentagon problem.)
**Hidden assumption broken.** "The uniform type is the only relevant point, so the fixed-type capacity C(C₇,P) is irrelevant." A weighted blow-up *forces* a non-uniform λ-optimal type; the weighted problem is finite (7 weights, SDP for ϑ_w) and can isolate a small-support type where C(C₇,P) is analysable.
**Nearest prior.** Marton 1993 (λ, C≤λ); Tuncel–Nayak–Koulgi–Rose 2009 & Charpenay–Le Treust–Roumy 2023/25 (C(C₅,P) open, no non-uniform formula); Step-19 r3_literature_weighted_pentagon (§1–3: Vrana G-join, Sason lex products); Step-21 S1 (weighted pentagon type-LP vacuous at p*); archive_search: "weighted C7"/"weighted heptagon capacity"/"type capacity C7" → no direct prior (only weighted observer/heptagon questions, unrelated).
**Path to Θ(C₇).** Honest: a strict weighted gap is **not** by itself a proof that Θ(C₇)<ϑ (max over P is at U). It is the first strict Marton gap and produces a *type-refined spectral point* below λ at P*; the path is then (i) understand the gap mechanism at a tractable type, (ii) ask whether the type-deficit functional D(P)=λ−C satisfies a maximum principle forcing D(U)>0, or (iii) dualise the type-LP mechanism to P=U. This is a stepping-stone card, not a closure claim.
**First test.** (a) compute θ_w(q) (weighted ϑ SDP) for a small family q: e.g. q=(a,1,1,1,1,1,1), a∈{2,3,5,7}, and symmetric 2-level weights; (b) build the weighted type-LP (weighted analogue of the D₇≀S_d type-LP / a blow-up Delsarte LP) and compare with θ_w(q); (c) if they separate, certify with a concrete weighted code. See also `Q-ψ` machinery Step-21.
**Calibration.** G1: do not claim a C₅ gap (Θ(C₅)=θ): the weighted C₅ question is open — no over-kill. G0: weighted LP must not be violated by random sets. Check q=1 reduces exactly to the known unweighted numbers; check blow-up multiplicativity on a known case (C₅[q] uniform: weighted θ = Σ q_i·... ), and the "weighted observer" numbers from Stage 26 as sanity.
**Kill criterion.** For all tested q, weighted type-LP value = θ_w(q) (as HTS did on 7 pentagon weightings) ⇒ this route is vacuous; or a proof that C(C₇,P)=λ(C₇,P) for all full-support P.

## 5. If I had 100 hours and no fear

Prove or refute the **entropy–energy inequality** for all n (try a conditional-Jensen/tensorisation argument; search hard for a counterexample at n=2–3), then prove **IT-GAP**: characterise p*_n(s) enough to show the slack at the minimiser is uniform. In parallel run the **weighted-C₇ type-capacity** first test (weighted θ vs weighted type-LP for small q) and compute Δ at the n=4,5 exact optima. The prize is a genuinely nonlinear all-n inequality — the only entropy object not already ruled out by Stage 36 — calibrated against C₅, C₆, G0, G27.

## 6. Cross-pollination (written after reading other seats)

- **fresh-eyes-generalist (FE-10: "graph-entropy variational principle")**: the record's entropy landscape is now mapped — H_K→3.5, Marton λ=max logϑ (the exact target), Witsenhausen/chromatic=7/Θ exactly (reformulation), so FE-10's only untried version is the *type-dependent* variational principle (Vrana convex corners: a new corner = a new spectral point) or a nonlinear inequality (IT-1/IT-4). FE-1 (θ-rigidity) pairs with the slack Δ: a θ-tight sequence needs H(p*)+log m→0, i.e. Δ→0, so **IT-GAP is the quantitative negation of the rigidity hypothesis**. FE-8 (new spectral point) ∩ my IT-3: a weighted type gap is a type-refined spectral point.
- **proof-architect2**: their **CC-1** (∃δ,c ∀n ∀s∈[u₁,u₁+δ]: Λ_n(s)≥c) is exactly what IT-GAP implies (via H(Y|X)=n(Δ−Λln s)): IT-GAP is a *nonlinear-entropy route to CC-1*. Their §3.3 "CC-1 missing lemma" lacks any proposed certificate; Δ is a candidate. Their W8 (uncertainty) overlaps my IT-9; their A2 ("the only all-d route is spectral") is the assumption IT-1 breaks. Also their §5 item 3 (the ≥-IDel direction bug) is noted.
- **red-team** probes (IDel): read only the filenames/values in the seat dir; not used further.
- **math-historian** (read after first draft): their §0.1 primary-source Shannon 1956 reading corrects my feedback line: C₀F=log(fractional packing number)=log(7/2)=3.5 for C₇ (≥Θ, above ϑ) — not log χ_f. Their H4 (Shannon Thm 1 channel program = 7/2 for C₇, Thm 2 KKT equality witness) is a no-go + rigor format; their TOP-B (θ-rigidity / complementary slackness) is the same rigidity column as fresh-eyes FE-1, and IT-GAP (Δ→0) is its quantitative negation. Their W1 (Gauss-period composition vector refinement of IDel) is a new integrality tooth; not an IT object.
- **science-patterns** (read after first draft): their Bragg order parameter M(S)=max|Ŝ(ξ)|/|S| (all 980 n=2 optima M=.7115–.7741) and the observation that the θ-tight Delsarte LP is blind to Bragg order is the best argument that single-law/Fourier-magnitude data sits outside the conic cone — the same gap my IT-GAP targets (equilibrium entropy slack vs energy). Their complement-charge reading (every new spectral point must be complement-asymmetric) is compatible with my IT-3 type-refined point.
- **Not yet available / not read:** math-historian, topologist, number-theory-deep, science-patterns memos (no README at write time). I read fresh-eyes and proof-architect2.

## 7. Files & reproduction (all in this seat dir; CPU only; no commits)

- `entropy_gap_probe.py` — computes Δ_n(s), Λ_n(s), the H(Y|X) identity check, the entropy–energy random test, H_χ(C₇,U), log(7/ϑ).
- `entropy_gap_results.json` — all numbers quoted in §0/§3.
- `q1_p1.npy`, `p2star.npy`, `p3_best.npy` — copies of the Step-23 probabilist optimisers (read-only source).
Run: `cd research/07_mechanism_campaigns/operation_c7_crash/phase0/information-theory && /home/callard/shannon/.venv/bin/python -B entropy_gap_probe.py`.
No file outside `research/07_mechanism_campaigns/operation_c7_crash/phase0/information-theory/` was written.

