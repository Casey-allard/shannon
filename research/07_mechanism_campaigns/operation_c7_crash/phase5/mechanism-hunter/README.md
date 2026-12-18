# OPERATION C₇ CRASH — Phase 5 · seat `mechanism-hunter` (task-70)

**Post-K2 new-mechanism search: cards + no-go digest.**

**Seat:** mechanism-hunter · 2026-12-16/17 · anchor origin/main `4ab9c35` · wick CPU only, no commits · `research/07_mechanism_campaigns/operation_c7_crash/phase5/mechanism-hunter/README.md`
**Corridor (unchanged):** 3.258840066218353 ≤ 3.2588407547461085 < Θ(C₇) ≤ θ := 3.3176672073940954.
**Tags:** [Proved]/[Numerical]/[Idea]/[Conjecture]/[Refuted].

**Read:** PHASE5_BRIEF; PHASE0–4 syntheses; phase4 READMEs (k2-rescue, m1-lc, theta-rank, theta-rank-round2, wild-fallback, phase3-redteam); phase3 READMEs (m1-lc, m1-sp5, theta-rank, wild-fallback); phase2 READMEs (entropy-mechanism, rigidity-mechanism, proof-architect3, wild-mechanism, fresh-eyes2); phase0/fresh-eyes-generalist PHASE_A_DIVERGENCE; phase1 itgap-proof, rigidity-bound; Step-22 KILL/HYPOTHESIS/ASSUMPTION ledgers; phase5 m1-lc + theta-rank READMEs (completed seats).

## 0. One screen

1. **No corridor move; no new bound claimed.** After the full synthesis + no-go map I have **two genuinely untried mechanism shapes** (MH-1/MH-2 are one family, MH-3 a second) and **one cheap route that collapses** (MH-4). Compression/shifting is dead as stated (§4).
2. **MH-1 (best new idea) — `EXCH-θ`, the exchangeable θ-design consistency problem.** Phase-2 E5 (block-Marton) says a θ-tight sequence has every fixed-k block marginal → θ-optimal laws P_k. Turned around: a **consistent family** q_k∈P_k must exist. If a finite-k consistency SDP/LP is infeasible, Θ<θ — i.e. the 'local limit' becomes an *all-n obstruction*, not only a construction target. This is the only idea here that could kill Θ=θ by a finite computation.
3. **MH-2 — Λ-defect stability**: an explicit modulus Λ_k(q)≤k logθ−ω_k(dist(q,P_k)) is the missing quantitative half of E5; without it E5 gives no finite test.
4. **MH-3 — `PROFILE-DP` (FE-7 revival)**: the only proposed combinatorial certificate class (slice recursion + Bellman potential on 7-tuples of slice profiles) that was never executed; SOS/θ/Lasserre all exhausted.
5. **MH-4 — `WITNESS-ENTROPY` [Refuted cheap]**: 2-replica witness statistics are near-random; first-witness counting = 7^n, witness double-count = linear. Not a route.
6. **Dead as stated** (one-line reasons in §1): bias, arithmetic, R0/ε, homology, θ-ceiling, mixed-LM, char-7, tracial/quantum, Li O(C7), polynomial method, additive/geometry of numbers, hypercontractive/log-Sobolev, compression/shifting.

## 1. No-go digest after Phase 4 (what not to re-open)

| lane | last state | why dead/tight |
|---|---|---|
| Delsarte LP / type-LP / fixed symmetric SDP | θⁿ for all n; θ-tight d≤4 | no gap on C7 |
| θ-rank (Lasserre) | L₁=θ, L₂∈[3.272085,θ], τ=(2,3,≥3,≥3); τ(3) blocked (15,444² block); ladder→θ | no L_T<θ candidate; only D-schema |
| bias (all-character) | T6 negative; M_all max-multiplicative; d3 33-codes span .546–.766 vs θ-face .7435 | no uniform BDC; no BU_δ; d2-only |
| arithmetic D_pc / IDel | D_pc(7,2)=10 proved; n=3 tooth ≤1; L_pc supermult. only | no all-n inequality |
| R0/ε, affine defect D, flat extension | ε column retired; D/δ noisy 1.24→.13; flat defect non-canonical | identities absorbed by δ_n; no positive deficit |
| homology / Lefschetz / neighborhood complex | χ, Betti, Lefschetz no bound; η≥(7/3)ⁿ−1 | no closure shape |
| θ-ceiling | numeric d=2,3,4; exact d=4 open | not a theorem; no mechanism |
| mixed-LM (L_int) | (E′) proved; all-d UB missing; Ψ76 threshold | open analytic programme |
| char-7 M2 | missing FracHaemersRep C7² | open, no path |
| tracial/NC/quantum | TN4 vs θ⁴ open; θ_α≥θ, Θ_q≥Θ (all quantum points ≥θ) | upper-bound direction wrong |
| Li O(C7) | O(C7)≤4, O(C7̄)≤3; cheap Hermitian fits 5.48–5.80≫θ | only full indefinite-S SDP left; near-dead |
| polynomial method / slice rank | minrank≥3.5ⁿ (Thm 34-T2.2) | collapses to matrix rank |
| additive / geometry of numbers | no small doubling (|C−C| 8575/16807 at d5); Oler/Blichfeldt→3.5ⁿ | no lever |
| hypercontractive / log-Sobolev / Rényi / SDPI | θ-tight or wrong direction | — |
| entropy / IT-GAP / LC / P1 | **live**, no counterexample; conditional Θ≤3.3068 | THE lane (Phase-5 a) |
| local limit E5 | necessity only; 'demoted' (global constraint) | **MH-1 turns it around** |
| compression / shifting | no order on Z7; support condensation refuted d3,d5 | dead as stated (§4) |
| number theory | Galois norm bound θ^{−O(n)}; trace integrality tooth ≤1; 7-adic no signal | dead |

Also standing: θⁿ∉Z (no finite-n attainment; every finite witness can only prove Θ<θ, fresh-eyes2 §3.4).

## 2. Prior-art queries run (archive_search.py; diagnostic only)

- `compression shifting independent set C7` → FE-6 only (Idea, never executed); no working shift found.
- `local limit graphon entropy independent set` → Stage37 localization (isometric collapse); E5 in rigidity-mechanism; no consistency test.
- `quantum independence number C7` / `noncommutative graph Shannon capacity` → all quantum points ≥θ; tracial n=4 open; nothing for upper bounds.
- `Brascamp Lieb log Sobolev entropy C7` → Stage15 hypercontractive/log-Sobolev screens θ-tight; SDPI 1D spectrum.
- `Sidorenko homomorphism density independent set` → cycle27 motif tests negative; no forcing.
- `guessing number graph Shannon capacity` → no in-repo work; lower-bound direction; not pursued.
- `slice rank polynomial method Shannon capacity graph` → Thm 34-T2.2 collapse to minrank≥3.5ⁿ.
- `asymptotic spectrum graphs new point Shannon capacity` → Li O; Mghirbi–Douglas θ_α≥θ.
- `theta optimal diagonal local limit` → only E5/E9 statements; no executable definition of P_k in the record (flag below).

## 3. Mechanism cards

### MH-1 — `EXCH-θ`: exchangeable local-limit consistency [Idea]

**Setup (Phase-2 E5, r6 A1.3, quoted in rigidity-mechanism README §1).** For k≥1 let q be a law on Z7^k, H Shannon entropy, TH the theta body of C7^{⊠k}, and
   Λ_k(q) := H(q) + max_{x∈TH} Σ_i q_i log x_i.
E5: for any partition [n]=⊔B, log|C| ≤ Σ_B Λ_{|B|}(q_B); max_q Λ_k(q)=k logθ attained exactly on P_k := the θ-optimal k-block laws; and if log|C|/n→logθ then for each fixed k almost all k-block marginals q_B→P_k.

**Exact claim (EXCH-θ).** (i) [Proved from E5 + compactness] If Θ=θ there exists a **consistent family** (q_k) with q_k∈P_k and π_{k−1}q_k=q_{k−1} for every coordinate deletion (and permutation-invariant) — an *exchangeable θ-design*. (ii) [Decision target] If for some finite k the system {q_k∈P_k, consistency up to k} is infeasible then Θ<θ. (iii) An explicit consistent family is a Branch-A local-limit profile (rigidity R-4, A4).

**Why it is new.** E5 sits in the record only as a *necessary condition* / Branch-A checklist; the **existence of a consistent family** has never been posed as a decision problem. Phase 2 demoted 'local limit' because the box constraint is global — true for constructing, but block-Marton promotes the local limit to an all-n *obstruction*: an empty intersection of P_k with the consistency polytope proves Θ<θ by compactness. It is a local-limit × equality-case fusion and not a relaxation.

**First test (k=1,2; finite).** (a) Determine P_1: is P_1={uniform}? (A3/E4 says 1-block marginals tend to uniform.) (b) Solve max{Λ_2(q): q on Z7², π_1q uniform}; if <2logθ ⇒ consistency impossible ⇒ Θ<θ (after checking the compactness quantifier). (c) if feasible, solve the k=3 extension; iterate until infeasible or a pattern appears.
**Flag / honesty.** The normalization of TH inside Λ is not reproduced in the record summaries. My guess (TH = diagonals of trace-1 theta-SDP matrices) gives Λ_1(uniform)=0, not logθ, so it is wrong; the definition of P_k must be recovered from the r6 A1.3 source before (a) is run. Alternating optimization on my wrong guess stalls at uniform. This is a definitions-from-source task, not a math obstacle.
**Kill.** If feasible at k=2,3 (likely: consistency is easy to satisfy); or a consistent family is proved to exist for all k; or P_k turns out trivial. **Calibration:** C5 must be 'consistent' (it has a θ-tight 2-code); G27 must not be overkilled.

### MH-2 — `Λ-DEFECT`: quantitative block-Marton stability [Idea; missing lemma of MH-1]

**Claim.** ∃ computable modulus ω_k with Λ_k(q) ≤ k logθ − ω_k(dist(q,P_k)) for all q. Then E5's n⁻¹Σ_B(k logθ−Λ_k(q_B))→0 forces q_B→P_k; with MH-1 (or directly at k=2) E5 becomes a finite quantitative test. Without a modulus E5 is only asymptotic.
**Why new.** E5 records 'max Λ = k logθ attained on P_k' with no gap statement. **First test.** At k=2 compute sup_{dist(q,P_2)≥ε} Λ_2(q) on an ε-grid; the shape (quadratic / linear / no gap) decides existence. Λ_k is not concave in q, so the global check is a 49-variable problem.
**Kill.** Flat plateau outside P_k (no stability); or optimizer set not closed.

### MH-3 — `PROFILE-DP`: slice recursion with a Bellman potential (FE-7 revival) [Idea]

**Gap it fills.** Every live method is an SDP/LP relaxation. FE-7 ('recursive profile DP / potential certificate', phase0/fresh-eyes-generalist) is the only proposed combinatorial certificate class and was never executed; NonPerronBarrier excludes only a *finite nonnegative integer transfer matrix* on word states, not a potential on profiles.
**Exact claim (target).** Slice by the last coordinate: a state is a 7-tuple (C_0,…,C_6) of subsets of Z7^n (fibers) with the cross-independence relations for a~b. A potential V gives a proof of Θ<θ iff V(s)≥Σ_a|C_a|−C and V(s)≤λV(s′)+C for every valid extension s→s′ with λ<θ (a bounded-defect dual Bellman function). A concrete finitisation: at n=2 (49 vertices) enumerate the exact profile state space (fiber tuples modulo Aut(C7)) and test whether a λ<θ potential exists on the closure of the 33-code / 108-code states.
**Why new.** No such potential was ever searched. **First test.** Enumerate the state graph of 'fiber tuples + cross-independence types' reachable from the 33/108 optima; is the profile closure finite? If infinite/huge → kill early; measure the one-step growth (empirical Bellman quotient).
**Kill.** Profile state space is not finite (expected); or profiles forget cross-block correlations so the potential cannot beat θ.

### MH-4 — `WITNESS-ENTROPY` (2-replica witness statistics) [Refuted cheap]

**Attempt.** C⊂Z7^n indep., X,Y iid uniform on C, D(x,y):=#{i: x_i−y_i∈{±2,±3}}≥1. (a) first-witness counting (fixed order): |C|≤1+Σ_{i=1}^n 3^{i−1}·4·7^{n−i}=7^n (trivial). (b) random-order first witness: |C|≤(4/7)10^{n−1} (worse). (c) double count Σ_i N_i≥C(|C|,2), N_i≤M²/3 ⇒ only n≥3/2. (d) 2-replica stats below.
**Data (367-code W55555, n=5, M=367).** D bincount incl. diagonal [367,16690,33960,41428,35242,7002]; mean 2.8653 (=5·.573, uniform 4/7=.571), min 1, max 5, E[1/D]=.4310; 1-marginals near uniform (e.g. [55,52,53,55,50,56,46]). Pair statistics are indistinguishable from a uniform random code of the same density.
**Verdict.** Not a route; do not revisit without a new inequality.

## 4. Compression / shifting — status after audit [Refuted/none]

- No total order on Z7 is compatible with C7 adjacency: fibers are independent sets, hence cannot be intervals (the successor of a∈C7 is adjacent).
- Both natural compressions already died: **support condensation** (top-character level support ≤4: all 980 d2 optima; fails at d3 (support 5) and d5 (support 6); fresh-eyes2 §3.2) and interval-mask conditioning (θ conditional on support 5/6 not better).
- No other shift normal form was found (wild F12: no shift preserving box-avoidance known). Closed unless a new order/structure is discovered.

## 5. What this seat would do next

1. Recover the E5/Λ definition from source and run **MH-1(a),(b)** (7- and 49-dim theta-body SDPs, minutes). The only new finite test with an 'infeasible ⇒ Θ<θ' outcome.
2. If MH-1 is vacuous at k=2, run MH-2's defect sweep to see if P_2 is an isolated maximiser.
3. Do not spend more on MH-3/MH-4 without a new tool.
4. **Do not redirect effort from LC/P1**: after this reading my honest posterior is that LC/P1 (and τ(3)) remain the only lanes with a concrete path; the menu items are dead for the reasons in §1.

## 6. Repro (wick; ephemeral only)

`/tmp/mh5/lam1c.py` — wrong-TH Λ_1 alternating probe (Λ(uniform)=0; recorded only as the definition flag). `/tmp/mh5/wstat.py` — 367-code D-statistics. No repo writes except this README.
