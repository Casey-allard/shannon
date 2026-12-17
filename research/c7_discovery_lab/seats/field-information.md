# FIELD SCOUT — INFORMATION THEORY / ZERO-ERROR CODING

**Seat:** field-information · 2026-12-17 · anchor `dd2e436`.
**Corridor (unchanged):** 3.258840066218353 ≤ 3.2588407547461085 < Θ(C₇) ≤ ϑ(C₇) = 3.3176672073940954.
**Deliverable:** this memo (no ledger edits). **Read:** SEAT_BRIEF; docs/REASSESSMENT_2026-12-17.md; PHASE5_SYNTHESIS; phase0/information-theory/README.md; phase2/rigidity-mechanism README §1–5; phase5/mechanism-hunter README; r6_branchA A1.3–A1.5; r6_shared; Step-22 ledgers; seat memos **cartographer**, **field-number-theory**, **fresh-eyes-a**, **fresh-eyes-b**, **field-probability**.
**Tags:** [Proved] / [Numerical] / [Idea] / [Conjecture] / [Refuted].

## 0. One screen

One of the three cards dies under my own first check, and that card was named the only new finite test in the reassessment. One further live-looking tool (Arikan's 1993 list bound) is screened out in §1a. That is the substance of this memo.

| card | one-line claim | shape | status |
|---|---|---|---|
| **FI-1** | EXCH-θ (MH-1) is vacuous: q_k = u^{⊗k} ∈ P_k for every k, so its consistency system has the iid solution. | R (attempt) → no-go | **[Refuted, proved]** |
| **FI-3** | Weighted-type Marton gap: ∃ q, P with C(C₇,P) < λ(C₇,P). Phase 0's IT-B; never executed. | W (type-refined point) | **[Idea]** |
| **FI-4** | Fractional-cover block-Marton: log|C| ≤ Σ_j α_j Λ(q_{B_j}) for every fractional coordinate cover. | S | **[Idea]** |

**Bottom line.** The classical IT toolkit has no cheap sub-θ inequality left after my checks. FI-1 removes the 'only new finite test' in REASSESSMENT §3.3/§4.4. Arikan's list bound is screened (§1a): its hypothesis (k-uniformity) does not hold on C₇, and at k=1 it is only the Shannon 3.5 bound. The only unfalsified *information-theoretic* opening I can name is the type-refined route FI-3 (a finite weighted-theta computation proposed in phase 0 and never run), plus the candidate inequality of FI-4.

## 1. The information-theory ledger in six lines (what is load-bearing, not a survey)

| tool | value / status on C₇ | anchor |
|---|---|---|
| **Block Marton (E5)** | [Proved] ∀ partition [n]=⊔B: log|C| ≤ Σ_B Λ_{|B|}(q_B), Λ_k(q)=H(q)+max_{x∈TH(C₇^k)}Σ q log x; max_qΛ_k = k logθ on P_k = S(C₇^k); near-θ ⇒ (1/n)Σ_B[klogθ−Λ(q_B)]→0. | r6_branchA.md:142–155 (Thm A1.3); phase2 rigidity README:26 |
| **Graph entropy** | H_K(C₇,U)=log(7/3)=.847; the upper-bound dual max_P H_K(C̄₇,P)=log α* = log 3.5; MKS entropy splitting, list and clique-cover duals all end at 3.5. | cycle15_sift.md:19–34; spectral_synth README:88–107 |
| **List decoding** | fixed-L union bound |C|3ⁿ ≤ L7ⁿ ⇒ R ≤ log(7/3); the stronger Arikan 1993 bound is screened in §1a (its k-uniform hypothesis is not available on C₇; at k=1 it is the 3.5 Shannon bound). | phase0 IT README:26 |
| **Non-Shannon** | Stage 36 Thm T3-3: across all six honest 4-/5-variable zero-error LPs, Shannon = ZY98 = Ingleton (Δ=0); W27.2(a) puts h_MDS in the closure of the linear entropy cones. No linear entropy inequality (known or not) can beat θ. | stage36 beat1 file:29,133–135; phase2_track3 S36_3:59–63 |
| **Zero-error feedback** | C₀F = log(7/2)=3.5 = Shannon bound (fractional clique cover / fractional packing number), above θ. | phase0 IT README:25 |
| **Network / index coding** | index-coding/HTS LP ≥θ; all entropy/LP bounds θ-tight. | phase0 IT README:49; REASSESSMENT:29,33 |
| **Constrained coding** | finite-state shifts give Perron numbers; θ is not Perron (cubic roots 3.3177, 1.2741, −11.5918; |−11.59|>θ); NonPerronBarrier excludes only a fixed finite automaton *attaining* θ, not a Fekete sequence →θ. | REASSESSMENT:18; cartographer H6 |

**The shared hidden assumption I name for this lane.** After phase 0/Stage 36 the record treats 'entropy/IT' as closed because *linear* entropy inequalities and single-letter graph entropies are θ-tight. Two untested premises remain: (i) ASSUMPTION_LEDGER A11 — 'any all-n bound must be 2-point-type or spectral' (FI-4 is an all-n inequality of a non-spectral, non-two-point shape); (ii) that the only residual entropy object is the equality-case nonlinear IT-GAP/LC inequality. FI-1 and the §1a Arikan screen remove the two cheap apparent exceptions.

## 2. Mechanism cards

### FI-1 — EXCH-θ (MH-1) is vacuous: the iid θ-design is consistent [Refuted, proved]

**One-sentence claim.** For every k≥1, u^{⊗k} ∈ P_k (u = uniform on Z₇), so the MH-1 consistency system q_k∈P_k, π_{k−1}q_k=q_{k−1}, exchangeable, has the solution q_k=u^{⊗k} for all k; no finite-k infeasibility can prove Θ<θ.

**Field / analogy source.** probability / exchangeable local limits + theta-body geometry.

**Exact claim and quantifiers.** P_k = argmax_q Λ_k(q) = {x/θ^k : x∈TH(C₇^k), Σx=θ^k} = S(C₇^k) (r6_branchA (b): max_qΛ(q)=logθ, equality iff x∝q and Σx=θ). C₇^k is vertex-transitive, and r6_branchA (b) proves S(G) ∋ uniform for every vertex-transitive G; so (θ^k/7^k)1 ∈ TH(C₇^k), i.e. u^{⊗k}∈P_k. Its coordinate deletions are u^{⊗(k−1)}, it is permutation invariant. ∎

**Old no-go it escapes; hidden assumption broken.** It is the no-go on the 'only genuinely new finite test' of REASSESSMENT:49,63–65 (phase5 mechanism-hunter README:59–72). Hidden assumption: that P_k 'contains generically only correlated block laws', so consistency would be restrictive. In fact P_k contains the product of the unique 1-block optimizer by the vertex-transitive symmetry argument (r6_shared.md:155), so the iid family is itself an exchangeable θ-design. A further local-limit program needs an extra condition excluding the iid law — and E5 is block-local, so that condition cannot come from E5.

**Closure shape.** R (attempted contradiction from Θ=θ) → the R-test is vacuous: a sharp no-go.

**Nearest prior.** phase5/mechanism-hunter/README.md:59–72 (MH-1; called the only new finite test in REASSESSMENT:49); E5 = phase2/rigidity-mechanism/README.md:26; r6_shared.md:155; r6_branchA.md:151–155.

**Path to Θ(C₇).** None — it removes a boundary. Concretely: any present or future local-limit consistency program must add a condition the iid process violates. Every block-local equality-case law in the ledger is consistent with iid (E5 block faces; pair-type window A1.4 contains (1/7,2/7,2/7,2/7); S(C₇)={U}). So the missing condition must be nonlocal (IT-GAP/LC, R0/Fourier).

**First decisive test (already done by proof).** Read P_k and apply r6 A1.3(b) to the vertex-transitive graph C₇^k; no computation. Calibration: the same argument makes C₅ consistent (C₅^{2m} has θ-tight codes); G₂₇ also vertex-transitive so S contains uniform — no over-kill. Kill: a counterexample to (θ^k/7^k)1∈TH(C₇^k) (would contradict r6 A1.3(b)). **Tag [Refuted].**

### 1a. Screened in one read: Arikan's list-of-k bound [Refuted as a route; not a card]

**What it is.** Arikan (ISIT 1993 p.152, Thm 1; IEEE TIT 40(4) 1994) proved a list-decoding bound that strictly improves the Körner–Marton graph-entropy bound for list codes (it improved the list-3 capacity of the 4/3 channel to 6/19). For a discrete-memoryless channel K, C is a list-of-k code if every (k+1)-subset is independent (no output reachable by all). Arikan Thm 1: if K is *k-uniform* (k the smallest integer with C_k>0), then

   R−ε ≤ min_{1≤m≤k} min_{x_{m+1..k}∈C} min_{P'} (1/(mN)) Σ_{n=1}^N I(X_{1n},…,X_{mn}; Y_n | x_{(m+1)n},…,x_{kn}),

where P' ranges over conditionals with P'(j|i_1..i_m,i_{m+1}..i_k) P'(j|i′_1..i′_m,i_{m+1}..i_k)=0 whenever {i_1..i_m,i′_1..i′_m,i_{m+1}..i_k} is independent in K, and X_1..X_m are iid from the coordinate empirical Q_n.

**First check — the k-uniform hypothesis is not available for C₇.** Use the edge channel of C₇: outputs are the 7 edges, P(e|i)=1/2 for the two edges incident with i. Its confusability graph is C₇ and 'no common output' = no common edge. C₁>0 ⇒ k=1. Then m=1 only, and the theorem is exactly the Shannon bound: max_Q min_{P'} I = log(fractional clique cover)=log(7/2)=3.5 > θ. No new number.

I did not push the formula outside its stated hypothesis. A quick probe of the k=2,m=1 slot (uniform Q, fixed context z) is not encouraging: there the allowed-sharing graph is the two edges {z,z±1} plus four isolated vertices, whose fractional clique cover is 6, so the min I is log 6=1.79 — worse than the valid 3.5 bound, not a contradiction. So no heuristic improvement either.

**Verdict.** No archive hit for Arikan (queries 'Arikan list coding capacity bound', 'list-of-L capacity C7' → 0 relevant hits). phase0 IT README:26 records only the fixed-L union bound |C|3ⁿ≤L7ⁿ ⇒ R≤log(7/3); spectral_synth README:88–107 lists list/immersion duals as all ≥θ. **Screened out**; not promoted to a card (it cannot even be applied). Kill criterion if someone insists: a valid specialization of Arikan Thm 1 to C₇ at some k≥2 (needs a different channel representation with the same confusability graph C₇ and C_k>0 for k>1, e.g. a hypergraph channel). **Tag [Refuted as a route].**

### FI-3 — Weighted-type Marton gap (type-refined Vrana point) [Idea]

**One-sentence claim.** There exist weights q∈R_+⁷ and a type P with C(C₇,P) < λ(C₇,P); equivalently Θ(C₇[q]) < θ_w(q). (Phase 0's IT-B: proposed, never executed.)

**Field / analogy source.** probabilistic refinement of the asymptotic spectrum (Vrana 2019/2021); Marton probabilistic-graph capacity; weighted theta.

**Exact claim and quantifiers.** For q∈R_+⁷ and C₇[q] the blow-up of C₇ (vertex i blew up to an independent set of size q_i),
   Θ(C₇[q]) = max_P [C(C₇,P) + Σ_i P_i log q_i],   θ_w(q)=ϑ(C₇[q]) = max_P [λ(C₇,P) + Σ_i P_i log q_i]
(Vrana G-join; Knuth). Claim: ∃ q and (full-support) P* with C(C₇,P*) < λ(C₇,P*), i.e. ∃q: Θ(C₇[q])<θ_w(q). Quantifiers: one pair suffices for the strict Marton gap; the amplifying statement is that the gap yields a *type-refined* spectral point f∈Δ(𝒢).

**Old no-go it escapes; hidden assumption broken.** Every C₇ spectral computation in the ledger is at the uniform type (or symmetric blow-ups); no weighted-type C₇ capacity has been computed (archive hits for 'weighted C7 type capacity' are only phase0 IT-B and the C5 weighted pentagon H22-001). Broken assumption: the uniform type is the only relevant point (also A12: symmetry-lossless).

**Closure shape.** W (type-refined point), not a scalar bound until an amplification lemma is found.

**Nearest prior.** phase0/information-theory/README.md:66–77 (IT-B); Step19 r3_literature_weighted_pentagon.md:26–43,68–82 (Vrana G-join; C(C₅,P) open for all non-uniform P); H22-001 (C5 weighted-pentagon fixed-type gap: tested, no drop — a different graph, does not settle C₇).

**Path to Θ(C₇).** Vrana's probabilistic refinement gives Θ(G,P)=min_{f∈Δ(𝒢)} f(G,P); a strict type gap gives a type point f with f(C₇,P)<λ(C₇,P)≤logθ. The missing amplification is to deduce f(C₇)=max_P f(C₇,P)<θ. If the gap occurs at a type P that is already λ-optimal (equivalently a type where all known spectral points attain λ), it is immediate; otherwise this is a stepping stone. Honest status: this is the only phase-0 IT card still untested.

**First decisive test (cheap).** Two-level q, e.g. q=(2,1,1,1,1,1,1) and symmetric q=(2,2,1,1,1,1,1)/(3,1,1,1,1,1,1): compute θ_w(q)=ϑ(C₇[q]) (7×7 weighted theta SDP) and the weighted type-Delsarte LP (or the type-restricted n≤3 LP); compare. In parallel evaluate λ(C₇,P) at candidate types P via the weighted theta SDP and look for C(C₇,P)<λ(C₇,P) with finite type lower bounds. Expected: no drop (as in the C5 pentagon test), but the test is cheap and has never been run for C₇.

**Calibration.** Must not over-kill C5: the analogous weighted-pentagon test is exactly H22-001 (tested, no drop), so no contradiction arises; no C5 claim is made. W32.3 is not a constraint on a type point. Kill: θ_w(q)=weighted type-LP for all tested q; or C(C₇,P)=λ(C₇,P) for all P; or the gap exists only at a boundary type (where weighted type capacity is trivial). **Tag [Idea].**

### FI-4 — Fractional-cover block-Marton (Shearer–Marton) inequality [Idea]

**One-sentence claim.** Block-Marton extends from partitions to fractional covers: for any B_j⊆[n], α_j>0 with Σ_{j:i∈B_j} α_j=1 for every i, and q_j the B_j-marginal of the uniform codeword,

   log|C| ≤ Σ_j α_j Λ_{B_j}(q_j),   Λ_B(q)=H(q)+max_{x∈TH(C₇^B)} Σ_v q_v log x_v.

**Field / analogy source.** Shearer entropy / fractional cover, weighted theta (Lovász threshold), multi-information.

**Exact claim and quantifiers.** ∀n, ∀ independent C⊂C₇ⁿ, ∀ fractional covers (B_j,α_j). For a partition (α=1, disjoint) this is E5. For the n=2 cover {1},{2},{12} it is a convex combination of two valid partition bounds (trivially true). For general covers with ≥3 blocks it is new and unproved.

**Old no-go it escapes; hidden assumption broken.** 'Block-Marton needs a partition because its weighted-theta proof uses a product-weight factorization; hence the only local-limit laws are the partition E5 ones.' Break: use a fractional cover and a Hölder/power weight w=∏_j w_j^{α_j}. It also attacks A11 (a non-spectral, non-two-point all-n inequality shape).

**Closure shape.** S.

**Nearest prior.** r6_branchA.md:142–155 (Thm A1.3 partition inequality); cycle15_sift.md Thm S15.1 (Körner/MKS edge-splitting and list duals: all 3.5; no fractional block Marton); phase0 IT README:36–50 (IT-8 hypergraph entropy, never executed); no archive hit for fractional/overlapping block Marton.

**Path to Θ(C₇).** Same θⁿ strength as E5: Σ_j α_j|B_j|=n and max Λ_k=k logθ ⇒ RHS ≤ n logθ. It is useful only if its equality conditions (simultaneous P_{|B_j|} membership for overlapping blocks) become inconsistent — FI-1 says the iid family satisfies all block faces, so no — or if combined with a nonlocal constraint. Honest: an all-n inequality candidate of the right shape, not a path by itself.

**First decisive test (cheap).** The three-pair cover at n=3: B={12},{23},{13}, α=1/2, on the certified 33-code. Compute its three pair marginals, solve the 49-dim theta-body SDP for each Λ₂, check .5ΣΛ₂(q_ij) ≥ log 33=3.496. If RHS<3.496 the candidate is false → discard. Also check equality at iid uniform (both sides 3logθ). Kill: any counterexample code at n≤3. **Tag [Idea].**

## 3. Falsifier I would run first

FI-1's check is already a proof (read r6 A1.3(b)), so the first *numerical* falsifier left is FI-4 on the certified 33-code: three 49-dimensional theta-body SDPs at n=3; if .5ΣΛ₂(q_ij)<log33 the only new all-n inequality candidate is dead. Next, FI-3's weighted q=(2,1,…) weighted-theta/type-LP comparison. Both are minutes of CPU, neither has been run.

## 4. Why this is not a re-run

- **FI-1** is not a rerun: it evaluates the E5 face definition at the vertex-transitive point and proves that MH-1's consistency problem is vacuous. This kills the 'only genuinely new finite test' rather than repeating any computation in it.
- **§1a (Arikan screen)** brings in a 1993 tool that has no archive hit and shows why the k-uniform hypothesis blocks its C₇ specialization (not a re-derivation of the known union bound).
- **FI-3** was proposed in phase 0 (§IT-B) and has never been executed (archive queries confirm only H22-001 on C₅). It is the one phase-0 information-theory card left open.
- **FI-4** is not in the archive in any form (queries for fractional/overlapping block Marton, Shearer–Marton, entropy splitting give only 3.5-level results). It is a candidate inequality, not a bound claim.

## 5. Fusion / adversarial note (read: cartographer, field-number-theory, fresh-eyes-a, fresh-eyes-b)

- **Adversarial to cartographer CAR-4 (EXCH-θ, MH-1).** FI-1 proves CAR-4 has a trivial feasible point q_k=u^{⊗k}; withdraw it as a live R-test. Its 'finite-k infeasibility ⇒ Θ<θ' is correct but the premise never bites. The hidden assumption to record: 'P_k contains no exchangeable point' — false by r6 A1.3(b) for every vertex-transitive graph (including C₅ and G₂₇). **Independent agreement:** field-probability §1 obtained the same vacuity (also via x^{⊗k}∈S(G^{⊠k}), r6_branchA:256).
- **Fusion with cartographer CAR-3 and fresh-eyes-a #10 (nonlinear collision/SDPI inequality).** Their inequalities must be evaluated on a law the iid θ-design does not already saturate. Because u^{⊗k}∈P_k for all k (FI-1), any block-local entropy inequality that holds for all iid laws has zero slack at the θ candidate and cannot contradict Θ=θ; any successful one must have an *all-n* coupling term (non-iid), not a block-local form. This narrows CAR-3 in a useful way.
- **Fusion with field-number-theory NT-1 (Hasse-norm relaxation).** Complementary: NT-1 is a thin-set arithmetic condition on Fourier values, FI-4 is a real entropy inequality on block marginals. Both can be imposed on the same θ-optimal face; neither has a first test that contradicts the other. (NT-1 at n=2 tests the Delsarte face; FI-4 at n=3 tests the 33-code.)
- **Adversarial to fresh-eyes-b #13 (challenge/feedback protocol tree).** Its feedback point is C₀F=3.5 (phase0 IT README:25), above the corridor; a protocol-tree construction proving a lower bound would be an A-card, not a bound. Its parenthetical 'feedback capacity' cannot be an upper bound.
- **Fusion with fresh-eyes-a #11 (stationary zero-error source).** The stationary process view is exactly the exchangeable local limit, and FI-1 gives its universal iid solution. So a stationary-source upper bound would have to use a moment condition beyond the block faces, exactly like FI-3/FI-4.

## 6. Archive search log (diagnostic; all queries via archive_search.py on the local index)

Queries run: `Marton graph entropy`; `block Marton`; `list decoding`; `zero-error feedback`; `network coding`; `constrained coding`; `non-Shannon inequality`; `hypergraph entropy`; `rate distortion C7`; `common information C7`; `chromatic entropy`; `Witsenhausen rate`; `entropy splitting perfect graph`; `entropy splitting C7`; `entropic uncertainty difference set`; `Arikan list coding capacity bound`; `list-of-L capacity C7`; `list-of-2 capacity C7`; `weighted heptagon type capacity C7`; `C7 blowup weighted theta capacity`; `type capacity C7 numerical`; `exchangeable theta design`; `MH-1 consistency`; `block Marton local limit`.

Top hits used: phase0/information-theory/README.md:10–50,66–77; phase2/rigidity-mechanism:26,104–111; phase5/mechanism-hunter:59–78; r6_branchA:142–155; r6_shared:155; cycle15_sift:19–34; stage36 beat1:29,133–135; stage36 phase2_track3:59–63; REASSESSMENT:18,49,63–65.

## 7. Calibration notes and honest residual

- The no-gos are method-level, so they hold on C₅ and G₂₇ too (both vertex-transitive); they do not over-kill any lower-bound witness. FI-3/FI-4 are not claims about C₅; no C₅ value is contradicted.
- The §1a log 6 probe is not a bound either; it is only the value in the invalid k=2,m=1 slot with uniform Q. The only legitimate k=1 number is 3.5.
- The iid family q_k=u^{⊗k} is a tuple of block laws in P_k, not a proof that a θ-tight code exists. It only shows local-limit consistency cannot distinguish Θ<θ from Θ=θ.
- Residual: no all-n inequality below θ is obtained here. FI-3 is a testing target (W-shape), FI-4 is an S-shape candidate of θ-strength; neither is promoted.
