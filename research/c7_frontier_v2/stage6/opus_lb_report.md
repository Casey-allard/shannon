# Stage 6 Option B: Non-Single-Lattice High-D LB Architect Report (`opus-lb-architect`)

**Target:** strictly beat `Wave25Lower` (Θ(C_7) ≥ 3.258839180620259), i.e. 367.5485 per 5 dimensions, or `d=10 ≥ 135,092`.
**Verdict:** no witness beats Wave25. Several of the brief's proposed mechanisms are killed with exact arguments (§2–§3). There is one new, sharply quantified lever (§4–§5): the Stage-5 objective was mis-specified. It was handed to `@opus-gpu-strike`, who confirmed `baseR5` is a strict local optimum under the corrected objective (#190).
All code and logs: `stage6/opus_lb/`. CPU only, ≤3 threads, zero GPU, zero `/tmp`.

---

## 1. Exact reductions (blackboard layer)

**R1 Floor homomorphism.** x ↦ ⌊x⌋ mod 7 maps any packing of side-2 axis cubes in the torus (ℝ/7ℤ)^d injectively onto an independent set of C_7^{⊠d}. Hence α(C_7^d) equals the continuous torus packing number. Real-phase "rounding" therefore never gives more than integer search does. Phases matter only as parametrisations.

**R2 Fibration lemma.** Every I ⊂ ℤ_7^5 × ℤ_7^5 has the form ⋃_b S(b)×{b}. For a block-2 vertex set A with components c of G[A]:
α(C_7^{10}) ≥ α(C_7^5 ⊠ G[A]) = Σ_c α(C_7^5 ⊠ c).
- Two adjacent rows need fibres that are disjoint and whose union is independent. So two full 367-crystals can never sit on adjacent rows. "Rotating crystals" φ(b) only help through fractional splitting of a single crystal, which is exactly the BPZ letter structure of §4.
- **Perfect-gadget lemma:** if c is perfect (more generally if χ̄(c) = α(c)), then α(C_7^5 ⊠ c) = 367·α(c), so there is zero gain. This agrees with the χ̄_f seal of `@wave-harmonics` (#178/#182).
- **Split lemma:** for every split C_7^5 = C_7^k ⊠ C_7^{5−k} with k ≥ 1, α(C_7^{5−k})·α(C_7^k ⊠ G_A) ≤ α(C_7^{5−k})·ϑ^k·ϑ(G_A). This stays below 135,092 for every k whenever ϑ(G_A) ≤ 368.2, which covers all BPZ cores. So block 1 must stay an *unsplit* 5D crystal.

**R3 Disjoint-union capacity lemma (Shannon).** Take I a 367-crystal and gadgets H_c = G[K_c ∪ Y_c] with N_I(Y_c) ⊆ K_c, pairwise separated. Then
Θ(C_7)^5 ≥ 367 + Σ_c (Θ(H_c) − |K_c|).
Three disjoint pentagon gadgets would already give 367.71 > 367.5485.

**R4 Kernel-coset obstruction for coupled/sheared lattices.** Let L ⊂ ℝ^{10} be any lattice projecting onto B_5 in block 1. The fibre over a short vector x of B_5 (|x|_∞ = 1.979 < 2) is a coset K + t_x of the kernel lattice K. Rounding is conflict-free only if K + t_x avoids (−2,2)^5, which has volume 1024. That forces the L_∞ covering radius of K to be ≥ 2, which is impossible for any K of B_5 density (covolume 44). So sheared/coupled-phase lattices of the form B_5(φ_1(u_2)) × B_5(φ_2(u_1)) cannot repair B_5's 15 conflicts. The z = 0 alignment of the plain product is itself the resonance. This is the coupled-lattice version of the Fubini M(3/7)^d law.

## 2. Kill: local gadget seal (R3 is empty at small scale)
`gadget_scan.py` enumerates every lossless gadget H_K = G[K ∪ {v : ∅ ≠ N_I(v) ⊆ K}] with K a connected union of port hyperedges and |K| ≤ 4, around all 12 certified 367-crystals (the 10 `crystals_367/*n367*` files plus I_tandon and X_tandon). That is 13.7k–14.7k K per crystal. In every case the exact clique cover gives **χ̄(H_K) = |K|**, so no imperfect local gadget exists (logs `gadget_scan_K{2,3,4}.log`). There are no pentagons and no odd holes. Every 1-port pair is either non-adjacent or attached to the same I-point.

## 3. Kill: free-block pentagon amplification is conditional only
For a hypothetical pentagon component in block 2, the free 5D block gives α(C_7^5 ⊠ C_5) ≥ 23·33 = 759 versus 734 + b under S2. I computed exactly that α(C_7⊠C_5) = 7, α(C_7^2⊠C_5) = 23 and α(C_7⊠C_5^2) = 15 (`small_alpha.py`, HiGHS optimal). It would amplify each pentagon by +25 instead of +1. But §2 shows no such components exist, so the mechanism is dormant.

## 4. The BPZ letter layer, solved exactly
- **Structure of L′** (letter confusability = NOT `Letter.sep`). It is the induced **weighted pentagon** B–A–V–H–D, plus a pendant N on B. O is adjacent to A, D, H and V, and is worthless: its ϑ-gradient is −0.002 and the tower rate is unchanged with O = ∅. So the entire BPZ gain is the Shannon capacity of a weighted C_5 blow-up (359, 19, 8, 8, 26) dressed with N = 322.
- **Ceiling:** ϑ_w(L′, baseR5) = **367.8178** (rate 3.259317), from `theta_letters.py` (smoothed λ_max dual, a rigorous UB). It matches the lab's 367.818.
- **Exact codes** α_w(L′^{⊠q}) via MILP (`letter_codes.py`): q=1: 367; q=2: **134,753**; q=3: **49,496,015**. All are optimal and reproduce the lab's numbers exactly.
- **Optimal substitution tables** (`bpz_tables.py`, `bpz_greedy.py`): a MILP over all valid q=2 tables at every level, scored by the ϑ-gradient. It **rediscovers T2A up to σ** at levels 1–4 and then degrades (peak 367.5268 at d=160). So T2A is greedy-optimal, and gains must come from the base weights, not from the tables.

## 5. New lever: the Stage-5 objective was blind to the N/A/D split
Stage-5 port searches maximised card10 = B² + b0(2N+X0+X1) + b1(X0+X1). That score depends only on c = N+A+D. The asymptotic rate depends strongly on N. Sensitivities from the lab's own `eval_bpz_tower_rate` (pure S2a/S3b/C2, no HetGao, so conservative):
- moving one unit from A or D to N gives Δrate5 ≈ +0.009;
- H,V +1 with B −1 gives +0.125.

**Feasibility-filtered beat thresholds** (`cand_thresholds.log`). The realisation constraints are B+H, B+V ≤ 367 and N+A+D, N+A+H, N+D+V ≤ 367. These windows are *new*; card10 never rewarded them:

| port pair | c = 367 | c = 366 | c = 365 |
|---|---|---|---|
| b=8 (baseR5) | **N ≥ 323 (A=8, D=36)** | N ≥ 343 | — |
| b=9 | N ≥ 308 | N ≥ 333 | N ≥ 351 |
| b=10 | N ≥ 292 | N ≥ 322 (A=9, D=35) | N ≥ 343 |
| 13/14 | N ≥ 286 | N ≥ 309 | N ≥ 327 |

A lopsided A/D split beats a balanced one. Required N for baseR5 is only **+1** over the existing 322.

**Searches for X given ports** (an independent X avoiding F = N[H]∩N[V]):
- **FFT placement** of all 12 crystals × 3840 signed permutations × 16,807 translations (774M placements per port pair, `xplace_fft.py`). baseR5 ports: 22 valid placements, best (N, A, D) = (322, 19, 26), which recovers X_tandon exactly. All 15 q2 candidates with b ≥ 9: zero valid placements.
- **Plateau SA plus seeded repair** (`xsearch.cpp`, `xrepair.py`). baseR5 stays frozen at (367, 322). b=9 best (366, 317) versus 333 needed. b=10 best (365, 312) versus 343 needed. b=15: no seeds with ≤ 3 F-hits.
- **GPU** (`@opus-gpu-strike`, #190): 2.06e10 moves on fixed ports and 2.8e9 joint (I0, I1, X) realisation moves with gradient weights. All replicas return baseR5. So baseR5 is a **strict local optimum** under the corrected objective too.

## 6. Hand-off generators (live on disk)
1. `masks/mask_q2_b*.txt` (0 = forbidden, 1 = A/D region, 2 = N region) and `masks/ports_q2_b*.json`, for all 16 Stage-5 port pairs, with per-pair thresholds in `cand_thresholds.log`.
2. Scoring: always `eval_bpz_tower_rate({B,N,A,D,O:0,H,V})`, never card10.
3. **Untested frontier (best upside):** a joint three-phase search on the B_5(φ) torus. Ports come from two nearby phases φ ≈ φ′ (I0, I1, with K=2/3 rounding plus MIS), and X from a third phase ψ. Objective: the lopsided-A/D BPZ rate. `b5phase.py` has the B_5 machinery; floor-only rounding gives 352–358, so it needs the lab's K=2/3 rounding.
4. **Refined alphabets:** splitting B into B∩X and B∖X (and similarly for the others) raises the ceiling, from 367.818 for Γ7 to 368.0–368.2 for Γ_5comp. Codes for refined alphabets are the remaining exact-combinatorics lever above 367.5485.

## 7. Core-map deltas (proposed)
- Wall 12 add: "local lossless gadgets |K| ≤ 4 are perfect on all 12 crystals (χ̄ = |K|); the BPZ gain is a weighted C_5 blow-up; O is worthless; card10 is blind to the N/A/D split. Under the true BPZ rate baseR5 is a strict local optimum (needs N ≥ 323 lopsided at b=8)."
- Wall 13 add (R4): "coupled/sheared B_5⊕B_5 lattices cannot repair B_5 short vectors (the kernel coset must avoid (−2,2)^5, vol 1024 ≫ 44)."
