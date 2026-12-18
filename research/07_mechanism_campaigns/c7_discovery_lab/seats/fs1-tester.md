# FS-1 tester — Probe CS-4 Part C recovered; all single-C7 lifts fail; degree ≤6 open

**Seat:** fs1-tester · 2026-12-17 · corridor unchanged: 3.2588407547461085 < Θ(C7) ≤ θ = 3.3176672073940954.

**Verdict.** [Refuted at first test, degree-2 record] The recorded “Probe CS-4 Part C” scalar cohomomorphisms are exact and valid but weak: their positive solution sets are [3,∞) and [2.5615528,∞), both containing the whole corridor. An exhaustive sweep of all 5712 induced C7's in C7² confirms 3.000 is the largest root of this single-C7 family. No degree 3–6 cohomomorphism record exists in the archive; the first natural k=3 lift gives root 3.09198. Any degree≤6 isolator must have q−p divisible by mθ(x)=x³+7x²−49x+49; the degree-3 candidate mθ≥0 is exactly equivalent to Θ=θ. No bound moved.

## 1. Exact record recovered

Source: `research/05_exact_theta_stages/stage37_first_principles_reset/reverse_engineering/probe_cs4_triangular_and_catalytic.py:177–235` (`test_catalytic_cohomomorphisms`), output `probe_cs4_triangular_and_catalytic_out.json` key `part_C_catalytic_c7`, and `01_FIRST_PRINCIPLES_REVERSE_ENGINEERING.md:234–237`. No reconstruction was needed.

| H label | H ⊂ Z7² | rem = C7² \ N[H] | α(rem) | recorded scalar relation | positive root |
|---|---|---:|---:|---|---:|
| axis_C7 | {(t,0)} | 28 | 6 | x² ≥ x+6 | 3.000 |
| diag_C7 | {(t,t)} | 14 | 4 | x² ≥ x+4 | 2.5615528 |
| wave_C7 | (0,0),(1,1),(2,1),(3,2),(4,2),(5,1),(6,0) | 20 | 6 | x² ≥ x+6 | 3.000 |

Exact JSON values: axis 28/6/3.0; diag 14/4/2.561553; wave 20/6/3.0. The script writes these as C7² ⊇ C7 ⊔ (α(rem) isolated vertices); it calls the independent set `K_m` in text. The finite-power datum α(C7²)=10 gives the stronger monotone x²≥10 (root 3.162278), already in the record.

## 2. Validity check — PASS

Independent code `checks/fs1_probe_cs4_verify.py` → `checks/fs1_probe_cs4_verify_out.json`. Rebuilt the 49-vertex strong product from scratch (adjacency: both coordinates equal or adjacent mod 7, not both equal), verified each H is an induced 7-cycle (degree 2 and connected), recomputed rem and α(rem) by an independent bitset branch-and-bound: same values 28/6, 14/4, 20/6.

**Exhaustive k=2 check.** All 5712 induced C7 subgraphs of C7² were enumerated: α(rem) histogram {4:14, 5:196, 6:5502}; max 6; best H is the axis copy. Therefore no single-C7 induced-subgraph relation of degree 2 exceeds root 3.000. One does not even need the enumeration: soundness at θ gives m ≤ θ²−θ = 7.689248 → integer m ≤7; the m=7 root (1+√29)/2 = 3.1925824 < 3.2588408. So this whole family is killed.

**Soundness [Proved].** If H is an induced C7 and I an independent set in C7²\N[H], then H⊔I is an induced subgraph of C7². For every f∈Δ(G), f(C7²)=f(C7)² ≥ f(C7)+|I| = x+|I| (multiplicativity, additivity, monotonicity).

**First falsifier of isolation.** Cθ for x²−x−6 is [3,∞): it contains the corridor left endpoint 3.2588407547461085 (value 1.36120>0) and all of [3.25884,θ). Same for diag. So neither recorded relation isolates θ.

## 3. Degree ≤6: no sound isolator found; exact missing step

- Archive FTS (`chunks_fts`: “Probe CS-4”, “cohomomorphism”, “polynomial cohomomorphism”, “catalytic polynomial”, “root isolation”) returns only the CS-4 Part C degree-2 record. There is no degree 3–6 cohomomorphism record.
- **New first k=3 lift (fails).** In C7³ take H = C7²×{0}. Then rem ≅ C7² ⊠ P4 (196 vertices), and HiGHS MILP (status optimal) gives α(rem)=20. Hence sound x³ ≥ x²+20 → root 3.091978 < 3.25884. H = C7×{0,0} has the same rem: x³ ≥ x+20 → root 2.837139. So the obvious k=3 lift does not enter the corridor.
- **Structural filter for any degree≤6 isolator.** Let r=q−p with p,q∈ℕ[x], deg≤6. Isolation forces r(θ)=0 and r<0 just below θ (otherwise a left neighbourhood of θ lies in the same component). Since θ is cubic with minimal polynomial mθ(x)=x³+7x²−49x+49 (mθ′(θ)=30.468>0), mθ | r; in particular no degree≤2 r can isolate. The smallest candidate r=mθ is q=x³+7x²+49, p=49x, both in ℕ[x]. Its set {x≥0: mθ≥0} = [θ,∞) does isolate θ. But mθ<0 on (1.274,θ), so *soundness of this candidate is equivalent to Θ=θ*. Every known spectral point has f(C7)≥θ, so no known point falsifies it; the first falsifier would be a new f∈Δ with f(C7)<θ. This is the exact missing step: a finite graph-preorder derivation for a degree 3–6 polynomial (the degree-3 candidate is just mθ). No no-go for all degree≤6 relations was proved — only the divisibility filter and the tested families above.

## 4. Cross-pollination (memos read)

Read field-analysis-dynamics §2 FS-1, conjecturer CJ-4, proof-architect §4.3, red-team-1 §FS-1. **Adversarial note (conjecturer CJ-4 / proof-architect §4.3):** the “degree≤6 SAT/ILP lift” needs a formal derivation language; a scalar (p,q) is not sound by itself. Add the filter mθ|(q−p) to any search: it is exact (θ cubic) and turns the degree≤6 search into a finite divisibility plus sign check. **Fusion (field-analysis-dynamics FS-1):** the degree-3 divisor mθ is also the Lovász-cubic equation, so the cheapest FS-1 candidate is literally the Δ=C7 cubic identity, not a new inequality.

## 5. Files

- `checks/fs1_probe_cs4_verify.py` — independent validity + exhaustive induced-C7 sweep.
- `checks/fs1_probe_cs4_verify_out.json` — results (5712 induced C7, histogram, best H).
- Verification script note: an earlier DFS closure bug gave 0 induced C7s; fixed (closure must use both edge ends); final numbers above are from the fixed run.

Tags: [Proved] k=2 validity; [Numerical] exhaustive histogram, k=3 lift; [Open] degree 3–6 isolator.
