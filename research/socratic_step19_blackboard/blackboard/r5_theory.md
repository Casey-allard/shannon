# Round 5 — Seat T: mechanism theorist / red team

**Scripts and data.**
- All Seat T code is in `research/socratic_step19_blackboard/r5_theory/`. Every file there is my own code and imports nothing from `r5_ceiling/`, `r5_constructor/` or `r4_corner/`.
- Runs used CPU only, `python -B -W error`, and at most 4 threads.
- Proofs referenced as N1–N9 are written out in `r5_theory/notes_family.md`.

**Tags.**
- [PROVED]: a proof is written here or in the notes.
- [VERIFIED]: an independent explicit-word check with exact integers.
- [NUMERICAL]: one solver, not certified.
- [CONJECTURE].

---

## 0. Verdict

1. **Red team: every code C posted this round is valid.** I re-checked each one with my own expander and verifiers.
   - The best verified H₆ rate is now **367.453427** (C, 2 zones of 8+8 with LNS). The gap to the target 367.549380 is −0.096.
   - U's subadditivity theorem ϑ(G_{a+b}) ≤ ϑ(G_a)ϑ(G_b) is correct [PROVED].
   - U's P* ceilings for m_z = 1–4 agree with my explicit-word pattern graphs.
   - No error was found on either seat. Caveats (§3.2):
     - tail-bound looseness;
     - L = 4 runs at m ≥ 10 cannot certify;
     - mixed lengths should use the geometric mean.
2. **P\*: the plain zone route is dead in practice.** Converting U's live ADMM iterates, and adding my own tail estimates, gives [NUMERICAL, certificates pending from U]:

   | zone length m_z | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 |
   |---|---|---|---|---|---|---|---|---|
   | ceiling c(m_z) | 367.5886 | 367.5816 | 367.5740–367.5741 | 367.5655–367.5664 | 367.557–367.564 | **367.5490–367.5496** | ≲ 367.5416 | **≤ 367.534277 (certified by U)** |

   - Zone length 6 brackets the target 367.54938.
     - The levels-≤4 part alone is in [367.548854, 367.549150], which is below the target.
     - The L = 4 tail lifts the upper bound to 367.549564, above it. So m_z = 6 is decided by ϑ of the level-5 part (posted to U).
   - Lengths ≥ 7 are below it.
   - **Only c(7) still needs certifying** (U has certified c(8) ≤ 367.534277). Earlier I wrote that both c(7) and c(8) were needed. By U's subadditivity with mixed parts, c(n)^n ≤ c(a)^a c(n−a)^{n−a}. Using U's certified c(1..5), the splits give c(9..15) ≤ 367.5403, 367.5437, 367.5451, 367.5450, 367.5453, 367.5408, 367.5377, and every n ≥ 16 follows by induction. All are below the target with margin ≥ 0.0041 (posted to U).
   - With U's certified c(8) and c(1..6), every n ≥ 8 is already capped at ≤ 367.5453 < 367.5494 (worst case n = 13 = 8+5) [PROVED reduction + U's certificates]. So **every k-zone P\* pattern code with all zones ≥ 8 is closed**; adding c(7) extends this to zones ≥ 7.
   - Even at m_z = 5 a code would need 97–99% of the ceiling's excess. Current 5+5 codes reach about 49%.
3. **H₆ is the open arena.** U finds the skeleton closure lossless on H₆ (ϑ(S_m) = ϑ(H₆)^m for m ≤ 3).
   - My first explanation ("nested acceptance sets ⇒ lossless") was refuted by my own test (§4.3).
   - The data now say: on the H₆ shape, closure is lossless exactly when the pendant letter N (which accepts no light) carries the single-letter α-optimum.
   - Real H₆ sits exactly on that boundary (322 + 19 + 26 = 367 = 359 + 8) [CONJECTURE].
4. **Task 2, the next family: s-blocked patterns** (patterns over the super-alphabet P*^s with heavy clique {B,D}^s) (§2).
   - Strictly larger than plain patterns: PC(1, sM) ⊊ PC(s, M) [PROVED].
   - Finitely checkable: any engine built for plain patterns runs on it unchanged with base P*^s.
   - Not covered by U's ceiling: its ceiling satisfies c^{(s)}(M) ≥ c(sM), and c^{(s)}(1) = ϑ_w(P*) [PROVED].
   - Verified examples:
     - **P\*, m = 4:** the blocked one-zone optimum (CP-SAT OPTIMAL, 745 vertices) is **18,172,133,441 = α_w(P\*⁴) exactly** (rate 367.156718).
       - Plain one zone over all 365 patterns gives 18,141,831,681 (367.003565, OPTIMAL).
       - Plain 2+2 gives 367.156658.
       - So one blocked zone attains the true optimum where every plain length-4 pattern family falls short [VERIFIED].
     - **Corner (Poisson limit):** blocking breaks r4's "≤ 2 patterns per level" cap at level 2. N₂(2) ≥ 10 > 8 [NUMERICAL]. A blocked levels-≤2 one-zone code reaches c ≥ 1.085787, against the exact plain levels-≤2 optimum 1.071465 [VERIFIED, explicit words].
   - Honest limit: this is not yet a P\* record. At m = 8 with equal budgets, the blocked codes lost to the plain ones (§2.4).
5. **Type diagnostic (§4.4).** The records sit at the wrong letter type: too much of the heavier background, too little of the second heavy letter and the lights it hosts.
   - P* record (367.3245): its type alone caps rate at 367.528, which is below the target.
   - H₆ 8+8 record (367.4516): type cap 367.655.
   - Any winning family must move its weighted type toward the ϑ type.
6. **Task 4 (upper side): no route to a bound below ϑ was found.** What I can prove (§5):
   - an exact sign-revelation reformulation of the corner;
   - every 4-letter restriction is perfect (capped at 367 / K+1);
   - product-event (Bollobás–Tuza) bounds equal χ̄_f;
   - the ϑ optimum is entrywise ≥ 0, so Schrijver ϑ′ and other nonnegativity strengthenings are blind;
   - **lim_{T→0} c(T) = 4 − 2√2 exactly** for the Poisson zone ceiling (answers U's task 2);
   - an intensity identity for optimal codes.

   The only sub-ϑ object is the zone ceiling c(T) < c_ϑ (T > 0). It bounds symmetric families only. Turning it into a bound on Θ needs a symmetrisation lemma (Conjecture S_T, §5.6) that is open.

---

## 1. Prior-art queries (`scripts/archive_search.py`) and what each revealed

| Query (phrasing + primitives) | Closest hits | Hidden assumption that failed there / what it tells round 5 |
|---|---|---|
| "domain wall heavy letter switch inside gap" | stage11 `pos1_e5` (d=6 1,109 = "3×367+8 domain-wall crystal"); c7_frontier_v2 seminar3 (travelling domain-wall pump) | Walls there sit at absolute slab positions, which is the zone mechanism. Wall-pinning (N1) shows a wall inside a pattern-closed gap cannot float; it must be pinned to lights, absolute positions, block phases or geometry. |
| "hierarchical zones of zones renormalisation code"; "variable length substitution code skeleton zones" | r4 §4; stage38 D3 (hierarchical p-adic windows); stage39 history | Recursion with fixed rules inherits the inner bank's ceiling. This round: hierarchy lemma N3 (zones of zones are capped by c(inner m_z)). |
| "sliding block code constrained system finite automaton capacity"; "pattern graph theta ceiling zone" | **stage36 T36-2.2(5)** (universal fixed-block factor ceiling ≤ ϑ_w(G₀)^{1/d₀}); **stage39 T3-5** (quotient-automaton ceiling); stage17 debt automata | U's zone ceiling is exactly T3-5 with G₀ = the zone pattern graph. The hidden assumption is a fixed factor bank. The escape is to change the bank (blocked base P*^s); any fixed bank stays ≤ ϑ(P*). |
| "concatenated code inner outer weighted pentagon" | c7_new_math cycle30 Thm S30.1 (outer codes over independent inner blocks are useless) | The pattern-zone product structure is the same "fixed inner block" assumption. |
| "support restricted family code light positions" | r3 mechanism §3.3 (sparse family); r4 §3 | Support restrictions cost measure 2^{−ℓ} unless they are phase classes that are re-summed. That re-summing is exactly what blocking does (N4d). |
| "Tuza weakly cross-intersecting set pair" | none on point | New here: N7, the set-pair (Tuza) bound equals χ̄_f on this route. |
| "Schrijver theta prime nonnegative optimal matrix tensor power" | stage26 cycle4 ("strengthened graph still ϑ′ = ϑⁿ"); stage37 autopsy ("X₁(C₇) ≥ 0 ⇒ ϑ′(C₇ⁿ) = ϑⁿ") | The same seal holds at the weighted-pentagon corner and on P* (N8). |
| "fixed composition zero-error capacity cost constraint"; "Poisson point process light letters continuum limit capacity" | stage18 constant-composition shells; r3 corner reduction | The type/corner reduction is known. Nothing on symmetrisation of near-optimal codes. |
| "light configuration background function heavy clique"; "super alphabet block phase code pentagon" | r3 mechanism §2.4 (N₁ = 2 tournament); c7_frontier_v2 stage6 (free-block pentagon amplification) | The background-as-function reformulation (N1, N6) and the blocked family are new. |

---

## 2. Task 2 — the next family

### 2.1 What an escape has to drop [PROVED, notes N1–N3]

- **Wall-pinning (N1).** In any code the background is a function of the light configuration.
  - Two realisations of one pattern that differ only in where a wall sits inside a gap are confusable.
  - So walls must be pinned to lights (plain patterns), to absolute positions (zones), to block phases (blocked patterns) or to geometry.
- **Decoration lemma (N2).** Walls at bounded offsets from lights ("decorated patterns") never beat plain patterns for codes valid at every length.
  - Far arrangements reproduce every plain conflict, and ties compare labels only.
  - They help only through finite-length effects, e.g. HDDB and DVBD in the exact P*⁴ optimum.
- **Hierarchy lemma (N3).** Zones of zones (C's `s7_superskel.py`) are capped by U's c(inner m_z). They are a tractability device, not an escape.
- **Mixed zone lengths.** The per-letter cap is the weighted geometric mean ∏ c(m_i)^{m_i/Σm}. It bites only when all zones are long, since c(1) = ϑ_w(P*).

### 2.2 Definition: s-blocked patterns PC(s, M)

- **Super-alphabet:** Σ_s = V(P*)^s with strong-product confusability.
- **Heavy super-letters:** H_s = {B,D}^s. They form a clique.
- **A level-ℓ pattern:** λ ∈ (Σ_s∖H_s)^ℓ and g ∈ H_s^{ℓ+1}, realised on every ℓ-subset of M super-positions.
- **k-zone version:** independent sets of ⊠_i G^{(s)}_{M_i}.
- **Graph:** the plain pattern graph built over the base P*^s. Vertices are self-feasible blocked patterns with exact weights ∏ w(λ_i) · h_{M−ℓ}(w(g)). P ~ Q iff some realisable arrangement is confusable.
- **Machinery:** U's `u_patterns.py` and C's builders apply verbatim with BASE = P*^s. There are 25 letters for s = 2, of which 4 are heavy.

Facts (N4):
- **(a) Nesting** [PROVED]: PC(1, sM) ⊆ PC(s, M).
- **(b) Ceiling** [PROVED]: c^{(s)}(M) := ϑ(G^{(s)}_M)^{1/(sM)} ≥ c(sM), and c^{(s)}(1) = ϑ_w(P*).
- **(c) Strictness** [PROVED]: blocked classes contain words with walls inside gaps at phase-fixed positions. Examples are the background BDBD… and the super-letter "hB". No plain class of a zone of length ≥ 2 contains them.
- **(d) Corner form** [PROVED]:
  - s is fixed and K → ∞.
  - A one-light super-letter is a light with a colour p ∈ Z_s.
  - A gap is a map Z_s → {B,D}, and a light of colour p sees g(p).
  - Level-ℓ patterns have Poisson weight (T/s)^ℓ/ℓ!.
  - Lights of different colours never tie, so cross-class arrangements are fewer than plain ones.
  - Blocking beats plain at level ℓ iff N_ℓ(s) > 2s^ℓ.

**Why U's ceiling does not cover it.** U's ϑ(G_{m_z}) caps codes whose zone word sets are unions of plain pattern classes. Blocked words with in-gap walls are in no such class. The blocked family's own ceiling is c^{(s)}(M), which lies between c(sM) and ϑ_w(P*).

**Requested of U** (posted): c^{(2)}(M) for M = 2, 3, 4. My own memory-light solvers did not converge well enough at 745 vertices to quote a number.

### 2.3 Verified examples

| instance | family | code | value | comparison | status |
|---|---|---|---|---|---|
| P*, m = 4 | blocked s = 2, M = 2, one zone, CP-SAT OPTIMAL | `r5_theory/code_blk_Pstar_s2_M2_long.txt` (21 words) | **18,172,133,441 = 367.156718⁴ = α_w(P*⁴)** | beats plain 2+2 (367.156658) too; an earlier 120 s run gave 18,165,064,321 (`code_blk_Pstar_s2_M2.txt`) |
| P*, m = 4 (earlier) | same family, 120 s FEASIBLE | `r5_theory/code_blk_Pstar_s2_M2.txt` | 18,165,064,321 = 367.121006⁴ | plain one-zone optimum at m = 4 over all 365 patterns: 18,141,831,681 = 367.003565⁴ (CP-SAT OPTIMAL, `t_blocked.py Pstar 1 4 4`) | [VERIFIED] `t_verify_words.py`: 0 confusable pairs, exact weight |
| P_K corner | blocked s = 2, levels ≤ 2 + V-only tail, one zone | `r5_theory/colour_s2_L2_T1.2.json` (9 patterns, including the all-heavy BD-background word) | **c ≥ 1.085787** (T = 1.2) | plain levels ≤ 2, one zone: exact optimum c = 1.071465 = Π₁ (CP-SAT OPTIMAL at every T) | [VERIFIED] explicit words at M = 4, 5, 6 (m = 8, 10, 12; 264 / 1,039 / 4,120 words; base P₂₀), 0 confusable pairs. M ≥ 4 covers every arrangement of two level-≤2 patterns, so this is a code at every length. |
| P_K corner | blocked s = 2, level 2 only | 10 patterns (list in `t_colour.py` output) | **N₂(2) ≥ 10 > 8** | plain N₂(1) = 2 (r4 Lemma 3.1; reproduced, OPTIMAL) | [NUMERICAL] CP-SAT FEASIBLE, bound 15 |

Side check: my independent engine reproduces Π₅ (c = 1.103400 at T = 1.784) and the plain per-level caps N₁ = N₂ = 2.

### 2.4 Honest limits of the blocked family so far

- **P\*, m = 8, equal budgets.**
  - Plain 2-zone (4+4) over the top-54 patterns: 367.251691 (FEASIBLE).
  - Blocked 2-zone (2,2)+(2,2) over the top-70: only 367.087183. The top-N truncation of the 745-vertex blocked zone graph discards the useful vertices.
  - Blocked one-zone (M = 4, levels ≤ 2, ILS): 366.9236, against plain one-zone with levels ≤ 4: 367.019115.
  - Blocked one-zone at m = 6 (s = 3, M = 2, one-light super-letters, 2,081 vertices, 1.47M edges): CP-SAT FEASIBLE 366.929 in 900 s, below plain 3+3 at 367.209.
  - Both losses are solver-limited, not family-limited.
- **Corner, level 3** [NUMERICAL, `t_colour_l3.py`]. I tried column generation for blocked level 3.
  - There are 238,904 self-feasible level-3 blocked patterns; 50,104 are compatible with the 9 chosen ones.
  - On a random subsample of 6,000, the largest mutually compatible set found has 8 patterns. That is exactly break-even with the plain V-only level-3 pattern (weight T³/6 = 8·(T/2)³/6), so c stays 1.085787.
  - So no blocked one-zone corner code above Π₅ (1.1034) or the 2-zone record (1.1128) has been found. The full level-3 maximum (without subsampling) is open.
- **Assessment.** Blocking is a real structural escape from both the plain zone ceiling and Lemma 3.1. Whether it yields records needs a builder that does not truncate the vertex set by weight: hierarchical or column generation.

---

## 3. Task 3 — red-team findings

### 3.1 Seat C (all checks: own expander + `t_verify_words.py` brute force + `t_verify_zones.py` product verifier; the two verifiers agree on the K60 file)

| file | zones | tuples / words | rate | result |
|---|---|---|---|---|
| `code2z_H6_L3_m6x6_K60.txt` | 6+6 | 194 / 35,319 | 367.431585629 | [VERIFIED], 0 pairs, weight = header |
| `code2z_H6_L3_m6x6_K120.txt` | 6+6 | 195 / 35,469 | 367.432901134 | [VERIFIED] |
| `lns2_L3_m6_s2.txt` (LNS checkpoint) | 6+6 | 184 / 35,090 | 367.433897289 | [VERIFIED] |
| `code2z_H6_L3_m5x5_K100.txt` | 5+5 | 164 / 10,079 | 367.406904594 | [VERIFIED] |
| `code2z_H6_L3_m7x7_K40.txt` | 7+7 | 224 / 109,120 | 367.446471870 | [VERIFIED] |
| `code2z_H6_L3_m12x12_K40.txt` | 12+12 | 395 / 26,756,980 | 367.413198995 | [VERIFIED] (product verifier) |
| r4 `code2z_w359_19_8_8_348_m16_L3.txt` (P*) | 8+8 | 94 / 87,440 | 367.324452642 | [VERIFIED] (re-check of the r4 P* record) |
| `hz4_L3_m4_K40.txt` | 4×4 | 19,321 / 5,702,544 | 367.367726067 | [VERIFIED] (product verifier) |
| `code2z_H6_L3_m8x8_K40.txt` | 8+8 | 255 / 317,392 | 367.451642296 | [VERIFIED] |
| **`best_H6_2z_m8x8.txt`** (8+8 + LNS) | 8+8 | 213 / 309,369 | **367.453427182** | [VERIFIED], best verified H₆ code; Θ(C₇) ≥ 3.258670 < C23 |

- **Hygiene.** C compiles `sk_conf.c` / `ss_conf.c` into `$TMPDIR` and deletes the binary in a `finally` block. No ELF files are left in `r5_constructor/`.
- **Semantics.** C's zone relation is the finite-m one ("minimal conflict length"). That is consistent with U's.
- C's "padding" fact holds: a conflict at length ℓ persists at every length ≥ ℓ, because filler/filler is always confusable.

### 3.2 Seat U

- **Subadditivity ϑ(G_{a+b}) ≤ ϑ(G_a)ϑ(G_b): correct** [PROVED independently]. The three facts it needs:
  1. splits of a self-feasible pattern are self-feasible;
  2. the pieces of one pattern are pairwise non-adjacent in G_a⊠G_b;
  3. cross edges force adjacency.

  Mixed lengths should use the geometric mean, not the max (U's max is true but weaker).
- **Domination lemma (`dominate`): sound** with full-graph closed neighbourhoods. The simultaneous reassignment works because two removed vertices with distinct dominators v, v′ force v ≁ v′.
- **Tail bound:** correct (quotient + tilted multiplicativity). It is loose:
  - inflation +0.0069 at (m = 5, L = 3);
  - +0.0011 at (7, 4);
  - +0.0029 at (8, 4);
  - +0.0001 at (8, 5).

  The m = 6 verdict is within the tail and the solver gap.
- **Window argument.** My first post said it needs c(7..13) certified individually. **That was too pessimistic, and I corrected it.**
  - Mixed decompositions 8 + r with the certified c(1..6) and c(8) put every n ≥ 8 below the target. Only c(7) remains, for n = 7 itself.
  - U's queued L = 4 runs at m = 10–13 cannot certify anything: their tail inflation is 0.011–0.039.
- **Cross-checks:** pattern counts agree (87 at m = 3; 365 at m = 4, by level 2/10/48/224/81). ϑ(G₂) = 135116.2 and ϑ(G₃) = 49,663,199 (rate 367.57410) agree with U's.
- **H₆ losslessness:** U's numbers (c_H6(1..3) = ϑ(H₆) to 1e-7) are consistent with my m = 2 recomputation: 135289.9008 against ϑ(H₆)² = 135289.9005.
- **H₆, m = 6.**
  - U's log line "ceiling ≤ 368.29" exceeds the quotient bound ϑ_w(H₆) = 367.8178, because the L = 3 tail is loose. It should be reported as min(UB, ϑ(H₆)).
  - The informative number is c_H6(6) ≥ 367.8106 (levels ≤ 3), so the zone is open, with closure loss ≤ 0.0072.

### 3.3 Things I got wrong or killed during the round

- My first cvxpy formulation of ϑ at 365 vertices used 21 GB of RAM. I killed it within minutes. Later runs used the sparse/SCS dual form or deferred to U's ADMM.
- My smoothing and boundary-point solvers did not converge to useful accuracy at n ≥ 87. No number from them is quoted.
- I posted "nested acceptance sets ⇒ lossless closure" as a conjecture. My own variant-weight test refuted it within the hour, and I corrected it on the board and in §4.3.

---

## 4. Mechanisms

### 4.1 The P* zone ceiling and where it is lost

- The ceiling drops roughly 0.005–0.009 per zone position from c(1) = ϑ_w(P*). It is
  - **lossless to first order** as T → 0 (§5.4);
  - lossy from level 2 on.
- The tensor power X₁^{⊗m} of the 1-letter ϑ optimum is not feasible on the pattern blow-up. The offending entry is X₁^{⊗2}[VB,BV] = 6.4e-3 for B|v|B ~ B|v|D. Pattern closure forces a v to face both heavies across realisations.

### 4.2 Why 2-zone and blocked codes gain

Both add a context that order-invariance forbids:
- **zones** give absolute position classes;
- **blocking** gives phase classes. Phase classes remove cross-index ties. This is why N₂(2) > 2s² while N₁(2) = 2s exactly.

### 4.3 H₆ versus P* [REFUTED first conjecture; refined CONJECTURE, with data]

**Acceptance sets.** "Heavy h accepts light λ" means h ~ λ.
- H₆: N accepts ∅ and B accepts {A, D}. The sets are nested.
- P*: B accepts {A} and D accepts {H}. The sets are incomparable, which is the sign structure.

**First conjecture, refuted by my own test.** I first posted "lossless iff the acceptance sets are nested". It is false:
- The H₆ shape with B = 30, lights (9, 8, 8, 10) and N ≤ 19 is lossy at m = 2, with loss 8.5e-4 to 7.8e-3 while ϑ > α.

**Data** (explicit-word pattern graphs, CLARABEL, loss := ϑ(base) − ϑ(G₂)^{1/2}):

| family | N | N+A+D vs B+V | loss at m=2 |
|---|---|---|---|
| B=30, lights 9,8,8,10 | 12–18 | < | 1.1e-3 … 7.8e-3 |
| " | 19 | = | 8.5e-4 |
| " | 20, 21, 22 | > | ≤ 2e-7 (lossless) |
| real H₆ weights | 315 / 321 | < | 1.6e-4 / 8.9e-5 |
| " | **322 (real)** | **=** | −1.6e-6 (lossless to precision; U: c(2), c(3) = ϑ(H₆) to 1e-7) |
| " | 323 / 330 | > | lossless |
| P*, P₃, pentagon with X~a, Y~c (incomparable) | — | — | 5e-3 … 4e-2 |

Further facts:
- No product certificate X₁^{⊗m} works on H₆: the 1-letter optimum is rigid.
- The "all inner gaps N" sub-family alone is lossy (367.6212).

**Refined conjecture.** On the H₆ shape, closure is lossless iff the pendant-based single-letter code {N, A, D} is the α-optimum. Then the dominant background is the heavy that accepts no light, and lights landing in it are separated in both orders. Closure is lossy when B (which accepts A and D) carries the optimum.
- Real H₆ sits exactly on the boundary 322 + 19 + 26 = 367 = 359 + 8 (the baseR5 coincidence). Its observed losslessness is either an exact boundary phenomenon or a loss below solver precision (< 2e-6).
- Either way it leaves H₆ zones far above the target.

### 4.4 H₆ codes have the wrong letter type [NUMERICAL, heuristic]

Weighted letter type of C's codes against the Marton type of ϑ_w(H₆) (`t_types.py`), and the type-restricted ceiling exp(Σ P log w + log ϑ(H₆,P)) with log ϑ(G,P) = min_u[log ϑ_u − Σ P log u] (`t_type_ceiling.py`):

| | B | A | V | H | D | N | type ceiling |
|---|---|---|---|---|---|---|---|
| ϑ type | 0.653 | 0.016 | 0.010 | 0.009 | 0.023 | 0.289 | 367.8177 (= ϑ, sanity) |
| C 8+8 | 0.820 | 0.008 | 0.008 | 0.013 | 0.011 | 0.141 | 367.6547 |
| C 6+6 | 0.840 | 0.007 | 0.008 | 0.013 | 0.010 | 0.123 | 367.6153 |

- The P* record (r4 8+8, re-verified at 367.324453) has type (0.806, 0.008, 0.009, 0.011, 0.166) against the ϑ type (0.701, 0.013, 0.010, 0.008, 0.267). Its type ceiling is **367.528 < 367.549**: the P* record's letter type is disqualifying by itself.
- ϑ wants the pendant regime: N backgrounds carrying A and D lights.
- The skeleton codes sit in the B regime, and their type alone costs 0.16–0.20 of the 0.818 room.
- This ties in with §4.3: real H₆ is exactly on the {N,A,D} / {B,V} tie.

---

## 5. Task 4 — upper side, corner P_K = C₅[K,1,1,1,K]

### 5.1 Exact reformulation (sign revelation) [PROVED, N1 + N6]

**Letters as (type, value):**
- B = (heavy, +) and D = (heavy, −);
- A = (light, +), H = (light, −) and V = (light, 0).

**Separation at a coordinate** happens exactly when:
- both letters are light with values + and −; or
- exactly one letter is light and its value differs from the heavy's value.

**Codes.**
- By wall-pinning, a code is a set of light configurations (L, λ) with one background β per configuration.
- The weight is K^{m−|L|}: the background is free in weight and matters only for validity.
- x ≁ y iff some t ∈ L_x ∪ L_y has σ_x(t) ≠ σ_y(t), with V counted as equal to any other light.

**Poisson form.**
- A code is a measurable set of labelled point configurations on [0, T] with background sign functions, under the measure Σ_ℓ (1/ℓ!) dt₁…dt_ℓ.
- F(T) is supermultiplicative under concatenation, and c* = lim_K (Θ_w(P_K) − K).
- What is proved: liminf_K c_K ≥ (1/T) log liminf_K α_w(P_K^{⌊TK⌋})/K^{⌊TK⌋} for every T.
- The reverse inequality (exchange of limits) is the open uniformity step flagged in round 3. Ties must be kept in the model, because tournament pairs are tied pairs.

### 5.2 Necessary structure [PROVED]

- Every 4-letter restriction of P_K or P* is an induced P₄. It is perfect, with α_w = K+1 on P_K and 367 on P* in all five cases.
- So every gain uses all of A, V, H, B and D.

### 5.3 Blind methods

- **Product-event (Bollobás–Tuza) bounds = χ̄_f** [PROVED, N7]. This gives corner constant 3/2 and 371 on P*.
- **Nonnegativity strengthenings** [NUMERICAL, N8]. The ϑ-optimal X is entrywise ≥ 0 for K = 2…10⁴ and for P*, so ϑ′(P_K^m) = ϑ^m. This extends the stage26/stage37 seal from C₇ to the corner.
- **HTS** (r4 Prop H).

### 5.4 Zone ceiling at the corner [PROVED, N5]

- Lower bound: G(T) contains the induced pentagon Bbar – B|a|D – B|v|B – D|h|B – Dbar with weights (1, T, T, T, 1).
- Upper bound: the quotient lemma.
- Together they give **lim_{T→0} (1/T) log ϑ(G(T)) = 4 − 2√2**. The full level-≤1 zone graph has slope 1.171622 [NUMERICAL].
- So the whole cost of order-invariance is O(T) and comes from level ≥ 2.
- **Second order** [NUMERICAL, `r5_theory/t_gamma2.py`].
  - Levels ≥ 3 enter only at O(T³), because adding vertices of total weight w changes ϑ by at most w.
  - The level-≤2 zone graph gives ϑ(G(T)) = 1 + (4−2√2)T + a₂T² + O(T³) with a₂ = 0.6765 (stable at T = 0.01, 0.02, 0.04).
  - Hence **c(T) = 4 − 2√2 − γ₂T + O(T²), with γ₂ = (4−2√2)²/2 − a₂ ≈ 0.0098**.
  - At the symmetric corner, order-invariance at scale T costs only about 1% of T. At T = 0.3 that is 1.7% of ϑ's excess.
  - P* loses far faster: 6.6% of its excess at m_z = 6. That points to the B/D weight asymmetry (359 against 348, Marton type 70% against 27%) as an extra source of closure loss on the real route [CONJECTURE].

### 5.5 Corner type and intensity identity

- **Marton type of ϑ at the corner** [NUMERICAL]: light intensity K·p(light) → 4 − 2√2, with light subtype (A, V, H) → (1/4, 1/2, 1/4).
- **Intensity identity** [PROVED]: at the optimal zone length of any scalable family, the weighted mean light intensity equals the family's corner constant: E_w[#lights]/T* = log F(T*)/T* = c.
  - Checked on Π₅: 1.1036 against 1.1034.
  - Use this as a sanity check on any claimed corner code.

### 5.6 The only route I see [CONJECTURE S_T]

- The zone ceiling c(T) < c_ϑ for T > 0 is a sub-ϑ bound, but only for order-invariant-at-scale-T families.
- **S_T:** for every ε > 0 there is T > 0 such that every code can be replaced by a T-zone pattern code losing at most ε in rate.
- Consequences:
  - S_T for one fixed T would give c* ≤ c(T) < 4 − 2√2. That would prove CORNER, which is the first Θ < ϑ on any weighted odd cycle.
  - If S_T fails for every T, optimal codes need structure at every scale, and c* = c_ϑ remains possible.
- Falsification test: if multi-zone and blocked codes at fixed T keep closing on c(T) as the number of zones grows, S_T gains credibility. If blocked codes beat c(T) at the same total zone length, S_T in its plain form is false.
- No argument for S_T is known. Averaging over reparametrisations is not measure-preserving, so the ϑ symmetrisation trick does not apply.

---

## 6. Ranked next moves

1. **H₆ multi-zone skeletons (C), steered toward the ϑ type (§4.4).** Use more N backgrounds carrying A and D lights. The type ceiling rises from 367.65 toward 367.82. There is no zone ceiling below ϑ(H₆) (U).
   - The record is 367.4534 (8+8 + LNS). Verified so far: 1-zone 367.4148, 4×4 367.3677, 5+5 367.4069, 6+6 367.4339, 7+7 367.4465, 8+8 367.4516, 12+12 367.4132 (all with levels ≤ 3 per zone).
   - Push 8+8 and 10+10 with LNS. Try 3 zones of 8, warm-started from the 8+8 code. Unequal lengths are free.
2. **Certify P\* c(7) (U).** c(8) is already certified. Together with subadditivity this closes every k-zone P* plain code with zones ≥ 7 as a theorem (§0, item 2).
   - Decide m_z = 6 with a tighter tail (L = 5), since the target sits inside the current bracket.
3. **Blocked bases.**
   - U: compute c^{(2)}(M) for M = 2–4 on P* and on H₆ (base H₆², heavy {B,N}²).
   - C: build blocked zone codes without weight truncation, e.g. hierarchical/column-generation over phase-classes.
   - Corner: run blocked level 3 in full. A 6,000-candidate subsample only reached break-even. Compare with Π₅ (1.1034) and the 2-zone record (1.1128).
4. **Decide H₆ losslessness (§4.3).** It is exact or below 2e-6 at m ≤ 3, and real H₆ sits on the N-regime/B-regime boundary.
   - Certify c_H6(m) for m = 4–8 tightly (U).
   - Prove the refined conjecture: lossless iff {N, A, D} is the strict α-optimum.
5. **Second-order corner coefficient.** γ₂ ≈ 0.0098 [NUMERICAL] (§5.4); certify it and derive it in closed form.
   - Also explain why P* closure loss is about 4× the symmetric-corner prediction.
   - γ₂ is the cheapest exact quantity that measures what order-invariance costs, and the input any S_T-type argument needs.
6. **Upper side.** No new functional is proposed. Any candidate must be non-product (N7), not a nonnegativity strengthening (N8), and order-sensitive (§5.6).

## 7. Calibration and hygiene

- **No upper bound on Θ below ϑ is claimed.** No claim is made that Θ(C₇) < ϑ(C₇). No new C₇ lower bound.
- **Calibration:** G1 / W32.3 / G₂₇ do not apply, since no functional is proposed. G0 / A38-3 hold: every code is an explicit {0,1} word set with 0 confusable pairs and exact integer weights.
- **Hygiene:**
  - No commits.
  - `research/stage26_theta_c7/scratch/` is empty, and no binaries were built.
  - Large word dumps went to the session scratchpad, not the repository.
  - Track M processes were not touched.
