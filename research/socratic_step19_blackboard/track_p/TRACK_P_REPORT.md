# Track P: explicit codes in H₆^m (baseR5 letters) toward the pendant-peeling target

**Bottom line.**
- **No code reached 367.549380 per coordinate.** There is no record.
- Best verified rate: **367.415645 at m = 64**, i.e. Θ(C₇) ≥ **3.2586036**.
  - This beats every previous baseR5-letter value: 367.2237 (H₆, m = 4) and 367.2871 (R + 32, m = 5).
  - It is still 0.1337 below the target.
- The new object behind it is a family of codes that works for every m at once ("marked skeletons", §2).
- §3 gives a structural obstruction ("top relations") that explains why W/Z_m falls.

All scripts are in this directory. They were run with `python -B -W error` on CPU, with at most 12 threads.

---

## 1. Ground-truth checks

| m | W (this track) | Z_m | W/Z_m | Note |
|---|---|---|---|---|
| 3 | 49,496,015 | 49,496,015 | 1 | CP-SAT OPTIMAL (`p01`, `pp_m3_nosym.txt`). PP-exact. |
| 4 | 18,185,404,993 | 18,185,491,137 | 0.9999953 | CP-SAT FEASIBLE, 900 s (`m4_code.txt`, 59 words). Verified by `verify_words.py`. |

- The theorist's 18,185,407,553 was not reproduced or saved by me. My saved m = 4 code is 2,560 below it.
- PP-exact at m = 3 is **infeasible under cyclic Z₃ symmetry** (`p06 3 60 1`). PP-exact codes must break coordinate symmetry.

## 2. Construction: marked-skeleton (order-isomorphic) families [new]

### Definition
- A marked skeleton is P = (light letters l₁…l_t ∈ {A,V,H,D}; gap markers g₀…g_t ∈ {B,N}).
- P generates every word g₀* l₁ g₁* … l_t g_t* of every length m ≥ t.
- A finite set of skeletons is therefore one code at **every** m.

### Validity for every m
- Validity is decided exactly by a two-tape BFS (`skel/skconf.c`, `skfilter.c`).
- **Reduction lemma [PROVED].** Suppose two family words conflict. Delete every position where both words carry a filler. The result is still a conflicting pair from the same two skeletons, and it has length ≤ t + t′.
- So a brute-force check at all m ≤ 2T certifies the family for all m.
- That check was done by `verify_skel.py`, which shares no code with the constructor: 0 conflicts for T = 3 and T = 4, m ≤ 8.

### Family selection
- Families were chosen by an exact max-weight-independent-set (MWIS) solve over all skeletons with t ≤ T (`p12`).

### Results
- **T = 3, 11 skeletons** (`skel_T3_m12.json`):
  - exactly PP at m = 1, 2, 3 (367, 134,753, 49,496,015);
  - 367.3820 at m = 12.
- **T = 4, 21 skeletons** (`skel_T4_m12.json`):

| m | Rate |
|---|---|
| 8 | 367.3683 |
| 12 | 367.4148 |
| 13 | 367.4156 |
| 16 | 367.4012 |

- **Best per m.** Combining families with strong products (`p16`, `best_per_m.json`):

| m | Best W^{1/m} | W/Z_m | W/target^m |
|---|---|---|---|
| 8 | 367.368300 | 0.99935 | 0.99607 |
| 12 | 367.414752 | 0.99736 | 0.99561 |
| 16 | 367.401160 | 0.99338 | 0.99357 |
| 24 | 367.414752 (12×12) | 0.98714 | 0.99125 |
| 32 | 367.407191 | 0.97992 | 0.98770 |
| 48 | 367.414752 | 0.96799 | 0.98257 |
| 64 | 367.415645 | 0.95591 | 0.97698 |

**R-route equivalence [PROVED].** For skeleton families, H₆ weights and the exact R + 32 types sum give identical totals (`p15`). The R route gains nothing here.

**Structure of the chosen T = 4 skeletons.**
- Light pairs use one Shannon orientation, e.g. AH:NBN, HD:BNB, VA:NNB, DV:NNN.
- Longer skeletons have mostly alternating N/B markers.
- In every pattern S, the VH letter pairs with its **cyclic successor** in S. Every S therefore gets a single |S|-cycle as its top function (§3).

## 3. The obstruction: top relations

### Lemma T [PROVED]
In any H₆^m code, define a ⇒_j b whenever some single-pair configuration (VH at j, AD at a, fillers elsewhere) has B at b.
- ⇒_j has no 2-cycles. Two such configurations, with VH at j and partners a and b, conflict exactly when b ∈ F(x_a) and a ∈ F(x_b).
- In every core pattern S, all single-pair elements of C_S with VH at j use one partner: the source of S∖{j} under ⇒_j.

### C3 [exact, CP-SAT OPTIMAL] (`p08 3`)
For |S| = 3, w(C_S) = 94,453 is possible **only if the top function on S is a 3-cycle**. Every other top function caps C_S at 94,005 = 2089·45.

### I4 [SAT] (`p07`)
- No relation system makes every 4-set's top function an involution, for any m ≥ 5 (CP-SAT INFEASIBLE, m = 5…8).
- Lovász/Shannon products are the only weight-2089 Q² codes (exhaustive check; each position is VH in exactly 2 light words).
- Hence **Lovász-product core codes cannot sit on all 4-subsets of [m] at once, for m ≥ 5**, in any B-forest.

### Consistency between 3-sets and 4-sets
- A 4-set with involutive tops forces all four of its 3-subsets to be non-cyclic, so each of them is ≤ 94,005.
- So 3-patterns and 4-patterns cannot both be optimal under Lovász structure.

### Cap data (CP-SAT lower bounds, not proved optimal) (`p10`)

| Top function | Lower bound | Root | Note |
|---|---|---|---|
| 4-cycle | ≥ 4,321,937 | 45.595 | |
| Involution (4 points) | 4,363,921 | 45.7056 | |
| 5-cycle | ≥ 196,444,541 | 45.567 | compare 2089·94,453 = 197,312,317 |

- ϑ on the restricted graphs is blind to these constraints: it equals ϑ(Q)^s.

### Realised core efficiency e_s = w(K_s)/a_s (`p14`)

| Family | s = 3 | s = 4 | s = 5 |
|---|---|---|---|
| T = 4, m* = 24 | 0.9898 | 0.9703 | 0.9593 |
| T = 4, m* = 12 | 0.9953 | 0.9681 | 0.9435 |

- Beating C23 needs e_s^{1/s} ≥ 45.5494/45.7056 = 0.99658 asymptotically.
- The realised families give **e₄^{1/4} ≈ 0.9925 and e₅^{1/5} ≈ 0.992**. That is 45.36 and 45.23 per core position, both below 45.549.

### Layer growth blocks
- With the T = 4 family fixed, every compatible length-5 skeleton conflicts with every other one. 2,048 candidates form a clique, so only one can be added (`p13`).
- Joint optimisation at T ≥ 5 is out of CP-SAT range: about 7·10⁴ candidates and more than 10⁸ conflict pairs.

### Trend
W/Z_m falls faster than the kill rate 0.999575 per coordinate:

| m step | Ratio per coordinate | |
|---|---|---|
| 12 → 16 | (0.99338/0.99736)^{1/4} = 0.99900 | single family |
| 16 → 32 | 0.99931 | best-per-m, including products |

- Part of this is T-truncation.
- But the per-size efficiencies above show a genuine per-core loss. In the s ≤ 5 data it is at or beyond the kill threshold.

## 4. Things tried that failed
- Simulated annealing over raw small automata (`p02`): stuck at 367.
- Local gap rules depending only on adjacent events (`p03`): ≤ 367.
- The "linear top-order" family (`p05`): conflicts, and < 367.
- PP-exact feasibility at m = 4 with 2089² on the 4-set (`p06`): UNKNOWN after 600 s.
- **[CP-SAT INFEASIBLE, proved]** (`p06 4 1200 0 1.0 4321937`): no H₆⁴ code has all |S| ≤ 3 core codes at their optima (45, 2089, 94,453) **and** the 4-set core code ≥ 4,321,937. This matches the 3-set/4-set incompatibility of §3.

## 5. Open
- **Non-order-isomorphic relation systems.** Find systems whose top functions on typical S decompose into 2-cycles, 3-cycles and 4-cycles, rather than one long |S|-cycle. These are the only candidates left for e_s^{1/s} > 0.99658.
- **Exact caps.** Compute the exact caps of s-cycles for s = 4, 5. Exact values would turn §3 into a rigorous ceiling for order-isomorphic codes.
- **Kill test.** α_w(H₆^4) and α_w(H₆^5) were not closed. The m = 4 bound is still [18,185,407,553 (theorist), 18,233,657,876 (CP-SAT bound)].
