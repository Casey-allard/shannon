# c7-t-w4 — Phase 2: additional sparse escape tensors, algebraic families, Koszul/subrank and new-functional probes

Agent `c7-t-w4`, Pod T Phase 2 (`task-59`). All writes are under
`runs/phase2/pod_t_tensor/agents/c7-t-w4/`. Phase 0/1 data are read-only
inputs. Every claimed number is exact/rational unless explicitly marked
"numerical diagnostic".

## 0. Bottom line

* **No certified `Q(T)=3`, no `Q~(T)<theta(C7)=3.3176672073940954`, no new valid
  spectral point `H` with `H(T)<theta`.** All exact invariants remain ≥ the
  Stage-34 floors.
* We constructed **many additional sparse escape tensors**:
  - P3-star escape (`≤20` offdiag): 60 distinct random greedy maximal escape
    supports (sizes 15–20); 12 all-ones members drop a flattening rank from 7 to
    6. Seven of these rank-`(7,6,7)` supports have **no** coordinate-projection
    or `A=B` block-partition exact D4 certificate from our exhaustive tests.
  - 77-support escape (`≤34` offdiag): 31 distinct MILP escape supports (24 of
    size 34); exact all-ones flattening-rank distribution:
    16×`(7,7,7)`, 11×`(7,7,6)`, **4×`(7,7,5)`**. **15 of the 31 escape both
    the coordinate 4-subset test and the `A=B` block-partition certificate
    test** (all four rank-5 supports, eight rank-6, three rank-7).
  - Translation-invariant (circulant) escape supports: P3 9 supports (sizes
    `{0:1,7:4,14:4}`), 77-F357 25 supports (sizes `{0:1,7:6,14:11,21:6,28:1}`);
    all all-ones tensors have exact ranks `(7,7,7)`.
  - Lead Phase-2 coordinate-blocking `O7`: verified fits P3 and all three 77
    families, ranks `(7,7,7)`, **no** coordinate-projection D4 certificate
    (blocks all 35 four-subsets W), escapes P3 and 77 coordinate-weight
    monomial degenerations, and the lead's exact block certificate
    (`A=B` blocks `[[0,1,2,5],[3],[4],[6]]`) was independently verified over Q:
    `(A⊗B⊗C)T = diag(1,1,1,1)`.
* **Exact Koszul border-rank lower bounds** for new/old sparse tensors:
  `T_Q4` **7** (with tensor rank 7 ⇒ border rank exactly 7), lead `O20`
  all-ones **8**, `O34` all-ones **9**, lead `O7` **8**, a rank-5 77 escape
  support **8**, a rank-6 P3 escape support **8**.
* **Algebraic families** (circulant × root-of-unity/character coefficients,
  Fano-incidence collinearity, moment-curve determinants, Paley character,
  adjacency products, polynomial weights) were screened with exact Q/modular
  ranks; several new **rank-6** tensors on the 7-entry `T_Q4` clique support
  appeared (coefficients `poly_ijk` / `legendre_sum`), all with exact
  coordinate certificates. No rank-<4 tensor and no non-product novel
  sub-4 rank occurs.
* **Attempts at new non-additive monotone multiplicative functionals** produce
  explicit counterexamples for their axiom sets:
  (i) `H_ent(T)=2^{Schmidt entropy of mode-1 flattening}` **fails M1
  monotonicity** (explicit numeric restriction counterexample; saved arrays);
  (ii) analytic-rank `-log_2|bias|` over F2 **fails M3** on `<2>`
  (`log2(16/9)=0.830075 < 2`); (iii) Koszul-ratio candidate
  `max_p rank(K_p(T))/C(n-1,p)` **fails M2 submultiplicativity** over F2
  (explicit W/random tensor product: H(T⊗S)=4 > 2·1), and the min-ratio variant
  fails the same example. No candidate passes (M1)–(M3).

## 1. Sparse escape supports and exact ranks

### 1.1 P3-star escape locus (≤20 nonzero off-diagonal triples)

Random greedy maximal hyperedge-free supports were built against the 7,952
P3 hyperedges (`scripts/escape_search.py`, `outputs/escape_search_p3.json`):

* 60 distinct maximal escape supports; size histogram
  `{15:2, 16:8, 17:22, 18:22, 19:4, 20:2}`.
* All-ones tensors (diagonal 1): 12 supports drop one mode-1/2 flattening rank
  from 7 to 6 (type `(7,6,7)`), 2 support type `(7,7,6)`; remaining 46 are
  `(7,7,7)` (the JSON stores the 16 drop records plus samples).
* Of the 12 rank-drop supports, exact certificate-type split:
  * `(7,6,7)`: 1 block certificate, 2 coordinate certificates, **7 with
    neither**;
  * `(7,7,6)`: 2 coordinate certificates.
* Four additional `(7,7,7)` sampled supports have neither coordinate nor
  block certificate. The seven rank-`(7,6,7)` supports with no coordinate
  projection W and no `A=B` block-partition solution are new sparse
  candidates escaping both exact certificate ansätze (full lists in
  `outputs/escape_search_p3.json`; one is also used for a Koszul LB in §3).

### 1.2 77-support escape locus (≤34 nonzero off-diagonal triples)

Random-weight MILP independent-set solves on the F357 3,752-hyperedge system
(`scripts/escape77_milp.py`, `outputs/escape77_milp.json`) produced 31 distinct
escape supports (size hist `{34:24, 33:5, 32:1, 31:1}`). All-ones exact
flattening-rank distribution and certificate hits (coordinate 4-subsets W; and
`A=B` 0/1 block-partition ansatz with C solved over Q):

| exact ranks | count | coordinate cert | block cert | neither |
|---|---:|---:|---:|---:|
| `(7,7,7)` | 16 | 7 | 6 | 3 |
| `(7,7,6)` | 11 | 0 | 3 | 8 |
| `(7,7,5)` | **4** | 0 | 0 | **4** |

The **4 rank-`(7,7,5)`** supports and the 8 rank-6 / 3 rank-7 uncertified ones
form a new sparse candidate catalogue escaping the tested exact maps (they are
degeneration-free for all 3,752 77 hyperedges by construction). Numerical D4
least-squares diagnostics (2 starts each, exact entries, float maps, not
proofs; `outputs/d4_special_diag.json`) gave RMS `8.3e-17`, `1.4e-16`,
`9.0e-16` for rank-5 supports #2–#4, and `3.0e-5` after one start for #1
(inconclusive; the other rank-5 supports are consistent with `Q≥4`).

### 1.3 Translation-invariant/circulant escape supports

All subsets of the 8 (P3) / 10 (F357) translation-orbit difference patterns
were tested against the corresponding hyperedges (`scripts/algebraic_families.py`,
`outputs/algebraic_families.json`):
* P3: 9 escape supports, size hist `{0:1,7:4,14:4}`, all-ones ranks all 7.
* F357: 25 escape supports, size hist `{0:1,7:6,14:11,21:6,28:1}`, all-ones
  ranks all 7 (includes a size-28 translation-invariant escape support).
This reproduces the Phase-1 w5 count (9/256 P3 subsets) and extends it to the
77 support.

### 1.4 Lead coordinate-blocking O7 check

`scripts/o7_check.py`, `outputs/o7_check.json`. O7 =
`[(1,0,1),(2,1,2),(3,3,2),(3,4,3),(4,4,5),(5,6,5),(6,6,0)]`, diag=1, 14 nnz,
7 offdiag:
* P3-fitting and F357/F367/F567-fitting (exact support check; all diagonals 1);
* escapes coordinate-weight monomial degenerations for P3 and F357;
* **no** coordinate-projection D4 certificate (blocks all 35 W's);
* exact flattening ranks `(7,7,7)` over Q (and mod 2,3,5,7,11,13,29,101);
* lead's block-ansatz exact certificate verified over Q: `(A⊗B⊗C)T =
  diag(1,1,1,1)`, zero off-diagonal.

## 2. Algebraic families, exact ranks and certificates

`scripts/algebraic_families.py`, `outputs/algebraic_families.json` (45 records
plus circulant sweeps):

* Coefficient families on the escape supports `O20` (lead), `O34` (Phase-1
  77), and the 7-entry `T_Q4` support:
  `ones`, `prod_linear` `(i+1)(j+1)(k+1)`, `poly_ijk` `1+ijk`,
  `poly_binom` binomial weights, `det_moment`
  `(j-i)(k-i)(k-j)+δ_diag`, `fano_collinear` (Fano lines
  `{a,a+1,a+3}`), `adj_product` (closed-neighborhood matrix),
  `paley_char` `χ(j-i)χ(k-i)+δ_diag`, `legendre_sum` `χ(i+j+k)+δ_diag`
  (χ the quadratic character mod 7).
* On `O20`: all exact Q ranks remain `(7,7,7)`; many families admit exact
  coordinate (e.g. `det_moment`, `paley_char` at W=`[0,1,2,4]`/`[0,1,2,5]`) or
  block certificates (recovered `blocks=[[0,2,3,5],[1],[4],[6]]`).
* On `O34`: all-ones remains the unique rank-`(7,7,6)` point with no
  coordinate/block certificate; other coefficient families have Q rank 7
  (some modular rank drops mod 2 or 7, e.g. `prod_linear` mode 3 rank 6 mod 2)
  and are predominantly coordinate/block certified.
* On the 7-entry `T_Q4` clique support: coefficients `poly_ijk` and
  `legendre_sum` give **new exact rank-`(7,7,6)` tensors**, all with exact
  coordinate certificates W∈`[[0,2,4,6],[0,3,4,6],[1,2,4,6],[1,3,4,6]]`;
  `prod_linear` gives mode-3 rank 7 over Q but rank 5 mod 2; all-ones is
  `(7,7,4)`.
* Root-of-unity/character weights over F29 and F43 (primitive 7th roots)
  were screened on these supports for exponents m=1,2,3; rank profiles are in
  the JSON (finite-field only; no claim beyond them).
* No algebraic family produces a flattening rank below 4; exact ranks
  observed are ≥4 everywhere.

## 3. Koszul flattening / border-rank lower bounds

`scripts/koszul_candidates.py`, `outputs/koszul_candidates.json` (exact integer
Koszul matrices; ranks mod 2,3,5; border-rank lower bound
`max_p ceil(rank(K_p)/C(6,p))`):

| tensor | nnz | exact Q ranks | Koszul border LB |
|---|---:|---|---:|
| `T_Q4` | 14 | `(7,7,4)` | **7** (with tensor rank 7 ⇒ border rank = 7 exactly) |
| lead `O20` all-ones | 27 | `(7,7,7)` | 8 |
| Phase-1 `O34` all-ones | 41 | `(7,7,6)` | 9 |
| lead `O7` coordinate-blocking | 14 | `(7,7,7)` | 8 |
| new 77 rank-5 support #1 | 41 | `(7,7,5)` | 8 |
| new 77 rank-5 support #2 | 41 | `(7,7,5)` | 8 |
| new P3 rank-6 support #1 | 25 | `(7,6,7)` | 8 |

These are lower bounds on border rank (and hence on tensor rank); they do not
produce upper bounds on capacity, but show the new sparse tensors have
substantial border rank (≥8) and cannot be low-border-rank candidates.

## 4. Attempts at new non-additive monotone multiplicative functionals

`scripts/functionals_probe.py`, `outputs/functionals_probe.json`. All claims
about failed axioms are exact integer/mod-p calculations except where labelled
numerical (entropy).

1. **Flattening-entropy functional** `H_ent(T)=2^{H(Schmidt spectrum of mode-1
   flattening)}`. It is multiplicative for the 1|23 cut and `H_ent(<m>)=m`,
   but **fails restriction monotonicity (M1)**: a random 3×3×3 real tensor `T`
   and a 2×3×3×3 restriction `(A⊗B⊗C)T` (trial 1029, seed 20261221) give
   `H_ent(T)=1.43548` and `H_ent(X)=1.99863 > H_ent(T)`. The exact arrays are
   stored in `outputs/functionals_probe.json` (numerical diagnostic with a
   large strict gap; it already refutes the candidate structurally as a
   monotone functional on general tensors).
2. **Analytic rank over F2** `ar(T)=-log_2|E_x(-1)^{T(x)}|` on 2×2×2
   F2-tensors. For `<2>` (unit diagonal `(0,0,0)+(1,1,1)`), bias `= 9/16`
   over `(F2^2)^3` (64 points), `ar(<2>)=log2(16/9)=0.830075 < 2`, so **M3
   fails**; analytic rank cannot be normalized to `H(<m>)≥m` this way.
3. **Koszul-ratio functional** `H_K(T)=max_p rank(K_p(T))/C(n-1,p)` (n=2):
   exact mod-2 ranks on `W` and `rand` tensors give `H_K(W)=2`, `H_K(rand)=1`
   but `H_K(W⊗rand)=4 > 2·1`, **failing M2 submultiplicativity** (M1 mod-2
   monotonicity tests passed on the small sample; the min-ratio variant fails
   on the same simple×rand pair). Hence this border-rank quantity is not a
   valid monotone multiplicative functional.
4. The remaining natural constructions (fixed-basis support entropy,
   moment-polytope convex functionals, cut-integral geometric functional,
   asymptotic slice/partition/support ranks) are already ruled out or
   `≥3.5`/`≥4` by Phase-0/1 results; no new valid `H` was found.

## 5. What is proved vs. what remains open

* **Exact/certified:** all support counts, fitting checks, exact Q/modular
  ranks, coordinate/block certificate hits, lead block certificate
  verification, Koszul border lower bounds, and the exact counterexamples for
  entropy/analytic-rank/Koszul candidates.
* **Not proved:** that any rank-5/rank-6 sparse escape tensor has `Q(T)=3` or
  `Q~(T)<theta`. Our candidate catalogue ("escapes tested exact certificate
  ansätze") is the natural input for w2/w3 exact rational map searches and for
  w1's Jacobian/dominance analysis. The numerical D4 diagnostics are
  consistent with `Q≥4` for most of them and are not proofs.
* **No universal `Q(T)≥4` proof** for all sparse sound tensors was obtained;
  the only concrete new obstruction evidence is the exact certificate search
  failure and the Koszul border-rank floors.
* **Calibration:** C5 `sqrt5`, G27 `Haemers 7<9`, K2/edgeless, C7 corridor
  `3.2588407547461085 ≤ Theta(C7) ≤ 3.3176672073940954`, `H_f=3.5`,
  `alpha(C7)=3`; no finite-level Theta claim.

## 6. Files

| path | contents |
|---|---|
| `scripts/lib_p2.py` | phase-2 helpers: hyperedges, escape supports, exact ranks, coordinate/block D4 tests |
| `scripts/escape_search.py` → `outputs/escape_search_p3.json`, `escape_search_77.json`, `escape_search.log` | random greedy P3/77 escape supports; exact ranks and certificates |
| `scripts/escape77_milp.py` → `outputs/escape77_milp.json`, `escape77_milp.log` | 31 MILP 77 escape supports with ranks/certs |
| `scripts/algebraic_families.py` → `outputs/algebraic_families.json`, `algebraic_families.log` | circulant escape enumeration + 45 algebraic coefficient records |
| `scripts/o7_check.py` → `outputs/o7_check.json` | lead O7 candidate check and exact block certificate verification |
| `scripts/koszul_candidates.py` → `outputs/koszul_candidates.json`, `koszul_candidates.log` | exact Koszul border lower bounds |
| `scripts/d4_special_diag.py` → `outputs/d4_special_diag.json` | numerical D4 diagnostics for new rank-5/6 supports (diagnostic only) |
| `scripts/functionals_probe.py` → `outputs/functionals_probe.json` | new-functional candidate tests and exact counterexamples |

All outputs are text/JSON; no `.npy/.npz` or `__pycache__` files are produced.
Pinned interpreter used throughout:
`CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.
