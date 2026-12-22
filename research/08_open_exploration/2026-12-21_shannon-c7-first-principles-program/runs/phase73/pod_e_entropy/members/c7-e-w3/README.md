# Phase 73 / Pod E / `c7-e-w3` — n21 D7317 baseline verification, guidance, and an order-move candidate

**Scope:** write only under `runs/phase73/pod_e_entropy/members/c7-e-w3/`.
**Pinned Python:** `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.
**Role:** w3 baseline/theory/order verification. **All 179 checks pass** (`01`: 69, `02`: 50, `03`: 14, `04`: 46).
Corridor unchanged: `3.2588407547461085 <= Theta(C7) <= vartheta(C7) = 3.3176672073940954`.

> **Headline (order-move candidate, not a new generator/D):** coordinate order
> `[0,2,3,1,5,4,6,7,8,9,10,11,12,13,14,15,16,17,18,19,20]` applied to the n21 D7317 baseline gives a
> canonical RREF with **rank 7, pivots [0,1,2,3,5,8,12], hitting bad 0/823,542, D=7317** and
> **R_phi = `0.9677050396321498135101093863902315231253010962773451908963812690806520`** (70 significant digits).
> This is `-0.00174546450041955247` below the brief baseline `0.96945050413256937...`, and
> `-0.00120746372985292334` below the adjacent-swap-[4,5] value `0.9689125033620027368...`.
> It is the same D=7317 witness under a coordinate permutation; independent w5/w1 audit is still required.
> w3 claims no new generator/D, no `R_phi <= 0`, no all-n proof, and no new Theta bound.

## 0. Reproduction

```bash
cd runs/phase73/pod_e_entropy/members/c7-e-w3
bash scripts/run_all.sh    # 01 (~13 s), 02 (~36 s), 03 (~562 s), 04 (~13 s), 05 build
```

- `scripts/own_lib.py` — independent from-scratch GF(7)/RREF/nullspace/MITM/trie/Decimal/phi library (copied from this member's own Phase-72 directory; no w1/w2/w5 evaluator imported).
- `scripts/baseline.py` — brief-pinned n21 D7317 rows, claimed integers/floats.
- `scripts/hit_lib.py`, `scripts/mitm_lib.py`, `scripts/neighbor_lib.py` — own helpers (chunked full hitting scan & critical words, second MITM implementation, exact syndrome-coset D assembly for single-entry edits).
- `scripts/01_verify_baseline.py` → `outputs/01_verify_baseline.json` (69 checks).
- `scripts/02_guidance.py` → `outputs/02_guidance.json` (50 checks: symmetries, order landscape, trie levels, fragility, exact Hamming-1 RREF neighborhood).
- `scripts/03_order_search.py` → `outputs/03_order_search.json` (14 checks; adjacent/transposition/insertion hillclimb + 3 random starts, exact Decimal-80 for baseline, swaps (1,2),(4,5), and best order).
- `scripts/04_verify_candidate.py` → `outputs/04_candidate.json` (46 checks; standalone fresh verification from the candidate rows).
- `scripts/05_build_submission.py` → `outputs/00_summary.json`, `submission.json` (also records two cosmetic corrections to the raw 03 output: raw `K[:,order]` is not itself RREF — only its RREF is canonical; a mis-timed field; no data value was changed).

## 1. Baseline — independently verified directly from the full 7×21 matrix

Rows were parsed from `PHASE73_BRIEF.md` line 8 and compared with the hard-coded copy.

| property | value |
|---|---|
| matrix | `7×21`, canonical RREF (verified), entries in F7 |
| rank / pivots | **7** / **[0,1,2,3,4,8,12]** |
| nullspace dim | 14 |
| hitting brute (all nonzero codewords) | **bad 0 / 823,542**; hit min/max 1/14; per-coordinate hits all `2*7^6=235,298`; total `21*235298` |
| hit histogram | `{1:720, 2:9524, 3:43462, 4:107198, 5:169102, 6:185042, 7:151114, 8:93388, 9:43998, 10:15268, 11:3850, 12:760, 13:108, 14:8}` |
| **D = K^⊥ ∩ {0,±1}^21** | **7317** |
| D checks | kernel-exact; zero present; negation-closed; no duplicates; own MITM == fast MITM at splits (10,11),(11,10),(9,12),(12,9) |
| D weight histogram | `{0:1,3:2,4:6,5:14,6:18,7:44,8:72,9:134,10:254,11:360,12:532,13:718,14:894,15:1186,16:1326,17:1026,18:526,19:172,20:30,21:2}` |
| projective-line cross-check | 137,257 lines; per-line formula matches brute; 0 bad multiples; 0 lines missing a value class |

**Exact Decimal-80 metrics (direct full-D trie, prefix 80 significant digits):**

| quantity | n21 D7317 baseline |
|---|---:|
| R_phi | `0.9694505041325693659830962156937775089632893933264138035146780320919729046795694` |
| R2 | `0.6109684990837672030781044550657166545426230807652266252704707337029447445809617` |
| R_J | `0.4487924565657082013278888782369248871601116831103947740179025091092547392447059` |
| R_full | `-0.4190825992904501716426476377377149104081208340643336233406351870835310165895649` |
| HminusL | `2.0582424475931653374641995355997369148343002868090787516771115964535892119807200` |
| Ea | `7.405797397545239...` (see JSON) |
| target | `4.360997153261555...` (see JSON) |
| Z | `7.832192218161072...` (see JSON) |
| C_full | `0.019411015709756972...` (see JSON) |

- Decimal-80 vs Decimal-100 differences are `< 1e-70` for every metric.
- Brief floats: R2/R_J/R_full/Ea/target/C_full/Z agree with the computed float trie within `4.5e-13`; the computed float R_phi `0.9694505041325909` lies inside the brief-printed range `[0.9694505041325705, 0.9694505041328538]`. The Decimal-80 value is `1.1e-15` below the brief low endpoint — rounding-level only, not a meaningful claim against the baseline.
- Proven inequalities hold: `R_phi >= R2 >= R_J`, `R_phi <= HminusL = ln Z`, all gaps `>= -target`, `R_full <= ln|D| - target`, `R_phi <= n ln 7 - target`. Both R_phi and R2 are strictly positive, far above n9 `0.429682791149`.

## 2. Theory / symmetry / order / neighborhood guidance

**Exact symmetries (free gauge, no new D):**
- Row operations `GL(7,7)` (2 random 30-step trials): RREF/rowspace, D set, and all metrics unchanged.
- Column sign flips: all 21 single-coordinate flips exact gauge (`D` relabels `d_j -> -d_j`, metrics invariant); direct brute hitting bad 0 for col-0 flip; 3 random multi-coordinate sign patterns invariant.
- Non-sign single-column scalings: all `4n = 84` candidates have `bad > 0`; candidates `s∈{2,3,4,5}`; bad `2..98`; exact bad = single-hit count at that coordinate; **0/84 survivors**.

**Hitting fragility:** 720 single-hit words of 823,542 (`9524` two-hit). Per-coordinate single-hit counts: `[22,50,6,24,4,96,4,4,92,48,94,46,2,2,22,44,48,6,2,2,98]`. Most critical coords: 20 (98), 5 (96), 10 (94), 8 (92), 1 (50), 9 (48), 16 (48), 11 (46), 15 (44).

**Coordinate-order landscape (natural order, float trie):**
- Natural `0.9694505041325909`; reversed `1.4364486588`; cyclic min = natural, max `1.6074435009` (shift 16); 80 random permutations: min `1.2014295276`, mean `1.4302427864`, max `1.6876853032`, 0 improve; greedy-forward `1.2327957963`.
- **Natural order is NOT a strict sampled local optimum at this baseline:** 2 of 124 orders beat it. Adjacent swaps: `[1,2]` `-1.3711018224e-8`; `[4,5]` `-5.3800077057e-4`. (`[10,11]..[19,20]` are exact ties; other adjacent swaps worse.)
- Trie nodes by level: `[3,9,27,81,243,729,2187,3159,5875,7113,7113,7317,7317,...]`; first injective level **11**; after separation all remaining Ephi/EL/EH levels are 0; sums match `R_phi+target` and `R2+target`.
- Coordinate permutation preserves rank/hitting/|D| (directly brute-checked hitting 0), but is **not** a symmetry of the natural-order R_phi value.

**Exact Hamming-1 single-entry RREF neighborhood (882 candidates = 7×21×6):**
- All 882 preserve rank; **425 hitting survivors**; hitting predictor validated by direct brute on 4 survivor + 4 non-survivor samples.
- Every survivor's D assembled by exact syndrome-coset method (`42` cosets) and validated set-for-set against direct `own_lib.mitm_D` on 8 sampled edits.
- **0/425 improve R_phi** at natural order; 19 neighbors equal within 1e-10 and all 19 are exact sign-gauge echoes; 0 non-gauge equal neighbors. Baseline is a strict single-entry RREF local optimum for R_phi at natural order.
- R_phi range `0.9694505041325847 .. 1.3724767343102648`; mean `1.0877988274`; median `1.0731399483`. D range `5889 .. 8923`; mean `7616.6847`; `corr(D,R_phi)=+0.4254` (D is not monotone in R_phi).
- Best nontrivial neighbor: `(5,3,v=1)`: D=6819, R_phi `0.9763089281979411`, R2 `0.6128450531112`, R_J `0.44357317658044604`, R_full `-0.3116282511435444`. Decimal-80 rechecks of top-3 + best nontrivial: gauge deltas `~1e-77`; best nontrivial delta `+0.0068584240653526783196` on R_phi.
- Trade-offs (not R_phi wins): some neighbors improve R2 (best `0.45563830742253497` at `(4,12,2)` with R_phi `1.0414783370102203`) or R_full (best `-0.6193027761913896` at `(5,9,3)` with R_phi `1.0650425393781502`). **Do not screen by R2/R_full alone.**

## 3. Order search and the new best candidate

`03_order_search.py`: adjacent-swap steepest descent from natural order (3 steps, 2.1 s) reaches
`0.9677050396321745`; wide neighborhood (all transpositions + all single-element insertions, 0 further steps, 23.8 s) stays there.
3 seeded random starts: seed 7301 reaches the same `0.9677050396321745`; seeds 7302/7303 reach `0.9713310648244`.
**19,293 unique orders evaluated** (total 562 s).

Best order: **`[0,2,3,1,5,4,6,7,8,9,10,11,12,13,14,15,16,17,18,19,20]`**
(new column sequence: old coords `1,2,3` rotated → positions `(3,1,2)`, plus old `4,5` swapped).

**Candidate canonical RREF (rows; equals `RREF(K_baseline[:, order])`):**
```
[1,0,0,0,0,0,0,1,0,4,0,0,0,1,2,0,0,5,3,0,0]
[0,1,0,0,0,0,0,3,0,0,0,0,0,6,0,0,0,0,2,3,0]
[0,0,1,0,0,0,0,0,0,0,0,3,0,0,5,5,0,0,0,0,0]
[0,0,0,1,2,0,0,0,0,0,0,0,0,0,0,0,2,0,0,0,3]
[0,0,0,0,0,1,2,0,0,0,0,0,0,0,0,0,0,3,0,2,0]
[0,0,0,0,0,0,0,0,1,0,2,1,0,0,0,0,4,0,0,0,0]
[0,0,0,0,0,0,0,0,0,0,0,0,1,5,0,0,0,0,0,3,0]
```

**Verification (standalone `04_verify_candidate.py`, 46/46 checks):**
- rank **7**, canonical RREF, pivots **[0,1,2,3,5,8,12]**, unit pivots, nullspace dim 14, equals `RREF(K_baseline[:,order])`;
- **hitting brute bad 0 / 823,542**, hit min/max 1/14, per-coordinate hits `235,298` each, single-hit words 720;
- **D = 7317** by own MITM; kernel-exact; zero/negation/no dups; fast MITM splits (10,11),(11,10) set-equal; **D equals column-relabelled baseline D** (`D_baseline[:,order]`);
- Decimal-80 direct trie equals Decimal-80 trie of baseline D at `order` to `<1e-70`; Decimal-80 vs 100 convergence `<1e-70`; inequalities all hold; R_phi strictly positive.

**Exact candidate metrics (Decimal-80, 70-digit prefix):**

| quantity | candidate | vs baseline |
|---|---:|---:|
| **R_phi** | `0.9677050396321498135101093863902315231253010962773451908963812690806520` | `-0.00174546450041955247298682930355` |
| **R2** | `0.6110491316828530150437952579627502008988507311949126899037663714449001` | `+0.00008063259908581196569080289703` |
| **R_J** | `0.4487898937206469832463461780483162809797556867689294080520169371248078` | `-0.00000256284506121808154270018861` |
| **R_full** | `-0.4190825992904501716426476377377149104081208340643336233406351870835310` | `0` (order-invariant) |
| HminusL | `2.0582424475931653374641995355997369148343002868090787516771115964535892` | `0` (order-invariant) |
| Ea / target / Z / C_full | see `00_summary.json` / `04_candidate.json` | |
| delta vs swap[4,5] R_phi | | `-0.001207463729852923336147568146` |

**Trade-off, stated honestly:** R2 rises by `+8.063e-5` (still positive, vs baseline `0.610968...`), R_J falls slightly, R_full is unchanged. R_phi remains positive and far above n9.

## 4. Honest limits / no overclaim

- w3 independently verified the brief-pinned baseline and produced bounded guidance; w3 claims **no new generator, no new D, no R_phi≤0, no new negative R2**.
- The order-move candidate is the **same D=7317 witness under a coordinate permutation** (rank and hitting preserved; |D| unchanged); its only gain is the natural-order trie value R_phi. Whether the pod accepts an order-move as a new n21 record is the pod's decision; w3 reports the exact reproducible witness and requests w5/w1 independent audit.
- The Hamming-1 neighborhood is at fixed natural order and fixed hitting target `{3,4}`; it does not rule out multi-entry edits, shears, lifts, crossover, or restarts. The order search is heuristic, not a global optimum proof over permutations.
- Finite witnesses only. No all-n proof; no unconditional Theta claim; corridor unchanged; EOH out of scope.
