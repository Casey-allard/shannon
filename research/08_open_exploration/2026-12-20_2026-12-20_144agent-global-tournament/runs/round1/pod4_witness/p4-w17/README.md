# p4-w17 — Exact local-obstruction diagnostics for the d=6 (M=1109) and d=7 (M=3686) record codes

**Agent:** `p4-w17` (direct worker of Pod 4 `pod4-witness`)  
**Status:** `computer-assisted (exact arithmetic)`  
**Scope:** finite exact local-move facts on the conflict graph of $C_7^{\boxtimes d}$ at $d=6,7$. **No global optimality, no global/asymptotic upper bound, and no claim about $\Theta(C_7)$ is made.** The statement "no $M+1$ witness is reachable by at most one removal plus two additions" rules out only those local moves around the given record, not other rearrangements or larger sets.

## Artifacts

| File | Content |
|---|---|
| `script.py` | Single runnable standalone script (stdlib + numpy only; no imports from outside this directory) that recomputes the entire result and prints JSON to stdout. |
| `captured_output.txt` | Exact stdout capture of `python3 -B -W error script.py` (307,373 bytes, sha256 `16c9d2e026ed1b3e1f3c24d7105783b7fc32864424e61721e8c305cefe603ba0`). |
| `output.json` | Byte-identical copy of `captured_output.txt` (verified equal). |
| `standalone_verify.py` | Separate pure-stdlib exact zero-conflict verifier using M-bit coordinate masks (no numpy, no code from outside this directory). |
| `standalone_verifier_output.json` | Capture of `python3 -B -W error standalone_verify.py inputs/seed_d6_1109.txt inputs/seed_d7_3686.txt`; `all_pass: true`. |
| `inputs/seed_d6_1109.txt`, `inputs/seed_d7_3686.txt` | Verbatim copies of `../data/` staged records; sha256 below equals the staged originals. |
| `submission.json` | Machine-readable evidence-contract record. |

**Exact commands used (from this directory):**
```bash
export CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1
python3 -B -W error script.py > captured_output.txt
cp captured_output.txt output.json
python3 -B -W error standalone_verify.py inputs/seed_d6_1109.txt inputs/seed_d7_3686.txt > standalone_verifier_output.json
```
No `__pycache__`, `.pyc`, compiled binaries, or new witness files were produced; the script took 10.9 s wall (both cases) on CPU.

## Inputs and exact zero-conflict verification (standalone bitmask verifier)

| d | M | file sha256 | parsed | unique | duplicates | out-of-range | conflicting pairs | rate $M^{1/d}$ | pass |
|---:|---:|---|---:|---:|---:|---:|---:|---:|:---:|
| 6 | 1109 | `57cf1b4d244de1117ba5e1c46ac1ced2e839175d3ebd29dd2f623a719681e714` | 1109 | 1109 | 0 | 0 | **0** | 3.217278013254208 | **true** |
| 7 | 3686 | `a03c223141d149a98af5b91ca3cd2061d6bf6688b0fcc9c0dfd68a8175f80c9a` | 3686 | 3686 | 0 | 0 | **0** | 3.2322720320894334 | **true** |

The rate column is a floating-point display only; every combinatorial fact is integer arithmetic. For each listed point $i$, the verifier builds M-bit masks `masks[j][a]` = listed points whose $j$-th coordinate is $a$, then computes
`popcount( AND_j (masks[j][p_j-1] | masks[j][p_j] | masks[j][p_j+1]) , without bit i )`. Its sum over $i$ is twice the number of conflicting pairs. Both records have **conflicting_pairs = 0** and internal conflict degree **0 for every codeword**.

## Method

Conflict graph on $\mathbb{Z}_7^d$ ($N=7^d$): distinct $u,v$ are adjacent (conflict) iff $(u_j-v_j)\bmod 7\in\{0,1,6\}$ for all $j$; the closed neighbourhood of a vertex has size $3^d$. For the chosen set $I$ and every outside vertex $w$, $d(w)=|N(w)\cap I|$.

Three independent exact degree engines are computed and compared on **all $N$ vertices**:

1. **M-bit bitset engine (primary).** Python-int coordinate masks over $I$; for every outside vertex $w$, `AND_j (masks[j][w_j-1] | masks[j][w_j] | masks[j][w_j+1])` has popcount exactly $d(w)$. This is literally the bitset definition of the conflict degree, and the single set bit of a degree-1 mask identifies the unique conflicting codeword.
2. **Box tensor contraction.** An `int32` indicator array of shape $(7,)^d$ is contracted with the 3-value cyclic box along each axis via `numpy.roll`; inside-vertex values are 1 (self only), outside values are $d(w)$.
3. **Offset-incidence + `np.bincount`.** For every codeword, its $3^d$ closed-neighbourhood flat indices are accumulated; the resulting count array must equal the box tensor array entrywise.

Pair compatibility and post-swap free-vertex tests use **N-bit Python-int closed-neighbourhood masks** over the full universe $\mathbb{Z}_7^d$ (built with `numpy.packbits`; bit ordering spot-checked) and membership bit tests. No floating point enters any count.

## Results — d=6, `seed_d6_1109.txt` (M=1109, N=117649)

### (a) Outside conflict-degree histogram and internal/private degrees

Outside vertices: **116,540** (= 117,649 − 1,109). Full histogram (keys are $d(v)$; zero entries retained for completeness):

| d(v) | 0 | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 | 11 | 12 | 13 | 14 | 15 | 16 | 17 | 18 | 19 | 20 | 21 |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| count | **0** | **620** | 1299 | 6427 | 14014 | 18084 | 20816 | 17377 | 10304 | 5818 | 5703 | 5439 | 3987 | 3272 | 1861 | 978 | 292 | 144 | 41 | 56 | 5 | 3 |

- Free vertices ($d=0$): **0**. Minimum outside degree **1**, maximum **21**.
- $\sum_{v\notin I} d(v) = 807{,}352 = 1109\cdot(3^6-1) = 1109\cdot728$ (incidence identity holds exactly).
- Histogram total $=116{,}540 = N-M$; mean outside degree $=6.927681482752703$ (display only).
- **Internal degree for every $v\in I$: 0** (histogram `{0: 1109}`, max 0, sum 0; bitmask closed popcount including self is 1 for every codeword).
- **Private candidates** (outside vertices whose unique conflict is $v$): total **620**, exactly the 620 outside vertices with $d=1$; each such vertex's conflict mask has a single set bit.

Per-$v$ private-candidate-count distribution:

| private candidates of $v$ | 0 | 1 | 2 |
|---|---:|---:|---:|
| number of $v\in I$ | **491** | **616** | **2** |

Max private candidates per $v$ = **2**; 618 codewords have at least one. The two codewords with two private candidates (all private lists are in `output.json` under `cases.d6.private_candidates.per_vertex`):

| v_index | $v\in I$ | private candidates (outside) |
|---:|---|---|
| 732 | (4, 3, 6, 4, 1, 6) | (4, 3, 6, 4, 1, 0) [flat 76692], (5, 3, 6, 4, 2, 0) [flat 93506] |
| 838 | (5, 1, 4, 3, 6, 6) | (5, 0, 5, 3, 6, 0) [flat 85939], (5, 1, 4, 3, 6, 0) [flat 87997] |

(The `flat` index is $\sum_j p_j 7^{d-1-j}$.)

### (b) 1-for-1 swaps and free vertices after a swap

An ordered pair $(v,w)$, $v\in I$, $w\notin I$, is a valid 1-for-1 swap iff $N(w)\cap I\subseteq\{v\}$.

- **Total valid $(v,w)$ pairs: 620** (all from the 620 degree-1 private candidates, one swap each; 0 swaps involving a $d=0$ vertex because there are none).
- Distinct $w$ participating: **620**; distinct resulting independent sets: **620**.
- For every one of the 620 swaps, the updated degree of every vertex outside $I'=I\setminus\{v\}\cup\{w\}$ was computed (degree update $d'(x)=d(x)-\mathbf1[x\sim v]+\mathbf1[x\sim w]$, with $d'(v)=\mathbf1[v\sim w]$, tested via the N-bit neighbourhood mask of $w$). **Free vertices after swap histogram: `{0: 620}`** — max free vertices after any swap is **0**, and **0 swaps leave any free vertex**.
- Consequently no 1-for-1 swap can be followed by adding another vertex to reach size 1110. This is consistent with the fact that the only two private pairs in the table above conflict with each other (see (c)).

### (c) 1-for-2 improvements

For $v\in I$, $C_v=\{w\notin I: N(w)\cap I\subseteq\{v\}\}$ = private candidates of $v$ (plus any $d=0$ free vertices; none exist). Candidate-set size distribution equals the private histogram above: 491 sets of size 0, 616 of size 1, **2 of size 2**.

- Total unordered candidate pairs $\sum_v \binom{|C_v|}{2}$: **2**.
- Pairs that are mutually non-conflicting (bitmask test, `w_b` not in closed neighbourhood mask of `w_a`): **0**.
- Both candidate pairs are conflicting:
  - $v=(4,3,6,4,1,6)$: (4,3,6,4,1,0) conflicts with (5,3,6,4,2,0);
  - $v=(5,1,4,3,6,6)$: (5,0,5,3,6,0) conflicts with (5,1,4,3,6,0).

**Conclusion for d=6:** there is **no** independent set of size 1110 obtained by at most one removal plus two additions from this record: no free vertex exists (0-removal + 1-addition impossible), no 1-for-1 swap unlocks a free vertex, and no non-conflicting candidate pair exists for 1-removal + 2-additions. No new witness was found or written. This is a local obstruction only; it does **not** prove $\alpha(C_7^{\boxtimes 6})=1109$.

## Results — d=7, `seed_d7_3686.txt` (M=3686, N=823543)

### (a) Outside histogram and internal/private degrees

Outside vertices: **819,857** (= 823,543 − 3,686). Full histogram:

| d(v) | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 | 11 | 12 | 13 | 14 | 15 | 16 | 17 | 18 | 19 | 20 | 21 |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| count | **1261** | 10278 | 19721 | 44575 | 52822 | 87113 | 53127 | 89219 | 29338 | 103073 | 37458 | 107083 | 24561 | 66897 | 20592 | 23296 | 5962 | 15724 | 4173 | 4927 | 7423 |

| d(v) | 22 | 23 | 24 | 25 | 26 | 27 | 28 | 29 | 30 | 31 | 32 | 33 | 34 | 35 | 36 | 37 | 38 | 39 | 40 | 41 | 42 | 43 |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| count | 1950 | 1534 | 3135 | 1395 | 677 | 1022 | 592 | 241 | 318 | 178 | 86 | 40 | 10 | 43 | 10 | 0 | 0 | 0 | 1 | 0 | 1 | 1 |

- Free vertices ($d=0$): **0**; minimum outside degree **1**, maximum **43**. Zero entries at 37, 38, 39, 41 are listed because the histogram covers every integer from 0 to max.
- $\sum_{v\notin I} d(v) = 8{,}057{,}596 = 3686\cdot(3^7-1) = 3686\cdot2186$; histogram total $=819{,}857=N-M$; mean outside degree $=9.828050501489894$ (display only).
- **Internal degree for every $v\in I$: 0** (histogram `{0: 3686}`, max 0; bitmask closed popcount including self is 1 for every codeword).
- **Private candidates total: 1261**, exactly the outside degree-1 count; each degree-1 conflict mask has one set bit.

Per-$v$ private-candidate-count distribution: **2429** codewords with 0, **1253** with 1, **4** with 2 (total 1261; max 2). The four codewords with two private candidates and their pair checks are:

| v_index | $v\in I$ | private candidates (outside) | mutually non-conflicting? |
|---:|---|---|---|
| 2785 | (5,1,4,3,6,4,0) | (5,0,5,3,6,3,0), (5,1,4,3,6,3,0) | no |
| 2786 | (5,1,4,3,6,6,1) | (5,0,5,3,6,6,2), (5,1,4,3,6,6,2) | no |
| 2939 | (5,3,6,4,2,3,0) | (4,3,6,4,1,3,0), (4,3,6,4,1,4,0) | no |
| 2940 | (5,3,6,4,2,6,2) | (4,3,6,4,1,6,1), (4,3,6,4,1,6,2) | no |

### (b) 1-for-1 swaps and free vertices after a swap

- **Total valid $(v,w)$ pairs: 1261** (all from the 1261 degree-1 private candidates).
- Distinct $w$ participating: 1261; distinct resulting sets: 1261.
- **Free vertices after swap histogram: `{0: 1261}`**; max free vertices after any swap **0**; **0 swaps unlock a free vertex**.

### (c) 1-for-2 improvements

- Candidate-set sizes: 2429 sets of size 0, 1253 of size 1, 4 of size 2; total unordered candidate pairs = **4**.
- Non-conflicting candidate pairs = **0** (all four listed pairs conflict).
- Hence no 1-removal + 2-addition witness of size 3687.

**Conclusion for d=7:** $M=3687$ is **not** reachable from this record by at most one removal plus two additions; no new witness found or written.

## Independent cross-checks recorded in `output.json`

For **both** $d=6$ and $d=7$:
- M-bit bitset degree engine vs int32 box-sum engine: **0 mismatches over all $N$ vertices** (`bitset_engine_vs_boxsum_engine_mismatches: 0`).
- Offset-incidence `bincount` vs box-sum: **equal over all $N$ vertices** (`offset_bincount_engine_equals_boxsum_engine: true`).
- Histogram total equals $N-M$; incidence sum equals $M(3^d-1)$.
- Every degree-1 outside vertex has a single set bit in its conflict mask; private candidate total equals the degree-1 count; inside closed popcount including self is 1 for every codeword, so internal degree is 0.
- Pair/swap bitmask tests use N-bit masks over the full universe and are independent of the degree engines; bit ordering of the packed N-bit masks was spot-checked on vertices `0`, `N-1`, `N//2`.
- `output.json` is byte-identical to `captured_output.txt` (sha256 `16c9d2e026ed1b3e1f3c24d7105783b7fc32864424e61721e8c305cefe603ba0`).

## What was verified, what was killed, and loose ends

**Exactly verified (computer-assisted, exact integer arithmetic):** the zero-conflict status of both seeds; every entry of the two outside degree histograms; all internal degrees 0; the private-candidate distributions; the 620 / 1261 valid 1-for-1 swaps; that none of those swaps unlocks a free vertex; and that the only 2 / 4 candidate pairs for 1-for-2 improvement are conflicting. Therefore $M=1110$ (d=6) and $M=3687$ (d=7) are **not reachable by ≤1 removal + 2 additions** from these records.

**Killed locally:** direct free-vertex addition, 1-for-1 swap followed by free addition, and 1-for-2 replacement at both records. No new witness files were created because no improvement exists in these local move classes.

**Not claimed / loose ends:** no global optimality of 1109 or 3686; no upper bound on $\alpha(C_7^{\boxtimes d})$ or $\Theta(C_7)$; larger coordinated moves (e.g. 2-for-3, $k$-for-$(k+1)$ with $k\ge2$) were not tested; a size-1110 independent set could exist elsewhere in $\mathbb{Z}_7^6$ without being within one removal plus two additions of this record. The rate $M^{1/d}$ values are floating-point display quantities only.

**Prior-art context (read-only search):** related exhaustive local-jamming diagnostics exist in the repo (e.g. `research/05_exact_theta_stages/stage28_direct_c7_attack/cycle3/` reports 0 free holes and 0 1-for-2 swaps for the product $367\times367\times33$ in $\mathbb{Z}_{14}^{13}$, and `stage38_full_frontier_attack/phase1_doors/D3_GROWING_BLOCK_AND_APERIODIC_PRIMAL.md` reports 0 remaining 1-for-1 swaps for its $d=5$ `B5` record). By contrast, the decorated $d=6$ $F_7^6$ record here is **not** 1-swap rigid (620 valid 1-for-1 swaps) and the $d=7$ record has 1261, yet both are locally jammed at the 1-for-2 / swap-unlocks-free level with zero free vertices. No prior work in this repository was found that states these exact $d=6$ / $d=7$ $F_7^d$ histograms or local-move counts; the FTS archive search helper is hard-coded to `/home/callard/shannon` and unavailable in this macOS checkout, so the prior-art check was done with targeted repository text search.
