# qd-p3-w03 — Round 2: non-binary outer codes beyond the 7-symbol alphabet (d=10)

**Agent:** `qd-pod3/qd-p3-w03` (Pod 3 `pod3_d10_push`, d=10).
**Write scope:** this directory only (`runs/round2/pod3_d10_push/agents/qd-p3-w03/`);
round-1 files untouched (read-only reference).
**Environment:** every run `CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.
**Status:** `computer-assisted (exact arithmetic / MILP)`. **No new record. No witness > 134,753 was found.**
Best valid d=10 witness remains **M = 134,753** (round-1 outer-code witness,
re-verified in this round; recovery/equal of prior BPZ `q2`, NOT a new record;
root 3.25802073729324 < B; 340 short of the baseline threshold 135,093).

## 1. Inputs / read-only sources

- Round-1 own witness `runs/round1/pod3_lower_bound/agents/qd-p3-w03/qd-p3-w03-discrete-d10-M134753-v1.json`
  (sha256 `18da2fd65d855f1a2b024f12d67ea45a234baed80d47d4138be338cdbfa6019e`),
  copied here as `input_M134753_w03.json` for the local analyses.
- Public baseR5 seven-family d5 gadget decoded by prior `lq-p3-w08`
  (`.../2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round1/pod3_blowup/agents/lq-p3-w08/base_gadget.json`):
  `F_B=359, F_N=322, F_A=19, F_D=26, F_O=8, F_H=8, F_V=8`.
- Round-1 own `z7lib.py` copied as `w03lib.py`; round-1 `variant_symbols.json` is a round-2 output.
- Campaign `checks/verify_lower_and_quantum.py` v1.1.0 (pinned shared verifier).

## 2. Exact commands and captured outputs

Run from this directory:

```
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error refill_134753.py
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error explore_ub_variants.py
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error variant_symbols.py
CUDA_VISIBLE_DEVICES="" EXT_MILP_SECONDS=20 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error extended_alphabet.py
CUDA_VISIBLE_DEVICES="" POOL_MILP_SECONDS=60 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error pool_variant_mwc.py
CUDA_VISIBLE_DEVICES="" SSP_MILP_SECONDS=20 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error single_symbol_pattern.py
CUDA_VISIBLE_DEVICES="" TR_CAP=40 TR_MILP_SECONDS=8 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error translate_alphabet.py
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error type_count_bound.py
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error longer_outer_codes.py
```

Default `refill_134753.py` run used `REFILL_SECONDS=8 REFILL_MILP_BITS=2000 REFILL_MILP_SECONDS=30`
(see captured stdout; 146.6 s). Shared-verifier command (from campaign root):

```
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error checks/verify_lower_and_quantum.py \
  --witness runs/round2/pod3_d10_push/agents/qd-p3-w03/input_M134753_w03.json \
  --json-out runs/round2/pod3_d10_push/agents/qd-p3-w03/shared_verifier_report_M134753_round2.json
```

Captured outputs: `*_stdout.txt`, `*.json` and the verifier report/stdout/stderr.

## 3. Results

### 3.1 Non-uniform 2-layer: exact per-coset fiber refill of M=134753 (`refill_134753.py`)

View W as first-layer coset fibers F_c over the 710 occupied cosets of Z7^5.
For each occupied coset c, `allowed(c) = Z7^5 \ union_{c' in N(c), c' != c} N(F_{c'})`;
any independent Y subset allowed(c) may replace F_c (single-coset refill).

- First-layer fiber-size histogram: `{8:335, 26:8, 341:8, 359:327, 367:32}`;
  occupied-neighbour degree histogram `{0:32, 2:2, 3:11, 4:35, 5:177, 6:250, 7:168, 8:25, 9:10}`.
- 8 distinct exact `allowed(c)` masks occur:

| allowed bits | current fiber | #cosets | best found | how | gain |
|---:|---:|---:|---:|---|---:|
| 16 | 8 | 290 | 8 | exact MILP status 0 | 0 |
| 15013 | 359 | 254 | 359 | greedy+LNS (open) | 0 found |
| 14123 | 359 | 73 | 359 | greedy+LNS (open) | 0 found |
| 16807 | 367 | 32 | 367 | greedy+LNS (open) | 0 found |
| 8 | 8 | 26 | 8 | exact MILP status 0 | 0 |
| 8 | 8 | 19 | 8 | exact MILP status 0 | 0 |
| 11619 | 341 | 8 | 341 | greedy+LNS (open) | 0 found |
| 43 | 26 | 8 | 26 | exact MILP status 0 | 0 |

**No single-coset refill improves M=134753.** Four small masks are exact; the
four large masks are only heuristic (greedy/LNS 8 s each) and remain open
(e.g. the allowed=16807 / fiber=367 mask would need an independent set of size
≥368 in C7^5 to gain, i.e. a d5 record).

### 3.2 Variant inner symbols beyond the seven families

`explore_ub_variants.py` (-> `explore_ub_variants.json`): `U_B = Z7^5 \ N(F_B)`
has 16 points; it has exactly **108** independent 8-sets (maximum size), all
compatible with B. Their exact compatibility signatures with the seven base
families: 106 are compatible with B and N only (O-type), 1 with B,N,A (this is
H, index 73), 1 with B,N,D (this is V, index 16); O is index 63.

`variant_symbols.py` (-> `variant_symbols.json`):
- Part A: all 4608 independent subsets of U_B fall into only 4 compatibility
  signatures: B+N max size 8 (106 max sets), B+N+A max 8 (H), B+N+D max 8 (V),
  and empty. No new signature thus no new single-symbol value inside U_B
  beyond O,H,V (same compatibility pattern, same size).
- Part B: for all 32 subsets T of {A,D,O,H,V}, exact MILP maximum independent
  sets W subset U_N compatible with N and T. Selected results:
  `T=-: allowed 104 alpha 45; T=A: 54/26; T=D: 39/19; T=O: 32/14; T=H: 38/19;
  T=V: 52/26; T=A+O: 18/11; T=O+H: 11/5; T=O+V: 23/12; T=D+O: 6/3;
  T=H+V: 8/2; T=A+O+V: 15/11; T=D+O+H: 3/3; T=O+H+V: 8/2` (full table in JSON).
  This yields **13 distinct new candidate inner sets** (including alternative
  45/26/19/14/12/11/5/3/2-point sets, none equal to a union of base families).

### 3.3 Exact outer codes over extended alphabets (`extended_alphabet.py`, `pool_variant_mwc.py`)

Length-2 outer-code MWC over base7 + new variant symbols (weights |S_u||S_v|,
exact pair-separation rules; HiGHS `mip_rel_gap=0`):

- **E1** base7 + each one of the 13 variants (q=8): all 13 gave **M=134,753**, status 0 Optimal.
- **E2** base7 + every pair of the 13 variants (78 alphabets, q=9): all gave **M=134,753**, status 0 Optimal.
- **Full pool** base7 + all 13 variants (q=20, 400 ordered-pair vertices;
  `pool_variant_mwc.py`): **M=134,753, status 0 Optimal** (5.8 s), twice
  (pool_all and pool_new, both q=20). Blocks attained e.g.
  `(B,B),(N,H),(A,V),(D,H),(H,A),(V,N),(V,D)`.

**Exact ceiling:** over the 20-symbol alphabet `A7 ∪ {13 variant symbols}` the
length-2 outer-code maximum is exactly **134,753**. Adding any one or any pair
of those variants does not improve it.

### 3.4 Exhaustive single-new-symbol signature test (`single_symbol_pattern.py`)

For fixed base alphabet A7, the optimum over `A7 ∪ {W}` depends on W only via
`(|W|, pattern(W))` where `pattern(W)[b]=1` iff `W perp F_b`. We enumerated
this signature for:

- all `7 * 16807 = 117,649` translates `F_a + delta` (via exact FFT conflict
  masks cross-checked against direct grids);
- all 13 Part-B variant symbols;
- all 108 maximum 8-sets in U_B.

Only **94 distinct (size, pattern) keys** occur. For every key the exact
8-symbol MWC (q=8, 64 pair vertices) was solved: **all 94 status 0 Optimal,
all M = 134,753**. Hence **no single new inner set** from these collections
(every coset translate of the base families, every Part-B variant, every
maximum U_B 8-set) can improve the 7-symbol outer code when added alone.
(Improvement would need at least two new symbols interacting non-trivially.)

### 3.5 Coset-translate alphabets A_delta = base7 ∪ (base7+delta) (`translate_alphabet.py`)

For 40 shifts (16 structured: 0, unit vectors/sums, Gao shift, diagonal,
(3,3,3,3,3), etc. + 24 random), q=14, 196 ordered-pair vertices; exact FFT
compatibility masks; HiGHS MILP with 8 s time limit per shift.

- Best M found: **134,753** (no improvement).
- **2 shifts solved Optimal (status 0)**: delta=(0,0,0,0,0) -> M=134,753 and
  delta=(3,3,3,3,3) -> M=134,753. For those two alphabets 134,753 is the
  exact maximum.
- The other 38 shifts hit the 8 s time limit (status 1); valid incumbent
  distribution: `{134689: 17, 134753: 13, 128881: 8, 130148: 1, 134033: 1}`;
  all incumbents are valid separated block sets (checked).
- Therefore no improvement was found in the sampled 40 coset-translate
  alphabets; only two shifts have proven exact ceilings. A full 16,807-shift
  sweep is not completed.

### 3.6 Aggregated type-count relaxation for general non-uniform 2-layer designs (`type_count_bound.py`)

Model: each first-layer coset is assigned at most one fiber type from a finite
pool P; let n_t = number of cosets with fiber S_t. For every clique Q of the
incompatibility graph on P, `sum_{t in Q} n_t <= alpha(C7^5)` is necessary
(union of the corresponding coset classes is an independent set of C7^5).
Maximizing `sum n_t |S_t|` gives an LP/ILP relaxation upper bound for **all
non-uniform 2-layer designs whose fibers belong to P**.

Maximal-clique enumeration + LP/MILP results (`theta(C7)=3.317667207394`,
`theta(C7)^5 = 401.9427`, floor 401):

| pool | A | LP bound | ILP bound (HiGHS status 0) |
|---|---:|---:|---:|
| base7 | 367 | 136,157 | 136,153 |
| base7 | 401 | 148,771 | 148,767 |
| ext20 (base7+13 variants) | 367 | 136,157 | 136,153 |
| base7 + 108 U_B variants (q=115) | 367 | 136,157 | 136,153 |
| any of the above | 401 | 148,771 | 148,767 |

(The three pools give the same bound because the variant symbols fit into the
same incompatibility pattern.) A=367 is the best known empirical d5 maximum
(not a proven global optimum); A=401 is the rigorous Lovasz-theta ceiling.
**Interpretation:** with A=367 the aggregated relaxation allows up to 136,153
> 135,093, so this relaxation does not rule out reaching the baseline; it is
also loose by ~1400 above the actual outer-code optimum 134,753. The
relaxation is conditional on fiber types from the pool and on alpha(C7^5)≤367.
No 16807-coset assignment MILP over these types was solved.

### 3.7 Longer outer codes / other factorisations (`longer_outer_codes.py`)

- Exact MILP: **alpha(C7^2) = 10** (49 vertices, 196 edges, status 0).
- Best-known codes per factor: d1=3, d2=10, d3=33 (lower bound; MILP for d3
  time-limited at 180 s with incumbent 33, not proven optimal), d4=108,
  d5=367, d6=1120, d7=3686, d8=12143.
- DP over integer partitions of 10: maximum pure-product size = **134,689**
  at partition **5+5**; all other partitions are smaller
  (e.g. 5+3+2: 121,110; 4+3+3: 117,612; 8+2: 121,430; 7+3: 121,638;
  6+4: 120,960). So no pure-product length>2 factorisation with known inner
  codes reaches even 134,753.
- Length-5 outer code over Z7^2 inner packs: every two distinct maximum
  (size-10) independent sets of C7^2 are incompatible (their union would be
  independent of size 20 > alpha=10), so an outer code using only maximum-size
  inner symbols has at most one codeword (M ≤ 10^5). Mixed smaller inner
  sets were not exhaustively optimised; they would need to beat the pure
  product 100,000 by >34% to approach 134,753, and >35% to beat the baseline.

### 3.8 Verification of best witness (unchanged)

Pinned verifier on `input_M134753_w03.json`:
`ok=true`, `checked=1, passed=1, failed=0, accepted_as_certificate=1`,
`status=verified`, both exact methods (`bigint_grid_shifted_union`,
`direct_bucketed_cyclic_chebyshev`) clean; `beats_certified_baseline=false`,
`minimal_integer_M_to_beat_baseline=135093`, `root_M=3.25802073729324`.
Report: `shared_verifier_report_M134753_round2.json` (also round-1 report in
round-1 directory).

**No witness > 134,753 was found in round 2; nothing new was submitted to the
pinned verifier as a record.**

## 4. Honest limitations / open items

1. No new d10 record; global optimum not approached; the round-1 retraction
   (.M135002/.M135036 invalid mask-bug artifacts) is not repeated here and no
   invalid artifact is in this directory.
2. Ceilings are exact only for the stated finite alphabets:
   - 134,753 for base7 + all 13 Part-B variants (q=20) and for every
     single-additional-symbol alphabet in section 3.4;
   - two coset-translate shifts (delta=0, (3,3,3,3,3)) have exact q=14 optimum
     134,753; the other 38 sampled shifts are time-limited;
   - E1/E2 (q=8/9) exact all 134,753.
3. Section 3.1 large-mask refill results (allowed 15013/14123/16807/11619) are
   heuristic only (greedy+LNS); exact optima remain open. No multi-coset
   destroy-and-repair or full MILP over cosets was attempted here.
4. Section 3.6 type-count ILP is a relaxation: its count profile need not be
   geometrically realizable; A=367 is empirical (not proven); A=401 theta
   ceiling gives weaker bound. It does not prove impossibility of ≥135,093.
5. Section 3.7 alpha(C7^3)=33 is not proven optimal here (MILP time-limited);
   pure-product bounds use best-known inner codes, not proven maxima.
6. New inner sets from arbitrary nonlinear codes of Z7^5 not tied to base
   families/U_B/U_N were not enumerated; only base-family translates,
   U_B/U_N variants, and all single-symbol signature classes were tested.
7. No new witness >134,753 was found, so no new-record message was sent.

## 5. Files (sha256 in `hashes.txt`)

Scripts: `w03lib.py`, `refill_134753.py`, `explore_ub_variants.py`,
`variant_symbols.py`, `extended_alphabet.py`, `pool_variant_mwc.py`,
`single_symbol_pattern.py`, `translate_alphabet.py`, `type_count_bound.py`,
`longer_outer_codes.py`.
Outputs: `refill_134753.json`, `explore_ub_variants.json`,
`variant_symbols.json`, `extended_alphabet.json`, `pool_variant_mwc.json`,
`single_symbol_pattern.json`, `translate_alphabet.json`,
`type_count_bound.json`, `longer_outer_codes.json`,
`shared_verifier_report_M134753_round2.json`, `input_M134753_w03.json`,
`*_stdout.txt`, `shared_verifier_stdout_round2.txt`,
`shared_verifier_stderr_round2.txt`, `submission.json`, this README, `hashes.txt`.
