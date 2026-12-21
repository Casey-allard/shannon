# p4-w05 — exact verification of d=8 secondary record witnesses

**Agent:** `p4-w05` (Pod 4, `pod4_witness`)
**Status:** `computer-assisted (exact arithmetic)`
**Candidate?** No. `is_candidate: false`, `gate_passed: false`. This is exact
finite lower-record verification, not an upper-bound engine; **no asymptotic
upper bound is claimed or supported by this work.**

## Claim

Each of the five staged d=8 coordinate files is an exact independent set in
$C_7^{\boxtimes 8}$ with the verified size below (arity 8, all coordinates in
$\{0,\dots,6\}$, no duplicates, zero conflicting pairs). The `d8_quotient_10633`
file is byte-identical to the prior campaign's `checks/d8_M10633.txt`, and its
10633 points form exactly 217 cosets of the 49-element subspace
$H=\langle v_1,v_2\rangle$, so the prior "217 cosets, M=10633, 0 conflicts"
claim is consistent with independent coordinate verification.

## Exact criterion and method

Coordinates are elements of $\mathbb{Z}_7^8$. A pair of distinct vertices
$u,v$ conflicts iff for every coordinate $j$,
$(u_j-v_j)\bmod 7\in\{-1,0,1\}$; allowed differences per coordinate are
$\{2,3,4,5\}$. `script.py` parses each line with exactly 8 integers, checks
range $0\le x\le 6$, counts duplicates, and counts all conflicting unordered
pairs using Python arbitrary-precision integer bitmasks: for each coordinate
$j$ and value $a$, `B[j][a]` marks all vertices having coordinate $j$ equal
to $a$; a vertex's conflict mask is
$\bigcap_j (B[j][(u_j-1)\bmod7]\mid B[j][u_j]\mid B[j][(u_j+1)\bmod7])$
minus the vertex itself. This is exact integer arithmetic (no tolerance, no
randomness, no floating point in any pass/fail test). Only the displayed
eighth-root rates $M^{1/8}$ are IEEE-754 floating-point evaluations of the
exact integer $M$.

## Target witnesses (all copied verbatim into `witnesses/`)

All files: arity errors 0, out-of-range coordinates 0, duplicates 0,
conflicting pairs 0, **pass = true**.

| label | M | duplicates | out-of-range | conflicting pairs | rate $M^{1/8}$ | sha256 of exact input |
|---|---:|---:|---:|---:|---:|---|
| `d8_quotient_10633` | 10633 | 0 | 0 | 0 | 3.1866324677384887 | `8b7e0a13868f065260fcbe9ac6d18c64986e728026f478530f2239c0dda6e2c0` |
| `d8_chiral_10290` | 10290 | 0 | 0 | 0 | 3.173598058980907 | `6ceb6dbdf94d29b4184a74605d8d68a32d726af5597cb32f0e5f0ae7ae0477ab` |
| `d8_top5404_9996` | 9996 | 0 | 0 | 0 | 3.162119518608522 | `431005fb29a0c17de54f6a221bdcec4032cceeb121cce9692912d6d46d9b36fe` |
| `d8_func_9009` | 9009 | 0 | 0 | 0 | 3.12129325136598 | `0f43667b4fe3abbc984746ab8068250a384b99df885868838ec051ca6a7df195` |
| `d8_func_probe_8060` | 8060 | 0 | 0 | 0 | 3.078164889862775 | `be8b22a35811887176cbffb901a069096e7f124e8f2130e008db4b9009850180` |

Exact finite consequences: $\alpha(C_7^{\boxtimes 8})\ge 10633,10290,9996,9009,8060$
respectively (the five records are nested only by value, not claimed as subsets).
This is `computer-assisted (exact arithmetic)` evidence; it is not an
asymptotic upper bound and does not claim to move the certified corridor.

### Provenance of the five staged files

All five copies are byte-identical (`cmp`) to the staged Pod-4 `../data/` files
and to these pre-existing repository files:

- `d8_quotient_10633.txt` ← `research/08_open_exploration/2026-12-19_discrete-torsion-flux-lp/checks/d8_M10633.txt`
- `d8_chiral_10290.txt` ← `research/04_specialized_attacks/asymptotic_dual_attack/track2_lb/witness_chiral_d8.txt`
- `d8_top5404_9996.txt` ← `research/08_open_exploration/2026-12-19_d8-chiral-functional-and-bethe-entropy/checks/d8_top5404_M9996.txt`
- `d8_func_9009.txt` ← `research/08_open_exploration/2026-12-19_d8-chiral-functional-and-bethe-entropy/checks/d8_func_cpu_M9009.txt`
- `d8_func_probe_8060.txt` ← `research/08_open_exploration/2026-12-19_d8-chiral-functional-and-bethe-entropy/checks/d8_func_cpu_probe_M8060.txt`

## Prior |H|=49 linear-quotient claim: consistent

Read-only inspected:

- `research/08_open_exploration/2026-12-19_discrete-torsion-flux-lp/README.md`
  (final archived best statement at lines 11–14 and first push at lines 55–62:
  217 cosets, |H|=49, M=10633, 0 conflicts, 0 duplicates);
- `.../checks/d8_M10633_verification.json` (d=8, M=10633, unique=10633,
  duplicates=0, conflicts=0, pass=true; copied to `witnesses/prior/`);
- `.../results/best_d8_h49_cosets.txt` (copied to `witnesses/prior/`).

Exact findings:

1. **Byte identity:** sha256 of `witnesses/d8_quotient_10633.txt` equals that of
   the prior `checks/d8_M10633.txt`:
   `8b7e0a13868f065260fcbe9ac6d18c64986e728026f478530f2239c0dda6e2c0`.
2. **Independent verification matches prior JSON:** M=10633, unique=10633,
   duplicates=0, out-of-range=0, conflicting pairs=0, pass=true. All fields of
   `d8_M10633_verification.json` match the independent result.
3. **Subspace H:** header of `best_d8_h49_cosets.txt` gives
   `v1=[0,6,0,6,0,2,0,6]`, `v2=[0,6,0,5,0,1,0,1]`. The 49 linear combinations
   $a v_1+b v_2$ ($a,b\in\mathbb{F}_7$) are distinct, contain zero, and no
   nonzero combination lies in $\{-1,0,1\}^8$ (0 bad elements), so this is a
   valid order-49 quotient subspace.
4. **Direct H-invariance and coset count:** the 10633-point set is closed under
   translation by both `v1` and `v2`; explicit enumeration of H-orbits on the
   set gives exactly **217** orbits, every orbit has size 49, and
   $217\times49=10633$.
5. **Bookkeeping caveat (not a contradiction):** the current
   `results/best_d8_h49_cosets.txt` stores only the earlier **215-coset
   baseline** (header `deg=3320 K=215 M=10535`, 215 ids), not the final
   217-coset list. The final 217-coset coordinates live in
   `checks/d8_M10633.txt`, byte-identical to our staged target. As an extra
   exact check, `script.py` independently unwraps those 215 cosets with the
   documented parity-check/representative convention and verifies M=10535,
   0 duplicates, 0 conflicts, pass=true. Thus both the baseline file and the
   final archived witness are internally exact; only the `results/` filename
   was not refreshed to the 217-coset version.
6. **Verdict:** `prior_claim_consistent = true` (all 12 consistency checks in
   `output.json` under `prior_linear_quotient_claim.consistency_checks`).
   The prior claim's stated rate 3.18663247 agrees with exact
   $10633^{1/8}=3.1866324677384887$ to the shown rounding.

## Additional explicit d=8 coordinate files found in repo (verified)

A read-only repo scan (`find research -type f ...`) found the following
additional files containing explicit $\mathbb{Z}_7^8$ coordinate lists.
Copies are verbatim (`cmp`) in `witnesses/extra/`. All have arity 8, range
0..6, 0 duplicates, 0 conflicts, **pass=true** under the same exact verifier.

| label | source path | format | M | conflicting pairs | rate | sha256 |
|---|---|---|---:|---:|---:|---|
| stage12 M11319 | `research/02_discovery_stages/stage12/plan_a2_orbits/results/decoded_coset_d8_k3_M11319.txt` | text, 8 ints/line | 11319 | 0 | 3.2116337083297184 | `0f44977ec5dd07d7...` |
| stage12 M8849 | `research/02_discovery_stages/stage12/plan_a2_orbits/results/decoded_r2_d8_PSL2_7_8pt_s0_M8849.txt` | text, 8 ints/line | 8849 | 0 | 3.1143095275092447 | `e7503825f5a763e1...` |
| stage25 d8_h6_3x5_nonbase_12117 | `research/04_specialized_attacks/stage25_theta_c7/primal/d8_h6_3x5_nonbase_12117.json` | JSON, `vertices` | 12117 | 0 | 3.2391002416040666 | `541ef8153c9d3185...` |
| stage25 d8_column_lns_champion | `.../primal/d8_column_lns_champion.json` | JSON, `vertices` + `best_chiral` | 12117 | 0 | 3.2391002416040666 | `49239eee75719172...` |
| stage25 d8_sprint25_champion | `.../primal/d8_sprint25_champion.json` | JSON, `vertices` + `best_chiral` | 12119 | 0 | 3.2391670664444128 | `109d6bf0e40fd679...` |
| stage25 d8_venn_v2x4_12119 | `.../primal/d8_venn_v2x4_12119.json` | JSON, `vertices` | 12119 | 0 | 3.2391670664444128 | `46811fc7ddf9aafc...` |
| stage25 d8_venn_champion | `.../primal/d8_venn_champion.json` | JSON, `vertices` | 11668 | 0 | 3.223847965319395 | `b1b24277bbbec68f...` |
| stage5 WIT_STRIKE3_D8_FINAL | `research/01_spectral_and_upper_atlas/c7_frontier_v2/stage5/track1d_gpu_e8/WIT_STRIKE3_D8_FINAL_d8_sz12111.txt` | decimal integer per line, big-endian base-7 encoding of 8 coords | 12111 | 0 | 3.2388997091597522 | `eeda676803902887...` |

(Full sha256 and all fields are in `output.json`.)

Notes on these extras:

- All `d=8` and `size` JSON fields match the parsed lists; for the two
  champion files the nested `best_chiral.vertices` lists are identical to the
  top-level `vertices`.
- Canonical set duplicates among extras: `d8_h6_3x5_nonbase_12117.json` ≡
  `d8_column_lns_champion.json` (both 12117 points), and
  `d8_sprint25_champion.json` ≡ `d8_venn_v2x4_12119.json` (both 12119).
- The WIT file has 12111 decimal entries, max entry < $7^8$; decoding each as a
  big-endian base-7 8-tuple reproduces the staged
  `d8_WIT_STRIKE3_12111_coords.txt` list exactly (`decoded_equals_staged_decoded_coords=true`)
  and the decoded list verifies with 0 conflicts.
- The 12111/12119 top records overlap p4-w04's assigned lane; they are checked
  here independently as part of the "any additional explicit d8 coordinate
  file" requirement, not claimed as p4-w05 discoveries.
- `research/02_discovery_stages/stage12/plan_a2_orbits/results/decoded_coset_d8_k3_M11319.json`
  is the JSON wrapper of the verified M11319 text file (`words` list matches
  the text rows; `d=8, M=11319`).

### Other d8-named repo artifacts found but not C7^8 candidates / not explicit

- `research/02_discovery_stages/stage20/engines/witness_*c7c_d8*.json` (5
  files): explicit coordinate lists, but their `graph` field is `(C_7^c)^8` or
  `K1 x (C_7^c)^8` (complement of C7). They are not candidate independent sets
  of $C_7^{\boxtimes8}$; spot-checking them against the C7^8 rule gives many
  conflicts (e.g. `witness_c1_c7c_d8_seeded292.json` M=292 has 565 conflicting
  pairs; `witness_c2_c7c_d8_M320_lifted.json` has 724). They were not verified
  as C7^8 records because they target a different graph.
- `research/02_discovery_stages/stage23/cycle2/witness_wa_s23c2_d8_*.json`:
  sparse selection JSONs (`vertex_ids`, `total_weight`, `N`, `n_selected`)
  referring to `.spgraph` files not present in the repo; no explicit
  $\mathbb{Z}_7^8$ coordinate arrays, so not standalone verifiable here.
- `research/02_discovery_stages/stage12/plan_a2_orbits/results/{coset,free1,scan,spec}*d8*`:
  compressed coset-subspace specs (`P` and `sol` ids / group `reps`), not
  explicit full coordinate lists; the two `decoded_*` text files above were
  verified.
- `research/02_discovery_stages/stage16/wedge3_gpu/c3_*d8*.bin` and
  `research/01_spectral_and_upper_atlas/c7_frontier_v2/stage3/exp_l1/seeds/*_d8_*.json`:
  binary search state / seed-parameter dicts, not explicit coordinate witness
  lists.
- No files matched `research/02_discovery_stages/stage21/cycle2/witness_wa_c2*d8*`
  (stage21/cycle2 holds only C5/C7 d4 witnesses).

## What is proved / numerical / killed

- **Exact (computer-assisted, exact arithmetic):** all target and extra
  coordinate lists satisfy the C7^8 independence rule with the stated M,
  zero duplicates, zero conflicts; the M=10633 set is H-invariant with 217
  H-orbits of size 49; the 215-coset baseline unwraps to a valid M=10535 code;
  hashes of staged/source copies match.
- **Numerical only:** the printed real rates $M^{1/8}$ (IEEE-754 floats derived
  from exact integer M). No other numerical steps.
- **Killed/failed:** none of the assigned targets or explicit extras failed.
  The only discrepancy found is the stale 215-coset contents of
  `results/best_d8_h49_cosets.txt` versus the final 217-coset
  `checks/d8_M10633.txt`; the final claim itself is confirmed. No asymptotic
  upper bound is claimed.

## Reproduce

From this directory (`.../pod4_witness/p4-w05/`):

```bash
export CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1
python3 -B -W error script.py > captured_output.txt
cmp captured_output.txt output.json      # both are the exact printed JSON
```

`script.py` is standalone (stdio + stdlib only), deterministic, reads only
`witnesses/` inside this directory, and runs in ~12 s CPU. Expected summary:
all 5 targets pass; all 8 additional explicit coordinate files pass; prior
M10633 claim consistent=true.

## Files

- `script.py` — standalone exact verifier / prior-claim checker.
- `output.json`, `captured_output.txt` — identical captured deterministic JSON.
- `submission.json` — evidence-contract metadata.
- `witnesses/` — five target coordinate files (verbatim copies).
- `witnesses/extra/` — verified additional explicit d8 coordinate files
  (verbatim copies; WIT encoded + decoded reference).
- `witnesses/prior/` — verbatim copies of the two inspected prior check/result
  files used by `script.py`.
