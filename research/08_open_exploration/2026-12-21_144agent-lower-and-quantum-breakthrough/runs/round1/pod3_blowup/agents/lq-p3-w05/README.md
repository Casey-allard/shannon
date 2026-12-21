# lq-p3-w05 — BMRST subgroup / linear-code / coset-union blow-up

Timeline tree `tree-cf3b9aaf4be9b9c1`; tasks `lq-pod3`; shared task `task-24`.
Pod 3 (composition / blow-up / asymptotic lift engine), Round 1.

## Result in one line

All maximal independent F_7-linear subgroup codes in `D=4..12` were constructed
and verified exactly; the best root is the **BMRST code `343 = 7^3` in `D=5`
with root `343^{1/5} = 3.214095849716039`**, strictly below the certified
baseline `3.2588407547461085` (exact integer comparison). A coset union of
`H = K5 x {0}` in `D=6` reaches `M = 1029 = 3*343` (root `3.177380523663`),
also below baseline. This is a clean **kill record** for the linear-subgroup
and explored coset-union families.

## What was done (exact, no floats for claims)

1. **Explicit BMRST subgroup `K5`.** Found and verified a 3-dimensional
   F_7-subspace of `F_7^5` of size `343` avoiding `{0,±1}^5 \ {0}`:
   ```
   G_K5 = [[1,0,0,4,3],
           [0,1,0,2,6],
           [0,0,1,2,1]]      (RREF over F_7)
   ```
   Exact enumeration of all `7^3 = 343` codewords: every nonzero codeword has a
   coordinate in `{2,3,4,5}` (cyclic distance >= 2 from 0); minimum over nonzero
   codewords of the max cyclic coordinate distance is exactly `2`.
   A 1-dimensional block `K2 = [[1,5]]` in `D=2` (size `7`) is also exact.

2. **Maximum-k independent linear codes for `D=4..12`.** Direct sums of `K5`
   and `K2` (plus trailing zero coordinates) achieve
   `k = floor(log_7(vartheta(C7)^D))`, which is optimal for every `D` because
   `alpha(C7^{⊠D}) <= vartheta(C7)^D` and `7^k <= alpha`. Hence no larger
   independent subgroup can exist in this range. Every code was verified by
   exact enumeration of all `7^k` codewords (up to `7^7 = 823543`).

   | D | k | M=7^k | root | beats baseline? |
   |---:|---:|---:|---:|:---|
   | 4 | 2 | 49 | 2.645751311064591 | no |
   | 5 | 3 | **343** | **3.214095849716039** | no (max linear rate) |
   | 6 | 3 | 343 | 2.645751311064591 | no |
   | 7 | 4 | 2401 | 3.040277081828705 | no |
   | 8 | 4 | 2401 | 2.645751311064591 | no |
   | 9 | 5 | 16807 | 2.947806085736723 | no |
   | 10 | 6 | 117649 | 3.214095849716039 | no |
   | 11 | 6 | 117649 | 2.890430739558957 | no |
   | 12 | 7 | 823543 | 3.111529026038391 | no |

   Exact baseline test for the best linear code: `343 * 10^80 <
   32588407547461085^5` (equivalently `343 < baseline^5`, and baseline^5 lies
   between the integers 367 and 368). Exact `k_max` floors from
   `vartheta(C7)^D` are in `results.json`.

3. **Coset unions `U_C = union_{c in C}(c+H)`.** For independent `H` of
   dimension `k`, `U_C` is independent iff `C` is independent in the quotient
   Cayley graph on `F_7^{D-k}` with connection set `S = pi(B_D) \ {0}`,
   `B_D={0,1,6}^D`, `pi` the canonical quotient map. Quotient graph degrees and
   vartheta-based `alpha` upper bounds are recorded in `quotient_stats.json`.
   - `D=5, k=2` (prefix of `K5`): **exact** maximum independent set of the
     343-vertex quotient is `alpha = 7` (bitset branch-and-bound, 56,447 nodes,
     7.7 s), giving `M = 49*7 = 343` — recovers BMRST, no growth.
   - `D=6, k=3`, `H = K5 x {0}`: heuristic MIS found `|C| = 3` cosets, giving
     `M = 343*3 = 1029`. This is **optimal for this H** because
     `floor(vartheta^6 / 343) = floor(1333/343) = 3`. Explicit witness
     `lq-p3-w05-coset-union-d6-M1029-v1.json` verified by both the big-int
     bitmask method and the direct cyclic Chebyshev check. Root
     `3.177380523663` < baseline; d=6 baseline threshold is `1198`, so no
     certified improvement.
   - Other `D=5..10` canonical-prefix quotients: degree/alpha-bound table
     written; the time-budgeted MIS heuristic did not find any set above
     `7^k` that beats baseline. No claim is made beyond what is on disk.

4. **BMRST blow-up / product lifts.** `K5` (d=5, M=343) times verified seeds:

   | seed | D | M | root | beats baseline? |
   |---|---:|---:|---:|:---|
   | d4 M108 | 9 | 37044 | 3.218365169737197 | no |
   | d5 M367 | 10 | 125881 | 3.235906902673504 | no |
   | d6 M1118 | 11 | 383474 | 3.218195006939934 | no |
   | d7 M3686 | 12 | 1264298 | 3.224686164297348 | no |
   | d8 M12143 | 13 | 4165049 | 3.229992748452019 | no |

   All seed coordinates were independently re-verified with the exact bitmask
   method (`seed_check.json`). All product roots are below baseline because
   `K5`'s root 3.2141 < baseline and the root of a product is the weighted
   geometric mean of factor roots.

5. **Coset-substitution lifts.** Replacing each coordinate of an independent
   set `A` in `Z_7^e` by a full fiber of `K5 -> Z_7` (fiber `ker phi` size 49)
   yields a subset of `K5^e`, independent by the block lemma:
   - `e=1, A_size=3`: `D=5, M=147`, root `2.713085416565605`;
   - `e=2, A_size=9`: `D=10, M=21609`, root `2.713085416565605`.
   The rate is `(|A|^{1/e}*49)^{1/5} <= (vartheta(C7)*49)^{1/5} = 2.768 <
   3.2141`, so substitution is strictly worse than the BMRST/product code.

## Exact commands

```bash
cd research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round1/pod3_blowup/agents/lq-p3-w05

CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error run_search.py
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error verify_witnesses.py
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error finalize_results.py
```

Captured outputs: `run_search_stage12.log`, `verification.log`,
`verification.json` (`all_pass: true`), `results.json`.

## Files

- `bmrst_core.py` — exact F_7 linear algebra, codeword enumeration, exact
  baseline comparison, bitmask and direct cyclic checks, quotient machinery,
  MIS heuristic.
- `run_search.py` — stages 1–2: base blocks, maximal codes `D=4..12`,
  materialised witnesses and compact generator.
- `finalize_results.py` — assembles `results.json`.
- `verify_witnesses.py` — standalone exact verifier. For `M<=20000` uses the
  big-int bitmask method; for `M<=4000` additionally the direct cyclic
  Chebyshev check; for larger structured witnesses it verifies the exact
  block-lemma decomposition and exact set equality with the generator's
  codeword enumeration. `D=12` compact generator is verified by rank 7 and
  block-diagonal decomposition into verified independent blocks `K5,K5,K2`.
- `generators/generator-d{D}-k{k}.json` — generator matrices + exact stats.
- `lq-p3-w05-discrete_z7-d{4..11}-M{various}-v1.json` — explicit point
  witnesses (sizes 49, 343, 343, 2401, 2401, 16807, 117649, 117649).
- `lq-p3-w05-compact_generator-d12-M823543-v1.json` — compact generator
  (`M=823543 > 200000`).
- `lq-p3-w05-coset-union-d6-M1029-v1.json` — explicit coset-union witness.
- `results.json`, `verification.json`, `quotient_stats.json`,
  `coset_union_d6_meta.json`, `coset_union_d5_exact.json`, `lift_meta.json`,
  `seed_check.json`.

### SHA-256 of witnesses

| witness | sha256 |
|---|---|
| d4 M49 | `f340ce812ca5ab5dc5238845f510a193adb85989125a5979ee09ba26d201fbce` |
| d5 M343 | `425d0b5a9238a32b173d88792104a805af51c819ecd353e042446e3a97fb3275` |
| d6 M343 | `241cf0cc35a5f9a1d6742128ec0d4c02cc9a99c3b0679af450780a036d3c3d56` |
| d7 M2401 | `722fa175fa6cce0933fba0df81b953c974bf6ee749cdb22ca2afb24549c60643` |
| d8 M2401 | `4ff374f427c3f6ee3221b02757bfb4af5aa5d57793ee21303e17102e60020c77` |
| d9 M16807 | `6836bb1a13554b32c80033aab30e7a1168f02734ce53041d13a38175833d258d` |
| d10 M117649 | `adf6850f29f345d40f8ffb3739d5468156839bd6613cb390c08abdcd1f99c32c` |
| d11 M117649 | `96a9ebdcbe36c8f2a7e4feb048b9675c139c2909ed86056df7a88f6b0bc33893` |
| d12 compact M823543 | `217f65f82ba217e8c7e2d7f2dbdde901c32e1fbc2d3f6b38ae3c41cc9859d187` |
| d6 coset union M1029 | `fe8beb4d434258ff2a4479d522284c1aaf370cfffffd2a7c0d77302b4218bc3b` |

## Limitations / honest status

- `D=10,11` explicit witnesses (`M=117649`) are materialised but the verifier
  uses exact block-lemma decomposition rather than an O(M^2) direct loop; the
  big-int bitmask method is run for `M<=20000`. All factors are verified by
  full enumeration.
- Coset-union search beyond the `D=5` exact optimum and `D=6` optimal-for-`H`
  result is heuristic and time-budgeted; no candidate beating the certified
  baseline was found, and no negative upper-bound claim is made for arbitrary
  coset unions.
- No claim beats the certified baseline `3.2588407547461085`; all findings are
  below it. This is the intended kill record for the BMRST linear-subgroup
  family (max rate found `3.214095849716039`).

## Closed-bucket check

The work constructs **lower-bound witnesses** only (explicit independent
subgroups / coset unions in `C7^{⊠D}`); it proposes no upper bound and revives
no closed engine from Buckets 1–37 of the master obstruction map. The
`Theta(C7)` asymptotic lower-bound corridor is unchanged.
