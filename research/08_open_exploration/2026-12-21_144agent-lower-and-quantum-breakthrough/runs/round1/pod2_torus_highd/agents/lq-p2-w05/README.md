# lq-p2-w05 — small-dimensional lattice building blocks and direct-product lifts

Pod `pod2_torus_highd`, agent `lq-p2-w05`, tree `tree-cf3b9aaf4be9b9c1`, shared task `task-23`.
**Status: `computer-assisted (exact arithmetic)`.** No new certified lower-bound record;
all claims below are exact finite enumeration / exact rational witnesses, no floating point
in certificates.

## Exact lattice formulation used

For a row-HNF sublattice `B ⊂ Z^d` of index `M = |det B|`, `C = adj(B)`,
`R = {C z mod M : z ∈ Z^d} ⊂ (Z/MZ)^d` has order `M` and the centers
`x = (7 r)/(2 M)`, `r ∈ R`, are points of `(R/(7/2)Z)^d`. The packing condition is

```
for every nonzero r in R:  7 * max_i min(r_i, M - r_i) >= 2 M.
```

Every rational-subgroup torus lattice packing of `M` points arises this way
(dual-lattice bijection), so the enumeration is exhaustive for the family.

## Main exact results

| d | HNF lattices examined | max lattice M | zero range | volume bound | max rate |
|---:|---:|---:|---|---:|---:|
| 1 | 1 | 3 | M≥4 fail | 3.5 | 3.000000 |
| 2 | exhaustive | 10 | M=11,12 fail | 12.25 | 3.162278 |
| 3 | 31,030 for M=32..42 | **31** | M=32..42 all 0 | 42.875 | 3.141381 |
| 4 | 185,796,695 for M=106..147 | **105** | M=106..147 all 0 | 150.0625 | 3.201086 |

- `d=3`: exhaustive row-HNF enumeration M=1..42 (`lattice_d3_enum.py`, output
  `d3_enum_results.json`, log `d3_enum.log`). Packings exist at M=31 (24 HNF
  matrices); **0 packings for every M=32..42** (31,030 HNF sublattices examined
  in that range).
- `d=4`: exhaustive C enumeration (`d4_lattice.c`, int64, exact) for M=101..147,
  captured in `d4_enum_scan.txt`; winners at M=101 (192), M=104 (384), M=105
  (384); **0 packings for every M=106..147** (185,796,695 HNF sublattices).
  M=148,149,150 are excluded rigorously by Minkowski: `t = ceil(2M/7) = 43`,
  `t^4 = 3,418,801 > M^3` (`148^3=3,241,792`, `149^3=3,307,949`,
  `150^3=3,375,000`). Hence the exact lattice maximum in d=4 is **M=105**
  (`obstruction_and_products.py` → `obstruction_analysis.json`).
- For comparison, any (not only lattice) packing satisfies the slice recursion
  `k_1<=3`, `k_d <= floor((7/2) k_{d-1})`: `k_2<=10`, `k_3<=35`, `k_4<=122`.
  `d=3 M=35` is the absolute ceiling for arbitrary packings, but no lattice reaches it.
- Lead-provided structural lemma (w13): half-grid rounding `R(2x)` maps every
  continuous-torus packing to a zero-conflict `Z_7^d` code of the same `M`
  (`M_torus(d) = alpha(C7^{boxtimes d})`). Therefore these lattice maxima are
  sharp negative results for the rational-subgroup family (not for general torus packings).

## Exact witnesses and direct-product lifts

`build_witnesses.py` converts HNF blocks to WITNESS_FORMAT rational torus JSON
(reduced `"p/q"` strings, `Fraction` coordinates in `[0,7/2)`), then takes exact
Cartesian products (independent sums). Exact hashes are in `witness_manifest.json`.

Blocks (all verified by `tools/pod2_exact.py` and campaign-root `checks/verify_lower_and_quantum.py --witness`):

| witness | d | M | sha256 | min sep |
|---|---:|---:|---|---|
| `witnesses/block_d1_M3.json` | 1 | 3 | `6b8e79d9e2d29018dd3667a3f025841b0b463123662aeee44a7e2670918fa822` | 7/6 |
| `witnesses/block_d2_M10.json` | 2 | 10 | `d6a509d2cc9324eee2fdc0d011ca645e8dd507376bfb3304235dcaf939e4b32d` | 21/20 |
| `witnesses/block_d3_M31.json` | 3 | 31 | `25af52080fdc38cb8e9c94ec4c7e013a1b6b122680f360add08cc6d56d113cb0` | 63/62 |
| `witnesses/block_d4_M105.json` | 4 | 105 | `699cf3a4f328dfadfabcd55b2ea0abfe0dbe4eb4314698e54de0702ef7dd402c` | 1 |

Products (verified exactly with `pod2_exact.verify_torus`; shared verifier also run for d5–d8):

| witness | factors | d | M | sha256 | threshold | meets? |
|---|---|---|---:|---|---:|---|
| `witnesses/d5_M315.json` | d4×d1 | 5 | 315 | `eb9b5dca09af0eab5c0cf88324c492fe22e4ecba1ddf55a2e7710bbc9d9a920c` | 368 | no |
| `witnesses/d5_M310.json` | d3×d2 | 5 | 310 | `966e32c0a90d8a4ea65ef6c4c8ad09b005be087c6605bc3738200f842f9d3fea` | 368 | no |
| `witnesses/d6_M1050.json` | d4×d2 | 6 | 1050 | `1ae66e2e2821277137e841f1106a5c5e88eedbb8addb6788d5e2348722e7bb1f` | 1198 | no |
| `witnesses/d6_M961.json` | d3×d3 | 6 | 961 | `89d8d55b5b621bcebaf3ad85c1b959ffdf39bf166d098dbbc88982fdb9d1acd1` | 1198 | no |
| `witnesses/d7_M3255.json` | d4×d3 | 7 | 3255 | `e8ea6fb8e1f45bef5adff46851e3b33bf268e9a4e14f8169f39834e899483418` | 3904 | no |
| `witnesses/d8_M11025.json` | d4×d4 | 8 | 11025 | `9b97e97eb370a0bb0eadaa95b49e82b4af9e9a053cdf07e55f122cfa9f1fd7d5` | 12721 | no |
| `witnesses/d9_M33075.json` | d4×d4×d1 | 9 | 33075 | `77b6e750ab1fddbab3d7c324a3b764d41cda41c60c05a95cac28b2f62165773a` | 41455 | no |

- d=9 `pod2_exact` exact verification passed (`min_sep=1`, `ok=true`); the O(M²)
  shared verifier was run only up to d=8 (d=9 would take minutes).
- Implied products (exact theorem, not materialized): d=10 M=110250 <135093,
  d=11 M=341775 <440246, **d=12 M=105³=1,157,625 <1,434,689**, d=13 M=3,472,875
  <4,675,422, d=14 M=11,576,250 <15,236,456, d=15 M=35,886,375 <49,653,182,
  d=16 M=121,550,625 <161,811,813. All rates ≤ 105^(1/4)=3.201086 < baseline.
  d=12 JSON (~87MB) intentionally not materialized; `build_witnesses.py --include-d12`
  regenerates it. **Thresholds beaten: none.**

## Commands run (environment lock prefix in every shell)

```bash
export PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 CUDA_VISIBLE_DEVICES=""
PY=/opt/homebrew/opt/python@3.15/bin/python3
# d=3 exhaustive
"$PY" -B -W error lattice_d3_enum.py $(seq 42 -1 11) > d3_enum.log
# d=4 exhaustive: compile C in /tmp, run, delete binary immediately
cc -O3 -o /tmp/d4_lattice_t d4_lattice.c
for m in $(seq 101 147); do /tmp/d4_lattice_t $m 0 -; done > d4_enum_scan.txt
rm -f /tmp/d4_lattice_t
# witnesses + products
"$PY" -B -W error build_witnesses.py --outdir witnesses --include-d9
# obstructions / threshold bookkeeping
"$PY" -B -W error obstruction_and_products.py > obstruction_and_products.log
# exact verification
"$PY" -B -W error ../../tools/pod2_exact.py witnesses/block_*.json witnesses/d5_*.json witnesses/d6_*.json witnesses/d7_M3255.json > verify_pod2_small.json
"$PY" -B -W error ../../tools/pod2_exact.py witnesses/d8_M11025.json > verify_d8_M11025_pod2.json
"$PY" -B -W error ../../tools/pod2_exact.py witnesses/d9_M33075.json > verify_d9_M33075_pod2.json
"$PY" -B -W error ../../../checks/verify_lower_and_quantum.py --witness witnesses/block_d1_M3.json ... --json-out verify_shared_blocks.json
"$PY" -B -W error ../../../checks/verify_lower_and_quantum.py --witness witnesses/d5_M315.json ... --json-out verify_shared_products_small.json
"$PY" -B -W error ../../../checks/verify_lower_and_quantum.py --witness witnesses/d8_M11025.json --json-out verify_shared_d8.json
```

(Paths to `checks/verify_lower_and_quantum.py` were invoked from the campaign root.)

## Captured verification outcomes

- `verify_pod2_small.json`: all 9 block/d5/d6/d7 witnesses `ok=true`.
- `verify_d8_M11025_pod2.json`: `ok=true`, `n=11025`, `min_sep="1"`.
- `verify_d9_M33075_pod2.json`: `ok=true`, `n=33075`, `min_sep="1"`.
- `verify_shared_blocks.json`: summary `accepted_as_certificate=4, failed=0`.
- `verify_shared_products_small.json`: summary `accepted_as_certificate=5, failed=0`.
- `verify_shared_d8.json`: summary `accepted_as_certificate=1, failed=0`.
- `obstruction_analysis.json`: d3 max 31; d4 max 105, Minkowski exclusions true for
  148,149,150; products d5..d16 all `meets_threshold=false`.

## Honest limitations / blockers

- No lattice packing in d=3 (needs ≥35; max 31) or d=4 (needs ≥113; max 105)
  exists; therefore the lattice direct-product route cannot beat
  `3.2588407547461085` in any dimension built from these blocks.
- Rational-subgroup lattices are a strict, arithmetically frustrated subset of
  all torus packings; non-lattice packings (e.g. d=3 M=35 is the slice ceiling)
  remain a possible route but were not found here.
- No compiled binaries, `__pycache__`, `.pyc`, or temp files remain in this directory.
