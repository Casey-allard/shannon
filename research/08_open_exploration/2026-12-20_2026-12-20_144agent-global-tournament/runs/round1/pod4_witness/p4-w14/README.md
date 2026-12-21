# p4-w14 — d=7 bounded local-search improvement attempt

## Result

**No improvement to M >= 3687 was found.** The best witness after the bounded
seeded search is the starting record **M = 3686**, with exact verification:

- `M = 3686`, unique points `3686`, duplicates `0`, out-of-range values `0`
- exact conflicting unordered pairs **`0`**
- rate `3686^(1/7) = 3.2322720320894334`
- standalone exact verifier: **PASS**

The second seed `d7_WIT_STRIKE3_3670_coords.txt` was also independently verified
with `M = 3670`, zero duplicates, zero out-of-range values, **0 conflicting
pairs**, rate `3670^(1/7) = 3.230263938885203`.

The search claim is **`numerical`**: a bounded stochastic/local-search
non-improvement is not an upper bound and does not rule out a d=7 independent
set of size >= 3687. The exact zero-conflict checks on explicit coordinates are
computer-assisted exact arithmetic, but the negative search is not a proof of
a maximum.

## Inputs and provenance (copied into this directory)

| file | SHA-256 | M | exact conflicts |
|---|---|---:|---:|
| `seed_d7_3686.txt` | `a03c223141d149a98af5b91ca3cd2061d6bf6688b0fcc9c0dfd68a8175f80c9a` | 3686 | 0 |
| `d7_WIT_STRIKE3_3670_coords.txt` | `49882cd1b4a7c0a50b216db112e5cd0db5a0c6546e0202c48244719bfe2cff54` | 3670 | 0 |
| `best_witness_d7_3686.txt` | `c8216ca93655e993ebe90dfcaf698120b483d93a5e8a68308606c6b9464eeae0` | 3686 | 0 |

Both input files are verbatim copies of the lead-staged read-only files in
`../data/`. Since no improving state was found, `best_witness_d7_3686.txt`
contains the 3686 starting coordinates (with a provenance comment line).

## Search algorithm and exact bookkeeping

`script.py` is standalone (stdlib + NumPy only), deterministic in its seeded
search decisions, and prints/writes its complete JSON result.

- State: independent set `S` of vertices in `Z_7^7` (`V = 7^7 = 823,543`).
- Exact block counts `block[x] = |S ∩ N[x]|` maintained as an `int16` array,
  where `N[x]` is the closed conflict neighborhood of size `3^7 = 2,187`.
- Neighborhood index arrays are generated from `3^7` precomputed tensor-sum
  offset templates (interior / cyclic-boundary coordinate patterns), so moves
  update only the 2,187 affected counts.
- **Neutral 1->1 drift:** pick an occupied vertex `s`; the block-count-1
  vertices in `N[s]` are exactly the valid one-point replacements of `s`.
  Every such candidate set is also checked for a non-conflicting pair, which
  would be an immediate exact 1->2 improvement.
- **Forced-insertion / ruin-and-recreate LNS:** pick an unoccupied low-block
  vertex `x` (`2 <= block[x] <= 4`), ruin all its blockers `B`, compute the
  exact free candidate set after the ruin using the block-count difference
  (`block[y] - |{b in B : y in N[b]}| == 0`), and run randomized greedy maximal
  independent-set refills. Any refill of size `> |B|` would be an improvement.
  Equal-size alternative refills are sometimes accepted as neutral LNS kicks.

### Captured run statistics (deterministic seed `20261220`)

| run | start M | best M | neutral steps | neutral swaps | 1->2 gain checks | cavity trials | cavity improvements | neutral cavity kicks | max(refill-removed) | time |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| primary (3686) | 3686 | 3686 | 150000 | 30520 | 30520 | 5016 | 0 | 417 | 0 | 25.94 s |
| secondary (3670) | 3670 | 3670 | 40000 | 14914 | 14914 | 917 | 0 | 123 | 0 | 6.25 s |
| **total** | | **3686** | **190000** | | | **5933** | **0** | **540** | **0** | **32.77 s** |

Both runs ended with the internal invariant `final_state_invariant_ok: true`
(`|S| == sum(occ)`, distinct, every occupied vertex has block count 1, minimum
block count 1).

## Exact standalone verification

`verify_exact.py` is a separate, solver-free exact verifier. For each input it:

1. parses explicit `Z_7^7` coordinates;
2. checks range, malformed lines, duplicates and unique count;
3. builds per-coordinate/value Python big-integer bit masks over witness
   indices and counts every unordered conflicting pair exactly via
   `bit_count()`;
4. reports SHA-256 of the exact coordinate file and `M^(1/7)`.

Command and captured result:

```bash
PYTHONDONTWRITEBYTECODE=1 CUDA_VISIBLE_DEVICES="" \
  python3 -B -W error verify_exact.py seed_d7_3686.txt \
  d7_WIT_STRIKE3_3670_coords.txt best_witness_d7_3686.txt
```

All three files report `pass_zero_conflict: true` and `conflicting_pairs: 0`.

Reproduce the complete search and JSON artifact (about 33 s CPU):

```bash
PYTHONDONTWRITEBYTECODE=1 CUDA_VISIBLE_DEVICES="" \
  python3 -B -W error script.py > captured_output.txt
```

`output.json` and `captured_output.txt` are byte-identical for the captured
run.

## Context from prior art (read-only search)

Repository records already report direct d=7 local searches from `seed_d7_3686`
without gain (e.g. `2026-12-19_chiral-nonproduct-d6-d7` reports 2M iterations ×
32 threads returning only 3686, and Stage 22 reports deep cavity rigidity).
This worker independently implemented sparse bookkeeping and reran a bounded
search rather than importing those solvers. The outcome is consistent with
those prior negative searches and should be read as additional numerical
plateau evidence only, not as a new upper bound or a proof of maximality.

## What is killed / what is not claimed

- **Killed:** the specific bounded search trajectories described above did not
  find any M >= 3687 witness.
- **Not claimed:** no asymptotic upper bound; no proof that `alpha(C_7^{⊠7})`
  equals 3686; no closed-bucket upper-bound mechanism is proposed (closest
  contextual buckets are 18 and 27, finite-power/local plateau diagnostics).
