# c7-e-w2 — Phase 70: independent verification of n21 = n18(D2069)⊕line and n24 = n18(D2069)⊕K6min

**Member:** `c7-pod-e/p70-w2` (Pod E, w2). **Status:** FINAL. **Write scope:** only this member directory. **Pinned Python:** `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.

## Headline: all checks pass

- **n21 = n18(D2069) ⊕ line(1,2,3):** rank **7**, pivots `[0,1,2,3,5,9,18]`, **D = 6207**, hitting **bad = 0 / 823542**.
- **n24 = n18(D2069) ⊕ K6min:** rank **8**, pivots `[0,1,2,3,5,9,18,19]`, **D = 22759**, hitting **bad = 0 / 5764800**.
- Both new structures beat the old `R_phi` records; the tradeoff is exact and reported below.
- `outputs/01_verification.json`: `all_factors_ok=true`, `all_products_ok=true`, `all_old_ok=true`, **`all_ok=true`** (wall 59.5 s).

## Exact matrices (block-diagonal rows: n18 first, factor appended)

n21 rows (7 × 21):
```
[1,0,0,0,0,0,1,0,4,0,0,0,3,5,2,1,0,0, 0,0,0]
[0,1,0,0,0,0,3,0,0,0,0,3,2,0,0,6,0,0, 0,0,0]
[0,0,1,0,2,0,0,0,0,0,0,2,0,3,0,0,0,0, 0,0,0]
[0,0,0,1,0,0,0,5,0,0,3,0,0,0,0,0,0,5, 0,0,0]
[0,0,0,0,0,1,0,0,0,0,0,0,0,0,5,0,5,3, 0,0,0]
[0,0,0,0,0,0,0,0,0,1,0,3,0,0,0,5,0,0, 0,0,0]
[0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0, 1,2,3]
```
n24 rows (8 × 24) = the same six n18 rows padded with six zeros, then
```
[0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0, 1,0,3,4,6,2]
[0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0, 0,1,0,3,2,0]
```
Both inputs are already canonical RREF (`input_is_canonical_rref=true`).

## Exact metrics

Authoritative values are **70-digit Decimal additive** sums of independent Decimal
factor tries, each equal to the full Decimal product trie to `< 1e-60` (n21 full
Decimal wall 9.6 s, n24 36.4 s). Float full-trie values are the independent
sorted-range trie on the product D leaves; additive float values come from
concatenating factor level statistics.

### n21 (rank 7, D 6207)

| metric | Decimal70 (exact additive = full Decimal trie) | float full product trie | float additive | brief prediction |
|---|---:|---:|---:|---:|
| `R_phi` | `0.9726393666136784898918880705661040400466542285738605333803192201450856` | 0.9726393666138131 | 0.9726393666137083 | 0.9726393666136804 |
| `R2` | `0.60225956759362487305620758247811541107138496488747416547809281783893503` | 0.6022595675937854 | 0.6022595675936646 | 0.6022595675936267 |
| `R_J` | `0.45280143716022924084658092114438499576017310473864316529677221277424803` | 0.45280143716006993 | 0.45280143716019605 | 0.4528014371602317 |
| `R_full` | `-0.28488333614629178862628016937980275486041611304493138627221683293273097` | -0.2848833361462 | -0.28488333614627237 | -0.2848833361462899 |
| `HminusL` | `2.0582424475931653374641995355997369148343002868090787516771115964535872` | 2.058242447593292 | 2.058242447593197 | 2.058242447593164 |

Other full-trie constants: `Z=7.832192218161169`, `E_a=7.124091387305622`,
`target=4.195111018013128`, `C_full=0.0200359387223888`.
Float additive-vs-full max abs diff ≤ `1.27e-13` (all metrics), ≤ `6.71e-14`
(per-level arrays `EC/Elog/Ephi/EH`). Direct MITM D-trie equals product D-trie exactly.

### n24 (rank 8, D 22759)

| metric | Decimal70 (exact additive = full Decimal trie) | float full product trie | float additive | brief prediction |
|---|---:|---:|---:|---:|
| `R_phi` | `1.1169961080013861899170922154404405107209542572632947368397267950267788` | 1.1169961079999187 | 1.1169961080014161 | 1.1169961080013882 |
| `R2` | `0.6929631464545349539920427599102141268044209390158825411221866828205358` | 0.6929631464527555 | 0.6929631464545754 | 0.692963146454537 |
| `R_J` | `0.5174412455216404012072226086164138691791751729387258705952688962453008` | 0.5174412455202964 | 0.5174412455216073 | 0.5174412455216446 |
| `R_full` | `-0.31796343615639811652553017611072166728178010961130543422956055132613320` | -0.317963436157485 | -0.31796343615637834 | -0.3179634361563961 |
| `HminusL` | `2.3522770829636175285305137549711279026677717563532328590595561102326717` | 2.352277082962079 | 2.3522770829636492 | 2.3522770829636165 |

Other full-trie constants: `Z=10.50947344195471`, `E_a=8.130234981801674`,
`target=4.787591356838496`, `C_full=0.0114515759524904`.
The n24 float full trie differs from additive by up to `1.92e-12` (float summation
over 22759 leaves); the Decimal additive and Decimal full-product-trie agree to
`< 1e-60` and are the values matching the brief's predictions to `~2e-15`.
Direct MITM D-trie equals product D-trie exactly.

## Independent evidence (all from `scripts/own_lib.py`, written from scratch)

- **Factors:** n18 rank 6, pivots `[0,1,2,3,5,9]`, D 2069, bad 0/117648,
  `R_phi=0.8201487036600579` float / `0.8201487036600281658577678895733808781464077347795470474464486095301801` Decimal70;
  line D 3 bad 0/6; K6min D 11 bad 0/48. All factor brief checks pass.
- **MITM:** signed kernel computed by sorting base-7 residual keys and
  `np.searchsorted` joins (not hash buckets). For n21 split 10+11 and n24 split
  12+12, D sets are exactly equal to the factor-product signed sets
  (`D_signed_set_equals_product=true`), sizes 6207 and 22759; max weight difference
  vs the concatenated factor product is `3.47e-18` (one-ulp float multiplication
  rounding only); every leaf satisfies `d K^T = 0 mod 7` (max residual 0) and
  `weight = u^wt` within `3.47e-18`.
- **Hitting:** brute force over all nonzero coefficient vectors in F_7^rank:
  n21 `0/823542`, n24 `0/5764800` (numpy chunked enumeration; 0.16 s / 1.31 s).
- **Trie:** lexicographically sorted contiguous-range partition with prefix sums;
  independent of the prior library's recursive index-group implementation.
- **Additivity:** `R2`, `R_J`, `R_full` (and `R_phi`, `HminusL`, `Z`, `E_a`,
  `target`) are additive across the block-contiguous factors; verified against
  full product tries and full Decimal tries.

## Comparison against old records (own evaluator, Decimal70 additive)

| structure | rank | D | `R_phi` (Decimal70) | `R2` | `R_J` | `R_full` |
|---|---:|---:|---:|---:|---:|---:|
| **new n21** n18⊕line | 7 | 6207 | `0.9726393666136784899` | `0.6022595675936248731` | `0.4528014371602292408` | `-0.2848833361462917886` |
| old n21 n15_D563⊕K6min | 7 | 6193 | `0.9843323603923443435` | `0.5969902380129774004` | `0.4538548610248566259` | `-0.2268038639792047035` |
| old n21 D153⊕n9C1 | 7 | 6273 | `0.9887710714387452451` | — | — | — |
| **new n24** n18⊕K6min | 8 | 22759 | `1.1169961080013861899` | `0.6929631464545349540` | `0.5174412455216404012` | `-0.3179634361563981165` |
| old n24 n15_D563⊕n9C1 | 8 | 23083 | `1.1171677472001163589` | `0.6864869357148954639` | `0.5105934147124607366` | `-0.3221194175783095396` |
| old n24 D153² | 8 | 23409 | `1.1181765605792304113` | — | — | — |

Delta = new − old (lower `R_phi`/`R_J` better; more negative `R_full` better):

| pair | Δ`R_phi` | Δ`R2` | Δ`R_J` | Δ`R_full` |
|---|---:|---:|---:|---:|
| n21 new − old record | **−0.0116929937786658536** (better) | +0.0052693295806474726 (worse) | **−0.0010534238646273851** (better) | **−0.0580794721670870851** (better) |
| n24 new − old record | **−0.0001716391987301689** (better) | +0.0064762107396394901 (worse) | +0.0068478308091796646 (worse) | +0.0041559814219114231 (worse) |

So the honest tradeoff is: **n21 improves `R_phi`, `R_J`, and `R_full`, regresses only `R2`**;
**n24 improves only `R_phi`, and regresses `R2`, `R_J`, and `R_full`** versus the incumbent.
`HminusL` is identical to the old records up to 70-digit rounding (`-3.5e-69`).
The brief-quoted old-record floats `.9843323603923544` and `1.1171677472001766` differ
from our exact Decimal70 recomputations by `~1.0e-14` and `~6.0e-14` respectively;
our recomputations match the earlier Phase68 printed Decimal values.

## Artifacts

- `submission.json` — concise machine-readable submission.
- `outputs/01_verification.json` — full verification record (float/Decimal/additive/
  MITM/hitting/brief checks/comparisons/old records).
- `outputs/01_verification.log` — run log.
- `outputs/summary.json` — compact extracted summary.
- `scripts/own_lib.py` — from-scratch evaluator (RREF, brute hitting, sorted-key
  MITM, sorted-range float trie, additive metrics, 70-digit Decimal trie).
- `scripts/01_full_verification.py` — main verification driver.
- `scripts/02_build_submission.py` — extracts `submission.json` / `outputs/summary.json`.

## Reproduce

From this member directory with the pinned Python:

```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  scripts/01_full_verification.py
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  scripts/02_build_submission.py
```

## Honest limits

This is an exact finite-n verification of the two constructed block-diagonal
subspaces and their old-record comparison. It is not a global n21/n24 optimality
claim, not a proof of `R_phi <= 0`, and not an asymptotic `Theta(C_7)` claim.
No files were written outside this member directory.
