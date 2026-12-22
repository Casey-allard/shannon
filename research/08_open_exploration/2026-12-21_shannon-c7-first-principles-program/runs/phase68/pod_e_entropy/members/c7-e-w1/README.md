# Phase 68 / Pod E / worker `c7-e-w1` — n21 = n15(D563) ⊕ K6min and n24 = n15(D563) ⊕ n9C1 (PASS)

**Write scope:** only `runs/phase68/pod_e_entropy/members/c7-e-w1/`. Prior dirs read-only.
Pinned compute: `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.

## HEADLINE — two new R_phi records, predicted gains confirmed

| product | construction | rank | D | R_phi (new) | incumbent R_phi | improvement |
| :--- | :--- | ---: | ---: | ---: | ---: | ---: |
| **n21** | `n15_D563 ⊕ K6min` | 7 | 6193 | **0.9843323603923544** | 0.9887710714387712 (D153⊕n9C1) | **0.0044387110464168** |
| **n24** | `n15_D563 ⊕ n9C1` | 8 | 23083 | **1.1171677472001766** | 1.1181765605792942 (D153²) | **0.0010088133791175** |

Improvements against the brief-stated incumbents (`n21 .9887710714387481`, `n24 D153² 1.1181765605792`) are
`0.0044387110463937` and `0.0010088133790234`; the brief's predicted improvements
(`~.004438711046`, `~.001008813379`) are confirmed. New R_phi matches the brief's additive prediction to
`9.4e-15` (n21) and `5.9e-14` (n24).

**All 20 self-checks PASS** (`outputs/01_phase68_w1_products.json`, `status: PASS`, wall 11.5 s).

## Exact full values (both the numpy prefix trie and the independent scalar prefix trie agree)

### n21 = n15(D563) ⊕ K6min (rank 7, pivots `[0,1,2,5,9,15,16]`, D=6193)

- `R_phi = 0.9843323603923544`
- `R2    = 0.5969902380129906`
- `R_J   = 0.4538548610248121`
- `R_full= -0.22680386397919294`
- `H-L   = 2.0582424475931655` (Z = 7.832192218161072, C_full = 0.020350192627265444,
  E[a] = 6.999032923941937, target = 4.121468765404236)
- numpy-vs-scalar trie max |diff| = `1.96e-13`; additive max |diff| = `3.95e-14`;
  EC/EL/EP concat max |diff| = `6.28e-14`.

### n24 = n15(D563) ⊕ n9C1 (rank 8, pivots `[0,1,2,5,9,15,16,21]`, D=23083)

- `R_phi = 1.1171677472001766`
- `R2    = 0.6864869357149974`
- `R_J   = 0.5105934147126661`
- `R_full= -0.3221194175782154`
- `H-L   = 2.352277082963618` (Z = 10.509473441956604, C_full = 0.011501338141271557,
  E[a] = 8.129929224589645, target = 4.78741130784989)
- numpy-vs-scalar trie max |diff| = `5.12e-13`; additive max |diff| = `2.09e-13`;
  EC/EL/EP concat max |diff| = `1.71e-13`.

(Small last-digit differences from the brief decimals are float summation-order only; every
brief prediction is matched to `< 2.1e-13`.)

## Factors (independently re-enumerated directly over all 3^n vectors)

| factor | rank | pivots | D | hitting brute | R_phi | R2 | R_J | R_full |
| :--- | ---: | :--- | ---: | :--- | ---: | ---: | ---: | ---: |
| n15 D563 (brief canonical identity rows) | 5 | `[0,1,2,5,9]` | 563 | 0 bad / 16806 | 0.6874849560509886 | 0.4250354480634155 | 0.3079638415747872 | -0.2749749750577504 |
| K6min | 2 | `[0,1]` | 11 | 0 bad / 48 | 0.2968474043413585 | 0.1719547899495635 | 0.1458910194500644 | 0.0481711110785468 |
| n9 C1 | 3 | `[0,1,6]` | 41 | 0 bad / 342 | 0.4296827911491308 | 0.2614514876514820 | 0.2026295731376695 | -0.0471444425205574 |
| n12 D153 (incumbent factor) | 4 | `[0,1,2,3]` | 153 | 0 bad / 2400 | 0.5590882802896164 | 0.3340663669789659 | 0.2517945674526474 | -0.1444046802902026 |

Each factor's directly enumerated D is in `ker(K) ∩ {-1,0,1}^n`, unique, and matches the brief's
D size/rank/pivots and R_phi/R2/R_J/R_full/H-L to `< 1.1e-14` (n9 C1 inside the brief's
3-variant intervals). `n15` brief `H-L 1.4701731768522612` reproduced as `1.470173176852261`.

## Product construction and verification

- `K21 = block_diag(K15, K6min)` (7×21) and `K24 = block_diag(K15, K9C1)` (8×24);
  both are already RREF (rref == K), ranks 7 and 8.
- Product D = exact Cartesian product of factor D sets in column order
  (563·11 = 6193; 563·41 = 23083), all unique, in `{-1,0,1}^n`, all satisfy `K d = 0 mod 7`;
  set-equality with the Cartesian product verified.
- **Exact full product D-trie**: stats computed on the whole product D (not from the additive
  shortcut), with the independent scalar trie as cross-check.
- **Additivity verified**: R_phi, R2, R_J, R_full, E[a], target additive; Z and C_full
  multiplicative; `log Z` and per-coordinate EC/EL/EP arrays concatenate additively.
- **Hitting brute over all nonzero rowspace codewords**:
  - n21: rank 7, nonzero total **823542**, bad **0**, hit **823542**.
  - n24: rank 8, nonzero total **5764800**, bad **0**, hit **5764800**.
  - Block-diagonal structural argument recorded as independent confirmation (each factor
    rowspace is hitting with bad 0; nonzero product codeword has a nonzero factor component).
- Incumbent records recomputed in the same harness:
  - old n21 = D153 ⊕ n9 C1: rank 7, D 6273, hitting 0 bad / 823542,
    R_phi `0.9887710714387712` (identical to Phase66 w1; brief value `.9887710714387481`
    differs by `2.3e-14`).
  - old n24 = D153 ⊕ D153: rank 8, D 23409, hitting 0 bad / 5764800,
    R_phi `1.1181765605792942` (identical to Phase66 w1; brief rounding `.1181765605792`).

## Trade-off note (honest comparison)

The improvements are in `R_phi`, `R_full`, `E[a]`, `target`; **R2 and R_J regress** for the new
products relative to the incumbents:
- n21: R2 `.5955178546 → .5969902380` (+.001472), R_J `.4544241406 → .4538548610` (-.000569, better),
  R_full `-.1915491228 → -.2268038640` (better), Z/H-L unchanged.
- n24: R2 `.6681327340 → .6864869357` (+.018354, worse), R_J `.5035891349 → .5105934147` (+.007004, worse),
  R_full `-.2888093606 → -.3221194176` (better), Z/H-L unchanged.

So the new candidates are strict R_phi/R_full records for n21 and n24, not Pareto improvements in
every relaxation. Corridor unchanged; no asymptotic/Theta claim; factor optima not proven global.

## Files

- `scripts/tensor_lib.py` — exact evaluator adapted from Phase66 w1 `01_phase66_w1_tensor.py`
  (phi support m=2..7, scalar + numpy prefix tries, F7 RREF, block_diag, brute hitting, kernel_D).
- `scripts/01_phase68_w1_products.py` — full construction + verification run.
- `outputs/01_phase68_w1_products.json` — all factor/product records, EC/EL/EP arrays, checks.
- `outputs/01_console.log`, `outputs/01_run_console.log` — reproducible console log.
- `outputs/summary.json` — compact summary for pod aggregation.
- `README.md`, `submission.json`.

Reproduce:
```sh
cd runs/phase68/pod_e_entropy/members/c7-e-w1
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/01_phase68_w1_products.py
```
