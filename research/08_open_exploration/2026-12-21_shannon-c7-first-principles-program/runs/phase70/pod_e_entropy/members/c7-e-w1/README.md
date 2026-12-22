# Phase 70 / Pod E / worker `c7-pod-e/p70-w1` — n21 = n18(D2069) ⊕ line, n24 = n18(D2069) ⊕ K6min (PASS)

**Write scope:** only `runs/phase70/pod_e_entropy/members/c7-e-w1/`. Prior dirs read-only.
Pinned compute: `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.

## HEADLINE — two new R_phi records from the Phase69 n18 D2069 factor

| product | construction | rank | pivots | D | R_phi (new) | incumbent R_phi (recomputed) | improvement |
| :--- | :--- | ---: | :--- | ---: | ---: | ---: | ---: |
| **n21** | `n18_D2069 ⊕ line_(1,2,3)` | 7 | `[0,1,2,3,5,9,18]` | 6207 | **0.9726393666136968** | 0.9843323603923544 (`n15_D563⊕K6min`) | **0.0116929937786576** |
| **n24** | `n18_D2069 ⊕ K6min` | 8 | `[0,1,2,3,5,9,18,19]` | 22759 | **1.1169961080014525** | 1.1171677472001766 (`n15_D563⊕n9_C1`) | **0.0001716391987241** |

Against the older absolute incumbents (`n21` = `D153⊕n9_C1` `.9887710714387712`,
`n24` = `D153⊕D153` `1.1181765605792942`) the improvements are `0.0161317048250744` and
`0.0011804525778416`. The brief's additive predictions were `.9726393666136804` and
`1.1169961080013882`: computed R_phi matches them to `1.64e-14` (n21) and `6.44e-14` (n24)
(float summation order only).

**All 28 self-checks PASS**, wall 22.5 s (`outputs/01_phase70_w1_products.json`, `status: PASS`).

## Exact values (numpy prefix trie on the full product D; independent scalar trie agrees)

### n21 = n18(D2069) ⊕ line (rank 7, D=6207)

- `R_phi = 0.9726393666136968`
- `R2    = 0.6022595675936300`
- `R_J   = 0.4528014371602049`
- `R_full= -0.2848833361462852`
- `H-L   = 2.0582424475931655` (`Z = 7.8321922181610724`, `C_full = 0.0200359387223896`,
  `E[a] = 7.1240913873057004`, `target = 4.1951110180131739`)
- numpy-vs-scalar trie max |diff| `2.03e-13`; additive max |diff| `2.31e-14`;
  EC/EL/EP concat max |diff| `3.72e-14`; brief max |diff| `2.68e-14`.

### n24 = n18(D2069) ⊕ K6min (rank 8, D=22759)

- `R_phi = 1.1169961080014525`
- `R2    = 0.6929631464546269`
- `R_J   = 0.5174412455217761`
- `R_full= -0.3179634361563171`
- `H-L   = 2.3522770829636181` (`Z = 10.5094734419566045`, `C_full = 0.0114515759524865`,
  `E[a] = 8.1302349818002639`, `target = 4.7875913568376651`)
- numpy-vs-scalar trie max |diff| `3.38e-13`; additive max |diff| `1.49e-13`;
  EC/EL/EP concat max |diff| `1.38e-13`; brief max |diff| `1.31e-13`.

## Factors (re-derived exactly from the brief's canonical RREF rows)

Each factor's `D = ker(K) ∩ {-1,0,1}^n` was enumerated **exactly** by free-coordinate
enumeration over F7 (every box vector in the kernel is determined uniquely by its free
coordinates; `n18` has 12 free columns → 3^12 = 531441 assignments), then checked for
membership, uniqueness, and brute-force hitting.

| factor | n | rank | pivots | D | hitting brute | R_phi | R2 | R_J | R_full | H-L |
| :--- | ---: | ---: | :--- | ---: | :--- | ---: | ---: | ---: | ---: | ---: |
| n18 D2069 | 18 | 6 | `[0,1,2,3,5,9]` | 2069 | 0 bad / 117648 | 0.8201487036600277 | 0.5210083565049670 | 0.3715502260715624 | -0.3661345472349447 | 1.7642078122227134 |
| line (1,2,3) | 3 | 1 | `[0]` | 3 | 0 bad / 6 | 0.1524906629536500 | 0.0812512110886526 | 0.0812512110886521 | 0.0812512110886526 | 0.2940346353704521 |
| K6min | 6 | 2 | `[0,1]` | 11 | 0 bad / 48 | 0.2968474043413585 | 0.1719547899495635 | 0.1458910194500644 | 0.0481711110785468 | 0.5880692707409045 |

n18 factor `E[a] = 6.359843424194523`, `target = 3.7450739710074696`,
`C_full = 0.034083583811130164`, `Z = 5.836946568352741`; all n18 stats match the brief to
`<= 1.73e-14`. Incumbent factors (`n15_D563`, `n9_C1`, `n12_D153`) were re-verified in the
same harness and match their Phase68 values.

## Product construction and verification

- `K21 = block_diag(K18, K_line)` (7×21) and `K24 = block_diag(K18, K6min)` (8×24);
  both are already RREF (`rref == K`), ranks 7 and 8.
- Product D = exact Cartesian product of factor D sets in column order
  (`2069·3 = 6207`; `2069·11 = 22759`), all unique, in `{-1,0,1}^n`, all satisfy
  `K d = 0 mod 7`; set equality with the explicit Cartesian product checked.
- **Exact full product D-trie**: stats computed on the whole product D (not the additive
  shortcut), cross-checked against the independent scalar prefix trie.
- **Additivity verified** exactly: `R_phi, R2, R_J, R_full, E[a], target` additive; `Z`,
  `C_full` multiplicative; `log Z` and per-coordinate `EC/EL/EP` arrays concatenate.
- **Hitting brute over all nonzero rowspace codewords**:
  - n21: rank 7, nonzero total **823542**, bad **0**, hit **823542**.
  - n24: rank 8, nonzero total **5764800**, bad **0**, hit **5764800**.
  - Block-diagonal structural argument recorded as independent confirmation (each factor
    rowspace hitting with 0 bad; any nonzero product codeword has a nonzero factor component
    whose hitting coordinates persist).
- Incumbent records recomputed in the same harness (all hit checks 0 bad):
  - old record n21 = `n15_D563 ⊕ K6min`: rank 7, D 6193, pivots `[0,1,2,5,9,15,16]`,
    R_phi `0.9843323603923544` — **identical to Phase68 w1**.
  - old record n24 = `n15_D563 ⊕ n9_C1`: rank 8, D 23083, pivots `[0,1,2,5,9,15,16,21]`,
    R_phi `1.1171677472001766` — **identical to Phase68 w1**.
  - old absolute n21 = `D153⊕n9_C1`: R_phi `0.9887710714387712` (D 6273);
    old absolute n24 = `D153⊕D153`: R_phi `1.1181765605792942` (D 23409).

## Exact improvements and trade-offs (delta = new − incumbent)

### n21 vs Phase68 record (`n15_D563⊕K6min`)

| metric | new | old record | delta | verdict |
| :--- | ---: | ---: | ---: | :--- |
| R_phi | 0.9726393666136968 | 0.9843323603923544 | -0.0116929937786576 | **improves (new record)** |
| R2 | 0.6022595675936300 | 0.5969902380129906 | +0.0052693295806394 | regresses |
| R_J | 0.4528014371602049 | 0.4538548610248121 | -0.0010534238646072 | improves |
| R_full | -0.2848833361462852 | -0.2268038639791929 | -0.0580794721670923 | improves |
| H-L / Z | 2.0582424475931655 / 7.8321922181610724 | same | 0 | identical |
| E[a] | 7.1240913873057004 | 6.9990329239419369 | +0.1250584633637635 | higher |
| target | 4.1951110180131739 | 4.1214687654042361 | +0.0736422526089378 | higher |

### n24 vs Phase68 record (`n15_D563⊕n9_C1`)

| metric | new | old record | delta | verdict |
| :--- | ---: | ---: | ---: | :--- |
| R_phi | 1.1169961080014525 | 1.1171677472001766 | -0.0001716391987241 | **improves (new record)** |
| R2 | 0.6929631464546269 | 0.6864869357149974 | +0.0064762107396295 | regresses |
| R_J | 0.5174412455217761 | 0.5105934147126661 | +0.0068478308091100 | regresses |
| R_full | -0.3179634361563171 | -0.3221194175782154 | +0.0041559814218983 | regresses |
| H-L / Z | 2.3522770829636181 / 10.5094734419566045 | same | 0 | identical |
| E[a] | 8.1302349818002639 | 8.1299292245896453 | +0.0003057572106187 | higher |
| target | 4.7875913568376651 | 4.7874113078498901 | +0.0001800489877750 | higher |

So n21 is a strict R_phi **and** R_J/R_full improvement over both old n21 candidates
(only R2 regresses). n24 is a strict R_phi record only: R2, R_J **and R_full** all regress
relative to the Phase68 record (R_full is still better than the older `D153⊕D153` absolute,
delta -0.0291540755760096). H-L/Z coincide numerically between the old and new pairs
(`Z_n18·Z_line = Z_n15·Z_K6` and `Z_n18·Z_K6 = Z_n15·Z_n9` to the last float64 digits), so the
R_phi comparison between old and new isolates the tree-shape terms, not a partition-function
change. No all-metric Pareto dominance is claimed; corridor
unchanged, no asymptotic/Theta claim, factor optima not proven global.

## Files

- `scripts/tensor_lib.py` — exact evaluator reused from Phase68 w1 (phi support m=2..7,
  scalar + numpy prefix tries, F7 RREF, block_diag, brute hitting, kernel_D).
- `scripts/01_phase70_w1_products.py` — factors, exact free-coordinate kernel enumeration,
  block-diag products, full product trie, additivity, hitting brute, incumbent comparison.
- `scripts/02_summary.py` — builds `outputs/summary.json` from the full product JSON.
- `scripts/03_build_submission.py` — builds `submission.json` from the full product JSON.
- `outputs/01_phase70_w1_products.json` — all factor/product records, EC/EL/EP arrays, checks.
- `outputs/summary.json` — compact summary for pod aggregation.
- `outputs/01_run_console.log`, `outputs/01_console.log` — console logs.
- `README.md`, `submission.json`.

Reproduce:
```sh
cd runs/phase70/pod_e_entropy/members/c7-e-w1
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/01_phase70_w1_products.py \
  | tee outputs/01_run_console.log
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/02_summary.py
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/03_build_submission.py
```
