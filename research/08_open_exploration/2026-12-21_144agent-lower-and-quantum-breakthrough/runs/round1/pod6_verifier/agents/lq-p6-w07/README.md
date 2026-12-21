# w07 — Baseline threshold and seed audit

- **Agent:** `lq-pod6/lq-p6-w07` (Pod 6 independent red-team / exact verifier)
- **Task:** w07 — baseline threshold arithmetic + exact audit of `seeds/d4..d8`
- **Tree ref:** `tree-cf3b9aaf4be9b9c1`
- **Status:** computer-assisted (exact arithmetic) — **PASS** (`overall_pass: true`, exit code 0)
- **Write scope:** only this directory
  `runs/round1/pod6_verifier/agents/lq-p6-w07/`. No seeds, checks, or other pods touched.
- **No subagents, no git, no installs, no GPU.** All Python ran as
  `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.

## Files

| file | contents |
|---|---|
| `audit_w07.py` | runnable independent audit (exact `Fraction`, exact integer roots, C23-origin big-int checks, two-method seed verification, self-tests) |
| `evidence_w07.json` | full machine-readable evidence (every exact integer/Fraction, per-d table, per-seed results) |
| `run_output_w07.txt` | captured stdout receipt of the passing run |
| `README.md` | this report |
| `submission.json` | campaign evidence-contract submission record |

Reproduce:

```bash
cd research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round1/pod6_verifier/agents/lq-p6-w07
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error audit_w07.py | tee run_output_w07.txt
```

## Inputs inspected (read-only)

- Campaign protocol: `COMMON_BRIEF.md`, `TARGETS.md`, `WITNESS_FORMAT.md`, `checks/README.md`.
- `research/01_spectral_and_upper_atlas/MASTER_OBSTRUCTION_MAP_2026-12-20.md`, all Buckets 1–37.
- `seeds/README.md` and `seeds/d4_M108.txt`, `d5_M367.txt`, `d6_M1118.txt`, `d7_M3686.txt`, `d8_M12143.txt`.
- Read-only prior alpha-star NPA infrastructure (READMEs + script headers, as relevant to Pod-6 verification context):
  `research/08_open_exploration/2026-12-20_alpha-star-c7-sq/checks/{npa_probe.py,operator_inequalities.py,povm_search.py}`,
  `research/08_open_exploration/2026-12-20_alpha-star-c7-sq-close/checks/{npa2_sdp.py,npa2_verify.py,gap_probe.py}`.
  Not modified and no outputs from those runs were regenerated here.
- Read-only baseline-origin sources:
  `research/05_exact_theta_stages/stage26_theta_c7/primal/cycle23_recovery/joint_physical_c23.json`,
  `research/05_exact_theta_stages/stage26_theta_c7/synth/cycle23_recovery/synth_check_physical_c23_out.json`.
- No Pods 1–5 Round-1 outputs were read.

## 1. Baseline and exact threshold table

Baseline literal parsed from `TARGETS.md` (and equal to the assigned literal):

```
B = 3.2588407547461085 = 6517681509492217 / 2000000000000000   (exact Fraction)
```

For each `d = 1..16`, the exact least integer is

```
M_min(d) = floor(B^d) + 1,   certified M_min > B^d  and  M_min - 1 <= B^d  (exact Fractions)
```

Computed minimal integers (d=1..16):

`[4, 11, 35, 113, 368, 1198, 3904, 12721, 41455, 135093, 440246, 1434689, 4675422, 15236456, 49653182, 161811813]`

- **TARGETS.md d=5..16 table:** all **12/12** minimal `M` values match exactly; **no discrepancy**.
- **Strict-suboptimality evidence:** for every d, `Fraction(M_min) > B**d` is true and
  `Fraction(M_min-1) <= B**d` is true (`exact_M_gt_Bpowd`, `exact_Mminus1_le_Bpowd` in JSON).
- **Root column:** every 12-decimal root in TARGETS.md matches the correctly rounded value of
  `M**(1/d)` computed with exact integer nth-root arithmetic (never float): **12/12 match**.

| d | exact minimal M | TARGETS M | TARGETS root | exact root (truncated 30 dp) |
|---:|---:|---:|---:|---:|
| 5 | 368 | 368 ✓ | 3.259639438693 ✓ | 3.259639438692658040905758038905 |
| 6 | 1,198 | 1,198 ✓ | 3.258938285739 ✓ | 3.25893828573935883849… |
| 7 | 3,904 | 3,904 ✓ | 3.258913474021 ✓ | 3.25891347402124545003… |
| 8 | 12,721 | 12,721 ✓ | 3.258855894815 ✓ | 3.25885589481464525469… |
| 9 | 41,455 | 41,455 ✓ | 3.258847982729 ✓ | 3.25884798272934297676… |
| 10 | 135,093 | 135,093 ✓ | 3.258841848016 ✓ | 3.25884184801558543308… |
| 11 | 440,246 | 440,246 ✓ | 3.258841362307 ✓ | 3.25884136230674555559… |
| 12 | 1,434,689 | 1,434,689 ✓ | 3.258840818218 ✓ | 3.25884081821837697643… |
| 13 | 4,675,422 | 4,675,422 ✓ | 3.258840760599 ✓ | 3.25884076059940230130… |
| 14 | 15,236,456 | 15,236,456 ✓ | 3.258840763860 ✓ | 3.25884076385956362862… |
| 15 | 49,653,182 | 49,653,182 ✓ | 3.258840755504 ✓ | 3.25884075550437190653… |
| 16 | 161,811,813 | 161,811,813 ✓ | 3.258840755326 ✓ | 3.25884075532553633849… |

### d=13/14 root oddity (not an error)

The minimal-integer roots are not monotonically decreasing: `M_13^(1/13) = 3.258840760599…`
is **smaller** than `M_14^(1/14) = 3.258840763860…`. This is exact rounding behavior, not a
table error. Because `M_d = floor(B^d)+1`, the root exceeds `B` by approximately
`B * (M_d - B^d) / (d * B^d)`; the fractional excess is larger at d=14 than at d=13:

| d | B^d | exact excess M−B^d | relative excess | root − B |
|---:|---:|---:|---:|---:|
| 13 | 4675421.8908304933… | 0.1091695067 | 2.33497e-8 | 5.853293801e-9 |
| 14 | 15236455.4034705226… | 0.5965294774 | 3.91515e-8 | 9.113455129e-9 |
| 15 | 49653181.8267013011… | 0.1732986989 | 3.49018e-9 | 7.582634065e-10 |

All are strictly above `B`; the printed roots match the exact integer rounding.

### Other TARGETS.md claims verified

- **d=4:** `B^4 = 112.785314698083089049216893118610458996…`, so 113 is the least
  integer beating the baseline; d=4 record 108 is below (`108 <= B^4` exact). Prefix
  `112.7853…` in TARGETS matches.
- **Starting records:** 108 (d4), 367 (d5), 1,118 (d6), 3,686 (d7), 12,143 (d8) are all
  strictly below `B^d` (exact); the required increments over the starting records are
  d4:+5, d5:+1, d6:+80, d7:+218, d8:+578.
- **Intermediate milestones** 1,186 / 3,865 / 12,596 (d=6/7/8) are all strictly below the
  certified baseline (exact), 12 / 39 / 125 short of the respective exact thresholds.
  Their printed roots are correct: `1186^(1/6)=3.253474807…`, `3865^(1/7)=3.254242618…`,
  `12596^(1/8)=3.254835780…` (7-decimal rounding matches 3.2534748 / 3.2542426 /
  3.2548358; note 3.2548358 is the rounded value, truncated would be 3.2548357).
- **Lean lower constant:** `3.258840066218353 < B` exactly.

## 2. Baseline origin claims (read-only Stage-26 C23 files)

- `joint_physical_c23.json` carries `M` = 360-digit integer `M_C23`, `root` =
  `3.258840754746108517194270523056`, and `tested_side_pairs = 258,639,591`.
  `synth_check_physical_c23_out.json` carries `terminal.terminal_pairs = 242,011,000`,
  `terminal.cardinality == M_C23`, and `root_denominator = 10^30`,
  `lower_numerator = 3258840754746108517194270523056`, `upper_numerator = p+1`.
- **Exact 30-digit bracket reproduced by big integers:**
  `p^700 < M_C23 * 10^21000 < (p+1)^700` (both true), and the exact integer 700th root
  `iroot(M_C23 * 10^21000, 700) == p`. Thus `p/10^30 <= M_C23^(1/700) < (p+1)/10^30`.
- **Baseline literal is safely below the true checkpoint root:**
  `(6517681509492217/2000000000000000)^700 < M_C23` exactly. The literal is the 16-decimal
  truncation of the audited 30-decimal root; shortfall `= 1.7194270523056e-17` absolute,
  `5.276192307959e-18` relative (conservative, not an overclaim).
- **Pair count is not a point count:** `258,639,591 + 242,011,000 = 500,650,591` ✓.
  `M_C23` is the 360-digit cardinality; `500650591^(1/700) = 1.0290296932…`, not the
  baseline. Do not mistake the verified pair total for `M` in `M^(1/d)`.

## 3. Seed files d4..d8

All five files were parsed independently from raw bytes (comments `#…` and blank lines
ignored; all coordinate lines have exactly `d` integers in `[0,6]`; no bad lines; no
duplicates). Two independent exact zero-conflict methods were run on every file:

- **Method A (big-integer bitmask):** occupant bitset over `Z_7^d`; bit-parallel cyclic
  coordinate shifts with 7-wrap; count of nonzero offsets `o ∈ {-1,0,1}^d` with
  `S ∩ (S+o) ≠ ∅`. Result **0** for every seed. (Also `popcount(occ) == #distinct`.)
- **Method B (direct cyclic/Chebyshev):** numpy `int16` exact test over all ordered pairs,
  `min(|dx|, 7−|dx|) <= 1` in every coordinate; number of unordered distinct conflicting
  pairs. Result **0** for every seed. No floats used.

| file | d | M | lines (coord / comments) | sha256 (full) | README 16-hex prefix | Method A hits | Method B pairs | pass |
|---|---:|---:|---|---|---|---:|---:|---|
| `d4_M108.txt` | 4 | 108 | 108 / 0 | `fe438f33338f2401d4647edf6a8596988621ba101363ea1637e6561bb693ee20` | `fe438f33338f2401` ✓ | 0 | 0 | PASS |
| `d5_M367.txt` | 5 | 367 | 367 / 0 | `d10f43a2b03eb020099dce3502ce8f9b07d4d8d9adaf416816be1d311a1837d0` | `d10f43a2b03eb020` ✓ | 0 | 0 | PASS |
| `d6_M1118.txt` | 6 | 1,118 | 1,118 / 1 | `44dc88356a469f9d3829aad93734e65957ea197ee9f90c79b7a80dadb5d8726a` | `44dc88356a469f9d` ✓ | 0 | 0 | PASS |
| `d7_M3686.txt` | 7 | 3,686 | 3,686 / 0 | `a03c223141d149a98af5b91ca3cd2061d6bf6688b0fcc9c0dfd68a8175f80c9a` | `a03c223141d149a9` ✓ | 0 | 0 | PASS |
| `d8_M12143.txt` | 8 | 12,143 | 12,143 / 2 | `79e5decb5fe82755544db83093f5d57a28025e575aaaf2beea0f4b660542aa59` | `79e5decb5fe82755` ✓ | 0 | 0 | PASS |

Comments present: d6 line 1 (source note); d8 lines 1–2 (materialization note). Counts
match both filenames and `seeds/README.md` columns. `all_seeds_pass = true`.

### Self-tests (also in `evidence_w07.json`)

- 80 random small codes (d=2,3): big-int offset-hit count agrees with independent brute-force
  offset enumeration every time.
- Injected near-conflict fixture on the d4 seed (in memory only, added `[1,0,0,5]` next to
  `[0,0,0,5]`): Method A reports 4 conflicting nonzero offsets, Method B reports 2
  unordered conflicting pairs — both detect it.
- Duplicate-point fixture on d4: distinct-count check detects it and Method B reports 1
  conflicting pair.

## 4. Conclusion

**PASS / zero discrepancies.** All TARGETS.md threshold arithmetic (d=5..16 minimal M,
root column, d=4 note, d=6/7/8 correction, starting-record comparisons) is exact and
correct; the baseline literal is a valid conservative truncation of the audited C23
checkpoint; and all five seed files have the claimed counts, the README-prefix SHA-256
hashes, and exactly zero conflicts by two independent exact methods. The only notable
observations are explanatory, not errors: (i) the d=13→14 minimal-root uptick is exact
rounding behavior; (ii) `500,650,591` is a pair count, not the point count `M_C23`.
