# qd-p3-w13 — Round 2: alternate d5 M=367 codes / Gao gadget profiles for d=10

- **Agent:** `qd-p3-w13` (Pod 3 `pod3_d10_push`, Round 2)
- **Subtask:** construct alternate d5 M=367 codes from other dimensional structures (d4 layers, d6 slices/projections, coset unions, gadget-grafting); for each compute private-pair census `t`, Gao gadget profile `(t,s,o,h,v)` and resulting d10 Gao size; target t>=21 (or t1*t2>=404) for d10 threshold 135093.
- **Write scope:** this directory only; pinned Python `/opt/homebrew/opt/python@3.15/bin/python3 -B -W error`, `CUDA_VISIBLE_DEVICES=""`; no git/installs/agents.
- **Status (checkpoint):** explored, **no d10 witness > 134753 yet**; best alternate d5 M=367 code constructed has **t = 15** private pairs (up from prior max 12), but its best compatible Gao subset found so far is t_sel=10 with translation-only auxiliary size s=357 (M10=134589, below 134753). Work continues on auxiliary X search.

## 1. Census of all known prior d5 M=367 codes (`scripts/scan_known.py`, `logs/scan_known_stdout.txt`)

Scanned prior campaign + round1 pod1/pod3/pod2-library witnesses (19 unique M=367 codes). Exact integer box-sum census; all sets exact independent:
- seed `seeds/d5_M367.txt`: **t=7** (7 centres).
- canonical PS code (`lq-p3-w09/witness_d5_M367_canonicalPS.json`, also w20 `gadget_d5_canonical.json`): **t=8** (8 centres).
- prior round1 pod1 w23 `config_d5_M367_void.json` (void-seeking relocation): **t=12** (10 centres).
- prior round2 pod2 w22 library `lib_01..lib_13`: t in {5,6,7,8,10}; max t=10 (lib_01).
- one malformed fixture rejected by exact check (not a code); one file named config_d5_M367_var t=6.

Saved: `outputs/scan_known_d5_367.json`, `outputs/d5_367_*_t*.npy`.

## 2. Alternate M=367 codes by same-size relocation search (`scripts/t_search.py`, `scripts/t_search2.py`, `scripts/t_lns.py`)

Move set preserves M=367 and independence **exactly**: relocate a code point `r` to a private site `q` (closed-neighbourhood blocker set `{r}`), or cavity k-for-k LNS with exact refill. Objective `t = #private pairs` (not size; no M=368 polishing).
- From known t=12 void config, 15 s SA reached **t=15** (`outputs/tsearch_test_void.npy/.json`).
- Independent 70–120 s runs from t=12, canonical PS (t=8), lib_01 (t=10), and other library codes all converged to **t=15** (14 distinct centres); none exceeded 15.
- 2-for-2 exchanges (`t_search2.py`), 44,000 cavity LNS iterations (`t_lns.py`, k<=5), and 4x120 s 1-move SA did not exceed t=15.
- New alternate code witness: `witnesses/qd-p3-w13-r2-d5-M367-alternate-t15-v1.json`, sha256 `e2a63290e144f76d99abf0598856f3a391fd2803e2f2eaa752d9044374f9ad12`; pinned verifier accepted (`outputs/verify_alt_d5_M367_t15.json`, status verified; d=5 M=367, not a size record). Exact histogram: c=1:382 (=367 points + 15 private q), c=2:228, c=3:1522, c=4:3107, c=5:3644, c=6:3901, c=7:2799, c>=8:1224.

## 3. Gao gadget profiles for known codes (`scripts/eval_known_gadgets.py`, `outputs/eval_known_gadgets.json`)

Greedy/randomized search for compatible private-pair subsets with independent complementary transversals PH,PV, then translation-only `X=(I+c)\Z`, `Z=N(PH)∩N(PV)`:
- seed t=7: profile (367,7,360,360,0,0), M10=134640.
- canonical PS t=8 (our greedy orientation/translation): (367,8,360,327,15,18), M10=134641; known published/verified canonical profile is (367,8,367,322,26,19), M10=134753 (X is not a translate of I; prior w20 gadget).
- prior t=12 void code: best compatible subset found t_sel=8, profile (367,8,360,343,11,6).
- all known prior codes: best M10 (translation-only, greedy subset) <=134674.
- **New t=15 code**: compatible subset found `t_sel=10`, translation-only best profile `(367,10,357,357,0,0)` -> symmetric Gao M10 = (367-10)^2 + 2*10*357 = **134589** (`outputs/t15_gadget_eval.json`). Note: if an auxiliary X with s=367 (or >=366) can be found for this t_sel=10 selection, M10=(357)^2+2*10*s = 134789 (s=367) / 134769 (s=366), which would exceed 134753; this X search is the current open step (`scripts/find_x.py`, to run).

## 4. Structural alternate-code attempts

### d6 M=1120 slice projections (`scripts/d6_slices.py`, `outputs/d6_slices_results.json`, `logs/d6_slices_stdout.txt`)
Slicing d6 seed by x6=0..6 gives d5 independent slices of sizes `[161,158,162,159,162,155,163]` (total 1120). Adjacent slices are automatically cross-separated; non-adjacent pairs after projection conflict.
- All 21 slice pairs shift 0: max independent subset = 324 (pairs (0,6):161+163=324, edges=0); any non-adjacent pair has max independent <=~220 (e.g. (0,4) matching 141 -> max 182).
- All 7 consecutive triples (a,a+1,a+2): only end slices conflict; exact bipartite matching gives max independent = 324, 322, 321, 321, 319, 324, 324. **No >=367 code from this projection family.**

### d4 M=108 cyclic layers (`scripts/d4_layers.py`, `logs/d4_layers_test_stdout.txt`)
Placed 7 random translates of d4 M=108 seed into layers x5=0..6 (756 candidate points, adjacency constraints only between adjacent layers), solved max independent set by HiGHS MILP (scipy.optimize.milp). Three 5 s trials hit time limit with incumbent 3; not solved / no 367 code obtained yet. This is a bounded incomplete negative result.

## 5. Current best d10 state
- Prior verified best: d10 M=134753 (canonical PS t=8 gadget, published X of size 367).
- This agent's current best new symmetric Gao size: 134589 (t=15 code, t_sel=10, s=357), below 134753; no new d10 witness to submit. Next step: improve X (library/translations/isometries/local search) for t=15's t_sel=10 or find a higher compatible subset.

## Exact commands
```bash
cd runs/round2/pod3_d10_push/agents/qd-p3-w13
PY=/opt/homebrew/opt/python@3.15/bin/python3
CUDA_VISIBLE_DEVICES="" $PY -B -W error scripts/scan_known.py > logs/scan_known_stdout.txt 2>&1
CUDA_VISIBLE_DEVICES="" $PY -B -W error scripts/eval_known_gadgets.py > logs/eval_known_gadgets_stdout.txt 2>&1
CUDA_VISIBLE_DEVICES="" $PY -B -W error scripts/t_search.py --start outputs/start_config_void_t12.json --seconds 15 --seed 1 --out tsearch_test_void
CUDA_VISIBLE_DEVICES="" $PY -B -W error scripts/t_search2.py --start outputs/tsearch_test_void.npy --seconds 45 --seed 7 --out tsearch2_test
CUDA_VISIBLE_DEVICES="" $PY -B -W error scripts/t_lns.py --start outputs/tsearch_test_void.npy --seconds 40 --seed 11 --out tlns_test
CUDA_VISIBLE_DEVICES="" $PY -B -W error scripts/d6_slices.py > logs/d6_slices_stdout.txt 2>&1
CUDA_VISIBLE_DEVICES="" $PY -B -W error scripts/d4_layers.py --n-shift 3 --time-limit 5 --seed 1 --out d4_layers_test.json
CUDA_VISIBLE_DEVICES="" $PY -B -W error $CAMP/checks/verify_lower_and_quantum.py --witness witnesses/qd-p3-w13-r2-d5-M367-alternate-t15-v1.json --json-out outputs/verify_alt_d5_M367_t15.json
```

## Artifacts
- `submission.json`
- `scripts/`: `d5_tools.py`, `scan_known.py`, `eval_known_gadgets.py`, `t_search.py`, `t_search2.py`, `t_lns.py`, `d4_layers.py`, `d6_slices.py`, `find_x.py`
- `witnesses/qd-p3-w13-r2-d5-M367-alternate-t15-v1.json`
- `outputs/`: `scan_known_d5_367.json`, `eval_known_gadgets.json`, `t15_gadget_eval.json`, `tsearch_test_void.npy/.json`, `ts_s20*.npy/.json`, `tls...`, `d6_slices_results.json`, `verify_alt_d5_M367_t15.json`, many helper npy.
- `logs/`: captured stdout/stderr for all runs.

## Honest limits
- `t>=21` target not reached; best census t=15 (14 centres). Compatible-subset search is greedy/randomised, not a proof of maximum; the t=15 code might admit a larger compatible subset or a better auxiliary X than found so far.
- No d10 witness >134753 produced at checkpoint; all d10 size statements above are formula evaluations for symmetric Gao products, not verified d10 witnesses.
- d4-layer MILP incomplete (time-limit incumbents only); d6 slice projection fully solved for the tested slice families and yields <=324.


## 6. Final atomic wrap-up check (saved data + short exact parity check)

Exact parity-graph enumeration over the 15 private pairs of the t=15 code (each endpoint conflict is an XOR constraint on pair orientations) proves the **exact maximum compatible transversal subset is t_sel = 10** (subset indices `(0,1,5,6,9,10,11,12,13,14)`, parity orientation `[1,0,1,0,0,1,1,0,1,0]`; both PH and PV independently checked; Z=N(PH)∩N(PV) has size 1288). Saved auxiliary X-search (`outputs/find_x_results.json`, 22 candidate d5 M=367 codes × all 16807 translations + sampled isometries) gives minimum |X∩Z| = 10, i.e. maximum saved **s = 357**. Hence exact best found profile for the t=15 code is **(367, 10, 357, 357, 0, 0)** and symmetric Gao size **(357)^2 + 2*10*357 = 134589 < 134753**. Ceiling if an s=367 auxiliary existed for this t_sel=10 selection would be 134789, but no saved auxiliary reached s>357; no valid a12>134753 and no new explicit d10 witness was obtained. `outputs/quick_t15_exact_profile.json` records the exact subset/orientation and quick translation results.
