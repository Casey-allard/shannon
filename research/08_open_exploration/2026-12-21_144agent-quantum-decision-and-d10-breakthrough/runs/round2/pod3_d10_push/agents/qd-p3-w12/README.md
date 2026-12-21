# qd-p3-w12 — Round 2: maximizing private-pair count t of d=5 M=367 codes

- **Agent:** `qd-p3-w12` (Pod 3 `pod3_d10_push`, alternate-gadget-family mission)
- **Write dir:** `runs/round2/pod3_d10_push/agents/qd-p3-w12/` only (round1 read-only)
- **Environment:** `CUDA_VISIBLE_DEVICES=""`, `/opt/homebrew/opt/python@3.15/bin/python3 -B -W error`; numpy only; no installs/git/agents.
- **Baseline:** `B = 3.2588407547461085`; d=10 baseline threshold **135093**; current state best d=10 is prior **M=134753** (canonical PS, 367²+8²); Gao binary needs `t1*t2 >= 404` for s=367 (symmetric t≥21); prior canonical PS had t=8, prior 21-code max t=12.

## FINAL HONEST RESULT

- **Best t found = 15 private neighbours, 14 distinct centres**, on exact d=5 M=367 independent sets. No t≥16 and no t≥21 found. Canonical PS stayed at t=10 in its own slide basin (starting t=8); most other starts reached t=15.
- **Exact Gao-gadget check on the t=15 code:** for the representative private neighbour per centre, the **maximum valid endpoint-disjoint private-pair subset over all 16384 orientations is k=9** (0 orientations exist for all 14 pairs; max independent subset of the pair-conflict graph = 9). With the alternative private neighbour of the unique 2-private-neighbour centre, **k_max=10**. So this code does **not** admit t_use≥11.
  - Best exact profile found at k=9: **(a,t,s,o,h,v) = (367, 9, 358, 358, 0, 0)** -> symmetric Gao M = `358^2 + 2*9*358` = **134608**.
  - Best exact profile found at k=10 (alternative q choice): **(367, 10, 359, 332, 15, 12)** (X = self translation shift (0,0,0,1,0), |Z|=1283) -> M = `357^2 + 2*10*359` = **134629**, still **below 134753**.
  - To beat 134753 at k=9 requires s=367 (max found 358; s=367 gives 134770); at k=10 requires s≥366 (max found 359; s=367 ceiling 134789; s=366 gives 134769). Evaluated 250 (resp. 200) of 249920 (274920) candidate orientation/subset pairs (k≥8) with auxiliary X = translations of self + the 21 prior d5 367-codes (FFT exact correlation, followed by exact overlap check/removal). No M>134753 witness was produced; **no new d10 record; best d10 remains prior M=134753**.
- **Pinned verification:** the d=5 t=15 code itself was materialised as `witnesses/d5_M367_best_t15.json` (sha256 `319693e630bc435977a14057ac14fb47a8d0cf27ec1c0227646c63c6143d27bb`) and accepted by `checks/verify_lower_and_quantum.py` v1.1.0 (ok, 1/1, both exact methods, 0 conflicts; M=367 is below any baseline threshold). Report: `reports/pinned_verify_d5_best_t15.json`.

## 1. Best t achieved and search evidence

- Exact census `reports/census_best_t15.json` (two independent exact methods: integer separable 3^5 box-sum and direct unique-blocker enumeration): `M=367`, 0 conflicts, **t=15**, `distinct_centres=14`, centre multiplicity histogram `{1:13, 2:1}`, coverage histogram `{1:382, 2:223, 3:1520, 4:3104, 5:3663, 6:3903, 7:2783, 8:962, 9:203, 10:64}`, min coverage 1 (maximal), max coverage 10, Σf²=517479.
- Best code reached from prior t=12 code `26172bddbfb2` (t=12, 10 centres) by slide SA in ~600–1000 iterations; also reached from 17 other starts among the 21 prior d5 codes. Other t=15 codes found are single-slide neighbours (intersection 366/367) or distinct families (intersections 0, 5, 27), all with t=15. Canonical PS (t=8) reached only t=10 (a different local optimum, 3 starts stuck there).
- Exact local-optimality checks around the t=15 code: all 15 slide moves have Δt ≤ 0 (one neutral, rest −1..−4); **exhaustive 304 candidate 2-for-2 exchanges: 0 improving** (all pool>2 pairs with shared coverage-2/private cells); sampled 3-for-3/4-for-4/5-for-5/6-for-6 cluster exchanges: 0 improving; drop-and-refill SA ~25k moves and genuine k=2/k=3 exchange walks: **~323k genuine code changes** across 3×180 s chains never exceeded t=15. This is bounded stochastic/exact-local evidence, not a global proof; t≥16/21 is not ruled out globally.
- Starting prior codes: read-only snapshot of the 21 distinct prior d5 M=367 codes (`data/prior_codes_census_readonly_snapshot.json`, t histogram `{5:1,6:4,7:9,8:4,10:2,12:1}`) and canonical PS snapshot (`data/canonical_ps_witness_readonly_snapshot.json`, t=8).

## 2. d10 arithmetic and exact gadget profile

For a symmetric Gao binary product of two copies of gadget with a=367 and private-pair subset t_use: `M = (367-t_use)^2 + 2*t_use*s`; with s=367 this is `367^2 + t_use^2`. Baseline beat needs t_use≥21 (367²+20²=135089 < 135093; 367²+21²=135130 ≥ 135093). A new intermediate record >134753 needs (with s=367) t_use≥9 (`134770` at k=9), or for smaller s the thresholds: k=9 needs s=367; k=10 needs s≥366; k=11 needs s≥365; k=12 s≥364; k=13/14 s≥363. Our t=15 code admits at most k=9 (or k=10 with alternate double-centre q), and best auxiliary sizes found are 358/359 -> best gadget M=134629 < 134753. Full 14-pair orientation enumeration: 0/16384 valid complementary transversals; k=9 (first q choice) / k=10 (alt q choice) is exact maximum over all orientations of the pair-conflict graph.

Gadget files: `reports/gadget_best_t15.json` (rep q per centre: max k=9, best profile (367,9,358,358,0,0), M=134608), `reports/gadget_best_t15_altdouble.json` (alternative q for double centre: max k=10, best profile (367,10,359,332,15,12), M=134629), logs `outputs/gadget_best_t15*.log`. Auxiliary X candidates were translations of the code itself and the 21 prior d5 367-codes, with exact overlap removal `X := X \\ Z`.

## 3. Scripts / data / outputs

- `scripts/tsa.py`: incremental State on Z7^5 (`NIDX` 16807×243), exact slide Δt, SA over slides/mixed k-exchanges; start from any of 21 prior codes or hash.
- `scripts/droprefill.py`: drop r points then greedy/Boltzmann refill r points, Metropolis SA on t.
- `scripts/genuine_walk.py`: genuine k=2/k=3 exchange walk (forces a different independent refill from the pool; rejects identity moves).
- `scripts/d5_census.py`: exact two-method private-neighbour census.
- `scripts/gadget_search.py`: exhaustive orientation enumeration + max independent pair-subset per orientation + conflict graph + auxiliary translations (FFT + exact checks); `scripts/gadget_profile.py` earlier 2^p full orientation checker.
- `data/`: read-only snapshots of prior 21-code census and canonical PS witness.
- `outputs/`: run logs/JSON (slide SA, all-21 survey, genuine walks, drop-refill, census, gadget logs, pinned verify stdout/stderr). Best code: `outputs/test_t12_start0.json` (`best_points`).
- `reports/`: `census_best_t15.json`, `gadget_best_t15.json`, `gadget_best_t15_altdouble.json`, `pinned_verify_d5_best_t15.json`.
- `witnesses/d5_M367_best_t15.json`: materialised+pinned verified d5 code (not a new size record).

## 4. Exact representative commands

```bash
export CUDA_VISIBLE_DEVICES=""
PY=/opt/homebrew/opt/python@3.15/bin/python3
$PY -B -W error scripts/tsa.py --start all --seconds 9 --seed 33 --mode slides \
    --T_hi 1.4 --T_lo 0.05 --cycle 3000 --tag s33_all --out s33_all
$PY -B -W error scripts/genuine_walk.py --start-json outputs/test_t12_start0.json \
    --seconds 180 --seed 101 --k3-prob 0.25 --T-hi 1.0 --T-lo 0.03 --cycle 1500 \
    --tag gw1_t15_k3p25 --out gw1_t15_k3p25
$PY -B -W error scripts/droprefill.py --start-json outputs/test_t12_start0.json \
    --seconds 30 --seed 1 --r-min 2 --r-max 6 --tag dr_test --out dr_test
$PY -B -W error scripts/d5_census.py --points-json outputs/test_t12_start0.json \
    --out reports/census_best_t15.json --tag best_t15
$PY -B -W error scripts/gadget_search.py --points-json outputs/test_t12_start0.json \
    --out reports/gadget_best_t15.json --min-k 8 --max-orient-eval 250
$PY -B -W error scripts/gadget_search.py --points-json outputs/test_t12_start0.json \
    --alt-double --out reports/gadget_best_t15_altdouble.json --min-k 8 --max-orient-eval 200
# pinned d5 verification from campaign root:
(cd ../../../../.. && $PY -B -W error checks/verify_lower_and_quantum.py \
  --witness "$OLDPWD/witnesses/d5_M367_best_t15.json" \
  --json-out "$OLDPWD/reports/pinned_verify_d5_best_t15.json")
```

## 5. Honest limits

- No t≥16, no t≥21, no valid t_use≥11 orientation, no new d10 witness >134753; no baseline beat. Best d10 remains the prior M=134753 (not produced here).
- Searches are bounded heuristics (slide SA, drop-refill SA, genuine exchange walks) plus exact local checks for slides, all candidate 2-for-2 exchanges at the t=15 code, and exhaustive orientation enumeration for its 14 private pairs; global maximality of t=15 or of the gadget maxima is NOT claimed beyond those checks.
- Auxiliary X search for the gadget was bounded to translations of the 22 known 367-codes; other auxiliary constructions (greedy repair in V\\Z, other codes) were not searched here. Best gadget profile found is (367,10,359,332,15,12) with M=134629 <134753; theoretical ceiling if an s=367 auxiliary existed at k=10 would be 134789, still below 135093.
