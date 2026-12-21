# lq-p3-w21 — Round-2 d=6 M=1120 slab/slice/LNS MILP assault

**Timeline:** tree `tree-cf3b9aaf4be9b9c1`, task group `lq-pod3`, shared task `task-31` (reallocation R2-1/R2-4).
**Pod:** `pod3_d6_support`. **Write scope:** only this agent directory. No subagents, no git, no installs.

## Headline

- **Best exact M = 1120** — the provided Round-1 intermediate base witness, re-verified exactly. **No independent set of size > 1120 was found; no new witness exists in this agent directory.**
- M=1120 is still an intermediate record only; certified-baseline threshold for d=6 is **M >= 1198**.
- Base: `runs/round2/pod3_d6_support/common/base/witness_d6_M1120.json`, sha256 `ed86c4fe3ea3b2ee437cb751a7b29ff1e4a81c7c68de8c4c1891deaff4ffa0d7` (matches sync). Both exact checks pass: (A) big-int bitmask closed `3^6` neighborhoods `N[p]∩S={p}`; (B) direct cyclic pairwise 626,640 pairs, min Chebyshev separation 2.

## What was run and exact results

All MILPs: SciPy `milp` / HiGHS, binary variables on free vertices `F`, pairwise-conflict constraints `x_u+x_v<=1`, objective max `sum x`, `mip_rel_gap=0`. For a region `B` (a set of cells fixed by coordinates): `R = seed∩B`, `F = {v∈B\I : C(v)⊆R}` where `C(v)` is the set of seed vertices conflicting with `v`. Best size in region = `1120 - |R| + α(F)`; gain = `α(F) - |R|`. Regions with `F <= r` are **trivially** non-improving (α(F) ≤ F ≤ r), so MILP was only required for `F > r`.

| Region family | #regions | #with F>r | Solve status | max gain | positive gain |
|---|---:|---:|---|---:|---:|
| fix-3 coordinates (`C7^3` slices, 343 cells) | 6,860 | 214 | **214 optimal** | **0** | 0 |
| fix-2 coordinates (`C7^4` slabs/fibers, 2,401 cells) | 735 | 233 | **233 optimal** | **-4** | 0 |
| fix-1 coordinate (`C7^5` layers, 16,807 cells) | 42 | 42 | probe 3/42: **time_limit** (20 s wall each) | incumbent -190/-206/-206 (not certificate) | 0 |
| coordinate bands width 2/3 | 84 | 84 | scanned only, not MILP-solved | n/a | n/a |

- Scan (`R02_lns_scan.py`): outside conflict-count histogram `{1:238, 2:1513, 3:4625, 4:10158, 5:15156, 6:19122, 7:19910, 8:16855, 9:12353, 10:7992, 11:4506, 12:2301, 13:1052, 14:461, 15:186, 16:58, 17:32, 18:9, 19:2}`; min outside conflicts 1 (seed maximal), 116,529 outside vertices, outside conflict graph 42,008,876 edges; pools `c<=k`: `{1:238, 2:1751, 3:6376, 4:16534, 5:31690, 6:50812, 7:70722, 8:87577}`.
- Scan sizes: fix3 max `r=12`, max `F=22`, ΣF=9,193; fix2 max `r=50`, max `F=184`, ΣF=15,663; fix1 max `r=213`, max `F=1,637`, ΣF=25,187; bands max `r=550`, max `F=24,792`.
- Top fix2 region `[0,4]=[3,1]`: r=45, F=184, 1,769 edges, HiGHS optimal α=31, gain -14. All 233 optimal gains ≤ -4 (best: r=28,F=92,α=24,gain -4; and r=21,F=31,α=17,gain -4).
- Best fix3 rows: gain 0 (e.g. `[1,2,5]=[5,0,1]` r=6,F=12,α=6; `[3,4,5]=[0,3,0]` r=5,F=10,α=5).
- Small exact exchanges (`R04_exchange_smallR.py 2`): exhaustive candidate removal sets `R` of size k that are unions of conflict sets; `P(R)={v outside:C(v)⊆R}`, MIS exact by bitset branch-and-bound. k=1: 234 R sets, 4 have |P|≥2, max gain **0** (α=1). k=2: 28,581 R sets, 1,025 have |P|≥3, max gain **0** (969 zero, 56 at -1). No improvement. (k=3 not run.)

## Limitations / honest ledger

- Fix-1 `C7^5` layer MILPs are **not solved**: 3 top regions hit the 20 s wall limit under host load ~270 with tiny incumbents; dual bounds -133/-160/-... are far above optimal size and do not certify anything.
- Width-2/3 coordinate bands were scanned only (F ~1.8k-24.8k); no MILP run.
- Small exchanges only k<=2; k>=3 not run.
- No global optimality claim for α(C7^6). Exact claims are only the optimal values of the 214+233 solved subproblems plus the seed verification.

## Exact commands (pinned interpreter)

```bash
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error R01_seed_structure.py
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error R02_lns_scan.py
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error R03_lns_milp.py fix3 5 0
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error R03_lns_milp.py fix2 8 0
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error R03_lns_milp.py fix1 20 3 probe
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error R04_exchange_smallR.py 2
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error R05_summarize.py
```

## Files

- `R01_seed_structure.py` → `results/seed_structure.json`, `.stdout.txt`
- `R02_lns_scan.py` → `results/lns_scan.json`, `.stdout.txt`
- `R03_lns_milp.py` → `results/lns_milp_fix3.json`, `lns_milp_fix2.json`, `lns_milp_fix2_top40.json`, `lns_milp_fix1_probe.json` (+ `.stdout.txt`)
- `R04_exchange_smallR.py` → `results/exchange_smallR_k1.json`, `_k2.json`, `exchange_smallR_summary.json`, `exchange_smallR_k12.stdout.txt`
- `R05_summarize.py` → `results/attempt_ledger.json`, `results/file_hashes.json`
- `submission.json`
- No `witness/` directory: no M>1120 witness was found.
