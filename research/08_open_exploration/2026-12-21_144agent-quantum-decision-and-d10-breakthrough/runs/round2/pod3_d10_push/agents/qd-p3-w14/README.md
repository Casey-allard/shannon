# qd-p3-w14 — Round 2: high-t d5 gadgets, exact MILP/CP feasibility & asymmetric Gao pairs (d=10)

- **Campaign:** `2026-12-21_144agent-quantum-decision-and-d10-breakthrough`
- **Pod:** `pod3_d10_push` (all 24 seats reallocated to d=10), agent `qd-p3-w14`
- **Write scope:** this directory only (`runs/round2/pod3_d10_push/agents/qd-p3-w14/`).
  Round-1 dir read-only. No git, no installs, no new agents, no protected paths.
  All runs used `CUDA_VISIBLE_DEVICES=""` and pinned
  `/opt/homebrew/opt/python@3.15/bin/python3 -B -W error`,
  `PYTHONDONTWRITEBYTECODE=1`, `TMPDIR=$PWD/scratch`. No `__pycache__`/binaries;
  `scratch/` empty.

## Honest status (Round-2 checkpoint write-up; energy-LNS jobs completed and included)

**No new d=10 witness >134753 has been materialized/verified yet by this seat.**
Best verified d=10 value remains the prior canonical-PS Gao product **M=134753**
(367^2+8^2), threshold **135093** (need t1*t2 >= 404 for a=s=367; +340).

Current round-2 findings (all exact arithmetic / explicit checks):
1. Re-verified the 21-code d=5 M=367 library and reproduced all orientation
   counts. Only code `09358577e9e3` (the prior `X5` code, 10 private pairs)
   admits gadget-valid orientations with t >= 9: **320 at t=9, 32 at t=10**.
   The t=12-private-pair code `26172bddbfb2` has **0 valid orientations at t>=9**
   (max valid t=8), and the other t=10 code `35974b09b640` likewise max t=8.
2. Auxiliary X search for the high-t orientations (need |X|>=366 at t=10 or
   |X|=367 at t=9 to beat 134753 with canonical t=8,s=367): allowed-LNS 48,859
   iters/300 s from the prior size-363 X stayed at 363; **energy LNS over
   size-367 codes improved the overlap with Z: t=9 orientation E 4 -> 3
   (X=364, 98,378 iters/204.9 s, reached at it=7), t=10 orientation E 6 -> 4
   (X=363, 106,849 iters/240.2 s, reached at it=3)** (still below target;
   jobs bounded at 240 s). Corrected-summary note: the t=9 log later printed
   "E=0" when a 363-point allowed-only independent set (|S|=363, G=363)
   triggered the old E==0 branch; that is NOT a 367-code and not a new record.
   True best is G=364 from the saved 367-point code
   (`outputs/elns_t9_A_best_code.npy`, X file 364 pts); `energy_lns.py` is fixed.
3. Exact HiGHS MILP for X on the t=10 minimum-Z orientation (max independent set
   in V\Z, 15,567 binaries, 16,807 clique rows, 498,144 nnz): **status 1 Time
   limit reached, no incumbent, no dual bound** (HiGHS 60 s limit, 798.8 s wall
   under load) — no MILP bound obtained in this run.
4. ILS over d=5 size-367 codes maximising private pairs: 20,000 iters from
   `09358577e9e3` (t_priv=10) and 30,000 iters from `26172bddbfb2`
   (t_priv=12): no improvement.
5. Asymmetric verified-gadget pair table: best is canonical x canonical
   **134753**; high-t X5 gadget (t=10,s=363) x canonical gives 134709.
   Requirement with canonical t=8,s=367: t=9 needs s=367; t=10 needs s>=366;
   t>=51 would be needed for a baseline beat with canonical fixed (impossible
   t<=367); symmetric t=21 gives 367^2+441=135130 >= 135093.

## Exact commands

```text
cd <r2>/scripts
# 1. independent library/orientation verification (~5 s)
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 TMPDIR=$PWD/../scratch \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error stage1_library_scan.py
# 2. asymmetric verified-gadget pairs + requirements (~2 s)
... asymmetric_pairs.py
# 3. ILS max private pairs (20k/30k iters; bounded time)
... ils_max_t.py --iters 20000 --seed 1 --tag ilsA --start X5 --time_limit 420
... ils_max_t.py --iters 30000 --seed 2 --tag ilsT12 --start T12 --time_limit 300
# 4. allowed-LNS for X inside V\Z from prior size-363 warm start (300 s)
... lns_aux_X.py --iters 150000 --seed 7 --tag xlnsA --time_limit 300
# 5. energy LNS over 367-codes (240 s each, in progress at write-up)
... energy_lns.py --t 10 --which 0 --iters 150000 --time_limit 240 --seed 11 --tag elns_t10_A
... energy_lns.py --t 9  --which 0 --iters 150000 --time_limit 240 --seed 12 --tag elns_t9_A
# 6. exact HiGHS MILP for auxiliary X (one orientation, 60 s limit)
... milp_aux_X.py --t 10 --top 1 --time_limit 60 --tag milp_aux
# 7. ILS / energy logs are in ../outputs/*_run.log and *_summary.json
```

## 1. Library & orientation census (`outputs/stage1_library_scan.json`)

Loaded `inputs/prior_codes_census.json` (read-only copy of round-1 w09's
21 distinct valid d=5 M=367 codes with points), re-validated independence/size
and recomputed private pairs and all valid partial orientations.

- Private-pair count histogram: `{5:1, 6:4, 7:9, 8:4, 10:2, 12:1}`
  (matches prior w09).
- Every code's valid-orientation counts by t were **reproduced exactly**
  (comparison with `inputs/orientation_counts.json`; the only difference is the
  reference table omits the t=0 empty orientation).
- `t_priv=12` code `26172bddbfb2` (source prior p1-w23 config void): valid
  orientations by t `{1:24, 2:216, 3:948, 4:2186, 5:2632, 6:1540, 7:362, 8:14}`,
  **zero at t>=9**.
- `t_priv=10` code `35974b09b640` (prior p2 library lib_01): max valid t=8.
- **Only `09358577e9e3` (prior X5 code) has valid orientations t>=9**:
  320 at t=9 (Z sizes 1098..1128) and 32 at t=10 (Z sizes 1240..1268).
  Cross-code overlap data from prior w09: t=10 best overlap 6 (10 orientations),
  t=9 best overlap 4 (8 orientations, Z=1098); zero-overlap hits 0.

## 2. Auxiliary X for the high-t orientations

For Gao product with canonical gadget (a2=367,t2=8,s2=367) and a high-t gadget
(a1=367,t1=t,s1=s):
`M12=(367-t)(359)+t*367+s*8`.
- t=10: `M=131833+8s`; beats 134753 iff s>=366.
- t=9: `M=131825+8s`; beats 134753 iff s=367 (needs full 367-code X with X cap Z = empty).
- baseline beat 135093 at t=10 needs s>=408 (impossible, s<=367 known); at
  symmetric t=21,s=367 gives 135130.

Runs:
- **Allowed-LNS** (`scripts/lns_aux_X.py`, warm start = prior w09 best X of
  size 363 for the t=10 orientation; NB the prior `state` used the census
  private-pair order, validated overlap 0 with our Z): 48,859 iterated
  ruin-and-recreate steps in 300 s, best stayed **363** (no improvement;
  `outputs/xlnsA_summary.json`).
- **Energy LNS** (`scripts/energy_lns.py`, 367-code moves maximising
  `G=|S\Z|`, refilling non-Z first; log in `outputs/elns_t9_A_run.log` /
  `outputs/elns_t10_A_run.log`): t=9 orientation (`which=0`, Z=1098, start
  canonical overlap E=4) reached **E=3, X=364** at iteration 7; t=10 orientation
  (Z=1240, start E=6) reached **E=4, X=363** at iteration 3 (106,849 iters /
  240.2 s). The t=9 job ran 98,378 iters / 204.9 s and its true best is
  **G=364, E=3, X=364** (`outputs/elns_t9_A_best_X.npy`, 364 independent pts;
  `elns_t9_A_best_code.npy` 367 pts). Target X>=366 (t=10) or X=367 (t=9) was
  not reached. A late E=0 print in the t=9 log was a 363-point allowed-only
  code (not a 367-code) and the summary was corrected; see `elns_t9_A_summary.json`.
- **Exact HiGHS MILP** (`scripts/milp_aux_X.py`): max independent set in V\Z,
  15,567 binary variables, 16,807 clique inequalities, 498,144 nonzeros.
  Result: `status=1 "Time limit reached"`, `fun=None`, no incumbent, no
  `mip_dual_bound` after 798.8 s wall (60 s HiGHS limit; heavy CPU contention).
  No exact optimality/infeasibility bound from this run; honest limitation.

## 3. High-t private-pair search & structural feasibility (t=9..21)

- **Exhaustive orientation census over the 21-code library** (stage 1):
  t=9 and t=10 are **feasible as gadget orientations** (only X5 code; explicit
  states in `stage1_library_scan.json` high_t list). For t=11..21: no known
  library code has a valid orientation; the t_priv=12 code reaches only t=8.
  This is an exhaustive statement over the 21-code prior library, **not** a
  global infeasibility proof for all d=5 367-codes.
- **ILS maximising t_priv** (remove k points from a 367-code, greedy refill,
  accept if (size,t_priv) >= current): 20,000 iterations from X5 (t_priv=10,
  35.8 s) and 30,000 from T12 (t_priv=12, 76.4 s): no new code with larger
  t_priv accepted; logs `outputs/ilsA_run.log`, `outputs/ilsT12_run.log`.
  (Strict hill-climb; bounded stochastic evidence only.)
- The global max-t MILP formulation (x_v binary + y_q binary:
  clique inequalities; `y_q + x_q <=1`; `sum_{v in N(q)} x_v + 31 y_q <= 32`;
  `sum x_v=367`; max `sum y_q`) is documented in this README; HiGHS was not
  able to deliver an incumbent/bound on the smaller auxiliary-X MILP under
  round-2 load, so no global t upper bound is claimed.
- Fixed-private-pair feasibility: for any t-subset of a known code's private
  pairs (t=9,10 from X5; t up to 12 from T12) the code itself is an explicit
  feasible witness to "I independent size 367, R subset I, N(q) cap I={r}".
  For explicitly parameterised t>=21 patterns no feasible code was found
  (not proved infeasible).

## 4. Asymmetric known-gadget pairs (`outputs/asymmetric_pairs.json`)

Verified gadget profiles used (all independently re-verified in this seat):
| gadget | profile (a,t,s,o,h,v) | M with canonical |
|---|---|---|
| canonical PS (`gadget_d5_canonical.json`) | (367,8,367,322,26,19) | 134753 |
| seed gadget (`gadget_d5_seed.json`) | (367,4,367,349,9,9) | 134705/134738 asym. |
| X5 high-t t=10 with aux X=363 | (367,10,363,327,18,18) | **134709** |
Best ordered pair among these: canonical x canonical = **134753**
(profile12 `(134753,5152,134689,105709,14490,14490)`); no known-gadget
asymmetric pair exceeds it. Requirement table: to beat 134753 with canonical
t=8,s=367 needs t=9,s=367 or t=10,s>=366; baseline 135093 cannot be reached
with canonical fixed (would need t>=51); symmetric t=21 gives 135130.

## Artifacts

- `scripts/`: `d5lib.py`, `z7engine.py` (copy of round-1 engine),
  `stage1_library_scan.py`, `ils_max_t.py`, `lns_aux_X.py`, `energy_lns.py`,
  `milp_aux_X.py`, `asymmetric_pairs.py`.
- `inputs/`: prior census/orientation/aux files, canonical & seed gadgets,
  canonical PS witness, seed d5 (read-only copies).
- `outputs/`: `stage1_library_scan.json/log`, `asymmetric_pairs.json/log`,
  `ilsA_*`, `ilsT12_*`, `xlnsA_*`, `elns_t9_A_*`, `elns_t10_A_*`,
  `bp`-unrelated none; `codes_found/`.
- No witness >134753 was produced in this round at write-up; if energy LNS
  reaches X>=366 or another new record appears, the directory will be updated
  with an explicitly materialized `witnesses/*.json` and a pinned verifier
  report.

## Kill-list / guardrails compliance

- No polishing of d=5 M=367 / d=6 M=1120 inside the K5 Bragg frame: this seat
  searches only same-size d=5 code structures for high private-pair/gadget
  counts (d5 size-367 codes, not a d5 size increase), and d=10 Gao products of
  d5 gadgets. No pure/defected circulant/skew-circulant Bragg lattices; no
  unreduced CLARABEL lift; no git / installs / agents; writes only in this dir;
  pinned Python + CUDA hidden; no `__pycache__`/binaries left.
