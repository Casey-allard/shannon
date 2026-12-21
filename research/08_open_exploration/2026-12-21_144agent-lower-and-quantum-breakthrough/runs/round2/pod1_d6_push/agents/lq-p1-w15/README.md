# lq-p1-w15 — Round-2 d=6 prefix/tail decomposition and structured-lift search

**Agent:** `lq-p1-w15` (Pod 1 Round-2 d6 push, `pod1_d6_push`, task-29)
**Start witness (read-only):** `runs/round2/pod1_d6_push/START_d6_M1120.json`
(SHA-256 `ed86c4fe3ea3b2ee437cb751a7b29ff1e4a81c7c68de8c4c1891deaff4ffa0d7`).

## Bottom line

- **Best verified M in this directory: M = 1120, the read-only start witness
  only.** No witness with M > 1120 was found, so no `witness_d6_M*.json` was
  produced and no new intermediate or baseline-beating record is claimed.
- The start witness passes:
  - this directory's standalone two-method verifier
    (`verify_d6_witness.py --start` -> `verify_start_d6_output.json/.txt`):
    packed-bitmask neighborhood check and direct cyclic check over all
    626,640 pairs, both `ok`; distinct=1120; SHA-256 as above;
  - the shared Pod-6 verifier (`../../../../../checks/verify_lower_and_quantum.py --witness
    ../../START_d6_M1120.json --json-out shared_verifier_start_d6.json`):
    `accepted: true`, `ok: true` (all 12 schema/conflict checks pass,
    `methods_agree`).
- Exact `Fraction` baseline check: `M=1120` does **not** beat
  `3.2588407547461085`; the least integer threshold in d=6 is **M=1198**;
  `1120^(1/6) = 3.222574778605177`.

## Exact structural findings (adapted R1 tail/group decomposition)

1. **Unique unbalanced coordinate / split.** 1D fiber occupancies
   (`analyze_d6.py` -> `start_analysis.json/.txt`):
   - coord 0 = `[197,145,208,84,213,122,151]` (strongly unbalanced);
   - coords 1..5 are nearly balanced (each 153–168 per slice).
   Hence the natural split is **5D prefix = coords 1..5, 1D tail = coord 0**.
2. **Tail/prefix decomposition** (`tail_analysis_d6.py` ->
   `tail_analysis_d6.json/.txt`):
   - 1120 points -> **772 distinct 5D prefixes**, with tail-set size histogram
     `{1: 424, 2: 348}` (every T_p is an independent set in C7);
   - 16 exact tail patterns (pattern: #prefixes / product):
     `(4,):212/212`, `(0,2):173/346`, `(1,6):113/226`, `(5,):112/112`,
     `(3,):54/54`, `(1,3):22/44`, `(2,6):22/44`, `(6,):15/15`,
     `(2,):13/13`, `(0,):11/11`, `(1,):7/7`, `(0,3):7/14`, `(0,5):6/12`,
     `(1,5):3/6`, `(3,5):1/2`, `(4,6):1/2`; sum = 1120;
   - every exact tail-pattern group's prefix set is an independent set in
     Z7^5 (all 16 verified exactly).
3. **Per-tail 5D cells.** For each tail t=0..6 the prefix set S_t is
   independent in Z7^5, with sizes
   `{0:197, 1:145, 2:208, 3:84, 4:213, 5:122, 6:151}` (sum 1120).
   Adjacent tail-cell unions S_t ∪ S_{t+1} are all independent in Z7^5,
   with sizes `[342, 353, 292, 297, 335, 273, 348]` and 0 cross-close pairs.
   No S_t or group intersects the d5 M=367 seed beyond 2 total points; the
   start code's 5D prefixes are unrelated to that seed.
4. **Tail-pattern compatibility.** For every pair of exact patterns whose
   tails are incompatible in C7, there are zero cross-close prefix pairs
   (validity of the compressed representation); compatible pairs impose no
   constraint. The seven maximal size-3 independent sets of C7 are
   `{i,i+2,i+4}`; their prefix families Q_i are not independent in Z7^5
   (shared tails across distinct prefixes), so no hidden 367-set union of the
   R1 type was exposed.
5. **Coordinate-wise maximality** (`d6_lift_lib.py`, `collapse_analyze_d6.py`
   -> `collapse_analysis_d6.json/.txt`):
   in the 5D-prefix / 1D-tail representation with 772 active prefixes,
   **0 of the 16,035 inactive prefixes have any allowed tail**, and
   **0 of the 772 active prefixes can be enlarged**. Thus no single-prefix
   tail extension or single-prefix tail-set replacement improves M=1120.

## Search performed (negative)

- `d6_lns.py`: compressed prefix/tail large-neighborhood search
  (ball1/ball2/blocker-release/random-active/cluster/Gibbs moves with exact
  best-independent-set reinsertion). Captured run:
  `--iters 100000 --max-seconds 40 --seed 20261221` -> `d6_lns_40s_output.txt`,
  `d6_lns_log_40s.json`: **1318 iterations, 40.1 s, M 1120 -> 1120, no
  improvements**.
- `d6_sa.py`: a single-point insert/remove simulated-annealing engine in the
  same compressed representation (O(1) insertion-loss evaluation via
  neighbor tail counts) was written during Round 2 but **not executed**
  because the Round-2 wrap-up stop order arrived; it produced no output and
  no claim. It is listed as an unexecuted script, not as evidence.

## Blockers / remaining work

- M=1120 is coordinate-wise maximal in the 5D-prefix/1D-tail representation;
  escaping it needs multi-prefix plateau moves / simulated annealing / gluing
  or a different split (e.g. 4+2 or 3+3). Only 1318 LNS iterations completed;
  the SA engine and deeper multi-prefix searches remain unrun.
- No d6 M>1120 witness, and no baseline-beating M>=1198 witness, was found.

## Files

All files are in this directory. `hashes.sha256` lists SHA-256 of every file
except itself. No `__pycache__`, `.pyc`, binaries, or temp files remain.
