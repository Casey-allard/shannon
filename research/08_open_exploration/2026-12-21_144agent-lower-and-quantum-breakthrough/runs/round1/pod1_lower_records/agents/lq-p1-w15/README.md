# lq-p1-w15 — d=7 P4-tail / band / structured lift analysis of the M=3686 seed

**Agent:** `lq-p1-w15` (Pod 1, `pod1_lower_records`, Round 1)
**Scope:** exact structural analysis of the d=7 seed `seeds/d7_M3686.txt` and
P4-tail / band / structured-lift searches for a 0-conflict code with `M > 3686`.

## Bottom line

- **Best verified M in this agent's directory: M = 3686, namely the read-only
  campaign seed only.** It was independently re-verified here by two exact
  methods (packed-bitmask neighborhood query and direct pairwise cyclic
  Chebyshev check over all 6,791,455 pairs); SHA-256 of the seed is
  `a03c223141d149a98af5b91ca3cd2061d6bf6688b0fcc9c0dfd68a8175f80c9a`.
- **No witness with M > 3686 was found or saved.** M=3686 is **not** a new
  record and **does not beat the certified baseline**; the least integer
  beating `3.2588407547461085` in d=7 is **M = 3904** (exact
  `Fraction` comparison in `verify_seed_d7_output.json`;
  `3686^(1/7) = 3.232272032089433`).
- Exact negative evidence: in the compressed 5D-prefix / 2D-tail
  representation the seed is **coordinate-wise maximal** — all 16,097
  inactive prefixes have zero allowed tail cells, and none of the 710 active
  prefixes can be enlarged by replacing its tail set with a larger
  independent set compatible with all neighbors.

## Exact structural findings

1. **Seed validity** (`analyze_seed.py` -> `seed_analysis.json/.txt`):
   M=3686 distinct points in `[0,6]^7`, 0 conflicts by both methods;
   pair-far-coordinate histogram has minimum 1 (no pair all-far=0);
   translation symmetries: none; affine monomial (coordinate permutation +
   translation) symmetries: identity only; affine rank over F7 = 7.
2. **1D fiber occupancy** (`analyze_seed.py`): coordinates 0–4 are nearly
   balanced (slice counts 506–550); coordinates 5 and 6 are strongly
   unbalanced:
   coord 5 = `[375,726,375,387,714,375,734]`,
   coord 6 = `[383,714,387,375,726,375,726]`.
3. **2D tail structure** (`analyze_tail.py` -> `tail_analysis.json/.txt`):
   the last two coordinates use only **21 of 49** cells of `C7^2`; every
   prefix has a small tail set (multiplicity histogram `{2:338, 3:5, 7:5,
   8:330, 10:32}`); there are 710 distinct 5D prefixes. Each per-prefix
   tail set is independent in `C7^2` (sizes up to 10).
4. **Exact tail-pattern groups** (`analyze_compat.py` ->
   `compat_analysis.json/.txt`; `extract_367_sets.py`):
   the 710 prefixes split into 8 exact tail-pattern groups
   `P0..P7` with `(num_prefixes, tail_size)` =
   `P0:(327,8)`, `P1:(315,2)`, `P2:(32,10)`, `P3:(20,2)`, `P4:(5,7)`,
   `P5:(3,8)`, `P6:(5,3)`, `P7:(3,2)`.
   Every group's prefix set is an independent set in `Z7^5`.
   The 10-tail pattern of P2 is the union of the 8-tail pattern of P0 and
   the 2-tail pattern of P1.
5. **Four hidden 367-element d=5 independent sets** (`extract_367_sets.py`
   -> `extract_367_sets.json/.txt`):
   `X1 = P1∪P2∪P3`, `X2 = P0∪P2∪P5∪P6`,
   `X3 = P0∪P2∪P4∪P5`, `X4 = P0∪P2∪P4∪P7`.
   All four have size 367 and are exact 0-conflict independent sets in
   `Z7^5`. Pairwise intersections:
   `|X1∩X2|=|X1∩X3|=|X1∩X4|=32`, `|X2∩X3|=362`, `|X2∩X4|=359`,
   `|X3∩X4|=364`. None is a translate of the d5 M=367 seed
   (intersections 4/10/10/10).
6. **Tail compatibility / cell unions** (`analyze_groups.py`,
   `analyze_compat.py`): per-tail-cell prefix sets `S_t` are independent in
   `Z7^5`; for all 26 adjacent tail-cell pairs in the support,
   `S_t ∪ S_t'` is independent in `Z7^5`, with maximum union size 367
   (attaining the d5 record size; no d5 set larger than 367 was exposed).
7. **Enumeration of maximal independent sets of `C7^2`**
   (`enum_mis.py` -> `mis_c7sq_summary.json`, `mis_c7sq.json`):
   83,181 maximal independent sets, size histogram
   `{7:28, 8:9016, 9:73157, 10:980}`; `alpha(C7^2)=10` (980 maximum sets).
8. **Compressed-state maximality** (`lift_lib.py`, `collapse_analyze.py` ->
   `collapse_analysis.json/.txt`): `M=3686`, 710 active prefixes, 0 bad
   active states, `inactive_with_allowed = 0` among all 16,097 inactive
   prefixes, `active_enlarge_count = 0`. So no single-prefix addition or
   single-prefix tail enlargement improves the seed.

## Search scripts and status

- `lns_lift.py` implements a large-neighborhood search in the compressed
  prefix/tail state (ball radius 1/2, blocker-release and random-active
  moves; exact MIS recomputation via `lift_lib.py`). Only a short smoke run
  was executed after the harness restart (`lns_smoke_output.txt`,
  `lns_smoke_log.json`: 2 iterations, 2.66 s, M 3686 -> 3686, no
  improvements). No long LNS run is claimed.
- No `witness_*.json` was produced because no M > 3686 was found.
- `verify_witness.py` is the standalone two-method exact verifier for this
  directory (it also verified the seed via `--seed-d7` -> 
  `verify_seed_d7_output.json/.txt`); it reports exact `Fraction` baseline
  comparison, SHA-256, and exits non-zero on any bad witness.

## Blockers / remaining work

- The seed is only coordinate-wise maximal at the 5D-prefix / 2D-tail
  level; escaping it requires multi-prefix rearrangements (LNS/tabu/gluing)
  or a different split (e.g. 4+3 or 6+1) / new structured lift. The short
  smoke run does not rule these out. No certified-baseline improvement
  (M >= 3904) was reached.
