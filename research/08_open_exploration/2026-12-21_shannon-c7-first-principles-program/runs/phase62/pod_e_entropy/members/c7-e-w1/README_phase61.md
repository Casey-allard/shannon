# c7-e-w1 — Phase 61: D153 baseline, all66 swaps, all288 edits, hillclimb — NEW n12 order record `.564248133089241`

| Field | Value |
| :--- | :--- |
| Member | `c7-e-w1` (Pod E, lead `c7-pod-e`) |
| Phase | 61 (`task-242`) |
| Target | Verify D153 baseline rank4/hitting2400/D153/Rphi `.565016543052`; ALL66 swaps exact; ALL288 single-entry edits feasibility/hitting/rank/D/Rphi; permutation hillclimb + SA multiple restarts; report counts/distributions/best/any below record/≤0/wall |
| Status | **Baseline verified exactly; all66 swaps and all288 edits completed (no lower than baseline); 8+8 permutation hillclimb restarts completed. Hillclimb restart independently found Rphi `.5642481330892419`, and w2 order was independently verified with `trie_eval(check_hit=True)`: NEW n12 record Rphi `.564248133089241` (D153,R2 `.3392741907888168`,RJ `.255703781954227`,Rfull `−.147573449896414`,rank4,bad0/2400). Below old D153 baseline by `.000768409963`; still positive above n9 `.429682791149`; no Rphi≤0. SA stage was killed at FINALIZE_NOW before completion; no SA results claimed.** |
| Corridor | unchanged `3.2588407547461085 <= Theta(C7) <= vartheta=3.3176672073940954` |

Prior: [README_phase60.md](README_phase60.md), [README_phase51.md](README_phase51.md).
Natural logs; exact `trie21.trie_eval` and exact φ two-level (no φ-grid).

---

## 0. Baseline verified

D153 baseline K rows RREF order0..11:
```
[[1,0,0,0,4,0,3,2,3,0,0,1],
 [0,1,0,0,2,0,3,1,6,2,0,4],
 [0,0,1,0,0,2,0,2,0,0,3,0],
 [0,0,0,1,0,0,5,0,3,0,0,0]]
```
- **rank4**, all2400 nonzero codewords hit **bad0**, `trie_eval(check_hit=True)` true.
- **D153**, **Rphi `.565016543052443`**, **R2 `.3432971489908163`**,
  RJ `.25736918678559784`, Rfull `−.14757344989641386`,
  H−L `1.176138541481809`, target `1.708459928276`, Ea `2.901287858253706`,
  Cfull `.189889019427542`.
- Matches PHASE60_SYNTHESIS exact value `.565016543052`.

---

## 1. All66 coordinate swaps (exact)

- Every transposition i<j of the 12 columns evaluated with exact permuted
  D-offset trie DP; identity vs baseline difference `4.4e−16`.
- **Best Rphi** `.5650165430524434` at swap(3,6), order
  `[0,1,2,6,4,5,3,7,8,9,10,11]` — **ties baseline** (no lower).
  D153, R2 `.3432971489908172`, RJ `.2573691867855983`.
- **Best R2** `.219495674528479` at swap(3,10), order
  `[0,1,2,10,4,5,6,7,8,9,3,11]`, Rphi `.594763726202084`, D153.
- Below-baseline Rphi count: **0**; all66 exact; wall `.55 s`.

---

## 2. All288 single-entry edits (exact)

- 4 rows×12 columns×6 alternative values; for each: rank_mod7 then
  hitting bad_count all2400 words; feasible exact `trie_eval`.
- **Total288; rank failures0; hitting failures183; feasible105;
  unique rowspaces105.** (All105 feasible exact evaluated.)
- Best Rphi `.565016543052443` at row0 col0 old1→6, D153,
  R2 `.34329714899081676`, RJ `.257369186785598` — **ties baseline**.
- Best R2 `.333540683651627` at row1 col3 old0→6, **D123**,
  Rphi `.570915584356606`; RJ `.272734579143765`; Rfull `−.034369257289`.
- Below-baseline Rphi count among edits: **0**; wall `.71 s`.

---

## 3. Permutation hillclimb and NEW RECORD

- **From identity:** Rphi hillclimb stops at step0 (baseline is local
  optimum under single swaps; Rphi `.5650165430524434`, D153).
  R2 hillclimb moves2 steps to R2 `.072071200935338` (Rphi `.656249973474`,
  D153) — lowering R2 does not lower Rphi.
- **8 random-restart Rphi hillclimbs:** best final Rphi
  **`.5642481330892419`**, R2 `.33927419078881726`, Rfull
  `−.14757344989641386`, D153, reached after6 swap steps.
  (Our `ev_order` printed R_J `.2548781033018157` for this order; the
  authoritative `trie_eval` recomputation below gives R_J
  `.255703781954227` for the w2-identified order; Rphi/R2 match.)
- **8 random-restart R2 hillclimbs:** best R2 `.0666860428484322`,
  Rphi `.681887632082315`, D153, steps5.
- **SA multiple restarts:** script's SA stage was running when
  FINALIZE_NOW terminated the process; **no SA statistics/results were
  saved/completed**; not claimed.

### Independently verified new n12 record candidate

Order `π=[0,1,2,4,5,8,6,9,7,10,11,3]` applied to baseline K0 columns
(gives `K_pi`, rowspace equivalent to w2's listed RREF `K_lead_RREF`):
```
K_lead_RREF =
[[1,0,0,4,0,0,5,0,2,0,1,6],
 [0,1,0,2,0,0,0,2,1,0,4,5],
 [0,0,1,0,2,0,0,0,2,3,0,0],
 [0,0,0,0,0,1,4,0,0,0,0,5]]
```
Independent `trie21.trie_eval(check_hit=True)` on both `K_pi` and
`K_lead_RREF`:
- **rank4**, all2400 nonzero codewords hit **bad0**, `hitting=True`;
- **D153**; **Rphi `.564248133089241`**; **R2 `.3392741907888168`**;
  **RJ `.25570378195422716`**; **Rfull `−.14757344989641386`**;
  H−L `1.1761385414818095`.
- **New n12 Rphi improvement:** below old D153 baseline
  `.565016543052443` by **`.000768409963`**; below prior D141 record
  `.569253308209` by `.005005175`.
- Still positive and above n9 `.429682791149` by `.134565342`;
  **no Rphi≤0**, no R2≤0; R2 `.339274` positive.
- Within completed all66 swaps/all288 edits/16 hillclimb restarts, no
  value below `.564248133089241`; the new record is the best found.

---

## 4. Counts / coverage / timing / artifacts

- **Completed:** baseline exact; all66 swaps (0 below baseline); all288
  edits (rankfail0,hitfail183,feasible105,0 below baseline); 2 identity
  hillclimbs + 8 Rphi +8 R2 random-restart hillclimbs completed.
- **Not completed:** SA restarts (process killed at FINALIZE_NOW during SA;
  no stats saved); no further neighborhood of new record; not exhaustive
  over S12 or general rank4 subspaces; no global optimality proof.
- **Wall:** swaps `.55 s`; edits `.71 s`; baseline/hillclimbs completed
  before SA; overall script ~90 s when killed during SA (not cleanly
  recorded); new-record trie verification ~milliseconds.
- Artifacts: `scripts/n12_d153_search.py` (full algorithm/code);
  `outputs/n12_d153_search.json` (baseline, swaps summary, edits summary,
  hillclimb results, verified new record rows/order/values, stage
  timings/status); copied `trie21.py`, `phi_collision.py`,
  `entropy_lib.py`. No pycache/network/installs/git; writes only member
  directory.

---

## 5. Handoff to lead

- **Baseline D153 verified exact:** rank4,bad0/2400,D153,Rphi
  `.565016543052443`, R2 `.343297148990816`, RJ `.257369186785598`,
  Rfull `−.147573449896414`.
- **All66 swaps:** best Rphi `.5650165430524434` tie at swap(3,6); no
  lower. **All288 edits:** rankfail0, hitfail183, feasible105,
  unique105; best Rphi tie `.565016543052443`; best R2 `.333540683652`
  at row1col3 0→6,D123; no lower Rphi.
- **Hillclimb:** identity Rphi stops0; 8+8 restarts completed; Rphi
  restart found **`.5642481330892419`**; w2 order independently verified
  **NEW RECORD `.564248133089241`**, D153,R2 `.339274190788817`, RJ
  `.255703781954227`, Rfull `−.147573449896414`, rank4,hit true,bad0.
  Improvement over old D153 `.000768409963`; still above n9
  `.429682791149`; no Rphi≤0/R2≤0.
- SA stage killed at FINALIZE_NOW before completion; no SA results
  claimed. No proof; no unconditional Theta claim.
