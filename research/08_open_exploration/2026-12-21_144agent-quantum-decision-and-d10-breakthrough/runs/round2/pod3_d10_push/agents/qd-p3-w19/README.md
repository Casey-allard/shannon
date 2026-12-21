# qd-p3-w19 — Round 2: structural anatomy of the canonical-PS d=10 M=134753 witness and its 32 size-367 cosets

- **Agent:** `qd-p3-w19` (Pod 3, Round 2, all-d10 reallocation; Round-1 dir read-only)
- **Tree:** `tree-a7e8c2de89848c9d`
- **Write scope:** this directory only. No new agents, no git, no installs, no protected paths.
  Pinned Python `/opt/homebrew/opt/python@3.15/bin/python3 -B -W error`, `CUDA_VISIBLE_DEVICES=""`.
- **Input:** copy of round-1 `qd-p3-w02/witness_d10_M134753_canonicalPS.json`
  (sha256 `661c3bf2aa8f9778f7ba12f23062024c9a1447252c9565c0ab3e25d5d1921e94`, M=134753, d=10,
  unique points). Also read-only copies of prior d5 canonical data (`input_canonical_d5_base_data.json`)
  and campaign d5 M367 seed (`input_d5_M367_seed.txt`).
- **Target:** M >= 135093 to beat `B = 3.2588407547461085` at d=10 (need +340 over 134753).
- **STATUS:** **no new witness; no improvement over M=134753; target 135093 NOT reached; no baseline beat.**
  All structural claims below are independently recomputed with exact integer bitmasks and exact
  MIS/FFT checks. No new witness JSON was materialized because no improving replacement was found.

## Headline findings

1. **Independent re-derivation of per-coset allowed sets (corrected explicit masks, no 1-D shortcut):**
   with the first-5-coordinates coset decomposition, used cosets = 710,
   `fibre histogram = {8:335, 19:3, 26:5, 341:5, 348:3, 359:327, 367:32}`.
   (The last-5-coordinate decomposition gives `{8:335, 19:5, 26:3, 341:3, 348:5, 359:327, 367:32}`;
   both are correct for their projection; w02's README reported the last-5 one.)
   Per-coset allowed sizes exactly reproduce qd-pod3's corrected numbers:
   - fibre 8: allowed **8** (45 cosets) or **16** (290 cosets);
   - fibre 19: allowed **28** (3);
   - fibre 26: allowed **43** (5);
   - fibre 341: allowed **11619** (5);
   - fibre 348: allowed **12531** (3);
   - fibre 359: allowed **{14123:44, 14414:29, 14636:56, 14981:198}** (327);
   - fibre 367: allowed **16807** (32).
   Global single-point addable recomputed over all 16807 cosets = **0** (matches maximality).
2. **The 32 size-367 cosets are genuinely isolated free blocks.** Each has degree 0 among used
   cosets (no other used coset differs by a cube vector) and `allowed(c) = Z7^5` (all 16807 points).
   All 32 fibres are **exactly the canonical Polak–Schrijver d5 code `I`** (367 points, 8 private
   pairs; no translate needed, 32 identical fibres). Therefore any one (or all 32) can be replaced
   independently by any independent set in C7^5; they are pairwise non-adjacent and adjacent to
   no other used coset. Current size equals the best known d5 size 367. **A d5 independent set of
   size 378 would add 32*11=352 and reach 135105 >= 135093; a 368-code would give 134785 (+32),
   still short.** We found no d5 code >367.
3. **Large non-isolated cosets (341/348/359) are rigid around known codes.** Their neighbours are
   only size-8 (R/PH/PV translates), size-19 (XV) and size-26 (XH) fibres.
   - exact 1-for-2 local check over **all 335 large cosets**: **0 improvements**; in fact the
     number of points blocked only by a given fibre point (`C_p`) is 0 for every point of the
     359- and 348-fibres, and ≤1 for the 341-fibres.
   - blocker-multiplicity census: among `allowed(c)\J` the minimum blocker multiplicity is **2**
     for 359/348 fibres (so no point can become addable by removing a single fibre point);
     for 341 fibres min is 1 with exactly 2 such points; for the isolated 367 fibres min is 1
     with exactly 8 points (the 8 private neighbours of the canonical code).
   - translations of known d5 codes: **no translate of I (367), X (367), seed (367) or B (359)
     fits inside allowed(c) for any 341/348 coset**; for every 359 coset the only fitting translate
     is the current fibre `B` itself (1 shift per coset, 327 total; I/X/seed: 0 shifts).
   - bounded LNS on one representative of each group with k=2..5 random removals found pools
     of at most 6 points and exact alpha always = k (no gain). This is a bounded heuristic, not
     an exact alpha(allowed) proof for the ~12k–15k allowed sets.
4. **Fibre characterization: all fibres of a given size are a single fixed set (no translations):**
   - size 8: `PH` (19 cosets), `R` (290), `PV` (26);
   - size 19: `XV` (3); size 26: `XH` (5);
   - size 341: `X0 ∪ XV` (5); size 348: `X0 ∪ XH` (3);
   - size 359: `B = I\R` (327); size 367: `I` (32).
   Exactly the 7-block canonical Gao product `B×B, R×X0, PH×XH, PV×XV, X0×R, XH×PV, XV×PH`
   (with overlap cosets receiving the corresponding unions).

## Exact commands (run from this directory, pinned interpreter, CUDA hidden)

```text
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error anatomy_allowed.py
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error fibre_characterization.py
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error small_allowed_alpha.py
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error refill_known_codes.py
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error refill_local_swaps.py
```

### Method notes (independence / bug avoidance)

`an_lib.py` builds every fibre neighbourhood as an explicit `16807`-bit Python-int mask from a
fresh bool array (`N(J) = union_{p in J} union_{o in {-1,0,1}^5} {p+o}`); `allowed(c)` is
`FULL ^ union N(J_d)` over used cosets `d` adjacent to `c` (`d-c in {-1,0,1}^5`, `d != c`).
No 1-D string mask arithmetic is used. Python-int bit counts give exact allowed sizes; they match
the round-1 corrected table exactly. Global addability loops over all 16807 cosets and gives 0.

## Outputs and evidence

- `anatomy_allowed.py` → `anatomy_allowed.json` (+ `anatomy_allowed_stdout.txt`): histograms, allowed
  size/degree distributions by fibre size, 32 isolated-coset records, large-coset neighbour patterns,
  global single-addable = 0.
- `fibre_characterization.py` → `fibre_characterization.json` (+ stdout): exact identification of
  all 9 unique fibre sets as named canonical sets (shift [0,0,0,0,0]) and blocker-multiplicity
  histograms.
- `small_allowed_alpha.py` → `small_allowed_alpha.json` (+ stdout): exact induced-subgraph MIS for
  all 343 small allowed sets: size8 → α=8 (335/335; allowed 8:45, allowed16:290), size19 allowed28
  → α=19 (3/3), size26 allowed43 → α=26 (5/5). No gain; optimal independent sets explicitly
  verified as subsets of allowed and pairwise independent.
- `refill_known_codes.py` → `refill_known_codes.json` (+ stdout): FFT cross-correlation tests of all
  16807 translations of I/X/B/seed against every large allowed set, every zero verified exactly in
  integer arithmetic. No improvement; details in headline item 3.
- `refill_local_swaps.py` → `refill_1for2.json` (+ stdout): exact 1-for-2 check over all 335
  large non-isolated cosets; 0 improvements; candidate-size statistics (max 1 for 341, 0 for
  348/359). Plus bounded k≤5 LNS observations described above (not stored as a separate JSON;
  logged in this README and reproducible with the same script pattern).

## Honest limitations / blockers

- No new witness above M=134753; no target reach. The only slack found is the 32 isolated 367
  cosets, whose free-block value is realised only if a d5 independent set >367 is found (needs
  about 378 to reach 135093 by replacing all 32). No such d5 code exists in our inputs or tests.
- `alpha(allowed(c))` for the large (~11.6k–15k vertex) allowed sets is **not** computed exactly;
  only exhaustive 1-for-2 checks, 1-for-2/no-translate tests and bounded random k≤5 LNS were run.
  We did not run an exact MILP or full automorphism orbit (3840 normalized sign×permutation images
  of I exist) over these sets.
- All work is read-only on round-1 outputs; no protected paths, no git, no installs, no new agents.
