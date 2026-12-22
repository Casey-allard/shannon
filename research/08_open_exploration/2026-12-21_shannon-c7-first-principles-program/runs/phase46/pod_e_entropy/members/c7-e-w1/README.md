# c7-e-w1 — Phase 46: D171 witness verification, all66 swaps, all288 single-entry edits — R2 NEGATIVE found

| Field | Value |
| :--- | :--- |
| Member | `c7-e-w1` (Pod E, lead `c7-pod-e`) |
| Phase | 46 (`task-206`) |
| Target | Load/verify n12 D171 witness; all66 coordinate swaps; all288 single-entry edits with rank4/hitting/D-trie/R2,Rphi; seek below n9 `.006290758767/.429682791149` or ≤0 |
| Status | **Witness verified exactly. R2≤0 FOUND:** swap(6,11) gives **R2=−.09165432488816094** (D171, rank4, hitting bad0/2400, Rphi `+.631184166760447`); single edit row3 col7 0→5 gives **R2=−.012314902274766** (D149, rank4, hitting bad0, Rphi `+.658238108060676`). Both independently confirmed by full brute `3^12=531441` D enumeration matching MITM. Best Rphi among all moves `.595788038084916` (swap(4,6)), still above n9 `.429682791149`; no below-n9 Rphi. True gap `H−L=1.176138541481809>0` and Rphi positive; negative R2 is a counterexample to positivity of this lower-bound functional, **not** a Θ(C7) contradiction; corridor unchanged; no unconditional Theta claim |
| Corridor | unchanged `3.2588407547461085 <= Theta(C7) <= vartheta=3.3176672073940954` |

Prior: [README_phase45.md](README_phase45.md), [README_phase44.md](README_phase44.md).
Natural logs. Witness K rows:
`[[4,5,0,5,2,1,1,3,4,4,0,0],[5,3,4,5,5,6,5,3,1,2,0,0],[0,0,0,0,0,0,1,2,3,2,0,0],[0,0,0,0,0,0,5,0,0,1,2,3]]`.

---

## 0. Outcome in one screen

1. **D171 witness verified** (`scripts/n12_d171_search.py`):
   - `rank_mod7=4`; all2400 nonzero coefficient words hit: **bad0**.
   - D-trie `D=171`, `Z=3.241831803464918`; `Ea=4.128111492897207`,
     `target=2.4308904905821866`, `Cfull=.10750839906863437`,
     `H−L=1.176138541481809`.
   - **R2=.013283064285295687**, **Rphi=.6382588223950361**,
     RJ `−.059821711058444`, Rfull `−.200704186986727`.
   - Values match PHASE45_SYNTHESIS. Numeric note: `.013283064285 >`
     n18 `2b=.012581517534`; the brief/synthesis wording "below n18's2b"
     is numerically reversed; it is below n6 a `.021955432225` and below
     2a `.043910864451`, but above n9 b `.006290758767` (2.11×).
2. **All66 coordinate swaps from witness** (wall `.18 s`; D=171/hitting/rank
   invariant):
   - **Best R2 = `−.0916543248881605`** at **swap(6,11)**, order
     `[0,1,2,3,4,5,11,7,8,9,10,6]`:
     - **R2 `−.091654324888161` (≤0)**, Rphi `+.631184166760447`,
       RJ `−.154220326134438`, Rfull `−.200704186986727`,
       H−L `1.176138541481809`, D171.
     - K after swap:
       `[[4,5,0,5,2,1,0,3,4,4,0,1],[5,3,4,5,5,6,0,3,1,2,0,5],
       [0,0,0,0,0,0,0,2,3,2,0,1],[0,0,0,0,0,0,3,0,0,1,2,5]]`.
   - **Best Rphi = `+.595788038084916`** at **swap(4,6)**, order
     `[0,1,2,3,6,5,4,7,8,9,10,11]`:
     R2 `+.082276316423258`, RJ `−.003073381449739`; Rphi above n9
     `.429682791149`.
   - Witness R2 `.013283064`; swap(6,11) decreases it by `.104937389` to
     negative. This is a verified **R2≤0** counterexample to empirical R2
     positivity; not below-n9 Rphi.
3. **All288 single-entry edits** (4 rows×12 cols×6 alternatives; wall
   `.40 s`):
   - Rank4 failures **0**; hitting failures **206**; feasible rank4+hitting
     **82**.
   - **Best R2 = `−.0123149022747659`**, edit **row3 col7 old0→5**:
     - K `[[4,5,0,5,2,1,1,3,4,4,0,0],[5,3,4,5,5,6,5,3,1,2,0,0],
       [0,0,0,0,0,0,1,2,3,2,0,0],[0,0,0,0,0,0,5,5,0,1,2,3]]`.
     - **R2 `−.012314902274766`**, Rphi `+.658238108060676`,
       RJ `−.053207557048809`, Rfull `−.09618511177124`,
       H−L `1.176138541481809`, D149,Z3.241831803464918.
   - **Best Rphi among feasible edits = `.6382588223950361`** (no edit beats
     witness Rphi; several edits tie exactly on D/EC/Rphi/R2/D171, including
     row1col2 4→3 whose trie stats match baseline exactly even though union
     rank with K is5 — record as observed tie; best values unchanged).
4. **Independent verification** (`outputs/independent_bruteforce_verify.json`):
   enumerated all `3^12=531441` signed offsets `{0,±1}^12`, filtered
   `K d=0 mod7`, rebuilt D/weights/trie from scratch (no MITM):
   - swap(6,11): `D=171,Z=3.241831803464918`, Ea `4.128111492897207`,
     target `2.4308904905821866`, **R2 `−.09165432488816094`**,
     Rphi `.631184166760447`, RJ `−.1542203261344377`,
     Rfull `−.200704186986732`, H−L `1.1761385414818095` — exact MITM match.
   - edit row3col7: `D=149,Z=3.241831803464918`, Ea `3.931516899691751`,
     target `2.315123286148564`, **R2 `−.012314902274766`**,
     Rphi `.6582381080606758`, RJ `−.0532075570488089`,
     Rfull `−.0961851117712427`, H−L `1.176138541481809` — exact match.
   - Both candidates rank4, bad0/2400.
5. **Interpretation/caveats:**
   - **R2 ≤ 0 is real under the validated convention**
     `R2=ΣE[−ln C_i]−E[a]ln(1/u)`. It shows this finite-level lower-bound
     functional is not guaranteed positive (like R_J/Rfull can be negative).
   - It does **not** contradict the entropy gap: `H−L=1.176138541482>0`,
     `Rphi=+.631/.658>0`; neither Rphi below n9 `.429682791149` nor any
     Θ(C7) bound/corridor moved. No R2/Rphi≤0 for Rphi; R2≤0 yes.
   - Negative R2 candidates are valid hitting crystals (rank4, bad0), so
     any claim "R2>0 always" is refuted numerically; no proof of global
     nonnegativity exists. No below-n9 Rphi; no all-n proof; no unconditional
     Theta claim; EOH out of scope.
6. **Time:** witness verify+D-trie `.004 s`;66 swaps `.18 s`;288 edits
   `.40 s`; full script `.58 s`; brute independent check ~`.05 s` per
   candidate (3^12 enumeration). No pycache/network/installs/git.

---

## 1. Artifacts / method

- `scripts/n12_d171_search.py`: rank mod7, hitting all2400 coeff words,
  MITM D-trie baseline; precompute witness D and permute offsets for all66
  swaps; all288 edits filtered by rank4 and hitting, then MITM D-trie
  evaluation D/R2/Rphi/RJ/Rfull/H−L.
- `outputs/n12_d171_search.json`: witness, all swap rows, all feasible edit
  rows, failure counts, best values, timings.
- `outputs/independent_bruteforce_verify.json`: full 3^12 independent
  verification of both negative-R2 candidates.
- Uses copied `trie21.py`, `phi_collision.py`, `entropy_lib.py`.
- Not done: iterative combined hillclimb/SA/tabu beyond first-neighborhood
  scans (w2/w4); full S12 or multi-edit search; no below-n9 Rphi; no proof;
  no unconditional Theta claim.

---

## 2. Handoff to lead

- Witness exact D171: rank4,bad0/2400,R2 `.013283064285295687`,
  Rphi `.6382588223950361`, RJ `−.059821711058444`, Rfull
  `−.200704186986727`, H−L `1.176138541481809`.
- **R2 NEGATIVE found and independently brute-verified:**
  - all66 swaps: **swap(6,11)** order `[0,1,2,3,4,5,11,7,8,9,10,6]`:
    **R2=−.09165432488816094**, D171, bad0, rank4, Rphi
    `+.631184166760447`, RJ `−.154220326134438`, Rfull `−.2007041869867`.
    Best swap Rphi `.595788038084916` at swap(4,6), R2 `.0822763164`.
  - all288 edits: rankfail0, hitfail206, feasible82; **row3 col7 0→5**:
    **R2=−.012314902274766**, D149, bad0, rank4, Rphi
    `+.658238108060676`, RJ `−.053207557048809`, Rfull
    `−.09618511177124`. Best edit Rphi `.638258822395` (no improvement).
- Both negative R2 confirmed by full 3^12 enumeration; Rphi remains positive
  and above n9 `.429682791149`; H−L `1.176138541482>0`; no Θ counterexample;
  corridor unchanged; no unconditional Theta claim.
- Update: numeric note n12 D171 `.013283064>` n18 2b `.012581518` (synthesis
  "below" wording reversed); still below n6 a `.021955432`.
