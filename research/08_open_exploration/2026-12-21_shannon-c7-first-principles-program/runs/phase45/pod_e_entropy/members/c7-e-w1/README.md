# c7-e-w1 — Phase 45: coordinate-order optimization of the n12 non-product witness

| Field | Value |
| :--- | :--- |
| Member | `c7-e-w1` (Pod E, lead `c7-pod-e`) |
| Phase | 45 (`task-203`) |
| Target | Load/verify n12 witness K (rank4,hitting,D149,R2 .040428933615/Rphi .661998980405); evaluate all66 single coordinate swaps; greedy hillclimb/restarts/SA for R2/Rphi; seek further drop toward n9 or ≤0 |
| Status | **Witness verified exactly. All66 single swaps evaluated; R2 dropped sharply to `.019390791170` by swap(3,4), but still above n9 `.006290758767`; Rphi hillclimb dropped to `.597010956279`. No below-n9/≤0.** R2 best order `[0,1,2,4,3,5,6,7,8,9,10,11]` (R2 `.019390791170`, Rphi `.647015195134`, RJ `−.020930932167`, Rfull `−.065035952278`); this is below n6 R2-min a `.021955432225` and below semigroup `2a=.043910864451`. Rphi best order `[0,1,2,5,6,4,3,7,8,9,10,11]` (Rphi `.597010956279`, R2 `.164495308787`), above n9 `.429682791149` and above prior n12 Rphi best `.573899`. No unconditional Theta claim |
| Corridor | unchanged `3.2588407547461085 <= Theta(C7) <= vartheta=3.3176672073940954` |

Prior: [README_phase44.md](README_phase44.md), [README_phase43.md](README_phase43.md).
Natural logs. Witness source:
`runs/phase44/pod_s_spectral/w1_n12_nonsemigroup/outputs/02_verify_witness.json`.

---

## 0. Outcome in one screen

1. **Witness K verified** (`scripts/n12_order_opt.py`):
   - rank **4** over F7; all `7^4−1=2400` nonzero coefficient words:
     **0 hitting bad**.
   - D-trie `D=149` (`Z=3.241831803464918`), MITM10? split n12 yields D149;
     `Ea=3.84309280552469`, `target=2.263053643645233`,
     `Cfull=.111023022266802`, `H−L=1.17613854148181`.
   - Witness values reproduced exactly:
     **R2=.0404289336148249**, **Rphi=.661998980404623**,
     RJ `−.003234735523713`, Rfull `−.065035952278428`.
   - Order-permuted D-trie evaluator (precompute D once, permute offset
     coordinates, trie DP) reproduces baseline and runs ~ms per order.
2. **All66 single coordinate swaps from identity** (wall `.41 s`):
   - **Best R2 = `.0193907911701237`** at **swap(3,4)**,
     order `[0,1,2,4,3,5,6,7,8,9,10,11]`:
     R2 `.019390791170`, Rphi `.647015195134`, RJ `−.020930932167`,
     Rfull `−.065035952278`.
   - **Best Rphi = `.613381447428`** at **swap(3,6)**,
     order `[0,1,2,6,4,5,3,7,8,9,10,11]`:
     R2 `.108498900121`, Rphi `.613381447428`, RJ `.069294429620`.
   - Witness R2 `.040428934` reduced to `.019390791` by one swap: absolute
     drop `.021038142445` (−52.0%); now below n6 a `.021955432225` and
     below 2a `.043910864451`, but still **3.08× n9** `.006290758767`.
3. **Greedy hillclimb (all66 swaps per step):**
   - **R2 from identity:** 1 step to swap(3,4) `.019390791170`; then no
     improving swap (local optimum under single swaps). From best single
     swap: 0 steps (already local optimum). Six random restarts: 3 converge
     to same `.019390791170`, others local minima `.060263`, `.080162`,
     `.227108`.
   - **Rphi from identity:** 3 steps to `.597010956279` at order
     `[0,1,2,5,6,4,3,7,8,9,10,11]`; then no improving swap. From best
     single swap: 2 steps to same. R2 at that point `.164495308787`,
     RJ `.111944386256`, Rfull `−.065035952278`.
   - Six random Rphi restarts: best same `.597010956279`; others
     `.6070–.6121`.
   - Rfull `−.065035952278` invariant under coordinate permutation here
     (as expected for C_full? observed); RJ/R2/Rphi order-dependent.
4. **Random permutations (300, seeded4501):** best R2 `.193608301845`,
   best Rphi `.617324013292`, both worse than hillclimb results.
5. **Best overall among all evaluated orders:**
   - **R2 `.0193907911701237`**, order `[0,1,2,4,3,5,6,7,8,9,10,11]`,
     Rphi `.647015195134`, RJ `−.020930932167`, Rfull `−.065035952278`.
   - **Rphi `.5970109562787642`**, order `[0,1,2,5,6,4,3,7,8,9,10,11]`,
     R2 `.164495308787`, RJ `.111944386256`, Rfull `−.065035952278`.
   - Neither reaches n9 R2 `.006290758767` / Rphi `.429682791149`; no
     R2/Rphi≤0. Best R2 is a new low among tested n12 (below previous
     witness `.040429` and literal `2a=.043911`, below n6 `.021955`) but
     remains above n9; best Rphi is above prior n12 Rphi best `.573899`.
6. **Total wall `28.76 s`** for witness verification, 66 swaps, four greedy
   hillclimbs, 300 random permutations and 12 random-restart hillclimbs.
   No proof/global optimum over S12; no below-n9 claim; no unconditional
   Theta claim; EOH out of scope.

---

## 1. Method / artifacts

- Precompute original `D=K⊥∩{0,±1}^12` (149 offsets, weights u^wt).
  A coordinate order π (new position j←old π[j]) maps each offset tuple
  `d→(d[π[0]],...,d[π[11]])`; weights, D size, hitting, C_full/R_full/Ea/target
  invariant; trie DP over permuted offsets computes EC, EL, EH, Ephi and
  R2=ΣEL−target, Rphi=ΣEP−target, RJ=Σ−lnEC−target,
  Rfull=−lnCfull−target, H−L=ΣEH−target.
- Single swaps: all C(12,2)=66 transpositions of identity order.
- Greedy hillclimb: evaluate all66 swaps from current order, move to strict
  best (tolerance1e−12), repeat to local optimum; restarts from six random
  permutations per objective.
- Random sample:300 uniform permutations.
- Artifacts: `outputs/n12_order_opt.json` (witness verification, all swap
  rows, hill histories, restart paths, random samples, best overall),
  `scripts/n12_order_opt.py`; uses copied `trie21.py`, `phi_collision.py`,
  `entropy_lib.py`. No pycache/network/installs/git; writes only this member
  directory.

**Not done:** full S12 global optimization, multi-swap/tabu/SA beyond greedy
restarts, coordinate order optimization of other n12 witnesses; no
all-n/KKT proof; no below-n9 or ≤0 found.

---

## 2. Handoff to lead

- Witness verified exact: rank4, hitting bad0/2400, D149, R2
  `.040428933615`, Rphi `.661998980405`, RJ `−.003234735524`, Rfull
  `−.065035952278`.
- All66 swaps wall.41s: best R2 `.019390791170` at swap(3,4) order
  `[0,1,2,4,3,5,6,7,8,9,10,11]` (Rphi `.647015195134`, RJ `−.020930932167`);
  best swap Rphi `.613381447428` at swap(3,6) order
  `[0,1,2,6,4,5,3,7,8,9,10,11]` (R2 `.108498900121`).
- Greedy R2 local optimum `.019390791170` (1 step); Rphi local optimum
  `.597010956279` order `[0,1,2,5,6,4,3,7,8,9,10,11]` (R2 `.164495308787`,
  RJ `.111944386256`). Six random restarts each; best same; other local
  minima tabulated. Random300 best R2 `.193608`.
- Both bests still above n9 `.006290758767/.429682791149`; no below/near
  n9 or R2/Rphi≤0. New n12 R2 `.019391` below n6 `.021955` and semigroup 2a,
  but above n9 (3.08×). No proof; no unconditional Theta claim.
