# c7-e-w1 — Phase 47: R_phi optimization around R2-negative n12 witnesses A/B

| Field | Value |
| :--- | :--- |
| Member | `c7-e-w1` (Pod E, lead `c7-pod-e`) |
| Phase | 47 (`task-209`) |
| Target | Load/verify Witness A/B; all66 swaps + all288 single-entry edits each with rank4/hitting/D-trie/R2/Rphi; hillclimb Rphi; report best rows/orders/Rphi/R2/D/coverage/timing; seek Rphi below n9 `.429682791149` or ≤0 |
| Status | **A/B verified exactly. All66 swaps and all288 edits each evaluated. Best Rphi found `.5871870592492541` (D171, R2 `.096356606308`, RJ `.006419260028`, Rfull `−.200704186987`), matching Phase46 best `.587187`, still above n9 `.429682791149` and prior n12 Rphi best `.573899`; no Rphi≤0. Best R2 remains negative `−.09165432488816094` at Witness A; B edits yield third negative R2 `−.0190055331404473`. No unconditional Theta claim** |
| Corridor | unchanged `3.2588407547461085 <= Theta(C7) <= vartheta=3.3176672073940954` |

Prior: [README_phase46.md](README_phase46.md), [README_phase45.md](README_phase45.md).
Natural logs. `R2=ΣE[−ln C_i]−target`, `Rphi=ΣE[φ(C_i)]−target`,
`target=E[a]ln(1/u)`, `Ea=Σw wt/Z`, `Cfull=Σ(w/Z)^2`.

---

## 0. Outcome in one screen

1. **Witnesses verified:**
   - **A** (swap6↔11 of D171): rank4, hitting bad0/2400, **D171**:
     R2 **−.09165432488816094**, Rphi **+.631184166760447**,
     RJ `−.154220326134438`, Rfull `−.200704186986727`,
     H−L `1.176138541481809`, Z3.241831803465, Ea4.128111492897.
   - **B** (edit D171 row4 col7 0→5): rank4, bad0/2400, **D149**:
     R2 **−.01231490227476595**, Rphi **+.658238108060676**,
     RJ `−.053207557048809`, Rfull `−.096185111771239`,
     H−L `1.176138541481809`, Z3.241831803465, Ea3.931516899692.
2. **All66 coordinate swaps from each** (D invariant):
   - **A:** best Rphi **`.595788038084916`** at local swap(4,8);
     R2 `.082276316423`. Best R2 remains witness `−.091654324888` (swap5,9
     gives same negative value); wall `.267 s`.
   - **B:** best Rphi **`.608158046014225`** at swap(4,6);
     R2 `.082925689466`; best swap R2 `−.080707198636639` at swap(5,10),
     Rphi `+.654710855201263`; wall `.170 s`.
3. **All288 single-entry edits each** (4×12×6 alternatives; rank4 + hitting
   all2400 filtered; full D-trie):
   - **A:** rankfail0, hitfail206, **feasible82**; best Rphi
     `.631184166760447` (no edit beats witness); best R2
     `−.09165432488816094` (no edit below witness); wall `.350 s`.
   - **B:** rankfail0, hitfail207, **feasible81**; best Rphi
     **`.6260088803620287`** at row1 col10 old0→6, **D151**,
     R2 `.000929010347704`, RJ? positive; best R2
     **`−.0190055331404473`** at row1 col10 old0→3, **D149**,
     Rphi `.648368687778258` (third negative R2 witness, matches Phase46
     Pod V); wall `.420 s`.
4. **Greedy combined swap+edit Rphi hillclimb** (each step evaluates all66
   swaps and all288 edits; stops when no candidate reduces Rphi):
   - **A from witness:** step1 swap → Rphi `.595788038085`, R2
     `.082276316423`, D171; step2 swap → **Rphi `.5871870592492541`**,
     R2 `.096356606308`, D171; stop. From best swap: 1 swap to same.
   - **B from witness:** step1 swap → Rphi `.608158046014`, R2
     `.082925689466`, D149; step2 edit → Rphi `.595788038085`, R2
     `.082276316423`, D171; step3 swap → **Rphi `.5871870592492545`**,
     R2 `.096356606308`, D171; stop. From best swap: edit→swap to same.
   - Best Rphi local state (D171):
     ```
     [[4,5,5,0,4,1,0,3,2,4,0,1],
      [5,3,5,4,1,6,0,3,5,2,0,5],
      [0,0,0,0,3,0,0,2,0,2,0,1],
      [0,0,0,0,0,0,3,0,0,1,2,5]]
     ```
     Rphi **`.5871870592492541`**, R2 `.0963566063076971`,
     RJ `.00641926002764448`, Rfull `−.200704186986727`,
     H−L `1.176138541481809`, D171. (B's convergent state has same
     R2/Rphi/Rfull,D171; R_J `.0035283973111`; tiny state/order tie.)
5. **Targets/positivity:** best Rphi `.587187059249` remains **above n9
   `.429682791149`** (1.367×) and above prior n12 Rphi best `.573899143626`;
   no Rphi≤0, no below-n9 Rphi. Best R2 remains negative
   `−.091654324888`; B edits produce another negative R2
   `−.019005533140`. R2≤0 is real/verified; H−L `1.176138541482>0` and
   Rphi positive; no Θ(C7) contradiction; corridor unchanged.
6. **Total script wall `9.42 s`** (both witnesses: verification, swaps, edits,
   four combined hillclimbs). No proof/global optimum over all crystals;
   no below-n9 or Θ counterexample; no unconditional Theta claim.

---

## 1. Method / artifacts

- `scripts/n12_rphi_opt.py`: rank mod7, hitting check over all2400 nonzero
  F7^4 coefficient words; baseline MITM D-trie; D precomputed for fast swap
  permutation; edits filtered by rank4+hitting then full `trie_eval`; all
  D-trie parameters R2/Rphi/RJ/Rfull/H−L recorded.
- Combined hillclimb: at each state evaluate all66 coordinate swaps
  (order-dependent D-trie on permuted offsets) and all288 single-entry edits
  (rank/hit/D-trie); move to strict best Rphi improvement; repeat until no
  improvement; start from witness and best swap; histories saved.
- Artifacts: `outputs/n12_rphi_opt.json` (A/B baseline, all swap rows, all
  feasible edit rows, failure counts, hill histories/final K, best overall),
  `scripts/n12_rphi_opt.py`; uses copied `trie21.py`, `phi_collision.py`,
  `entropy_lib.py`. No pycache/network/installs/git; writes only this member
  directory.

**Not done:** multi-entry edits, shears/generator row ops, longer SA/tabu,
random-restart multistart beyond witness/best-swap; global S12/global
crystal search; no below-n9 Rphi or Rphi≤0; no proof.

---

## 2. Handoff to lead

- A verified D171: rank4,bad0/2400,R2 `−.091654324888`,Rphi
  `+.631184166760`,RJ `−.154220326134`,Rfull `−.200704186987`.
  B verified D149: rank4,bad0,R2 `−.012314902275`,Rphi `+.658238108061`.
- Swaps/edits:
  - A swaps best Rphi `.595788038084916`; A edits feasible82 best Rphi
    `.631184166760` (no improvement), best R2 witness `−.091654324888`.
  - B swaps best Rphi `.608158046014225`; B edits feasible81 best Rphi
    `.626008880362` at row1 col10 0→6,D151; best R2 `−.0190055331404473`
    at row1 col10 0→3,D149 (third negative R2).
- Combined swap+edit Rphi hillclimb from both witnesses converges to
  **Rphi `.587187059249`**, R2 `.096356606308`, RJ `.006419260028`,
  Rfull `−.200704186987`, D171; local optimum under these moves. Matches
  Phase46 best `.587187`; still above n9 `.429682791149` and prior n12
  `.573899`. No Rphi≤0/below-n9; R2 negative remains; H−L positive; no Θ
  contradiction; corridor unchanged; no unconditional Theta claim.
