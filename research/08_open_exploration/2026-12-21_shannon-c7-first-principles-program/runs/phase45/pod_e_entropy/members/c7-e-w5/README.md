# c7-e-w5 — Phase 45: n12 witness verified; permutation search cuts R2 to .019390791170, Rφ to .597010956279; no approach to n9

**Member:** `c7-e-w5`, timeline `tree-6be26c8968d658d3`, task `task-203`. **Harness PASS 3/3** (`outputs/ptc_phase45_report.json/.txt`).

## Independent witness verification
K12 witness rows rank **4** (pivots `[0,1,2,9]`); all **2400** nonzero codewords hit `{3,4}` (**bad0**); independent enumeration of all `3^12=531441` box offsets gives **D=149**, `Z=3.241831803465`, weight histogram `{0:1,3:4,4:2,5:6,6:10,7:12,8:30,9:38,10:30,11:14,12:2}`. Independent D-trie:
- `Ea=3.843092805525`, target `2.263053643645`, `C_full=.111023022267`
- **R2=.040428933615**, **R_phi=.661998980405**, **R_J=−.003234735524**, **R_full=−.065035952278** — matches witness `<1e−12`.

## Permutation action and search (D149 invariant)
Coordinate permutation acts on columns; box/weights permutation-invariant so rank,hitting,D149,Z,weight histogram,Ea,target,C_full,R_full are invariant; R2/Rφ/RJ order-dependent.

- **All 66 single swaps:**
  - **min R2 `.01939079117012943`** at swap `(3,4)`, order **[0,1,2,4,3,5,6,7,8,9,10,11]**; Rφ `.647015195134`, RJ `−.020930932167`, Rfull `−.065035952278`.
  - **min Rφ `.6133814474277286`** at swap `(3,6)`, order **[0,1,2,6,4,5,3,7,8,9,10,11]**; R2 `.108498900121`, RJ `.069294429620`.
- **Greedy hillclimb (all swaps):** R2 reaches `.01939079117012943` in1 step (same swap(3,4)); Rφ reaches **`.5970109562787695`** in3 steps at order **[0,1,2,5,6,4,3,7,8,9,10,11]** (R2 `.164495308787`, RJ `.111944386256`).
- **400 random permutations:** best R2 `.132698410012`, best Rφ `.599118344669` — worse than swaps/hillclimb. 10 random-restart R2 hillclimbs (max5 steps) also done; all above.
- All R2/Rφ positive; best R2 `.019391` is `< witness .040429` (~52% lower) but still **far above n9 `.006290758767`**; best Rφ `.597011` improves witness `.661999` but is above prior n12 Rφ best `.573899` and **far above n9 `.429682791149`**. No R2/Rφ≤0, no below-n9.

## Audit
- **w1 `n12_order_opt.json`:** **INVALID/truncated JSON** at audit run (`Expecting value line2111`, 26896 bytes incomplete); no w1 values accepted; no w1 claim.
- **w2 `01_order_search.json`:** eval_count **2200**; min R2 `.019390791170124544` at swap(3,4) order `[0,1,2,4,3,5,6,7,8,9,10,11]`; min Rφ `.5970109562787647` at order `[0,1,2,5,6,4,3,7,8,9,10,11]`; matches independent values to `<1e−10`; all-swap min Rφ swap(3,6) `.6133814474277242`; `any_R2/Rphi_le_0=False`,`below_n9=False`,`D_all_149=True`. No drop claim.
- **w3 `01_order_theory.json`:** witness rank4,D149,Z match; permutation action `Kπ=K Pπ`, `K⊥→PᵀK⊥`, `D→PᵀD`; box/weights invariant; only R2/Rφ/RJ order-dependent; separating-prefix counts; **no rearrangement/optimal-order theorem**, no overclaim; theory only.
- **w4 `n12_perm_search.json`:** delivered; witness D149/Z/target verified; all-swap min R2 `.0193907911701241` and hill Rφ `.5970109470547382` match independent to ~`1e−8` (φ grid interpolation difference; minor flag); restarts/SA killed at deadline, no additional minima saved; `hill_Rphi.R2=None` unsaved; no below/negative claim.
- **No R2/Rφ≤0 or below-n9 value**; permutation search is heuristic (66 swaps + greedy + 400 random + limited restarts), not global order optimality; no all-n proof; no unconditional Θ claim; corridor unchanged; EOH out of scope.

Run: `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/phase45_harness.py`.
