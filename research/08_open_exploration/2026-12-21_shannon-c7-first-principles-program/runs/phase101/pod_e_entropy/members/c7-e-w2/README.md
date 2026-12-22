# p101-w2 — independent D_B-specific optimization/bounds for P_B(ℓ(y)=±1)

Scope: Phase101 Pod E worker w2. **Recurrence-only, not Theta; corridor unchanged.**
Everything written here is under `runs/phase101/pod_e_entropy/members/c7-e-w2/`.
Data read: Phase100 w2 `D_n21.npz`, `D_n24new.npz`, `D_n30new.npz` (read-only).
Pinned Python: `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.
No stochastic seeds outside `10100xx`.

## Headline

* **No counterexample to p_+ ≤ p***. Every functional we evaluated has
  p_+ ≤ **0.51019044113344272118…** (attained at B=n30new, coordinate functional
  a = e_22); margins to p* = 0.52604754180084351532… are ≥ 0.01586.
* Best exact values found (Decimal, full D_B rows, Z = 1+2Σ_pairs u^wt):
  * n21: p_+ = **0.49685349459083358648…** at coordinate a=e_10; p2=p3=0;
    G21 = **0.000295794901189859265…**, G12 = **0.001764771570084573585…**.
  * n24new: best p_+ = **0.49845663482408279050…** at a=e_0+e_13
    (also 5e_0+e_1+e_13), but p2 = 0.06328654520095440692…, p3=0, so
    G21 = −0.004699871858088438696…, G12 = −0.004275135361906946881… .
    Best gain is the coordinate a=e_13: p_+ = 0.49685349459083358648…,
    G21 = 0.000295794901189859265…, G12 = 0.001764771570084573585….
  * n30new: best coordinate **a=e_22: p_+ = 0.51019044113344272118…**,
    p2=p3=0, **G21 = 0.0003037348690630736267…**,
    **G12 = 0.001812143007231286519…**. Best non-coordinate found:
    a=e_3+e_19, p_+ = 0.49909365641578207566…, p2 = 0.08843399950403276191…,
    p3=0, G21 = −0.006684943110492084976, G12 = −0.006675144448906569690.
* **Tradeoff:** maximizing p_+ chooses dense functionals with large p2 and
  strongly negative gain. Gain is maximized by coordinate functionals
  (p2=p3=0), where G_A = δ_A p_+. Coordinates are the best gain found in every
  B; no G_A above the coordinate value was found. The n30 coordinate e_22
  gives G12 = 0.00181214 > G12(n21 coordinate) = 0.00176477, and
  G21 = 0.000303735 > 0.000295795. These are heuristic/Decimal gain values only;
  full outer-A recurrence verification is outside this worker's files.
* **Rigorous status: partial only; full-domain max is open.**
  * Exhaustive all-coefficient enumeration over functionals supported on ≤4
    ambient coordinates (independent implementation, no FFT) proves numerically
    max p_+ = 0.4968534945908336… (n21) and 0.4984566348240828… (n24new) over
    that restricted domain. Both < p*. (Float32 table matvec for the scan;
    exhaustive candidate values re-evaluated in exact Decimal above. Margin to
    p* ~0.027–0.029 ≫ float32 error ~1e-6.)
  * n30new support≤4 all-coefficient scan was NOT run (cost); all 30 coordinate
    functionals were evaluated exactly in Decimal, best e_22 as above.
  * Rigorous full-space BnB: `scripts/bnb.cpp` implements a decision
    DFS over all t∈F7^d in a greedy low-weight basis (exact F7 arithmetic,
    long-double weights, determined-mass pruning, greedy max-resolved-mass
    variable ordering). On n21 with target p*=0.5260475408−1e-9 it did NOT
    close within the trial (killed at 25 s, no bound extracted). n24new and
    n30new were not run. **No full-domain upper bound / proof is claimed.**
  * No ILP/SAT solver result is claimed.

## Important cross-check / discrepancy flag

Our independent exhaustive support≤4 all-coefficient scan gives n21
0.4968535 / n24new 0.4984566, **not** the preliminary values quoted from
w1 (0.525016 / 0.525133). This is consistent with the w5 flag that w1's raw
support FFT had a missing r=0 constant and must not be relied on. Our
evaluator sums pair masses q = 2u^w/Z directly with Z = 1+2Σ_pairs u^w
(zero row only through normalization; p0 includes 1/Z), so no `(2/7)qsum`
constant appears in p_+; probabilities sum to 1 within 1e-90 in Decimal.
Our results are self-contained and were not calibrated to those raw values.

## Setup verified

W = span_F7(D_B), dims d=13/14/19; pivot columns give injective chart
z = D[:,piv]; negation-closed rows pair into M=3860/11377/177771 pairs.
Exact Z from pair enumerators matches Phase100 to the printed prefix:
7.83219221816107049173674…, 10.5094734419566001830530…,
18.9223990204113230301485…; u = 0.55495813208737119142219… .
Pair mass by weight and support-size histograms are in `outputs/01_prepare.json`.

## Scripts / outputs

| file | purpose |
|---|---|
| `scripts/01_prepare.py` | build independent pair tables `pairs_*.npz`, exact Z, histograms |
| `scripts/02_basis_analysis.py` | greedy low-weight basis of W and coordinate sparsity |
| `scripts/03_export.py` | text instances for C++ (greedy chart) |
| `scripts/search.cpp` | coordinate-ascent + ILS for p_+, G21, G12 (greedy & pivot charts) |
| `scripts/enum.cpp` | exhaustive sparse-support ±1 seeds in pivot and ambient charts |
| `scripts/04_support4_all.py` | independent exhaustive all-coefficient support≤4 scan via slice tables |
| `scripts/bnb.cpp` | rigorous decision BnB (not closed) |
| `scripts/05_exact_decimal.py` | exact Decimal distributions/gains for candidates |
| `outputs/05_exact_decimal.json` | authoritative exact distributions and gains |
| `outputs/support4_all_*.json`, `outputs/*search*.log/json`, `outputs/enum*.log` | search evidence |
| `outputs/BnB_STATUS.json` | honest BnB status |

## Open items

1. Full-domain proof or counterexample for max p_+ over all t∈F7^d for all
   three B (and G_A bounds). Our BnB needs stronger ordering/cutoff or ILP;
   no closure obtained here.
2. n30new exhaustive support≤4 all-coefficient scan.
3. Recurrence/fixed-point verification of the n30new coordinate gain
   (G12=0.0018121430072313, G21=0.0003037348690631) by the outer-A owners
   under the actual recurrence.
